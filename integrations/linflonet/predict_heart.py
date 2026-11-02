#!/usr/bin/env python3
"""Local whole-heart MRI reconstruction using pinned published LinFlo-Net weights.

The vendor model and normalization are unchanged. This adapter rasterizes its
LPS surfaces directly on the source grid, avoiding the vendor NIfTI export's
changed grid for oblique inputs. No downloads, training or telemetry.
"""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import time
import zipfile

NAME = 'LinFlo-Net 0.6.0 combined4 MR'
MODEL_FILES = {'best_model.pth': '445c4500feb84433c33cbdc84a473297eeb7f343a887233ef63c20643c52b63d', 'highres_template.vtp': 'ea46da4c431949e0e4df28e9248d9a5a70b6d56d613e1353b7975be4475a7a47', 'linflonet-0.6.0-py3-none-any.whl': '52ab98e91f525f85454cbe7309dcb62a31b9738b7b3976a2cb4e2fc3ffc44dc3'}
LABELS = {44: 'heart_ventricle_left_myocardium', 45: 'heart_atrium_left',
          46: 'heart_ventricle_left', 47: 'heart_atrium_right',
          48: 'heart_ventricle_right', 49: 'aorta', 50: 'pulmonary_artery'}
# Published utilities/relabel_segmentation.py maps 1..7 to MM-WHS
# 205/420/500/550/600/820/850 (LV myo/LA/LV/RA/RV/AO/PA).
MODEL_LABELS = dict(zip(range(1, 8), LABELS))


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def verify(weights):
    for name, expected in MODEL_FILES.items():
        if sha(weights / name) != expected:
            raise ValueError(f'Pinned published model identity mismatch: {name}')
    # The checkpoint contains a pickled nn.Module. Pin the package files that
    # supply its classes as well as the checkpoint before deserialization.
    distribution = importlib.metadata.distribution('linflonet')
    if distribution.version != '0.6.0':
        raise ValueError('linflonet must be version 0.6.0')
    with zipfile.ZipFile(weights / 'linflonet-0.6.0-py3-none-any.whl') as wheel:
        for name in wheel.namelist():
            if name.endswith('.py'):
                installed = Path(distribution.locate_file(name))
                if installed.read_bytes() != wheel.read(name):
                    raise ValueError(f'Installed vendor code differs from pinned wheel: {name}')


def rasterize(mesh, image):
    """Return API labels at original voxel centres, without image resampling."""
    import numpy as np
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    if mesh.GetNumberOfPoints() == 0 or mesh.GetNumberOfCells() == 0:
        raise ValueError('Empty model surface')
    if not np.isfinite(vtk_to_numpy(mesh.GetPoints().GetData())).all():
        raise ValueError('Nonfinite model surface coordinates')
    regions = mesh.GetPointData().GetArray('RegionId')
    if regions is None or not np.array_equal(np.unique(vtk_to_numpy(regions)), np.arange(1, 8)):
        raise ValueError('Expected exactly seven published template region IDs')
    dims = image.GetSize()
    affine = np.eye(4)
    affine[:3, :3] = np.asarray(image.GetDirection()).reshape(3, 3) @ np.diag(image.GetSpacing())
    affine[:3, 3] = image.GetOrigin()
    inverse = np.linalg.inv(affine)
    matrix = vtk.vtkMatrix4x4()
    for i in range(4):
        for j in range(4):
            matrix.SetElement(i, j, inverse[i, j])
    transform = vtk.vtkTransform()
    transform.SetMatrix(matrix)
    indexed = vtk.vtkTransformPolyDataFilter()
    indexed.SetTransform(transform)
    indexed.SetInputData(mesh)
    indexed.Update()
    labels = np.zeros(tuple(reversed(dims)), dtype=np.uint8)
    for region, label in MODEL_LABELS.items():
        cut = vtk.vtkThreshold()
        cut.SetInputConnection(indexed.GetOutputPort())
        cut.SetInputArrayToProcess(0, 0, 0, vtk.vtkDataObject.FIELD_ASSOCIATION_POINTS, 'RegionId')
        cut.SetLowerThreshold(region)
        cut.SetUpperThreshold(region)
        surface = vtk.vtkGeometryFilter()
        surface.SetInputConnection(cut.GetOutputPort())
        surface.Update()
        edges = vtk.vtkFeatureEdges()
        edges.SetInputConnection(surface.GetOutputPort())
        edges.BoundaryEdgesOn()
        edges.NonManifoldEdgesOn()
        edges.FeatureEdgesOff()
        edges.ManifoldEdgesOff()
        edges.Update()
        if edges.GetOutput().GetNumberOfCells():
            raise ValueError('Model region has open or nonmanifold surface edges')
        stencil = vtk.vtkPolyDataToImageStencil()
        stencil.SetInputConnection(surface.GetOutputPort())
        stencil.SetOutputOrigin(0, 0, 0)
        stencil.SetOutputSpacing(1, 1, 1)
        stencil.SetOutputWholeExtent(0, dims[0]-1, 0, dims[1]-1, 0, dims[2]-1)
        stencil.SetTolerance(1e-7)
        convert = vtk.vtkImageStencilToImage()
        convert.SetInputConnection(stencil.GetOutputPort())
        convert.SetInsideValue(1)
        convert.SetOutsideValue(0)
        convert.SetOutputScalarTypeToUnsignedChar()
        convert.Update()
        mask = vtk_to_numpy(convert.GetOutput().GetPointData().GetScalars()).reshape(labels.shape) != 0
        # Preserve the vendor's overlap precedence: PA fills unclaimed voxels;
        # the other regions overwrite earlier IDs in ascending template order.
        if region == 7:
            mask &= labels == 0
        labels[mask] = label
    return labels


def run(args):
    import numpy as np
    import SimpleITK as sitk
    import torch
    weights = args.weights.resolve()
    verify(weights)
    if args.device == 'cpu':
        os.environ['CUDA_VISIBLE_DEVICES'] = ''
    if args.device == 'gpu' and not torch.cuda.is_available():
        raise ValueError('Requested GPU is unavailable; CPU fallback is disabled')
    if args.device == 'cpu' and torch.cuda.is_available():
        raise ValueError('CPU mode must not expose a CUDA device')
    torch.set_num_threads(args.threads)
    os.environ['VTK_SMP_MAX_THREADS'] = str(args.threads)
    import vtk
    vtk.vtkMultiThreader.SetGlobalDefaultNumberOfThreads(args.threads)
    from linflonet.predict import PredictionConfig, create_prediction
    image = sitk.ReadImage(str(args.input))
    if image.GetDimension() != 3 or min(image.GetSize()) < 3 or np.prod(image.GetSize()) > 128_000_000:
        raise ValueError('Expected a 3D whole-heart MR acquisition with at most 128 million voxels')
    values = sitk.GetArrayViewFromImage(image)
    if not np.isfinite(values).all() or np.percentile(values, 99) <= np.percentile(values, 20):
        raise ValueError('Nonfinite or degenerate MR intensity range')
    args.output.mkdir(mode=0o700)
    original_sha = sha(args.input)
    start = time.monotonic()
    config = PredictionConfig(model=str(weights / 'best_model.pth'),
                              template=str(weights / 'highres_template.vtp'), modality='mr')
    prediction = create_prediction(config, str(args.output / 'vendor'))
    prediction.set_image_info(str(args.input))
    prediction.predict_mesh()
    writer = vtk.vtkXMLPolyDataWriter()
    writer.SetFileName(str(args.output / 'vendor-surface.vtp'))
    writer.SetInputData(prediction.prediction)
    if writer.Write() != 1:
        raise ValueError('Could not retain model surface interchange')
    array = rasterize(prediction.prediction, image)
    labels = sitk.GetImageFromArray(array)
    labels.CopyInformation(image)
    sitk.WriteImage(labels, str(args.output / 'labels.nrrd'), True)
    counts = {str(label): int(np.count_nonzero(array == label)) for label in LABELS}
    boundary = {str(label): any(np.any(face == label) for face in
        [array[0], array[-1], array[:, 0], array[:, -1], array[:, :, 0], array[:, :, -1]]) for label in LABELS}
    status = 'predicted_unvalidated' if any(counts.values()) else 'heart_not_detected'
    receipt = {
        'schema': 'heart-pretrained-cardiac-prediction-v1', 'status': status,
        'model': NAME, 'model_files_sha256': MODEL_FILES,
        'model_source': 'https://zenodo.org/records/20802633', 'model_weights_license': 'CC-BY-4.0',
        'vendor_package': 'linflonet==0.6.0', 'vendor_package_license': 'MIT',
        'profile': 'mr_3d_whole_heart', 'input_mr_3d_whole_heart_attested_by_caller': True,
        'source_volume_sha256': original_sha, 'labels_sha256': sha(args.output / 'labels.nrrd'),
        'label_names': LABELS, 'label_voxel_counts': counts, 'labels_touching_image_boundary': boundary,
        'template': 'highres_template.vtp', 'model_class': type(prediction.model).__name__,
        'working_grid': [128, 128, 128], 'rasterization': 'direct original-grid voxel centres in inverse LPS affine; no label resampling',
        'rasterization_stencil_tolerance_voxels': 1e-7,
        'model_surface_lps_mm_sha256': sha(args.output / 'vendor-surface.vtp'),
        'template_prior_used': True, 'independent_heart_presence_verified': False,
        'torch_version': torch.__version__, 'device': args.device, 'torch_hip': torch.version.hip,
        'packages': {name: importlib.metadata.version(name) for name in ['linflonet', 'monai', 'vtk', 'pytorch3d']},
        'threads': args.threads, 'elapsed_s': time.monotonic()-start,
        'output_original_grid': True, 'review': 'pending',
        'independent_anatomical_accuracy_verified': False, 'medical_accuracy_verified': False,
    }
    verify(weights)
    if sha(args.input) != original_sha:
        raise ValueError('Source volume changed during prediction')
    (args.output / 'prediction.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt), flush=True)
    return 0 if status == 'predicted_unvalidated' else 2


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--weights', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--device', choices=['cpu', 'gpu'], required=True)
    parser.add_argument('--threads', type=int, choices=range(1, 9), default=4)
    parser.add_argument('--acknowledge-mr-3d', action='store_true', required=True)
    args = parser.parse_args()
    os.umask(0o077)
    raise SystemExit(run(args))
