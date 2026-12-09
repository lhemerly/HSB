#!/usr/bin/env python3
"""Optional, local pretrained inference adapter; HEART's app/editor remain Rust.

Uses the unmodified TotalSegmentator 1.5.7 / nnUNet-customized 1.2 cardiac model
and preprocessing, not a newly trained network. This model is a baseline, not
a claim to the latest state of the art or medical accuracy. No model download,
telemetry, license-server request, or image upload is performed by this adapter.
"""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import time


LABELS = {44: 'heart_myocardium', 45: 'heart_atrium_left',
          46: 'heart_ventricle_left', 47: 'heart_atrium_right',
          48: 'heart_ventricle_right'}
MODEL = ('nnUNet/3d_fullres/Task253_TotalSegmentator_part3_cardiac_1139subj/'
         'nnUNetTrainerV2_ep4000_nomirror__nnUNetPlansv2.1')
MODEL_FILES = {
    'plans.pkl': '4ad8918570a132b03df5b063163f6d38b0b0462e9dc6cd5a3c983a1b006ea09f',
    'fold_0/model_final_checkpoint.model': '6fcd6e711a6eeb2241590a3f51b52fc96479cc75807b59ca6de0eb4fb506d944',
    'fold_0/model_final_checkpoint.model.pkl': 'ecad9946ada1036c133d6febef2f3098030f28894eb57ab60477e30439693444',
}


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def run(args):
    import numpy as np
    import SimpleITK as sitk
    import torch
    for package, version in [('TotalSegmentator', '1.5.7'), ('nnunet-customized', '1.2')]:
        if importlib.metadata.version(package) != version:
            raise ValueError(f'{package} must be version {version}')
    if args.device == 'gpu' and not torch.cuda.is_available():
        raise ValueError('Requested GPU is unavailable; CPU fallback is disabled')
    model_root = args.weights.resolve() / MODEL
    for name, expected in MODEL_FILES.items():
        if sha(model_root / name) != expected:
            raise ValueError(f'Pinned published model identity mismatch: {name}')
    image = sitk.ReadImage(str(args.input))
    if image.GetDimension() != 3 or min(image.GetSize()) < 3 or np.prod(image.GetSize()) > 128_000_000:
        raise ValueError('Expected a 3D CT volume with at most 128 million voxels')
    if not np.isfinite(sitk.GetArrayViewFromImage(image)).all():
        raise ValueError('Nonfinite input CT values')
    args.output.mkdir(mode=0o700)
    original_sha = sha(args.input)
    os.environ['TOTALSEG_WEIGHTS_PATH'] = str(args.weights.resolve())
    # Published legacy checkpoints include trusted pickled model metadata. Only
    # the three exact, verified files above are permitted. See PyTorch's
    # serialization documentation for this legacy compatibility option.
    os.environ['TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD'] = '1'
    torch.set_num_threads(args.threads)
    if args.device == 'cpu':
        os.environ['CUDA_VISIBLE_DEVICES'] = ''
        if torch.cuda.is_available():
            raise ValueError('CPU mode must not expose a CUDA device')
    from totalsegmentator.config import setup_nnunet
    setup_nnunet()
    from totalsegmentator.nnunet import nnUNet_predict_image
    # Call the published prediction implementation directly. The top-level
    # convenience API downloads all five model parts and enables telemetry.
    # Here weights are preinstalled, only the cardiac part is used, and no
    # setup_totalseg()/send_usage_stats() call is made.
    sitk.WriteImage(image, str(args.output / 'input.nii.gz'))
    converted = sitk.ReadImage(str(args.output / 'input.nii.gz'))
    if not np.array_equal(sitk.GetArrayViewFromImage(image), sitk.GetArrayViewFromImage(converted)):
        raise ValueError('Image values changed in NIfTI interchange')
    start = time.monotonic()
    nnUNet_predict_image(
        args.output / 'input.nii.gz', args.output / 'raw-prediction.nii.gz',
        task_id=[253], folds=[0], trainer='nnUNetTrainerV2_ep4000_nomirror',
        resample=1.5, roi_subset=list(LABELS.values()),
        nr_threads_resampling=1, nr_threads_saving=1, quiet=False)
    result = sitk.ReadImage(str(args.output / 'raw-prediction.nii.gz'))
    if result.GetSize() != image.GetSize():
        raise ValueError('Prediction dimensions differ from source CT')
    # Check all source-grid corners before restoring exact original NRRD header
    # precision lost in the float32 NIfTI affine. No label resampling is done here.
    corner_error_mm = 0.0
    for bits in range(8):
        index = tuple(image.GetSize()[i]-1 if bits & (1 << i) else 0 for i in range(3))
        corner_error_mm = max(corner_error_mm, float(np.max(np.abs(
            np.asarray(image.TransformIndexToPhysicalPoint(index)) - result.TransformIndexToPhysicalPoint(index)))))
    tolerance_mm = min(0.01, 0.01*min(image.GetSpacing()))
    if corner_error_mm > tolerance_mm:
        raise ValueError('Prediction grid differs from source CT beyond interchange tolerance')
    array = sitk.GetArrayFromImage(result)
    # Upstream roi_subset selects model parts, not every voxel in its multilabel
    # file. Explicitly keep only the five named cardiac labels.
    array = np.where(np.isin(array, list(LABELS)), array, 0).astype(np.uint8)
    labels = sitk.GetImageFromArray(array)
    labels.CopyInformation(image)
    sitk.WriteImage(labels, str(args.output / 'labels.nrrd'), True)
    counts = {str(label): int(np.count_nonzero(array == label)) for label in LABELS}
    boundary = {str(label): any(np.any(face == label) for face in
        [array[0], array[-1], array[:, 0], array[:, -1], array[:, :, 0], array[:, :, -1]]) for label in LABELS}
    status = 'predicted_unvalidated' if any(counts.values()) else 'heart_not_detected'
    receipt = {
        'schema': 'heart-pretrained-cardiac-prediction-v1', 'status': status,
        'model': 'TotalSegmentator 1.5.7 Task253 fold0', 'model_files_sha256': MODEL_FILES,
        'model_code': 'https://github.com/wasserth/TotalSegmentator/tree/951f07b9721404f5a4306236358d1d7cab1e3610',
        'input_ct_attested_by_caller': True, 'source_volume_sha256': original_sha,
        'labels_sha256': sha(args.output / 'labels.nrrd'),
        'label_names': LABELS, 'label_voxel_counts': counts, 'labels_touching_image_boundary': boundary,
        'torch_version': torch.__version__, 'device': args.device, 'torch_hip': torch.version.hip,
        'threads': args.threads, 'elapsed_s': time.monotonic()-start,
        'model_working_spacing_mm': 1.5, 'output_restored_to_original_grid': True,
        'nifti_corner_component_error_mm': corner_error_mm, 'tolerance_mm': tolerance_mm,
        'review': 'pending', 'independent_anatomical_accuracy_verified': False,
        'medical_accuracy_verified': False,
    }
    for name, expected in MODEL_FILES.items():
        if sha(model_root / name) != expected:
            raise ValueError('Model identity changed during prediction')
    if sha(args.input) != original_sha:
        raise ValueError('Source volume changed during prediction')
    (args.output / 'label-names.json').write_text(json.dumps(LABELS, indent=2)+'\n')
    (args.output / 'prediction.json').write_text(json.dumps(receipt, indent=2)+'\n')
    print(json.dumps(receipt), flush=True)
    return 0 if status == 'predicted_unvalidated' else 2


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--weights', type=Path, required=True, help='Preinstalled published weights root')
    parser.add_argument('--output', type=Path, required=True, help='New private directory')
    parser.add_argument('--device', choices=['cpu', 'gpu'], required=True)
    parser.add_argument('--threads', type=int, choices=range(1, 9), default=4)
    parser.add_argument('--acknowledge-ct', action='store_true', required=True)
    args = parser.parse_args()
    os.umask(0o077)
    raise SystemExit(run(args))
