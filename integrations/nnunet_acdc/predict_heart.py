#!/usr/bin/env python3
"""Local pretrained nnU-Net v1 ACDC 2D fold-0 cine MR adapter.

Uses the installed nnunet-customized 1.2 implementation, including its model
plans, intensity normalization, resampling, sliding-window inference and export.
No downloads, telemetry, image uploads, training or diagnostic classification.
"""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import time

MODEL = '2d/Task027_ACDC/nnUNetTrainerV2__nnUNetPlansv2.1'
NAME = 'nnU-Net ACDC 2d fold0'
MODEL_FILES = {'plans.pkl': 'db7ae6589783d56e2c74d76ed392d67bd9c6fa6cb4b8764e695670323916e7f1', 'fold_0/model_final_checkpoint.model': 'c8985f6e18b7738c2bd6c5c035717d7f8350b80b584d59313fe47658f58d3cd5', 'fold_0/model_final_checkpoint.model.pkl': '032cd36b304dc0cd10609879d2580008fcba94fc94dea60c1619f349f3d82184', 'postprocessing.json': '6f45a2371cb3406e7574085a7c8b54da6fe81748858be620fb1426828f315cdc'}
LABELS = {44: 'heart_ventricle_left_myocardium',
          46: 'heart_ventricle_left', 48: 'heart_ventricle_right'}


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def run(args):
    import numpy as np
    import SimpleITK as sitk
    import torch
    if importlib.metadata.version('nnunet-customized') != '1.2':
        raise ValueError('nnunet-customized must be version 1.2')
    if len(MODEL_FILES) != 4:
        raise ValueError('Pinned checkpoint manifest is unavailable')
    model_root = args.weights.resolve() / MODEL
    for name, expected in MODEL_FILES.items():
        if sha(model_root / name) != expected:
            raise ValueError(f'Pinned published model identity mismatch: {name}')
    if args.device == 'gpu' and not torch.cuda.is_available():
        raise ValueError('Requested GPU is unavailable; CPU fallback is disabled')
    if args.device == 'cpu':
        os.environ['CUDA_VISIBLE_DEVICES'] = ''
        if torch.cuda.is_available():
            raise ValueError('CPU mode must not expose a CUDA device')
    torch.set_num_threads(args.threads)
    # Legacy nnU-Net checkpoints include pickled metadata. Deserialization is
    # permitted only after verifying all four exact published files above.
    os.environ['TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD'] = '1'
    os.environ['RESULTS_FOLDER'] = str(args.weights.resolve())
    os.environ['nnUNet_raw_data_base'] = str(args.output / 'unused-raw')
    os.environ['nnUNet_preprocessed'] = str(args.output / 'unused-preprocessed')
    image = sitk.ReadImage(str(args.input))
    if image.GetDimension() != 3 or min(image.GetSize()) < 3 or np.prod(image.GetSize()) > 128_000_000:
        raise ValueError('Expected a 3D short-axis cine MR phase with at most 128 million voxels')
    if not np.isfinite(sitk.GetArrayViewFromImage(image)).all():
        raise ValueError('Nonfinite input MR values')
    args.output.mkdir(mode=0o700)
    original_sha = sha(args.input)
    sitk.WriteImage(image, str(args.output / 'input_0000.nii.gz'))
    converted = sitk.ReadImage(str(args.output / 'input_0000.nii.gz'))
    if not np.array_equal(sitk.GetArrayViewFromImage(image), sitk.GetArrayViewFromImage(converted)):
        raise ValueError('Image values changed in NIfTI interchange')
    from nnunet.inference.predict import predict_cases
    start = time.monotonic()
    predict_cases(str(model_root), [[str(args.output / 'input_0000.nii.gz')]],
                  [str(args.output / 'raw-prediction.nii.gz')], folds=[0],
                  save_npz=False, num_threads_preprocessing=1, num_threads_nifti_save=1,
                  do_tta=True, mixed_precision=args.device == 'gpu',
                  overwrite_existing=False, all_in_gpu=False, step_size=0.5)
    result = sitk.ReadImage(str(args.output / 'raw-prediction.nii.gz'))
    if result.GetSize() != image.GetSize():
        raise ValueError('Prediction dimensions differ from source MR')
    corner_error_mm = 0.0
    for bits in range(8):
        index = tuple(image.GetSize()[i]-1 if bits & (1 << i) else 0 for i in range(3))
        corner_error_mm = max(corner_error_mm, float(np.max(np.abs(
            np.asarray(image.TransformIndexToPhysicalPoint(index)) - result.TransformIndexToPhysicalPoint(index)))))
    tolerance_mm = min(0.01, 0.01*min(image.GetSpacing()))
    if corner_error_mm > tolerance_mm:
        raise ValueError('Prediction grid differs from source MR beyond interchange tolerance')
    raw = sitk.GetArrayFromImage(result)
    if not np.isin(raw, [0, 1, 2, 3]).all():
        raise ValueError('Unknown ACDC output label')
    # ACDC: 1 RV blood pool, 2 LV myocardium, 3 LV blood pool. Atria are
    # outside this model's coverage. Do not infer them from background.
    array = np.zeros(raw.shape, dtype=np.uint8)
    for original, label in [(1, 48), (2, 44), (3, 46)]:
        array[raw == original] = label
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
        'model_source': 'https://zenodo.org/records/4003545',
        'model_archive': 'Task027_ACDC.zip', 'model_license': 'CC-BY-NC-4.0',
        'profile': 'mr_cine_ventricles', 'input_mr_short_axis_cine_attested_by_caller': True,
        'source_volume_sha256': original_sha, 'labels_sha256': sha(args.output / 'labels.nrrd'),
        'label_names': LABELS, 'label_voxel_counts': counts,
        'labels_touching_image_boundary': boundary, 'unpredicted_labels': [45, 47],
        'folds': [0], 'network': '2d', 'test_time_mirroring': True,
        'published_full_ensemble_used': False,
        'torch_version': torch.__version__, 'device': args.device, 'torch_hip': torch.version.hip,
        'threads': args.threads, 'elapsed_s': time.monotonic()-start,
        'output_restored_to_original_grid': True,
        'nifti_corner_component_error_mm': corner_error_mm, 'tolerance_mm': tolerance_mm,
        'review': 'pending', 'independent_anatomical_accuracy_verified': False,
        'medical_accuracy_verified': False,
    }
    for name, expected in MODEL_FILES.items():
        if sha(model_root / name) != expected:
            raise ValueError('Model identity changed during prediction')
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
    parser.add_argument('--acknowledge-mr-cine', action='store_true', required=True)
    args = parser.parse_args()
    os.umask(0o077)
    raise SystemExit(run(args))
