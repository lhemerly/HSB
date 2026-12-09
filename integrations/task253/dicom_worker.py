#!/usr/bin/env python3
"""Local Task253 adapter for the HEART stdio job protocol."""
import argparse
import hashlib
import json
import os
import tempfile
from pathlib import Path
from types import SimpleNamespace

import SimpleITK as sitk
from predict_heart import LABELS, run


def digest(path):
    with open(path, 'rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dicom-dir', type=Path, required=True)
    parser.add_argument('--series-uid', required=True)
    parser.add_argument('--model', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    os.umask(0o077)
    # GDCM orders slices by patient geometry. The service independently checks
    # these instance digests and the returned NRRD affine against its own reader.
    files = sitk.ImageSeriesReader.GetGDCMSeriesFileNames(str(args.dicom_dir), args.series_uid)
    if not 1 <= len(files) <= 4096:
        raise ValueError('Invalid selected series length')
    with tempfile.TemporaryDirectory(dir=args.output_dir) as scratch:
        scratch = Path(scratch)
        reader = sitk.ImageSeriesReader()
        reader.SetFileNames(files)
        reader.MetaDataDictionaryArrayUpdateOn()
        image = reader.Execute()
        if any(reader.GetMetaData(i, '0008|0060').strip() != 'CT' for i in range(len(files))):
            raise ValueError('Task253 requires a CT series')
        source = scratch / 'ct.nrrd'
        sitk.WriteImage(image, str(source))
        predicted = scratch / 'prediction'
        status = run(SimpleNamespace(input=source, weights=args.model, output=predicted,
                                     device='cpu', threads=4))
        if status == 2:
            (predicted / 'prediction.json').replace(args.output_dir / 'prediction.json')
            return 20
        if status:
            raise RuntimeError('Prediction did not complete')
        receipt = json.loads((predicted / 'prediction.json').read_text())
        label_path = args.output_dir / 'labels.nrrd'
        (predicted / 'labels.nrrd').replace(label_path)
        (predicted / 'prediction.json').replace(args.output_dir / 'prediction.json')
        manifest = dict(schema='heart-registered-labelmap-v1', series_uid=args.series_uid,
                        source_sha256=sorted(map(digest, files)), labelmap_sha256=digest(label_path),
                        labels={k: v for k, v in LABELS.items() if receipt['label_voxel_counts'][str(k)]},
                        review_status='predicted_unvalidated',
                        provenance='TotalSegmentator 1.5.7 Task253 fold0; pinned SHA256 weights; '
                                   'see prediction.json; independent anatomical review pending.')
        (args.output_dir / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')


if __name__ == '__main__':
    raise SystemExit(main())
