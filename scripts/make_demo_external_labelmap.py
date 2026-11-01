#!/usr/bin/env python3
"""Create an independent synthetic gzip labelmap using pynrrd and NumPy.

Input must be the synthetic seeded demo output. No clinical data is needed.
This is a format-interoperability check, not segmentation validation.
"""
import argparse
import io
import json
import os
from pathlib import Path

import nrrd
import numpy as np


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('synthetic_segmentation_directory',type=Path)
    parser.add_argument('new_labelmap',type=Path)
    args=parser.parse_args()
    report=json.loads((args.synthetic_segmentation_directory/'segmentation.json').read_text())
    if report['input']['kind']!='synthetic demo' or report['input']['dimensions'] != [32,32,24]:
        raise ValueError('expected the synthetic demo')
    mask, _ = nrrd.read(str(args.synthetic_segmentation_directory/'mask.nrrd'),index_order='F')
    lower=report['roi_min'];upper=report['roi_max_inclusive']
    if mask.shape != tuple(b-a+1 for a,b in zip(lower,upper)) or not np.isin(mask,[0,1]).all():
        raise ValueError('unexpected synthetic mask')
    labels=np.zeros(report['input']['dimensions'],dtype=np.uint16,order='F')
    labels[tuple(slice(a,b+1) for a,b in zip(lower,upper))]=mask.astype(np.uint16)*2
    header={'space':'left-posterior-superior','space directions':np.asarray(report['input']['axes_m'])*1000,
            'space units':['mm','mm','mm'],'space origin':np.asarray(report['input']['origin_m'])*1000,'encoding':'gzip'}
    data=io.BytesIO()
    nrrd.write(data,labels,header,index_order='F')
    fd=os.open(args.new_labelmap,os.O_CREAT|os.O_EXCL|os.O_WRONLY,0o600)
    with os.fdopen(fd,'wb') as f:f.write(data.getvalue())
    print(f'Wrote synthetic pynrrd labelmap with {int(np.count_nonzero(labels))} labeled voxels.')


if __name__=='__main__':
    main()
