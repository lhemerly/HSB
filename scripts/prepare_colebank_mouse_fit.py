#!/usr/bin/env python3
"""Prepare the exploratory measured mouse fit without using evaluation data for fitting."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from prepare_colebank_mouse import PERIOD, mean_half, read_stacks

CASE_SHA = '10de468a14f151ab7270711d47e05789c27ff8d68ef7798c45ebeee256cf0735'
CHANNELS = {'plv': ('PLV_stack', 'pressure:left_ventricle:aortic', 10., 'mmHg'), 'pao': ('PSA_stack', 'pressure:aortic:aorta', 10., 'mmHg'), 'vlv': ('VLV_stack', 'Vc:left_ventricle', 5., 'uL')}


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source',type=Path)
    parser.add_argument('case',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    if sha(args.case) != CASE_SHA:
        raise ValueError('unexpected a priori case')
    stacks=read_stacks(args.source)
    case=json.loads(args.case.read_text())
    e=case['chambers'][0]['values']['Epass']
    r=case['boundary_conditions'][1]['bc_values']['R']
    channel_configs=[]
    args.output.mkdir(mode=0o700, exist_ok=False)
    for key,(source,field,weight,unit) in CHANNELS.items():
        for role,first in [('training',0),('evaluation',25)]:
            values=mean_half(stacks[source],first)
            with (args.output/f'{role}-{key}.csv').open('w',newline='') as f:
                writer=csv.writer(f,lineterminator='\n'); writer.writerow(['time','value','stddev'])
                for phase_index in range(49):
                    observed_index=(phase_index-2)%49
                    writer.writerow([PERIOD*phase_index/49,values[observed_index],weight])
        channel_configs.append({'field':field,'time_scale':1.,'time_offset':-29*PERIOD,'value_scale':1.,'value_offset':0.,'time_unit':'s','value_unit':unit,'provenance':f'Colebank mouse processed first 25 cycles; fixed phase shift; arbitrary weighting scale {weight} {unit}'})
    config={'schema':'heart-svzerod-grid-fit-v3','pointer':'/chambers/0/values/Epass','candidates':[e*x for x in (.8,.9,1.,1.1,1.2)],'second_parameter':{'pointer':'/boundary_conditions/1/bc_values/R','candidates':[r*x for x in (.8,.9,1.,1.1,1.2)]},'near_best_score_delta':.01,'objective':'standardized_rmse',**channel_configs[0],'additional_channels':channel_configs[1:]}
    (args.output/'fit.json').write_text(json.dumps(config,indent=2)+'\n')
    (args.output/'preparation.json').write_text(json.dumps({'source_sha256':sha(args.source),'source_case_sha256':CASE_SHA,'training_columns_one_based':[1,25],'evaluation_columns_one_based':[26,50],'evaluation_previously_inspected':True,'phase_shift_samples':2,'samples_per_cycle':49,'weighting_scales':{'plv_mmHg':10,'pao_mmHg':10,'vlv_uL':5},'scope':'one mouse; exploratory, nonclinical'},indent=2)+'\n')

if __name__=='__main__': main()
