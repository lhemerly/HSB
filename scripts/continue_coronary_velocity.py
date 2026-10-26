#!/usr/bin/env python3
"""Fixed-budget nonlinear velocity continuation with exact optimizer checkpoints."""
import argparse
import json
from pathlib import Path
import shutil
import time
import numpy as np
import torch
import coronary_lbfgs_checkpoint as checkpoints
import coronary_velocity_response as velocity
import coronary_response_operator as response
import diagnose_coronary_representation as io
import refine_coronary_velocity as previous
import train_coronary_boundary as pipeline
import train_coronary_response as base
from refine_coronary_velocity import LIMIT, TIE_WEIGHT, SETTINGS, attach, objective_backward, assess
from prepare_coronary_reference import sha

INITIAL=Path('data/coronary-velocity-refinement-validation/fit')
ADDED=['coronary_lbfgs_checkpoint.py','continue_coronary_velocity.py','validate_coronary_velocity_continuation.py']


def binding():
    contract=io.read(INITIAL/'contract.json');selection=io.read(INITIAL/'selection.json');done=io.read(INITIAL/'completion.json')
    assert done['sources_unchanged'] and done['initial_unchanged'] and done['pressure_unchanged']
    assert not done['validation_assets_loaded'] and not done['evaluation_assets_loaded']
    for name in ['contract','normalization','model']:assert sha(INITIAL/(name+'.json'))==selection[name+'_sha256']
    for p,h in contract['sources_sha256'].items():assert sha(p)==h==sha(INITIAL/'sources'/Path(p).name)
    paths=['contract.json','selection.json','completion.json','normalization.json','model.json','contexts.json']
    return contract,{str(INITIAL/p):sha(INITIAL/p) for p in paths}


def prepare():
    contract,bound=binding()
    initial,config,manifest,source,cases,norm,old,contexts=previous.prepare()
    assert initial==contract['initial_sha256'] and norm==io.read(INITIAL/'normalization.json')
    model=velocity.load_model(io.read(INITIAL/'model.json'))
    assert model.reference.export()==old.reference.export()
    return bound,config,manifest,source,cases,norm,model,contexts


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--steps',type=int,default=5000);p.add_argument('--report-every',type=int,default=500)
    args=p.parse_args();assert 1<=args.steps<=10000 and 1<=args.report_every<=args.steps
    args.output.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True)
    previous, bound = binding(); sources=dict(previous['sources_sha256'])
    for name in ADDED:sources['scripts/'+name]=sha('scripts/'+name)
    (args.output/'sources').mkdir()
    for path in sources:shutil.copyfile(path,args.output/'sources'/Path(path).name)
    contract={'schema':'hemo-coronary-velocity-continuation-v1','initial':str(INITIAL),'initial_sha256':bound,
        'sources_sha256':sources,'steps':args.steps,'report_every':args.report_every,'optimizer':'torch.optim.LBFGS',
        'initialization':'prior 1000-call endpoint weights; fresh L-BFGS history because prior optimizer state was not saved',
        'prior_optimizer_calls':1000,'optimizer_checkpoint':'data-only model-bound JSON/NPZ at every report; exact state reload before continuing',
        'optimizer_settings':SETTINGS,'training_velocity_limit':LIMIT,'ordinary_tie_weight':TIE_WEIGHT,
        'objective':'mean squared positive excess of each global/regional velocity relative L2 squared over .195 squared, plus .01 times ordinary velocity-only loss; no denominator floor',
        'frozen':'entire reference model and its pressure kernels; geometry contexts, inputs, normalization and unused final pressure rows',
        'selection':'fixed final endpoint only; unchanged complete training gates and numerical realization required before validation',
        'validation_policy':'one frozen endpoint after all training gates pass; unchanged validation criteria; reserved evaluation never acquired',
        'validation_assets_loaded':False,'evaluation_assets_loaded':False,'scientific_acceptance':False,
        'physical_units_verified':False,'timestamps_verified':False,'python_torch':torch.__version__,'numpy':np.__version__}
    io.save(args.output/'contract.json',contract)
    current,config,manifest,source,cases,norm,model,contexts=prepare();assert current==bound
    reference=model.reference.export();graphs={c['case']:c['response_graph'] for c in cases}
    io.save(args.output/'normalization.json',norm);io.save(args.output/'initial-model.json',model.export())
    (args.output/'contexts').mkdir();metadata=[]
    for c in cases:
        context=contexts[c['case']]; path=args.output/'contexts'/(c['case']+'.npz')
        arrays={k:v.numpy() for k,v in context['spatial'].items() if isinstance(v,torch.Tensor)}
        arrays.update({k:context[k].numpy() for k in ['fixed_flow_pressure','fixed_outlet_pressure']})
        np.savez_compressed(path,**arrays);metadata.append({'case':c['case'],'sha256':sha(path)})
    io.save(args.output/'contexts.json',metadata)
    initial=assess(model,contexts,cases,norm,args.output,0)
    with np.load(args.output/'prediction-0000.npz') as saved, np.load(INITIAL/f"prediction-{previous['steps']:04}.npz") as before:
        pressure={c['case']:saved[c['case']][:,:,3].copy() for c in cases}
        for c in cases:np.testing.assert_array_equal(saved[c['case']],before[c['case']])
    history=[initial];parameters=[p for p in model.parameters() if p.requires_grad]
    optimizer=torch.optim.LBFGS(parameters,**SETTINGS);calls=0
    checkpoint_binding={'contract_sha256':sha(args.output/'contract.json'),'normalization_sha256':sha(args.output/'normalization.json')}
    for step in range(1,args.steps+1):
        model.train()
        def closure():
            nonlocal calls
            calls+=1;optimizer.zero_grad(set_to_none=True)
            return objective_backward(model,contexts,cases)
        optimizer.step(closure)
        assert all(torch.isfinite(p).all() for p in parameters)
        if step%args.report_every==0 or step==args.steps:
            velocity.assert_frozen(model,reference)
            row=assess(model,contexts,cases,norm,args.output,step,pressure)
            state=optimizer.state[parameters[0]];assert calls==state['func_evals']
            row.update(closure_calls=calls,optimizer_iterations=state['n_iter'],wall_seconds=time.monotonic()-start)
            checkpoint_path=args.output/f'optimizer-{step:04}'
            model_path=args.output/f'model-{step:04}.json'
            row['optimizer_checkpoint']=checkpoints.save(checkpoint_path,model_path,model,optimizer,checkpoint_binding)
            replacement=velocity.load_model(io.read(model_path))
            replacement_parameters=[p for p in replacement.parameters() if p.requires_grad]
            replacement_optimizer=torch.optim.LBFGS(replacement_parameters,**SETTINGS)
            checkpoints.load(checkpoint_path,model_path,replacement,replacement_optimizer,checkpoint_binding)
            checkpoints.equal(optimizer.state_dict(),replacement_optimizer.state_dict())
            model,parameters,optimizer=replacement,replacement_parameters,replacement_optimizer
            row['optimizer_checkpoint']['roundtrip_exact']=True
            history.append(row);(args.output/'progress.json').write_text(json.dumps(history,indent=2,allow_nan=False)+'\n')
            print(json.dumps({'step':step,'objective':row['constraint_objective'],'score':row['training_score'],
                'gate':row['absolute_gate'],'closure_calls':calls,'seconds':row['wall_seconds']}),flush=True)
    shutil.copyfile(args.output/f'model-{args.steps:04}.json',args.output/'model.json')
    # Recompute with the serialized model before allowing any held-out load.
    restored=velocity.load_model(io.read(args.output/'model.json'));realization=[]
    with np.load(args.output/f'prediction-{args.steps:04}.npz') as saved:
        for c in cases:
            c['response_graph']=restored.context(graphs[c['case']]);actual=response.predict(restored,c,norm)
            np.testing.assert_array_equal(actual,saved[c['case']]);np.testing.assert_array_equal(actual[:,:,3],pressure[c['case']])
            flow,outlet=(x.detach().numpy().astype(float) for x in restored.kernels(c['response_graph']))
            q,pres=(x.numpy().astype(float) for x in c['response_conditions'])
            raw=np.einsum('nkc,tk->tnc',flow,q)+np.einsum('njlc,tjl->tnc',outlet,pres)
            normalized=actual.copy();normalized[:,:,3]-=c['p_base'][c['frames']];normalized/=[norm['velocity_scale']]*3+[norm['pressure_scale']]
            realization.append({'case':c['case'],'maximum_normalized_error':float(np.abs(raw-normalized).max()),
                                'passed':bool(np.allclose(raw,normalized,rtol=3e-5,atol=2e-5))})
    selection={'selected_step':args.steps,'report':history[-1],'model_sha256':sha(args.output/'model.json'),
        'normalization_sha256':sha(args.output/'normalization.json'),'contract_sha256':sha(args.output/'contract.json'),
        'numerical_realization':realization,'numerical_gate_passed':all(x['passed'] for x in realization),
        'scientific_acceptance':False}
    io.save(args.output/'selection.json',selection)
    validation=None
    if history[-1]['absolute_gate']['passed'] and selection['numerical_gate_passed']:
        c=base.load_case(next(x for x in manifest['cases'] if x['split']=='validation'),source,config)
        pipeline.regional.attach(cases+[c],Path(config['regions']),pipeline.MANIFEST,config['native_admission_sha256'])
        c['response_graph']=restored.context(response.prepare_graph(c,norm));prediction=response.predict(restored,c,norm)
        baseline,_=pipeline.baselines(c,cases,norm);validation=pipeline.assess(prediction,c,norm,baseline)
        np.savez_compressed(args.output/'validation-predictions.npz',prediction=prediction,**baseline);io.save(args.output/'validation.json',validation)
    assert sources=={p:sha(p) for p in sources} and bound==binding()[1]
    velocity.assert_frozen(restored,reference);assert not list(source.rglob('*0143*'))
    io.save(args.output/'completion.json',{'sources_unchanged':True,'initial_unchanged':True,'pressure_unchanged':True,
        'closure_calls':calls,'selected_step':args.steps,'validation_assets_loaded':validation is not None,
        'validation_gate_passed':validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded':False,'scientific_acceptance':False,'wall_seconds':time.monotonic()-start})


if __name__=='__main__':main()
