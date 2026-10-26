#!/usr/bin/env python3
"""Data-only, model-bound L-BFGS checkpoints; never deserialize Python pickle."""
import hashlib
import json
from pathlib import Path

import numpy as np
import torch

SCHEMA = 'hemo-lbfgs-checkpoint-v1'
MAX_BYTES = 512*1024**2


def digest(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def signature(model, optimizer):
    assert isinstance(optimizer,torch.optim.LBFGS) and len(optimizer.param_groups)==1
    pairs=[(n,p) for n,p in model.named_parameters() if p.requires_grad]
    assert [id(p) for _,p in pairs]==[id(p) for p in optimizer.param_groups[0]['params']]
    return [{'name':n,'shape':list(p.shape),'dtype':str(p.dtype)} for n,p in pairs]


def settings(optimizer):
    return {k:v for k,v in optimizer.param_groups[0].items() if k!='params'}


def equal(a,b):
    assert type(a) is type(b),(type(a),type(b))
    if isinstance(a,torch.Tensor):assert a.dtype==b.dtype and a.shape==b.shape and torch.equal(a,b)
    elif isinstance(a,dict):
        assert a.keys()==b.keys()
        for k in a:equal(a[k],b[k])
    elif isinstance(a,(tuple,list)):
        assert len(a)==len(b)
        for x,y in zip(a,b,strict=True):equal(x,y)
    else:assert a==b


def save(directory,model_path,model,optimizer,binding):
    directory=Path(directory);directory.mkdir(exist_ok=False)
    assert model.export()==json.loads(Path(model_path).read_text())
    arrays={}
    def encode(v):
        if isinstance(v,torch.Tensor):
            assert v.device.type=='cpu' and v.dtype in [torch.float32,torch.float64,torch.int64] and torch.isfinite(v).all()
            name=f't{len(arrays):04}';arrays[name]=v.detach().numpy().copy()
            return {'kind':'tensor','name':name,'dtype':str(arrays[name].dtype),'shape':list(v.shape)}
        if isinstance(v,dict):return {'kind':'dict','items':[[encode(k),encode(x)] for k,x in v.items()]}
        if isinstance(v,(tuple,list)):return {'kind':type(v).__name__,'items':[encode(x) for x in v]}
        assert type(v) in [bool,int,float,str,type(None)]
        if isinstance(v,(float,int)):assert np.isfinite(v)
        return {'kind':'scalar','value':v}
    encoded=encode(optimizer.state_dict())
    assert len(arrays)<=1000 and sum(a.nbytes for a in arrays.values())<=MAX_BYTES
    np.savez_compressed(directory/'tensors.npz',**arrays)
    record={'schema':SCHEMA,'torch_version':torch.__version__,'model_sha256':digest(model_path),
        'binding':binding,'parameters':signature(model,optimizer),'settings':settings(optimizer),
        'tensor_sha256':digest(directory/'tensors.npz'),'tensor_bytes':sum(a.nbytes for a in arrays.values()),
        'tensor_count':len(arrays),'state':encoded}
    (directory/'state.json').write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
    return {'state_sha256':digest(directory/'state.json'),'tensor_sha256':record['tensor_sha256'],
            'tensor_bytes':record['tensor_bytes'],'tensor_count':record['tensor_count']}


def load(directory,model_path,model,optimizer,binding):
    directory=Path(directory);assert (directory/'state.json').stat().st_size<=2*1024**2
    r=json.loads((directory/'state.json').read_text())
    assert r['schema']==SCHEMA and r['torch_version']==torch.__version__
    assert r['model_sha256']==digest(model_path) and model.export()==json.loads(Path(model_path).read_text())
    assert r['binding']==binding and r['parameters']==signature(model,optimizer) and r['settings']==settings(optimizer)
    assert r['tensor_sha256']==digest(directory/'tensors.npz')
    assert 0<=r['tensor_count']<=1000 and 0<=r['tensor_bytes']<=MAX_BYTES
    used=set();total=0
    with np.load(directory/'tensors.npz',allow_pickle=False) as arrays:
        assert len(arrays.files)==r['tensor_count']
        def decode(v,depth=0):
            nonlocal total
            assert depth<=20 and isinstance(v,dict)
            kind=v['kind']
            if kind=='tensor':
                name=v['name'];assert name not in used and name in arrays.files;used.add(name)
                a=arrays[name];assert str(a.dtype)==v['dtype'] and list(a.shape)==v['shape']
                assert a.dtype in [np.dtype('float32'),np.dtype('float64'),np.dtype('int64')] and np.isfinite(a).all()
                total+=a.nbytes;assert total<=MAX_BYTES
                return torch.from_numpy(a.copy())
            if kind=='dict':
                pairs=[(decode(k,depth+1),decode(x,depth+1)) for k,x in v['items']]
                assert all(type(k) in [int,str] for k,_ in pairs) and len({k for k,_ in pairs})==len(pairs)
                return dict(pairs)
            if kind in ['tuple','list']:
                values=[decode(x,depth+1) for x in v['items']]
                return tuple(values) if kind=='tuple' else values
            assert kind=='scalar' and type(v['value']) in [bool,int,float,str,type(None)]
            if isinstance(v['value'],(float,int)):assert np.isfinite(v['value'])
            return v['value']
        state=decode(r['state'])
        assert used==set(arrays.files) and total==r['tensor_bytes']
    optimizer.load_state_dict(state)
    equal(state,optimizer.state_dict())
    return r
