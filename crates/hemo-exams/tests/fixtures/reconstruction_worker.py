"""Synthetic five-box contract fixture. No trained model or anatomical claim."""
import argparse, hashlib, json, re, subprocess, sys, time
from pathlib import Path
p=argparse.ArgumentParser()
for name in ['input','weights','output','device','threads']:p.add_argument('--'+name,required=True)
p.add_argument('--acknowledge-ct',action='store_true')
p.add_argument('--acknowledge-mr-cine',action='store_true')
p.add_argument('--acknowledge-mr-3d',action='store_true')
a=p.parse_args();out=Path(a.output);out.mkdir();mode=(Path(a.weights)/'fixture.weights').read_text()
if mode=='slow':
    child=subprocess.Popen([sys.executable,'-c','import time;time.sleep(120)'])
    (out.parent/'nested.pid').write_text(str(child.pid))
    time.sleep(120)
source=Path(a.input).read_bytes();header=source.split(b'\n\n')[0].decode()
dims=tuple(map(int,re.search(r'^sizes: (.*)$',header,re.M).group(1).split()));nx,ny,nz=dims
labels=bytearray(nx*ny*nz)
for label,(x0,y0) in zip(range(44,51),[(4,4),(12,4),(4,12),(12,12),(20,12),(20,4),(4,20)]):
    if label>48 and not a.acknowledge_mr_3d:continue
    if a.acknowledge_mr_cine and label in [45,47] and mode!='unsupported-label':continue
    for z in range(4,8):
        for y in range(y0,y0+4):
            for x in range(x0,x0+4):labels[x+nx*(y+ny*z)]=label
if mode=='empty':labels=bytearray(len(labels))
if mode=='invalid-label':labels[1+nx*(1+ny)]=99
header=header.replace('type: float','type: uchar')
if mode=='shift':
    old=re.search(r'^space origin: \((.*)\)$',header,re.M).group(1);v=list(map(float,old.split(',')));v[0]+=1
    header=header.replace('space origin: ('+old+')','space origin: ('+','.join(map(str,v))+')')
encoded=header.encode()+b'\n\n'+labels;(out/'labels.nrrd').write_bytes(encoded)
receipt={'schema':'heart-pretrained-cardiac-prediction-v1','status':'heart_not_detected' if mode=='empty' else 'predicted_unvalidated','model':'synthetic-five-box-fixture','source_volume_sha256':hashlib.sha256(source).hexdigest(),'labels_sha256':hashlib.sha256(encoded).hexdigest(),'device':a.device,'medical_accuracy_verified':False}
if a.acknowledge_mr_cine:receipt.update(profile='mr_cine_ventricles',input_mr_short_axis_cine_attested_by_caller=True)
if a.acknowledge_mr_3d:receipt.update(profile='mr_3d_whole_heart',input_mr_3d_whole_heart_attested_by_caller=True)
if mode=='bad-receipt':receipt['labels_sha256']='0'*64
(out/'prediction.json').write_text(json.dumps(receipt))
if mode=='mutate':(Path(a.weights)/'fixture.weights').write_text('changed')
raise SystemExit(2 if mode=='empty' else 0)
