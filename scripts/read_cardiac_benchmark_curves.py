#!/usr/bin/env python3
"""Read selected published curves from bounded cached ZIP ranges; never extract paths."""
import argparse
import hashlib
import io
import json
import pickle
from pathlib import Path
import re
import zipfile

import numpy as np

TOTAL=23180741494
URL='https://zenodo.org/records/14260459/files/benchmark_article_data.zip'


class CachedRanges(io.RawIOBase):
    def __init__(self,root):
        self.pos=0;self.ranges=[]
        for stem,offset,length in [('curves',0,904573),('central',23179555897,1185499),('tail',23180610422,131072)]:
            data=(root/f'cardiac-benchmark-{stem}.bin').read_bytes();assert len(data)==length
            headers=(root/f'cardiac-benchmark-{stem}.headers').read_text()
            assert re.search(rf'content-range: bytes {offset}-{offset+length-1}/{TOTAL}',headers,re.I)
            self.ranges.append((offset,data))
    def seek(self,n,w=0):self.pos=n if w==0 else self.pos+n if w==1 else TOTAL+n;return self.pos
    def tell(self):return self.pos
    def read(self,n=-1):
        n=TOTAL-self.pos if n<0 else min(n,TOTAL-self.pos)
        if n<=0:return b''
        for offset,data in self.ranges:
            if offset<=self.pos and self.pos+n<=offset+len(data):
                result=data[self.pos-offset:self.pos-offset+n];self.pos+=n;return result
        raise ValueError('uncached archive range requested')


class NumericPickle(pickle.Unpickler):
    @staticmethod
    def scalar(dtype,data):
        if dtype.kind not in 'fiub' or dtype.itemsize>8:raise ValueError('unsupported scalar dtype')
        return np._core.multiarray.scalar(dtype,data)
    def find_class(self,module,name):
        allowed={('numpy','ndarray'):np.ndarray,('numpy','dtype'):np.dtype,
                 ('numpy.core.multiarray','_reconstruct'):np._core.multiarray._reconstruct,
                 ('numpy._core.multiarray','_reconstruct'):np._core.multiarray._reconstruct,
                 ('numpy.core.multiarray','scalar'):self.scalar,
                 ('numpy._core.multiarray','scalar'):self.scalar}
        if (module,name) not in allowed:raise ValueError('unsupported pickle global: '+module+'.'+name)
        return allowed[module,name]
    def persistent_load(self,pid):raise ValueError('persistent pickle references disabled')


def numeric(value,depth=0):
    assert depth<10
    if isinstance(value,np.ndarray):
        assert value.dtype.kind=='f' and value.dtype.itemsize==8 and value.size<=10000 and np.isfinite(value).all()
        return value.tolist()
    if isinstance(value,dict):
        assert len(value)<=30 and all(type(k) is str and len(k)<100 for k in value)
        return {k:numeric(v,depth+1) for k,v in value.items()}
    if isinstance(value,(tuple,list)):
        assert len(value)<=10000;return [numeric(v,depth+1) for v in value]
    if isinstance(value,np.generic):return numeric(value.item(),depth+1)
    if type(value) in [float,int]:assert np.isfinite(value);return value
    if type(value) is str:assert len(value)<1000;return value
    if value is None:return None
    raise ValueError('non-numeric benchmark object')


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('cache_root',type=Path);p.add_argument('new_output',type=Path);a=p.parse_args();a.new_output.mkdir(mode=0o700)
    cache=CachedRanges(a.cache_root);records=[]
    with zipfile.ZipFile(cache) as z:
        assert len(z.infolist())==5803
        names=[n for n in z.namelist() if n.startswith('benchmark_article_data/results_time_curves/data/monoventricular_nonblinded_step_1_') and n.endswith(('.pkl','.pickle'))]
        assert len(names)==11
        for name in ['benchmark_article_data/README.md','benchmark_article_data/results_time_curves/figures.py',*names]:
            info=z.getinfo(name);assert info.file_size<100000 and info.compress_size<100000
            raw=z.read(name) # zipfile checks the entry CRC; extraction paths are never used.
            target=a.new_output/Path(name).name
            if name in names:
                data=numeric(NumericPickle(io.BytesIO(raw)).load());target=target.with_suffix('.json');target.write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
                print(json.dumps({'name':Path(name).name,'keys':list(data),'time_count':len(data.get('time',[]))}))
            else:target.write_bytes(raw)
            records.append({'archive_path':name,'bytes':len(raw),'compressed_bytes':info.compress_size,'crc32':info.CRC,'sha256':hashlib.sha256(raw).hexdigest(),'output':target.name,'output_sha256':hashlib.sha256(target.read_bytes()).hexdigest()})
    result={'schema':'heart-cardiac-benchmark-partial-archive-v1','url':URL,'archive_bytes':TOTAL,'published_md5_unverified':'75602be4777c4ca2262c2bcfd2134b15','ranges':[{'offset':o,'bytes':len(b),'sha256':hashlib.sha256(b).hexdigest()} for o,b in cache.ranges],'entries':records,'scope':'HTTP ranges and per-entry ZIP CRC checked; full published archive MD5 not checked; restricted NumPy-array decoder, no arbitrary globals or external references'}
    (a.new_output/'manifest.json').write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':main()
