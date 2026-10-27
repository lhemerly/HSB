#!/usr/bin/env python3
"""Check the experimental Vulkan runner rejects malformed inputs without output."""
import argparse,hashlib,json,os,shutil,struct,subprocess,tempfile
from pathlib import Path


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main(out,binary):
    out.mkdir(parents=True,exist_ok=False);exe=out/'shifted_vulkan';shutil.copy2(binary,exe);rows=[]
    with tempfile.TemporaryDirectory(prefix='hemo-centered-guard-') as name:
        tmp=Path(name);oversize=tmp/'oversized.f32'
        with oversize.open('wb') as f:f.truncate(256*1024*1024)
        data=bytearray(Path('data/direct-flow-validation/beltrami-v1/beltrami-16-91-cpu/initial.f32').read_bytes());data[:4]=struct.pack('<f',float('nan'))
        invalid=tmp/'nan.f32';invalid.write_bytes(data)
        for label,source,n,total,expected in [('oversized',oversize,16,91,'input population length'),('unsupported',tmp/'missing',17,91,'unsupported configuration'),('nan',invalid,16,91,'input shift not exact')]:
            target=out/label;stdout=out/(label+'.stdout');stderr=out/(label+'.stderr');cmd=[str(exe),str(source),str(n),str(total),'1','0.05',str(target)]
            with stdout.open('x') as o,stderr.open('x') as e:
                p=subprocess.Popen(cmd,stdout=o,stderr=e);_,status,usage=os.wait4(p.pid,0);p.returncode=os.waitstatus_to_exitcode(status)
            assert p.returncode!=0 and usage.ru_maxrss<128*1024
            failure=json.loads((target/'failure.json').read_text());assert failure['status']=='failed' and expected in failure['error']
            assert not any((target/f).exists() for f in ['shifted.f32','trial.f64','density.f64','velocity.f64','report.json'])
            rows.append({'name':label,'exit_code':p.returncode,'maximum_rss_kib':usage.ru_maxrss,'failure_sha256':sha(target/'failure.json'),'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)})
        target=out/'existing';target.mkdir();sentinel=target/'sentinel';sentinel.write_text('unchanged')
        stdout=out/'existing.stdout';stderr=out/'existing.stderr'
        with stdout.open('x') as o,stderr.open('x') as e:
            p=subprocess.run([str(exe),str(tmp/'missing'),'16','91','1','0.05',str(target)],stdout=o,stderr=e)
        assert p.returncode!=0 and sentinel.read_text()=='unchanged' and len(list(target.iterdir()))==1
        rows.append({'name':'existing_output','exit_code':p.returncode,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)})
    result={'schema':'hemo-centered-vulkan-guards-v1','passed':True,'binary_sha256':sha(exe),'script_sha256':sha(__file__),'checks':rows,'oversized_sparse_file_bytes':256*1024*1024,'clinical_acceptance':False}
    with (out/'guards.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({'passed':True,'checks':len(rows),'oversized_peak_rss_kib':rows[0]['maximum_rss_kib']}))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);p.add_argument('--binary',required=True,type=Path);a=p.parse_args();main(a.output,a.binary)
