#!/usr/bin/env python3
"""Fetch complete publisher-hashed cases; evaluation tensors are not decoded."""
import concurrent.futures
import hashlib
import json
from pathlib import Path
import shutil
import time
import urllib.error
import urllib.request

from fetch_aneug_assets import verify

MANIFEST = Path(__file__).with_name("pulsatile-multicase-assets.json")
ROOT = Path("data/pulsatile-multicase-validation")


def fetch(item, manifest):
    path=Path(item["local_path"])
    if path.is_absolute() or ".." in path.parts or not path.is_relative_to("data"):
        raise ValueError("invalid local asset path")
    expected={"bytes":item["bytes"],"sha256":item["sha256"],"git_blob_sha1":None}
    started=time.monotonic()
    if path.exists():
        digest=verify(path,expected)
        return {"case":item["case"],"reused":True,"sha256":digest,"seconds":time.monotonic()-started}
    path.parent.mkdir(parents=True,exist_ok=True)
    part=path.with_suffix(path.suffix+".part")
    url=f"https://huggingface.co/datasets/{manifest['dataset']}/resolve/{manifest['revision']}/{item['path']}?download=true"
    for attempt in range(4):
        start=part.stat().st_size if part.exists() else 0
        if start>item["bytes"]:raise ValueError("partial exceeds pinned size")
        if start==item["bytes"]:break
        headers={"User-Agent":"heart-public-research-fetcher/1"}
        if start:headers["Range"]=f"bytes={start}-"
        print(json.dumps({"case":item["case"],"event":"fetch","resume_byte":start,"attempt":attempt+1}),flush=True)
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers=headers),timeout=60) as response:
                if start:
                    if response.status!=206 or response.headers.get("Content-Range")!=f"bytes {start}-{item['bytes']-1}/{item['bytes']}":
                        raise ValueError("server did not honor exact pinned range")
                elif response.status!=200:raise ValueError("expected full response")
                received=start;last_report=start
                with part.open("ab" if start else "xb") as stream:
                    while chunk:=response.read(4*1024*1024):
                        received+=len(chunk)
                        if received>item["bytes"]:raise ValueError("asset exceeds pinned size")
                        stream.write(chunk)
                        if received-last_report>=256*1024*1024:
                            print(json.dumps({"case":item["case"],"event":"progress","bytes":received,"total":item["bytes"]}),flush=True)
                            last_report=received
            if part.stat().st_size!=item["bytes"]:raise OSError("incomplete asset response")
            break
        except (OSError,urllib.error.URLError) as error:
            if isinstance(error,urllib.error.HTTPError) and error.code not in (408,429,500,502,503,504):raise
            if attempt==3:raise
            print(json.dumps({"case":item["case"],"event":"retry","error_type":type(error).__name__}),flush=True)
            time.sleep(2**attempt)
    digest=verify(part,expected)
    part.rename(path)
    print(json.dumps({"case":item["case"],"event":"verified","sha256":digest}),flush=True)
    return {"case":item["case"],"reused":False,"sha256":digest,"seconds":time.monotonic()-started}


def main():
    manifest=json.loads(MANIFEST.read_text())
    missing=sum(x["bytes"] for x in manifest["files"] if not Path(x["local_path"]).exists())
    if shutil.disk_usage('.').free<2*missing+1_000_000_000:raise RuntimeError("insufficient download/archive space")
    results=[];failures=[]
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        futures={pool.submit(fetch,item,manifest):item["case"] for item in manifest["files"]}
        for future in concurrent.futures.as_completed(futures):
            try:results.append(future.result())
            except Exception as error:
                failures.append({"case":futures[future],"error_type":type(error).__name__,"message":str(error)})
    report={"manifest_sha256":hashlib.sha256(MANIFEST.read_bytes()).hexdigest(),"results":results,"failures":failures,
            "evaluation_tensors_decoded":False}
    ledger=ROOT/f"acquisition-{time.time_ns()}.json"
    with ledger.open('x') as stream:json.dump(report,stream,indent=2);stream.write('\n')
    print(json.dumps({"verified_cases":len(results),"failures":failures,"ledger":str(ledger)}),flush=True)
    if failures:raise SystemExit(1)


if __name__=="__main__":main()
