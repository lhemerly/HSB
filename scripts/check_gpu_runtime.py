#!/usr/bin/env python3
"""Record visible GPU APIs without treating enumeration as a simulation test."""
import argparse
import ctypes as c
import json
import os
from pathlib import Path
import platform
import subprocess


def command(argv):
    try:
        result=subprocess.run(argv,capture_output=True,text=True,timeout=15)
        return {'argv':argv,'exit_code':result.returncode,'stdout':result.stdout[:8192],'stderr':result.stderr[:8192]}
    except (OSError,subprocess.TimeoutExpired) as error:
        return {'argv':argv,'error':str(error)}


def opencl_gpus():
    library=c.CDLL('libOpenCL.so.1')
    ptr=c.c_void_p;uint=c.c_uint;size=c.c_size_t;bits=c.c_ulonglong
    library.clGetPlatformIDs.argtypes=[uint,c.POINTER(ptr),c.POINTER(uint)]
    library.clGetPlatformIDs.restype=c.c_int
    library.clGetDeviceIDs.argtypes=[ptr,bits,uint,c.POINTER(ptr),c.POINTER(uint)]
    library.clGetDeviceIDs.restype=c.c_int
    library.clGetDeviceInfo.argtypes=[ptr,uint,size,ptr,c.POINTER(size)]
    library.clGetDeviceInfo.restype=c.c_int
    count=uint();error=library.clGetPlatformIDs(0,None,c.byref(count))
    if error==-1001:return []
    if error or count.value>32:raise RuntimeError(f'OpenCL platform enumeration failed: {error}, count={count.value}')
    platforms=(ptr*count.value)()
    if count.value and library.clGetPlatformIDs(count,platforms,None):raise RuntimeError('OpenCL platform list failed')
    output=[]
    for platform_id in platforms:
        n=uint();error=library.clGetDeviceIDs(platform_id,4,0,None,c.byref(n))  # CL_DEVICE_TYPE_GPU
        if error==-1:continue
        if error or n.value>32:raise RuntimeError(f'OpenCL GPU enumeration failed: {error}, count={n.value}')
        devices=(ptr*n.value)()
        if n.value and library.clGetDeviceIDs(platform_id,4,n,devices,None):raise RuntimeError('OpenCL GPU list failed')
        for device in devices:
            def info(code):
                length=size();error=library.clGetDeviceInfo(device,code,0,None,c.byref(length))
                if error or not 0<length.value<=8192:raise RuntimeError(f'OpenCL device property failed: {code}, {error}')
                data=c.create_string_buffer(length.value)
                if library.clGetDeviceInfo(device,code,length,data,None):raise RuntimeError('OpenCL device property read failed')
                return data.raw
            def string(code):return info(code).rstrip(b'\0').decode('utf-8',errors='replace')
            def integer(code):return int.from_bytes(info(code),'little')
            output.append({'name':string(0x102B),'vendor':string(0x102C),'driver':string(0x102D),
                           'device_version':string(0x102F),'device_type_bits':integer(0x1000),
                           'global_memory_bytes':integer(0x101F),'double_fp_config':integer(0x1032)})
    return output


def inspect():
    result={'schema':'heart-gpu-runtime-preflight-v1','system':platform.system(),'machine':platform.machine(),
            'device_nodes':{name:Path(name).exists() for name in ['/dev/dri','/dev/kfd']},
            'pci_amd':command(['lspci','-nnk','-d','1002:']),
            'vulkan':command(['vulkaninfo','--summary']),
            'numerical_execution_verified':False,
            'scope':'Hardware/API readiness only; no GPU simulation, CPU/GPU parity or performance acceptance. CPU software devices are excluded from the OpenCL GPU list.'}
    try:result['opencl_gpus']=opencl_gpus()
    except (OSError,RuntimeError) as error:result['opencl_gpus']=[];result['opencl_error']=str(error)
    result['status']='gpu_enumerated_numerics_unverified' if result['opencl_gpus'] else 'no_opencl_gpu_visible'
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('new_report',type=Path)
    args=parser.parse_args();os.umask(0o077);result=inspect()
    with args.new_report.open('x') as f:f.write(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print(json.dumps(result,indent=2))
    raise SystemExit(0 if result['opencl_gpus'] else 2)
