#!/usr/bin/env python3
"""Recover an exact archived subset from FASTQ using its read-ID list.

Retains full four-line FASTQ records. Does not trim, re-basecall, or resample.
The destination is atomically published only if every requested ID occurs once.
"""
import argparse,gzip,os,tempfile
from pathlib import Path

def opener(path,mode):return gzip.open(path,mode) if str(path).endswith('.gz') else open(path,mode)
def select(ids_path,inputs,output):
    with opener(ids_path,'rt') as f:
        requested=[l.strip() for l in f if l.strip()]
    wanted=set(requested)
    if len(wanted)!=len(requested):raise ValueError('Duplicate requested read identifiers')
    if not wanted:raise ValueError('Empty read identifier list')
    output=Path(output);output.parent.mkdir(parents=True,exist_ok=True)
    if output.exists():raise FileExistsError(str(output))
    fd,tmp=tempfile.mkstemp(prefix='.'+output.name+'.',suffix='.gz' if str(output).endswith('.gz') else '.fastq',dir=str(output.parent));os.close(fd)
    seen=set();bases=0
    try:
        with opener(tmp,'wt') as out:
            for path in inputs:
                with opener(path,'rt') as f:
                    while True:
                        h=f.readline()
                        if not h:break
                        seq=f.readline();plus=f.readline();qual=f.readline()
                        if not h.startswith('@') or not plus.startswith('+') or not qual or len(seq.rstrip('\r\n'))!=len(qual.rstrip('\r\n')):
                            raise ValueError('Malformed four-line FASTQ record in '+str(path))
                        rid=h[1:].split()[0]
                        if rid in wanted:
                            if rid in seen:raise ValueError('Repeated selected read in FASTQ: '+rid)
                            seen.add(rid);out.write(h+seq+plus+qual);bases+=len(seq.rstrip('\r\n'))
        if seen!=wanted:raise ValueError('Missing '+str(len(wanted-seen))+' requested reads')
        os.replace(tmp,output)
    finally:
        if os.path.exists(tmp):os.unlink(tmp)
    return {'reads':len(seen),'bases':bases,'output':str(output)}
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--ids',required=True,type=Path);p.add_argument('--fastq',required=True,nargs='+',type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args();print(select(a.ids,a.fastq,a.out))
