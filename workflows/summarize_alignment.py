#!/usr/bin/env python3
"""Summarize the recorded SAMtools coverage and primary-mapping scopes."""
import argparse
import json
from pathlib import Path
import re


def summarize(coverage, flagstat):
    total=covered=0
    weighted_depth=0.0
    for line in coverage.splitlines():
        if not line.strip() or line.startswith('#'):continue
        row=line.split('\t')
        length=int(row[2])-int(row[1])+1
        total+=length;covered+=int(row[4]);weighted_depth+=float(row[6])*length
    primary=mapped=None
    for line in flagstat.splitlines():
        m=re.match(r'(\d+) \+ (\d+) primary(?: mapped \(.*\))?$',line)
        if m:
            if 'mapped' in line:mapped=int(m[1])+int(m[2])
            else:primary=int(m[1])+int(m[2])
    if not total or primary is None or mapped is None:raise ValueError('Missing reference or primary-read counts')
    return dict(total_reference_bases=total,covered_bases=covered,coverage_percent=100*covered/total,
                mean_depth=weighted_depth/total,input_primary_reads=primary,primary_mapped_reads=mapped,
                primary_mapping_percent=100*mapped/primary if primary else None)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--coverage',required=True,type=Path);p.add_argument('--flagstat',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
    if a.out.exists():p.error('Use a new output file')
    result=summarize(a.coverage.read_text(),a.flagstat.read_text())
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
