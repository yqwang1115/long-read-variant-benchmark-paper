#!/usr/bin/env python3
"""Recalculate depth losses/gains from a long-format metrics TSV.

Input columns: series, depth, status, f1_percent (as in the archived source data).
Missing observations are retained, without interpolation.
"""
import argparse
import csv
import json
from pathlib import Path
import sys
REPO=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(REPO/'src'))
from benchmark_metrics import ALL_SERIES,PRIMARY_SERIES,adjacent_gains,depth_response


def summarize(rows):
    depths=json.loads((REPO/'config/analysis.json').read_text())['depths']
    observations={s:{} for s in ALL_SERIES}
    seen=set()
    for row in rows:
        key=row['series'],int(row['depth'])
        if key in seen:raise ValueError('Duplicate series/depth: '+str(key))
        seen.add(key)
        if key[0] not in observations or key[1] not in depths:raise ValueError('Unknown series/depth: '+str(key))
        if row['status']=='complete':observations[key[0]][key[1]]=float(row['f1_percent'])/100
    results={}
    for scope,required in [('primary',PRIMARY_SERIES),('with_INDEL',ALL_SERIES)]:
        results[scope]={str(pp):depth_response(observations,required,pp) for pp in [1.0,0.5]}
    results['increments']=adjacent_gains(observations,depths)
    results['caller_0_5pp_depths']={s:depth_response({s:observations[s]},(s,),.5)['first_passing_tested_depth'] for s in PRIMARY_SERIES[1:]}
    return results


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--metrics',required=True,type=Path);p.add_argument('--out',required=True,type=Path);a=p.parse_args()
    if a.out.exists():p.error('Use a new output file')
    with a.metrics.open() as f:results=summarize(list(csv.DictReader(f,delimiter='\t')))
    a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(results,indent=2)+'\n')

if __name__=='__main__':main()
