#!/usr/bin/env python3
"""Write the main GRCh38 chr1–22/X/Y ACGT-only concordance mask."""
import argparse
import json
from pathlib import Path
import re
import pysam


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ref',required=True)
    p.add_argument('--out',required=True,type=Path)
    a=p.parse_args()
    if a.out.exists():p.error('Use a new output BED')
    counts={}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with pysam.FastaFile(a.ref) as ref, a.out.open('w') as out:
        full_reference_bp=sum(ref.lengths)
        for chrom in ['chr'+str(i) for i in range(1,23)]+['chrX','chrY']:
            counts[chrom]=0
            for match in re.finditer('[ACGT]+',ref.fetch(chrom).upper()):
                out.write(f'{chrom}\t{match.start()}\t{match.end()}\n')
                counts[chrom]+=match.end()-match.start()
    a.out.with_suffix(a.out.suffix+'.json').write_text(json.dumps(dict(
        full_reference_bp=full_reference_bp,callable_bp=sum(counts.values()),
        callable_bp_by_contig=counts,het_exemption=False),indent=2)+'\n')

if __name__=='__main__':main()
