#!/usr/bin/env python3
"""Run one benchmark condition using the manuscript's recorded commands.

Use --dry-run to inspect commands without creating files or launching tools.
Activate the stage-specific software environment before execution.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys

REPO = Path(__file__).resolve().parents[1]
PARAMETERS = json.loads((REPO / 'config/analysis.json').read_text())


def parse_args(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('task', choices=['kmers', 'align', 'read-qc', 'clair3', 'sv', 'sv-benchmark', 'small-benchmark', 'str', 'mosaic', 'mei'])
    p.add_argument('--platform', choices=['CycloneSEQ', 'ONT', 'HiFi'], default='CycloneSEQ')
    p.add_argument('--aligner', choices=['minimap2', 'winnowmap'], default='minimap2')
    p.add_argument('--depth', type=int, default=30)
    p.add_argument('--series', choices=['comparison', 'depth'], default='comparison')
    p.add_argument('--caller', choices=['cuteSV', 'Sniffles2', 'sawfish', 'SVDSS'])
    p.add_argument('--scope', choices=['whole-genome', 'CMRG'], default='whole-genome')
    p.add_argument('--ref', required=True)
    p.add_argument('--out', required=True, type=Path, help='New output directory; existing nonempty directories are rejected')
    p.add_argument('--threads', type=int, default=8)
    p.add_argument('--reads', nargs='+')
    for name in ['bam', 'repeat-kmers', 'model', 'clair3-prefix', 'fmd', 'truth', 'bed', 'query', 'sdf', 'catalog', 'xtea-code', 'repeat-library', 'repeatmasker', 'consensus']:
        p.add_argument('--'+name)
    p.add_argument('--mapq', type=int)
    p.add_argument('--auto-mult', type=float, help='Sniffles2 tuning only; omitted for main comparisons')
    p.add_argument('--grid-row', help='cuteSV 50x tuning run_id from config/cutesv_grid.tsv')
    p.add_argument('--refine', action='store_true', help='Whole-genome SV refinement; CMRG main endpoint is raw')
    p.add_argument('--dry-run', action='store_true')
    return p.parse_args(argv)


def plan(a):
    if a.threads < 1 or a.depth < 1:
        raise ValueError('Threads and depth must be positive')
    if a.task in ['clair3', 'sv']:
        if a.series == 'comparison' and a.depth not in PARAMETERS['comparison_depths']:
            raise ValueError('Main comparisons use 10x, 30x and 50x; select --series depth for the depth experiment')
        if a.series == 'depth' and (a.platform != 'CycloneSEQ' or a.aligner != 'minimap2' or a.depth not in PARAMETERS['depths']):
            raise ValueError('The depth experiment uses CycloneSEQ/minimap2 at the recorded depths')
    if a.task == 'mosaic' and a.depth != 30:
        raise ValueError('Mosaic analysis uses 30x')
    if a.refine and a.task != 'sv-benchmark':
        raise ValueError('--refine applies to sv-benchmark')
    if a.mapq is not None and a.mapq < 0:
        raise ValueError('MAPQ must be nonnegative')
    out = a.out.resolve()
    def need(*names):
        for name in names:
            if not getattr(a, name.replace('-', '_')):
                raise ValueError('--'+name+' is required for '+a.task)
    steps = []
    def command(*argv, stdout=None):
        step = {'commands': [[str(x) for x in argv]]}
        if stdout is not None: step['stdout'] = str(stdout)
        steps.append(step)
    def pipe(*commands):
        steps.append({'commands': [[str(x) for x in cmd] for cmd in commands]})
    def write(path, text): steps.append({'write': str(path), 'text': text})
    t, ref = str(a.threads), a.ref
    if a.task == 'kmers':
        command('meryl', 'count', 'k=15', 'output', out/'reference.meryl', ref)
        command('meryl', 'print', 'greater-than', 'distinct=0.9998', out/'reference.meryl', stdout=out/'repetitive_k15.txt')
    elif a.task == 'align':
        need('reads')
        preset = PARAMETERS['alignment'][a.aligner][a.platform]
        cmd = [a.aligner, '-t', t]
        if a.aligner == 'winnowmap':
            need('repeat-kmers'); cmd += ['-W', a.repeat_kmers]
        cmd += ['-ax', preset, '-Y', '--MD', ref] + a.reads
        pipe(cmd, ['samtools', 'sort', '-@', t, '-m', '3G', '-T', out/'sort_tmp', '-o', out/'alignment.bam', '-'])
        command('samtools', 'index', '-@', t, out/'alignment.bam')
        command('samtools', 'flagstat', '-@', t, out/'alignment.bam', stdout=out/'flagstat.txt')
        command('samtools', 'stats', '-@', t, out/'alignment.bam', stdout=out/'samtools_stats.txt')
        command('samtools', 'idxstats', out/'alignment.bam', stdout=out/'idxstats.tsv')
        command('samtools', 'coverage', '-o', out/'coverage.tsv', out/'alignment.bam')
    elif a.task == 'read-qc':
        need('reads')
        command('seqkit', 'stats', '-a', '-T', '-j', t, *a.reads, stdout=out/'seqkit.tsv')
        command('NanoPlot', '--fastq', *a.reads, '--threads', t, '--outdir', out/'NanoPlot', '--prefix', 'HG002.')
    elif a.task == 'clair3':
        need('bam', 'model', 'clair3-prefix')
        cfg = PARAMETERS['clair3'][a.platform]
        if Path(a.model).name != cfg['model']:
            raise ValueError('Expected Clair3 model '+cfg['model'])
        prefix = Path(a.clair3_prefix)/'bin'
        command('bash', prefix/'run_clair3.sh', '--bam_fn='+a.bam, '--ref_fn='+ref,
                '--threads='+t, '--platform='+cfg['platform'], '--model_path='+a.model,
                '--output='+str(out), '--sample_name=HG002',
                *['--'+key+'='+str(prefix/value) for key,value in {'python':'python','pypy':'pypy3','samtools':'samtools','whatshap':'whatshap','parallel':'parallel'}.items()],
                '--snp_min_af=0.08', '--indel_min_af='+str(cfg['indel_min_af']), '--min_mq=5', '--min_coverage=2', '--qual=2',
                '--var_pct_full='+str(cfg['var_pct_full']), '--ref_pct_full='+str(cfg['ref_pct_full']),
                '--var_pct_phasing='+str(cfg['var_pct_phasing']), '--remove_intermediate_dir')
        command(prefix/'tabix', '-f', '-p', 'vcf', out/'merge_output.vcf.gz')
    elif a.task in ['sv', 'mosaic']:
        need('bam')
        caller = 'Sniffles2' if a.task == 'mosaic' else a.caller
        if not caller: raise ValueError('--caller is required for sv')
        if a.series == 'depth' and (a.platform != 'CycloneSEQ' or a.aligner != 'minimap2' or a.depth not in PARAMETERS['depths']):
            raise ValueError('The depth series is CycloneSEQ/minimap2 at the recorded depths')
        if a.auto_mult is not None and (caller != 'Sniffles2' or a.task == 'mosaic'):
            raise ValueError('--auto-mult applies only to Sniffles2 germline tuning')
        if a.grid_row and caller != 'cuteSV': raise ValueError('--grid-row applies only to cuteSV')
        command('samtools', 'quickcheck', '-v', a.bam)
        if caller == 'cuteSV':
            support = PARAMETERS['cutesv_support_depth'].get(str(a.depth), 10) if a.series == 'depth' else (3 if a.depth == 10 else 10)
            cfg = dict(PARAMETERS['cutesv'][a.platform], min_support=support)
            mapq = a.mapq
            if a.grid_row:
                if (a.platform, a.aligner, a.depth) != ('CycloneSEQ', 'minimap2', 50):
                    raise ValueError('cuteSV tuning uses CycloneSEQ/minimap2/50x')
                with (REPO/'config/cutesv_grid.tsv').open() as f:
                    matches = [r for r in csv.DictReader(f,delimiter='\t') if r['run_id']==a.grid_row]
                if len(matches)!=1: raise ValueError('Unknown cuteSV tuning row')
                cfg.update(matches[0]); mapq = int(cfg['min_mapq'])
            cmd = ['cuteSV', a.bam, ref, out/'calls.vcf', out/'tmp', '-t', t, '-s', str(cfg['min_support']), '-l', '50', '--genotype', '-S', 'HG002']
            for key in ['max_cluster_bias_INS','diff_ratio_merging_INS','max_cluster_bias_DEL','diff_ratio_merging_DEL']:
                cmd += ['--'+key, str(cfg[key])]
            if mapq is not None: cmd += ['-q', str(mapq)]
            command(*cmd); command('bgzip', '-f', out/'calls.vcf'); command('tabix','-f','-p','vcf',out/'calls.vcf.gz')
        elif caller == 'Sniffles2':
            cmd = ['sniffles','--input',a.bam,'--vcf',out/'calls.vcf.gz','--snf',out/'calls.snf',
                   '--reference',ref,'--threads',t,'--sample-id','HG002','--minsvlen','50','--mapq',str(a.mapq if a.mapq is not None else 20)]
            if a.auto_mult is not None: cmd += ['--minsupport','auto','--minsupport-auto-mult',str(a.auto_mult)]
            if a.task == 'mosaic': cmd += ['--mosaic','--mosaic-af-min','0.05','--mosaic-af-max','0.20','--max-svlen-mosaic','50000']
            command(*cmd,'--allow-overwrite'); command('tabix','-f','-p','vcf',out/'calls.vcf.gz')
        elif caller == 'sawfish':
            command('sawfish','--threads',t,'discover','--bam',a.bam,'--ref',ref,'--min-indel-size','50','--output-dir',out/'discover','--clobber')
            command('sawfish','--threads',t,'joint-call','--sample',out/'discover','--ref',ref,'--output-dir',out/'joint_call','--clobber')
        else:
            need('fmd')
            command('run_svdss','-w',out/'svdss','-i',a.fmd,'-@',t,'-q','20','-p','0.98','-s','2','-l','50',ref,a.bam)
    elif a.task == 'sv-benchmark':
        need('truth','bed','query')
        query = a.query
        if a.caller in ['sawfish','SVDSS']:
            write(out/'sample.txt','HG002\n')
            command('bcftools','reheader','-s',out/'sample.txt','-o',out/'query.HG002.vcf.gz',query)
            command('tabix','-f','-p','vcf',out/'query.HG002.vcf.gz'); query = str(out/'query.HG002.vcf.gz')
        cmd = ['truvari','bench','-b',a.truth,'-c',query,'-o',out/'bench','-f',ref,'--includebed',a.bed,'--passonly']
        if a.scope == 'whole-genome': cmd += ['--pick','ac','-r','2000','-C','5000']
        command(*cmd)
        if a.refine:
            if a.scope != 'whole-genome': raise ValueError('Main CMRG endpoint is raw; use whole-genome refinement')
            command('truvari','refine','-a','mafft','-t',t,'-u','-f',ref,'-r',out/'bench/candidate.refine.bed','-m','--auto --thread '+t,out/'bench')
    elif a.task == 'small-benchmark':
        need('truth','bed','query','sdf')
        # The original experiment removes FORMAT/AD without changing alleles/GT.
        command('bcftools','annotate','-x','FORMAT/AD','-Oz','-o',out/'truth.noAD.vcf.gz',a.truth)
        command('bcftools','index','-t','-f',out/'truth.noAD.vcf.gz')
        # Match the original auxiliary chr20 stratum, alongside whole-genome evaluation.
        fai = Path(ref+'.fai')
        if fai.is_file():
            records=[line.split('\t') for line in fai.read_text().splitlines()]
            length=next((row[1] for row in records if row[0]=='chr20'),None)
            if length is None: raise ValueError('Reference index has no chr20')
            write(out/'chr20.bed','chr20\t0\t'+length+'\n')
        elif not a.dry_run:
            raise ValueError('Indexed GRCh38 FASTA is required')
        command('hap.py',out/'truth.noAD.vcf.gz',a.query,'-f',a.bed,'-r',ref,'-o',out/'happy','--engine=vcfeval',
                '--engine-vcfeval-template='+a.sdf,'--engine-vcfeval-path='+str(REPO/'workflows/rtg_limited.sh'),
                '--stratification-region=chr20:'+str(out/'chr20.bed'),
                '--threads='+t,'--pass-only','--preprocess-truth','--bcftools-norm')
    elif a.task == 'str':
        need('bam','catalog')
        dataset = {'CycloneSEQ':'cyclone','ONT':'ont','HiFi':'hifi'}[a.platform]
        prefix = out/f'HG002.{dataset}.GRCh38.{a.aligner}.{a.depth}x.trgt'
        command('trgt','genotype','--genome',ref,'--reads',a.bam,'--repeats',a.catalog,'--output-prefix',str(prefix)+'.raw',
                '--sample-name',f'HG002.{dataset}.GRCh38.{a.aligner}.{a.depth}x','--karyotype','XY','--threads',t,'--preset','wgs','--disable-bam-output','-O','z')
        command('bcftools','sort','-Oz','-o',str(prefix)+'.sorted.vcf.gz',str(prefix)+'.raw.vcf.gz')
        command('tabix','-f','-p','vcf',str(prefix)+'.sorted.vcf.gz')
    elif a.task == 'mei':
        need('bam','xtea-code','repeat-library','repeatmasker','consensus')
        if a.depth != 30: raise ValueError('MEI analysis uses 30x')
        dataset = {'CycloneSEQ':'cyclone','ONT':'ont','HiFi':'hifi'}[a.platform]
        sample = f'HG002.{dataset}.GRCh38.{a.aligner}.30x'
        write(out/'sample_ids.txt',sample+'\n'); write(out/'bam_list.tsv',sample+'\t'+a.bam+'\n')
        command(sys.executable,Path(a.xtea_code)/'gnrt_pipeline_local_long_read_v38.py',
                '-i',out/'sample_ids.txt','-b',out/'bam_list.tsv','-p',out/'xtea_work','-o',out/'submit.sh',
                '--xtea',str(Path(a.xtea_code))+'/', '-n',t,'-m','64','-t','120:00','-r',ref,
                '--rmsk',a.repeatmasker,'--cns',a.consensus,'--rep',a.repeat_library.rstrip('/')+'/',
                '--min','4000','-f','31','-y','15','--clean')
        command('bash',out/'xtea_work'/sample/'run_xTEA_pipeline.sh')
    return steps


def execute(a, steps):
    out = a.out.resolve()
    if out.exists() and any(out.iterdir()): raise ValueError('Use a new or empty output directory: '+str(out))
    out.mkdir(parents=True,exist_ok=True)
    (out/'tmp').mkdir(exist_ok=True)
    (out/'commands.json').write_text(json.dumps(steps,indent=2)+'\n')
    if a.task == 'clair3':
        version = subprocess.check_output(['bash', str(Path(a.clair3_prefix)/'bin/run_clair3.sh'), '--version'],stderr=subprocess.STDOUT,text=True)
        if not re.search(r'\b1\.0\.4\b',version): raise ValueError('Clair3 1.0.4 is required')
    with (out/'workflow.log').open('ab') as log:
        for step in steps:
            if 'write' in step:
                Path(step['write']).write_text(step['text']);continue
            stream = open(step['stdout'],'wb') if 'stdout' in step else None
            procs = []
            try:
                for i, cmd in enumerate(step['commands']):
                    p = subprocess.Popen(cmd,stdin=procs[-1].stdout if procs else None,
                        stdout=subprocess.PIPE if i<len(step['commands'])-1 else (stream or log),stderr=log)
                    if procs: procs[-1].stdout.close()
                    procs.append(p)
                codes = [p.wait() for p in procs]
                if any(codes): raise RuntimeError('Command failed; see '+str(out/'workflow.log'))
            finally:
                if stream: stream.close()
                for p in procs:
                    if p.poll() is None: p.terminate();p.wait()
    if a.task == 'clair3':
        for name in ['log','run_clair3.log']:
            p=out/name
            if p.is_file() and re.search(r'Traceback \(most recent call last\)|Error loading|Failed to load|\[ERROR\]|\[E::|parallel:.*failed|Segmentation fault|Killed',p.read_text(errors='replace')):
                raise RuntimeError('Internal Clair3 failure in '+str(p))
        prefix=Path(a.clair3_prefix)/'bin'
        contigs=subprocess.check_output([str(prefix/'tabix'),'-l',str(out/'merge_output.vcf.gz')],text=True).splitlines()
        if not all('chr'+str(i) in contigs for i in range(1,23)):raise RuntimeError('Missing autosomes in Clair3 output')
        (out/'call.done').write_text('Clair3 1.0.4\n')
    if a.refine and not (out/'bench/phab_bench/summary.json').is_file():
        raise RuntimeError('Refinement did not produce phab_bench/summary.json')
    (out/'workflow.done').write_text('complete\n')


def main():
    a = parse_args()
    try:
        steps = plan(a)
        for step in steps:
            if 'write' in step:
                print('# write '+step['write']);continue
            text = ' | '.join(shlex.join(cmd) for cmd in step['commands'])
            if 'stdout' in step: text += ' > '+shlex.quote(step['stdout'])
            print(text,flush=True)
        if not a.dry_run: execute(a,steps)
    except (ValueError,RuntimeError,OSError,subprocess.CalledProcessError) as e:
        sys.exit(str(e))

if __name__ == '__main__': main()
