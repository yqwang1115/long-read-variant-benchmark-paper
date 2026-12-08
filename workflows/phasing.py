#!/usr/bin/env python3
"""Frozen-input rerun of 18 conditions; original phase commands retained."""
import argparse
import concurrent.futures
import csv
import datetime
import gzip
import hashlib
import json
import os
from pathlib import Path
import shlex
import socket
import subprocess
import sys

import pysam

REPO = Path(__file__).resolve().parents[1]
ROOT = None
PYTHON = sys.executable
LP, WH, BCF = 'longphase', 'whatshap', 'bcftools'
INPUT_INVENTORY = None
TRUTH_ROOT = TRUTH = BED = COMMON = None


def now():
    return datetime.datetime.now(datetime.timezone(datetime.timedelta(hours=8))).isoformat()


def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + '.tmp')
    tmp.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n')
    tmp.replace(path)


def tsv(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def table(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def capture(cmd):
    return subprocess.check_output([str(s) for s in cmd], text=True, stderr=subprocess.STDOUT).strip()


def run(cmd, log, timed=False):
    cmd = [str(s) for s in cmd]
    log = Path(log)
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.with_suffix(log.suffix + '.commands.jsonl').open('a') as f:
        f.write(json.dumps(dict(time=now(), host=socket.gethostname(), job=os.getenv('SLURM_JOB_ID'), command=cmd)) + '\n')
    print(now(), shlex.join(cmd), flush=True)
    with log.open('a') as f:
        f.write('\n%s %s\n' % (now(), shlex.join(cmd)))
        f.flush()
        if timed:
            cmd = ['/usr/bin/time', '-v', '-o', str(log.with_suffix('.resources.txt'))] + cmd
        subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=True)


def count(path):
    return int(capture([BCF, 'index', '-n', path]))


def validate_header(path, row):
    with pysam.VariantFile(str(path)) as v:
        header = str(v.header)
        assert '##clair3_version=1.0.4\n' in header, path
        assert '--model_path=' + row['model_path'] in header, path
        assert list(v.header.samples) == ['HG002'], (path, list(v.header.samples))


def manifest():
    return json.loads((ROOT / 'manifests/inputs.json').read_text())['conditions']


def row_at(task):
    rows = manifest()
    assert 1 <= task <= len(rows)
    return rows[task-1]


def suffix(row):
    return Path(row['dataset']) / ('GRCh38_' + row['mapper']) / row['depth']


def tag(row):
    return 'HG002.%s.GRCh38.%s.%s' % (row['dataset'], row['mapper'], row['depth'])


def prepared(row):
    return ROOT / 'prepared_inputs' / suffix(row) / (tag(row) + '.Clair3_1.0.4.het_biallelic_snps.vcf.gz')


def phase_path(method, row):
    stem = tag(row) + ('.LongPhase.vcf.gz' if method == 'LongPhase' else '.Clair3_1.0.4.WhatsHap.phased.vcf.gz')
    return ROOT / 'results' / method / suffix(row) / stem


def save_done(path, **kwargs):
    dump(path, dict(finished_at=now(), host=socket.gethostname(), job_id=os.getenv('SLURM_JOB_ID'), **kwargs))


def freeze():
    assert not (ROOT / 'manifests/inputs.json').exists(), 'Inputs already frozen'
    rows = table(INPUT_INVENTORY)
    assert len(rows) == 18
    expected={(d,m,str(depth)+'x') for d in ['cyclone','ont','hifi'] for m in ['minimap2','winnowmap'] for depth in [10,30,50]}
    assert {(r['dataset'],r['mapper'],r['depth']) for r in rows} == expected
    models={'cyclone':'r941_prom_sup_g5014','ont':'r1041_e82_400bps_sup_v500','hifi':'hifi_revio'}
    assert all(r['new_model']==models[r['dataset']] for r in rows)
    conditions = []
    for i, r in enumerate(rows, 1):
        p = Path(r['new_vcf'])
        with pysam.VariantFile(str(p)) as f:
            h = str(f.header)
        cmd = next(l.split('=', 1)[1] for l in h.splitlines() if l.startswith('##cmdline='))
        args = dict(x[2:].split('=', 1) for x in shlex.split(cmd) if x.startswith('--') and '=' in x)
        assert '##clair3_version=1.0.4\n' in h
        assert Path(args['model_path']).name == r['new_model']
        s = dict(task_id=i, dataset=r['dataset'], mapper=r['mapper'], depth=r['depth'],
                 caller_version='1.0.4', model=r['new_model'], model_path=args['model_path'], expected_snps=int(r['expected_snps']),
                 vcf=str(p), vcf_bytes=p.stat().st_size, bam=r.get('bam') or args['bam_fn'],
                 calling_reference=r.get('calling_reference') or args['ref_fn'], phasing_reference=str(REF),
                 sv_vcf=r['reusable_sv_vcf'], vcf_header_sha256=hashlib.sha256(h.encode()).hexdigest())
        for name in ['vcf', 'bam', 'sv_vcf']:
            q = Path(s[name])
            assert q.is_file() and q.stat().st_size > 0
            s[name + '_mtime_ns'] = q.stat().st_mtime_ns
            s[name + '_bytes'] = q.stat().st_size
        for q in [Path(str(p)+'.tbi'), Path(s['bam']+'.bai'), REF, Path(str(REF)+'.fai'), TRUTH, Path(str(TRUTH)+'.tbi'), BED]:
            assert q.is_file() and q.stat().st_size > 0, q
        s['source_records'] = count(p)
        with pysam.AlignmentFile(s['bam'], 'rb') as bam:
            s['bam_header_sha256'] = hashlib.sha256(str(bam.header).encode()).hexdigest()
            s['bam_autosomes'] = [x for x in bam.references if x in ['chr'+str(i) for i in range(1, 23)]]
        assert len(s['bam_autosomes']) == 22
        conditions.append(s)
    def fingerprints(r):
        r['vcf_sha256'] = digest(r['vcf'])
        r['sv_vcf_sha256'] = digest(r['sv_vcf'])
        r['bam_index_sha256'] = digest(r['bam']+'.bai')
        return r
    with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
        conditions = list(pool.map(fingerprints, conditions))
    lp_version = subprocess.run([LP], text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert lp_version.returncode in [0,1]
    versions = dict(whatshap=capture([WH, '--version']), bcftools=capture([BCF, '--version']),
                    longphase=lp_version.stdout.strip(), python=sys.version, pysam=pysam.__version__)
    assert versions['whatshap'] == '2.8'
    assert 'Version: 2.0.2' in versions['longphase']
    ref_hash = digest(REF)
    calling_refs = set(r['calling_reference'] for r in conditions)
    ref_checks = {p: digest(p) for p in calling_refs}
    assert all(h == ref_hash for h in ref_checks.values()), 'Reference sequence files differ'
    all_input = dict(created_at=now(), conditions=conditions, versions=versions,
        reference_sha256=ref_hash, calling_reference_sha256=ref_checks,
        truth_sha256=digest(TRUTH), benchmark_bed_sha256=digest(BED),
        binaries_sha256={s:digest(s) for s in [LP, WH, BCF]},
        bam_integrity_scope='path/stat, header and index fingerprint; no full multi-TB BAM hash',
        phase_design='Original commands retained: LongPhase het biallelic SNP + existing SV; WhatsHap full merge VCF, default SNP phasing; no new PASS filter',
        evaluation_design='Exact REF/ALT intersection of truth and all 18 new het biallelic SNP inputs; same autosomal BED; evaluate existing phase assignments on shared markers')
    dump(ROOT / 'manifests/inputs.json', all_input)
    tsv(ROOT / 'manifests/conditions.tsv', conditions)
    print('FROZEN', len(conditions), 'conditions', flush=True)


def check_inputs(row):
    for k in ['vcf', 'bam', 'sv_vcf']:
        s = Path(row[k]).stat()
        assert s.st_size == row[k+'_bytes'] and s.st_mtime_ns == row[k+'_mtime_ns'], 'Input changed: '+row[k]


def prepare(task):
    r = row_at(task)
    check_inputs(r)
    out = prepared(r)
    out.parent.mkdir(parents=True, exist_ok=True)
    done = out.parent / 'prepare.done.json'
    if done.exists():
        assert Path(str(out)+'.tbi').is_file()
        validate_header(out, r)
        return
    tmp = out.with_name(out.name + '.tmp.vcf.gz')
    run([BCF, 'view', '--threads', '4', '-m2', '-M2', '-v', 'snps', '-g', 'het', '-Oz', '-o', tmp, r['vcf']], out.parent/'prepare.log')
    run([BCF, 'index', '-t', '-f', tmp], out.parent/'prepare.log')
    tmp.replace(out)
    Path(str(tmp)+'.tbi').replace(Path(str(out)+'.tbi'))
    validate_header(out, r)
    n = count(out)
    assert n > 1000000
    assert n == r['expected_snps'], (n, r['expected_snps'])
    save_done(done, input=r['vcf'], input_sha256=r['vcf_sha256'], output=str(out), snps=n, output_sha256=digest(out))


def build_common():
    outdir = COMMON.parent
    outdir.mkdir(parents=True, exist_ok=True)
    done = outdir / 'common.done.json'
    if done.exists():
        assert count(COMMON) == json.loads(done.read_text())['common_markers']
        return
    truth = outdir / 'GIABv5.0q.autosomes.het_snps.vcf.gz'
    log = outdir / 'build.log'
    run([BCF, 'view', '-m2', '-M2', '-v', 'snps', '-g', 'het', '-R', BED, '-Oz', '-o', truth, TRUTH], log)
    run([BCF, 'index', '-t', '-f', truth], log)
    inputs = [truth]
    for r in manifest():
        assert (prepared(r).parent/'prepare.done.json').exists()
        out = outdir/'prepared_inputs'/suffix(r)/(tag(r)+'.benchmark.het_snps.vcf.gz')
        out.parent.mkdir(parents=True, exist_ok=True)
        run([BCF, 'view', '-m2', '-M2', '-v', 'snps', '-g', 'het', '-R', BED, '-Oz', '-o', out, prepared(r)], log)
        run([BCF, 'index', '-t', '-f', out], log)
        inputs.append(out)
    tmp = COMMON.with_name(COMMON.name+'.tmp.vcf.gz')
    run([BCF, 'isec', '-n', '=19', '-w1', '-Oz', '-o', tmp]+inputs, log)
    run([BCF, 'index', '-t', '-f', tmp], log)
    tmp.replace(COMMON)
    Path(str(tmp)+'.tbi').replace(Path(str(COMMON)+'.tbi'))
    n = count(COMMON)
    with pysam.VariantFile(str(COMMON)) as v:
        chromosomes = set()
        truth_phased = 0
        for rec in v:
            assert rec.contig in ['chr'+str(i) for i in range(1,23)]
            assert len(rec.ref)==1 and len(rec.alts)==1 and len(rec.alts[0])==1
            gt = rec.samples[0]['GT']
            assert sorted(gt)==[0,1]
            truth_phased += bool(rec.samples[0].phased)
            chromosomes.add(rec.contig)
    assert len(chromosomes)==22 and n>1000000
    save_done(done, common_markers=n, truth_phased_records=truth_phased, definition='exact CHROM/POS/REF/ALT intersection; truth + all 18 new heterozygous biallelic SNP inputs; autosomal benchmark BED', output=str(COMMON), output_sha256=digest(COMMON), chromosomes=sorted(chromosomes))


def phase(method, task):
    r = row_at(task)
    check_inputs(r)
    assert (prepared(r).parent/'prepare.done.json').exists()
    out = phase_path(method, r)
    out.parent.mkdir(parents=True, exist_ok=True)
    done = out.parent/'phase.done.json'
    log = out.parent/'phase.log'
    if done.exists():
        validate_header(out, r)
        assert count(out)==json.loads(done.read_text())['output_records']
        return
    if method == 'LongPhase':
        mode = '--pb' if r['dataset']=='hifi' else '--ont'
        prefix = out.parent/(tag(r)+'.LongPhase')
        threads = os.getenv('SLURM_CPUS_PER_TASK', '16')
        run([LP, 'phase', '-s', prepared(r), '--sv-file', r['sv_vcf'], '-b', r['bam'], '-r', REF, mode, '-t', threads, '-o', prefix], log, timed=True)
        raw = Path(str(prefix)+'.vcf')
        sv = Path(str(prefix)+'_SV.vcf')
        assert raw.is_file() and raw.stat().st_size and sv.is_file() and sv.stat().st_size
        run([BCF, 'view', '--threads', '4', '-Oz', '-o', out, raw], log)
        expected = count(prepared(r))
    else:
        run([WH, 'phase', '--ignore-read-groups', '--tag', 'PS', '--reference', REF, '-o', out, r['vcf'], r['bam']], log, timed=True)
        expected = r['source_records']
    run([BCF, 'index', '-t', '-f', out], log)
    validate_header(out, r)
    actual = count(out)
    assert actual==expected, (method, tag(r), actual, expected)
    save_done(done, method=method, dataset=r['dataset'], mapper=r['mapper'], depth=r['depth'],
              input_vcf=r['vcf'], input_sha256=r['vcf_sha256'], model=r['model'],
              caller_version='1.0.4', output=str(out), output_records=actual, output_sha256=digest(out))


def evaluate(method, task):
    r = row_at(task)
    assert (phase_path(method, r).parent/'phase.done.json').exists()
    cm = json.loads((COMMON.parent/'common.done.json').read_text())
    outdir = ROOT/'evaluation'/method/suffix(r)
    outdir.mkdir(parents=True, exist_ok=True)
    done = outdir/'evaluation.done.json'
    if done.exists():
        return
    base = outdir/(tag(r)+'.'+method+'.common_markers')
    query = Path(str(base)+'.phased.vcf.gz')
    blocks = Path(str(base)+'.blocks.tsv')
    switch = Path(str(base)+'.switch_errors.bed')
    pairs = Path(str(base)+'.pairwise.tsv')
    corrected = Path(str(base)+'.corrected_n50.tsv')
    log = outdir/'evaluation.log'
    run([BCF,'isec','-n','=2','-w1','-Oz','-o',query,phase_path(method,r),COMMON],log)
    run([BCF,'index','-t','-f',query],log)
    n = count(query)
    assert n==cm['common_markers'], (method,tag(r),n,cm['common_markers'])
    run([WH,'stats','--only-snvs','--tsv',str(base)+'.stats.tsv','--block-list',blocks,query],log)
    run([WH,'compare','--ignore-sample-name','--only-snvs','--names','GIAB_v5.0q,'+method,
        '--tsv-pairwise',pairs,'--tsv-multiway',str(base)+'.multiway.tsv',
        '--switch-error-bed',switch,'--longest-block-tsv',str(base)+'.longest_block.tsv',COMMON,query],log)
    run([PYTHON,REPO/'src/corrected_n50.py','--blocks',blocks,'--switch-bed',switch,'--out',corrected],log)
    cr = table(corrected)[0]
    assert int(cr['raw_span_bp'])==int(cr['corrected_span_bp'])
    assert int(cr['corrected_n50_bp'])<=int(cr['raw_n50_bp'])
    pw = table(pairs)
    assert len(pw)==22, (method,tag(r),len(pw))
    save_done(done, method=method,dataset=r['dataset'],mapper=r['mapper'],depth=r['depth'],
        common_marker_query_records=n,query=str(query),truth=str(COMMON),
        prefix=str(base),caller_version='1.0.4',model=r['model'])


def sv_stats(row):
    sv = phase_path('LongPhase',row).parent/(tag(row)+'.LongPhase_SV.vcf')
    def canonical(gt):
        return tuple(sorted(-1 if x is None else x for x in (gt or ())))
    def counts(path):
        n=het=phased=0
        records={}
        with pysam.VariantFile(str(path)) as v:
            for rec in v:
                n+=1
                sample=rec.samples[0]
                gt=sample.get('GT')
                key=(rec.contig,rec.pos,rec.id,rec.ref,rec.alts)
                assert key not in records
                records[key]=(canonical(gt),bool(sample.phased))
                if gt and len(gt)==2 and None not in gt and gt[0]!=gt[1]:
                    het+=1
                    phased+=bool(sample.phased)
        return n,het,phased,records
    old=counts(row['sv_vcf'])
    new=counts(sv)
    assert new[0]==old[0] and set(new[3])==set(old[3]), 'SV records or alleles changed: '+tag(row)
    changes=[]
    input_het_phased=0
    for key,(gt,phased) in new[3].items():
        prior=old[3][key][0]
        if (len(prior)==2 and -1 not in prior and prior[0]!=prior[1]
                and len(gt)==2 and -1 not in gt and gt[0]!=gt[1] and phased):
            input_het_phased+=1
        if prior!=gt:
            changes.append(dict(chromosome=key[0],position=key[1],id=key[2],
                input_genotype='/'.join(map(str,prior)),output_genotype='/'.join(map(str,gt)),output_phased=phased))
    changed_path=sv.parent/'sv_genotype_changes.tsv'
    with changed_path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=['chromosome','position','id','input_genotype','output_genotype','output_phased'],delimiter='\t')
        w.writeheader()
        w.writerows(changes)
    return dict(dataset=row['dataset'],platform={'cyclone':'CycloneSEQ','ont':'ONT','hifi':'HiFi'}[row['dataset']],
        mapper=row['mapper'],depth=row['depth'],sv_records=new[0],heterozygous_svs=new[1],phased_svs=new[2],
        phased_rate=new[2]/new[1] if new[1] else None,phased_rate_pct=100*new[2]/new[1] if new[1] else None,
        source_heterozygous_svs=old[1],genotype_changed_records=len(changes),
        input_heterozygous_phased_svs=input_het_phased,
        input_heterozygous_phased_rate=input_het_phased/old[1] if old[1] else None,
        genotype_changes_tsv=str(changed_path),input_sv_vcf=row['sv_vcf'],phased_sv_vcf=str(sv),
        definition='legacy-compatible: phased heterozygous GT / heterozygous GT in LongPhase output; separate source-heterozygote denominator also reported; not truth phase-orientation accuracy')


def summarize():
    from importlib.util import spec_from_file_location, module_from_spec
    spec=spec_from_file_location('previous_aggregation',REPO/'workflows/phase_aggregate.py')
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    rows=[]
    for method in ['LongPhase','WhatsHap']:
        for r in manifest():
            d=json.loads((ROOT/'evaluation'/method/suffix(r)/'evaluation.done.json').read_text())
            base=d.pop('prefix')
            d.update(mod.aggregate_pairwise(base+'.pairwise.tsv'))
            d.update(table(base+'.corrected_n50.tsv')[0])
            d['phased_fraction']=d['covered_variants']/d['common_marker_query_records']
            assert d['chromosomes_compared']==22
            assert d['blockwise_diff_genotypes']==0
            rows.append(d)
    assert len(rows)==36
    fields=list(dict.fromkeys(k for r in rows for k in r))
    rows=[{k:r.get(k,'') for k in fields} for r in rows]
    tsv(ROOT/'summary/common_marker_corrected_n50_summary.tsv',rows)
    sv=[sv_stats(r) for r in manifest()]
    tsv(ROOT/'summary/longphase_sv_cophasing_summary.tsv',sv)
    keys=[r for r in rows if r['depth']=='30x' and r['mapper']=='minimap2']
    tsv(ROOT/'summary/30x_minimap2_key_results.tsv',keys)
    cm=json.loads((COMMON.parent/'common.done.json').read_text())
    save_done(ROOT/'summary/final_validation.json',status='complete',phasing_conditions=36,evaluated_conditions=len(rows),
        sv_cophasing_conditions=len(sv),common_markers=cm['common_markers'],
        input_calling_version='1.0.4',longphase_version='2.0.2',whatshap_version='2.8',
        all_evaluations_have_22_autosomes=True,all_evaluated_genotypes_match_truth=True,
        original_results_modified=False,figures_generated=False)
    print(json.dumps(cm),flush=True)
    print('COMPLETE: 36 phasing evaluations and 18 SV co-phasing summaries',flush=True)


def prepare_truth(vcf, bed):
    import re
    TRUTH_ROOT.mkdir(parents=True, exist_ok=True)
    assert not TRUTH.exists(), 'Truth already prepared; use a new work directory'
    with Path(bed).open() as inp, BED.open('w') as out:
        for line in inp:
            if line.strip() and re.fullmatch(r'chr(?:[1-9]|1[0-9]|2[0-2])', line.split()[0]):
                out.write(line)
    run([BCF, 'view', '--threads', '4', '-m2', '-M2', '-v', 'snps', '-R', BED,
         '-Oz', '-o', TRUTH, vcf], TRUTH_ROOT/'prepare.log')
    run([BCF, 'index', '-t', '-f', TRUTH], TRUTH_ROOT/'prepare.log')


def main():
    global ROOT, LP, WH, BCF, INPUT_INVENTORY, TRUTH_ROOT, TRUTH, BED, COMMON
    import shutil
    ap=argparse.ArgumentParser(description='Final Clair3 1.0.4 shared-marker phasing workflow')
    ap.add_argument('stage', choices=['truth','freeze','prepare','common','phase','evaluate','summarize'])
    ap.add_argument('--work-dir', required=True, type=Path)
    ap.add_argument('--inputs', type=Path, help='Edited config/phasing_inputs.example.tsv; needed by freeze')
    ap.add_argument('--truth-vcf'); ap.add_argument('--truth-bed')
    ap.add_argument('--longphase', default='longphase'); ap.add_argument('--whatshap', default='whatshap'); ap.add_argument('--bcftools', default='bcftools')
    ap.add_argument('--task', type=int); ap.add_argument('--method', choices=['LongPhase','WhatsHap'])
    a=ap.parse_args()
    ROOT=a.work_dir.resolve(); INPUT_INVENTORY=a.inputs
    LP=shutil.which(a.longphase) or a.longphase
    WH=shutil.which(a.whatshap) or a.whatshap
    BCF=shutil.which(a.bcftools) or a.bcftools
    TRUTH_ROOT=ROOT/'truth'
    TRUTH=TRUTH_ROOT/'HG002_GRCh38_v5.0q_smvar.autosomes.snps.benchmark.vcf.gz'
    BED=TRUTH_ROOT/'HG002_GRCh38_v5.0q_smvar.benchmark.autosomes.bed'
    COMMON=ROOT/'common_markers/HG002.GIABv5.0q.autosomes.common_to_all18.truth.vcf.gz'
    if a.stage=='truth':
        if not a.truth_vcf or not a.truth_bed: ap.error('--truth-vcf and --truth-bed are required')
        prepare_truth(a.truth_vcf,a.truth_bed)
    elif a.stage=='freeze':
        if not a.inputs: ap.error('--inputs is required')
        freeze()
    elif a.stage=='prepare':
        if a.task is None: ap.error('--task is required')
        prepare(a.task)
    elif a.stage=='common': build_common()
    elif a.stage in ['phase','evaluate']:
        if a.task is None or a.method is None: ap.error('--task and --method are required')
        (phase if a.stage=='phase' else evaluate)(a.method,a.task)
    else: summarize()


if __name__=='__main__': main()
