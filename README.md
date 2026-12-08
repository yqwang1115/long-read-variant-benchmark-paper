# Long-read variant benchmark

Analysis code for the HG002 comparison of CycloneSEQ, ONT and PacBio HiFi.

Submission version: `v1.0.0`.

## Setup

```bash
conda env create -f environments/analysis.yml
conda activate hg002-reviewer-analysis
make HTS_PREFIX="$CONDA_PREFIX" all
```

Use Python 3.10+ for the workflow scripts. Install calling and benchmarking tools separately at the versions in [config/software.tsv](config/software.tsv), and activate the appropriate environment before each task. Clair3 requires its own environment; hap.py uses BCFtools 1.17, whereas the later SV/phasing utilities use BCFtools 1.23.1.

## Run an analysis

```bash
python workflows/run.py align --platform CycloneSEQ --aligner minimap2 \
  --ref /path/to/GRCh38.fa --reads /path/to/reads.fastq.gz \
  --out results/cyclone/minimap2/30x --threads 32 --dry-run
```

Remove `--dry-run` to execute. Each task requires a new or empty output directory. Run `python workflows/run.py --help` for options; tasks are linked manually using their output files.

| Task | Command / required inputs |
| --- | --- |
| Read summaries | `run.py read-qc --reads READS` |
| Winnowmap k-mers | `run.py kmers`; supply its `repetitive_k15.txt` with `--repeat-kmers` when aligning with Winnowmap |
| Alignment | `run.py align --reads READS --platform PLATFORM --aligner ALIGNER` |
| Small variants | `run.py clair3 --bam BAM --model MODEL --clair3-prefix ENV` |
| Small-variant benchmark | `run.py small-benchmark --query VCF --truth VCF --bed BED --sdf SDF` |
| Structural variants | `run.py sv --bam BAM --caller CALLER`; callers: cuteSV, Sniffles2, sawfish, SVDSS; SVDSS also requires `--fmd` |
| SV benchmark | `run.py sv-benchmark --query VCF --truth VCF --bed BED`; add `--refine` for whole-genome refinement or `--scope CMRG` for the raw regional endpoint |
| STR | `run.py str --bam BAM --catalog BED --platform PLATFORM --depth DEPTH` |
| MEI | `run.py mei --bam BAM --xtea-code DIR --repeat-library DIR --repeatmasker FILE --consensus FILE` |
| Mosaic SV candidates | `run.py mosaic --bam BAM` |

All commands above also require `--ref FASTA --out DIR`; `run.py` is under `workflows/`. Platforms are `CycloneSEQ`, `ONT` and `HiFi`; dataset identifiers in manifests and generated sample names are `cyclone`, `ont` and `hifi`. Aligners are `minimap2` and `winnowmap`.

Whole-genome truth is **GIAB HG002 v5.0q / GRCh38**; regional SV truth is **CMRG SV v0.01**. Whole-genome SV evaluation uses Truvari `--passonly --pick ac -r 2000 -C 5000` followed by MAFFT refinement; CMRG uses the raw endpoint. Supply the corresponding VCF/BED for each scope.

For hap.py 0.3.15, apply [happy_bcftools_sort.patch](workflows/happy_bcftools_sort.patch) to `Tools/bcftools.py`. Prepare the RTG 3.13 reference SDF with `rtg format -o GRCh38.sdf GRCh38.fa`.

## Parameters and summaries

[config/analysis.json](config/analysis.json) contains platform-specific presets, Clair3 models, depths and caller settings. Depth experiments use CycloneSEQ/minimap2 with `--series depth --depth N`. The 14 cuteSV tuning conditions are selected with `--grid-row RUN_ID` from [config/cutesv_grid.tsv](config/cutesv_grid.tsv). Sniffles2 tuning uses `--auto-mult` and `--mapq`.

| Analysis | Supporting code |
| --- | --- |
| Exact read subsets | `workflows/select_fastq_by_ids.py --ids IDS --fastq FASTQ --out SUBSET`; preserve read names when converting supplied BAMs with `samtools fastq -n -F 0x900` |
| GRCh38 read concordance | `workflows/make_grch38_mask.py`, then `bin/grch38_counter` |
| Supplementary HG002 v1.2 coverage | `workflows/prepare_hg002_reference.py`, `bin/coverage_counter`, `bin/empirical_q`; `bin/select_delta` extracts reads added between nested subsets |
| Alignment summary | `workflows/summarize_alignment.py` |
| STR length agreement | `workflows/summarize_str.py`; place VCFs under `ROOT/str_calling/TRGT/DATASET/GRCh38_ALIGNER/DEPTHx/`, then set `BENCHMARK_ROOT=ROOT TRGT_ALIGNER=ALIGNER` when running it |
| Mosaic counts / VAF | `workflows/summarize_mosaic.py` |
| Depth losses / gains | `workflows/depth_summary.py --metrics METRICS.tsv --out SUMMARY.json`; input columns: `series, depth, status, f1_percent` |

Run each Python script with `--help` for its inputs, except `summarize_str.py`, which uses the environment variables above. STR agreement uses HiFi 30× as the comparator. Optional pathogenic-catalog analysis is disabled by default. For HG002 v1.2 preparation, place the FASTA and resource tarball listed in `config/resources.tsv` under `WORK/reference/downloads/`, then use `--work-dir WORK`.

## Phasing

Edit [config/phasing_inputs.example.tsv](config/phasing_inputs.example.tsv) with the 18 Clair3 **1.0.4** VCFs and matching SV/BAM/reference paths. The recorded SNP counts apply to the original input call sets. Use LongPhase **2.0.2** and WhatsHap **2.8**, with the same work directory throughout:

```bash
python workflows/phasing.py truth --work-dir WORK \
  --truth-vcf HG002_GRCh38_v5.0q_smvar.vcf.gz --truth-bed SMALL_BENCHMARK.bed
python workflows/phasing.py freeze --work-dir WORK --inputs INPUTS.tsv
for i in $(seq 1 18); do
  python workflows/phasing.py prepare --work-dir WORK --task "$i"
done
python workflows/phasing.py common --work-dir WORK
for method in LongPhase WhatsHap; do
  for i in $(seq 1 18); do
    python workflows/phasing.py phase --work-dir WORK --method "$method" --task "$i"
    python workflows/phasing.py evaluate --work-dir WORK --method "$method" --task "$i"
  done
done
python workflows/phasing.py summarize --work-dir WORK
```

Phasing uses the shared autosomal SNP intersection. Switch errors divide by assessed pairs, and blockwise Hamming errors by assessed markers. SV co-phasing yield is reported separately from phase-orientation accuracy.

## Data and licence

Public data and resource links are in [config/resources.tsv](config/resources.tsv). The STR catalog is `polymorphic_repeats.hg38.bed`, version 0.0.2, with 171,146 loci. Complete result tables accompany the manuscript in **Additional file 2**. Raw reads, alignments, variant calls and exact read-ID lists are external inputs; reproduce the original subsets using their original IDs.

Project code is distributed under the [MIT License](LICENSE), copyright (c) 2026 Yingqi Wang. The upstream context in `workflows/happy_bcftools_sort.patch` retains its BSD-2-Clause notice. External software and datasets retain their own terms.
