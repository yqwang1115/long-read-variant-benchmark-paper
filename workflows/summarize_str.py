#!/usr/bin/env python3
import csv
import gzip
import math
import os
import statistics
from collections import Counter, defaultdict


ROOT = os.environ.get("BENCHMARK_ROOT", ".")
OUTDIR = f"{ROOT}/str_calling/TRGT/statistics"
PATHOGENIC_BED = os.environ.get("TRGT_PATHOGENIC_BED", f"{ROOT}/str_calling/catalogs/GRCh38.trgt.pathogenic.bed")
ALIGNER = os.environ.get("TRGT_ALIGNER", "minimap2")
INCLUDE_PATHOGENIC = os.environ.get(
    "TRGT_INCLUDE_PATHOGENIC",
    "0",
) == "1"

SAMPLES = [
    ("cyclone", "10x"),
    ("cyclone", "30x"),
    ("cyclone", "50x"),
    ("ont", "10x"),
    ("ont", "30x"),
    ("ont", "50x"),
    ("hifi", "10x"),
    ("hifi", "30x"),
    ("hifi", "50x"),
]


def vcf_path(platform, depth):
    return (
        f"{ROOT}/str_calling/TRGT/{platform}/GRCh38_{ALIGNER}/{depth}/"
        f"HG002.{platform}.GRCh38.{ALIGNER}.{depth}.trgt.sorted.vcf.gz"
    )


def pathogenic_vcf_path(platform, depth):
    return (
        f"{ROOT}/str_calling/TRGT/{platform}/GRCh38_minimap2_pathogenic/{depth}/"
        f"HG002.{platform}.GRCh38.minimap2.{depth}.pathogenic.trgt.sorted.vcf.gz"
    )


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def parse_info(info):
    data = {}
    for item in info.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            data[k] = v
        else:
            data[item] = True
    return data


def parse_gt(gt):
    if not gt or gt in (".", "./.", ".|."):
        return []
    alleles = gt.replace("|", "/").split("/")
    if any(a == "." for a in alleles):
        return []
    try:
        return [int(a) for a in alleles]
    except ValueError:
        return []


def gt_class(alleles):
    if not alleles:
        return "no_call"
    if all(a == 0 for a in alleles):
        return "hom_ref"
    if len(set(alleles)) == 1:
        return "hom_alt"
    return "het"


def parse_int_list(value):
    if not value or value == ".":
        return []
    out = []
    for part in value.split(","):
        if part == ".":
            continue
        try:
            out.append(int(float(part)))
        except ValueError:
            pass
    return out


def median(values):
    return statistics.median(values) if values else ""


def mean(values):
    return sum(values) / len(values) if values else ""


def pct(num, den):
    return num / den if den else ""


def fmt_float(value):
    if value == "" or value is None:
        return ""
    if isinstance(value, int):
        return value
    if isinstance(value, float):
        if math.isnan(value):
            return ""
        return round(value, 6)
    return value


def load_pathogenic_catalog():
    ids = set()
    coords = set()
    with open_text(PATHOGENIC_BED) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            chrom, start, end, meta = parts[:4]
            coords.add((chrom, int(start), int(end)))
            for item in meta.split(";"):
                if item.startswith("ID="):
                    ids.add(item.split("=", 1)[1])
    return ids, coords


def parse_sample(platform, depth, patho_ids, patho_coords, catalog="full"):
    sample_id = f"{platform}_{depth}"
    path = pathogenic_vcf_path(platform, depth) if catalog == "pathogenic" else vcf_path(platform, depth)
    if not os.path.exists(path):
        raise FileNotFoundError(path)

    total = called = 0
    gt_counts = Counter()
    non_ref = 0
    alt_records = 0
    total_supports = []
    min_allele_supports = []
    allele_lengths_all = []
    allele_diff_abs = []
    chrom_stats = defaultdict(lambda: {
        "total": 0, "called": 0, "non_ref": 0, "supports": []
    })
    patho_stats = {
        "total": 0, "called": 0, "non_ref": 0, "supports": [],
        "ids_called": []
    }
    records = {}

    sample_name = ""
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                sample_name = line.rstrip("\n").split("\t")[-1]
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            chrom, pos_s, _id, ref, alt, qual, filt, info_s, fmt_s, sample_s = parts[:10]
            pos = int(pos_s)
            info = parse_info(info_s)
            trid = info.get("TRID", f"{chrom}_{pos}_{info.get('END', pos)}")
            end = int(info.get("END", pos))
            key = trid
            format_keys = fmt_s.split(":")
            values = sample_s.split(":")
            sample = dict(zip(format_keys, values))

            alleles = parse_gt(sample.get("GT", ""))
            cls = gt_class(alleles)
            al = parse_int_list(sample.get("AL", ""))
            sd = parse_int_list(sample.get("SD", ""))
            total_sd = sum(sd) if sd else None
            min_sd = min(sd) if sd else None
            is_called = cls != "no_call"
            is_non_ref = is_called and any(a != 0 for a in alleles)
            is_patho = trid in patho_ids or (chrom, pos, end) in patho_coords

            total += 1
            chrom_stats[chrom]["total"] += 1
            gt_counts[cls] += 1
            if alt != ".":
                alt_records += 1
            if is_called:
                called += 1
                chrom_stats[chrom]["called"] += 1
                if is_non_ref:
                    non_ref += 1
                    chrom_stats[chrom]["non_ref"] += 1
                if total_sd is not None:
                    total_supports.append(total_sd)
                    chrom_stats[chrom]["supports"].append(total_sd)
                if min_sd is not None:
                    min_allele_supports.append(min_sd)
                if al:
                    allele_lengths_all.extend(al)
                    if len(al) >= 2:
                        allele_diff_abs.append(abs(al[0] - al[1]))

            if is_patho:
                patho_stats["total"] += 1
                if is_called:
                    patho_stats["called"] += 1
                    if is_non_ref:
                        patho_stats["non_ref"] += 1
                    if total_sd is not None:
                        patho_stats["supports"].append(total_sd)
                    patho_stats["ids_called"].append(trid)

            records[key] = {
                "chrom": chrom,
                "pos": pos,
                "end": end,
                "trid": trid,
                "gt": sample.get("GT", ""),
                "gt_class": cls,
                "called": is_called,
                "non_ref": is_non_ref,
                "al": tuple(sorted(al)) if al else tuple(),
                "sd_total": total_sd,
                "pathogenic": is_patho,
            }

    summary = {
        "sample_id": sample_id,
        "sample_name": sample_name,
        "platform": platform,
        "depth": depth,
        "reference": "GRCh38",
        "aligner": ALIGNER,
        "catalog": catalog,
        "vcf": path,
        "total_loci": total,
        "called_loci": called,
        "call_rate": pct(called, total),
        "no_call_loci": gt_counts["no_call"],
        "hom_ref_loci": gt_counts["hom_ref"],
        "het_loci": gt_counts["het"],
        "hom_alt_loci": gt_counts["hom_alt"],
        "non_ref_loci": non_ref,
        "non_ref_rate": pct(non_ref, called),
        "alt_record_loci": alt_records,
        "mean_total_support": mean(total_supports),
        "median_total_support": median(total_supports),
        "support_ge_5_rate": pct(sum(v >= 5 for v in total_supports), len(total_supports)),
        "support_ge_10_rate": pct(sum(v >= 10 for v in total_supports), len(total_supports)),
        "support_ge_20_rate": pct(sum(v >= 20 for v in total_supports), len(total_supports)),
        "mean_min_allele_support": mean(min_allele_supports),
        "median_min_allele_support": median(min_allele_supports),
        "mean_allele_length": mean(allele_lengths_all),
        "median_allele_length": median(allele_lengths_all),
        "mean_abs_allele_length_diff": mean(allele_diff_abs),
        "pathogenic_total": patho_stats["total"],
        "pathogenic_called": patho_stats["called"],
        "pathogenic_call_rate": pct(patho_stats["called"], patho_stats["total"]),
        "pathogenic_non_ref": patho_stats["non_ref"],
        "pathogenic_median_support": median(patho_stats["supports"]),
    }

    chrom_rows = []
    for chrom, s in sorted(chrom_stats.items(), key=chrom_sort_key):
        chrom_rows.append({
            "sample_id": sample_id,
            "platform": platform,
            "depth": depth,
            "chrom": chrom,
            "total_loci": s["total"],
            "called_loci": s["called"],
            "call_rate": pct(s["called"], s["total"]),
            "non_ref_loci": s["non_ref"],
            "non_ref_rate": pct(s["non_ref"], s["called"]),
            "median_total_support": median(s["supports"]),
        })

    patho_row = {
        "sample_id": sample_id,
        "platform": platform,
        "depth": depth,
        "pathogenic_total": patho_stats["total"],
        "pathogenic_called": patho_stats["called"],
        "pathogenic_call_rate": pct(patho_stats["called"], patho_stats["total"]),
        "pathogenic_non_ref": patho_stats["non_ref"],
        "pathogenic_non_ref_rate": pct(patho_stats["non_ref"], patho_stats["called"]),
        "pathogenic_median_support": median(patho_stats["supports"]),
    }

    return summary, chrom_rows, patho_row, records


def chrom_sort_key(item):
    chrom = item[0] if isinstance(item, tuple) else item
    if chrom.startswith("chr"):
        rest = chrom[3:]
    else:
        rest = chrom
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    try:
        return (0, int(rest))
    except ValueError:
        return (0, order.get(rest, 1000), rest)


def al_compare(a, b):
    if not a or not b:
        return None
    n = min(len(a), len(b))
    diffs = [abs(a[i] - b[i]) for i in range(n)]
    if len(a) != len(b):
        diffs.extend([999] * abs(len(a) - len(b)))
    return diffs


def concordance_rows(records_by_sample, baseline_sample):
    base = records_by_sample[baseline_sample]
    rows = []
    for sample_id, recs in records_by_sample.items():
        common_keys = sorted(set(base).intersection(recs))
        both_called = 0
        al_exact = al_within1 = al_within5 = al_within10 = 0
        class_match = 0
        non_ref_match = 0
        patho_both = patho_exact = patho_within5 = 0
        diffs_all = []
        for key in common_keys:
            r = recs[key]
            b = base[key]
            if r["called"] and b["called"]:
                both_called += 1
                if r["gt_class"] == b["gt_class"]:
                    class_match += 1
                if r["non_ref"] == b["non_ref"]:
                    non_ref_match += 1
                diffs = al_compare(r["al"], b["al"])
                if diffs is not None:
                    diffs_all.append(sum(diffs) / len(diffs))
                    maxdiff = max(diffs)
                    if maxdiff == 0:
                        al_exact += 1
                    if maxdiff <= 1:
                        al_within1 += 1
                    if maxdiff <= 5:
                        al_within5 += 1
                    if maxdiff <= 10:
                        al_within10 += 1
                if r["pathogenic"] or b["pathogenic"]:
                    patho_both += 1
                    if diffs is not None:
                        if max(diffs) == 0:
                            patho_exact += 1
                        if max(diffs) <= 5:
                            patho_within5 += 1
        rows.append({
            "baseline": baseline_sample,
            "sample_id": sample_id,
            "common_loci": len(common_keys),
            "both_called_loci": both_called,
            "both_called_rate": pct(both_called, len(common_keys)),
            "genotype_class_match": class_match,
            "genotype_class_match_rate": pct(class_match, both_called),
            "non_ref_status_match": non_ref_match,
            "non_ref_status_match_rate": pct(non_ref_match, both_called),
            "allele_length_exact": al_exact,
            "allele_length_exact_rate": pct(al_exact, both_called),
            "allele_length_within_1bp": al_within1,
            "allele_length_within_1bp_rate": pct(al_within1, both_called),
            "allele_length_within_5bp": al_within5,
            "allele_length_within_5bp_rate": pct(al_within5, both_called),
            "allele_length_within_10bp": al_within10,
            "allele_length_within_10bp_rate": pct(al_within10, both_called),
            "mean_abs_allele_length_diff": mean(diffs_all),
            "median_abs_allele_length_diff": median(diffs_all),
            "pathogenic_both_called": patho_both,
            "pathogenic_exact": patho_exact,
            "pathogenic_exact_rate": pct(patho_exact, patho_both),
            "pathogenic_within_5bp": patho_within5,
            "pathogenic_within_5bp_rate": pct(patho_within5, patho_both),
        })
    return rows


def write_tsv(path, rows, fieldnames):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: fmt_float(row.get(k, "")) for k in fieldnames})


def main():
    os.makedirs(OUTDIR, exist_ok=True)
    prefix = f"trgt_{ALIGNER}_GRCh38"
    patho_ids, patho_coords = load_pathogenic_catalog() if INCLUDE_PATHOGENIC else (set(), set())

    summaries = []
    chrom_rows_all = []
    patho_rows = []
    records_by_sample = {}

    for platform, depth in SAMPLES:
        print(f"[INFO] parsing {platform} {depth}", flush=True)
        summary, chrom_rows, patho_row, records = parse_sample(platform, depth, patho_ids, patho_coords)
        summaries.append(summary)
        chrom_rows_all.extend(chrom_rows)
        patho_rows.append(patho_row)
        records_by_sample[summary["sample_id"]] = records

    summary_fields = [
        "sample_id", "sample_name", "platform", "depth", "reference", "aligner", "total_loci",
        "called_loci", "call_rate", "no_call_loci", "hom_ref_loci", "het_loci", "hom_alt_loci",
        "non_ref_loci", "non_ref_rate", "alt_record_loci", "mean_total_support",
        "median_total_support", "support_ge_5_rate", "support_ge_10_rate", "support_ge_20_rate",
        "mean_min_allele_support", "median_min_allele_support", "mean_allele_length",
        "median_allele_length", "mean_abs_allele_length_diff", "pathogenic_total",
        "pathogenic_called", "pathogenic_call_rate", "pathogenic_non_ref",
        "pathogenic_median_support", "vcf",
    ]
    chrom_fields = [
        "sample_id", "platform", "depth", "chrom", "total_loci", "called_loci", "call_rate",
        "non_ref_loci", "non_ref_rate", "median_total_support",
    ]
    patho_fields = [
        "sample_id", "platform", "depth", "pathogenic_total", "pathogenic_called",
        "pathogenic_call_rate", "pathogenic_non_ref", "pathogenic_non_ref_rate",
        "pathogenic_median_support",
    ]
    concordance_fields = [
        "baseline", "sample_id", "common_loci", "both_called_loci", "both_called_rate",
        "genotype_class_match", "genotype_class_match_rate", "non_ref_status_match",
        "non_ref_status_match_rate", "allele_length_exact", "allele_length_exact_rate",
        "allele_length_within_1bp", "allele_length_within_1bp_rate", "allele_length_within_5bp",
        "allele_length_within_5bp_rate", "allele_length_within_10bp",
        "allele_length_within_10bp_rate", "mean_abs_allele_length_diff",
        "median_abs_allele_length_diff", "pathogenic_both_called", "pathogenic_exact",
        "pathogenic_exact_rate", "pathogenic_within_5bp", "pathogenic_within_5bp_rate",
    ]

    write_tsv(f"{OUTDIR}/{prefix}_summary.tsv", summaries, summary_fields)
    write_tsv(f"{OUTDIR}/{prefix}_chrom_summary.tsv", chrom_rows_all, chrom_fields)
    write_tsv(f"{OUTDIR}/{prefix}_pathogenic_summary.tsv", patho_rows, patho_fields)

    for baseline in ["hifi_30x", "hifi_50x"]:
        rows = concordance_rows(records_by_sample, baseline)
        write_tsv(
            f"{OUTDIR}/{prefix}_concordance_vs_{baseline}.tsv",
            rows,
            concordance_fields,
        )

    if not INCLUDE_PATHOGENIC:
        print(f"[DONE] wrote {ALIGNER} full-catalog statistics to {OUTDIR}", flush=True)
        return

    pathogenic_summaries = []
    pathogenic_records = {}
    for platform, depth in SAMPLES:
        print(f"[INFO] parsing pathogenic catalog {platform} {depth}", flush=True)
        summary, _chrom_rows, _patho_row, records = parse_sample(
            platform, depth, patho_ids, patho_coords, catalog="pathogenic"
        )
        pathogenic_summaries.append(summary)
        pathogenic_records[summary["sample_id"]] = records
    pathogenic_summary_fields = summary_fields.copy()
    if "catalog" not in pathogenic_summary_fields:
        pathogenic_summary_fields.insert(pathogenic_summary_fields.index("vcf"), "catalog")
    write_tsv(
        f"{OUTDIR}/{prefix}_pathogenic_catalog_summary.tsv",
        pathogenic_summaries,
        pathogenic_summary_fields,
    )
    for baseline in ["hifi_30x", "hifi_50x"]:
        rows = concordance_rows(pathogenic_records, baseline)
        write_tsv(
            f"{OUTDIR}/{prefix}_pathogenic_catalog_concordance_vs_{baseline}.tsv",
            rows,
            concordance_fields,
        )

    print(f"[DONE] wrote statistics to {OUTDIR}", flush=True)


if __name__ == "__main__":
    main()
