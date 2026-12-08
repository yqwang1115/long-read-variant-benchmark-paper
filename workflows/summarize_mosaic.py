#!/usr/bin/env python3
import argparse
import gzip
import statistics


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--vcf", required=True)
    p.add_argument("--summary-tsv", required=True)
    p.add_argument("--details-tsv", required=True)
    p.add_argument("--dataset", required=True)
    p.add_argument("--aligner", required=True)
    p.add_argument("--depth", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--snf", required=True)
    p.add_argument("--mosaic-af-min", required=True)
    p.add_argument("--mosaic-af-max", required=True)
    p.add_argument("--min-svlen", required=True)
    p.add_argument("--mapq", required=True)
    return p.parse_args()


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_info(text):
    out = {}
    if text in ("", "."):
        return out
    for item in text.split(";"):
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            out[k] = v
        else:
            out[item] = "1"
    return out


def first_float(value):
    if value is None or value in ("", "."):
        return None
    for part in str(value).replace("|", ",").split(","):
        try:
            return float(part)
        except ValueError:
            continue
    return None


def first_int(value):
    x = first_float(value)
    return None if x is None else int(round(x))


def parse_format(keys, sample):
    if not keys or not sample or keys == "." or sample == ".":
        return {}
    return {k: v for k, v in zip(keys.split(":"), sample.split(":"))}


def infer_af(info, fmt):
    for key in ("VAF", "AF"):
        value = first_float(info.get(key))
        if value is not None:
            return value
    for key in ("VAF", "AF"):
        value = first_float(fmt.get(key))
        if value is not None:
            return value
    dv = first_float(fmt.get("DV"))
    dr = first_float(fmt.get("DR"))
    if dv is not None and dr is not None and (dv + dr) > 0:
        return dv / (dv + dr)
    ad = fmt.get("AD")
    if ad:
        vals = [first_float(x) for x in ad.split(",")]
        vals = [x for x in vals if x is not None]
        if len(vals) >= 2 and sum(vals) > 0:
            return max(vals[1:]) / sum(vals)
    return None


def infer_svlen(info, pos, alt):
    svlen = first_int(info.get("SVLEN"))
    if svlen is not None:
        return abs(svlen)
    end = first_int(info.get("END"))
    if end is not None:
        return abs(end - pos)
    if alt and alt.startswith("<") and alt.endswith(">"):
        return None
    return None


def bin_af(af, counts):
    if af is None:
        counts["af_missing"] += 1
    elif af < 0.05:
        counts["af_lt_0.05"] += 1
    elif af < 0.10:
        counts["af_0.05_0.10"] += 1
    elif af <= 0.20:
        counts["af_0.10_0.20"] += 1
    else:
        counts["af_gt_0.20"] += 1


args = parse_args()
type_counts = {k: 0 for k in ("DEL", "INS", "DUP", "INV", "BND", "TRA", "OTHER")}
af_counts = {k: 0 for k in ("af_missing", "af_lt_0.05", "af_0.05_0.10", "af_0.10_0.20", "af_gt_0.20")}
afs = []
supports = []
total = 0
pass_calls = 0

with open(args.details_tsv, "w") as details:
    details.write(
        "dataset\taligner\tdepth\tchrom\tpos\tid\tsvtype\tsvlen\tfilter\tsupport\taf\tgt\tbam\tvcf\n"
    )
    with open_text(args.vcf) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            chrom, pos_s, rid, ref, alt, qual, filt, info_s = parts[:8]
            fmt_keys = parts[8] if len(parts) > 8 else ""
            sample = parts[9] if len(parts) > 9 else ""
            info = parse_info(info_s)
            fmt = parse_format(fmt_keys, sample)
            total += 1
            if filt in ("PASS", "."):
                pass_calls += 1
            svtype = info.get("SVTYPE", "OTHER")
            if svtype not in type_counts:
                svtype = "OTHER"
            type_counts[svtype] += 1
            pos = int(pos_s)
            svlen = infer_svlen(info, pos, alt)
            support = first_int(info.get("SUPPORT"))
            if support is None:
                support = first_int(fmt.get("DV"))
            if support is not None:
                supports.append(support)
            af = infer_af(info, fmt)
            if af is not None:
                afs.append(af)
            bin_af(af, af_counts)
            details.write(
                f"{args.dataset}\t{args.aligner}\t{args.depth}\t{chrom}\t{pos}\t{rid}\t{svtype}\t"
                f"{'' if svlen is None else svlen}\t{filt}\t{'' if support is None else support}\t"
                f"{'' if af is None else format(af, '.6f')}\t{fmt.get('GT', '')}\t{args.bam}\t{args.vcf}\n"
            )

median_af = statistics.median(afs) if afs else ""
mean_af = (sum(afs) / len(afs)) if afs else ""
median_support = statistics.median(supports) if supports else ""

with open(args.summary_tsv, "w") as out:
    out.write(
        "dataset\taligner\tdepth\tcaller\tmode\tmosaic_af_min\tmosaic_af_max\tmin_svlen\tmapq\t"
        "total_calls\tpass_calls\tDEL\tINS\tDUP\tINV\tBND\tTRA\tOTHER\t"
        "af_missing\taf_lt_0.05\taf_0.05_0.10\taf_0.10_0.20\taf_gt_0.20\t"
        "mean_af\tmedian_af\tmedian_support\tbam\tvcf\tsnf\n"
    )
    out.write(
        f"{args.dataset}\t{args.aligner}\t{args.depth}\tSniffles2\tmosaic\t"
        f"{args.mosaic_af_min}\t{args.mosaic_af_max}\t{args.min_svlen}\t{args.mapq}\t"
        f"{total}\t{pass_calls}\t"
        f"{type_counts['DEL']}\t{type_counts['INS']}\t{type_counts['DUP']}\t{type_counts['INV']}\t"
        f"{type_counts['BND']}\t{type_counts['TRA']}\t{type_counts['OTHER']}\t"
        f"{af_counts['af_missing']}\t{af_counts['af_lt_0.05']}\t{af_counts['af_0.05_0.10']}\t"
        f"{af_counts['af_0.10_0.20']}\t{af_counts['af_gt_0.20']}\t"
        f"{'' if mean_af == '' else format(mean_af, '.6f')}\t"
        f"{'' if median_af == '' else format(median_af, '.6f')}\t"
        f"{'' if median_support == '' else format(median_support, '.2f')}\t"
        f"{args.bam}\t{args.vcf}\t{args.snf}\n"
    )
