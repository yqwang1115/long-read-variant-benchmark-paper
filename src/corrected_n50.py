#!/usr/bin/env python3
"""Compute switch-cut corrected N50 from WhatsHap block and switch BED output."""
from __future__ import annotations
import argparse
import csv
from collections import defaultdict

def n50(lengths: list[int], denominator: int | None = None) -> int:
    total = sum(lengths) if denominator is None else denominator
    if total <= 0:
        return 0
    running = 0
    for length in sorted(lengths, reverse=True):
        running += length
        if running * 2 >= total:
            return length
    return 0

def blocks(path: str) -> list[tuple[str, int, int]]:
    result = []
    with open(path, encoding="utf-8") as handle:
        lines = []
        for line in handle:
            if line.startswith("#sample"):
                lines.append(line[1:])
            elif not line.startswith("#"):
                lines.append(line)
        reader = csv.DictReader(lines, delimiter="\t")
        for row in reader:
            start, end = int(row["from"]), int(row["to"])
            if end >= start:
                result.append((row["chromosome"], start, end))
    return result

def breakpoints(path: str) -> dict[str, list[int]]:
    result: dict[str, list[int]] = defaultdict(list)
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, start0, end, *_ = line.rstrip("\n").split("\t")
            left, right = int(start0) + 1, int(end)
            result[chrom].append((left + right) // 2)
    return {chrom: sorted(set(values)) for chrom, values in result.items()}

def split_blocks(block_rows: list[tuple[str, int, int]], cuts: dict[str, list[int]]) -> tuple[list[int], int]:
    segments: list[int] = []
    used = 0
    for chrom, start, end in block_rows:
        previous = start
        for cut in cuts.get(chrom, []):
            if cut < start or cut >= end:
                continue
            segments.append(cut - previous + 1)
            previous = cut + 1
            used += 1
        segments.append(end - previous + 1)
    return [value for value in segments if value > 0], used

def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--blocks", required=True)
    parser.add_argument("--switch-bed", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--autosome-bp", type=int, default=2875001522)
    args = parser.parse_args()
    block_rows = blocks(args.blocks)
    raw_lengths = [end - start + 1 for _, start, end in block_rows]
    cuts = breakpoints(args.switch_bed)
    corrected, used = split_blocks(block_rows, cuts)
    columns = ["raw_phase_blocks", "raw_span_bp", "raw_n50_bp", "raw_ng50_bp", "reported_switch_intervals", "switch_cuts_within_blocks", "corrected_segments", "corrected_span_bp", "corrected_n50_bp", "corrected_ng50_bp", "autosome_bp"]
    values = {"raw_phase_blocks": len(raw_lengths), "raw_span_bp": sum(raw_lengths), "raw_n50_bp": n50(raw_lengths), "raw_ng50_bp": n50(raw_lengths, args.autosome_bp), "reported_switch_intervals": sum(len(v) for v in cuts.values()), "switch_cuts_within_blocks": used, "corrected_segments": len(corrected), "corrected_span_bp": sum(corrected), "corrected_n50_bp": n50(corrected), "corrected_ng50_bp": n50(corrected, args.autosome_bp), "autosome_bp": args.autosome_bp}
    with open(args.out, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerow(values)
if __name__ == "__main__":
    main()
