"""Aggregate per-chromosome WhatsHap counts before calculating rates."""
import csv
def as_int(value):
    return int(value or 0)
def switchflip(value):
    a, b = (value or "0/0").split("/")
    return int(a), int(b)
def aggregate_pairwise(path):
    with open(path, encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    covered = sum(as_int(r.get("covered_variants")) for r in rows)
    pairs = sum(as_int(r.get("all_assessed_pairs")) for r in rows)
    switches = sum(as_int(r.get("all_switches")) for r in rows)
    sf_a, sf_b = map(sum, zip(*(switchflip(r.get("all_switchflips")) for r in rows))) if rows else (0, 0)
    hamming = sum(as_int(r.get("blockwise_hamming")) for r in rows)
    diffs = sum(as_int(r.get("blockwise_diff_genotypes")) for r in rows)
    return {"chromosomes_compared": len(rows), "covered_variants": covered, "all_assessed_pairs": pairs, "all_switches": switches, "all_switch_rate": switches / pairs if pairs else 0.0, "all_switchflips": f"{sf_a}/{sf_b}", "all_switchflip_rate": (sf_a + sf_b) / pairs if pairs else 0.0, "blockwise_hamming": hamming, "blockwise_hamming_rate": hamming / covered if covered else 0.0, "blockwise_diff_genotypes": diffs, "blockwise_diff_genotypes_rate": diffs / covered if covered else 0.0}
