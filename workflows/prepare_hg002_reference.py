#!/usr/bin/env python3
"""Validate the actual v1.2 resources and construct an explicit callable BED."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import tarfile

ROOT = None


def merge(intervals):
    result = []
    for start, end in sorted(intervals):
        if result and start <= result[-1][1]:
            result[-1][1] = max(result[-1][1], end)
        else:
            result.append([start, end])
    return result


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as inp:
        for data in iter(lambda: inp.read(4 * 1024 * 1024), b""):
            h.update(data)
    return h.hexdigest()


def main():
    refdir = ROOT / "reference"
    resource_dir = refdir / "resources"
    archive = refdir / "downloads/hg002v1.2.resources.tar.gz"
    inventory_path = refdir / "resource_inventory.json"
    inventory = json.loads(inventory_path.read_text()) if inventory_path.exists() else []
    annotations = [x for x in inventory if re.search(r"\.(bed|txt|json|md|tsv)(\.gz)?$", x["name"], re.I)]
    extracted = bool(annotations) and all((resource_dir/x["name"]).is_file() and
                    (resource_dir/x["name"]).stat().st_size == x["bytes"] for x in annotations)
    # Extract only small annotation/configuration files; FASTK databases are unnecessary.
    with tarfile.open(archive, "r:gz") if not extracted else __import__('contextlib').nullcontext([]) as tar:
        for member in tar:
            inventory.append({"name": member.name, "bytes": member.size})
            if not member.isfile() or not re.search(r"\.(bed|txt|json|md|tsv)(\.gz)?$", member.name, re.I):
                continue
            relative = Path(member.name)
            if relative.is_absolute() or ".." in relative.parts:
                raise ValueError("Unsafe archive member: " + member.name)
            target = resource_dir / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            with tar.extractfile(member) as source, open(str(target) + ".tmp", "wb") as out:
                shutil.copyfileobj(source, out)
            os.replace(str(target) + ".tmp", target)
    (refdir / "resource_inventory.json").write_text(json.dumps(inventory, indent=2) + "\n")
    configs = list(resource_dir.rglob("benchconfig.txt"))
    if len(configs) != 1:
        raise RuntimeError("Need exactly one official resource config: " + str(configs))
    official_config = {}
    for line in configs[0].read_text().splitlines():
        if line.strip() and not line.startswith("#"):
            key, value = line.split(":", 1)
            official_config[key.strip()] = value.strip()
    exclusion_file = configs[0].parent / official_config["excluderegions"]
    if not exclusion_file.is_file() or not exclusion_file.name.startswith("v1.2."):
        raise RuntimeError("Official config does not point to an available v1.2 exclusion BED")
    fasta = refdir / "hg002v1.2.fasta"
    if not fasta.exists():
        with gzip.open(refdir / "downloads/hg002v1.2.fasta.gz", "rb") as inp, open(str(fasta) + ".tmp", "wb") as out:
            shutil.copyfileobj(inp, out, 4 * 1024 * 1024)
        os.replace(str(fasta) + ".tmp", fasta)
    lengths, nonacgt = {}, {}

    def record(name, blocks):
        if name is None:
            return
        if name in lengths:
            raise ValueError("Duplicate FASTA sequence name: " + name)
        seq = b"".join(blocks).upper()
        lengths[name] = len(seq)
        nonacgt[name] = [(m.start(), m.end()) for m in re.finditer(b"[^ACGT]+", seq)]

    name, blocks = None, []
    with open(fasta, "rb") as inp:
        for line in inp:
            if line.startswith(b">"):
                record(name, blocks)
                name, blocks = line[1:].split()[0].decode(), []
            else:
                blocks.append(line.strip())
        record(name, blocks)
    nuclear = [n for n in lengths if re.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)_(?:MATERNAL|PATERNAL|MAT|PAT)", n)]
    if len(nuclear) != 46:
        raise ValueError("Expected 46 uniquely named nuclear haplotype chromosomes; inspect FASTA: " + repr(list(lengths)))
    official_lengths = {}
    with open(configs[0].parent / official_config["genomeregions"]) as inp:
        for line in inp:
            chrom, start, end = line.split()[:3]
            if int(start) != 0 or chrom in official_lengths:
                raise ValueError("Invalid official genome BED")
            official_lengths[chrom] = int(end)
    if official_lengths != lengths:
        raise ValueError("FASTA lengths/names differ from the official v1.2 genome BED")
    excluded = {name: [] for name in lengths}
    open_bed = gzip.open if exclusion_file.suffix == ".gz" else open
    with open_bed(exclusion_file, "rt") as inp:
        for line in inp:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            chrom, start, end = line.split()[:3]
            start, end = int(start), int(end)
            if chrom not in lengths or not 0 <= start < end <= lengths[chrom]:
                raise ValueError("Invalid or mismatched official BED coordinates: " + line.strip())
            excluded[chrom].append((start, end))
    total, callable_total, rows = 0, 0, []
    with open(refdir / "callable.bed.tmp", "w") as out, open(refdir / "non_acgt.bed", "w") as nout, open(refdir / "excluded_union.bed", "w") as eout:
        for chrom, length in lengths.items():
            for start, end in nonacgt[chrom]:
                nout.write(f"{chrom}\t{start}\t{end}\n")
            masks = merge(nonacgt[chrom] + excluded[chrom])
            included_bp = 0
            if chrom in nuclear:
                total += length
                cursor = 0
                for start, end in masks + [[length, length]]:
                    if start > cursor:
                        out.write(f"{chrom}\t{cursor}\t{start}\n")
                        included_bp += start - cursor
                    cursor = max(cursor, end)
            for start, end in masks:
                eout.write(f"{chrom}\t{start}\t{end}\n")
            callable_total += included_bp
            rows.append({"contig": chrom, "length": length, "nuclear": chrom in nuclear,
                         "non_acgt_bp": sum(b-a for a,b in nonacgt[chrom]),
                         "official_excluded_bp": sum(b-a for a,b in merge(excluded[chrom])),
                         "callable_bp": included_bp})
    os.replace(refdir / "callable.bed.tmp", refdir / "callable.bed")
    result = {"reference": "HG002_v1.2", "nuclear_chromosomes": len(nuclear), "nuclear_bp": total,
              "callable_bp": callable_total, "callable_fraction": callable_total / total,
              "official_exclusion_file": str(exclusion_file), "contigs": rows,
              "sha256": {"fasta_gz": sha256(refdir / "downloads/hg002v1.2.fasta.gz"),
                         "resources_tar_gz": sha256(archive),
                         "fasta": sha256(fasta), "official_exclusion_bed": sha256(exclusion_file),
                         "callable_bed": sha256(refdir / "callable.bed")}}
    (refdir / "reference_metadata.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k not in ("contigs", "sha256")}, indent=2), flush=True)


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work-dir", required=True, type=Path)
    ROOT = p.parse_args().work_dir.resolve()
    main()
