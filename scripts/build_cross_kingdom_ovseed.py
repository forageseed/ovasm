#!/usr/bin/env python3
"""Build a compact format 3 pack from OVASM's annotated protein panels."""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re

LINEAGES = {
    "landplants": ("organelle_proteins.faa", 1, [1]),
    "metazoa": ("metazoa_mito_proteins.faa", 5, [2, 5]),
    "fungi": ("fungi_mito_proteins.faa", 4, [3, 4]),
}
TARGETS = {"mito": "mitochondrion", "plastid": "plastid", "pt": "plastid", "nuc": "nucleus"}
CORE = {
    "mitochondrion": ("cob", "cox1", "cox2", "cox3", "nad1", "nad5"),
    "plastid": ("atpb", "psaa", "psab", "psba", "psbb", "rbcl"),
}
OFFSETS = (0, 1, 3, 4, 6, 7, 9)
GROUPS = ("A", "C", "DENQ", "FWY", "G", "H", "ILMV", "KR", "P", "ST")
GROUP = str.maketrans({aa: str(i) for i, block in enumerate(GROUPS) for aa in block})
RESIDUES = set("ACDEFGHIKLMNPQRSTVWY")


def fasta(path):
    name, parts = None, []
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(parts).upper().rstrip("*")
                name, parts = line[1:], []
            elif line:
                if name is None:
                    raise ValueError(f"{path}: FASTA sequence has no header")
                parts.append(line)
        if name is not None:
            yield name, "".join(parts).upper().rstrip("*")


def anchors(sequence):
    reduced = sequence.translate(GROUP)
    return {
        "".join(reduced[pos + offset] for offset in OFFSETS)
        for pos in range(len(reduced) - OFFSETS[-1])
    }


def representatives(donors, limit):
    # Weight anchors by the number of distinct training genera. Greedily cover the
    # remaining keys so records from large genera cannot dominate the small pack.
    genera = defaultdict(set)
    indexed = []
    for name, genus, sequence in donors:
        keys = anchors(sequence)
        genera[genus].update(keys)
        indexed.append((name, sequence, keys))
    weights = Counter(key for group in genera.values() for key in group)
    chosen, covered = [], set()
    for _ in range(limit):
        best, score = None, None
        for candidate in indexed:
            name, sequence, keys = candidate
            new = keys - covered
            merit = (sum(weights[key] for key in new), len(new))
            if score is None or merit > score:
                score, best = merit, candidate
        if not best or score[1] == 0:
            break
        name, sequence, keys = best
        chosen.append(dict(id=name, sequence=sequence))
        covered.update(keys)
        indexed.remove(best)
    return chosen


def profile(source, default, allowed, exclude, limit):
    families, source_counts = defaultdict(list), Counter()
    used = set()
    for name, seq in fasta(source):
        fields = name.split("|")
        if len(fields) < 3 or fields[0] not in TARGETS:
            raise ValueError(f"{source}: unrecognized protein header {name!r}")
        target, gene, donor = TARGETS[fields[0]], fields[1].lower(), fields[2]
        if not re.fullmatch(r"[a-z0-9._-]+", gene):
            raise ValueError(f"{source}: invalid family {gene!r}")
        genus = re.split(r"[_ ]", donor.strip(), maxsplit=1)[0].casefold()
        if not genus:
            raise ValueError(f"{source}: no source genus in {name!r}")
        source_counts["records"] += 1
        if genus in exclude:
            source_counts["excluded"] += 1
            continue
        if not 80 <= len(seq) <= 4096 or not set(seq) <= RESIDUES:
            source_counts["invalid_or_short"] += 1
            continue
        ident = "|".join(fields[2:])
        if (target, gene, ident) in used:
            source_counts["duplicate_id"] += 1
            continue
        used.add((target, gene, ident))
        families[target, gene].append((ident, genus, seq))

    found = [
        dict(id=gene, target=target, representatives=representatives(sorted(records), limit))
        for (target, gene), records in sorted(families.items())
    ]
    if not found:
        raise ValueError(f"{source}: no eligible protein families")
    present = {(family["target"], family["id"]) for family in found}
    core = {
        target: [gene for gene in genes if (target, gene) in present]
        for target, genes in CORE.items()
        if any((target, gene) in present for gene in genes)
    }
    stats = dict(sha256=hashlib.sha256(source.read_bytes()).hexdigest(), **source_counts)
    return dict(default_genetic_code=default, genetic_codes=allowed, families=found, core_families=core), stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel-dir", type=Path, default=Path(__file__).resolve().parents[1] / "data")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--representatives", type=int, default=3)
    parser.add_argument("--exclude-genus", action="append", default=[])
    parser.add_argument("--dna-library", type=Path)
    args = parser.parse_args()
    if not 1 <= args.representatives <= 8:
        parser.error("--representatives must be 1 to 8")
    excluded = {genus.casefold() for genus in args.exclude_genus}
    if args.dna_library and excluded:
        parser.error("leave-genus-out builds require protein-only input unless DNA donors are audited separately")
    metadata = dict(excluded_genera=sorted(excluded), per_family_limit=args.representatives, input_panels={})
    pack = dict(format_version=3, name="cross-kingdom-protein-anchors", metadata=metadata, protein_profiles={})
    for name, (filename, default, allowed) in LINEAGES.items():
        p, stats = profile(args.panel_dir / filename, default, allowed, excluded, args.representatives)
        pack["protein_profiles"][name] = p
        metadata["input_panels"][filename] = stats
    if args.dna_library:
        data = json.loads(args.dna_library.read_bytes())
        if data.get("format_version") not in (1, 2) or not data.get("markers"):
            parser.error("--dna-library must supply an existing format 1 or 2 DNA marker array")
        pack["markers"] = data["markers"]
        if "recruit_support" in data:
            pack["recruit_support"] = data["recruit_support"]
        metadata["dna_library_sha256"] = hashlib.sha256(args.dna_library.read_bytes()).hexdigest()
    with args.out.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(pack, handle, ensure_ascii=True, sort_keys=True, separators=(",", ":"))
        handle.write("\n")


if __name__ == "__main__":
    main()
