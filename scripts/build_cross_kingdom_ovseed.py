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
    "metazoa": ("metazoa_mito_proteins.faa", 5, [2, 4, 5, 9]),
    "fungi": ("fungi_mito_proteins.faa", 4, [3, 4]),
}
EXCLUDED_GENERA = Path(__file__).resolve().parents[1] / "data/lineage_panels.excluded_genera.txt"
TARGETS = {"mito": "mitochondrion", "plastid": "plastid", "pt": "plastid", "nuc": "nucleus"}
CORE = {
    "mitochondrion": ("cob", "cox1", "cox2", "cox3", "nad1", "nad5"),
    "plastid": ("atpb", "psaa", "psab", "psba", "psbb", "rbcl"),
}
OFFSETS = (0, 1, 3, 4, 6, 7, 9)
GROUPS = ("A", "C", "DENQ", "FWY", "G", "H", "ILMV", "KR", "P", "ST")
GROUP = str.maketrans({aa: str(i) for i, block in enumerate(GROUPS) for aa in block})
RESIDUES = set("ACDEFGHIKLMNPQRSTVWY")
UNRESOLVED_TAXON_NAMES = {
    "anonymous", "genus", "indet", "organism", "placeholder", "sample", "sp", "species", "spp",
    "taxon", "unassigned", "unclassified", "uncultured", "undefined", "unidentified", "unknown",
    "unlabelled", "unlabeled", "unnamed", "unspecified", "your",
}
UNCERTAIN_OR_MIXED_TAXA = {"aff", "cf", "hybrid", "x", "×"}


def genus_of(organism):
    match = re.match(r"^([A-Za-z][A-Za-z-]*)(?:[_\s|]|$)", organism.strip())
    if not match:
        raise ValueError(f"No genus in {organism!r}")
    return match.group(1).casefold()


def protein_donor_genus(organism):
    """Return the genus only when the positive protein header names a resolved species."""
    tokens = re.split(r"[_\s.]+", organism.strip())
    if len(tokens) < 2:
        return None
    genus, species, *_ = tokens
    if not re.fullmatch(r"[A-Z][a-z]+(?:-[a-z]+)*", genus):
        return None
    if not re.fullmatch(r"[a-z]{2,}(?:-[a-z]+)*", species):
        return None
    normalized = [token.casefold() for token in tokens]
    if any(token in UNRESOLVED_TAXON_NAMES for token in normalized[:2]):
        return None
    if any(token in UNCERTAIN_OR_MIXED_TAXA for token in normalized):
        return None
    return normalized[0]


def read_exclusions(path, additional):
    raw = path.read_bytes()
    names = [line.partition("#")[0].strip() for line in raw.decode("utf-8-sig").splitlines()]
    genera = {genus_of(name) for name in names if name}
    if not genera:
        raise ValueError(f"No genera in exclusion file {path}")
    return genera | {genus_of(name) for name in additional}, hashlib.sha256(raw).hexdigest()


def dna_with_audited_donors(markers, excluded):
    """Remove windows with held-out donors or unverified shared-background accessions."""
    taxa = {}
    for marker in markers:
        for accession, locus in marker.get("provenance", {}).get("training_loci", {}).items():
            genus = genus_of(locus["organism"])
            if taxa.setdefault(accession, genus) != genus:
                raise ValueError(f"Conflicting genus annotations for DNA donor {accession}")
    selected, retained_genera = {}, set()
    rejected = Counter()
    for marker in markers:
        details = marker.get("provenance", {})
        donors = set(details.get("training_loci", {}))
        if not donors or any(a["id"] not in donors for a in marker.get("alleles", ())):
            raise ValueError(f"Missing DNA template or allele provenance for {marker['id']}")
        opposite = details.get("opposite_shared_accession")
        if opposite and opposite not in taxa:
            rejected["unverified_shared_background"] += 1
            continue
        if opposite:
            donors.add(opposite)
        genera = {taxa[accession] for accession in donors}
        if genera & excluded:
            rejected["held_out_genus"] += 1
            continue
        first = selected.setdefault(marker["id"], marker)
        if first != marker:
            raise ValueError(f"DNA libraries disagree on marker {marker['id']}")
        retained_genera.update(genera)
    return list(selected.values()), dict(training_genera=sorted(retained_genera), rejected=rejected)


def include_dna_libraries(pack, paths, excluded):
    markers, rules, sources = [], set(), []
    for path in paths:
        raw = path.read_bytes()
        document = json.loads(raw)
        if document.get("format_version") not in (1, 2) or not document.get("markers"):
            raise ValueError(f"{path}: expected an existing format 1 or 2 DNA marker array")
        markers.extend(document["markers"])
        rules.add(document.get("recruit_support", "window"))
        sources.append(dict(name=path.name, sha256=hashlib.sha256(raw).hexdigest()))
    if len(rules) > 1:
        raise ValueError("DNA libraries use different recruitment support rules")
    keep, audit = dna_with_audited_donors(markers, excluded)
    if not keep:
        raise ValueError("No DNA markers passed the donor audit")
    pack["markers"] = keep
    pack.pop("recruit_support", None)
    if rules != {"window"}:
        pack["recruit_support"] = rules.pop()
    pack["metadata"]["dna_libraries"] = sources
    pack["metadata"]["dna_donor_audit"] = audit
    if len(sources) == 1:
        pack["metadata"]["dna_library_sha256"] = sources[0]["sha256"]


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
        source_counts["records"] += 1
        genus = protein_donor_genus(donor)
        if genus is None:
            source_counts["unverified_donor_taxon"] += 1
            continue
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
    parser.add_argument("--exclude-list", type=Path, default=EXCLUDED_GENERA,
                        help="one held-out genus per line (default: repository exclusion list)")
    parser.add_argument("--exclude-genus", action="append", default=[])
    parser.add_argument("--dna-library", type=Path, action="append", default=[])
    args = parser.parse_args()
    if not 1 <= args.representatives <= 8:
        parser.error("--representatives must be 1 to 8")
    excluded, exclude_sha = read_exclusions(args.exclude_list, args.exclude_genus)
    metadata = dict(excluded_genera=sorted(excluded), exclude_list_sha256=exclude_sha,
                    per_family_limit=args.representatives, input_panels={},
                    protein_donor_policy="named_binomial_without_placeholder_or_ambiguous_taxa")
    pack = dict(format_version=3, name="cross-kingdom-protein-anchors", metadata=metadata, protein_profiles={})
    for name, (filename, default, allowed) in LINEAGES.items():
        p, stats = profile(args.panel_dir / filename, default, allowed, excluded, args.representatives)
        pack["protein_profiles"][name] = p
        metadata["input_panels"][filename] = stats
    if args.dna_library:
        include_dna_libraries(pack, args.dna_library, excluded)
    with args.out.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(pack, handle, ensure_ascii=True, sort_keys=True, separators=(",", ":"))
        handle.write("\n")


if __name__ == "__main__":
    main()
