#!/usr/bin/env python3
"""Build leave-out OVASM protein motif pairs from named organelle CDS and annotated nuclear CDS."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass, field
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import sys

from build_cross_kingdom_ovseed import (
    EXCLUDED_GENERA, dna_with_audited_donors, genus_of, include_dna_libraries, read_exclusions,
)

LINEAGES = ("landplants", "metazoa", "fungi")
PANELS = dict(zip(LINEAGES, (
    "organelle_proteins.faa", "metazoa_mito_proteins.faa", "fungi_mito_proteins.faa",
)))
TARGETS = {"mito": "mitochondrion", "mitochondrion": "mitochondrion", "plastid": "plastid", "pt": "plastid"}
GROUPS = ("A", "C", "DENQ", "FWY", "G", "H", "ILMV", "KR", "P", "ST")
REDUCE = str.maketrans({aa: str(i) for i, group in enumerate(GROUPS) for aa in group})
BINOMIAL = re.compile(r"^([A-Z][a-z]+)[_ ]([a-z][a-z-]+)(?=[_ .\t]|$)")
VALID = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{12,}\Z")
ASSEMBLY_CLASSES = {"Chromosome", "Linkage Group"}


def fasta(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8") as stream:
        name, parts = "", []
        for line in stream:
            line = line.strip()
            if line.startswith(">"):
                if name:
                    yield name, "".join(parts).upper().rstrip("*")
                name, parts = line[1:], []
            elif line:
                if not name:
                    raise ValueError(f"Sequence before FASTA header in {path}")
                parts.append(line)
        if name:
            yield name, "".join(parts).upper().rstrip("*")


def file_digest(path):
    with path.open("rb") as handle:
        digest = hashlib.sha256()
        for chunk in iter(lambda: handle.read(2**20), b""):
            digest.update(chunk)
        return digest.hexdigest()


def species_of(text):
    match = BINOMIAL.match(text)
    if match and match[2] not in {"sp", "spp", "unknown", "unclassified"}:
        return " ".join(match.groups())
    return None


def is_excluded(species, excluded):
    return species.split()[0].casefold() in excluded


def donors_from_panels(root, survey_path, excluded):
    survey = defaultdict(set)
    annotated_accessions = {}
    with survey_path.open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            lineage, target, species, accession = (row[key] for key in ("lineage", "target", "species", "accession"))
            if lineage not in LINEAGES or target not in TARGETS.values() or species_of(species) != species:
                raise ValueError(f"Invalid survey row {row!r}")
            if not is_excluded(species, excluded):
                key = (lineage, target, accession)
                if key in annotated_accessions:
                    raise ValueError(f"Duplicate surveyed accession {key!r}")
                annotated_accessions[key] = species
                survey[lineage, target].add(species)
    families = defaultdict(lambda: defaultdict(lambda: defaultdict(set)))
    audit = {}
    for lineage, filename in PANELS.items():
        path = root / filename
        counts = Counter()
        for name, sequence in fasta(path):
            fields = name.split("|")
            if len(fields) < 4 or fields[0] not in TARGETS:
                counts["unverified_header"] += 1
                continue
            target, family, species, accession = TARGETS[fields[0]], fields[1].casefold(), species_of(fields[2]), fields[3]
            if species and is_excluded(species, excluded):
                counts["excluded_genus"] += 1
                continue
            if annotated_accessions.get((lineage, target, accession)) != species or species is None:
                counts["not_audited_survey_accession"] += 1
                continue
            if not VALID.fullmatch(sequence) or not re.fullmatch("[a-z0-9._-]+", family):
                counts["invalid_sequence_or_family"] += 1
                continue
            families[target, family][lineage][species].add(sequence)
            counts["accepted_records"] += 1
        audit[lineage] = dict(path=str(path.resolve()), sha256=file_digest(path), **counts)
    return families, survey, audit


def nuclear_proteins(directory, excluded):
    name = directory.name
    origin = (directory / "origin.tsv").read_text().strip().split("\t")
    if len(origin) != 2 or origin[0] not in LINEAGES:
        raise ValueError(f"Missing annotation source metadata under {directory}")
    assembly = directory / f"{name}_assembly_report.txt"
    features = directory / f"{name}_feature_table.txt.gz"
    proteins = directory / f"{name}_protein.faa.gz"
    chromosome_accessions, species = set(), None
    with assembly.open() as stream:
        for line in stream:
            if line.startswith("# Organism name:"):
                species = species_of(line.split(":", 1)[1].strip())
            if line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) >= 9 and fields[3] in ASSEMBLY_CLASSES:
                chromosome_accessions.update(x for x in (fields[4], fields[6]) if x != "na")
    if not species or is_excluded(species, excluded):
        raise ValueError(f"Invalid or held-out background organism in {assembly}")
    annotated = set()
    with gzip.open(features, "rt", encoding="utf-8") as stream:
        columns = stream.readline().lstrip("# ").rstrip("\r\n").split("\t")
        for row in csv.DictReader(stream, delimiter="\t", fieldnames=columns):
            if row["genomic_accession"] in chromosome_accessions and row["feature"] == "CDS" and row["product_accession"]:
                annotated.add(row["product_accession"])
    if not annotated:
        raise ValueError(f"No annotated nuclear CDS in {features}")
    stats = dict(
        species=species, lineage=origin[0], source=origin[1], annotated_accessions=len(annotated),
        assembly_sha256=file_digest(assembly), feature_sha256=file_digest(features), fasta_sha256=file_digest(proteins),
        fasta_nuclear_records=0, unique_sequences=0, sequence_residues=0,
        selection="CDS protein accession explicitly assigned to a nuclear chromosome or linkage group in assembly and feature reports",
    )

    def sequences():
        seen = set()
        for title, sequence in fasta(proteins):
            if title.split()[0] not in annotated:
                continue
            stats["fasta_nuclear_records"] += 1
            if len(sequence) >= 12 and sequence not in seen:
                seen.add(sequence)
                stats["unique_sequences"] += 1
                stats["sequence_residues"] += len(sequence)
                yield sequence

    return stats, sequences()


@dataclass
class Occurrences:
    species_mask: int = 0
    min_gap: int = 81
    max_gap: int = 0
    position: int = 0

    def add(self, species_bit, gap, position):
        if not self.species_mask:
            self.position = position
        self.species_mask |= species_bit
        self.min_gap = min(self.min_gap, gap)
        self.max_gap = max(self.max_gap, gap)


@dataclass
class Pair:
    target: str
    family: str
    left: str
    right: str
    start: int
    low: int
    high: int
    layer: str
    lineages: tuple
    support: dict
    denominators: dict
    family_denominators: dict
    rejected_backgrounds: set = field(default_factory=set)
    exact_backgrounds: dict = field(default_factory=lambda: {"left": set(), "right": set()})
    rendered: tuple | None = None


def count_pairs(records, width):
    species_hits = defaultdict(int)
    reduced = []
    for i, (_, _, sequences) in enumerate(records):
        bit = 1 << i
        for sequence in sorted(sequences):
            seq = sequence.translate(REDUCE)
            reduced.append((bit, seq))
            for start in range(len(seq) - width + 1):
                species_hits[seq[start:start + width]] |= bit
    eligible = {motif for motif, bits in species_hits.items() if bits.bit_count() >= 2}
    counts = {}
    for species_bit, sequence in reduced:
        starts = [
            (start, motif) for start in range(len(sequence) - width + 1)
            if (motif := sequence[start:start + width]) in eligible
        ]
        for i, (left_start, left) in enumerate(starts):
            for j in range(i + 1, len(starts)):
                right_start, right = starts[j]
                gap = right_start - left_start
                if gap > 80:
                    break
                if gap < width:
                    continue
                key = (left, right)
                hit = counts.get(key)
                if hit is None:
                    hit = counts[key] = Occurrences()
                hit.add(species_bit, gap, left_start)
    return counts


def rank(pair):
    support = min(pair.support[g] / pair.denominators[g] for g in pair.lineages)
    return (-len(pair.lineages), -support, -sum(pair.support.values()), len(pair.left),
            pair.high - pair.low, pair.low, pair.left, pair.right)


def nominate(families, survey, widths, shortlist, minimum_core_species):
    candidates, before = [], Counter()
    for (target, family), by_lineage in sorted(families.items()):
        denoms = {g: len(survey[g, target]) for g in LINEAGES}
        family_denoms = {g: len(by_lineage.get(g, {})) for g in LINEAGES}
        records = [(g, s, seqs) for g in LINEAGES for s, seqs in sorted(by_lineage.get(g, {}).items())]
        masks = {g: sum(1 << i for i, row in enumerate(records) if row[0] == g) for g in LINEAGES}
        for width in widths:
            grouped = defaultdict(list)
            for (left, right), hit in count_pairs(records, width).items():
                support = {g: (hit.species_mask & masks[g]).bit_count() for g in LINEAGES}
                shared = tuple(g for g in LINEAGES if denoms[g] >= minimum_core_species
                               and support[g] >= math.ceil(.80 * denoms[g]))
                family_hits = tuple(g for g in LINEAGES if support[g] >= max(2, math.ceil(.20 * denoms[g])))
                if hit.max_gap - hit.min_gap > 20:
                    continue
                if len(shared) == len(LINEAGES):
                    layer, groups = "cross_kingdom_core", shared
                elif shared:
                    layer, groups = "lineage_core", shared
                elif family_hits:
                    layer, groups = "family_specific", family_hits
                else:
                    continue
                before[layer] += 1
                grouped[layer, groups].append(Pair(
                    target, family, left, right, hit.position, hit.min_gap, hit.max_gap,
                    layer, groups, support, denoms, family_denoms,
                ))
            for (layer, _), group in grouped.items():
                if layer == "cross_kingdom_core":
                    candidates.extend(group)
                    continue
                diverse = []
                for pair in sorted(group, key=rank):
                    if sum(abs(pair.start - prev.start) < width for prev in diverse) >= 3:
                        continue
                    diverse.append(pair)
                    if len(diverse) >= shortlist:
                        break
                candidates.extend(diverse)
    return candidates, before


def matching_positions(sequence, left, right, low, high):
    start = sequence.find(left)
    while start >= 0:
        stop = min(len(sequence), start + high + len(right))
        right_start = sequence.find(right, start + low, stop)
        while right_start >= 0:
            yield start, right_start
            right_start = sequence.find(right, right_start + 1, stop)
        start = sequence.find(left, start + 1)


def negative_protein(pair, annotation):
    if annotation is None or annotation[0] != pair.target:
        return True
    # The shared tier identifies a compartment. An overlapping ORF in that
    # compartment can contain the same real conserved coding sequence.
    return pair.layer != "cross_kingdom_core" and annotation[1] != pair.family


def screen(candidates, families, backgrounds, minimum_core_species, exclude_exact):
    lookups = defaultdict(list)
    exact = defaultdict(list)
    for pair in candidates:
        lookups[pair.left[:6]].append(pair)
        if exclude_exact:
            pair.rendered = representation(pair, families, minimum_core_species)
            motif = pair.rendered[0]
            for side in ("left", "right"):
                exact[motif[side][:6]].append((pair, side, motif[side]))

    def inspect(sequence, source, positive=None):
        reduced = sequence.translate(REDUCE)
        for start in range(len(reduced) - 5):
            for pair in lookups.get(reduced[start:start + 6], ()):
                if source in pair.rejected_backgrounds or not negative_protein(pair, positive):
                    continue
                if not reduced.startswith(pair.left, start):
                    continue
                low, high = max(len(pair.left), pair.low - 4), min(80, pair.high + 4)
                if reduced.find(pair.right, start + low, start + high + len(pair.right)) >= 0:
                    pair.rejected_backgrounds.add(source)
        if exact:
            for start in range(len(sequence) - 5):
                for pair, side, anchor in exact.get(sequence[start:start + 6], ()):
                    if source in pair.exact_backgrounds[side] or not negative_protein(pair, positive):
                        continue
                    if sequence.startswith(anchor, start):
                        pair.exact_backgrounds[side].add(source)

    organelle_sequences = Counter()
    for key, lineages in sorted(families.items()):
        for lineage, records in sorted(lineages.items()):
            seen = set()
            source = f"organelle:{lineage}:{key[0]}"
            for seqs in records.values():
                for sequence in seqs:
                    if sequence in seen:
                        continue
                    seen.add(sequence)
                    organelle_sequences[source] += 1
                    inspect(sequence, source, key)

    nuclear_audit = {}
    for name, stats, sequences in backgrounds:
        nuclear_audit[name] = stats
        for sequence in sequences:
            inspect(sequence, name)
        print(f"Screened {stats['unique_sequences']} nuclear proteins from {stats['species']}", file=sys.stderr, flush=True)
    if {stats["lineage"] for stats in nuclear_audit.values() if stats["unique_sequences"]} != set(LINEAGES):
        raise ValueError("Each lineage needs a nonempty annotated nuclear protein background")
    return dict(nuclear=nuclear_audit, non_target_organelle=organelle_sequences)


def exact_filter_audit(candidates):
    eligible = [pair for pair in candidates if not pair.rejected_backgrounds]
    removed = [pair for pair in eligible if any(pair.exact_backgrounds.values())]
    return dict(
        eligible_after_paired_background=len(eligible),
        extra_pairs_removed=len(removed),
        exact_left_hits=sum(bool(p.exact_backgrounds["left"]) for p in removed),
        exact_right_hits=sum(bool(p.exact_backgrounds["right"]) for p in removed),
        exact_both_hits=sum(all(p.exact_backgrounds.values()) for p in removed),
        distinct_literal_anchors_removed=len({
            p.rendered[0][side] for p in removed for side in ("left", "right") if p.exact_backgrounds[side]
        }),
        removed_by_layer=Counter(p.layer for p in removed),
        removed_by_background=Counter(source for p in removed for source in set.union(*p.exact_backgrounds.values())),
    )


def representation(pair, families, minimum_core_species):
    columns = [Counter() for _ in range(len(pair.left) + len(pair.right))]
    observed_starts = set()
    for group in pair.lineages:
        for sequences in families[pair.target, pair.family][group].values():
            variants = [set() for _ in columns]
            species_match = False
            for seq in sorted(sequences):
                reduced = seq.translate(REDUCE)
                for left, right in matching_positions(reduced, pair.left, pair.right, pair.low, pair.high):
                    species_match = True
                    observed_starts.add(right - left)
                    amino_acids = seq[left:left + len(pair.left)] + seq[right:right + len(pair.right)]
                    for subset, aa in zip(variants, amino_acids):
                        subset.add(aa)
            if species_match:
                for column, subset in zip(columns, variants):
                    column.update(subset)
    if not all(columns):
        raise ValueError(f"Selected pair lacks provenance {pair!r}")
    preferred = [min(column, key=lambda aa: (-column[aa], aa)) for column in columns]
    independent = sum(pair.support[g] for g in pair.lineages)
    fixed = {i for i, column in enumerate(columns) if len(column) == 1 and independent >= minimum_core_species}
    width = len(pair.left)
    identity = (pair.target, pair.family, pair.left, pair.right, pair.low, pair.high, pair.layer, *pair.lineages)
    motif_id = "mp-" + hashlib.sha256("|".join(map(str, identity)).encode()).hexdigest()[:16]
    motif = dict(
        id=motif_id, target=pair.target, family=pair.family, left="".join(preferred[:width]),
        right="".join(preferred[width:]), gap_min_aa=min(observed_starts), gap_max_aa=max(observed_starts),
        layer=pair.layer, lineages=list(pair.lineages),
        left_fixed=sorted(i for i in fixed if i < width),
        right_fixed=sorted(i - width for i in fixed if i >= width),
    )
    evidence = dict(
        id=motif_id, support_species=pair.support, survey_denominator=pair.denominators,
        same_family_denominator=pair.family_denominators, observed_gap_aa=sorted(observed_starts),
        observed_residues=[dict(sorted(x.items())) for x in columns],
    )
    return motif, evidence


def select_pairs(candidates, families, cap, minimum_core_species):
    order = {"cross_kingdom_core": 0, "lineage_core": 1, "family_specific": 2}
    selected, provenance, picked = [], [], defaultdict(list)
    for pair in sorted(candidates, key=lambda p: (order[p.layer], rank(p), p.target, p.family)):
        if pair.rejected_backgrounds or any(pair.exact_backgrounds.values()):
            continue
        keys = [(pair.target, pair.family, pair.layer, group) for group in pair.lineages]
        if any(len(picked[k]) >= cap or any(abs(pair.start - pos) < len(pair.left) for pos in picked[k]) for k in keys):
            continue
        motif, evidence = pair.rendered or representation(pair, families, minimum_core_species)
        selected.append(motif)
        provenance.append(evidence)
        for key in keys:
            picked[key].append(pair.start)
    return selected, provenance


def make_pack(args):
    excluded, exclude_sha = read_exclusions(args.exclude_list, args.exclude_genus)
    base = json.loads(args.base_pack.read_bytes())
    if base.get("format_version") != 3 or not base.get("protein_profiles"):
        raise ValueError("Base pack must be a format 3 package with genetic-code profiles")
    base_excluded = {g.casefold() for g in base.get("metadata", {}).get("excluded_genera", [])}
    if not excluded <= base_excluded:
        raise ValueError(f"Base protein pack has not excluded {sorted(excluded - base_excluded)}")
    represented = {
        genus_of(rep["id"])
        for profile in base["protein_profiles"].values()
        for family in profile["families"]
        for rep in family["representatives"]
    }
    if represented & excluded:
        raise ValueError(f"Base protein pack contains held-out genera: {sorted(represented & excluded)}")
    if args.dna_library:
        include_dna_libraries(base, args.dna_library, excluded)
    elif base.get("markers"):
        keep, _ = dna_with_audited_donors(base["markers"], excluded)
        if len(keep) != len(base["markers"]):
            raise ValueError("Base DNA pack contains held-out or unaudited markers")
    backgrounds_to_screen = [(path.name, *nuclear_proteins(path, excluded)) for path in args.background]
    families, survey, panel_audit = donors_from_panels(args.panel_dir, args.survey, excluded)
    print(f"Validated {len(backgrounds_to_screen)} annotated nuclear backgrounds and {len(families)} organelle families",
          file=sys.stderr, flush=True)
    candidates, hit_counts = nominate(families, survey, args.motif_length, args.shortlist, args.min_core_species)
    print(f"Shortlisted {len(candidates)} positive motif pairs", file=sys.stderr, flush=True)
    exclude_exact = args.background_policy == "paired-and-exact"
    backgrounds = screen(candidates, families, backgrounds_to_screen, args.min_core_species, exclude_exact)
    selected, provenance = select_pairs(candidates, families, args.pairs_per_family, args.min_core_species)
    if not selected:
        raise ValueError("No discriminative motif pairs passed the selection criteria")
    base["format_version"] = 4
    base["name"] = "cross-kingdom-held-out-motif-pairs"
    base["protein_motif_pairs"] = selected
    base["metadata"]["motif_construction"] = dict(
        layer_counts=Counter(p["layer"] for p in selected), survey_sha256=file_digest(args.survey),
        excluded_genera=sorted(excluded), motif_lengths=args.motif_length, background_policy=args.background_policy,
        exclude_list_sha256=exclude_sha, shared_core_background="nuclear_and_other_organelle",
    )
    audit = dict(
        survey_by_lineage_and_target={f"{g}:{t}": sorted(species) for (g, t), species in sorted(survey.items())},
        panel_audit=panel_audit, background_audit=backgrounds,
        excluded_genera=sorted(excluded), exclude_list_sha256=exclude_sha, survey_sha256=file_digest(args.survey),
        base_pack_sha256=file_digest(args.base_pack), dna_libraries=base["metadata"].get("dna_libraries", []),
        dna_donor_audit=base["metadata"].get("dna_donor_audit", {}),
        parameters=dict(
            motif_lengths=args.motif_length, core_species_min=args.min_core_species, core_fraction=.8,
            family_specific_fraction=.2, min_family_species=2, max_gap_aa=80, max_observed_gap_spread_aa=20,
            screen_gap_slack_aa=4, background_policy=args.background_policy,
            shortlist_per_nonshared_family_group_length=args.shortlist,
            shared_core_background="nuclear_and_other_organelle",
            retained_per_family_lineage_layer=args.pairs_per_family,
            fixed="a residue is fixed if invariant across all observations with sufficient independent species",
            denominator="all distinct curated organelle genomes with a verifiable annotation for the lineage and compartment",
        ),
        qualifying_pairs_before_shortlist=hit_counts,
        shortlisted_by_layer=Counter(p.layer for p in candidates),
        background_rejected=Counter(p.layer for p in candidates if p.rejected_backgrounds),
        exact_filter=exact_filter_audit(candidates) if exclude_exact else None,
        rejected_by_background=Counter(label for p in candidates for label in p.rejected_backgrounds),
        selected_by_layer=Counter(p["layer"] for p in selected),
        selected_by_lineage=Counter((g + ":" + p["layer"]) for p in selected for g in p["lineages"]),
        pairs=provenance,
    )
    return base, audit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel-dir", type=Path, required=True)
    parser.add_argument("--survey", type=Path, required=True, help="TSV: lineage, target, species, accession")
    parser.add_argument("--base-pack", type=Path, required=True)
    parser.add_argument("--dna-library", type=Path, action="append", default=[])
    parser.add_argument("--background", type=Path, action="append", required=True)
    parser.add_argument(
        "--background-policy", choices=("paired-and-exact", "paired"), default="paired-and-exact",
        help="Also reject any exact template-side motif in a background protein by default",
    )
    parser.add_argument("--exclude-list", type=Path, default=EXCLUDED_GENERA,
                        help="one held-out genus per line (default: repository exclusion list)")
    parser.add_argument("--exclude-genus", action="append", default=[])
    parser.add_argument("--motif-length", type=int, action="append", choices=range(6, 13))
    parser.add_argument("--min-core-species", type=int, default=5)
    parser.add_argument("--shortlist", type=int, default=36)
    parser.add_argument("--pairs-per-family", type=int, default=6)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--audit", type=Path, required=True)
    args = parser.parse_args()
    args.motif_length = sorted(set(args.motif_length or (6, 8)))
    if args.min_core_species < 2 or args.pairs_per_family < 1 or args.shortlist < args.pairs_per_family:
        parser.error("Need at least two independent core species and a shortlist large enough for the retention cap")
    if args.out.exists() or args.audit.exists() or args.out.resolve() == args.audit.resolve():
        parser.error("Pack and audit must be distinct unused paths")
    pack, audit = make_pack(args)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(pack, stream, sort_keys=True, ensure_ascii=True, separators=(",", ":"))
        stream.write("\n")
    audit["output_pack_sha256"] = file_digest(args.out)
    with args.audit.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(audit, stream, indent=2, sort_keys=True, ensure_ascii=True)
        stream.write("\n")
    print(json.dumps(audit["selected_by_layer"], sort_keys=True))


if __name__ == "__main__":
    main()
