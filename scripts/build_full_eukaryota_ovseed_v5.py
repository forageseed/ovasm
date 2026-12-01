#!/usr/bin/env python3
"""Add distributed, genus-supported short residue masks to an audited v4 pack."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
from itertools import product
import json
from pathlib import Path
import subprocess

from build_full_eukaryota_ovseed import Donor, GENETIC_CODES, read_genbank, select_representatives
from build_ovseed_motifs import REDUCE, file_digest, nuclear_proteins

AA = "ACDEFGHIKLMNPQRSTVWY"
WIDTH = 6
MAX_SPAN = 38
MAX_REDUCED_KEYS = 32
MAX_RESIDUES_PER_POSITION = 5
MAX_PACK_BYTES = 1_500_000
MAX_CANDIDATES_PER_FAMILY = 18
TARGET_LIMITS = {
    ("chlorophyta", "mitochondrion"): 125, ("chlorophyta", "plastid"): 130,
    ("rhodophyta", "mitochondrion"): 135, ("rhodophyta", "plastid"): 145,
    ("stramenopiles", "mitochondrion"): 110, ("stramenopiles", "plastid"): 85,
    ("alveolata", "mitochondrion"): 130,
    ("amoebozoa_other", "mitochondrion"): 125, ("amoebozoa_other", "plastid"): 70,
    ("metazoa", "mitochondrion"): 145,
}


@dataclass(frozen=True)
class Observation:
    index: int
    start: int
    gap: int
    left: str
    right: str


@dataclass(frozen=True)
class Candidate:
    donor: Donor
    start: int
    column: int
    low: int
    high: int
    left: str
    right: str
    left_sets: tuple
    right_sets: tuple
    supporting: tuple
    regions: frozenset

    def score(self):
        degeneracy = sum(map(len, self.left_sets + self.right_sets))
        return len({d.genus for d in self.supporting}), len(self.regions), -self.high, -degeneracy

    def membership(self, i):
        donor = self.donor
        result = {"id": f"s5-{i:04}", "target": donor.target, "family": donor.family,
                  "layer": "short_bitmask", "lineages": [donor.lineage],
                  "left": self.left, "right": self.right, "left_allowed": self.left_sets,
                  "right_allowed": self.right_sets, "gap_min_aa": self.low, "gap_max_aa": self.high}
        if donor.lineage == "metazoa":
            result["genetic_codes"] = [13]
        return result


def load_donors(manifests, excluded):
    records = {}
    for path in manifests:
        source = json.loads(path.read_bytes())["records"]
        for accession, spec in source.items():
            if spec["role"] == "donor":
                records[accession] = spec
    result = []
    for accession, spec in sorted(records.items()):
        for donor in read_genbank(spec, accession):
            if donor.genus in excluded:
                raise ValueError(f"Excluded genus {donor.genus} entered the donor manifest")
            if donor.lineage in GENETIC_CODES or (donor.lineage == "metazoa" and donor.genetic_code == 13):
                result.append(donor)
    if not any(d.lineage == "metazoa" for d in result):
        raise ValueError("Versioned table 13 donors are required")
    return result


def alignment(family, mafft, log):
    data = "".join(f">{idx}\n{d.sequence}\n" for idx, d in enumerate(family)).encode()
    source = log.with_suffix(".fasta")
    source.write_bytes(data)
    with log.open("wb") as stream:
        proc = subprocess.run([mafft, "--quiet", "--retree", "1", "--maxiterate", "0", "--thread", "1", str(source)],
                              stdout=subprocess.PIPE, stderr=stream, check=True)
    result = {}
    for line in proc.stdout.decode().splitlines():
        if line.startswith(">"):
            key = int(line[1:].split()[0])
            result[key] = ""
        else:
            result[key] += line.strip().upper()
    assert len(result) == len(family) and all(d.sequence == result[i].replace("-", "") for i, d in enumerate(family))
    return [result[i] for i in range(len(family))]


def prefix_positions(seq):
    before = [0]
    for aa in seq:
        before.append(before[-1] + (aa != "-"))
    return before


def reduced_product(sets):
    width = 1
    for allowed in sets:
        width *= len(set("".join(allowed).translate(REDUCE)))
    return width


def pattern_cluster(reference, observations, family):
    if len(observations) < 2:
        return None
    model = reference.left + reference.right
    reduced = model.translate(REDUCE)

    def similarity(item):
        seq = item.left + item.right
        return sum(a == b for a, b in zip(model, seq)), sum(a == b for a, b in zip(reduced, seq.translate(REDUCE)))

    sets = tuple({aa} for aa in model)
    cluster = [reference]
    genera = {family[reference.index].genus}
    for obs in sorted(observations, key=lambda o: (similarity(o), -abs(o.gap - reference.gap), -o.index), reverse=True):
        if family[obs.index].genus in genera:
            continue
        exact, grouped = similarity(obs)
        if (exact < 5 and grouped < 8) or grouped < 6:
            continue
        proposed = tuple(s | {aa} for s, aa in zip(sets, obs.left + obs.right))
        if any(len(s) > MAX_RESIDUES_PER_POSITION for s in proposed):
            continue
        keys_left = reduced_product(proposed[:WIDTH])
        keys_right = reduced_product(proposed[WIDTH:])
        if max(keys_left, keys_right) > MAX_REDUCED_KEYS or keys_left * keys_right > 144:
            continue
        cluster.append(obs)
        genera.add(family[obs.index].genus)
        sets = proposed
    if len(genera) < 2:
        return None
    return tuple("".join(sorted(x)) for x in sets), cluster


def observations_for(family, aligned, prefixes, starts, ends, max_gap):
    left_start, right_start = starts
    left_end, right_end = ends
    hits = []
    for idx, string in enumerate(aligned):
        before = prefixes[idx]
        gap = before[right_start] - before[left_start]
        if gap < WIDTH or gap > max_gap:
            continue
        if before[left_end] - before[left_start] != WIDTH or before[right_end] - before[right_start] != WIDTH:
            continue
        left = string[left_start:left_end].replace("-", "")
        right = string[right_start:right_end].replace("-", "")
        if (len(set(left.translate(REDUCE))) < 3 or len(set(right.translate(REDUCE))) < 3
                or string[left_start] == "-" or string[right_start] == "-"):
            continue
        hits.append(Observation(idx, before[left_start], gap, left, right))
    return hits


def nominate(job):
    key, input_donors, mafft, tmp = job
    lineage, target, family_id = key
    by_genus = defaultdict(list)
    for donor in sorted(input_donors, key=lambda x: (-len(x.sequence), x.accession)):
        if len(by_genus[donor.genus]) < 2:
            by_genus[donor.genus].append(donor)
    family = [d for genus in sorted(by_genus) for d in by_genus[genus]]
    if len(by_genus) < 2:
        return key, []
    log = tmp / f"{lineage}.{target}.{family_id}.log"
    aligned = alignment(family, mafft, log)
    prefixes = [prefix_positions(string) for string in aligned]
    centers = [family.index(d) for d in select_representatives(family, cap=4)]
    max_gap = 12 if lineage == "rhodophyta" else MAX_SPAN - 2 * WIDTH
    gaps = (6, 8, 10) if lineage == "rhodophyta" else (6, 8, 11, 15, 20)
    best = {}
    for idx in centers:
        columns = [c for c, letter in enumerate(aligned[idx]) if letter != "-"]
        for left in range(0, len(columns) - 2 * WIDTH + 1, 4):
            for gap in gaps:
                right = left + gap
                if right + WIDTH > len(columns):
                    continue
                starts = columns[left], columns[right]
                ends = columns[left + WIDTH - 1] + 1, columns[right + WIDTH - 1] + 1
                obs = observations_for(family, aligned, prefixes, starts, ends, max_gap)
                center = next((row for row in obs if row.index == idx), None)
                if center is None:
                    continue
                valid = [row for row in obs if abs(row.gap - center.gap) <= 2]
                fitted = pattern_cluster(center, valid, family)
                if fitted is None:
                    continue
                allowed, supporters = fitted
                candidate = Candidate(family[idx], left, starts[0], min(v.gap for v in supporters),
                                      max(v.gap for v in supporters), center.left, center.right,
                                      allowed[:WIDTH], allowed[WIDTH:], tuple(family[v.index] for v in supporters),
                                      frozenset((family[v.index].genus, v.start // 14) for v in supporters))
                # Keep the best distinct placement per representative per small
                # alignment interval, then spread candidates across the gene.
                slot = starts[0] // 13, family[idx].genus
                if slot not in best or candidate.score() > best[slot].score():
                    best[slot] = candidate
    chosen = []
    remaining = sorted(best.values(), key=lambda c: (c.donor.accession, c.column, c.high))
    covered = set()
    while remaining and len(chosen) < MAX_CANDIDATES_PER_FAMILY:
        idx = max(range(len(remaining)), key=lambda i: (
            len(remaining[i].regions - covered), *remaining[i].score()))
        hit = remaining.pop(idx)
        if not (hit.regions - covered) and len(chosen) >= 4:
            break
        chosen.append(hit)
        covered.update(hit.regions)
    return key, chosen


def recognized(sequence, i, sets):
    return all(sequence[i + offset] in allowed for offset, allowed in enumerate(sets))


def fits_gap(gap, low, high):
    expected = 3 * min(max(gap, low), high)
    return abs(3 * gap - expected) <= min(24, max(4, expected // 8))


def screen(candidates, donors, profiles, negatives, excluded):
    left_index = defaultdict(list)
    for i, motif in enumerate(candidates):
        groups = [sorted(set(s.translate(REDUCE))) for s in motif.left_sets]
        for variant in product(*groups):
            left_index["".join(variant)].append(i)
    denied = set()
    backgrounds = {}

    def check(protein, target=None, family=None):
        reduced = protein.translate(REDUCE)
        end = len(protein) - WIDTH
        for p in range(end - WIDTH + 1):
            for idx in left_index.get(reduced[p:p + WIDTH], ()):
                motif = candidates[idx]
                if idx in denied or (motif.donor.target == target and motif.donor.family == family):
                    continue
                if not recognized(protein, p, motif.left_sets):
                    continue
                start = max(WIDTH, motif.low - 3)
                stop = min(end - p, motif.high + 4)
                if any(fits_gap(offset, motif.low, motif.high)
                       and recognized(protein, p + offset, motif.right_sets)
                       for offset in range(start, stop + 1)):
                    denied.add(idx)

    for donor in donors:
        check(donor.sequence, donor.target, donor.family)
    for profile in profiles.values():
        for family in profile["families"]:
            for rep in family["representatives"]:
                check(rep["sequence"], family["target"], family["id"])
    wrong_organelle = len(denied)
    for path in negatives:
        stats, proteins = nuclear_proteins(path, excluded)
        before = len(denied)
        for seq in proteins:
            check(seq)
        backgrounds[path.name] = {**stats, "additional_rejected_pairs": len(denied) - before}
        print(path.name, "nucleus screened, newly excluded", len(denied) - before, flush=True)
    return [c for i, c in enumerate(candidates) if i not in denied], wrong_organelle, len(denied) - wrong_organelle, backgrounds


def select(candidates):
    pools = defaultdict(lambda: defaultdict(list))
    for candidate in candidates:
        d = candidate.donor
        pools[d.lineage, d.target][d.family].append(candidate)
    selected = []
    for group, families in sorted(pools.items()):
        used = Counter()
        covered = defaultdict(set)
        for _ in range(TARGET_LIMITS[group]):
            available = [c for family in sorted(families) for c in families[family]]
            if not available:
                break

            def rank(candidate):
                family = candidate.donor.family
                novel = len(candidate.regions - covered[family])
                return novel > 0, used[family] == 0, novel, -used[family], *candidate.score()

            best = max(available, key=rank)
            gene = best.donor.family
            families[gene].remove(best)
            covered[gene].update(best.regions)
            used[gene] += 1
            selected.append(best)
    return selected


def build(args):
    base = json.loads(args.v4.read_bytes())
    assert base["format_version"] == 4
    before = len(base["protein_motif_pairs"])
    excluded = set(base["metadata"]["excluded_genera"])
    donors = load_donors(args.donors, excluded)
    groups = defaultdict(list)
    for d in donors:
        if (d.lineage, d.target) in TARGET_LIMITS:
            groups[d.lineage, d.target, d.family].append(d)
    args.out.mkdir(parents=True, exist_ok=True)
    tmp = args.out.parent / "training/alignment"
    tmp.mkdir(parents=True, exist_ok=True)
    nominees = []
    work = [(key, values, args.mafft, tmp) for key, values in sorted(groups.items())]
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for i, (key, group) in enumerate(pool.map(nominate, work), 1):
            nominees.extend(group)
            if i % 50 == 0:
                print(i, "/", len(work), "families aligned with", len(nominees), "candidates", flush=True)
    print("Screening", len(nominees), "candidates from", len(donors), "accessioned CDS", flush=True)
    survivors, wrong_organelle, nuclear, backgrounds = screen(
        nominees, donors, base["protein_profiles"], args.background, excluded)
    designed = select(survivors)
    base["format_version"] = 5
    base["name"] = "full-eukaryota-organellar-short-bitmask-v5"
    base["metadata"]["short_bitmask"] = {
        "base_v4_sha256": file_digest(args.v4), "maximum_span_amino_acids": MAX_SPAN,
        "holdout_genus_count": len(excluded), "minimum_donor_genera": 2,
    }
    provenance = []
    counts = Counter()
    per_family = defaultdict(set)
    motifs = base["protein_motif_pairs"]

    def compact(item):
        return json.dumps(item, separators=(",", ":"), sort_keys=True)

    size = len(compact(base).encode()) + 1
    # Interleave target groups so a tight byte budget cannot exhaust the
    # space before the last taxonomic profile is visited.
    grouped = defaultdict(list)
    for item in designed:
        grouped[item.donor.lineage, item.donor.target].append(item)
    for offset in range(max(map(len, grouped.values()))):
        for (lineage, target), items in sorted(grouped.items()):
            if offset >= len(items):
                continue
            c = items[offset]
            r = c.membership(len(provenance) + 1)
            row_bytes = len(compact(r).encode()) + 1
            if size + row_bytes > MAX_PACK_BYTES:
                continue
            assert len(c.left) + c.high + len(c.right) <= MAX_SPAN
            assert c.donor.genus not in excluded and all(x.genus not in excluded for x in c.supporting)
            motifs.append(r)
            size += row_bytes
            d = c.donor
            counts[lineage, target] += 1
            per_family[lineage, target].add(d.family)
            provenance.append({
                "motif_id": r["id"], "lineage": lineage, "target": target, "family": d.family,
                "representative_protein_accession": d.accession, "representative_genome_accession": d.genome,
                "representative_species": d.species, "representative_genus": d.genus, "translation_table": d.genetic_code,
                "representative_start_aa_1based": c.start + 1, "supporting_genus_count": len(c.supporting),
                "supporting_protein_accessions": ",".join(x.accession for x in c.supporting),
                "supporting_genomic_accessions": ",".join(x.genome for x in c.supporting),
                "supporting_genera": ",".join(x.genus for x in c.supporting),
                "minimum_gap_aa": c.low, "maximum_gap_aa": c.high,
                "maximum_span_aa_including_both_anchors": len(c.left) + c.high + len(c.right),
            })
    for target in TARGET_LIMITS:
        if not counts[target]:
            raise ValueError(f"No verified masked motif for {target}")
    result = (compact(base) + "\n").encode()
    assert len(result) == size and size <= MAX_PACK_BYTES
    (args.out / "full-eukaryota.v5.ovseed.json").write_bytes(result)
    fields = list(provenance[0])
    with (args.out / "bitmask-motif-accessions.tsv").open("w", newline="") as out:
        table = csv.DictWriter(out, fields, delimiter="\t", lineterminator="\n")
        table.writeheader()
        table.writerows(provenance)
    stats = {"format_version": 5, "bytes": size, "legacy_pairs": before, "new_pairs": len(provenance),
             "excluded_genera": len(excluded), "nominated_pairs": len(nominees),
             "wrong_organelle_or_family_rejected": wrong_organelle, "nuclear_rejected": nuclear,
             "nuclear_backgrounds": backgrounds,
             "added_by_target": {f"{l}:{t}": {"pairs": counts[l, t], "families": len(per_family[l, t])}
                                 for l, t in sorted(counts)}}
    (args.out / "pack-audit.json").write_text(json.dumps(stats, indent=2, ensure_ascii=False) + "\n")
    (args.out / "excluded_genera.txt").write_text("\n".join(sorted(excluded)) + "\n")
    print("Wrote", size, "bytes with", len(provenance), "new motif pairs", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--v4", required=True, type=Path)
    parser.add_argument("--donors", action="append", required=True, type=Path)
    parser.add_argument("--background", action="append", required=True, type=Path)
    parser.add_argument("--mafft", required=True)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--out", type=Path, required=True)
    build(parser.parse_args())


if __name__ == "__main__":
    main()
