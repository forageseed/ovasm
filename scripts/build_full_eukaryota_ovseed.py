#!/usr/bin/env python3
"""Extend the existing v4 pack with accessioned, genus-held-out organelle profiles."""

import argparse
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from pathlib import Path
import json
import re

from build_ovseed_motifs import REDUCE, file_digest, nuclear_proteins

ROOT = Path(__file__).resolve().parents[1]
OLD = ROOT / "seeddb/cross-kingdom-motifs.v4.ovseed.json"
EXCLUDED = ROOT / "data/lineage_panels.excluded_genera.txt"
VALID_AA = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{22,4096}\Z")
FAMILY = re.compile(r"(?:atp[0-9abdefghi]|co[bx][0-9]?|nad(?:[1-9]|4l)|pet[a-z]|ps[ab][a-z0-9]+|"
                    r"rbc[ls]|rpo[abc][0-9]?|rps[0-9]+|rpl[0-9]+|ccm[a-z0-9]+|mat[kr]|tuf[a-z]?)\Z")
GENETIC_CODES = {
    "chlorophyta": (1, [1, 4, 11, 16, 22]),
    "rhodophyta": (1, [1, 4, 11]),
    "stramenopiles": (1, [1, 4, 11, 23]),
    "alveolata": (4, [1, 4, 11]),
    "amoebozoa_other": (1, [1, 4, 11]),
}
CORES = {
    "mitochondrion": ("cob", "cox1", "cox2", "cox3", "nad1", "nad4", "nad5", "atp6"),
    "plastid": ("psba", "psbb", "psbc", "psbd", "psaa", "psab", "petb", "atpa", "atpb", "rbcl", "rpob"),
}
MT_ALVEOLATE = ("cob", "cox1", "cox3")
ALIAS = {
    "co1": "cox1", "coi": "cox1", "co2": "cox2", "coii": "cox2", "co3": "cox3", "coiii": "cox3",
    "cytb": "cob", "cytb1": "cob", "cob1": "cob", "nd1": "nad1", "nd2": "nad2",
    "nd3": "nad3", "nd4": "nad4", "nd4l": "nad4l", "nd5": "nad5", "nd6": "nad6",
}
REV = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class Donor:
    accession: str
    genome: str
    lineage: str
    target: str
    family: str
    species: str
    genus: str
    taxid: str
    taxonomy: str
    genetic_code: int
    sequence: str
    dna: str


def gene_id(gene, product, target):
    source = gene.lower().replace("-", "").replace("_", "")
    source = ALIAS.get(source, source)
    if FAMILY.fullmatch(source):
        return source
    if target != "mitochondrion":
        return ""
    text = product.lower()
    if "cytochrome b" == text:
        return "cob"
    cox = re.fullmatch(r"cytochrome c oxidase (?:subunit |polypeptide )?(i|ii|iii|1|2|3)", text)
    if cox:
        return "cox" + {"i": "1", "ii": "2", "iii": "3"}.get(cox[1], cox[1])
    nd = re.match(r"nadh(?: ubiquinone)? dehydrogenase subunit ([1-9](?:l)?)\b", text)
    if nd:
        return "nad" + nd[1]
    atp = re.match(r"atp (?:synthase|synthetase) subunit ([689])\b", text)
    return "atp" + atp[1] if atp else ""


def dna_span(location, whole):
    reverse = location.startswith("complement(") and location.endswith(")")
    location = location[11:-1] if reverse else location
    if location.startswith("join(") and location.endswith(")"):
        location = location[5:-1]
    sequence = []
    for span in location.split(","):
        bounds = re.fullmatch(r"<?(\d+)\.\.>?(\d+)", span)
        if bounds is None:
            return ""
        lo, hi = map(int, bounds.groups())
        if not 1 <= lo <= hi <= len(whole):
            return ""
        sequence.append(whole[lo - 1:hi])
    result = "".join(sequence)
    if reverse:
        result = result.translate(REV)[::-1]
    return result if 90 <= len(result) <= 4096 and not (set(result) - set("ACGT")) else ""


def read_genbank(record, refseq):
    path = Path(record["path"])
    if file_digest(path) != record["sha256"]:
        raise ValueError(f"RefSeq record changed after staging: {refseq}")
    text = path.read_text(encoding="utf-8")
    organism = record["datasets"]["organism"]
    species = organism["organism_name"]
    genus = species.split()[0].lower()
    taxonomy = re.search(r"^  ORGANISM[^\n]*\n((?: {12}[^\n]+\n)+)", text, re.M)
    if not taxonomy:
        raise ValueError(f"Missing NCBI taxonomic description for {refseq}")
    taxpath = " ".join(taxonomy[1].split())
    features, whole = text.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)
    sequence = re.sub(r"[^A-Za-z]", "", whole.split("\n//")[0]).upper()
    for part in re.finditer(r"^     CDS +([\s\S]*?)(?=^     \S|\Z)", features, re.M):
        head, *tail = re.split(r"\n\s{21}/", part[1])
        values = {}
        for qualifier in tail:
            key, sep, value = qualifier.partition("=")
            if sep:
                separator = "" if key == "translation" else " "
                values[key] = separator.join(value.strip().strip('"').split())
        protein = values.get("translation", "").removesuffix("*")
        prot_id = values.get("protein_id", "")
        family = gene_id(values.get("gene", ""), values.get("product", ""), record["target"])
        if not (prot_id and family and VALID_AA.fullmatch(protein)):
            continue
        yield Donor(prot_id, refseq, record["lineage"], record["target"], family, species, genus,
                    str(organism["tax_id"]), taxpath, int(values.get("transl_table", "1")), protein,
                    dna_span("".join(head.split()), sequence))


def words(seq, width):
    return {seq[i:i + width] for i in range(len(seq) - width + 1)}


def select_representatives(donors, cap=5):
    candidates = sorted(set(donors), key=lambda d: (d.genus, -len(d.sequence), d.accession))
    words_by = [words(d.sequence.translate(REDUCE), 5) for d in candidates]
    seen_genera, seen_taxa, selected = set(), set(), []
    covered = 0
    scores = []
    for signature in words_by:
        scores.append(sum(1 << i for i, other in enumerate(words_by)
                          if len(signature & other) >= max(6, min(len(signature), len(other)) // 4)))
    while len(selected) < cap:
        feasible = [i for i, d in enumerate(candidates) if d.genus not in seen_genera]
        if not feasible:
            break
        chosen = max(feasible, key=lambda i: ((scores[i] & ~covered).bit_count(),
                                               candidates[i].taxonomy not in seen_taxa, len(words_by[i]), -i))
        if len(selected) >= 2 and not (scores[chosen] & ~covered):
            break
        donor = candidates[chosen]
        seen_genera.add(donor.genus)
        seen_taxa.add(donor.taxonomy)
        selected.append(donor)
        covered |= scores[chosen]
    return selected


@dataclass(frozen=True)
class Pair:
    target: str
    family: str
    left: str
    right: str
    low: int
    high: int
    supported: frozenset
    left_aa: str
    right_aa: str


def nominate_pairs(positive):
    for (target, family), groups in sorted(positive.items()):
        if family not in CORES[target]:
            continue
        observed = defaultdict(dict)
        for lineage, donors in sorted(groups.items()):
            for donor in donors:
                reduced = donor.sequence.translate(REDUCE)
                for width in (6, 8):
                    windows = [reduced[i:i + width] for i in range(len(reduced) - width + 1)]
                    for start, left in enumerate(windows):
                        if len(set(left)) < 4:
                            continue
                        for right_at in range(start + width, min(len(windows), start + 25)):
                            right = windows[right_at]
                            if len(set(right)) < 4 or left == right:
                                continue
                            key = left, right, (right_at - start) // 4
                            observed[key][lineage, donor.genus] = (right_at - start, donor.sequence[start:start + width],
                                                                  donor.sequence[right_at:right_at + width])
        nominees = defaultdict(list)
        for (left, right, _), present in observed.items():
            counts = Counter(lineage for lineage, _ in present)
            if len(present) < 2:
                continue
            groups = frozenset(lineage for lineage, n in counts.items() if n >= 2)
            if not groups:
                continue
            widths = [value[0] for value in present.values()]
            _, a, b = next(iter(present.values()))
            pair = Pair(target, family, left, right, max(len(left), min(widths) - 2),
                        min(28, max(widths) + 2), groups, a, b)
            for lineage in groups:
                nominees[lineage].append((counts[lineage], len(present), pair))
        selected = set()
        for lineage in nominees:
            starts = Counter()
            for _, _, motif in sorted(nominees[lineage], key=lambda r: (-len(r[2].supported), -r[0], -r[1],
                                                                       r[2].left, r[2].right, r[2].low))[:160]:
                if starts[motif.left] >= 2:
                    continue
                starts[motif.left] += 1
                selected.add(motif)
                if sum(starts.values()) >= 72:
                    break
        yield from selected


def screen(donors, motifs, profiles, backgrounds, excluded):
    words_for_protein = {}
    protein_index = defaultdict(set)
    for d in donors:
        reduced = d.sequence.translate(REDUCE)
        sample = {reduced[i:i + 8] for i in range(0, len(reduced) - 7, max(6, (len(reduced) - 7) // 12))}
        words_for_protein[d] = len(sample)
        for word in sample:
            protein_index[word].add(d)
    pair_index = defaultdict(list)
    for pair in motifs:
        pair_index[pair.left[:6]].append(pair)
    denied_pairs, denied_proteins = set(), set()
    background_stats = {}
    protein_words = set(protein_index)

    def check_pairs(reduced, target=None, family=None):
        for i in range(len(reduced) - 5):
            for pair in pair_index.get(reduced[i:i + 6], ()):
                if pair in denied_pairs or (pair.target == target and pair.family == family):
                    continue
                if reduced.startswith(pair.left, i) and reduced.find(pair.right, i + pair.low, i + pair.high + len(pair.right)) != -1:
                    denied_pairs.add(pair)

    for groups in profiles.values():
        for family in groups["families"]:
            for rep in family["representatives"]:
                check_pairs(rep["sequence"].translate(REDUCE), family["target"], family["id"])
    for d in donors:
        check_pairs(d.sequence.translate(REDUCE), d.target, d.family)
    for background in backgrounds:
        stats, sequences = nuclear_proteins(background, excluded)
        for seq in sequences:
            reduced = seq.translate(REDUCE)
            check_pairs(reduced)
            matches = Counter()
            for word in words(reduced, 8) & protein_words:
                matches.update(protein_index[word])
            for donor, n in matches.items():
                total = words_for_protein[donor]
                if n >= 4 and n * 4 >= total * 3:
                    denied_proteins.add(donor)
        background_stats[background.name] = stats
        print("screened", stats["species"], stats["unique_sequences"], flush=True)
    return denied_proteins, denied_pairs, background_stats


def build(args):
    original = json.loads(OLD.read_bytes())
    new = json.loads(OLD.read_bytes())
    excluded = set(original["metadata"]["excluded_genera"])
    excluded.update(line.split("#")[0].strip().lower() for line in EXCLUDED.read_text().splitlines())
    excluded.update(s.rstrip().lower() for s in args.excluded_genus)
    excluded.discard("")
    profiles = new["protein_profiles"]
    profiles["metazoa"]["genetic_codes"] = sorted(set(profiles["metazoa"]["genetic_codes"]) | {13, 14, 21, 24, 33})
    profiles["fungi"]["genetic_codes"] = sorted(set(profiles["fungi"]["genetic_codes"]) | {1})
    profiles["landplants"]["genetic_codes"] = sorted(set(profiles["landplants"]["genetic_codes"]) | {11, 32})
    manifest = json.loads(args.genbank_manifest.read_bytes())
    population = defaultdict(list)
    by_target_gene = defaultdict(lambda: defaultdict(list))
    donor_rows = [d for acc, row in sorted(manifest["records"].items()) if row["role"] == "donor"
                  for d in read_genbank(row, acc) if d.genus not in excluded]
    for d in donor_rows:
        population[d.lineage, d.target, d.family].append(d)
        by_target_gene[d.target, d.family][d.lineage].append(d)
    pairs = set(nominate_pairs(by_target_gene))
    print("positive CDS", len(donor_rows), "short pairs to screen", len(pairs), flush=True)
    bad_donors, bad_pairs, background = screen(donor_rows, pairs, original["protein_profiles"], args.background, excluded)
    representatives = {}
    for key, group in sorted(population.items()):
        kept = select_representatives(d for d in group if d not in bad_donors)
        if len(kept) >= 2:
            representatives[key] = kept
    # Most ciliates do not annotate mitochondrial cox3. A screened shared
    # representative can seed this family where a reduced organelle has it.
    cox3 = ("alveolata", "mitochondrion", "cox3")
    if cox3 not in representatives:
        representatives[cox3] = select_representatives(
            (d for d in donor_rows if d.target == "mitochondrion" and d.family == "cox3" and d not in bad_donors), 3
        )

    provenance = []
    for lineage, (default, codes) in GENETIC_CODES.items():
        families = []
        bootstrap = defaultdict(list)
        core = defaultdict(list)
        for (group, target, family), selected in sorted(representatives.items()):
            if group != lineage or not selected:
                continue
            families.append({"id": family, "target": target,
                             "representatives": [{"id": d.accession, "sequence": d.sequence} for d in selected]})
            if family in CORES[target] and (lineage != "alveolata" or target != "mitochondrion" or family in MT_ALVEOLATE):
                core[target].append(family)
                for d in [ref for ref in selected if ref.dna and ref.lineage == lineage][:2]:
                    bootstrap[target].append({"accession": f"{d.genome}:{d.accession}", "sequence": d.dna})
            for d in selected:
                provenance.append({"profile": lineage, "target": target, "family": family, "role": "selected_refseq",
                                   "protein_accession": d.accession, "genomic_accession": d.genome, "taxid": d.taxid,
                                   "species": d.species, "genus": d.genus, "taxonomy": d.taxonomy,
                                   "translation_table": d.genetic_code})
        if lineage == "alveolata":
            if set(core["mitochondrion"]) != set(MT_ALVEOLATE):
                raise ValueError("Alveolate mitochondrial core requires cob, cox1 and cox3")
        if "mitochondrion" not in bootstrap or not families:
            raise ValueError(f"No mitochondrial bootstrap donors for {lineage}")
        profiles[lineage] = {"default_genetic_code": default, "genetic_codes": codes, "families": families,
                             "core_families": core, "bootstrap_seeds": bootstrap}

    counts = Counter()
    motif_rows = []
    variants = defaultdict(set)
    for pair in sorted(pairs - bad_pairs, key=lambda x: (-len(x.supported), x.target, x.family,
                                                         len(x.left), x.left, x.right, x.low, x.high,
                                                         tuple(sorted(x.supported)), x.left_aa, x.right_aa)):
        active = sorted(lineage for lineage in pair.supported
                        if (lineage, pair.target, pair.family) in representatives
                        and counts[lineage, pair.target, pair.family] < 22
                        and pair.left not in variants[lineage, pair.target, pair.family])
        if not active:
            continue
        for lineage in active:
            counts[lineage, pair.target, pair.family] += 1
            variants[lineage, pair.target, pair.family].add(pair.left)
        layer = "cross_eukaryote_shared" if len(active) >= 2 else "lineage_core"
        motif_rows.append({"id": f"eukaryote-{len(motif_rows) + 1:05}", "family": pair.family,
                           "target": pair.target, "layer": layer, "left": pair.left_aa, "right": pair.right_aa,
                           "left_fixed": [], "right_fixed": [], "gap_min_aa": pair.low, "gap_max_aa": pair.high,
                           "lineages": active})
    for lineage in GENETIC_CODES:
        if not any(lineage in p["lineages"] for p in motif_rows):
            raise ValueError(f"No discriminative motif pairs for {lineage}")

    new["name"] = "full-eukaryota-organelle-signatures-v4"
    new["metadata"]["excluded_genera"] = sorted(excluded)
    new["metadata"]["full_eukaryota"] = {"source": "NCBI Datasets Organelle RefSeq CDS translations",
                                         "refseq_manifest_sha256": file_digest(args.genbank_manifest),
                                         "frozen_legacy_sha256": file_digest(OLD),
                                         "data_policy": "genus exclusion applied before candidate enumeration"}
    new["protein_motif_pairs"].extend(motif_rows)
    payload = (json.dumps(new, separators=(",", ":"), sort_keys=True) + "\n").encode()
    if len(payload) > 1_500_000:
        raise ValueError(f"Library exceeds 1.5 MB: {len(payload)} bytes")
    for group, old in original["protein_profiles"].items():
        assert old["families"] == profiles[group]["families"] and old["core_families"] == profiles[group]["core_families"]

    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "full-eukaryota.v4.ovseed.json").write_bytes(payload)
    (args.out / "excluded_genera.txt").write_text("\n".join(sorted(excluded)) + "\n")
    for lineage, profile in original["protein_profiles"].items():
        for family in profile["families"]:
            for d in family["representatives"]:
                name, _, acc = d["id"].partition("|")
                genus = name.split("_", 1)[0].lower()
                if genus in excluded:
                    raise ValueError(f"Legacy donor {d['id']} collides with a held-out genus")
                provenance.append({"profile": lineage, "target": family["target"], "family": family["id"],
                                   "role": "retained_legacy", "protein_accession": "", "genomic_accession": acc,
                                   "taxid": "", "species": name.replace("_", " "), "genus": genus,
                                   "taxonomy": "", "translation_table": ""})
    with (args.out / "donor-accessions.tsv").open("w", newline="") as handle:
        fields = tuple(provenance[0])
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(provenance)
    stats = {}
    for lineage, profile in profiles.items():
        stats[lineage] = {
            "families": len(profile["families"]),
            "representatives": sum(len(f["representatives"]) for f in profile["families"]),
            "motif_pairs": sum(lineage in p["lineages"] for p in new["protein_motif_pairs"]),
            "bootstrap_seeds": sum(len(seeds) for seeds in profile.get("bootstrap_seeds", {}).values()),
            "core_families": profile["core_families"],
        }
    accounting = {"bytes": len(payload), "source": str(OLD), "profiles": stats, "nuclear_backgrounds": background,
                  "source_CDS": len(donor_rows), "nuclear_risky_representatives_removed": len(bad_donors),
                  "conflicting_motif_pairs_removed": len(bad_pairs), "new_motif_layers": Counter(r["layer"] for r in motif_rows),
                  "represented_taxonomies": {lineage: sorted({d.taxonomy for d in donor_rows if d.lineage == lineage})
                                              for lineage in GENETIC_CODES},
                  "legacy_unversioned_representatives": sum(not d["genomic_accession"] for d in provenance)}
    (args.out / "pack-audit.json").write_text(json.dumps(accounting, indent=2, ensure_ascii=False) + "\n")
    print(f"wrote {len(payload)} bytes and {len(provenance)} representative rows", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genbank-manifest", type=Path, required=True)
    parser.add_argument("--background", type=Path, action="append", required=True)
    parser.add_argument("--excluded-genus", action="append", required=True)
    parser.add_argument("--out", type=Path, required=True)
    build(parser.parse_args())


if __name__ == "__main__":
    main()
