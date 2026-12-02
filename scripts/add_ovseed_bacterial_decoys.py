#!/usr/bin/env python3
"""Append a compact, versioned bacterial control layer to an existing OVSEED v5 pack."""

import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re


RESIDUES = re.compile(r"[ACDEFGHIKLMNPQRSTVWY]{40,1024}\Z")
ACCESSION = re.compile(r"\w+\.\d+\Z")
GENES = {
    "ctad": "cox1",
    "coxa": "cox1",
    "cyob": "cox1",
    "atpa": "atpa",
    "nuoh": "nad1",
    "nuon": "nad2",
    "nuoa": "nad3",
    "nuom": "nad4",
    "nuok": "nad4l",
    "nuol": "nad5",
    "nuoj": "nad6",
    "nuoi": "nuoi",
}
MAX_INCREMENT = 48_000
MAX_PER_GENUS_AND_FAMILY = 2


def read_representatives(path):
    raw = path.read_bytes()
    source_sha = hashlib.sha256(raw).hexdigest()
    genome = raw.decode("utf-8")
    accession = re.search(r"^VERSION\s+(\S+)", genome, re.M)
    organism = re.search(r"^  ORGANISM\s+([^\n]+)\n((?: {12}[^\n]+\n)+)", genome, re.M)
    if not accession or not ACCESSION.fullmatch(accession[1]) or not organism:
        raise ValueError(f"{path} does not contain a versioned GenBank source")
    if not organism[2].lstrip().startswith("Bacteria;"):
        raise ValueError(f"{path} is outside Bacteria")
    if genome.count("\n//") != 1:
        raise ValueError(f"expected exactly one chromosome record in {path}")
    text = genome.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0]
    for cds in re.finditer(r"^     CDS +([\s\S]*?)(?=^     \S|\Z)", text, re.M):
        parts = re.split(r"\n {21}/", cds[1])
        qualifiers = {}
        for item in parts[1:]:
            key, sep, value = item.partition("=")
            if sep:
                glue = "" if key == "translation" else " "
                qualifiers[key] = glue.join(value.strip().strip('"').split())
        gene = qualifiers.get("gene", "").lower()
        family = GENES.get(gene)
        protein_id = qualifiers.get("protein_id", "")
        sequence = qualifiers.get("translation", "")
        if family and ACCESSION.fullmatch(protein_id) and RESIDUES.fullmatch(sequence):
            yield {
                "genome": accession[1],
                "organism": organism[1].strip(),
                "gene": gene,
                "family": family,
                "protein": protein_id,
                "residues": len(sequence),
                "genbank_sha256": source_sha,
            }, sequence


def build(base: Path, chromosomes, output: Path, provenance: Path):
    original = base.read_bytes()
    pack = json.loads(original)
    if pack.get("format_version") != 5 or "bacterial_decoys" in pack:
        raise ValueError("expected an unmodified OVSEED v5 pack")
    candidates = []
    for chromosome in chromosomes:
        donors = list(read_representatives(chromosome))
        if not donors:
            raise ValueError(f"no usable bacterial competition proteins in {chromosome}")
        candidates.extend(donors)
    counts = defaultdict(int)
    selected = defaultdict(list)
    seen_accessions = set()
    seen_sequences = set()
    receipts = []
    for donor, sequence in sorted(candidates, key=lambda row: (
        row[0]["family"], row[0]["organism"], row[0]["gene"] == "cyob", row[0]["protein"]
    )):
        family, protein = donor["family"], donor["protein"]
        genus = donor["organism"].split()[0].lower()
        slot = (family, genus)
        if (counts[slot] == MAX_PER_GENUS_AND_FAMILY or protein in seen_accessions
                or (family, sequence) in seen_sequences):
            continue
        counts[slot] += 1
        seen_accessions.add(protein)
        seen_sequences.add((family, sequence))
        selected[family].append({"id": protein, "sequence": sequence, "role": "decoy"})
        receipts.append(donor)
    if not {"cox1", "atpa", "nad1", "nad5"} <= selected.keys():
        raise ValueError("required bacterial families missing")
    section = {
        "genetic_code": 11,
        "families": [
            {"id": family, "target": "bacteria", "role": "decoy", "representatives": representatives}
            for family, representatives in sorted(selected.items())
        ],
    }
    # Append one JSON member without rewriting or changing the original organelle payload.
    extension = json.dumps(section, separators=(",", ":")).encode("ascii")
    data = original.rstrip()[:-1].rstrip() + b',\n  "bacterial_decoys": ' + extension + b"\n}\n"
    check = json.loads(data)
    if check.pop("bacterial_decoys") != section or check != pack:
        raise ValueError("the extension must leave all existing organelle profiles unchanged")
    if not 0 < len(data) - len(original) <= MAX_INCREMENT:
        raise ValueError(f"decoy layer is larger than {MAX_INCREMENT} bytes")
    with provenance.open("x", encoding="utf-8", newline="") as table:
        rows = csv.DictWriter(table, delimiter="\t", fieldnames=list(receipts[0]))
        rows.writeheader()
        rows.writerows(receipts)
    with output.open("xb") as handle:
        handle.write(data)
    print(json.dumps({
        "base_bytes": len(original),
        "pack_bytes": len(data),
        "increment_bytes": len(data) - len(original),
        "families": len(selected),
        "representatives": len(receipts),
        "base_sha256": hashlib.sha256(original).hexdigest(),
        "pack_sha256": hashlib.sha256(data).hexdigest(),
    }, sort_keys=True))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base", required=True, type=Path)
    cli.add_argument("--genbank", required=True, nargs="+", type=Path)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--provenance", required=True, type=Path)
    args = cli.parse_args()
    build(args.base, args.genbank, args.out, args.provenance)


if __name__ == "__main__":
    main()
