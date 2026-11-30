# Protein-family detection with `.ovseed`

`ovasm seedlib detect` accepts the original DNA marker format and format 2 packs. A format 2 pack may contain the `markers` array, a `protein` section, or both. A single marker kind selects its detector automatically. Use `--detector dna` or `--detector protein` for a mixed pack.

```shell
ovasm seedlib detect --library families.ovseed.json --reads candidates.fasta \
  --profile hifi --detector protein --threads 4 --out family-detection
```

The `protein` section contains an NCBI `genetic_code` (1, 2, 4, or 5) and `families`. Each family has an `id`, a `target` (`mitochondrion`, `plastid`, or `nucleus`), and `representatives`. A representative has a donor `id` and an amino-acid `sequence` using the 20 standard residues. Family IDs are unique per target and donor IDs are unique per family. The input to detection is DNA FASTA or FASTQ, including gzip. Protein detection is an explicit diagnostic command.

The detector translates both strands and searches each stop-free translation. Its spaced anchors use positions 0, 1, 3, 4, 6, 7, and 9 in a ten-residue window. These positions match within the groups A, C, DENQ, FWY, G, H, ILMV, KR, P, and ST. Pairs link two distinct anchors in one frame and on one representative, with query gaps of 12–80 residues and donor gaps within three residues or ten percent of the query gap. Anchors shared across too many families are omitted from the index.

The scan prioritizes representatives with distributed anchor support. It checks up to four representatives per family and translation using a local BLOSUM62 alignment with affine gaps. A qualifying alignment contains at least two separate anchor windows, pairs at least 35% of the representative's residues, and meets the score and identity thresholds in the report. `candidates.jsonl` includes unqualified candidates, the aligned intervals, family coverage, anchor span and count, and the strongest family when its score is sufficiently separated. Coordinates are zero-based half-open. A close competition or a search limit leaves the record unassigned. Multiple legitimate genes can occur on one record, so the strongest family is a diagnostic summary of the record's evidence.

The default minimum translation is 80 amino acids. Use `--min-protein-orf` to inspect shorter translations down to 22 residues. Shorter reads and uncorrected reads with frameshifts can give partial evidence, which remains visible in the candidate output. The report records the library checksum, translation table, thresholds, and whether any records reached a search limit.
