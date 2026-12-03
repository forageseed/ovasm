# Protein-family detection with `.ovseed`

`ovasm seedlib detect` accepts formats 1 through 4. A format 2 pack may contain the `markers` array, a `protein` section, or both. A single marker kind selects its detector automatically. Select the detector explicitly for mixed packs.

```shell
ovasm seedlib detect --library families.ovseed.json --reads candidates.fasta \
  --profile hifi --detector protein --threads 4 --out family-detection
```

The `protein` section contains an NCBI `genetic_code` (1, 2, 3, 4, 5 or 9) and `families`. Each family has an `id`, a `target` (`mitochondrion`, `plastid`, or `nucleus`), and `representatives`. A representative has a donor `id` and an amino-acid `sequence` using the 20 standard residues. Family IDs are unique per target and donor IDs are unique per family. The input to detection is DNA FASTA or FASTQ, including gzip. Protein detection is an explicit diagnostic command.

The detector translates both strands and searches each stop-free translation. Its spaced anchors use positions 0, 1, 3, 4, 6, 7, and 9 in a ten-residue window. These positions match within the groups A, C, DENQ, FWY, G, H, ILMV, KR, P, and ST. Pairs link two distinct anchors in one frame and on one representative, with query gaps of 12–80 residues and donor gaps within three residues or ten percent of the query gap. Anchors shared across too many families are omitted from the index.

The scan prioritizes representatives with distributed anchor support. It checks up to four representatives per family and translation using a local BLOSUM62 alignment with affine gaps. A qualifying alignment contains at least two separate anchor windows, pairs at least 35% of the representative's residues, and meets the score and identity thresholds in the report. `candidates.jsonl` includes unqualified candidates, the aligned intervals, family coverage, anchor span and count, and the strongest family when its score is sufficiently separated. Coordinates are zero-based half-open. A close competition or a search limit leaves the record unassigned. Multiple legitimate genes can occur on one record, so the strongest family is a diagnostic summary of the record's evidence.

The default minimum translation is 80 amino acids. Use `--min-protein-orf` to inspect shorter translations down to 22 residues. Shorter reads and uncorrected reads with frameshifts can give partial evidence, which remains visible in the candidate output. The report records the library checksum, translation table, thresholds, and whether any records reached a search limit.

## Format 3 uses one pack for plants, animals and fungi

Format 3 replaces `protein` with `protein_profiles`. A profile is keyed by `landplants`, `metazoa` or `fungi` and holds its `families`, a `default_genetic_code`, the allowed `genetic_codes`, and optionally a set of `core_families` per organelle. A profile stores one set of peptide representatives. All allowed tables can use that set. Pick the organism's profile explicitly, and override the table when the mitochondrial annotation calls for it.

```shell
ovasm seedlib detect --library seeddb/cross-kingdom-motifs.v4.ovseed.json \
  --reads vertebrate.fastq.gz --profile hifi --detector protein \
  --lineage metazoa --genetic-code 2 --out family-detection
```

The shipped packs list table 1 for land plants, 2, 4, 5 and 9 for animals, and 3 and 4 for fungi. Select the lineage and use the specimen's annotated translation table when it differs from the profile default. The six-frame scanner uses the internal-codon translations. [NCBI translation tables](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi)

The v4 pack includes audited Poaceae and Fabids DNA windows. Plants have mitochondrial and plastid protein families. The animal and fungal profiles have mitochondrial families. DNA-window evidence applies to the training scope recorded in the pack.

`scripts/build_cross_kingdom_ovseed.py` builds the small pack from the repository protein panels, with three representatives per family by default. Representatives cover spaced anchor keys weighted by how many training genera support them. For held-out testing, pass all held-out genera with repeated `--exclude-genus` arguments before representation selection. The output records its training panel hashes and exclusion list. Positive protein representatives require a named genus and species. Donor placeholders and unidentified species are omitted. The optional `--dna-library` argument incorporates a compatible existing marker array. Use the DNA detector with a validated platform marker array for CLR and mixed-technology experiments.

## Discriminative short motif pairs

Format 4 adds `protein_motif_pairs` to format 3. Each pair names its `id`, organelle `target`, gene `family`, `layer` and applicable `lineages`. The `left` and `right` motifs are 6–12 amino acids each. `left_fixed` and `right_fixed` list the zero-based sites that require the recorded residue. Other sites accept residues from the same predefined amino-acid group. The two inclusive `gap_min_aa` and `gap_max_aa` bounds measure the distance between the motif starts.

`scripts/build_ovseed_motifs.py` records support among surveyed species and among species with an annotated copy of the gene. The core tiers use the surveyed species as the denominator. The builder checks candidate motifs against the other organelle and annotated nuclear proteins and emits an audit alongside the pack. The audit records the population used to estimate support, the excluded genera and the background sources. The recorded constraints describe variation in the training proteins.

The CLR matcher translates both strands. A pair requires two non-overlapping motifs in order on one strand. Their starts can fall in different translation frames. The detector measures the spacing in bases with a bounded tolerance for insertions or deletions, and reports the original-read coordinates and frame offsets.

Three detectors can be compared on one CLR input. `dna` with `--method gapped` uses the DNA windows. `cross-frame-protein` uses the motif pairs. `combined` scans both on the same input pass and gives extra weight when both support the same organelle on one read. Competing protein targets at overlapping loci do not vote independently. Across distinct loci, a tied top score or a search limit leaves the read unassigned.

Use `seeddb/cross-kingdom-motifs.v4.ovseed.json` for short motif and combined detection, or for v4 first-round bait. Both pack builders read `data/lineage_panels.excluded_genera.txt` and combine it with explicit `--exclude-genus` options. Repeated `--dna-library` options add audited DNA panels. The build records excluded genera, source fingerprints, and the retained DNA donor genera. Shared-core motifs are screened against nuclear proteins and the other organelle so overlapping annotations of the same mitochondrial locus can support source identification.

```shell
ovasm seedlib detect --library seeddb/cross-kingdom-motifs.v4.ovseed.json --reads clr.fastq.gz \
  --profile clr --detector combined --lineage landplants --out clr-detection
```

These detectors write read-level candidate evidence. Short reads can use the strict motif and combined detectors via `--profile short`. In combined detection, independently supported windows and gene families increase the score and close conflicts remain unassigned. `--clr-indel` enables the bounded indel check for explicit plant mitochondrial CLR detection.

## DNA windows grouped by gene family

A format 2 DNA marker can also specify `gene_family`, for example `"gene_family": "psba"`. Use lowercase ASCII letters, digits, periods, underscores, or hyphens. The marker keeps its `id`, `target`, and window `family`. Gene identity is scoped to the target. Omit the annotation for windows with unresolved gene identity or intergenic sequence. The DNA detection report maps marker IDs to gene families and counts assigned records once per supported target and gene.

The CLR and hybrid `--ovseed` paths use DNA windows with support per window family by default. A pack can opt into gene support with the top-level setting `"recruit_support": "gene_family"`. Each independent observation supports one selected window. Windows annotated to the same gene and target can combine those observations to meet the three-observation gate. Unannotated windows use their own evidence. The collector keeps at most 96 records per window family. A word still needs the original minimum sample support before it can be used as bait. Reports record the selected policy, observed windows, and their support counts.

## Whole-read bait for HiFi and ONT

On `run hifi` and pure ONT, a v4 `--ovseed` pack combines strict motif evidence with composition-checked full-family protein evidence. The prescan searches the two sources independently and sends eligible whole reads to the ordinary bait recruitment. CLR and hybrid recruitment use their DNA-window route. On `run short`, v4 `--ovseed` uses short motifs for the first scan. Supply `--ovseed-paired` for two synchronized mate files and `--paired` with `seedlib prepare --profile short`. Paired observations count once; recruitment receives the original files. Runs without `--ovseed` use their usual entry points.

An anchor needs a clear score lead over any overlapping hit from a competing source in the same strand and frame. Available competing sources are listed in the report. If two source targets have independent winning loci on a read, it is not assigned as a whole-read bait. An accepted record contributes its entire original sequence to the initial bait. The usual solid k-mer rule still applies. The original header and sequence SHA-256 hashes bind each exported record to the source reads.

A profile with a declared core can stop the prescan at a batch boundary after every requested target has three distinct reliable observations per core family and usable solid k-mers. V4 plant and fungal mitochondrial long-read scans read the full input. This also applies to plant runs that request both organelles. Core genes can accumulate in a small part of a mitochondrial genome. V4 HiFi mitochondrial scans can use exact k-mers shared by two independently supported records after scanning to the end if three-record bait is unavailable. This fallback supplies initial bait while the usual recruitment depth and source gates still apply. Add `--ovseed-no-early-stop` for a full-scan comparison and `--ovseed-genetic-code` to choose a permitted table on `run`.

With explicit v4 plant HiFi bait, an exhausted prescan and a nuclear k-mer depth estimate of 1–2 permit a final check of partial mitochondrial matches. Each retained read matches the exported original header and sequence, passes the ordinary hit-rate and low-complexity rules, has at least 60% mitochondrial bait coverage, and has two separate reliable gene-family loci within mitochondrial bait blocks. Competing bait blocks and explicit source exclusions still apply. These records join the final assembly pool subject to the normal output limits. The report links their evidence in `recruit/ovseed-shallow-mitochondrion.jsonl`, and their original bases and qualities are preserved. Recruitment finishes before those records join the output. The remaining partial pool is available to the existing graph-end rescue.

```shell
ovasm seedlib prepare --ovseed seeddb/cross-kingdom-motifs.v4.ovseed.json \
  --reads reads.fastq.gz --profile hifi --lineage landplants \
  --organelle plastid --out inspect-ovseed-bait
```

`seedlib prepare` uses the same prescan and writes the original bait FASTAs, `bait-sources.jsonl` and `report.json` with the core counts and stopping result.



## Optional cross-kingdom competition

Build the v5 guard pack with the existing eukaryotic pack and the accessioned bacterial GenBank chromosomes. The builder emits a TSV with the original chromosome, strain, protein accession and record SHA-256. The original v5 section stays unchanged.

~~~sh
python scripts/add_ovseed_bacterial_decoys.py \
  --base seeddb/full-eukaryota.v5.ovseed.json \
  --genbank NC_003047.1.gb NC_008380.1.gb NC_004463.1.gb NC_002947.4.gb \
  --out full-eukaryota.v5.guard.ovseed.json \
  --provenance bacterial-decoy-accessions.tsv

ovasm seedlib prepare --ovseed full-eukaryota.v5.guard.ovseed.json \
  --profile hifi --reads reads.fastq.gz --lineage landplants \
  --organelle mitochondrion --ovseed-compete-kingdoms --ovseed-bins \
  --out guard-prescan
~~~

Use the same opt-in flags with `ovasm run hifi --ovseed` for native recruitment and assembly. The selected lineage is the host. The guard compares translated evidence in overlapping intervals, then assigns a source to the whole read if the evidence warrants it. Reads with two independent markers from the same host organelle retain their host assignment when a foreign marker is local to the read. Weak and conflicting reads remain eligible for the ordinary recruiter. The guard cannot establish ancestry of an insert or assign sequence that has no informative marker. Foreign genetic codes come from the common tables and each available profile's default. The explicit code option applies to the requested lineage.

Foreign-assigned originals stay out of the host bait and its extension. After ordinary mitochondrial recruitment, the guard can admit an original to the final assembly pool when at least 1 kb outside the padded foreign intervals is backed by solid sample k-mers. The backbone starts at reads with two independent host mitochondrial protein loci. It can grow through long overlaps to ordinary target and partial reads. At least two independent originals must support each solid word, and quarantined originals cannot contribute to this backbone. The final review and its best interval are written to the recruitment report. The original source mask still applies to ordinary bait growth and to manually supplied hard exclusions.

The report records the full prescan, the assignments with read intervals, and the input-provenance-bound exclusions used by recruitment. With `--ovseed-bins`, one scan also creates original-read FASTA bait for each confident source. Each organelle bin can be used with `ovasm find recruit --seed-reads <organelle>=<bin.fasta>` and the original input, followed by assembly of the recruited target reads. The bacterial bin is a control and does not become organelle bait. The switch is off by default, and ordinary v3, v4 and v5 packs can still be used as before.

With `seedlib prepare --profile ont` or `run ont`, the guard chains six-residue
anchors on the same strand and reference protein. Collinear anchors can cross a
frame shift when the intervening read and reference distances agree within a
small insertion/deletion allowance. This mode targets R10 simplex. Evidence
too short, sparse or conflicting stays unresolved. Highly noisy legacy/R9 and
CLR data are outside the intended range. The native ONT entry rejects the guard
for inputs detected as high-error and for hybrid runs.

ONT recruitment excludes strongly foreign reads from every ordinary bait round.
The selected mitochondrial read pool is then reviewed in homopolymer-compressed
coordinates using 21-mers, two independent reads per solid word, at least one
third of sampled words and at least one hit per 32 compressed bases. The review
reports the raw and compressed coordinates of each qualifying interval. A
rescue needs at least 1 kb of raw flank and 512 compressed bases outside the
padded foreign evidence. Rescued reads enter a separate final assembly pool and
never supply bait to a later round. The configured recruitment cap still applies.

For Illumina, use `seedlib prepare --profile short --ovseed-paired` or
`run short --ovseed-paired` with the two original mate files. The competitor
compares mates separately and takes one fragment-level decision. A conflicting
or host-supported mate keeps the fragment eligible for bait. Confident foreign
fragments are excluded from the initial bait and can be exported in the prescan
bins. The short-read path writes no read-exclusion manifest.

The short assembly then checks whole connected components. Host target genes
and components that share a graph link or declared path with host evidence are
protected. A detached component needs a positive depth comparison to a host
component and either two independent foreign families or one strong foreign
protein locus. A single-locus call requires more protein evidence at host-like
depth. Excluded components and their evidence appear in
`components.excluded.gfa` and `components.json`. `--ovseed-bins` also writes
source-specific GFAs in `components.excluded.bins/`.
