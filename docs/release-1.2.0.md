# OVASM 1.2.0

## Automatic dispatch (`ovasm run auto`)

- Added `ovasm run auto` to infer sequencing chemistry/platform (`hifi`, `ont`, `hybrid`, `short`), native modBAM modification tags, and eukaryotic host lineage (`plant`, `animal`, `fungi`) directly from a bounded prefix of the input reads via the embedded `seeddb/full-eukaryota.ovseed` pack, writing `auto-dispatch.json` alongside standard `result.json` outputs.
- Explicit subcommands (`run hifi`, `run ont`, `run hybrid`, `run short`) keep identical CLI options and unchanged assembly behavior.

## Cross-kingdom contamination guard & unified `.ovseed` library

- Consolidated shipped marker libraries into a single pack, `seeddb/full-eukaryota.ovseed`, carrying eukaryotic organelle motifs, full-lineage protein profiles, and bacterial competition decoys.
- Added `--ovseed-compete-kingdoms` support across HiFi, ONT, and short-read runs, checking collinear protein translation evidence and mitochondrial flanks before admitting borderline records and pruning spurious single-stretch bacterial/plastid/foreign hits.

## Single-pass modBAM decoding & pooled haplotype phasing

- PacBio HiFi and ONT modBAM recruitment (`--methylation`) now reuses a single parallel BGZF/BAM decode across both recruitment and base-modification profiling instead of re-reading the input BAM across passes.
- Added `--phasing` read-backed consensus-backbone phasing for pooled multi-individual long-read datasets with full k-mer molecule competition, circular arc wrapping, and NUMT cross-mapping filtering.

## Graph resolution, recruitment purity & gap polishing

- Complex repeat-rich mitogenomes retain unplaced repeat/nuclear candidates cleanly in `organelle.unresolved.gfa` while preserving original-read-supported open fragments and near-exact two-copy repeat resolution (`repeat_check`).
- Whole-target leftover recruitment now checks depth coherence on oversized candidate batches, eliminating nuclear tandem-repeat contamination in bryophyte default runs while preserving legitimate divergent circular chromosomes and HGT segments.
- `span_fill` polishes discordant closed-path gaps strictly within their laid read-length class (`--phased` / consensus gap span polishing).

## Packaging & repository cleanup

- Added three-platform automated GitHub Releases (`windows-x86_64`, `linux-x86_64`, `macos-aarch64`, `macos-x86_64`) via [release.yml](../.github/workflows/release.yml) and unified `scripts/install.sh` / `scripts/package_release.py` across Linux and macOS.
- Pruned internal R&D scratch reports and duplicate `.ovseed.json` prototypes to keep the released repository concise.
