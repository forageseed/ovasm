# OVASM 1.2.2

## Sub-1 GB gzipped quality caching

- Removed the 1 GB input-size floor in `disk_quality_budget` (`src/pipeline.rs`) so sub-1 GB `.gz`/`.bgz`/`.bgzf` libraries write the lossless `qualities.bin` sidecar and skip the final raw FASTQ decompression pass (`final_output_input_passes = 0`), while preserving the 20 GB assembly disk reserve and `>= 1 GB` behavior.
- Verified across 101 animal and fungal HiFi libraries (8 threads): `100/101` succeeded with `100/100` byte-identical `molecules.fasta` outputs vs `1.2.1`, median wall-clock dropped `12.60 s -> 7.85 s` (`seeds`, `1.57×`) and `12.95 s -> 7.60 s` (`protein`, `1.62×`) at `0.28–0.29 GB` median RSS (`7.20–7.70 s` vs `Himito` `10.00 s` across the 78-library matched benchmark).

## Super-long IR & tandem-repeat plastid reconstruction

- Added read-supported inverted-repeat path balancing (`src/linearize/plastid_ir.rs`), repeat-traversal multiplicity preservation across both plastid isomers, read-unique exterior-flank IR polishing with retained raw-read fallback, and single-copy plastid tandem-repeat restoration (`src/plastid_layout.rs`, `src/linearize.rs`, `src/pipeline.rs`).
- Restored single-circle canonical `LSC-IRb-SSC-IRa` plastids across Cyperaceae (*Eriophorum angustifolium* `221,616 bp`, *Eriophorum vaginatum* `215,968 bp`, *Schoenoplectus tabernaemontani* `235,478 bp`) with byte-identical outputs across all 6 paired anti-regression controls (*Carex distans*, *Trichophorum cespitosum*, *Isolepis cernua*, *Oryza sativa*, *Medicago truncatula*, *Pinus sylvestris*).

## Flank-anchored tandem-repeat span polishing

- Added `polish_span_repeat_tracts` (`src/span_fill.rs`) to polish skewed homopolymer and short-tandem-repeat tracts within a discordant closed length class using both spanning reads (`Ends::Global`) and flank-anchored entering reads (`Ends::FreeEnd` / `Ends::FreeStart` on each half of the gap) anchored across out-of-alphabet tract boundaries.
- Verified on the full 16.7 GB *Athalia rosae* (`ERR6548410`) HiFi library (16 threads): closed a `23,076 bp` circle (`k = 351`, `286.4 s`, `0.88 GB` peak RSS) with `0` structural errors and `1` minor indel (`≤2` cutoff; down from `5`), passing full-read adjudication (`完整正确`), while keeping all 6 animal regression controls (*Sterechinus neumayeri*, *Bibio marci*, *Gibbula magus*, *Haliclona indistincta*, *Pterostichus madidus*, *Sarcophaga caerulescens*) byte-identical.
