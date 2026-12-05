# OVASM 1.2.1

## Large-library I/O & multi-core scaling

- Guarded shared sequence replay admission reserves 20 GB disk headroom with automatic fallback to raw input on write error, while on-demand recruitment and sketch rescue retain their original admission thresholds.
- Lossless block-staged on-disk quality caching (`src/replay/quality_disk.rs`) eliminates the final raw FASTQ rescan during output generation when sequence caching and disk budget allow.
- Bounded candidate-read replay caches qualified reads during stage 3 when full replay is unavailable, accelerating no-cache protein seed detection in stage 4 while preserving full-input rescue paths.
- Added parallel, order-preserving BGZF decompression (`src/bgzf.rs`) with CRC32 and block-size validation (achieving up to 2.16× end-to-end speedup at 64 threads with byte-identical assembly and recruitment outputs).
- Refined high-thread HiFi depth-calibration work chunking (`src/seedfree.rs`) to improve worker utilization at 32+ threads.

## Cross-kingdom & plant assembly accuracy fixes

- Improved sparse and repeat-rich plant organelle rescues across *Illicium*, *Rhynchospora*, *Pinus*, and *Lespedeza*, restored the *Picea abies* 124,132 bp single-circle plastid (`100%/100%`), and restored the *Schoenoplectus tabernaemontani* dual-IR single-circle plastid (`226,846 bp`).
- Added chimera-safe local overlap bridge walking (`bridge_walk_local_mitochondrion` in `src/ovseed_recruit.rs`) for ULI-PCR chimeric fungal mitogenomes, clipping random nuclear tails while retaining collinear mitochondrial anchors (*Phlegmacium* reference coverage `13.44% -> 73.80%`, purity `68.73% -> 89.97%`; *Lactarius* purity `24.89% -> 73.39%`).

## Pan-genome short-read reconstruction & packaging

- Eliminated plastid spillover in rice pan-genome short-read reconstruction (`GP524` `33,276 -> 0 bp`) while keeping complete native fragments at unspanned pan joins and preserving MTPTs.
- Added rootless Linux container publishing to GHCR (`ghcr.io/forageseed/ovasm` via `Dockerfile`), an Apptainer definition (`ovasm.def`), and a `conda-forge` recipe scaffold (`packaging/conda-forge/recipes/ovasm/`).
