<div align="center">
  <img src="docs/logo.png" alt="OVASM" width="440" />

  <p>
    <a href="https://github.com/forageseed/ovasm/releases"><img alt="Release" src="https://img.shields.io/github/v/release/forageseed/ovasm?style=flat-square&color=0e7c86&label=Release" /></a>
    <a href="https://github.com/forageseed/ovasm/releases"><img alt="Downloads" src="https://img.shields.io/github/downloads/forageseed/ovasm/total?style=flat-square&color=2ea44f&label=Downloads" /></a>
    <a href="Cargo.toml"><img alt="Rust" src="https://img.shields.io/badge/Rust-1.80%2B-dea584?style=flat-square&logo=rust&logoColor=white" /></a>
    <a href="docs/installation.md"><img alt="Platforms" src="https://img.shields.io/badge/Platforms-Linux%20%7C%20macOS%20%7C%20Windows-3776ab?style=flat-square" /></a>
    <a href="https://github.com/forageseed/ovasm/pkgs/container/ovasm"><img alt="GHCR" src="https://img.shields.io/badge/GHCR-Docker%20%7C%20Apptainer-2496ed?style=flat-square&logo=docker&logoColor=white" /></a>
    <a href="packaging/conda-forge/recipes/ovasm/meta.yaml"><img alt="conda-forge" src="https://img.shields.io/badge/conda--forge-recipe-44a833?style=flat-square&logo=anaconda&logoColor=white" /></a>
    <a href="https://github.com/forageseed/ovasm/wiki"><img alt="Wiki" src="https://img.shields.io/badge/Docs-Wiki-5c4ee5?style=flat-square&logo=github&logoColor=white" /></a>
    <a href="LICENSE"><img alt="License" src="https://img.shields.io/badge/License-MIT-0e7c86?style=flat-square" /></a>
  </p>

  <p><strong>Evidence-stratified organelle genome assembly, base-modification profiling and species pan-genome reconstruction across eukaryotes.</strong></p>

  <b>English</b> | <a href="README.zh-CN.md">简体中文</a>
</div>

<p align="center">
  <a href="#install--run">Install & Run</a> ·
  <a href="#how-to-use">How to Use</a> ·
  <a href="#key-parameters">Key Parameters</a> ·
  <a href="#outputs">Outputs</a> ·
  <a href="#command-modules--wiki">Modules & Wiki</a>
</p>

---

OVASM recruits organelle reads directly from unsorted whole-genome libraries, separates nuclear insertions (NUMTs/NUPTs) and inter-organellar transfers (MTPTs), resolves read-backed assembly graphs, profiles `5mC`/`6mA` base modifications from native `modBAM`s, and reconstructs population-scale organelle pan-genomes from short reads.

It ships as **one self-contained Rust executable** with zero external runtime dependencies—no Conda Python wrapper, external assembler, or `htslib` needed. **All built-in seed libraries, protein marker panels, `.ovseed` packs, and nuclear rDNA filters are compiled directly into the executable**, so `ovasm` works offline out of the box without downloading reference databases.

![How OVASM works](docs/figures/fig1_ovasm_architecture.png)

## Key Capabilities

- **Full-lineage assembly (`-x plant | animal | fungi`, or custom `-S`):**
  - **Land plants** (`landplants` / `0`, default): simultaneously recruits and assembles **mitochondria and plastids** (`-G all`), standardizes circular plastomes to `LSC-IRb-SSC-IRa`, and keeps read-supported multipartite circles and recombination isoforms in `organelle.gfa`.
  - **Animals & Fungi** (`metazoa`/`1`, `fungi`/`2`): embedded RefSeq seed sets (32 animal, 19 fungal) and mitochondrial genetic codes (code 5 and code 4), plus chimera-safe local overlap rescue for ULI-PCR fungal libraries.
  - **Reference-free protein seeding (`-P`, default on HiFi WGS) & custom targets (`-S`):** extracts sample-native BLOSUM62 protein anchors directly from reads (with reversed-sequence decoy control) for divergent taxa, or accepts custom FASTA seeds (`-S mt=... -S pt=...`).
- **Every sequencing platform & automatic dispatch (`ovasm run`):**
  - **`run auto`**: probes a bounded input prefix to infer platform (`hifi`, `ont`, `hybrid`, `short`), native `modBAM` tags, and host lineage via the compiled-in `seeddb/full-eukaryota.ovseed` pack.
  - **`run hifi`**: FASTQ/FASTA (`.gz`/BGZF) or `.bam`/`.ubam`, polyploid-aware nuclear depth gating, pooled haplotype resolution (`--resolve-pooled-haplotypes`), sparse syncmer `k` ladder (`1001 → 101`), parallel BGZF decompression, and bounded replay caching.
  - **`run ont` / `run hybrid`**: 4-stage R10 phased overlap error correction (`--chemistry auto|r10|legacy`, `--r10`), EM homopolymer polishing, pooled haplotype resolution, and optional Illumina short-read polishing.
  - **`run short`**: dense de Bruijn assembly with paired-end insert-span gap closure and optional cross-kingdom decoy filtering (`--ovseed-compete-kingdoms`).
- **Epigenetic NUMT/NUPT separation & `5mC`/`6mA` profiling (`--methylation`, `check methylation`):** single-pass parallel BAM `MM`/`ML` decoding with circular-wrap colinear 31-mer placement across plastid IRs and mitochondrial repeats.
- **Species pan-organelle graphs & cohorts (`ovasm pan`):** lossless `k = 63` pan-graph merging (`pan merge`), Empirical Bayes + Poisson short-read reconstruction (`pan reconstruct`), and thousand-sample cohort summaries (`pan cohort`).

---

## Install & Run

Precompiled `1.2.2` binaries, containers, and recipe files have **no external database setup** (all seeds are built in).

### 1. Direct Binary (Recommended)

- **Linux x86_64 (glibc ≥ 2.34) & macOS (Apple Silicon `arm64` / Intel `x86_64`):**

```sh
curl -fsSL https://raw.githubusercontent.com/forageseed/ovasm/v1.2.2/scripts/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"
ovasm --version
```

- **Windows x86_64 (statically linked CRT):** download `ovasm-v1.2.2-windows-x86_64.zip` from [GitHub Releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2), extract it, double-click `install.cmd`, and open a new terminal.
- **No install / offline server:** download the matching archive from [GitHub Releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2), extract it, and run `./bin/ovasm` directly (see [offline installation](docs/installation.md)).

### 2. Docker (GHCR)

```sh
docker pull ghcr.io/forageseed/ovasm:v1.2.2

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" ghcr.io/forageseed/ovasm:v1.2.2 \
  run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

### 3. Apptainer / Singularity (`.sif`)

Download the prebuilt `.sif` image (~14 MB, self-contained with all built-in seeds) directly from [GitHub Releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2)—no `docker pull` required on HPC clusters:

```sh
curl -fsSLO https://github.com/forageseed/ovasm/releases/download/v1.2.2/ovasm-v1.2.2-linux-x86_64.sif
curl -fsSLO https://github.com/forageseed/ovasm/releases/download/v1.2.2/ovasm-v1.2.2-linux-x86_64.sif.sha256
sha256sum -c ovasm-v1.2.2-linux-x86_64.sif.sha256

apptainer run --bind "$PWD:/work" ovasm-v1.2.2-linux-x86_64.sif \
  run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

Alternatively pull directly from GHCR or build locally using [ovasm.def](ovasm.def):

```sh
apptainer pull ovasm-v1.2.2.sif docker://ghcr.io/forageseed/ovasm:v1.2.2
# Or build locally from a Linux release binary:
apptainer build --fakeroot --build-arg ovasm_binary=/absolute/path/to/ovasm \
  ovasm-v1.2.2-linux-x86_64.sif ovasm.def
```

### 4. Conda / Mamba

A cross-platform recipe is maintained at [packaging/conda-forge/recipes/ovasm/meta.yaml](packaging/conda-forge/recipes/ovasm/meta.yaml).

```sh
# Once published on conda-forge:
conda install -c conda-forge ovasm
# or
mamba install -c conda-forge ovasm

# Build locally from this repository today with conda-build / boa:
conda build packaging/conda-forge/recipes/ovasm
```

### 5. Build from Source (Rust 1.80+)

```sh
git clone https://github.com/forageseed/ovasm.git
cd ovasm
cargo install --path . --locked
```

### Mainland China / Restricted-GitHub Installation

When GitHub or Docker Hub (`docker.io`, often timed out in mainland China) is slow or unreachable on compute nodes:

1. **Conda domestic university mirrors (zero GitHub access needed once merged on `conda-forge`):**
   ```sh
   conda install -c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge ovasm
   # or BFSU mirror:
   conda install -c https://mirrors.bfsu.edu.cn/anaconda/cloud/conda-forge ovasm
   ```
2. **GHCR direct container pull (accessible in mainland networks via edge routing):**
   ```sh
   docker pull ghcr.io/forageseed/ovasm:v1.2.2
   apptainer pull ovasm-v1.2.2.sif docker://ghcr.io/forageseed/ovasm:v1.2.2
   ```
3. **Single-file offline transfer (best for isolated HPC nodes):** download `ovasm-v1.2.2-linux-x86_64.tar.gz` (~12 MB) or `ovasm-v1.2.2-linux-x86_64.sif` (~14 MB) together with `SHA256SUMS` / `.sif.sha256` on a connected machine (or verified proxy mirror), `scp` to the cluster, and verify `sha256sum -c` before running—all built-in seeds are compiled inside the binary.
4. **Source build via Rust China mirror (`rsproxy.cn`):**
   ```sh
   export RUSTUP_DIST_SERVER=https://rsproxy.cn
   export RUSTUP_UPDATE_ROOT=https://rsproxy.cn/rustup
   # Set ~/.cargo/config.toml [source.crates-io] replace-with = "rsproxy-sparse"
   ```

---

## How to Use

### Automatic dispatch (`run auto`, quickest entry)

```sh
# Auto-detect sequencing platform, BAM modification tags, and eukaryotic lineage
ovasm run auto -i sample.fastq.gz -G all -t 16 -o result

# Hybrid long + short input via auto-dispatch
ovasm run auto --long sample.ont.fq.gz --short r1.fq.gz r2.fq.gz -G all -t 16 -o hybrid_out
```

`run auto` inspects a bounded read prefix, writes `auto-dispatch.json`, and invokes the matching pipeline. Supply `-x` (`--lineage`) when taxonomy is known or `-S` to bypass lineage inference with your own seed FASTA.

### Explicit platform runs (`hifi`, `ont`, `hybrid`, `short`)

```sh
# Land plant HiFi: both mitochondrion + plastid in one pass (bgzip inputs decode in parallel)
ovasm run hifi -i sample.hifi.fq.gz -G all -t 16 -o result

# Animal mitochondrion (-G defaults to mitochondrion; -x 0|1|2 aliases plant|animal|fungi)
ovasm run hifi -i reads.hifi.fq.gz -x animal -t 16 -o animal_mt

# Fungal mitochondrion
ovasm run hifi -i reads.hifi.fq.gz -x fungi -t 16 -o fungi_mt

# Custom taxon (algae/protists) with user-supplied seed FASTA
ovasm run hifi -i reads.hifi.fq.gz -G all -S mt=algae_mt.fa -S pt=algae_pt.fa -t 16 -o custom_out

# Pooled / heteroplasmic long-read sample with coherent haplotype resolution
ovasm run hifi -i pooled.hifi.fq.gz -G pt --resolve-pooled-haplotypes -t 16 -o pooled_pt

# ONT R10 Simplex (--chemistry auto selects phased overlap EC on R10 FASTQ; or force --r10)
ovasm run ont --reads sample.ont.fq.gz --organelle both --threads 16 --out ont_out

# Hybrid ONT + Illumina paired-end
ovasm run hybrid --long sample.ont.fq.gz --short r1.fq.gz --short r2.fq.gz \
  --organelle both --threads 16 --out hybrid_out

# Illumina paired-end short reads
ovasm run short -i r1.fq.gz r2.fq.gz -G all -t 16 -o short_out
```

> **Performance tip:** for large whole-genome HiFi libraries (>50 GB), compressing inputs with `bgzip` enables multi-threaded BGZF decompression in `ovasm`. Ensure temp/output storage has ≥20 GB headroom above estimated replay size so OVASM caches packed sequences and qualities locally instead of rescanning raw `.gz` files.

### Native `modBAM` methylation & NUMT/NUPT separation

```sh
# HiFi or ONT Dorado modBAM: filter hypermethylated nuclear insertions + output 5mC/6mA tracks
ovasm run hifi -i sample.hifi.mod.bam -G all --methylation --max-read-methylation 0.40 -t 16 -o meth_out
ovasm run ont --reads sample.ont.mod.bam --organelle both --methylation --max-read-methylation 0.40 --threads 16 --out ont_meth

# Profile modifications on an existing assembly (no reassembly)
ovasm check methylation --target result/mitochondrion/molecules.fasta \
  --gfa result/mitochondrion/organelle.gfa -b sample.mod.bam -t 16 -o meth_profile
```

### Species pan-organelle graphs (`pan`)

```sh
# 1. Batch-merge sample directories or organelle.gfa files (panel.tsv: sample<TAB>path)
ovasm pan merge -s panel.tsv -G all -o pan

# 2. Reconstruct both organelles of one WGS individual from Illumina short reads
ovasm pan reconstruct --reads wgs_R1.fq.gz --reads wgs_R2.fq.gz \
  --reference mitochondrion=pan/pan.mitochondrion.gfa \
  --reference plastid=pan/pan.plastid.gfa \
  --sample ACC_001 -t 8 --out recon/ACC_001

# 3. Synthesize cohort PAVs, genotypes (VCF), and recombination frequencies (cohort.tsv: sample<TAB>recon_dir)
ovasm pan cohort --samples cohort.tsv --out cohort_out
```

---

## Key Parameters

> Note: `run auto`, `run hifi`, and `run short` use `-i` / `-G` / `-o`, whereas `run ont` and `run hybrid` use `--reads` (or `--long` + `--short`) / `--organelle` / `--out`.

### Common Assembly Options (`run auto | hifi | short | ont | hybrid`)

| Flag | Applies to | Meaning & Default |
|---|---|---|
| `-i, --reads <FILE>...` | `auto`, `hifi`, `short` (`--reads` on `ont`) | Input FASTQ/FASTA (plain, `.gz`, `.bgz`) or BAM/uBAM; repeat or pass multiple paths |
| `--long`, `--short` | `auto`, `hybrid` | Separate long-read and short-read mate files for hybrid assembly |
| `-o, --out <DIR>` | all (`--out` on `ont`/`hybrid`) | Output directory; writes `result.json` + per-organelle folders |
| `-G, --organelle <TARGET>` | all (`--organelle` on `ont`/`hybrid`) | Target organelle: `mitochondrion` (`mt`, default on `hifi`/`short`), `plastid` (`pt`), or `both` (`all`) |
| `-x, --lineage <LINEAGE>` | all | Built-in seed & protein lineage (`landplants`/`0`, `metazoa`/`1`, `fungi`/`2`, `chlorophyta`, `rhodophyta`, `stramenopiles`, `alveolata`, `amoebozoa_other`; `auto` default on `run auto`, `landplants` otherwise) |
| `-S, --seeds <SPEC>` | all (`--seeds` on `ont`/`hybrid`) | Custom seed FASTA as `mt=PATH` / `pt=PATH` (or bare `PATH` for single `-G`); replaces the built-in seed library for that organelle |
| `-t, --threads <N>` | all (also `-T` on `hifi`/`short`) | Worker threads (default: all logical CPUs) |
| `-g, --genome-size <SIZE>` | `hifi`, `short` | Collapsed nuclear genome size (`k`/`m`/`g`, e.g. `1.26g`) to guide the depth gate; auto-estimated if omitted |
| `--nuclear-depth <FLOAT>` | `hifi`, `short` | Explicit nuclear peak depth override (useful for high-repeat/polyploid genomes) |
| `-P, --protein-seeds` / `--no-protein-seeds` | `hifi` | Sample-native protein self-seeding first (default on HiFi WGS; falls back to `-x` seeds) |
| `--read-set <MODE>` | `auto`, `hifi`, `short`, `ont`, `hybrid` | `whole-genome` (recruit organelle reads first, default) or `target` (already enriched organelle reads) |
| `--mode <MODE>` | all | `fast` (assemble once + `k`-ladder + evidence, default) or `standard` (adds downsampled junction replicates) |
| `--resolve-pooled-haplotypes` | `hifi`, `short`, `ont`, `hybrid` | Use original long reads to resolve coherent haplotypes in pooled/heteroplasmic phase blocks |
| `--chemistry <CHEM>` / `--r10` | `ont`, `hybrid` | ONT EC mode: `auto` (R10 phased overlap EC on R10 FASTQ, legacy `k=17,25` dBG on R9/CLR), `r10`, or `legacy` |
| `--ram-cache-gb <GiB>` | `hifi` | Hold replay sequences/qualities in RAM up to `<GiB>` instead of disk (default `0` = disk replay when space allows) |
| `--keep-intermediates` | `hifi`, `short` | Keep large recruitment intermediates (`numt_candidates.fastq`, pass pools); default cleans them up once `complete`/`partial` |
| `--json` | `hifi`, `short` | Also print the final `result.json` summary to stdout |

### Methylation & `.ovseed` Marker Options

| Flag | Applies to | Meaning |
|---|---|---|
| `--methylation` | `hifi`, `ont`, `hybrid` | Decode `MM`/`ML` tags from BAMs during recruitment & emit `methylation.{bed,json}` + GFA tags |
| `--methylation-bam <BAM>...` | `hifi`, `ont`, `hybrid` | Supply matching modBAM file(s) alongside FASTQ `--reads` |
| `--max-read-methylation <FLOAT>` | `hifi`, `ont`, `hybrid` | Drop reads whose CpG `5mC` fraction exceeds cutoff (e.g. `0.40`) during ingestion to purge NUMTs/NUPTs |
| `--no-methylation` | `auto` | Disable automatic `modBAM` profiling when BAM modification tags are present |
| `--ovseed <FILE>` | `auto`, `hifi`, `ont`, `hybrid`, `short` | Supply an `.ovseed` pack (or override built-in `full-eukaryota.ovseed`) for multi-kingdom first-round baiting |
| `--ovseed-compete-kingdoms` | `hifi`, `ont`, `hybrid`, `short` | Compete candidate reads against cross-kingdom & bacterial decoy panels to block contamination |

### Pan-Genome Options (`pan merge | reconstruct | cohort`)

| Subcommand | Key Flags | Meaning |
|---|---|---|
| `pan merge` | `-s <TSV>`, `--gfa <SPEC>`, `-G <TARGET>`, `--k <INT>`, `-o <OUT>` | Merge `organelle.gfa` files or `run` directories into a `k=63` (max) pan-graph preserving every conformation |
| `pan reconstruct` | `--reads <R1 R2>`, `--reference mt=GFA pt=GFA`, `--sample <ID>`, `--target-depth <F>`, `--no-frontier` | Reconstruct one individual from short reads against mitochondrial & plastid pan-graphs (`--no-frontier` skips WGS k-mer frontier walk) |
| `pan cohort` | `--samples <TSV>`, `--organelle <TARGET>`, `--sample-info <TSV>`, `-o <OUT>` | Aggregate reconstructed runs into `cohort.gfa`, segment PAVs, VCF genotypes, and recombination junction frequencies |

---

## Outputs

Every `ovasm run` creates `<out>/result.json` (`ovasm.result.v1`) summarizing `status` (`complete`, `partial`, `no_molecule`, `failed`), molecule lengths, circularity, paths, wall time, and peak RSS. Under `-G all`, outputs live in `<out>/mitochondrion/` and `<out>/plastid/`:

| File | Description |
|---|---|
| `molecules.fasta` | Representative assembled chromosomes/circles (circular plastids normalized to `LSC-IRb-SSC-IRa`) |
| `organelle.gfa` | Unified OV-GFA v1 graph retaining read-backed alternative conformations & recombination edges |
| `organelle.unresolved.gfa` | Optional side graph holding unplaced repeat or low-depth candidate contigs when present |
| `evidence.json` | Spanning read counts and copy consistency for every graph junction |
| `assessment.json` | Structural completeness, conserved gene inventory, and graph complexity summary |
| `recruit/<organelle>.fastq` | Retained recruited reads (even after large pass intermediates are automatically pruned) |
| `methylation.bed`, `reads.methylation.tsv`, `methylation.json` | Per-site `CG`/`CHG`/`CHH`/`6mA` calls & per-read calls (when `--methylation` is active) |
| `auto-dispatch.json` | Detected chemistry, `.ovseed` lineage scores, and resolved CLI arguments (`run auto` only) |

---

## Command Modules & Wiki

| Module | Subcommands | Role |
|---|---|---|
| `run` | `auto`, `hifi`, `ont`, `hybrid`, `short` | One-command end-to-end assembly |
| `find` | `recruit`, `discover`, `classify`, `label` | Depth-gated recruitment & seed-free depth-cluster discovery |
| `assemble` | `correct`, `graph`, `filter`, `unify` | ONT/CLR error correction, syncmer/dBG assembly & GFA unification |
| `check` | `evidence`, `unzip`, `assess`, `methylation` | Spanning-read verification, repeat unzipping & `modBAM` methylation |
| `solve` | `linearize`, `primary`, `chromosomes` | Path unwinding & stoichiometry-aware chromosome calling |
| `pan` | `merge`, `import`, `build`, `reconstruct`, `cohort`, `identify`, `sharing` | Pan-organelle graph construction & cohort genetics |
| `seedlib` | `detect`, `prepare` | `.ovseed` diagnostic scanning & first-round bait inspection |

**Documentation & Wiki:**
- **[GitHub Wiki](https://github.com/forageseed/ovasm/wiki):** [Home](https://github.com/forageseed/ovasm/wiki/Home) · [Installation](https://github.com/forageseed/ovasm/wiki/Installation) · [Quick Start](https://github.com/forageseed/ovasm/wiki/Quick-start) · [Parameters](https://github.com/forageseed/ovasm/wiki/Parameters) · [Outputs](https://github.com/forageseed/ovasm/wiki/Outputs) · [Seed Library](https://github.com/forageseed/ovasm/wiki/Seed-library) · [Methylation](https://github.com/forageseed/ovasm/wiki/Methylation) · [Pangenome](https://github.com/forageseed/ovasm/wiki/Pangenome) · [FAQ](https://github.com/forageseed/ovasm/wiki/FAQ)
- **Repository Docs:** [offline installation](docs/installation.md) · [algorithm & thresholds](docs/method.md) · [ONT & hybrid details](docs/long-reads.md) · [`.ovseed` guide](docs/ovseed-protein-detection.md) · [pan-graph reconstruction](docs/reference-reconstruction.md)

---

## Release History

- **[1.2.2](docs/release-1.2.2.md)** — Sub-1 GB gzipped quality sidecar caching (`1.57×–1.62×` faster 8-thread animal/fungal HiFi runs at `0.28–0.29 GB` median RSS) and super-long-IR / tandem-repeat plastid reconstruction (*Eriophorum angustifolium*, *Eriophorum vaginatum*, *Schoenoplectus tabernaemontani*).
- **[1.2.1](docs/release-1.2.1.md)** — Parallel BGZF decompression, lossless on-disk quality staging & bounded candidate replay, plant/fungal ULI-PCR chimera rescue fixes (*Phlegmacium*, *Picea*, *Pinus*, *Schoenoplectus*), rice pan-genome plastid spillover elimination, and container/conda packaging.
- **[1.2.0](docs/release-1.2.0.md)** — Automatic platform & lineage dispatch (`ovasm run auto`), single-pass modBAM decode, cross-kingdom bacterial guard (`seeddb/full-eukaryota.ovseed`, `--ovseed-compete-kingdoms`), pooled haplotype phasing (`--resolve-pooled-haplotypes`), `organelle.unresolved.gfa`, bryophyte leftover-recruitment purity fix, length-class gap polishing, and multi-platform CI builds.
- **[1.1.0](docs/release-1.1.0.md)** — Plant organelle `5mC`/`6mA` methylation & epigenetic NUMT/NUPT separation (`check methylation`, `run hifi`/`run ont` modBAMs), native ONT R10 Simplex phased overlap error correction, canonical `LSC-IRb-SSC-IRa` plastid layout and cohort/low-depth fixes.
- **[1.0.0](docs/release-1.0.0.md)** — Species pan-graph reconstruction v4 (`pan reconstruct` two-layer output) and thousand-sample `pan cohort` engine.
- **[0.9.0](docs/release-0.9.0.md)** — Paired-end short-read gap closure, EM homopolymer polishing and traversal self-assessment.
- **[0.8.0](docs/release-0.8.0.md)** — Self-seeded cross-kingdom recruitment (`-x plant|animal|fungi`), audited seed provenance and `ovasm.result.v1`.
- **[0.7.0](docs/release-0.7.0.md)** — Accelerated 2-bit/GPU recruitment, polyploid depth gating, `run ont` and `run hybrid`.

## Author & License

Developed by **zhicheng jia**. Released under the [MIT License](LICENSE).
