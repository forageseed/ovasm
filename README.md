<p align="center">
  <img src="docs/logo.png" alt="ovasm logo" width="440"><br>
  <strong>English</strong> | <a href="README.zh-CN.md">简体中文</a>
</p>

# OVASM

**Evidence-stratified organelle genome assembly, base-modification profiling and species pan-genome reconstruction across eukaryotes.**

OVASM recruits organelle reads directly from unsorted whole-genome libraries, strips nuclear insertions (NUMTs/NUPTs) and inter-organellar transfers (MTPTs), builds a read-backed assembly graph, profiles `5mC`/`6mA` methylation from native modBAMs, and reconstructs population-scale organelle pan-genomes from short reads.

It ships as **one self-contained Rust executable** with zero external runtime dependencies—no Conda environment, Docker container, Python wrapper, external assembler or `htslib` required. A typical whole-genome HiFi dataset finishes in ~20 minutes on 8 threads in ~2 GB of RAM (median **18 seconds** on animal and fungal mitogenomes).

![How OVASM works](docs/figures/fig1_ovasm_architecture.png)

---

## Key Capabilities

- **Full-lineage eukaryotic assembly (`-x plant | animal | fungi`, or custom `--seeds`):**
  - **Land plants** (`-x plant` / `0`, default): simultaneous competitive recruitment and assembly of **mitochondria and plastids** (`-G all`) across bryophytes, ferns, gymnosperms and angiosperms, orienting circular plastomes into canonical `LSC-IRb-SSC-IRa` order and preserving multipartite circles and repeat-mediated alternative isomers in `organelle.gfa`.
  - **Animals** (`-x animal` / `1`): sponge-to-vertebrate mitogenomes (32 built-in RefSeq seeds + 551 core proteins under mitochondrial code 5, `TGA = Trp`, with automatic nuclear-component pruning).
  - **Fungi** (`-x fungi` / `2`): *Blastocladiomycota* to *Basidiomycota* mitogenomes (19 built-in RefSeq seeds + 696 core proteins under mold mitochondrial code 4, handling mobile-intron-expanded genomes >200 kb).
  - **Reference-free protein seeding (`-P`, default on HiFi WGS) & custom lineages (`-S`):** extracts conserved six-frame BLOSUM62 protein anchors from the sample's own reads under a reversed-sequence false-positive control, enabling assembly of divergent phyla without close nucleotide references; `--seeds` supports algae, protists or any custom organelle target.
- **Every major sequencing platform & automatic dispatch in one binary (`ovasm run`):**
  - **Automatic routing (`run auto`):** infers platform (`hifi`, `ont`, `hybrid`, `short`), native modBAM modification tags, and eukaryotic host lineage directly from a bounded prefix of the input reads using the bundled [seeddb/full-eukaryota.ovseed](seeddb/full-eukaryota.ovseed) pack.
  - **PacBio HiFi (`run hifi`):** FASTQ/FASTA or native `.bam`/`.ubam`, polyploid-aware depth gating, pooled haplotype phasing (`--phasing`), automatic sparse syncmer `k` ladder (`1001 → 101`), optional NVIDIA PTX replay acceleration (`OVASM_GPU=1`).
  - **ONT R10 Simplex, R9 & Hybrid (`run ont`, `run hybrid`):** built-in `hifiasm (--ont)`-style 4-stage phased overlap error corrector (`--chemistry auto|r10|legacy`, `--r10`: homopolymer-compressed minimizer overlaps, unbridged chimera clipping, directional strand-bias CpG/homopolymer pruning and four-gamete repeat phasing) plus EM homopolymer polishing, pooled phasing (`--phasing`), and optional Illumina hybrid polishing.
  - **Illumina paired-end short reads (`run short`):** dense de Bruijn assembly with insert-size-calibrated paired-end gap closure across repeats and optional cross-kingdom guard (`--ovseed seeddb/full-eukaryota.ovseed --ovseed-compete-kingdoms`).
- **Plant organelle methylation & epigenetic NUMT/NUPT separation (`check methylation`, `--methylation`):**
  - Single-pass pure-Rust parallel BGZF/BAM and SAMtags §1.7 `MM`/`ML` decoder calling per-site and per-segment **`CG`**, **`CHG`**, **`CHH`** 5mC and **`6mA`** directly from PacBio HiFi and ONT Dorado modBAMs without re-reading the BAM across recruitment and profiling.
  - Circular-wrap and symmetric repeat-preserving colinear 31-mer placement retains **100% of genomic CpG sites** across plastid inverted repeats (IRs) and large mitochondrial repeats where linear `MAPQ` aligners drop coverage; `--max-read-methylation` filters hypermethylated nuclear insertions prior to graph construction.
- **Species pan-organelle graphs & thousand-sample cohorts (`ovasm pan`):**
  - Lossless multi-sample OV-GFA merging (`pan merge` at `k = 63`, plus PGGB/minigraph import via `pan import` / `pan build`).
  - Evidence-stratified short-read individual reconstruction (`pan reconstruct`): multiallelic Empirical Bayes + exact maximum-weight matching + Poisson fragment-span junction falsification, emitting strict read-decided (`<organelle>.reads.fasta`) and panel-assisted (`<organelle>.fasta`) assemblies alongside diagnostic `genotypes.vcf`.
  - Cohort synthesis (`pan cohort`) across hundreds to thousands of WGS samples into `cohort.gfa` (with unbridged panel priors stripped), `presence.tsv`, `genotypes.vcf`, `junctions.tsv` and `nearest.tsv`.

---

## Install

Precompiled builds of **1.2.1** are on the [release page](https://github.com/forageseed/ovasm/releases/tag/v1.2.1).

- **Windows x86_64 (statically linked CRT):** download the
  [ZIP](https://github.com/forageseed/ovasm/releases/download/v1.2.1/ovasm-v1.2.1-windows-x86_64.zip),
  extract it, double-click `install.cmd` and open a new terminal.
- **Linux x86_64 (glibc 2.34+) & macOS (Apple Silicon `arm64` / Intel `x86_64`):**

```sh
curl -fsSL https://raw.githubusercontent.com/forageseed/ovasm/v1.2.1/scripts/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"
ovasm --version
```

No internet on the machine? See [offline installation](docs/installation.md).

---

## Quick Start

### Automatic assembly

```bash
ovasm run auto -i sample.fastq.gz -o result
ovasm run auto --long sample.ont.fq.gz --short sample_R1.fq.gz sample_R2.fq.gz -o hybrid
```

The command probes a bounded prefix of each read library and records its route,
quality evidence, `seeddb/full-eukaryota.ovseed` lineage scores and resolved arguments
in `auto-dispatch.json`. Supply `--lineage` when the evidence does not resolve a host
lineage. Use `-G` to choose the organelle target and `--no-methylation` to disable the
automatic use of modification tags in long-read BAM input. The explicit commands below
also accept their usual parameters.

### 1. Cross-lineage HiFi assembly (plants, animals, fungi, algae/custom)

```sh
# Land plant: assemble both mitochondrion and plastid in one pass
ovasm run hifi -i sample.hifi.fastq.gz -G all -t 8 -o result

# Animal mitochondrion (-G mt is default; -x 0|1|2 aliases plant|animal|fungi as in PMAT2)
ovasm run hifi -i sample.hifi.fastq.gz -x animal -t 8 -o result_animal

# Fungal mitochondrion
ovasm run hifi -i sample.hifi.fastq.gz -x fungi -t 8 -o result_fungi

# Algae, protists or custom target using user-supplied seed FASTA
ovasm run hifi -i sample.hifi.fastq.gz -G all -S mt=algae_mt.fa -S pt=algae_pt.fa -t 8 -o result_algae
```

### 2. ONT R10 Simplex, R9, Hybrid & Illumina short reads

```sh
# ONT R10.4 Simplex or R9 (--chemistry auto selects phased overlap EC on R10 FASTQ)
ovasm run ont --reads sample.ont.fastq.gz --organelle both --threads 8 --out result_ont

# Hybrid ONT + Illumina paired-end reads
ovasm run hybrid --long sample.ont.fastq.gz --short sample_R1.fq.gz --short sample_R2.fq.gz --organelle both --threads 8 --out result_hybrid

# Illumina paired-end short reads
ovasm run short -i sample_R1.fq.gz sample_R2.fq.gz -G all -t 8 -o result_short
```

### 3. Organelle `5mC`/`6mA` methylation & epigenetic NUMT/NUPT filtering (PacBio / ONT modBAM)

```sh
# Assemble directly from HiFi or ONT Dorado modBAM, purging hypermethylated NUMT/NUPT reads
ovasm run hifi -i sample.hifi.mod.bam -G all --methylation --max-read-methylation 0.40 -t 16 -o result_meth
ovasm run ont --reads sample.ont.mod.bam --organelle both --methylation --max-read-methylation 0.40 --threads 16 --out result_ont_meth

# Standalone base-modification profiling on an existing FASTA or GFA
ovasm check methylation --target result/mitochondrion/molecules.fasta --gfa result/mitochondrion/organelle.gfa -b sample.mod.bam -t 16 -o meth_out
```

### 4. Species pan-organelle graph & population short-read cohort

```sh
# Prepare a 2-column TSV/TXT: sample<TAB>path (either run directory or organelle.gfa path)
#   ACC_001	assemblies/ACC_001
#   ACC_002	assemblies/ACC_002

# Batch-merge both organelles at once (writes pan/pan.mitochondrion.gfa & pan/pan.plastid.gfa)
ovasm pan merge -s panel_samples.tsv -G all -o pan
# Or merge a single organelle from run directories (-G mt / -G pt) or a direct GFA table:
ovasm pan merge -s mt_gfas.tsv -o pan/pan.mitochondrion.gfa

# Reconstruct an individual from Illumina WGS reads against both organelle pan-graphs
ovasm pan reconstruct --reads wgs_R1.fq.gz --reads wgs_R2.fq.gz \
  --reference mitochondrion=pan/pan.mitochondrion.gfa --reference plastid=pan/pan.plastid.gfa \
  --sample ACC_001 --threads 8 --out recon/ACC_001

# Summarize hundreds or thousands of reconstructed individuals (sample<TAB>recon_dir TSV)
ovasm pan cohort --samples cohort_samples.tsv --out cohort_out
```

### Output layout & agent-ready schema

Every `ovasm run` writes `result/result.json` (schema `ovasm.result.v1`; `--json` also prints it to stdout) reporting `status` (`complete`, `partial`, `no_molecule`, `failed`), molecule lengths and circularity, output paths, warnings, wall time and peak RSS. Under `-G all`, each organelle directory contains:

- `molecules.fasta`: assembled chromosomes/circles (plastids standardized to `LSC-IRb-SSC-IRa`);
- `organelle.gfa` (and optional `organelle.unresolved.gfa` for unplaced low-depth/repeat candidates): unified OV-GFA v1 assembly graph retaining read-supported alternative recombination paths (and `MC:f`/`MP:i`/`MD:f`/`MA:f` segment tags when `--methylation` is enabled);
- `evidence.json` and `assessment.json`: per-junction spanning read support, copy numbers, conserved gene inventory and graph complexity;
- `methylation.bed`, `reads.methylation.tsv` and `methylation.json` (when `--methylation` is enabled).

A run whose status is `complete` or `partial` then removes the large recruitment intermediates it recorded (`recruit/numt_candidates.fastq`, the read pools of `recruit/source_candidates/` and the passes' files; tens of GB on a large library) and lists them in `summary.json` under `intermediates_removed`. The recruited reads `recruit/<organelle>.fastq`, every report and every smaller file stay; `--keep-intermediates` keeps everything, and a `failed` or `no_molecule` run keeps everything for debugging. Other runs' folders under the same `--out` are not touched.

---

## Command Reference

`ovasm run` executes the full pipeline in one command; every stage is also callable individually via `ovasm <module> <command>` (`-h` for concise options, `--help` for all parameters):

| Module | Commands | Purpose |
|---|---|---|
| `run` | `auto`, `hifi`, `ont`, `hybrid`, `short` | End-to-end assembly with automatic dispatch or explicit platform control |
| `find` | `recruit`, `discover`, `classify`, `label` | Depth-gated competitive recruitment and reference-free discovery |
| `assemble` | `correct`, `graph`, `filter`, `unify` | R10/R9 self-correction, syncmer/dBG construction and GFA unification |
| `check` | `evidence`, `unzip`, `assess`, `methylation` | Junction read verification, repeat unzipping, self-assessment and `5mC`/`6mA` profiling |
| `solve` | `linearize`, `primary`, `chromosomes` | Read-threaded path resolution and stoichiometry-aware chromosome calling |
| `pan` | `merge`, `import`, `build`, `reconstruct`, `cohort`, `identify`, `sharing` | Multi-sample pan-graphs, Empirical Bayes short-read reconstruction and cohort summaries |
| `seedlib` | `detect`, `prepare` | Cross-kingdom `.ovseed` diagnostic detection and contamination-guarded first-round bait |

Further details: [algorithm & thresholds](docs/method.md) · [ONT & hybrid assembly](docs/long-reads.md) · [cross-kingdom `.ovseed` guide](docs/ovseed-protein-detection.md) · [species pan-graph reconstruction](docs/reference-reconstruction.md) · [all documentation](docs/benchmarks.md).

---

## Benchmarks Across Kingdoms & Scales

### 1. Land-plant organelle assembly (101 PacBio HiFi libraries)

OVASM completed all **101 land-plant libraries** with a median peak memory of **2.0 GB**. Of the **87 libraries with mitochondrial references**, **79/87** met both the reference coverage and assembly precision thresholds (≥95% each), and **85/87** met the coverage threshold. The plant benchmark also covers complex mitogenomes, a 40× to 1× nuclear-depth dilution series, and HiFi, ONT, hybrid, CLR, and Illumina inputs.

![Land-plant organelle assembly benchmarks across genome complexity, sequencing depth, and sequencing platforms](docs/figures/fig2_plant_benchmark.png)

In panel a, paired counts above bars show clean passes and passes by the reference coverage criterion. The percentage is the clean-pass rate out of 87. The [earlier DToL comparison data](docs/figures/ovasm-vs-oatk-dtol.tsv) are available separately.

### 2. Animal and fungal mitogenome assembly (97 PacBio HiFi datasets)

The cohort included **76 reference-backed datasets** and **21 taxa without a reference**. Under native HiFi read validation, OVASM produced complete and accurate mitogenomes for **51/53 metazoans** and **23/23 fungi** (**74/76** overall). For **18/21** taxa without a reference, the assembled length was within 10% of the published length. Median resource use was **1.25 CPU-min** and **0.43 GB** peak memory in the 76-dataset benchmark.

![Animal and fungal mitochondrial assembly benchmarks, read-level validation, reference-free controls, and resource use](docs/figures/fig3_animal_fungal_benchmark.png)

### 3. Lineage-adaptive methylation filtering

The methylation benchmark evaluated **30 native modBAM datasets** spanning plant and animal HiFi and ONT libraries. The adaptive CpG cutoff uses each sample’s organellar methylation baseline. Filtering restored an **85.7-kb** mitochondrial segment and nine genes in *Medicago arabica* ONT data, and recovered a **313.8-kb** mitochondrial circle in *Astragalus alpinus* HiFi data.

### 4. Species pan-graph + Illumina short-read reconstruction (leave-one-out validation)

- ***Arabidopsis thaliana* (`n = 48` HiFi panel, Illumina WGS reconstruction):** median strict mitochondrial `v2` recall **99.91%** (47/48 ≥ 99%, median **3** molecules, **11.9 min / 6.42 GB**) vs GetOrganelle **6.59%** (2.4 h / 18.45 GB); anchor misjoins drop from **40.7%** (de novo short-read) to **1.3%** (panel layer) and **0.7%** (reads layer). Plastid median recall: **100.00%** (1 molecule). `pan cohort` merges 47 samples into `cohort.gfa` + VCF in **9.96 s / 128 MB**.
- ***Oryza sativa / O. rufipogon* (`n = 6` leave-one-out):** median strict mitochondrial `v2` recall **98.26%** (`v1` coverage **99.65%**, 6.33 GB), whereas GetOrganelle failed on 4/6 samples (>60 GB RAM or 6 h timeout).

---

## Release History

- **[1.2.1](docs/release-1.2.1.md)** — Parallel BGZF decompression, lossless on-disk quality staging & bounded candidate replay, plant/fungal ULI-PCR chimera rescue fixes (*Phlegmacium*, *Picea*, *Pinus*, *Schoenoplectus*), rice pan-genome plastid spillover elimination, and container/conda packaging.
- **[1.2.0](docs/release-1.2.0.md)** — Automatic platform & lineage dispatch (`ovasm run auto`), single-pass modBAM decode, cross-kingdom bacterial guard (`seeddb/full-eukaryota.ovseed`, `--ovseed-compete-kingdoms`), pooled haplotype phasing (`--phasing`), `organelle.unresolved.gfa`, bryophyte leftover-recruitment purity fix, length-class gap polishing, and 3-platform CI builds (Windows, Linux, macOS).
- **[1.1.0](docs/release-1.1.0.md)** — Plant organelle `5mC`/`6mA` methylation & epigenetic NUMT/NUPT separation (`check methylation`, `run hifi`/`run ont` modBAMs), native ONT R10 Simplex phased overlap error correction, canonical `LSC-IRb-SSC-IRa` plastid layout and cohort/low-depth fixes.
- **[1.0.0](docs/release-1.0.0.md)** — Species pan-graph reconstruction v4 (`pan reconstruct` two-layer output) and thousand-sample `pan cohort` engine.
- **[0.9.0](docs/release-0.9.0.md)** — Paired-end short-read gap closure, EM homopolymer polishing and traversal self-assessment.
- **[0.8.0](docs/release-0.8.0.md)** — Self-seeded cross-kingdom recruitment (`-x plant|animal|fungi`), audited seed provenance and `ovasm.result.v1`.
- **[0.7.0](docs/release-0.7.0.md)** — Accelerated 2-bit/GPU recruitment, polyploid depth gating, `run ont` and `run hybrid`.

## Author & License

Developed by **zhicheng jia**. Released under the [MIT License](LICENSE).
