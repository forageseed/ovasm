<div align="center">
  <img src="docs/logo.png" alt="OVASM" width="440" />

  <p>
    <a href="https://github.com/forageseed/ovasm/releases"><img alt="Release" src="https://img.shields.io/github/v/release/forageseed/ovasm?style=flat-square&color=0e7c86&label=Release" /></a>
    <a href="https://github.com/forageseed/ovasm/releases"><img alt="Downloads" src="https://img.shields.io/github/downloads/forageseed/ovasm/total?style=flat-square&color=2ea44f&label=Downloads" /></a>
    <a href="Cargo.toml"><img alt="Rust" src="https://img.shields.io/badge/Rust-1.80%2B-dea584?style=flat-square&logo=rust&logoColor=white" /></a>
    <a href="docs/installation.md"><img alt="Platforms" src="https://img.shields.io/badge/Platforms-Linux%20%7C%20macOS%20%7C%20Windows-3776ab?style=flat-square" /></a>
    <a href="https://github.com/forageseed/ovasm/pkgs/container/ovasm"><img alt="GHCR" src="https://img.shields.io/badge/GHCR-Docker%20%7C%20Apptainer-2496ed?style=flat-square&logo=docker&logoColor=white" /></a>
    <a href="packaging/conda-forge/recipes/ovasm/meta.yaml"><img alt="conda-forge" src="https://img.shields.io/badge/conda--forge-recipe-44a833?style=flat-square&logo=anaconda&logoColor=white" /></a>
    <a href="https://github.com/forageseed/ovasm/wiki/zh-Home"><img alt="Wiki" src="https://img.shields.io/badge/Docs-Wiki-5c4ee5?style=flat-square&logo=github&logoColor=white" /></a>
    <a href="LICENSE"><img alt="License" src="https://img.shields.io/badge/License-MIT-0e7c86?style=flat-square" /></a>
  </p>

  <p><strong>跨真核生物全谱系的证据分层细胞器基因组组装、碱基甲基化分析与物种泛基因组重建引擎。</strong></p>

  <a href="README.md">English</a> | <b>简体中文</b>
</div>

<p align="center">
  <a href="#安装与运行">安装与运行</a> ·
  <a href="#使用指南">使用指南</a> ·
  <a href="#核心参数说明">核心参数说明</a> ·
  <a href="#输出文件说明">输出文件说明</a> ·
  <a href="#命令模块与-wiki">命令模块与 Wiki</a>
</p>

---

OVASM 直接从未经分选的全基因组测序文库中招募细胞器读段，剥离核内细胞器插入片段（NUMT/NUPT）与跨细胞器转移片段（MTPT），构建有读段证据支撑的组装图，直接从原生 `modBAM` 解析 `5mC`/`6mA` 碱基修饰图谱，并基于物种泛图与二代短读段完成千样本规模的群体细胞器重建。

它是一个**零外部运行时依赖的纯 Rust 单一可执行文件**——无需 Python 包装、第三方组装器或 `htslib`。**所有内置种子序列、蛋白标记面板、`.ovseed` 种子包与核 rDNA 过滤库均在编译阶段直接打入可执行文件内部**，安装或拷贝单文件即可离线开箱运行，无需额外下载任何参考库。

![OVASM 工作框架](docs/figures/fig1_ovasm_architecture.png)

## 核心能力

- **真核全谱系覆盖（`-x plant | animal | fungi`，或 `-S` 自定义种子）：**
  - **陆生植物**（`landplants` / `0`，默认）：一次招募竞争性同步组装**线粒体与叶绿体**（`-G all`），自动将环状叶绿体规范为标准 `LSC-IRb-SSC-IRa` 定向，并在 `organelle.gfa` 中保留多环亚基因组与重复介导的替代构象。
  - **动物与真菌**（`metazoa`/`1`、`fungi`/`2`）：内置动物 32 个 / 真菌 19 个 RefSeq 种子及对应线粒体遗传密码表（表 5 / 表 4），并具备针对真菌 ULI-PCR 嵌合体的共线局部重叠裁剪救援。
  - **无参考蛋白自播种（`-P`，HiFi WGS 默认开启）与自定义目标（`-S`）：** 直接从样本自身读段提取六框 BLOSUM62 保守蛋白锚点（带反转序列假阳性对照），无近缘参考也可招募；亦可通过 `-S mt=... -S pt=...` 传入藻类/原生生物自定义种子。
- **全测序平台与自动调度（`ovasm run`）：**
  - **`run auto`**：采样输入前缀，利用编译内置的 `seeddb/full-eukaryota.ovseed` 自动识别测序平台（`hifi`、`ont`、`hybrid`、`short`）、`modBAM` 标签及宿主谱系后启动对应流程。
  - **`run hifi`**：支持 FASTQ/FASTA（`.gz`/BGZF）与原生 `.bam`/`.ubam`，具备多倍体感知深度门控、混池单倍型分相（`--resolve-pooled-haplotypes`）、稀疏 syncmer 自动 `k` 阶梯（`1001 → 101`）、BGZF 多核并行解压及有界读段/质量回放缓存。
  - **`run ont` / `run hybrid`**：内置四阶段 R10 相位重叠自纠错（`--chemistry auto|r10|legacy`、`--r10`）、EM 同聚物抛光、混池分相及 Illumina 混合纠错。
  - **`run short`**：稠密 de Bruijn 图结合插入片段跨度校准的双端缺口闭合，可选跨界细菌诱饵竞争过滤（`--ovseed-compete-kingdoms`）。
- **表观遗传学 NUMT/NUPT 剥离与 `5mC`/`6mA` 分析（`--methylation`、`check methylation`）：** 单次扫描并行解码 BAM `MM`/`ML` 标签，结合环状边界回绕与对称保重复 31-mer 共线定位，在叶绿体 IR 与线粒体大重复区完整保留 CpG 位点。
- **物种泛图与千样本群体队列（`ovasm pan`）：** `k = 63` 无损泛图合并（`pan merge`）、经验贝叶斯 + 泊松跨接证伪短读段个体重建（`pan reconstruct`）及大规模群体汇总（`pan cohort`）。

---

## 安装与运行

`1.2.2` 所有发行形态均已内置全部种子库，无需任何额外数据库配置。

### 1. 直接二进制安装（推荐）

- **Linux x86_64（glibc ≥ 2.34）与 macOS（Apple Silicon `arm64` / Intel `x86_64`）：**

```sh
curl -fsSL https://raw.githubusercontent.com/forageseed/ovasm/v1.2.2/scripts/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"
ovasm --version
```

- **Windows x86_64（静态链接 CRT，免运行库）：** 前往 [GitHub Releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2) 下载 `ovasm-v1.2.2-windows-x86_64.zip`，解压后双击 `install.cmd`，重开终端即可使用。
- **无外网服务器 / 免安装直跑：** 从 [GitHub Releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2) 下载对应系统压缩包解压后，直接执行 `./bin/ovasm` 即可（离线说明见 [docs/installation.md](docs/installation.md)）。

### 2. Docker（GHCR 镜像）

```sh
docker pull ghcr.io/forageseed/ovasm:v1.2.2

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" ghcr.io/forageseed/ovasm:v1.2.2 \
  run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

### 3. Apptainer / Singularity（`.sif` 容器）

可直接从 [GitHub Releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2) 下载已构建好的单文件 `.sif`（约 14 MB，已内置全部种子库，集群节点无需再联网 `pull`）：

```sh
curl -fsSLO https://github.com/forageseed/ovasm/releases/download/v1.2.2/ovasm-v1.2.2-linux-x86_64.sif
curl -fsSLO https://github.com/forageseed/ovasm/releases/download/v1.2.2/ovasm-v1.2.2-linux-x86_64.sif.sha256
sha256sum -c ovasm-v1.2.2-linux-x86_64.sif.sha256

apptainer run --bind "$PWD:/work" ovasm-v1.2.2-linux-x86_64.sif \
  run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

也可直接从 GHCR 拉取转换，或基于 [ovasm.def](ovasm.def) 本地构建：

```sh
apptainer pull ovasm-v1.2.2.sif docker://ghcr.io/forageseed/ovasm:v1.2.2
# 或用本地 Linux 二进制打包：
apptainer build --fakeroot --build-arg ovasm_binary=/absolute/path/to/ovasm \
  ovasm-v1.2.2-linux-x86_64.sif ovasm.def
```

### 4. Conda / Mamba

`conda-forge` 配方已就绪并维护于 [packaging/conda-forge/recipes/ovasm/meta.yaml](packaging/conda-forge/recipes/ovasm/meta.yaml)：

```sh
# 配方并入 conda-forge 主频道后可直接安装：
conda install -c conda-forge ovasm
# 或
mamba install -c conda-forge ovasm

# 当前亦可从本仓库直接本地构建安装：
conda build packaging/conda-forge/recipes/ovasm
```

### 5. 源码编译（Rust 1.80+）

```sh
git clone https://github.com/forageseed/ovasm.git
cd ovasm
cargo install --path . --locked
```

### 国内网络安装指南（GitHub / Docker Hub 访问不顺畅时）

国内校园网或超算节点若直连 GitHub 不稳、且通常无法直连 Docker Hub（`registry-1.docker.io` 超时），建议按以下经国内实测可用的方式安装：

1. **Conda 国内高校镜像源（`conda-forge` 配方合入后，全程无需访问 GitHub）：**
   ```sh
   # 清华 TUNA 镜像：
   conda install -c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge ovasm
   # 或北外 BFSU 镜像：
   conda install -c https://mirrors.bfsu.edu.cn/anaconda/cloud/conda-forge ovasm
   ```
2. **GHCR 直连拉取镜像（国内多网实测比 Docker Hub 更通畅）：**
   ```sh
   docker pull ghcr.io/forageseed/ovasm:v1.2.2
   apptainer pull ovasm-v1.2.2.sif docker://ghcr.io/forageseed/ovasm:v1.2.2
   ```
3. **单文件离线拷入集群（最稳，适合无外网超算）：** 在可访问的本机下载单一压缩包 `ovasm-v1.2.2-linux-x86_64.tar.gz`（~12 MB）或单文件容器 `ovasm-v1.2.2-linux-x86_64.sif`（~14 MB）连同 `SHA256SUMS` / `.sif.sha256` 传入集群。所有内置种子均已编入二进制，拷入即用。若通过第三方 GitHub 加速链接下载，**务必先用官方校验文件核对 `sha256sum` 再运行**。
4. **国内源码编译加速（`rsproxy.cn` Rust 镜像）：**
   ```sh
   export RUSTUP_DIST_SERVER=https://rsproxy.cn
   export RUSTUP_UPDATE_ROOT=https://rsproxy.cn/rustup
   # 并在 ~/.cargo/config.toml 配置 crates-io 替换为 rsproxy-sparse 稀疏索引源
   ```

---

## 使用指南

### 全自动识别路由（`run auto`，最简默认入口）

```sh
# 自动判断测序平台、BAM 修饰标签与真核谱系，并启动组装
ovasm run auto -i sample.fastq.gz -G all -t 16 -o result

# 长短读段混合文库自动路由
ovasm run auto --long sample.ont.fq.gz --short r1.fq.gz r2.fq.gz -G all -t 16 -o hybrid_out
```

`run auto` 仅读取有限前缀探测平台与谱系，在输出目录生成 `auto-dispatch.json` 并调用对应子命令。若已知物种谱系可加 `-x` 跳过自动判断，或用 `-S` 传入自定义种子。

### 指定平台组装（`hifi`、`ont`、`hybrid`、`short`）

```sh
# 陆生植物 HiFi：一次扫描同步组装线粒体与叶绿体（输入为 bgzip 格式时自动多核并行解压）
ovasm run hifi -i sample.hifi.fq.gz -G all -t 16 -o result

# 动物线粒体（-G 默认为 mitochondrion；-x 0|1|2 兼容 PMAT2，对应 plant|animal|fungi）
ovasm run hifi -i reads.hifi.fq.gz -x animal -t 16 -o animal_mt

# 真菌线粒体
ovasm run hifi -i reads.hifi.fq.gz -x fungi -t 16 -o fungi_mt

# 藻类、原生生物或自定义种子
ovasm run hifi -i reads.hifi.fq.gz -G all -S mt=algae_mt.fa -S pt=algae_pt.fa -t 16 -o custom_out

# 混池 / 异质性长读段样本单倍型分相组装
ovasm run hifi -i pooled.hifi.fq.gz -G pt --resolve-pooled-haplotypes -t 16 -o pooled_pt

# ONT R10 Simplex（--chemistry auto 对 R10 FASTQ 自动启用相位重叠纠错，也可显式加 --r10）
ovasm run ont --reads sample.ont.fq.gz --organelle both --threads 16 --out ont_out

# ONT 长读段 + Illumina 双端短读段混合组装
ovasm run hybrid --long sample.ont.fq.gz --short r1.fq.gz --short r2.fq.gz \
  --organelle both --threads 16 --out hybrid_out

# Illumina 双端短读段从头组装
ovasm run short -i r1.fq.gz r2.fq.gz -G all -t 16 -o short_out
```

> **大库提速提示：** 处理 >50 GB 的全基因组 HiFi 文库时，强烈建议输入使用 `bgzip` 压缩以激活多核并行解压；同时保证输出/缓存所在磁盘剩余空间在估算缓存体量基础上至少多留 20 GB，使 `ovasm` 自动将序列与质量分块缓存，避免终末阶段重复扫描原始 `.gz` 文件。

### 原生 `modBAM` 甲基化分析与表观过滤 NUMT/NUPT

```sh
# 从 HiFi 或 ONT Dorado modBAM 直接组装并剔除高 CpG 甲基化核插入读段
ovasm run hifi -i sample.hifi.mod.bam -G all --methylation --max-read-methylation 0.40 -t 16 -o meth_out
ovasm run ont --reads sample.ont.mod.bam --organelle both --methylation --max-read-methylation 0.40 --threads 16 --out ont_meth

# 对已有 FASTA / GFA 单独注释 5mC/6mA 位点与图片段标签
ovasm check methylation --target result/mitochondrion/molecules.fasta \
  --gfa result/mitochondrion/organelle.gfa -b sample.mod.bam -t 16 -o meth_profile
```

### 物种泛细胞器图谱构建与群体重建（`pan`）

```sh
# 1. 准备样本列表（panel.tsv：样本名<TAB>组装目录或 organelle.gfa），批量构建泛图
ovasm pan merge -s panel.tsv -G all -o pan

# 2. 基于物种泛图，从单个品系的 Illumina WGS 短读段重建双细胞器
ovasm pan reconstruct --reads wgs_R1.fq.gz --reads wgs_R2.fq.gz \
  --reference mitochondrion=pan/pan.mitochondrion.gfa \
  --reference plastid=pan/pan.plastid.gfa \
  --sample ACC_001 -t 8 --out recon/ACC_001

# 3. 汇总百至千级重建样本（cohort.tsv：样本名<TAB>recon目录），导出群体泛图、PAV、VCF 与连接频率
ovasm pan cohort --samples cohort.tsv --out cohort_out
```

---

## 核心参数说明

> 提示：`run auto`、`run hifi`、`run short` 支持 `-i` / `-G` / `-o` 短参数；`run ont` 与 `run hybrid` 需使用长参数 `--reads`（或 `--long` + `--short`）、`--organelle` 与 `--out`。

### 常用组装参数（`run auto | hifi | short | ont | hybrid`）

| 参数 | 适用子命令 | 含义与默认值 |
|---|---|---|
| `-i, --reads <FILE>...` | `auto`、`hifi`、`short`（`ont` 用 `--reads`） | 输入 FASTQ/FASTA（支持未压缩、`.gz`、`.bgz`）或 BAM/uBAM，可多文件或重复传参 |
| `--long`、`--short` | `auto`、`hybrid` | 混合模式分别指定长读段与双端短读段文件 |
| `-o, --out <DIR>` | 全部（`ont`/`hybrid` 用 `--out`） | 输出目录；生成 `result.json` 及各细胞器子目录 |
| `-G, --organelle <TARGET>` | 全部（`ont`/`hybrid` 用 `--organelle`） | 目标细胞器：`mitochondrion`（`mt`，`hifi`/`short` 默认）、`plastid`（`pt`）或 `both`（`all`） |
| `-x, --lineage <LINEAGE>` | 全部 | 内置种子与蛋白谱系：`landplants`（`0`）、`metazoa`（`1`）、`fungi`（`2`）、`chlorophyta`、`rhodophyta`、`stramenopiles`、`alveolata`、`amoebozoa_other`（`run auto` 默认 `auto`，其余默认 `landplants`） |
| `-S, --seeds <SPEC>` | 全部（`ont`/`hybrid` 用 `--seeds`） | 自定义种子 FASTA，格式 `mt=PATH` / `pt=PATH`（单细胞器可直传 `PATH`）；覆盖对应细胞器内置库 |
| `-t, --threads <N>` | 全部（`hifi`/`short` 亦支持 `-T`） | 并行线程数（默认使用全部可用核） |
| `-g, --genome-size <SIZE>` | `hifi`、`short` | 核基因组折叠大小（如 `1.26g`），辅助深度门控；不传则自动从读段估算 |
| `--nuclear-depth <FLOAT>` | `hifi`、`short` | 手动指定核主峰深度（多倍体或高重复复杂基因组可显式给定） |
| `-P, --protein-seeds` / `--no-protein-seeds` | `hifi` | 是否先从样本自身读段提取保守蛋白种子（HiFi WGS 默认开启，未命中回退 `-x` 种子库） |
| `--read-set <MODE>` | `auto`、`hifi`、`short`、`ont`、`hybrid` | `whole-genome`（全基因组先招募，默认）或 `target`（已富集纯化的细胞器读段直接组装） |
| `--mode <MODE>` | 全部 | `fast`（单次完整组装 + 证据图，默认）或 `standard`（额外抽样复现检验各连接稳定度） |
| `--resolve-pooled-haplotypes` | `hifi`、`short`、`ont`、`hybrid` | 利用原始长读段在混池或异质性相位块内筛选自洽单倍型 |
| `--chemistry <CHEM>` / `--r10` | `ont`、`hybrid` | ONT 纠错模式：`auto`（R10 FASTQ 走相位重叠纠错，R9/CLR 走 `k=17,25` dBG）、`r10` 或 `legacy` |
| `--ram-cache-gb <GiB>` | `hifi` | 允许用于内存序列/质量缓存的上限（GiB，默认 `0` 即在空间充足时写磁盘回放缓存） |
| `--keep-intermediates` | `hifi`、`short` | 保留招募过程大体积中间文件；默认在 `complete`/`partial` 后自动清理 |
| `--json` | `hifi`、`short` | 结束时将 `result.json` 摘要同步打印至标准输出 |

### 甲基化与 `.ovseed` 跨界竞争参数

| 参数 | 适用子命令 | 含义 |
|---|---|---|
| `--methylation` | `hifi`、`ont`、`hybrid` | 在 BAM 读取阶段同步解码 `MM`/`ML` 标签并产出 `methylation.{bed,json}` 与图注释标签 |
| `--methylation-bam <BAM>...` | `hifi`、`ont`、`hybrid` | 当主输入 `--reads` 为 FASTQ/FASTA 时，单独挂载对应的 `modBAM` 文件 |
| `--max-read-methylation <FLOAT>` | `hifi`、`ont`、`hybrid` | 单条读段 CpG `5mC` 比例上限（如 `0.40`），高于阈值则在读取阶段作为 NUMT/NUPT 剔除 |
| `--no-methylation` | `auto` | 当输入为 `modBAM` 时关闭默认的自动甲基化分析与过滤 |
| `--ovseed <FILE>` | `auto`、`hifi`、`ont`、`hybrid`、`short` | 指定 `.ovseed` 多界标记包用于首轮诱饵检测（默认内置 `full-eukaryota.ovseed`） |
| `--ovseed-compete-kingdoms` | `hifi`、`ont`、`hybrid`、`short` | 在原读段与细菌/跨界诱饵面板间执行竞争筛选，阻止非目标细菌与跨界污染 |

### 泛基因组参数（`pan merge | reconstruct | cohort`）

| 子命令 | 核心参数 | 含义 |
|---|---|---|
| `pan merge` | `-s <TSV>`、`--gfa <SPEC>`、`-G <TARGET>`、`--k <INT>`、`-o <OUT>` | 基于共享 `k`-mer（默认且最大 `k=63`）无损合并多个 `organelle.gfa` 或 `run` 目录 |
| `pan reconstruct` | `--reads <R1 R2>`、`--reference mt=GFA pt=GFA`、`--sample <ID>`、`--target-depth <F>`、`--no-frontier` | 基于双细胞器泛图重建个体短读段样本（`--no-frontier` 跳过 WGS 样本特有延伸边探测） |
| `pan cohort` | `--samples <TSV>`、`--organelle <TARGET>`、`--sample-info <TSV>`、`-o <OUT>` | 汇总批量重建目录，产出群体图 `cohort.gfa`、区段存在表、VCF 基因型及重组连接频率 |

---

## 输出文件说明

每次 `ovasm run` 都会在 `<out>/result.json` 写入标准化的运行回执（`ovasm.result.v1`），记录 `status`（`complete`、`partial`、`no_molecule`、`failed`）、分子长度、成环情况、文件路径、耗时与峰值内存。启用 `-G all` 时，结果分置于 `<out>/mitochondrion/` 与 `<out>/plastid/`：

| 文件 | 说明 |
|---|---|
| `molecules.fasta` | 代表性组装序列（环状叶绿体自动规范为 `LSC-IRb-SSC-IRa` 定向） |
| `organelle.gfa` | 统一 OV-GFA v1 组装图，保留有原始读段支撑的替代重组连接与拷贝数信息 |
| `organelle.unresolved.gfa` | 可选附属图文件，保留复杂样本中未唯一归位的重复或低深度候选区段 |
| `evidence.json` | 图中每条连接的跨接读段计数与拷贝数一致率审计 |
| `assessment.json` | 环化/拓扑自评、保守细胞器基因检出清单与图复杂度总结 |
| `recruit/<organelle>.fastq` | 最终招募到的细胞器读段（运行成功后大体积中间池自动清理，但本文件始终保留） |
| `methylation.bed`、`reads.methylation.tsv`、`methylation.json` | 逐位点 `CG`/`CHG`/`CHH`/`6mA` 修饰及逐读段甲基化分流统计（启用 `--methylation` 时生成） |
| `auto-dispatch.json` | 平台探测、`.ovseed` 谱系得分及实际解析参数（仅 `run auto` 输出） |

---

## 命令模块与 Wiki

除一步式 `ovasm run` 外，所有内部阶段均可按模块单独调用（`-h` 看常用选项，`--help` 看全部参数）：

| 模块 | 子命令 | 功能定位 |
|---|---|---|
| `run` | `auto`、`hifi`、`ont`、`hybrid`、`short` | 一步完成招募、组装、验证与评估 |
| `find` | `recruit`、`discover`、`classify`、`label` | 深度门控竞争性招募与无种子深度簇发现 |
| `assemble` | `correct`、`graph`、`filter`、`unify` | ONT/CLR 自纠错、syncmer/dBG 构图与 GFA 统一 |
| `check` | `evidence`、`unzip`、`assess`、`methylation` | 连接跨接读段验证、重复解链与 `modBAM` 修饰分析 |
| `solve` | `linearize`、`primary`、`chromosomes` | 读段穿引路径展开与多染色体/异构体求解 |
| `pan` | `merge`、`import`、`build`、`reconstruct`、`cohort`、`identify`、`sharing` | 物种泛图合图、短读段个体重建与群体遗传统计 |
| `seedlib` | `detect`、`prepare` | `.ovseed` 多界标记探测与首轮诱饵检查 |

**文档与 Wiki：**
- **[GitHub Wiki](https://github.com/forageseed/ovasm/wiki/zh-Home)：** [首页](https://github.com/forageseed/ovasm/wiki/zh-Home) · [安装与容器](https://github.com/forageseed/ovasm/wiki/zh-Installation) · [快速上手](https://github.com/forageseed/ovasm/wiki/zh-Quick-start) · [参数手册](https://github.com/forageseed/ovasm/wiki/zh-Parameters) · [输出详解](https://github.com/forageseed/ovasm/wiki/zh-Outputs) · [内置种子库](https://github.com/forageseed/ovasm/wiki/zh-Seed-library) · [甲基化过滤](https://github.com/forageseed/ovasm/wiki/zh-Methylation) · [物种泛图](https://github.com/forageseed/ovasm/wiki/zh-Pangenome) · [常见问题](https://github.com/forageseed/ovasm/wiki/zh-FAQ)
- **仓库技术文档：** [离线与源码安装](docs/installation.md) · [算法与阈值说明](docs/method.md) · [ONT 与混合组装](docs/long-reads.md) · [`.ovseed` 跨界检测](docs/ovseed-protein-detection.md) · [泛图短读段重建](docs/reference-reconstruction.md)

---

## 版本历史

- **[1.2.2](docs/release-1.2.2.md)** — 放开 `< 1 GB` gzip 文库无损质量盘缓存（8 线程动物/真菌提速 `1.57×–1.62×`，峰值 RSS `0.28–0.29 GB`）与莎草科超长 IR / 串联重复叶绿体完整单环重建（*Eriophorum angustifolium*、*Eriophorum vaginatum*、*Schoenoplectus tabernaemontani*）。
- **[1.2.1](docs/release-1.2.1.md)** — BGZF 并行解压、无损质量分块盘缓存与有界候选读段回放、植物与真菌 ULI-PCR 嵌合裁剪修复（*Phlegmacium*、*Picea*、*Pinus*、*Schoenoplectus*）、水稻泛图叶绿体溢入消除与容器/Conda 打包支持。
- **[1.2.0](docs/release-1.2.0.md)** — `ovasm run auto` 全自动平台/谱系调度、单次扫描 `modBAM` 解码、跨界细菌防污染竞争（`seeddb/full-eukaryota.ovseed`、`--ovseed-compete-kingdoms`）、混池单倍型分相（`--resolve-pooled-haplotypes`）、`organelle.unresolved.gfa` 保留、苔藓全目标深度一致性净度修复、同长度类缺口抛光与多平台自动编译发布。
- **[1.1.0](docs/release-1.1.0.md)** — 植物细胞器 `5mC`/`6mA` 甲基化分析与表观 NUMT/NUPT 分离（`check methylation` 及 `run hifi`/`run ont` modBAM 支持）、原生 ONT R10 Simplex 相位重叠自纠错、叶绿体标准 `LSC-IRb-SSC-IRa` 定向及群体/浅深度修复。
- **[1.0.0](docs/release-1.0.0.md)** — 物种泛图重建 v4（`pan reconstruct` 双层证据输出）与千样本群体汇总引擎（`pan cohort`）。
- **[0.9.0](docs/release-0.9.0.md)** — 双端短读段缺口闭合、EM 同聚物抛光与组装遍历自检。
- **[0.8.0](docs/release-0.8.0.md)** — 植物/动物/真菌跨界蛋白自播种招募、种子溯源核验与 `ovasm.result.v1`。
- **[0.7.0](docs/release-0.7.0.md)** — 2-bit/GPU 招募加速、多倍体核深度门控、`run ont` 与 `run hybrid`。

## 作者与许可

作者：**zhicheng jia**。基于 [MIT License](LICENSE) 开源发布。
