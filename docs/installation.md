# Installation Guide (1.2.2)

[Download precompiled releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2).
Every OVASM release ships the pure-Rust executable with **all built-in seed databases, protein marker panels, `.ovseed` packs, and nuclear rDNA filters compiled directly into the binary**. No external database download, Python environment, or `htslib` installation is required.

---

## 1. Direct Precompiled Binary

### Windows x86_64

1. Download `ovasm-v1.2.2-windows-x86_64.zip` and extract it completely.
2. Double-click `install.cmd` in the extracted folder.
3. Open a new terminal and run `ovasm --version` (expected: `ovasm 1.2.2`).

The installer verifies the executable against the packaged SHA-256 manifest, copies it to `%LOCALAPPDATA%\Programs\ovasm`, and appends that folder to the current user's `PATH`. The CRT is statically linked.

For an offline or custom-directory installation:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\install.ps1 -InstallDir 'D:\tools\ovasm'
```

You can also run `bin\ovasm.exe` directly from the extracted directory without modifying `PATH` (`-NoPathUpdate` skips `PATH` updates).

### Linux x86_64 and macOS (Apple Silicon / Intel)

- **Linux x86_64:** requires glibc ≥ 2.34; built on Ubuntu 24.04 (`ovasm-v1.2.2-linux-x86_64.tar.gz`).
- **macOS:** native `arm64` Apple Silicon (`ovasm-v1.2.2-macos-aarch64.tar.gz`) and `x86_64` Intel (`ovasm-v1.2.2-macos-x86_64.tar.gz`).

```sh
curl -fsSL https://raw.githubusercontent.com/forageseed/ovasm/v1.2.2/scripts/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"
ovasm --version
```

For offline or already-downloaded archives:

```sh
sh scripts/install.sh --bin-dir /path/to/my/bin \
  --archive /path/to/ovasm-v1.2.2-linux-x86_64.tar.gz \
  --checksums /path/to/SHA256SUMS
```

Or extract the `.tar.gz` anywhere and execute `./bin/ovasm` directly.

---

## 2. Docker (GHCR)

The release workflow publishes a minimal rootless Linux image to `ghcr.io/forageseed/ovasm`:

```sh
docker pull ghcr.io/forageseed/ovasm:v1.2.2

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" ghcr.io/forageseed/ovasm:v1.2.2 --version

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" ghcr.io/forageseed/ovasm:v1.2.2 \
  run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

---

## 3. Apptainer / Singularity (`.sif`)

Download the prebuilt single-file `.sif` image (~14 MB, self-contained with all built-in seeds) from [GitHub Releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.2):

```sh
curl -fsSLO https://github.com/forageseed/ovasm/releases/download/v1.2.2/ovasm-v1.2.2-linux-x86_64.sif
curl -fsSLO https://github.com/forageseed/ovasm/releases/download/v1.2.2/ovasm-v1.2.2-linux-x86_64.sif.sha256
sha256sum -c ovasm-v1.2.2-linux-x86_64.sif.sha256

apptainer run --bind "$PWD:/work" ovasm-v1.2.2-linux-x86_64.sif \
  run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

Or pull directly from GHCR or build locally from a Linux release binary (`ovasm.def`):

```sh
apptainer pull ovasm-v1.2.2.sif docker://ghcr.io/forageseed/ovasm:v1.2.2

apptainer build --fakeroot --build-arg ovasm_binary=/absolute/path/to/ovasm \
  ovasm-v1.2.2-linux-x86_64.sif ovasm.def
apptainer run ovasm-v1.2.2-linux-x86_64.sif --version
```

`seeddb/full-eukaryota.ovseed` is also stored in both container images at `/usr/local/share/ovasm/seeddb/full-eukaryota.ovseed`.

---

## 4. Conda / Mamba

The recipe scaffold lives at [packaging/conda-forge/recipes/ovasm/meta.yaml](../packaging/conda-forge/recipes/ovasm/meta.yaml):

```sh
# Once merged on conda-forge:
conda install -c conda-forge ovasm
# or
mamba install -c conda-forge ovasm

# Or build locally from the repository recipe today:
conda build packaging/conda-forge/recipes/ovasm
```

---

## 5. Build from Source (Rust 1.80+)

```sh
git clone https://github.com/forageseed/ovasm.git
cd ovasm
cargo install --path . --locked
ovasm --version
```

## 6. Mainland China / Restricted-GitHub Installation

- **Conda mirrors (no GitHub needed once published on `conda-forge`):**
  ```sh
  conda install -c https://mirrors.tuna.tsinghua.edu.cn/anaconda/cloud/conda-forge ovasm
  # or
  conda install -c https://mirrors.bfsu.edu.cn/anaconda/cloud/conda-forge ovasm
  ```
- **GHCR direct container pull (reachable in mainland networks where Docker Hub times out):**
  `docker pull ghcr.io/forageseed/ovasm:v1.2.2` or `apptainer pull ovasm-v1.2.2.sif docker://ghcr.io/forageseed/ovasm:v1.2.2`
- **Offline single-file transfer:** copy `ovasm-v1.2.2-linux-x86_64.tar.gz` or `ovasm-v1.2.2-linux-x86_64.sif` together with `SHA256SUMS` / `.sif.sha256` onto the cluster and run `sha256sum -c` before use (all seed databases are compiled inside).
- **Source build via `rsproxy.cn` Rust mirror:** set `RUSTUP_DIST_SERVER=https://rsproxy.cn`, `RUSTUP_UPDATE_ROOT=https://rsproxy.cn/rustup`, and replace `crates-io` with `rsproxy-sparse` in `~/.cargo/config.toml`.

## Platform scope

All packages ship the pure-Rust engine with embedded seeds. No external `conda`, Docker, or `htslib` dependency is required when running the native binary directly.
