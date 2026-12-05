# Installation Guide (1.2.1)

[Download precompiled releases](https://github.com/forageseed/ovasm/releases/tag/v1.2.1).
Every OVASM release ships the pure-Rust executable with **all built-in seed databases, protein marker panels, `.ovseed` packs, and nuclear rDNA filters compiled directly into the binary**. No external database download, Python environment, or `htslib` installation is required.

---

## 1. Direct Precompiled Binary

### Windows x86_64

1. Download `ovasm-v1.2.1-windows-x86_64.zip` and extract it completely.
2. Double-click `install.cmd` in the extracted folder.
3. Open a new terminal and run `ovasm --version` (expected: `ovasm 1.2.1`).

The installer verifies the executable against the packaged SHA-256 manifest, copies it to `%LOCALAPPDATA%\Programs\ovasm`, and appends that folder to the current user's `PATH`. The CRT is statically linked.

For an offline or custom-directory installation:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\install.ps1 -InstallDir 'D:\tools\ovasm'
```

You can also run `bin\ovasm.exe` directly from the extracted directory without modifying `PATH` (`-NoPathUpdate` skips `PATH` updates).

### Linux x86_64 and macOS (Apple Silicon / Intel)

- **Linux x86_64:** requires glibc ≥ 2.34; built on Ubuntu 24.04 (`ovasm-v1.2.1-linux-x86_64.tar.gz`).
- **macOS:** native `arm64` Apple Silicon (`ovasm-v1.2.1-macos-aarch64.tar.gz`) and `x86_64` Intel (`ovasm-v1.2.1-macos-x86_64.tar.gz`).

```sh
curl -fsSL https://raw.githubusercontent.com/forageseed/ovasm/v1.2.1/scripts/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"
ovasm --version
```

For offline or already-downloaded archives:

```sh
sh scripts/install.sh --bin-dir /path/to/my/bin \
  --archive /path/to/ovasm-v1.2.1-linux-x86_64.tar.gz \
  --checksums /path/to/SHA256SUMS
```

Or extract the `.tar.gz` anywhere and execute `./bin/ovasm` directly.

---

## 2. Docker (GHCR)

The release workflow publishes a minimal rootless Linux image to `ghcr.io/forageseed/ovasm`:

```sh
docker pull ghcr.io/forageseed/ovasm:v1.2.1

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" ghcr.io/forageseed/ovasm:v1.2.1 --version

docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" ghcr.io/forageseed/ovasm:v1.2.1 \
  run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

---

## 3. Apptainer / Singularity (`.sif`)

Pull the GHCR image directly into a `.sif` on HPC clusters:

```sh
apptainer pull ovasm-v1.2.1.sif docker://ghcr.io/forageseed/ovasm:v1.2.1

apptainer exec --bind "$PWD:/work" ovasm-v1.2.1.sif \
  ovasm run auto -i /work/sample.hifi.fq.gz -G all -t 16 -o /work/result
```

Or build an offline `.sif` locally from a Linux release binary (`ovasm.def`):

```sh
apptainer build --fakeroot --build-arg ovasm_binary=/absolute/path/to/ovasm \
  ovasm-v1.2.1-linux-x86_64.sif ovasm.def
apptainer run ovasm-v1.2.1-linux-x86_64.sif --version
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

## Platform scope

All packages ship the pure-Rust engine with embedded seeds. No external `conda`, Docker, or `htslib` dependency is required when running the native binary directly.
