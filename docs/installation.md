# Prebuilt installation (1.2.1)

[Download the release](https://github.com/forageseed/ovasm/releases/tag/v1.2.1).
These packages contain the executable and built-in seed references. Building from
source, installing Rust/C compilers and administrator permission are unnecessary.

## Windows x86_64

1. Download `ovasm-v1.2.1-windows-x86_64.zip` and extract it completely.
2. Double-click `install.cmd` in the extracted folder.
3. Open a new terminal and run `ovasm --version` (expected: `ovasm 1.2.1`).

The installer checks the executable against the packaged SHA-256 manifest,
copies it to `%LOCALAPPDATA%\Programs\ovasm` and adds that directory to the
current user's PATH. Existing PATH entries are preserved. No machine-wide PATH
change or administrator access is needed. The CRT is statically linked.

For an offline or custom-directory installation:

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File .\install.ps1 -InstallDir 'D:\tools\ovasm'
```

Alternatively run `bin\ovasm.exe` in the extracted package directly. `-NoPathUpdate`
skips all persistent user PATH changes. Uninstall by removing the installed
`ovasm.exe` and its own PATH entry; the installer does not own your data/results.

## Linux x86_64 and macOS (Apple Silicon / Intel)

- **Linux x86_64:** requires glibc >=2.34; built on Ubuntu 24.04 (`ovasm-v1.2.1-linux-x86_64.tar.gz`).
- **macOS:** native `arm64` Apple Silicon (`ovasm-v1.2.1-macos-aarch64.tar.gz`) and `x86_64` Intel (`ovasm-v1.2.1-macos-x86_64.tar.gz`), linking only system libraries.
- **No external runtime dependencies:** no graph-kernel C compiler or zlib development headers are needed.

```sh
curl -fsSL https://raw.githubusercontent.com/forageseed/ovasm/v1.2.1/scripts/install.sh | sh
export PATH="$HOME/.local/bin:$PATH"
ovasm --version
```

The script checks the OS and CPU architecture, downloads the matching release
archive plus `SHA256SUMS`, verifies SHA-256, checks the extracted executable
version and installs only the binary in `~/.local/bin`. It never calls `sudo` or
invokes a compiler. To use a different location or an already-downloaded package:

```sh
sh scripts/install.sh --bin-dir /path/to/my/bin \
  --archive /path/to/ovasm-v1.2.1-linux-x86_64.tar.gz \
  --checksums /path/to/SHA256SUMS
```

You can also extract the `.tar.gz` and run its `bin/ovasm` directly. No installer
modifies shell startup files; the exported `PATH` applies to the current terminal.
For future terminals add that directory to your shell profile if not already present.

## Containers

The release workflow publishes the Linux image to
`ghcr.io/forageseed/ovasm` under the corresponding Git tag.
The executable is the image entry point. Mount a working directory for reads
and output files, and run with the calling user's UID and GID when writing there.

```sh
tag=vX.Y.Z  # Use a published release tag.
docker run --rm --user "$(id -u):$(id -g)" \
  -v "$PWD:/work" "ghcr.io/forageseed/ovasm:$tag" --help
```

Build an Apptainer image from the matching release's source checkout and Linux
executable. The seed package is also available inside both containers at
`/usr/local/share/ovasm/seeddb/full-eukaryota.ovseed`.

```sh
apptainer build --fakeroot --build-arg ovasm_binary=/absolute/path/to/ovasm \
  ovasm-v1.2.1-linux-x86_64.sif ovasm.def
apptainer run ovasm-v1.2.1-linux-x86_64.sif --version
```

## Platform scope

All packages ship the pure-Rust engine. No external conda, Docker or `htslib`
dependency is required. Biological validation and output interpretation are
separate; inspect graph evidence and any unresolved paths before publishing.
