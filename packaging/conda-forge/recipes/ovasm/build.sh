#!/usr/bin/env bash
set -euo pipefail

cargo auditable install --locked --no-track --bins --root "$PREFIX" --path .
cargo-bundle-licenses --format yaml --output THIRDPARTY.yml

mkdir -p "$PREFIX/share/ovasm/seeddb"
cp seeddb/full-eukaryota.ovseed "$PREFIX/share/ovasm/seeddb/"
