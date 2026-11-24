#!/bin/bash
# Install LocalColabFold (pixi-based installer, introduced Jan 2026) on the HEAD NODE.
# No sudo needed. Run once:  bash 00_install_localcolabfold.sh
# Source: https://github.com/YoshitakaMo/localcolabfold (README)

set -euo pipefail

INSTALL_PARENT="$HOME/software"          # where the localcolabfold folder will live

mkdir -p "$INSTALL_PARENT"
cd "$INSTALL_PARENT"

# 1. Install the pixi package manager (user-level, goes to ~/.pixi)
if ! command -v pixi >/dev/null 2>&1; then
    curl -fsSL https://pixi.sh/install.sh | sh
    export PATH="$HOME/.pixi/bin:$PATH"
fi

# 2. Clone and install LocalColabFold
if [ ! -d localcolabfold ]; then
    git clone https://github.com/yoshitakamo/localcolabfold.git
fi
cd localcolabfold
pixi install && pixi run setup

COLABFOLD_BIN="$INSTALL_PARENT/localcolabfold/.pixi/envs/default/bin"
echo
echo "Installation finished. colabfold_batch is in:"
echo "  $COLABFOLD_BIN"
echo
"$COLABFOLD_BIN/colabfold_batch" --help | head -20
