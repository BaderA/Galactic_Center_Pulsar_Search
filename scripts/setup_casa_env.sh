#!/usr/bin/env bash
# Modular CASA (casatools + casatasks) on Ubuntu 24.04 / WSL, in a uv virtual environment ~/casa-venv.
# Run in Ubuntu:  bash scripts/setup_casa_env.sh      then:  source ~/casa-venv/bin/activate
#
# Why not conda: conda's Python links OpenSSL >= 3.3, while CASA's libraries need the system OpenSSL 3.0;
# one process cannot load both. The casatools wheel also bundles libssl/libldap/liblber built on
# AlmaLinux 9, which need Red Hat-only OpenSSL symbols (EVP_md2, version OPENSSL_3.0.1). Moving those
# three aside makes CASA use Ubuntu's own copies, which match Ubuntu's OpenSSL.
set -euo pipefail
command -v uv >/dev/null || { curl -LsSf https://astral.sh/uv/install.sh | sh; source "$HOME/.local/bin/env"; }
for lib in libldap.so.2 liblber.so.2 libssl.so.3; do
  [ -e "/usr/lib/x86_64-linux-gnu/$lib" ] || { echo "missing system $lib: sudo apt install libldap2 libssl3t64"; exit 1; }
done
[ -d ~/casa-venv ] || uv venv --python 3.12 ~/casa-venv
source ~/casa-venv/bin/activate
uv pip install casatools casatasks casaconfig numpy matplotlib six
L=$(python -c "import importlib.util,os; print(os.path.join(os.path.dirname(importlib.util.find_spec('casatools').origin), '__casac__', 'lib'))")
mkdir -p "$L/disabled"
for f in libssl.so.3 libldap.so.2 liblber.so.2; do [ -e "$L/$f" ] && mv "$L/$f" "$L/disabled/" && echo "moved bundled $f aside"; done
grep -q PYTHONWARNINGS ~/casa-venv/bin/activate || echo 'export PYTHONWARNINGS="ignore::SyntaxWarning"' >> ~/casa-venv/bin/activate
# CASA reference ("measures") data in ~/.casa/data
mkdir -p ~/.casa/data
[ -e ~/.casa/config.py ] || cat > ~/.casa/config.py <<'CFG'
import os
measurespath = os.path.expanduser("~/.casa/data")
measures_auto_update = True
data_auto_update = True
CFG
python -c "import casaconfig, os; casaconfig.pull_data(os.path.expanduser('~/.casa/data'))" || true
python -c "import casatools, casatasks; print('CASA OK', casatools.version_string())"
echo "Ready. Start CASA work with:  source ~/casa-venv/bin/activate"
