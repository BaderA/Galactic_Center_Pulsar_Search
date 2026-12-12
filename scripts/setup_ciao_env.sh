#!/usr/bin/env bash
# Install CIAO (Chandra analysis) + Sherpa + contrib scripts + CALDB into a conda env "ciao".
# Run in WSL:  bash scripts/setup_ciao_env.sh
# Afterwards:  conda activate ciao
set -eo pipefail   # no -u: CIAO activate scripts reference unset vars
ENV=${CIAO_ENV:-ciao}
if ! command -v conda >/dev/null; then
  echo "conda not found. Install Miniforge first:"
  echo "  curl -L -O https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-Linux-x86_64.sh"
  echo "  bash Miniforge3-Linux-x86_64.sh -b && ~/miniforge3/bin/conda init bash && exec bash"
  exit 1
fi
source "$(conda info --base)/etc/profile.d/conda.sh"
if conda env list | awk '{print $1}' | grep -qx "$ENV"; then
  echo "env $ENV exists; skipping create"
else
  conda create -y -n "$ENV" \
    -c https://cxc.cfa.harvard.edu/conda/ciao -c conda-forge \
    ciao sherpa ciao-contrib caldb_main matplotlib scipy astropy "numpy>=2.3.5,<2.5"
fi
conda activate "$ENV"
echo "== checks =="
ciao_version || true
check_ciao_version || true
check_ciao_caldb --latest || check_ciao_caldb || true
python -c "import sherpa, ciao_contrib; print('sherpa', sherpa.__version__)"
which specextract combine_spectra download_chandra_obsid
echo "CIAO OK"
