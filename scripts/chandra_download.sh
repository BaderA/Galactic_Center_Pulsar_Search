#!/usr/bin/env bash
# Download Chandra archive files for T2c. Run in WSL inside the ciao env:
#   conda activate ciao && bash scripts/chandra_download.sh
# Stage 1: evt2 for every ACIS obsid in csc_stack_obs.tsv; stage 2: keep obsids where T2c is on a live,
# non-grating chip (chandra_select.py); stage 3: support files for kept obsids. Re-run safely to resume.
set -o pipefail
# refuse to run with other Python environments stacked on top of ciao
if [ -n "${VIRTUAL_ENV:-}" ] || ! python -c "import stk, ciao_contrib" 2>/dev/null; then
  echo "ERROR: run from a clean shell: deactivate venvs, 'conda deactivate' until none, then 'conda activate ciao'."
  echo "python = $(command -v python)"; exit 1
fi
REPO=$(cd "$(dirname "$0")/.." && pwd)
DATA=${CHANDRA_DATA:-/mnt/c/Users/alisa/chandra}
LIST=$REPO/results/chandra_t2c/csc_stack_obs.tsv
mkdir -p "$DATA"; cd "$DATA"
OBS=$(awk -F'\t' 'NR>1 && $3 ~ /acis/ {gsub(/ /,"",$1); print $1}' "$LIST" | sort -un)
echo "ACIS obsids: $(echo $OBS | wc -w)"
for o in $OBS; do
  f=$(ls $o/primary/*evt2* 2>/dev/null | head -1)
  if [ -n "$f" ] && gzip -t "$f" 2>/dev/null; then continue; fi
  [ -n "$f" ] && { echo "incomplete $f; re-downloading"; rm -f "$f"; }
  for try in 1 2 3; do timeout 900 download_chandra_obsid $o evt2 && break; echo "retry $o"; rm -f $o/primary/*evt2*; sleep 10; done
done
python "$REPO/scripts/chandra_select.py" "$DATA" "$REPO/results/chandra_t2c/obsids.csv" || exit 1
KEEP=$(awk -F, 'NR>1 {sub(/\r$/,"")} NR>1 && $NF=="1" {print $1}' "$REPO/results/chandra_t2c/obsids.csv" | sort -un)
echo "kept: $(echo $KEEP | wc -w)"
for o in $KEEP; do
  bad=0; for f in $o/primary/*asol* $o/primary/*bpix* $o/secondary/*msk1*; do [ -e "$f" ] && gzip -t "$f" 2>/dev/null || bad=1; done
  [ $bad = 0 ] && continue
  for try in 1 2 3; do timeout 900 download_chandra_obsid $o asol,bpix,msk,mtl,flt,pbk && break; echo "retry $o"; sleep 10; done
done
du -sh "$DATA"; echo "DOWNLOAD DONE"
