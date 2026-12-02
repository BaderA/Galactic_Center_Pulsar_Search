#!/usr/bin/env bash
# Wait until all Parkes files are downloaded and reduced, then run the whole search chain.
# Run in the Ubuntu (WSL) window with PRESTO active and LEAVE THE WINDOW OPEN:
#     bash scripts/run_after_download.sh
# Everything it prints is also saved to results/run_after_download.log.
# Safe to stop with Ctrl+C and start again: every step resumes where it left off.
set -u
cd "$(dirname "$0")/.."
N=${1:-82}
F=pulsar_data/parkes/Gm1260-0727_2048ch_256us.fil
REDUCE_LOG=pulsar_data/parkes/reduce_log.csv
mkdir -p results
exec > >(tee -a results/run_after_download.log) 2>&1

if ! command -v prepsubband >/dev/null; then
  source ~/miniforge3/etc/profile.d/conda.sh && conda activate presto
fi

count() { local c; c=$(grep -c '^uwl_' "$REDUCE_LOG" 2>/dev/null); echo "${c:-0}"; }
while [ "$(count)" -lt "$N" ]; do
  echo "$(date '+%a %H:%M') waiting for the download: $(count)/$N files reduced"
  sleep 900
done
echo "$(date '+%a %H:%M') all $N files reduced; starting in 2 minutes"
sleep 120

step() { echo; echo "===== $(date '+%a %H:%M') $* ====="; "$@" || echo "!!!!! step failed: $*"; }

step python scripts/presto_search.py "$F"                                   # ~6 h: full FFT search
step python scripts/presto_search.py "$F" --watchlist watchlist.txt         # minutes: re-fold the two weak candidates
python -c "import riptide" 2>/dev/null || pip install riptide-ffa
step python scripts/ffa_search.py "$F"                                      # ~2 h: slow pulsars 0.5-10 s
step python scripts/presto_search.py "$F" --zmax 100 --lodm 1000 --hidm 2500  # long: binary pulsars at GC DMs
echo; echo "===== $(date '+%a %H:%M') all done; results in results/presto ====="
