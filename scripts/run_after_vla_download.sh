#!/usr/bin/env bash
# Wait for scripts/stream_untar.py to finish, check it, then run the Stokes I/V imaging.
# Run in a second Ubuntu window:  bash scripts/run_after_vla_download.sh 2>&1 | tee ~/vla_auto.log
DEST=${DEST:-/mnt/c/Users/alisa/vla}
VNAME=${VNAME:-19A-397_0825}
STATE=$DEST/.stream_untar_state.json
DLLOG=${DLLOG:-$HOME/vla_download.log}
cd "$(dirname "$0")/.." || exit 1
echo "$(date +%T) waiting for the download to finish ($STATE) ..."
until python3 -c "import json,sys; sys.exit(0 if json.load(open('$STATE')).get('done') else 1)" 2>/dev/null; do
  sleep 300
done
if grep -q "DOES NOT MATCH" "$DLLOG" 2>/dev/null; then
  echo "$(date +%T) SHA1 mismatch in $DLLOG - not starting the imaging"; exit 1
fi
MS=$(find "$DEST" -maxdepth 5 -type d -name "*.ms" -exec test -e "{}/table.dat" \; -print | head -1)
if [ -z "$MS" ]; then echo "$(date +%T) no measurement set (*.ms) found under $DEST"; exit 1; fi
echo "$(date +%T) download complete; measurement set: $MS"
echo "$(date +%T) disk: $(df -h ~ | tail -1)"
source ~/casa-venv/bin/activate
python scripts/vla_stokes_v.py "$MS" --name "$VNAME"
echo "$(date +%T) finished (exit $?). Results in results/vla/"
