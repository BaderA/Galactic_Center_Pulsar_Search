#!/usr/bin/env bash
# Query the Chandra Source Catalog (default release) for T2c's X-ray match and neighbours.
# Writes results/chandra_t2c/csc_*.tsv.  Run in WSL (needs network):  bash scripts/chandra_t2c_obslist.sh
set -euo pipefail
OUT=results/chandra_t2c; mkdir -p "$OUT"
URL=https://cda.cfa.harvard.edu/csccli/getProperties
q() { curl -sS -m 120 -G "$URL" --data-urlencode "outputFormat=tsv" --data-urlencode "coordFormat=decimal" --data-urlencode "query=$1" | grep -v '^#' > "$2"; echo "$2: $(($(wc -l <"$2")-1)) rows"; }
# sources within ~10" of T2c (radio 266.345917 -29.033583)
q "SELECT m.name,m.ra,m.dec,m.err_ellipse_r0,m.significance,m.hard_hm,m.hard_ms,m.flux_aper_b,m.flux_aper_h,m.powlaw_gamma,m.powlaw_gamma_lolim,m.powlaw_gamma_hilim,m.powlaw_nh,m.powlaw_nh_lolim,m.powlaw_nh_hilim,m.acis_num,m.acis_time,m.conf_flag FROM master_source m WHERE m.ra BETWEEN 266.3427 AND 266.3491 AND m.dec BETWEEN -29.0364 AND -29.0308" "$OUT/csc_sources.tsv"
# every observation in every detect stack containing the counterpart
q "SELECT DISTINCT b.obsid,b.obi,a.detect_stack_id FROM master_source m, master_stack_assoc a, stack_observation_assoc b WHERE m.name='2CXO J174523.0-290159' AND m.name=a.name AND b.detect_stack_id=a.detect_stack_id ORDER BY b.obsid" "$OUT/csc_stack_obs.tsv"
# per-observation catalogue photometry (counterpart + 4.5" neighbour)
q "SELECT m.name,o.obsid,o.obi,o.theta,o.livetime,o.gti_mjd_obs,o.src_cnts_aper_b,o.src_cnts_aper_h,o.flux_aper_h FROM master_source m, master_stack_assoc a, stack_source s, stack_observation_assoc b, observation_source o WHERE m.name IN ('2CXO J174523.0-290159','2CXO J174523.1-290204') AND m.name=a.name AND a.match_type='u' AND s.detect_stack_id=a.detect_stack_id AND s.region_id=a.region_id AND s.detect_stack_id=b.detect_stack_id AND s.region_id=b.region_id AND o.obsid=b.obsid AND o.obi=b.obi AND o.region_id=b.region_id ORDER BY m.name,o.obsid" "$OUT/csc_obs_photometry.tsv"
