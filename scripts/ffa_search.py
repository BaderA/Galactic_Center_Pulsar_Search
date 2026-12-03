"""Fast Folding Algorithm (FFA) search for slow pulsars (0.5-10 s), using riptide.

FFT searches lose slow pulsars: most of their power sits at the low frequencies that red-noise
removal suppresses, and narrow pulses spread over many harmonics. The FFA folds the data at
every trial period directly, which is close to optimal for long periods. The injection test
showed exactly this gap (a planted 1.23 s pulsar was missed by the FFT search).

Run INSIDE WSL with PRESTO active, AFTER presto_search.py has made the upper-band copy and the
RFI mask for the same file (it reuses them):
    pip install riptide-ffa            # once
    python scripts/ffa_search.py pulsar_data/parkes/Gm1260-0727_2048ch_256us.fil

Steps: prepsubband at coarse DM steps with 2 ms samples (plenty for P >= 0.5 s) -> riptide
ffa_search on each DM -> peaks above --smin -> grouped across DM -> candidate list in the same
format as presto_search (so inject_pulsar.py check works on it) -> prepfold of the best few.
Disk: one batch of 2 ms time series at a time (~0.6 GB for 80 min x 70 DMs).
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import presto_search as ps  # noqa: E402

TSAMP_TARGET_MS = 2.048  # 8 x 256 us


def search_dat(inf: str, pmin: float, pmax: float, rmed: float, smin: float, keep: int) -> list[dict]:
    """FFA-search one dedispersed series; return up to `keep` distinct peaks.

    Peaks are selected with riptide's find_peaks, which fits the S/N trend versus frequency
    and only keeps points well above it. A fixed S/N cut does not work here: slow gain drifts
    raise the S/N of every long-period, wide-pulse trial (the first full-data run returned
    peaks at every DM, all of them terrestrial)."""
    import numpy as np
    from riptide import TimeSeries, ffa_search
    ts = TimeSeries.from_presto_inf(inf)
    res = ffa_search(ts, period_min=pmin, period_max=pmax, bins_min=240, bins_max=260,
                     ducy_max=0.2, deredden=True, rmed_width=rmed)
    pg = res[-1] if isinstance(res, tuple) else res   # (ts, pgram) or (ts, plan, pgram)
    dm = float(os.path.basename(inf).split("_DM")[-1].rsplit(".inf", 1)[0])
    out = []
    try:
        from riptide import find_peaks
        found = find_peaks(pg, smin=smin)
        peaks = found[0] if isinstance(found, tuple) else found
        for pk in sorted(peaks, key=lambda x: -float(getattr(x, "snr")))[:keep]:
            out.append({"p": float(getattr(pk, "period")), "snr": float(getattr(pk, "snr")),
                        "w": int(getattr(pk, "width", 0)), "dm": dm})
        return out
    except (ImportError, AttributeError, TypeError) as e:   # older/newer riptide without these fields
        print(f"    (find_peaks unavailable: {e}; using a fixed S/N cut)", flush=True)
        out = []
    snrs = np.asarray(pg.snrs)
    snr, wbest, periods = snrs.max(axis=1), np.asarray(pg.widths)[snrs.argmax(axis=1)], np.asarray(pg.periods)
    T = ts.length if hasattr(ts, "length") else ts.nsamp * ts.tsamp
    freqs = []
    for i in np.argsort(snr)[::-1]:
        if snr[i] < smin or len(out) >= keep:
            break
        f = 1.0 / periods[i]
        if any(abs(f - g) < 2.0 / T for g in freqs):
            continue
        freqs.append(f)
        out.append({"p": float(periods[i]), "snr": float(snr[i]), "w": int(wbest[i]), "dm": dm})
    return out


def group(peaks: list[dict], T: float) -> list[dict]:
    """Merge the same period seen at several DMs; keep the best DM."""
    peaks = sorted(peaks, key=lambda x: -x["snr"])
    groups = []
    for pk in peaks:
        f = 1.0 / pk["p"]
        for g in groups:
            if abs(f - 1.0 / g["p"]) < 2.0 / T:
                g["hits"] += 1
                g["dms"].append(pk["dm"])
                break
        else:
            groups.append({**pk, "hits": 1, "dms": [pk["dm"]]})
    return groups


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fil")
    ap.add_argument("--fmin", type=float, default=2000.0)
    ap.add_argument("--nsub", type=int, default=128)
    ap.add_argument("--lodm", type=float, default=0.0)
    ap.add_argument("--hidm", type=float, default=3000.0)
    ap.add_argument("--pmin", type=float, default=0.5, help="shortest period, s")
    ap.add_argument("--pmax", type=float, default=10.0, help="longest period, s")
    ap.add_argument("--rmed", type=float, default=5.0, help="running-median (red noise) width, s")
    ap.add_argument("--smin", type=float, default=7.0)
    ap.add_argument("--workers", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--nfold", type=int, default=10)
    ap.add_argument("--no-zerodm", action="store_true",
                    help="don't subtract the all-channel mean (zero-DM filter) before searching")
    ap.add_argument("--work", default=os.path.expanduser("~/presto_work"))
    ap.add_argument("--out", default=os.path.join(ps.ROOT, "results", "presto"))
    args = ap.parse_args()
    # absolute paths: PRESTO runs with the working folder as its current directory
    args.work, args.out = os.path.abspath(os.path.expanduser(args.work)), os.path.abspath(args.out)

    try:
        import riptide  # noqa: F401
    except ImportError:
        sys.exit("riptide not installed. In the presto env run:  pip install riptide-ffa")
    for t in ("prepsubband", "prepfold"):
        ps.need(t)

    stem = os.path.splitext(os.path.basename(args.fil))[0]
    trimmed = os.path.join(args.work, f"{stem}_ge{int(args.fmin)}.fil")
    mask = os.path.join(args.work, f"{stem}_rfifind.mask")
    if not (os.path.exists(trimmed) and os.path.exists(mask)):
        sys.exit(f"run presto_search.py on {args.fil} first (needs {trimmed} and its mask)")
    hdr, hl = ps.read_header(trimmed)
    nsamp = (os.path.getsize(trimmed) - hl) // hdr["nchans"]
    flo = hdr["fch1"] + hdr["foff"] * (hdr["nchans"] - 1)
    ds = max(1, int(round(TSAMP_TARGET_MS / (hdr["tsamp"] * 1e3))))
    T = nsamp * hdr["tsamp"]
    # coarse plan: 2 ms effective samples, no further downsampling
    plan = ps.dm_plan(args.lodm, args.hidm, hdr["tsamp"] * 1e3 * ds, flo, hdr["fch1"], abs(hdr["foff"]),
                      args.nsub, hdr["nchans"], maxds=1, max_per_call=300)
    ntrial = sum(c["numdms"] for c in plan)
    log = ps.log
    log(f"FFA: {T / 60:.1f} min, {ds * hdr['tsamp'] * 1e3:.2f} ms samples, periods {args.pmin}-{args.pmax} s, "
        f"{ntrial} DMs in {len(plan)} batches, {args.workers} workers")

    state_path = os.path.join(args.work, "state_ffa.json")
    pk_path = os.path.join(args.work, "ffa_peaks.json")
    zdm = [] if args.no_zerodm else ["-zerodm"]
    key = [os.path.getmtime(trimmed), [ps.batch_id(c) for c in plan], args.pmin, args.pmax, args.rmed, args.smin,
           "peaks2", bool(zdm)]
    state = json.load(open(state_path)) if os.path.exists(state_path) else {}
    if state.get("key") != key:
        state = {"key": key, "done": []}
        json.dump([], open(pk_path, "w"))
    peaks = json.load(open(pk_path))
    t0 = time.time()
    for bi, c in enumerate(plan):
        bid = ps.batch_id(c)
        if bid in state["done"]:
            continue
        bdir = os.path.join(args.work, "batch_ffa")
        shutil.rmtree(bdir, ignore_errors=True)
        os.makedirs(bdir)
        log(f"[{bi + 1}/{len(plan)}] DM {c['lodm']:.2f} + {c['numdms']} x {c['step']:.2f}")
        ps.run(["prepsubband", "-nobary", *zdm, "-nsub", str(args.nsub), "-lodm", f"{c['lodm']:.2f}",
                "-dmstep", f"{c['step']:.2f}", "-numdms", str(c["numdms"]), "-downsamp", str(ds),
                "-numout", str((nsamp // ds) // 2 * 2), "-mask", mask, "-o", os.path.join(bdir, stem), trimmed],
               cwd=bdir)
        infs = sorted(glob.glob(os.path.join(bdir, "*.inf")))
        with ProcessPoolExecutor(args.workers) as pool:
            futs = [pool.submit(search_dat, f, args.pmin, args.pmax, args.rmed, args.smin, 5) for f in infs]
            for f in as_completed(futs):
                peaks.extend(f.result())
        shutil.rmtree(bdir, ignore_errors=True)
        json.dump(peaks, open(pk_path, "w"))
        state["done"].append(bid)
        json.dump(state, open(state_path, "w"))
        done = sum(x["numdms"] for x in plan if ps.batch_id(x) in state["done"])
        log(f"    {done}/{ntrial} DMs, {len(peaks)} peaks so far")

    cands = [g for g in group(peaks, T) if g["hits"] >= 2]   # real signals show up at neighbouring DMs
    os.makedirs(args.out, exist_ok=True)
    path = os.path.join(args.out, "candidates_ffa.txt")
    with open(path, "w") as fh:
        fh.write("# rank  snr  period_ms  DM  width_bins  -  nDMhits  note\n")
        for i, g in enumerate(cands):
            note = "DM~0: terrestrial" if g["dm"] < 2 else ""
            fh.write(f"{i + 1:4d} {g['snr']:7.2f} {g['p'] * 1e3:12.4f} {g['dm']:8.2f} {g['w']:3d} {0.0:8.2f} "
                     f"{g['hits']:4d}  {note}\n")
    log(f"FFA: {len(cands)} candidates -> {path}")

    for i, g in enumerate([g for g in cands if g["dm"] >= 2][: args.nfold]):
        outbase = os.path.join(args.out, f"ffa_{i + 1:02d}_P{g['p']:.4f}s_DM{g['dm']:.0f}")
        try:
            ps.run(["prepfold", "-noxwin", "-topo", *zdm, "-nsub", str(args.nsub), "-npart",
                    str(ps.npart_for(T, g["p"])), "-n", "128", "-p", f"{g['p']:.9f}", "-dm", f"{g['dm']:.2f}",
                    "-nopdsearch", "-mask", mask, "-o", outbase, trimmed], cwd=args.work)
            ps.save_png(outbase)
        except Exception as e:
            log(f"    fold failed: {str(e).splitlines()[0]}")
    log("done")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        ps.log("stopped; re-run the same command to continue")
        sys.exit(130)
