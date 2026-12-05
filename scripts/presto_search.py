"""PRESTO periodicity search of the reduced Parkes filterbank, with bounded disk use.

Run INSIDE WSL with the PRESTO conda env active:
    conda activate presto
    cd /mnt/c/Users/alisa/PychamProjects/Image_pulsar_search
    python scripts/presto_search.py pulsar_data/parkes/Gm1260-0727_2048ch_256us.fil

Steps (each one is skipped on a re-run if it already finished, so the script can be
stopped with Ctrl+C and restarted):
  1. trim     copy only the upper band (>= --fmin MHz) to the Linux disk (~/presto_work).
              Scattering and in-channel dispersion smearing at DM ~1800 are much
              smaller at high frequency, so the low band mostly adds noise.
  2. rfifind  make an RFI mask.
  3. search   DM trials in batches (prepsubband), then for every DM:
              realfft -> rednoise -> accelsearch. Each batch's time series and FFTs
              are deleted as soon as they are searched; only the small candidate
              files are kept. Disk use is ~1 batch of .dat/.fft files at a time.
  4. sift     combine candidates over DM, drop harmonics and single-DM junk.
  5. fold     prepfold the best candidates from the filterbank; save .pfd + .png.

Results go to results/presto/ in the project (on the Windows side). The big working
files stay on the Linux disk, which is much faster than /mnt/c for many small writes.

Useful options:
  --zmax 0          no acceleration search (fast first pass; default)
  --zmax 100        binary-pulsar acceleration search (much slower, use with a DM range)
  --lodm/--hidm     DM range (default 0-3000; the Galactic Center is ~1700-1800)
  --workers N       parallel accelsearch jobs (default: number of cores)
  --fold-known P DM fold a known period/DM (e.g. --fold-known 3.766 1778 for the magnetar)
  --dry-run         print the plan and commands without running anything
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402

from pulsar_search.filterbank import read_header, open_data  # noqa: E402

KDM_MS = 4.148808e6  # dispersion constant, ms MHz^2 / (pc cm^-3)


def log(msg: str) -> None:
    print(time.strftime("%H:%M:%S"), msg, flush=True)


# ----------------------------------------------------------------------------- planning
def channel_plan(fch1: float, foff: float, nchans: int, fmin: float, nsub: int) -> int:
    """Number of channels to keep (from fch1 downward) so that all are >= ~fmin and the
    count is a multiple of nsub (PRESTO needs nchan % nsub == 0). Rounds up, so the
    lowest kept channel can be slightly below fmin."""
    if foff >= 0:
        raise ValueError("expected descending frequency order (foff < 0)")
    k = sum(1 for i in range(nchans) if fch1 + foff * i >= fmin)
    k = min(nchans - nchans % nsub, int(math.ceil(k / nsub)) * nsub)
    if k <= 0:
        raise ValueError("no channels above fmin")
    return k


def dm_plan(lodm: float, hidm: float, dt_ms: float, flo: float, fhi: float, chbw: float,
            nsub: int, nchan: int, maxds: int = 16, max_per_call: int = 500,
            fsmear: float | None = None) -> list[dict]:
    """Dedispersion plan in the spirit of PRESTO's DDplan.py.

    - downsample (ds) once the in-channel smearing at the lowest frequency exceeds 2x the
      current sample time;
    - DM step: the dispersion delay across the band changes by one (downsampled) sample;
    - DMs per prepsubband call: limited so the subband smearing over half the call's DM
      range stays below one sample.
    Returns a list of calls: {lodm, step, numdms, ds}.
    """
    band = KDM_MS * (flo ** -2 - fhi ** -2)          # ms of delay across band per unit DM
    # In-channel smearing sets how far we can downsample. It is evaluated at `fsmear`
    # (default: band centre), not the bottom of the band: the top of the band smears far
    # less, and downsampling to the bottom-of-band smearing throws away exactly the
    # high-frequency resolution that fast pulsars at high DM need.
    fs = fsmear or 0.5 * (flo + fhi)
    chan = 2 * KDM_MS * chbw / fs ** 3                # ms of smearing in one channel per unit DM
    sub = 2 * KDM_MS * (chbw * nchan / nsub) / flo ** 3  # same for one subband
    calls, dm, ds = [], lodm, 1
    while dm < hidm - 1e-9:
        while ds < maxds and chan * dm >= 2 * dt_ms * ds:
            ds *= 2
        teff = dt_ms * ds
        step = max(0.01, math.floor(teff / band * 100) / 100)
        per = max(1, min(max_per_call, int(2 * (teff / sub) / step)))
        end = hidm if ds >= maxds else min(hidm, 2 * teff / chan)
        if end <= dm:
            end = min(hidm, dm + step)
        n_total = max(1, int(math.ceil((end - dm) / step - 1e-9)))
        while n_total > 0:
            n = min(per, n_total)
            calls.append({"lodm": round(dm, 2), "step": step, "numdms": n, "ds": ds})
            dm += n * step
            n_total -= n
    return calls


# ----------------------------------------------------------------------------- helpers
def run(cmd: list[str], cwd: str | None = None, dry: bool = False, quiet: bool = True) -> None:
    if dry:
        print("   $", " ".join(cmd))
        return
    r = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE if quiet else None,
                       stderr=subprocess.STDOUT if quiet else None, text=True)
    if r.returncode != 0:
        tail = (r.stdout or "")[-2000:]
        raise RuntimeError(f"command failed ({r.returncode}): {' '.join(cmd)}\n{tail}")


def need(tool: str) -> None:
    if shutil.which(tool) is None:
        sys.exit(f"'{tool}' not found. Activate PRESTO first:  conda activate presto")


def choose_n(n: int) -> int:
    """A highly factorable length >= n (PRESTO's choose_N if available)."""
    try:
        from presto import psr_utils
        return int(psr_utils.choose_N(n))
    except Exception:  # simple fallback: next 2^a * 3^b * 5^c * 7^d
        best = 1 << int(math.ceil(math.log2(n)))
        for a in range(0, 40):
            for b in range(0, 6):
                for c in range(0, 4):
                    for d in range(0, 3):
                        v = (1 << a) * 3 ** b * 5 ** c * 7 ** d
                        if n <= v < best:
                            best = v
        return best


def zap_channels(fch1: float, foff: float, keep: int, bands: list[tuple[float, float]]) -> list[int]:
    """Indices of kept channels whose centre lies inside any (lo, hi) MHz band."""
    return [i for i in range(keep) for lo, hi in bands if lo <= fch1 + foff * i <= hi]


def parse_bands(text: str) -> list[tuple[float, float]]:
    out = []
    for part in filter(None, text.split(",")):
        lo, hi = (float(x) for x in part.split("-"))
        out.append((min(lo, hi), max(lo, hi)))
    return out


def _set_int(raw_hdr: bytes, name: str, value: int) -> bytes:
    key = len(name).to_bytes(4, "little") + name.encode()
    i = raw_hdr.index(key) + len(key)
    return raw_hdr[:i] + int(value).to_bytes(4, "little") + raw_hdr[i + 4:]


def channel_scaling(data, keep: int, nblocks: int = 8, rows: int = 2048):
    """Robust per-channel median and sigma from blocks spread through the file (float data)."""
    n = data.shape[0]
    starts = np.linspace(0, max(n - rows, 0), nblocks).astype(int)
    sample = np.concatenate([np.asarray(data[s:s + rows, :keep], dtype=np.float32) for s in starts])
    p16, med, p84 = np.percentile(sample, [16, 50, 84], axis=0)
    sig = (p84 - p16) / 2
    return med.astype(np.float32), sig.astype(np.float32)


def trim_copy(src: str, dst: str, keep: int, chunk_rows: int = 1 << 16, zap: list[int] | None = None) -> None:
    """Copy the first `keep` channels (highest frequencies) of a SIGPROC file.
    Channels in `zap` are replaced by the mid level (128) so they carry no signal.
    32-bit float input (e.g. Breakthrough Listen 0001 products) is written as 8-bit, each channel
    scaled to 128 + 20 * (x - median) / sigma: raw float power differs by orders of magnitude
    across the band, and unscaled it lets a few bright channels dominate the dedispersed series."""
    hdr, data = open_data(src)
    with open(src, "rb") as fh:
        raw_hdr = fh.read(read_header(src)[1])
    raw_hdr = _set_int(raw_hdr, "nchans", keep)
    to8 = data.dtype != np.uint8
    if to8:
        med, sig = channel_scaling(data, keep)
        dead = ~(sig > 0)
        sig[dead] = 1.0
        raw_hdr = _set_int(raw_hdr, "nbits", 8)
        chunk_rows = min(chunk_rows, 8192)
        log(f"    32-bit -> 8-bit, per-channel scaling ({int(dead.sum())} dead channels set to 128)")
    tmp = dst + ".part"
    with open(tmp, "wb") as out:
        out.write(raw_hdr)
        n = data.shape[0]
        for s in range(0, n, chunk_rows):
            block = np.array(data[s:s + chunk_rows, :keep])
            if to8:
                block = np.clip(np.rint(128 + 20 * (block - med) / sig), 0, 255).astype(np.uint8)
                block[:, dead] = 128
            if zap:
                block[:, zap] = 128
            out.write(block.tobytes())
            if (s // chunk_rows) % 50 == 0:
                log(f"    trim {100 * s / n:5.1f}%")
    os.replace(tmp, dst)


# ----------------------------------------------------------------------------- per-DM search
def single_pulse_one(dat: str, args, cand_dir: str) -> int:
    """Single-pulse search of one dedispersed series (PRESTO's matched boxcar filters)."""
    base = dat[:-4]
    d = os.path.dirname(dat)
    try:
        run(["single_pulse_search.py", "-p", "-t", str(args.sp_thresh), "-m", str(args.sp_maxwidth),
             os.path.basename(dat)], cwd=d)
        sp = base + ".singlepulse"
        if os.path.exists(sp):
            shutil.move(sp, os.path.join(cand_dir, os.path.basename(sp)))
            return 1
        return 0
    finally:
        for ext in (".dat", ".inf"):
            if os.path.exists(base + ext):
                os.remove(base + ext)


def read_singlepulse(cand_dir: str):
    """All events from .singlepulse files: arrays of dm, sigma, time (s), downfact."""
    rows = []
    for f in glob.glob(os.path.join(cand_dir, "*.singlepulse")):
        for line in open(f):
            if line.startswith("#") or not line.strip():
                continue
            x = line.split()
            rows.append((float(x[0]), float(x[1]), float(x[2]), int(float(x[4]))))
    if not rows:
        return np.zeros((0, 4))
    return np.array(rows, dtype=float)


def group_pulses(ev, plan: list[dict], dt_ms: float, smin: float, window: float = 0.25,
                 lodm: float = 0.0, hidm: float = 3000.0, dm_gap: float = 40.0) -> list[dict]:
    """Group events that belong to the same burst: close in time AND contiguous in DM.

    Splitting by DM as well as time matters here: interference happens every few seconds, and a
    pulse at DM ~1800 must not be merged with low-DM interference that happens at the same moment.
    Each group gets the DM where it is brightest, peak sigma, width, number of DM trials, DM span
    and a label. A dispersed pulse from space peaks at one DM and fades on both sides; terrestrial
    bursts peak near DM 0 or reach down to it, and broadband interference spans most DMs."""
    if len(ev) == 0:
        return []
    ev = ev[ev[:, 1] >= smin]
    if len(ev) == 0:
        return []
    ev = ev[np.argsort(ev[:, 2])]
    splits = np.where(np.diff(ev[:, 2]) > window)[0] + 1
    ds_of = lambda dm: next((c["ds"] for c in plan if c["lodm"] <= dm + 1e-6 <=
                             c["lodm"] + c["numdms"] * c["step"] + 1e-6), 1)
    out = []
    for tg in np.split(ev, splits):
        tg = tg[np.argsort(tg[:, 0])]
        for g in np.split(tg, np.where(np.diff(tg[:, 0]) > dm_gap)[0] + 1):
            b = g[np.argmax(g[:, 1])]
            lo, hi, dm = g[:, 0].min(), g[:, 0].max(), b[0]
            span = hi - lo
            if span > 0.7 * (hidm - lodm):
                kind = "broadband interference"
            elif dm < 30 or lo < 0.3 * dm:
                kind = "terrestrial (reaches DM~0)"
            elif len(g) < 3:
                kind = "single DM trial only"
            elif span > 0 and min(dm - lo, hi - dm) < 0.1 * span:
                kind = "peak at edge of its DM range"
            else:
                kind = "candidate"
            out.append({"dm": dm, "sigma": b[1], "t": b[2], "width_ms": b[3] * dt_ms * ds_of(dm),
                        "n": len(g), "dm_lo": lo, "dm_hi": hi, "kind": kind})
    out.sort(key=lambda x: -x["sigma"])
    return out


def single_pulse_report(cand_dir: str, out_dir: str, plan, dt_ms: float, T: float, args) -> None:
    ev = read_singlepulse(cand_dir)
    groups = group_pulses(ev, plan, dt_ms, args.sp_report, lodm=args.lodm, hidm=args.hidm)
    path = os.path.join(out_dir, "single_pulse_events.txt")
    with open(path, "w") as fh:
        fh.write(f"# single-pulse search: {len(ev)} events >= {args.sp_thresh} sigma; "
                 f"{len(groups)} groups >= {args.sp_report} sigma\n")
        fh.write("# rank  sigma   time_s     DM   width_ms  nDM   DM_range        kind\n")
        def row(i, g):
            return (f"{i + 1:5d} {g['sigma']:6.2f} {g['t']:9.3f} {g['dm']:8.2f} {g['width_ms']:8.2f} "
                    f"{g['n']:5d}  {g['dm_lo']:7.1f}-{g['dm_hi']:<7.1f}  {g['kind']}\n")
        cands = [g for g in groups if g["kind"] == "candidate"]
        fh.write(f"## pulse-like groups ('candidate'): {len(cands)}, brightest 150\n")
        for i, g in enumerate(cands[:150]):
            fh.write(row(i, g))
        fh.write("## Galactic Center DM window 1500-2100, pulse-like, brightest 50\n")
        for i, g in enumerate([g for g in cands if 1500 <= g["dm"] <= 2100][:50]):
            fh.write(row(i, g))
        fh.write("## all groups, brightest 100\n")
        for i, g in enumerate(groups[:100]):
            fh.write(row(i, g))
    kinds = {}
    for g in groups:
        kinds[g["kind"]] = kinds.get(g["kind"], 0) + 1
    log(f"single pulses: {len(ev)} events, {len(groups)} groups >= {args.sp_report} sigma {kinds} -> {path}")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        e = ev[ev[:, 1] >= args.sp_thresh] if len(ev) else ev
        fig = plt.figure(figsize=(11, 7), dpi=110)
        ax = fig.add_axes([0.07, 0.08, 0.66, 0.6])
        if len(e):
            ax.scatter(e[:, 2], e[:, 0], s=(e[:, 1] - args.sp_thresh + 1) ** 2 * 2, facecolors="none",
                       edgecolors="#2a78d6", linewidths=0.6)
        cands = [g for g in groups if g["kind"] == "candidate"][:10]
        for g in cands:
            ax.annotate(f"{g['sigma']:.1f}", (g["t"], g["dm"]), color="#c23a5e", fontsize=7)
        ax.set(xlabel="time (s)", ylabel="DM (pc cm$^{-3}$)", xlim=(0, T), ylim=(args.lodm, args.hidm))
        a1 = fig.add_axes([0.07, 0.75, 0.2, 0.2])
        if len(e):
            a1.hist(e[:, 1], bins=40, color="#2a78d6", log=True)
        a1.set(xlabel="sigma", ylabel="events")
        a2 = fig.add_axes([0.33, 0.75, 0.2, 0.2])
        if len(e):
            a2.hist(e[:, 0], bins=60, color="#2a78d6")
        a2.set(xlabel="DM", ylabel="events")
        a3 = fig.add_axes([0.76, 0.08, 0.2, 0.6])
        if len(e):
            dms = np.unique(e[:, 0])
            best = [e[e[:, 0] == d, 1].max() for d in dms]
            a3.plot(best, dms, lw=0.6, color="#2a78d6")
        a3.set(xlabel="max sigma", ylim=(args.lodm, args.hidm))
        fig.suptitle(f"Single-pulse search, {T / 60:.0f} min: events >= {args.sp_thresh} sigma "
                     f"(red numbers: best 'candidate' groups)", fontsize=10)
        fig.savefig(os.path.join(out_dir, "single_pulse_summary.png"))
        plt.close(fig)
    except Exception as ex:  # plot is a convenience
        log(f"    (plot skipped: {ex})")


def search_one(dat: str, args, cand_dir: str) -> int:
    base = dat[:-4]
    d = os.path.dirname(dat)
    try:
        run(["realfft", os.path.basename(dat)], cwd=d)
        os.remove(dat)
        run(["rednoise", os.path.basename(base) + ".fft"], cwd=d)
        os.remove(base + ".fft")
        red = os.path.basename(base) + "_red"
        cmd = ["accelsearch", "-zmax", str(args.zmax), "-numharm", str(args.numharm),
               "-flo", str(args.flo), "-sigma", "2.0", "-ncpus", "1"]
        if args.wmax:
            cmd += ["-wmax", str(args.wmax)]
        run(cmd + [red + ".fft"], cwd=d)
        n = 0
        for f in glob.glob(os.path.join(d, red + "_ACCEL_*")) + [os.path.join(d, red + ".inf")]:
            shutil.move(f, os.path.join(cand_dir, os.path.basename(f)))
            n += 1
        return n
    finally:
        for ext in (".dat", ".fft", "_red.fft"):
            if os.path.exists(base + ext):
                os.remove(base + ext)


# ----------------------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("fil")
    ap.add_argument("--fmin", type=float, default=2000.0)
    ap.add_argument("--nsub", type=int, default=128)
    ap.add_argument("--zap", default="2400-2483",
                    help="MHz ranges to blank, e.g. '2400-2483,3500-3520' ('' = none). "
                         "Default: the 2.4 GHz Wi-Fi/microwave band")
    ap.add_argument("--lodm", type=float, default=0.0)
    ap.add_argument("--hidm", type=float, default=3000.0)
    ap.add_argument("--zmax", type=int, default=0)
    ap.add_argument("--wmax", type=int, default=0, help="jerk search (very slow); 0 = off")
    ap.add_argument("--numharm", type=int, default=16)
    ap.add_argument("--flo", type=float, default=0.1, help="lowest frequency searched (Hz)")
    ap.add_argument("--workers", type=int, default=os.cpu_count() or 4)
    ap.add_argument("--max-per-call", type=int, default=500)
    ap.add_argument("--nfold", type=int, default=30, help="fold at most this many candidates")
    ap.add_argument("--fold-sigma", type=float, default=6.0)
    ap.add_argument("--work", default=os.path.expanduser("~/presto_work"))
    ap.add_argument("--out", default=os.path.join(ROOT, "results", "presto"))
    ap.add_argument("--fold-known", nargs=2, type=float, metavar=("PERIOD_S", "DM"))
    ap.add_argument("--single-pulse", action="store_true",
                    help="search for individual bright pulses instead of periodic signals")
    ap.add_argument("--sp-thresh", type=float, default=6.0, help="single-pulse event threshold (sigma)")
    ap.add_argument("--sp-report", type=float, default=7.0, help="report bursts at least this bright")
    ap.add_argument("--sp-maxwidth", type=float, default=0.05,
                    help="widest pulse searched, s (scattered GC pulses can be tens of ms)")
    ap.add_argument("--watchlist", metavar="FILE",
                    help="re-fold candidates listed in FILE (lines: period_ms DM [label]) with a "
                         "full DM/period/p-dot search, then stop")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    # absolute paths: PRESTO runs with other folders as its current directory
    args.work, args.out = os.path.abspath(os.path.expanduser(args.work)), os.path.abspath(args.out)

    tag = "sp" if args.single_pulse else f"z{args.zmax}" + (f"w{args.wmax}" if args.wmax else "")
    os.makedirs(args.work, exist_ok=True)
    os.makedirs(args.out, exist_ok=True)
    stem = os.path.splitext(os.path.basename(args.fil))[0]
    trimmed = os.path.join(args.work, f"{stem}_ge{int(args.fmin)}.fil")
    mask = os.path.join(args.work, f"{stem}_rfifind.mask")
    cand_dir = os.path.join(args.work, f"cands_{tag}")
    state_path = os.path.join(args.work, f"state_{tag}.json")
    state = json.load(open(state_path)) if os.path.exists(state_path) else {"done": []}

    if not args.dry_run:
        for t in (("rfifind", "prepsubband", "single_pulse_search.py") if args.single_pulse else
                  ("rfifind", "prepsubband", "realfft", "rednoise", "accelsearch", "prepfold")):
            need(t)

    # 1. trim -----------------------------------------------------------------------
    hdr, hl = read_header(args.fil)
    keep = channel_plan(hdr["fch1"], hdr["foff"], hdr["nchans"], args.fmin, args.nsub)
    flo = hdr["fch1"] + hdr["foff"] * (keep - 1)
    bps = hdr.get("nbits", 8) / 8                          # bytes per sample (8-bit or 32-bit float)
    nsamp = int((os.path.getsize(args.fil) - hl) // (hdr["nchans"] * bps))
    log(f"input: {hdr['nchans']} ch, {hdr['tsamp'] * 1e6:.0f} us, {nsamp * hdr['tsamp'] / 60:.1f} min")
    log(f"keeping {keep} channels, {flo:.0f}-{hdr['fch1']:.0f} MHz "
        f"({keep * nsamp / 1e9:.1f} GB on the Linux disk)")
    zap = zap_channels(hdr["fch1"], hdr["foff"], keep, parse_bands(args.zap))
    if zap:
        log(f"blanking {len(zap)} channels in {args.zap} MHz")
    trim_key = [os.path.getmtime(args.fil), args.fmin, args.zap] + (["to8bit-v1"] if hdr.get("nbits", 8) != 8 else [])
    # The upper-band copy and mask are shared by every search mode (zmax 0, zmax 100, FFA),
    # so their bookkeeping lives in one shared file; each mode's own state just records
    # which copy its finished batches belong to.
    trim_state_path = os.path.join(args.work, f"{stem}_trim_state.json")
    trim_state = json.load(open(trim_state_path)) if os.path.exists(trim_state_path) else {}
    if not trim_state:                                     # files from older versions of this script
        for sp in glob.glob(os.path.join(args.work, "state_*.json")):
            k = json.load(open(sp)).get("trim_key")
            if k == trim_key:
                trim_state = {"key": k}
                break
    if args.dry_run:
        pass
    elif os.path.exists(trimmed) and trim_state.get("key") == trim_key:
        log("trim: already done")
    else:
        free = shutil.disk_usage(args.work).free + (os.path.getsize(trimmed) if os.path.exists(trimmed) else 0)
        if free < keep * nsamp * 1.3:
            sys.exit(f"not enough space in {args.work}: need ~{keep * nsamp * 1.3 / 1e9:.0f} GB")
        log("trim: copying upper band ...")
        trim_copy(args.fil, trimmed, keep, zap=zap)
        json.dump({"key": trim_key}, open(trim_state_path, "w"))
        if os.path.exists(mask):
            os.remove(mask)
    if not args.dry_run and state.get("trim_key") != trim_key:   # this mode's results are for older data
        state = {"done": [], "trim_key": trim_key}
        shutil.rmtree(cand_dir, ignore_errors=True)
        json.dump(state, open(state_path, "w"))

    # 2. rfifind ----------------------------------------------------------------------
    if args.dry_run or not os.path.exists(mask):
        log("rfifind ...")
        run(["rfifind", "-time", "2.0", "-o", os.path.join(args.work, stem), trimmed],
            cwd=args.work, dry=args.dry_run)
        if not args.dry_run:
            for f in glob.glob(os.path.join(args.work, stem + "_rfifind.*")):
                if f.endswith((".ps", ".mask", ".stats", ".inf")):
                    shutil.copy(f, args.out)
    else:
        log("rfifind: already done")

    # optional: fold a known source and stop -----------------------------------------
    if args.fold_known:
        p, dm = args.fold_known
        outbase = os.path.join(args.out, f"known_P{p:.4f}_DM{dm:.0f}")
        log(f"folding known P={p} s DM={dm} ...")
        # DM is known, so don't let prepfold wander to DM 0 (interference) or to a wild p-dot;
        # only the period is refined. Sub-integrations must be several periods long.
        T = nsamp * hdr["tsamp"]
        run(["prepfold", "-noxwin", "-topo", "-nsub", str(args.nsub), "-npart", str(npart_for(T, p)),
             "-n", "128", "-p", str(p), "-dm", str(dm), "-nodmsearch", "-nopdsearch",
             "-mask", mask, "-o", outbase, trimmed],
            cwd=args.work, dry=args.dry_run, quiet=False)
        if not args.dry_run:
            save_png(outbase)
        return 0

    if args.watchlist:
        T = nsamp * hdr["tsamp"]
        for line in open(args.watchlist):
            parts = line.split("#")[0].split()
            if len(parts) < 2:
                continue
            p_s, dm = float(parts[0]) / 1e3, float(parts[1])
            label = parts[2] if len(parts) > 2 else f"P{parts[0]}ms_DM{parts[1]}"
            outbase = os.path.join(args.out, f"watch_{label}")
            log(f"re-folding {label}: P = {p_s * 1e3:.6f} ms, DM {dm} ...")
            cmd = ["prepfold", "-noxwin", "-topo", "-nsub", str(args.nsub), "-npart", str(npart_for(T, p_s)),
                   "-p", f"{p_s:.12f}", "-dm", f"{dm}", "-mask", mask, "-o", outbase]
            if p_s > 0.5:
                cmd.insert(1, "-slow")
            run(cmd + [trimmed], cwd=args.work, dry=args.dry_run)
            if not args.dry_run:
                save_png(outbase)
                for bp in glob.glob(outbase + "*.bestprof"):
                    vals = {k.strip("# ").strip(): v.strip() for k, v in
                            (ln.split("=", 1) for ln in open(bp) if ln.startswith("#") and "=" in ln)}
                    log(f"    chi2 {vals.get('Reduced chi-sqr')}  DM {vals.get('Best DM')}  "
                        f"P {vals.get('P_topo (ms)')} ms  {vals.get('Prob(Noise)', '')}")
        return 0

    # 3. search --------------------------------------------------------------------------
    plan = dm_plan(args.lodm, args.hidm, hdr["tsamp"] * 1e3, flo, hdr["fch1"], abs(hdr["foff"]),
                   args.nsub, keep, max_per_call=args.max_per_call)
    plan_key = [batch_id(c) for c in plan]
    if state.get("plan_key") != plan_key:            # plan changed: old candidates don't belong
        state["done"], state["plan_key"] = [], plan_key
        shutil.rmtree(cand_dir, ignore_errors=True)
        if not args.dry_run:
            json.dump(state, open(state_path, "w"))
    ntrial = sum(c["numdms"] for c in plan)
    log(f"plan: {ntrial} DM trials in {len(plan)} batches "
        f"(DM {args.lodm:g}-{args.hidm:g}, zmax {args.zmax}, {args.workers} workers)")
    for c in plan:
        if c is plan[0] or c["ds"] != prev["ds"]:
            log(f"    from DM {c['lodm']:8.2f}: step {c['step']:.2f}, downsample x{c['ds']}")
        prev = c
    os.makedirs(cand_dir, exist_ok=True)
    t_start, n_done0 = time.time(), sum(c["numdms"] for c in plan if batch_id(c) in state["done"])
    for bi, c in enumerate(plan):
        bid = batch_id(c)
        if bid in state["done"]:
            continue
        bdir = os.path.join(args.work, "batch")
        shutil.rmtree(bdir, ignore_errors=True)
        os.makedirs(bdir)
        numout = choose_n(nsamp // c["ds"])
        log(f"[{bi + 1}/{len(plan)}] DM {c['lodm']:.2f} + {c['numdms']} x {c['step']:.2f} "
            f"(x{c['ds']}) dedispersing ...")
        run(["prepsubband", "-nobary", "-nsub", str(args.nsub), "-lodm", f"{c['lodm']:.2f}",
             "-dmstep", f"{c['step']:.2f}", "-numdms", str(c["numdms"]), "-downsamp", str(c["ds"]),
             "-numout", str(numout), "-mask", mask, "-o", os.path.join(bdir, stem), trimmed],
            cwd=bdir, dry=args.dry_run)
        if args.dry_run:
            print("   then for each .dat: realfft, rednoise, accelsearch "
                  f"-zmax {args.zmax} -numharm {args.numharm} -flo {args.flo}")
            continue
        dats = sorted(glob.glob(os.path.join(bdir, "*.dat")))
        with ThreadPoolExecutor(args.workers) as pool:
            worker = single_pulse_one if args.single_pulse else search_one
            futs = [pool.submit(worker, d, args, cand_dir) for d in dats]
            for f in as_completed(futs):
                f.result()
        shutil.rmtree(bdir, ignore_errors=True)
        state["done"].append(bid)
        json.dump(state, open(state_path, "w"))
        done = sum(x["numdms"] for x in plan if batch_id(x) in state["done"])
        rate = (done - n_done0) / max(time.time() - t_start, 1)
        log(f"    searched {done}/{ntrial} DMs; about {(ntrial - done) / max(rate, 1e-9) / 3600:.1f} h left")
    if args.dry_run:
        return 0
    if args.single_pulse:
        single_pulse_report(cand_dir, args.out, plan, hdr["tsamp"] * 1e3, nsamp * hdr["tsamp"], args)
        return 0

    # 4. sift ------------------------------------------------------------------------------
    cands = sift(cand_dir, plan, args)
    list_path = os.path.join(args.out, f"candidates_{tag}.txt")
    with open(list_path, "w") as fh:
        fh.write("# rank  sigma  period_ms  DM  numharm  z  nDMhits  file:cand\n")
        for i, c in enumerate(cands):
            fh.write(f"{i + 1:4d} {c.sigma:7.2f} {c.p * 1e3:12.5f} {c.DM:8.2f} {c.numharm:3d} "
                     f"{getattr(c, 'z', 0.0):8.2f} {len(c.hits):4d}  {os.path.basename(c.filename)}:{c.candnum}\n")
    log(f"sift: {len(cands)} candidates -> {list_path}")

    # 5. fold ------------------------------------------------------------------------------
    to_fold = [c for c in cands if c.sigma >= args.fold_sigma][: args.nfold]
    log(f"folding {len(to_fold)} candidates with sigma >= {args.fold_sigma} ...")

    def fold_one(i_c):
        i, c = i_c
        outbase = os.path.join(args.out, f"fold_{tag}_{i + 1:03d}_P{c.p * 1e3:.3f}ms_DM{c.DM:.1f}")
        if os.path.exists(outbase + ".png"):
            return
        cmd = ["prepfold", "-noxwin", "-topo", "-nsub", str(args.nsub),
               "-npart", str(npart_for(nsamp * hdr["tsamp"], c.p)),
               "-dm", f"{c.DM:.2f}", "-accelcand", str(c.candnum),
               "-accelfile", c.filename + ".cand", "-mask", mask, "-o", outbase]
        if c.p > 0.5:
            cmd.insert(1, "-slow")
        run(cmd + [trimmed], cwd=cand_dir)
        save_png(outbase)

    with ThreadPoolExecutor(args.workers) as pool:
        for f in as_completed([pool.submit(fold_one, ic) for ic in enumerate(to_fold)]):
            try:
                f.result()
            except Exception as e:  # one bad fold shouldn't stop the rest
                log(f"    fold failed: {str(e).splitlines()[0]}")
    log(f"done. Results in {args.out}")
    return 0


def npart_for(T: float, period: float) -> int:
    """Sub-integrations of at least ~4 pulse periods, between 8 and 64 of them."""
    return max(8, min(64, int(T / (4 * period))))


def batch_id(c: dict) -> str:
    return f"{c['lodm']:.2f}_{c['step']:.2f}_{c['numdms']}_{c['ds']}"


def sift(cand_dir: str, plan: list[dict], args):
    try:
        from presto import sifting
    except ImportError:
        import sifting  # older PRESTO
    sifting.sigma_threshold = 4.0
    sifting.c_pow_threshold = 100.0
    sifting.r_err = 1.1
    sifting.short_period = 0.0005
    sifting.long_period = 15.0
    sifting.harm_pow_cutoff = 8.0
    files = sorted(f for f in glob.glob(os.path.join(cand_dir, f"*_ACCEL_{args.zmax}"))
                   if not f.endswith((".cand", ".txtcand")))
    if not files:
        return []
    cands = sifting.read_candidates(files)
    if cands:
        cands = sifting.remove_duplicate_candidates(cands)
    if cands:
        dmstrs = sorted({f"{c['lodm'] + i * c['step']:.2f}" for c in plan for i in range(c["numdms"])},
                        key=float)
        cands = sifting.remove_DM_problems(cands, 2, dmstrs, 2.0)
    if cands:
        cands = sifting.remove_harmonics(cands)
    cands = list(cands or [])
    cands.sort(key=lambda c: c.sigma, reverse=True)
    for c in cands:  # point filename at the moved file
        c.filename = os.path.join(cand_dir, os.path.basename(c.filename))
    return cands


def save_png(outbase: str) -> None:
    """Quick-look PNG from a .pfd (profile, phase vs time, phase vs frequency)."""
    try:
        import numpy as np
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from presto import prepfold
        pfds = glob.glob(outbase + "*.pfd")
        if not pfds:
            return
        p = prepfold.pfd(pfds[0])
        p.dedisperse(p.bestdm)
        p.adjust_period()
        prof = p.sumprof
        chi2 = p.calc_redchi2()
        tvp = p.profs.sum(1)          # (npart, nbin)
        fvp = p.profs.sum(0)          # (nsub, nbin)
        # remove each row's baseline and scale by its spread, as prepfold's own plot does,
        # so slow level changes don't swamp the pulse
        tvp = (tvp - tvp.mean(1, keepdims=True)) / (tvp.std(1, keepdims=True) + 1e-12)
        fvp = (fvp - fvp.mean(1, keepdims=True)) / (fvp.std(1, keepdims=True) + 1e-12)
        fig, ax = plt.subplots(1, 3, figsize=(13, 4.2))
        x = np.arange(2 * prof.size) / prof.size
        ax[0].plot(x, np.tile(prof, 2), lw=1.5)
        ax[0].set(xlabel="phase", ylabel="summed profile", title=f"reduced chi2 = {chi2:.1f}")
        ax[1].imshow(np.tile(tvp, 2), aspect="auto", origin="lower", cmap="Greys", extent=[0, 2, 0, p.T / 60])
        ax[1].set(xlabel="phase", ylabel="time (min)", title="phase vs time")
        ax[2].imshow(np.tile(fvp, 2), aspect="auto", origin="lower", cmap="Greys",
                     extent=[0, 2, p.subfreqs.min(), p.subfreqs.max()])
        ax[2].set(xlabel="phase", ylabel="frequency (MHz)", title="phase vs frequency")
        fig.suptitle(f"{os.path.basename(outbase)}   P = {p.curr_p1 * 1e3:.4f} ms   DM = {p.bestdm:.1f}")
        fig.tight_layout()
        fig.savefig(outbase + ".png", dpi=110)
        plt.close(fig)
    except Exception as e:
        log(f"    (png skipped: {e})")


if __name__ == "__main__":
    try:
        sys.exit(main())
    except KeyboardInterrupt:
        log("stopped; re-run the same command to continue from the last finished batch")
        sys.exit(130)
