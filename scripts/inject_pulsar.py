"""Plant fake pulsars into a copy of a filterbank, then check whether the search found them.

This tests the whole pipeline end to end (dedispersion, FFT search, sifting) with signals
of known period, DM and strength, and measures how faint a pulsar the search can recover.

Two steps:

  1. make   copy a filterbank and add pulsars to it; writes <out>.fil and <out>.truth.json
       python scripts/inject_pulsar.py make ~/presto_work/Gm1260-0727_2048ch_256us_ge2000.fil \\
           ~/presto_work_inj/injected.fil

     By default it adds six pulsars with periods 1.7 ms - 1.2 s, DMs 300-2200 and an ideal
     S/N of 15 each (--snr). You can give your own with --pulsar P_s,DM,SNR[,duty] (repeat).

  2. search the copy like real data, in its own folders:
       python scripts/presto_search.py ~/presto_work_inj/injected.fil \\
           --work ~/presto_work_inj --out results/presto_inject --nfold 0

  3. check  compare the candidate list with what was planted
       python scripts/inject_pulsar.py check ~/presto_work_inj/injected.truth.json \\
           results/presto_inject/candidates_z0.txt

"S/N" here is the ideal matched-filter S/N of the folded pulse over the whole file,
summed over the channels in the file. Real searches lose some of that (DM and period
steps, red-noise removal, harmonic summing), so the recovered sigma is usually lower;
how much lower is part of what this test measures.

Pulse amplitudes are tiny compared with the noise (a fraction of one count per sample),
so they are added with random (dithered) rounding, which keeps their average exact.
"""
from __future__ import annotations

import argparse
import json
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pulsar_search.filterbank import read_header, open_data  # noqa: E402

KDM = 4.148808e3  # s MHz^2 / (pc cm^-3)

DEFAULT = [  # period (s), DM, duty cycle (FWHM / period)
    (0.0017123, 1780.0, 0.10),
    (0.0052931, 1750.0, 0.06),
    (0.0237700, 1800.0, 0.04),
    (0.1371000, 1700.0, 0.03),
    (1.2345000, 2200.0, 0.02),
    (0.0081100, 300.0, 0.05),
]


def make(src: str, dst: str, pulsars: list[dict], seed: int = 1, chunk: int = 8192) -> None:
    hdr, data = open_data(src)
    nsamp, nchan = data.shape
    dt = hdr["tsamp"]
    f = hdr["fch1"] + hdr["foff"] * np.arange(nchan)
    good = data[: min(nsamp, 65536)].std(0) > 0.5          # skip blanked channels
    sigma = float(np.median(data[: min(nsamp, 65536), good].std(0)))
    ngood = int(good.sum())
    for p in pulsars:
        s_phase = p["duty"] / (2 * math.sqrt(2 * math.log(2)))  # Gaussian sigma in phase
        # matched-filter S/N = A * sqrt(ngood * nsamp * s_phase * sqrt(pi)) / sigma
        p["amp"] = p["snr"] * sigma / math.sqrt(ngood * nsamp * s_phase * math.sqrt(math.pi))
        p["s_phase"] = s_phase
        p["delay"] = KDM * p["dm"] * (f ** -2 - f.max() ** -2)   # seconds, per channel
    print(f"{nsamp * dt / 60:.1f} min, {ngood}/{nchan} channels, noise {sigma:.1f} counts/sample")
    for p in pulsars:
        print(f"  P {p['period'] * 1e3:10.4f} ms  DM {p['dm']:7.1f}  duty {p['duty']:.2f}  "
              f"S/N {p['snr']:5.1f}  amplitude {p['amp']:.4f} counts")
    rng = np.random.default_rng(seed)
    with open(src, "rb") as fh:
        raw_hdr = fh.read(read_header(src)[1])
    tmp = dst + ".part"
    with open(tmp, "wb") as out:
        out.write(raw_hdr)
        for s in range(0, nsamp, chunk):
            n = min(chunk, nsamp - s)
            t = (s + np.arange(n))[:, None] * dt
            add = np.zeros((n, nchan), np.float32)
            for p in pulsars:
                ph = ((t - p["delay"][None, :]) / p["period"]) % 1.0
                ph = np.minimum(ph, 1.0 - ph)                    # distance to pulse centre
                add += (p["amp"] * np.exp(-0.5 * (ph / p["s_phase"]) ** 2)).astype(np.float32)
            add[:, ~good] = 0
            block = data[s:s + n].astype(np.float32) + add + rng.random((n, nchan), dtype=np.float32)
            out.write(np.clip(np.floor(block), 0, 255).astype(np.uint8).tobytes())
            if (s // chunk) % 40 == 0:
                print(f"    {100 * s / nsamp:5.1f}%", flush=True)
    os.replace(tmp, dst)
    truth = {"source": src, "pulsars": [{k: p[k] for k in ("period", "dm", "duty", "snr", "amp")}
                                        for p in pulsars]}
    with open(os.path.splitext(dst)[0] + ".truth.json", "w") as fh:
        json.dump(truth, fh, indent=1)
    print(f"wrote {dst} and {os.path.splitext(dst)[0]}.truth.json")


def check(truth_path: str, cand_path: str, ptol: float = 2e-4, dmtol: float = 0.15) -> int:
    truth = json.load(open(truth_path))["pulsars"]
    cands = []
    for line in open(cand_path):
        if line.startswith("#") or not line.strip():
            continue
        x = line.split()
        cands.append({"rank": int(x[0]), "sigma": float(x[1]), "p": float(x[2]) / 1e3, "dm": float(x[3])})
    found = 0
    print(f"{'period ms':>11} {'DM':>7} {'S/N in':>7}   result")
    for p in truth:
        best = None
        for c in cands:
            # same period, or a simple harmonic (the search may lock onto 2x or 1/2x)
            for ratio in (1, 2, 0.5, 3, 1 / 3, 4, 0.25):
                if abs(c["p"] / (p["period"] * ratio) - 1) < ptol and abs(c["dm"] - p["dm"]) < dmtol * p["dm"] + 5:
                    if best is None or c["sigma"] > best[0]["sigma"]:
                        best = (c, ratio)
        if best:
            found += 1
            c, r = best
            tag = "" if r == 1 else f" (harmonic x{r:g})"
            print(f"{p['period'] * 1e3:11.4f} {p['dm']:7.1f} {p['snr']:7.1f}   FOUND rank {c['rank']}, "
                  f"sigma {c['sigma']:.1f}, DM {c['dm']:.1f}{tag}")
        else:
            print(f"{p['period'] * 1e3:11.4f} {p['dm']:7.1f} {p['snr']:7.1f}   missed")
    print(f"recovered {found}/{len(truth)}")
    return 0 if found == len(truth) else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("make")
    m.add_argument("src")
    m.add_argument("dst")
    m.add_argument("--snr", type=float, default=15.0, help="S/N for the default pulsars")
    m.add_argument("--pulsar", action="append", default=[], metavar="P_s,DM,SNR[,duty]")
    m.add_argument("--seed", type=int, default=1)
    c = sub.add_parser("check")
    c.add_argument("truth")
    c.add_argument("candidates")
    c.add_argument("--ptol", type=float, default=2e-4, help="fractional period tolerance")
    c.add_argument("--dmtol", type=float, default=0.15, help="fractional DM tolerance")
    a = ap.parse_args()
    if a.cmd == "make":
        if a.pulsar:
            ps = []
            for spec in a.pulsar:
                v = [float(x) for x in spec.split(",")]
                ps.append({"period": v[0], "dm": v[1], "snr": v[2], "duty": v[3] if len(v) > 3 else 0.05})
        else:
            ps = [{"period": P, "dm": dm, "duty": d, "snr": a.snr} for P, dm, d in DEFAULT]
        os.makedirs(os.path.dirname(os.path.abspath(a.dst)), exist_ok=True)
        make(a.src, a.dst, ps, a.seed)
        return 0
    return check(a.truth, a.candidates, a.ptol, a.dmtol)


if __name__ == "__main__":
    sys.exit(main())
