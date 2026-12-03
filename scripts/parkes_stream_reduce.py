"""Stream-download Parkes search-mode files one at a time, shrink each, delete the original.

Target: P991 pointing "Gm1260-0727", 1.4' from T2b (UWL 0.70-4.03 GHz, Medusa, 2019-03-21,
82 files x ~12.3 GB, each ~59 s of the full band, 53,248 channels, 64 us, 2-bit).

For every file, in order:
  1. get a fresh download link from the CSIRO Data Access Portal (links expire after 48 h),
  2. download it (resumable), check the size,
  3. reduce it: per-channel normalisation (bandpass from the first ~0.5 s of the file),
     average 53,248 -> 2048 channels and 64 -> 256 us, scale to 8 bits,
  4. append it to one SIGPROC filterbank file (what PRESTO reads), padding any time gap,
  5. delete the original, record progress in state.json.
Downloads run ahead of the reduction: --parallel N downloads N files at once (raw files on disk
at most ~N+1, i.e. ~12.3 GB each); reduction stays in file order. Rerunning continues where it
stopped, and half-downloaded files resume rather than restart.

Usage (project root; needs internet; numpy only):
    python scripts/parkes_stream_reduce.py --max-files 10      # the small test (~10 min of data)
    python scripts/parkes_stream_reduce.py --parallel 3        # everything (82 files, ~38 GB out)
    python scripts/parkes_stream_reduce.py --inspect           # download file 0, report layout, keep it
Output: pulsar_data/parkes/Gm1260-0727_2048ch_256us.fil (+ state.json, reduce_log.csv)
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import json
import math
import os
import shutil
import sys
import threading
import time
import urllib.parse
import urllib.request

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from pulsar_search.filterbank import write_header  # noqa: E402
from pulsar_search.psrfits import SearchFile, decode_block, detect_layout  # noqa: E402

SEARCH_API = "https://data.csiro.au/dap/ws/v2/domains/pulsarObservations/search"
STOP = threading.Event()   # set on Ctrl+C so download threads finish their current chunk and exit


class Stopped(Exception):
    pass
TARGET = dict(source="Gm1260-0727", prefix="uwl_190321_163642_", backend="Medusa",
              ra="17:45:36.223", dec="-29:04:53.840")


def http_json(url: str):
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "Galactic_Center_Pulsar_Search"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode())


def list_files() -> list[dict]:
    """All files of the target observation with fresh presigned links, sorted by chunk number."""
    q = dict(observationMode="Search", coneRaHms=TARGET["ra"], coneDecDms=TARGET["dec"],
             coneRadius=str(TARGET.get("radius", "1")),
             rpp="100", so="ASC")
    files, page = [], 1
    while page < 30:
        j = http_json(SEARCH_API + "?" + urllib.parse.urlencode({**q, "p": str(page)}))
        rows = j.get("files", [])
        files += [r for r in rows if r.get("filename", "").startswith(TARGET["prefix"])
                  and r.get("backend") == TARGET["backend"]]
        if len(rows) < 100:
            break
        page += 1
    seen, out = set(), []
    for r in files:
        if r["filename"] not in seen:
            seen.add(r["filename"])
            out.append(r)
    out.sort(key=lambda r: int(r["filename"].rsplit("_", 1)[1].split(".")[0]))
    return out


def download(entry: dict, dest: str, log=print) -> str:
    size = int(entry["fileSize"])
    if os.path.exists(dest) and os.path.getsize(dest) == size:
        return dest
    url = entry["presignedLink"]["href"]
    for attempt in range(6):
        have = os.path.getsize(dest) if os.path.exists(dest) else 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                if have and getattr(r, "status", 206) != 206:
                    have = 0                                   # server ignored Range: start over
                fh = open(dest, "ab" if have else "wb")
                t0, done, last = time.time(), have, -1
                with fh:
                    while True:
                        if STOP.is_set():
                            raise Stopped(entry["filename"])
                        chunk = r.read(4 << 20)
                        if not chunk:
                            break
                        fh.write(chunk)
                        done += len(chunk)
                        pct = int(100 * done / size)
                        if pct // 10 != last:
                            last = pct // 10
                            rate = (done - have) / max(time.time() - t0, 1e-3) / 1e6
                            log(f"    {entry['filename']}: {pct:3d}%  ({rate:.0f} MB/s)")
            if os.path.getsize(dest) == size:
                return dest
        except Stopped:
            raise
        except Exception as e:  # noqa: BLE001
            if STOP.is_set():
                raise Stopped(entry["filename"])
            log(f"    download error ({e}); retrying in {10 * (attempt + 1)} s")
            STOP.wait(10 * (attempt + 1))
    raise RuntimeError(f"could not download {entry['filename']}")


def reduce_file(path: str, out_fil: str, state: dict, nchan_out: int, tdec: int, layout: str | None,
                log=print) -> dict:
    """Reduce one PSRFITS file and append it to out_fil. Returns per-file diagnostics."""
    sf = SearchFile(path)
    try:
        nchan, nsblk, nbits = sf.nchan, sf.nsblk, sf.nbits
        if nchan % nchan_out:
            raise ValueError(f"{nchan} channels not divisible by {nchan_out}")
        grp = nchan // nchan_out
        freqs = sf.freqs(0)
        chan_bw = float(freqs[1] - freqs[0]) if nchan > 1 else float(sf.subint.get("CHAN_BW", 1))
        if layout is None:
            layout, scores = detect_layout(sf, chan_bw)
            log(f"    layout check (sub-band pattern strength): {scores} -> using {layout}")
            if max(scores.values()) < 1.5 * min(scores.values()) + 1e-9:
                log("    WARNING: layout check is ambiguous; using the PSRFITS-standard layout A")
                layout = "A"
        wts = sf.weights(0)
        good = wts > 0
        # bandpass statistics from the first row (~0.5 s) of this file, accumulated in small
        # blocks so memory stays low even with 53,248 channels
        s1 = np.zeros(nchan, np.float64)
        s2 = np.zeros(nchan, np.float64)
        ncal = 0
        d0 = sf.data_bytes(0)
        cstep = 1024 - (1024 % max(1, 8 // nbits))
        for t0 in range(0, nsblk, cstep):
            nt = min(cstep, nsblk - t0)
            nt -= nt % max(1, 8 // nbits)
            if nt <= 0:
                continue
            xb = decode_block(d0, nbits, nchan, t0, nt, layout).astype(np.float32)
            s1 += xb.sum(0)
            s2 += (xb.astype(np.float64) ** 2).sum(0)
            ncal += nt
        mu = (s1 / ncal).astype(np.float32)
        sd = np.sqrt(np.maximum(s2 / ncal - (s1 / ncal) ** 2, 0)).astype(np.float32)
        good &= sd > 0
        sd[~good] = 1.0
        inv = np.where(good, 1.0 / sd, 0.0).astype(np.float32)
        cnt = good.reshape(nchan_out, grp).sum(1).astype(np.float32)
        cnt_safe = np.maximum(cnt, 1.0)
        out_sigma = 1.0 / np.sqrt(cnt_safe * tdec)            # std of the averaged, normalised data
        scale = (20.0 / out_sigma).astype(np.float32)          # 1 sigma = 20 counts around 128
        desc = freqs[0] < freqs[-1]                             # SIGPROC wants descending frequency
        fout = freqs.reshape(nchan_out, grp).mean(1)
        if desc:
            fout = fout[::-1]
        tsamp = sf.tbin * tdec
        # time placement
        t_start = sf.start_mjd()
        if state.get("tstart_mjd") is None:
            state.update(tstart_mjd=t_start, tsamp=tsamp, nchan=nchan_out, fch1=float(fout[0]),
                         foff=float(fout[1] - fout[0]), layout=layout, nsamp=0)
            state["header_len"] = write_header(out_fil, source=TARGET["source"], ra=TARGET["ra"],
                                               dec=TARGET["dec"], tstart_mjd=t_start, tsamp=tsamp,
                                               fch1=float(fout[0]), foff=float(fout[1] - fout[0]),
                                               nchans=nchan_out, rawfile=os.path.basename(path))
        expect = int(round((t_start - state["tstart_mjd"]) * 86400.0 / state["tsamp"]))
        gap = expect - state["nsamp"]
        stats = dict(file=os.path.basename(path), layout=layout, gap_samples=gap, rows=sf.nrows,
                     good_chan_frac=float(good.mean()))
        with open(out_fil, "ab") as fo:
            if gap > 0:
                fo.write(np.full((gap, nchan_out), 128, np.uint8).tobytes())
                state["nsamp"] += gap
            skip = -gap if gap < 0 else 0                     # overlap: drop leading samples
            clipped = total = 0
            step = 1024 - (1024 % tdec)
            for r in range(sf.nrows):
                data = sf.data_bytes(r)
                for t0 in range(0, nsblk, step):
                    nt = min(step, nsblk - t0)
                    nt -= nt % tdec
                    if nt <= 0:
                        continue
                    x = decode_block(data, nbits, nchan, t0, nt, layout).astype(np.float32)
                    x -= mu
                    x *= inv
                    y = x.reshape(nt // tdec, tdec, nchan_out, grp).sum(axis=(1, 3)) / (cnt_safe * tdec)
                    if desc:
                        y = y[:, ::-1]
                    q = 128.0 + y * (scale[::-1] if desc else scale)
                    clipped += int(((q < 0) | (q > 255)).sum())
                    total += q.size
                    qb = np.clip(np.rint(q), 0, 255).astype(np.uint8)
                    if skip:
                        k = min(skip, qb.shape[0])
                        qb, skip = qb[k:], skip - k
                    fo.write(qb.tobytes())
                    state["nsamp"] += qb.shape[0]
        stats.update(clipped_frac=clipped / max(total, 1), nsamp_total=state["nsamp"])
        return stats
    finally:
        sf.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out-dir", default=os.path.join(ROOT, "pulsar_data", "parkes"))
    ap.add_argument("--max-files", type=int, default=None, help="stop after this many files in total")
    ap.add_argument("--nchan-out", type=int, default=2048)
    ap.add_argument("--tdec", type=int, default=4, help="time averaging factor (64 us x 4 = 256 us)")
    ap.add_argument("--layout", choices=["A", "B"], default=None, help="override the automatic check")
    ap.add_argument("--keep-raw", action="store_true", help="do not delete the original files")
    ap.add_argument("--parallel", type=int, default=1,
                    help="files downloaded at the same time (2-4 helps if the server limits speed per connection)")
    ap.add_argument("--inspect", action="store_true", help="download file 0 and report, nothing else")
    g = ap.add_argument_group("another observation (see scripts/parkes_find_obs.py)")
    g.add_argument("--prefix", help="file-name prefix of the observation, e.g. uwl_200713_101010_")
    g.add_argument("--backend", help="backend name as listed (default: Medusa)")
    g.add_argument("--source", help="name for the output file (default: from the prefix)")
    g.add_argument("--ra", help="pointing RA hh:mm:ss (default: T2b, searched within 7')")
    g.add_argument("--dec", help="pointing Dec dd:mm:ss")
    g.add_argument("--files", help="only these chunk numbers, e.g. 0-9 or 0,5,10-12")
    args = ap.parse_args()
    if args.prefix:
        TARGET.update(prefix=args.prefix, backend=args.backend or TARGET["backend"],
                      source=args.source or args.prefix.strip("_"),
                      ra=args.ra or "17:45:34.19", dec=args.dec or "-29:03:36.8",
                      radius="1" if args.ra else "7")
        if args.out_dir == os.path.join(ROOT, "pulsar_data", "parkes"):
            args.out_dir = os.path.join(ROOT, "pulsar_data", "parkes_" + TARGET["source"])

    os.makedirs(args.out_dir, exist_ok=True)
    raw_dir = os.path.join(args.out_dir, "raw_tmp")
    os.makedirs(raw_dir, exist_ok=True)
    state_path = os.path.join(args.out_dir, "state.json")
    out_fil = os.path.join(args.out_dir, f"{TARGET['source']}_{args.nchan_out}ch_{int(64 * args.tdec)}us.fil")
    state = json.load(open(state_path)) if os.path.exists(state_path) else {"done": []}
    log_path = os.path.join(args.out_dir, "reduce_log.csv")

    def log(msg):
        print(time.strftime("%H:%M:%S"), msg, flush=True)

    log("asking CSIRO for the file list ...")
    files = list_files()
    log(f"found {len(files)} files for {TARGET['source']} "
        f"({sum(int(f['fileSize']) for f in files) / 1e12:.2f} TB)")
    if not files:
        sys.exit("no files found - check the search service")

    if args.inspect:
        e = files[0]
        p = download(e, os.path.join(raw_dir, e["filename"]), log)
        sf = SearchFile(p)
        fr = sf.freqs(0)
        lay, scores = detect_layout(sf, float(fr[1] - fr[0]))
        log(f"nchan={sf.nchan} nsblk={sf.nsblk} nbits={sf.nbits} tbin={sf.tbin} rows={sf.nrows} "
            f"freq {fr.min():.1f}-{fr.max():.1f} MHz, good channels {(sf.weights(0) > 0).mean():.2%}")
        log(f"layout scores {scores} -> {lay}")
        sf.close()
        return

    if args.files:
        want = set()
        for part in args.files.split(","):
            a, _, b = part.partition("-")
            want.update(range(int(a), int(b or a) + 1))
        files = [f for f in files if int(f["filename"].rsplit("_", 1)[1].split(".")[0]) in want]
        log(f"keeping {len(files)} selected files")
    todo = [f for f in files if f["filename"] not in state["done"]]
    if args.max_files is not None:
        todo = todo[:max(0, args.max_files - len(state["done"]))]
    if not todo:
        log("nothing to do")
        return
    layout = args.layout or state.get("layout")

    # Downloads run in a pool of --parallel workers, up to --parallel files ahead of the file
    # being reduced; reduction stays strictly in file order (the output is one time series).
    pool = cf.ThreadPoolExecutor(max_workers=args.parallel)
    futures: dict[int, cf.Future] = {}

    def raw_path(i):
        return os.path.join(raw_dir, todo[i]["filename"])

    def submit(i):
        if i >= len(todo) or i in futures:
            return
        active = sum(1 for f in futures.values() if not f.done())
        size = int(todo[i]["fileSize"])
        # room for this file + every download still growing + output for it + margin
        if shutil.disk_usage(args.out_dir).free < (active + 1) * size + 2e9 + 10e9:
            return
        futures[i] = pool.submit(download, todo[i], raw_path(i), log)

    t_all = time.time()
    try:
        for i in range(min(args.parallel, len(todo))):
            submit(i)
        for i, entry in enumerate(todo):
            if i not in futures:
                submit(i)
                if i not in futures:
                    sys.exit("not enough free disk space for the next download")
            fut = futures.pop(i)
            while True:                          # short waits so Ctrl+C is noticed on Windows
                try:
                    path = fut.result(timeout=1.0)
                    break
                except cf.TimeoutError:
                    continue
            for j in range(i + 1, i + 1 + args.parallel):
                submit(j)
            # if a previous run stopped half-way through a file, trim its partial output
            if state.get("header_len") and os.path.exists(out_fil):
                want = state["header_len"] + state["nsamp"] * state["nchan"]
                if os.path.getsize(out_fil) > want:
                    with open(out_fil, "r+b") as fh:
                        fh.truncate(want)
                    log("    trimmed partial output from an interrupted run")
            log(f"[{len(state['done']) + 1}/{len(files)}] reducing {entry['filename']} ...")
            t0 = time.time()
            st = reduce_file(path, out_fil, state, args.nchan_out, args.tdec, layout, log)
            layout = state["layout"]
            state["done"].append(entry["filename"])
            json.dump(state, open(state_path, "w"), indent=1)
            new = not os.path.exists(log_path)
            with open(log_path, "a", newline="") as fh:
                w = csv.DictWriter(fh, fieldnames=list(st.keys()) + ["seconds"])
                if new:
                    w.writeheader()
                w.writerow({**st, "seconds": round(time.time() - t0, 1)})
            if not args.keep_raw:
                os.remove(path)
            elapsed = time.time() - t_all
            left = (len(todo) - i - 1) * elapsed / (i + 1)
            log(f"    done in {time.time() - t0:.0f} s; output now {state['nsamp'] * state['tsamp'] / 60:.1f} min "
                f"({os.path.getsize(out_fil) / 1e9:.1f} GB); clipped {st['clipped_frac']:.2%}; "
                f"gap {st['gap_samples']}; about {left / 3600:.1f} h left for this run")
    except KeyboardInterrupt:
        log("Ctrl+C: stopping downloads (partial files are kept and will resume next run) ...")
        STOP.set()
        for f in futures.values():
            f.cancel()
        pool.shutdown(wait=True, cancel_futures=True)
        log("stopped. Rerun the same command to continue.")
        sys.exit(130)
    finally:
        STOP.set()
        for f in futures.values():
            f.cancel()
        pool.shutdown(wait=False, cancel_futures=True)
    log(f"finished {len(todo)} files in {(time.time() - t_all) / 60:.0f} min -> {out_fil}")


if __name__ == "__main__":
    main()
