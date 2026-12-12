"""Per-observation spectral extraction for T2c's X-ray counterpart (or the validation neighbour).
Run in the ciao env after chandra_download.sh:
    python scripts/chandra_t2c_extract.py                # T2c counterpart 2CXO J174523.0-290159
    python scripts/chandra_t2c_extract.py --target nbr   # neighbour 2CXO J174523.1-290204 (pipeline check)
Source: circle of the 90% PSF radius at 4 keV (psfsize_srcs), clipped to 1.0-2.0".
Background: annulus 4-15" minus 3" circles on every catalogue source in csc_sources.tsv.
Writes spectra to DATA/spec_<target>/ and a per-obs summary CSV to results/chandra_t2c/."""
import argparse, csv, glob, os, sys
import numpy as np
from pycrates import read_file
from ciao_contrib.runtool import dmcoords, specextract, psfsize_srcs, new_pfiles_environment

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(REPO, "results", "chandra_t2c")
NAMES = {"t2c": "2CXO J174523.0-290159", "nbr": "2CXO J174523.1-290204"}
PIX = 0.492  # arcsec per ACIS sky pixel

ap = argparse.ArgumentParser()
ap.add_argument("--target", default="t2c", choices=NAMES)
ap.add_argument("--data", default=os.environ.get("CHANDRA_DATA", "/mnt/c/Users/alisa/chandra"))
ap.add_argument("--only", nargs="*", type=int, help="restrict to these obsids")
a = ap.parse_args()

def load_sources():
    with open(os.path.join(RES, "csc_sources.tsv")) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return {r["name"].strip(): (float(r["ra"]), float(r["dec"])) for r in rows}

def one(pattern):
    m = sorted(glob.glob(pattern))
    return m[0] if m else None

srcs = load_sources()
tname = NAMES[a.target]
tra, tdec = srcs[tname]
others = [v for k, v in srcs.items() if k != tname]
with open(os.path.join(RES, "obsids.csv")) as f:
    obs = [int(r["obsid"]) for r in csv.DictReader(f) if r["keep"] == "1"]
if a.only:
    obs = [o for o in obs if o in a.only]
outdir = os.path.join(a.data, f"spec_{a.target}")
os.makedirs(outdir, exist_ok=True)
summary = []
import re
def pieces(d):
    """Per-OBI (evt, asol list, bpix, msk, tag). Skips archive-merged multi-OBI event files."""
    evts = sorted(glob.glob(f"{d}/primary/*evt2*"))
    per = [e for e in evts if re.search(r"_\d{3}N\d{3}_evt2", os.path.basename(e))]
    out = []
    for e in (per or evts):
        m = re.search(r"_(\d{3})N\d{3}_evt2", os.path.basename(e))
        tag = m.group(1) if m else ""
        def pick(pat):
            return sorted(f for f in glob.glob(pat) if not tag or f"_{tag}N" in os.path.basename(f))
        out.append((e, pick(f"{d}/primary/*asol*"), (pick(f"{d}/primary/*bpix*") or [None])[0],
                    (pick(f"{d}/secondary/*msk1*") or [None])[0], tag))
    return out

def cnt(evt, reg):
    return read_file(f"{evt}[sky=region({reg}),energy=2000:8000][cols time]").get_nrows()

def extract(o, evt, asol, bpix, msk, tag):
    oid = f"{o}_{tag}" if tag else str(o)
    if read_file(evt + "[#row=0:1]").get_key_value("OBSERVER") == "Merged":
        print(oid, "merged event file; skip", file=sys.stderr); return None
    miss = [n for n, v in (("asol", asol), ("bpix", bpix), ("msk1", msk)) if not v]
    if miss:
        print(oid, "missing", ",".join(miss), "- skip", file=sys.stderr); return None
    with new_pfiles_environment(ardlib=True):
        dmcoords(evt, asolfile="none", option="cel", celfmt="deg", ra=tra, dec=tdec)
        x, y, theta = float(dmcoords.x), float(dmcoords.y), float(dmcoords.theta)
        reg_pos = os.path.join(outdir, f"{oid}_pos.fits")
        poslist = os.path.join(outdir, f"{oid}_pos.txt")
        open(poslist, "w").write(f"#ra dec\n{tra} {tdec}\n")
        try:
            psfsize_srcs(evt, f"{poslist}[opt kernel=text/simple]", reg_pos, energy=4.0, ecf=0.9, clobber=True)
            r90 = float(read_file(reg_pos).get_column("R").values[0]) * PIX
        except Exception as e:
            print(oid, "psfsize_srcs failed, using empirical PSF size:", str(e).splitlines()[-1], file=sys.stderr)
            r90 = 1.0 + 0.1 * theta ** 2
        rsrc = float(np.clip(r90, 1.0, 2.0))
        excl = []
        for (ra, de) in others:
            dmcoords(evt, asolfile="none", option="cel", celfmt="deg", ra=ra, dec=de)
            excl.append(f"-circle({float(dmcoords.x):.2f},{float(dmcoords.y):.2f},{3/PIX:.2f})")
        sreg = os.path.join(outdir, f"{oid}_src.reg")
        breg = os.path.join(outdir, f"{oid}_bkg.reg")
        open(sreg, "w").write(f"circle({x:.2f},{y:.2f},{rsrc/PIX:.3f})\n")
        open(breg, "w").write(f"annulus({x:.2f},{y:.2f},{4/PIX:.2f},{15/PIX:.2f})" + "".join(excl) + "\n")
        root = os.path.join(outdir, oid)
        if not os.path.exists(root + ".pi"):
            try:
                specextract(infile=f"{evt}[sky=region({sreg})]", bkgfile=f"{evt}[sky=region({breg})]",
                            outroot=root, asp=",".join(asol), mskfile=msk, badpixfile=bpix,
                            weight=False, correctpsf=True, grouptype="NONE", binspec="NONE", clobber=True)
            except Exception as e:
                print(oid, "specextract failed:", str(e).splitlines()[-1], file=sys.stderr); return None
        ns, nb = cnt(evt, sreg), cnt(evt, breg)
        spi, bpi = read_file(root + ".pi"), read_file(root + "_bkg.pi")
        bscale = spi.get_key_value("BACKSCAL") / bpi.get_key_value("BACKSCAL")
        hdr = read_file(evt + "[#row=0:1]")
        row = dict(obsid=oid, tstart=hdr.get_key_value("TSTART"), mjd=hdr.get_key_value("MJD_OBS"),
                   livetime=spi.get_key_value("EXPOSURE"), theta=round(theta, 2), r_src=round(rsrc, 2),
                   src_2_8=ns, bkg_2_8=nb, backscal_ratio=bscale, net_2_8=ns - nb * bscale)
        print(oid, f"theta={theta:.2f}' r={rsrc:.2f}\" src={ns} bkg={nb} net={ns - nb*bscale:.1f}", flush=True)
        return row

for o in obs:
    for piece in pieces(os.path.join(a.data, str(o))):
        try:
            r = extract(o, *piece)
        except Exception as e:
            print(o, "failed:", repr(e)[:300], file=sys.stderr); r = None
        if r:
            summary.append(r)
if not summary:
    sys.exit("No observation had all files. Has chandra_download.sh printed DOWNLOAD DONE?")
out = os.path.join(RES, f"extract_summary_{a.target}.csv")
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0])); w.writeheader(); w.writerows(summary)
tot = sum(s["net_2_8"] for s in summary)
print(f"{len(summary)} obs, total net 2-8 keV counts {tot:.1f}, total exposure {sum(s['livetime'] for s in summary)/1e6:.2f} Ms -> {out}")
