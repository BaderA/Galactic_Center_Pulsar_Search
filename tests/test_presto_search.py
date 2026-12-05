import os, sys, subprocess, tempfile
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT); sys.path.insert(0, os.path.join(ROOT, "scripts"))
from pulsar_search.filterbank import write_header, open_data
import presto_search as ps

FCH1, FOFF, NCH = 4031.1875, -1.625, 2048

def make(path, n=4000):
    hl = write_header(path, source="T", ra="17:45:36.2", dec="-29:04:53.8", tstart_mjd=58563.7,
                      tsamp=256e-6, fch1=FCH1, foff=FOFF, nchans=NCH)
    d = (np.arange(n)[:, None] + np.arange(NCH)[None, :]) % 256
    with open(path, "ab") as fh: fh.write(d.astype(np.uint8).tobytes())
    return d

def test_channel_plan():
    k = ps.channel_plan(FCH1, FOFF, NCH, 2000, 128)
    assert k % 128 == 0 and FCH1 + FOFF * (k - 1) < 2000 + 128 * 1.625
    assert FCH1 + FOFF * (k - 128) >= 2000  # without rounding up we'd be above fmin

def test_trim():
    with tempfile.TemporaryDirectory() as t:
        src, dst = os.path.join(t, "a.fil"), os.path.join(t, "b.fil")
        d = make(src)
        ps.trim_copy(src, dst, 1280, chunk_rows=777)
        hdr, x = open_data(dst)
        assert hdr["nchans"] == 1280 and hdr["fch1"] == FCH1 and x.shape == (4000, 1280)
        assert np.array_equal(np.asarray(x), d[:, :1280].astype(np.uint8))

def test_dm_plan():
    k = 1280; flo = FCH1 + FOFF * (k - 1)
    plan = ps.dm_plan(0, 3000, 0.256, flo, FCH1, 1.625, 128, k)
    dms = [c["lodm"] + i * c["step"] for c in plan for i in range(c["numdms"])]
    assert dms[0] == 0 and dms[-1] >= 3000 - max(c["step"] for c in plan)
    assert all(b > a for a, b in zip(dms, dms[1:]))               # strictly increasing, no gaps/overlap
    gaps = np.diff(dms); steps = [c["step"] for c in plan for _ in range(c["numdms"])][:-1]
    assert np.allclose(gaps, steps, atol=0.011)
    ds = [c["ds"] for c in plan]; assert ds == sorted(ds) and max(ds) <= 16
    assert len(dms) < 6000

def test_dry_run():
    with tempfile.TemporaryDirectory() as t:
        src = os.path.join(t, "a.fil"); make(src)
        r = subprocess.run([sys.executable, os.path.join(ROOT, "scripts", "presto_search.py"), src,
                            "--dry-run", "--work", os.path.join(t, "w"), "--out", os.path.join(t, "o")],
                           capture_output=True, text=True)
        assert r.returncode == 0, r.stdout + r.stderr
        assert "prepsubband" in r.stdout and "rfifind" in r.stdout
        print(r.stdout[:1500])


def test_zap_bands():
    bands = ps.parse_bands("2400-2483,3500-3510")
    assert bands == [(2400.0, 2483.0), (3500.0, 3510.0)]
    z = ps.zap_channels(FCH1, FOFF, 1280, bands)
    f = [FCH1 + FOFF * i for i in z]
    assert z and all(2400 <= x <= 2483 or 3500 <= x <= 3510 for x in f)
    assert len([x for x in f if 2400 <= x <= 2483]) == 51
    assert ps.parse_bands("") == []


def test_trim_zap():
    with tempfile.TemporaryDirectory() as t:
        src, dst = os.path.join(t, "a.fil"), os.path.join(t, "b.fil")
        d = make(src)
        ps.trim_copy(src, dst, 1280, zap=[5, 6, 900])
        _, x = open_data(dst)
        x = np.asarray(x)
        assert (x[:, [5, 6, 900]] == 128).all()
        keep = [i for i in range(1280) if i not in (5, 6, 900)]
        assert np.array_equal(x[:, keep], d[:, keep].astype(np.uint8))


def test_injection_check(tmp_path):
    import json
    import inject_pulsar as ip
    truth = tmp_path / "t.truth.json"
    json.dump({"pulsars": [{"period": 0.0052931, "dm": 1750.0, "duty": .05, "snr": 15, "amp": .1},
                           {"period": 0.1371, "dm": 1700.0, "duty": .03, "snr": 15, "amp": .1},
                           {"period": 1.2345, "dm": 2200.0, "duty": .02, "snr": 15, "amp": .1}]},
              open(truth, "w"))
    cands = tmp_path / "c.txt"
    cands.write_text("# header\n"
                     "   1   12.0      5.29315  1745.0  8  0.0 30  f:1\n"      # found
                     "   2    9.0     68.55000  1690.0  4  0.0 20  f:2\n"      # 1/2 harmonic
                     "   3    8.0   1234.50000   300.0  2  0.0  5  f:3\n")     # wrong DM
    assert ip.check(str(truth), str(cands)) == 1


def test_flux_limit_behaviour():
    import flux_limit as fl
    base = dict(duty=0.05, tsys=30.0)
    fg = fl.smin_mjy(100, dm=500, tau1_s=0.0, **base)
    assert 0.01 < fg < 0.06                                   # tens of uJy, as in the sensitivity sketch
    assert fl.smin_mjy(100, dm=500, tau1_s=0.0, duty=0.05, tsys=60.0) > 1.9 * fg   # scales with Tsys
    assert fl.smin_mjy(5, dm=1800, tau1_s=1.3, **base) == float("inf")             # scattered away
    assert fl.smin_mjy(20, dm=1800, tau1_s=1.3, **base) > fl.smin_mjy(20, dm=1800, tau1_s=0.1, **base)


def test_ffa_grouping():
    import ffa_search as f
    pk = [{"p": 1.2345, "snr": 12, "w": 5, "dm": 2200}, {"p": 1.23451, "snr": 10, "w": 5, "dm": 2205},
          {"p": 3.0, "snr": 8, "w": 3, "dm": 100}]
    g = f.group(pk, 411.0)
    assert len(g) == 2 and g[0]["hits"] == 2 and g[0]["dm"] == 2200


def test_single_pulse_grouping(tmp_path):
    rng = np.random.default_rng(3)
    lines = []
    # a dispersed burst at t=100 s peaking at DM 1780, fading on both sides
    for dm in np.arange(1700, 1860, 2.45):
        lines.append((dm, 12 - abs(dm - 1780) / 12, 100.0 + (dm - 1780) * 1e-4, 8))
    # terrestrial burst at t=200 s, brightest at DM 0
    for dm in np.arange(0, 300, 5.0):
        lines.append((dm, 15 - dm / 30, 200.0, 4))
    # broadband junk at t=300 s at every DM
    for dm in np.arange(0, 3000, 10.0):
        lines.append((dm, 9.0, 300.0, 30))
    # isolated noise
    lines += [(rng.uniform(0, 3000), 7.2, t, 1) for t in (50.0, 400.0)]
    f = tmp_path / "x_DM0.00.singlepulse"
    f.write_text("# DM Sigma Time(s) Sample Downfact\n" +
                 "\n".join(f"{a:.2f} {b:.2f} {c:.6f} 0 {d}" for a, b, c, d in lines))
    ev = ps.read_singlepulse(str(tmp_path))
    plan = [{"lodm": 0.0, "step": 1.0, "numdms": 3000, "ds": 2}]
    g = ps.group_pulses(ev, plan, 0.256, 7.0)
    kinds = {round(x["t"]): x["kind"] for x in g}
    assert kinds[100] == "candidate" and kinds[200] == "terrestrial (reaches DM~0)"
    assert kinds[300] == "broadband interference"
    best = [x for x in g if round(x["t"]) == 100][0]
    assert abs(best["dm"] - 1780) < 3 and abs(best["width_ms"] - 8 * 0.256 * 2) < 1e-6


def test_single_pulse_split_by_dm(tmp_path):
    # a GC pulse at DM 1800 at the same moment as low-DM interference must stay separate
    lines = [(dm, 14 - dm / 40, 500.0, 4) for dm in np.arange(0, 400, 2.0)]
    lines += [(dm, 9 - abs(dm - 1800) / 20, 500.05, 30) for dm in np.arange(1760, 1842, 2.45)]
    f = tmp_path / "y_DM0.00.singlepulse"
    f.write_text("\n".join(f"{a:.2f} {b:.2f} {c:.6f} 0 {d}" for a, b, c, d in lines))
    g = ps.group_pulses(ps.read_singlepulse(str(tmp_path)), [{"lodm": 0.0, "step": 1.0, "numdms": 3000, "ds": 2}],
                        0.256, 7.0)
    gc = [x for x in g if x["dm"] > 1000]
    assert len(gc) == 1 and gc[0]["kind"] == "candidate" and abs(gc[0]["dm"] - 1800) < 3


def test_trim_float32_to_8bit():
    """32-bit float input (BL 0001 products) is scaled per channel to 8-bit: a channel whose power is
    1e6 x another's must end up with the same spread, and a pulse in a faint channel must survive."""
    with tempfile.TemporaryDirectory() as t:
        src, dst = os.path.join(t, "a.fil"), os.path.join(t, "b.fil")
        hl = write_header(src, source="T", ra="17:45:36.2", dec="-29:04:53.8", tstart_mjd=58563.7,
                          tsamp=256e-6, fch1=FCH1, foff=FOFF, nchans=NCH)
        raw = open(src, "rb").read()
        key = (5).to_bytes(4, "little") + b"nbits"
        i = raw.index(key) + len(key)
        open(src, "wb").write(raw[:i] + (32).to_bytes(4, "little") + raw[i + 4:])
        rng = np.random.default_rng(0)
        n = 6000
        level = np.logspace(0, 6, NCH).astype(np.float32)          # bandpass over 6 decades
        d = level * (1 + 0.01 * rng.standard_normal((n, NCH)).astype(np.float32))
        d[::100, 5] += level[5] * 0.05                              # 5-sigma spikes in the faintest channels
        d[:, 7] = 3.0                                               # a dead (constant) channel
        with open(src, "ab") as fh: fh.write(d.astype(np.float32).tobytes())
        ps.trim_copy(src, dst, 1280, chunk_rows=777)
        hdr, x = open_data(dst)
        x = np.asarray(x)
        assert hdr["nbits"] == 8 and hdr["nchans"] == 1280 and x.shape == (n, 1280) and x.dtype == np.uint8
        sd = x[:, 10:1280].astype(float).std(0)
        assert np.all(np.abs(sd / 20 - 1) < 0.1)                    # equal spread in every live channel
        assert abs(np.median(x[:, 100]) - 128) <= 1
        assert np.all(x[:, 7] == 128)
        assert x[::100, 5].mean() > 128 + 4 * 20                    # spikes kept
