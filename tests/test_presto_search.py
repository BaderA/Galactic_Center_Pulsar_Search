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
