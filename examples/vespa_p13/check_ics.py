#!/usr/bin/env python3
"""Compare a MUSIC generic-format file with the stored fingerprint of the reference run.
  check_ics.py ic.hdf5                  compare with fingerprint_l26.npz
  check_ics.py --write out.npz ic.hdf5  make a fingerprint
The fingerprint holds, for every displacement and velocity dataset, its shape, its rms and 4096 values at fixed pseudo-random positions."""
import sys, os, zlib
import numpy as np, h5py
N, TOL = 4096, 1e-5
FIELDS = ("dx", "dy", "dz", "vx", "vy", "vz")   # not rho: its array has uninitialised cells at levels 10-12, and Vespa does not read it
def fingerprint(path):
    out = {}
    with h5py.File(path, "r") as f:
        names = []
        f.visititems(lambda n, o: names.append(n) if isinstance(o, h5py.Dataset) and n.split("_")[-1] in FIELDS else None)
        for n in names:
            a = f[n][()].ravel(); m = a.size
            i = np.random.RandomState(zlib.crc32(n.encode()) & 0x7fffffff).randint(0, m, N)
            out[n + "|shape"] = np.array(f[n].shape); out[n + "|rms"] = np.sqrt(np.mean(a.astype("f8")**2)); out[n + "|val"] = a[i]
    return out
if sys.argv[1] == "--write":
    np.savez_compressed(sys.argv[2], **fingerprint(sys.argv[3])); sys.exit()
ref = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fingerprint_l26.npz")); new = fingerprint(sys.argv[1]); worst = 0.0; bad = []
if set(ref.files) != set(new): sys.exit("FAIL: the files hold different datasets: %s" % sorted(set(ref.files) ^ set(new))[:6])
for k in [k[:-4] for k in ref.files if k.endswith("|val")]:
    if tuple(ref[k + "|shape"]) != tuple(new[k + "|shape"]): bad.append((k, "shape")); continue
    r, v = ref[k + "|val"].astype("f8"), new[k + "|val"].astype("f8"); s = float(ref[k + "|rms"])
    e = float(np.sqrt(np.mean((v - r)**2)) / s) if s > 0 else float(np.abs(v).max())
    worst = max(worst, e); print("%-28s rms %.6e  difference/rms %.2e" % (k, new[k + "|rms"], e))
    if not e <= TOL: bad.append((k, e))
print("worst difference/rms %.2e (tolerance %.0e)" % (worst, TOL)); print("FAIL %s" % bad if bad else "PASS"); sys.exit(bool(bad))
