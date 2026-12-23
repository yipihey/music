"""compare_tables.py <new> <stored>: largest difference of each CLASS table, relative to the largest value of each column. Python standard library only."""
import glob, os, sys


def load(path):
    with open(path) as f:
        return [[float(x) for x in line.split()] for line in f if line.strip() and not line.lstrip().startswith("#")]


new, old = sys.argv[1:3]
worst = (0.0, "")
files = sorted(glob.glob(os.path.join(old, "p13_*.dat")))
if not files:
    sys.exit("no stored tables")
for f in files:
    name = os.path.basename(f)
    a, b = load(os.path.join(new, name)), load(f)
    if [len(r) for r in a] != [len(r) for r in b]:
        sys.exit(f"FAIL {name}: different table shape")
    for ca, cb in zip(zip(*a), zip(*b)):
        d = max(abs(x - y) for x, y in zip(ca, cb)) / (max(abs(y) for y in cb) or 1.0)
        if not d <= worst[0]:
            worst = (d, name)
ok = worst[0] < 1e-4
print(f"{len(files)} tables, worst difference/column maximum {worst[0]:.2e} {worst[1]}:", "PASS" if ok else "FAIL")
sys.exit(not ok)
