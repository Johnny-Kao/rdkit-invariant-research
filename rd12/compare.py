from pathlib import Path
import re

def read(mode):
    lines = Path(f"results/{mode}.txt").read_text().splitlines()
    skip = sorted(line for line in lines if line.startswith(("VALENCE ", "EMPTY ")))
    summary = next(line for line in lines if line.startswith("SUMMARY corpus "))
    coverage = next(line for line in lines if line.startswith("COVERAGE "))
    fields = dict(re.findall(r"(\w+)=([\d.]+)", summary))
    return skip, coverage, fields

before, bc, b = read("baseline")
after, ac, a = read("fixed")
print("baseline coverage:", bc, b)
print("fixed coverage:", ac, a)
if before != after or bc != ac or b["molecules"] != a["molecules"] or b["forms"] != a["forms"]:
    raise SystemExit("A/B coverage or exception set differs")
if int(a["scoreDiff"]) or int(a["canonicalDiff"]):
    raise SystemExit("Residual scorer or canonicalization differences require investigation")
print("Comparable A/B populations; no residual differences")
