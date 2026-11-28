from pathlib import Path
from statistics import median

for mode in ("baseline", "fixed"):
    wall, cpu, rss, canonical = [], [], [], []
    for run in range(1, 6):
        prefix = Path(f"results/{mode}-bench-{run}")
        w,u,s,m = map(float, prefix.with_suffix(".resources").read_text().split())
        fields = dict(x.split("=") for x in prefix.with_suffix(".txt").read_text().split())
        assert fields["molecules"] == "4991" and fields["rejected"] == "8"
        wall.append(w); cpu.append(u+s); rss.append(m)
        canonical.append(float(fields["canonical_seconds"]))
    print(mode, "canonical_seconds", canonical, "median", median(canonical))
    print(mode, "wall_seconds", wall, "median", median(wall))
    print(mode, "cpu_seconds", cpu, "median", median(cpu))
    print(mode, "peak_rss_kib", rss, "median", median(rss))
