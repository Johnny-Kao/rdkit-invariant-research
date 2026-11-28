from pathlib import Path
import re
import subprocess
import sys

root = Path(sys.argv[1])
diff = Path(sys.argv[2]).read_text()
path = None
ranges = {}
for line in diff.splitlines():
    if line.startswith("+++ b/"):
        path = line[6:]
    elif line.startswith("@@"):
        match = re.search(r"\+(\d+)(?:,(\d+))? @@", line)
        if not match:
            raise RuntimeError(line)
        start = int(match[1])
        count = int(match[2]) if match[2] is not None else 1
        if count:
            ranges.setdefault(path, []).append(f"--lines={start}:{start+count-1}")
expected = {"Code/GraphMol/MolStandardize/" + p for p in
            ("Tautomer.cpp", "Tautomer.h", "tautomer_catch.cpp")}
if set(ranges) != expected:
    raise SystemExit(f"Unexpected files: {ranges.keys()}")
failed = False
for path, spans in ranges.items():
    result = subprocess.run(["clang-format", "--dry-run", "--Werror",
                             *spans, path], cwd=root)
    print(path, result.returncode, flush=True)
    failed |= result.returncode != 0
raise SystemExit(int(failed))
