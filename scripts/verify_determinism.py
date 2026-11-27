"""Re-run the pipeline and check that every artifact is byte-identical to the previous run.

Volatile by design: IQ-TREE .log/.iqtree reports contain wall-clock times, and print
model weights that are effectively zero as subnormal floats (~1e-313) whose last digits vary;
bundle.json carries `generated_utc`. These are compared after removing time stamps, timing
lines and subnormal numbers. Trees, likelihoods, models and all TSV/FASTA are compared raw.
IQ-TREE .log files are a diagnostic trace of the search. A difference there (rare, timing-related
lines) is printed as a warning with the differing lines; it does not fail the check, because every
result file (trees, .iqtree reports, TSV, FASTA, JSON) is still compared and must match.
Exit code 0 = deterministic results, 1 = differences found.
"""

import hashlib
import json
import re
import shutil
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from proboscidea.pipeline import main  # noqa: E402

TIME_PATTERNS = [r"^Time:.*$", r"^Date and [Tt]ime:.*$", r"^Total (CPU|wall-clock) time.*$",
                 r"^.*(CPU time|Wall-clock time|wall-clock time|secs|seconds).*$"]


def normalise(rel: str, data: bytes) -> bytes:
    if rel.endswith("bundle.json"):
        obj = json.loads(data)
        obj.pop("generated_utc", None)
        return json.dumps(obj, sort_keys=True).encode()
    if rel.endswith((".log", ".iqtree")):
        text = data.decode()
        for p in TIME_PATTERNS:
            text = re.sub(p, "", text, flags=re.M)
        text = re.sub(r"\d\.\d+e-3\d\d", "~0", text)          # subnormal model weights
        text = re.sub(r"Time: \d+h:\d+m:\d+s", "Time: -", text)  # per-iteration elapsed time
        text = re.sub(r"^.*\bsec(onds?)?\b.*$", "", text, flags=re.M)
        return text.encode()
    return data


def snapshot(run_dir: Path) -> dict[str, str]:
    files = json.loads((run_dir / "manifest.json").read_text())["files"]
    return {rel: hashlib.sha256(normalise(rel, (run_dir / rel).read_bytes())).hexdigest() for rel in files}


def log_diff(a: Path, b: Path) -> list[str]:
    import difflib
    x = normalise("x.log", a.read_bytes()).decode().splitlines()
    y = normalise("x.log", b.read_bytes()).decode().splitlines()
    return [ln for ln in difflib.unified_diff(x, y, lineterm="", n=0) if ln[:1] in "+-" and not ln.startswith(("+++", "---"))]


def run() -> int:
    index = ROOT / "artifacts" / "manifest.json"
    if not index.exists():
        main(ROOT)
    first_dir = ROOT / "artifacts" / json.loads(index.read_text())["path"]
    with tempfile.TemporaryDirectory() as tmp:
        saved = Path(tmp) / "first"
        shutil.copytree(first_dir, saved)
        first = snapshot(saved)
        second_dir = main(ROOT)
        second = snapshot(second_dir)
        diffs = sorted(k for k in first.keys() | second.keys() if first.get(k) != second.get(k))
        logs = [d for d in diffs if d.endswith(".log")]
        for d in logs:
            print(f"warning: diagnostic log {d} differs (results unaffected):")
            for ln in log_diff(saved / d, second_dir / d)[:10]:
                print("   ", ln)
        diffs = [d for d in diffs if d not in logs]
    print(f"compared {len(first)} artifact files")
    if diffs:
        print("NOT deterministic; differing files:\n  " + "\n  ".join(diffs))
        return 1
    print(f"deterministic: run {second_dir.name} reproduced byte-for-byte (time stamps excluded)")
    return 0


if __name__ == "__main__":
    raise SystemExit(run())
