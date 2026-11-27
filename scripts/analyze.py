"""Run the full analysis on the cached records and publish the bundle to the web app."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from proboscidea.pipeline import main  # noqa: E402

if __name__ == "__main__":
    out = main(ROOT, publish_to=ROOT / "app" / "public" / "data")
    print(f"run written to {out.relative_to(ROOT)}; bundle published to app/public/data")
