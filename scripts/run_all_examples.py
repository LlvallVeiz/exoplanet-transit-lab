"""Run every example and save the combined output to examples/outputs/.

    python3 scripts/run_all_examples.py

The saved demo_summary.txt is the verbatim stdout of the three example
scripts, so the numbers quoted in the README can be checked against it.
"""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ["hot_jupiter_demo.py", "super_earth_demo.py",
            "eclipsing_binary_demo.py"]


def main() -> int:
    chunks = []
    for name in EXAMPLES:
        result = subprocess.run(
            [sys.executable, str(ROOT / "examples" / name)],
            capture_output=True, text=True, check=True)
        chunks.append(f"$ python3 examples/{name}\n{result.stdout}")
    summary = "\n".join(chunks)
    out_path = ROOT / "examples" / "outputs" / "demo_summary.txt"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(summary)
    print(summary)
    print(f"saved to {out_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
