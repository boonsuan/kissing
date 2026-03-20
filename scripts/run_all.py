from __future__ import annotations

import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = [
    REPO_ROOT / "scripts" / "verify_configuration.py",
    REPO_ROOT / "scripts" / "verify_paper_claims.py",
]


def main() -> None:
    for script in SCRIPTS:
        print(f"\n=== Running {script.name} ===\n", flush=True)
        completed = subprocess.run([sys.executable, str(script)], cwd=REPO_ROOT)
        if completed.returncode != 0:
            raise SystemExit(completed.returncode)
    print("\nAll verification scripts completed successfully.")


if __name__ == "__main__":
    main()
