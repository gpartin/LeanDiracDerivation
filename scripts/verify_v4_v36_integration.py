"""Strict verifier for the V4 research branch rebased on V3.6."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def run(*command: str) -> None:
    print("+", " ".join(command), flush=True)
    subprocess.run(command, cwd=ROOT, check=True)


def main() -> int:
    status_path = ROOT / "project" / "v4_localized_electron_status.json"
    status = json.loads(status_path.read_text(encoding="utf-8"))
    gates = status["gates"]
    if gates["V4-001"] != "PASS_V36_B1_EXACT_LEAN":
        raise SystemExit("V4-001 is not locked to the V3.6 B=1 theorem")
    for gate in ("V4-002", "V4-003", "V4-006", "V4-010"):
        if "PASS" in gates[gate]:
            raise SystemExit(f"stale action-dependent pass remains: {gate}")

    tracked_text = "\n".join(
        path.read_text(encoding="utf-8", errors="replace")
        for path in (
            ROOT / "LeanDirac.lean",
            ROOT / "README.md",
            ROOT / "docs" / "CLAIMS.md",
            ROOT / "docs" / "PROOF_CHAIN.md",
            ROOT / "docs" / "V4_V36_INTEGRATION_AUDIT.md",
        )
    )
    for marker in ("<<<<<<<", "=======", ">>>>>>>"):
        if marker in tracked_text:
            raise SystemExit(f"unresolved merge marker: {marker}")

    run(sys.executable, "scripts/verify_release.py")
    run(sys.executable, "experiments/v4_localized_electron/verify.py")
    run("lake", "-Kjobs=2", "build")
    print("V4_V36_INTEGRATION_VERIFICATION_PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
