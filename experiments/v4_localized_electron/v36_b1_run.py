"""Run an existing V4 diagnostic after activating the V3.6 B=1 runtime."""

from __future__ import annotations

from pathlib import Path
import runpy
import sys

import v36_b1_runtime


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: v36_b1_run.py SCRIPT [SCRIPT_ARGS ...]")
    script = Path(sys.argv[1])
    if not script.is_absolute():
        script = Path(__file__).resolve().parent / script
    if not script.is_file():
        raise FileNotFoundError(script)
    v36_b1_runtime.activate()
    sys.argv = [str(script), *sys.argv[2:]]
    runpy.run_path(str(script), run_name="__main__")


if __name__ == "__main__":
    main()
