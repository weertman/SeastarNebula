#!/usr/bin/env python3
"""Export settlement RData tables and recreate verified GLM stats outputs."""
from __future__ import annotations

from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "code"))

from settlement_experiments import write_settlement_stats_outputs  # noqa: E402


def main() -> None:
    written = write_settlement_stats_outputs()
    for path in written:
        print(path)


if __name__ == "__main__":
    main()
