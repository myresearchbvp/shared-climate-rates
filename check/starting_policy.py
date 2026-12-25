"""Verify the archived construction of the initial regional policy."""
from pathlib import Path
import argparse
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import price_groups

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    price_groups.fixed_groups(args.database,
        ROOT / "certificates/exact_climate_only_intervals.json", args.output)
