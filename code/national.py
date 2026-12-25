"""Verify one policy with national climate rates and the original full floors."""

import argparse
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import sqlite3

import numpy as np

import continuous_beta as cb
from safeguards import MAIN, check_point, eligibility, write_csv


# Keep the flexible 20-supplement policy outside these six countries.
# The alternative offers establish feasibility and an upper bound on the gap.
OFFERS = {
    "Belgium": (.182, 333.82),
    "Denmark": (.1801, 0.),
    "Greece": (.22261803, 1110.),
    "Italy": (.1801, 0.),
    "Latvia": (.28, 2019.),
    "Netherlands": (.22261803, 0.),
}


def verify(database, directory, output):
    with database.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == cb.MATRIX_SHA
    refs = {r["country"]: r for r in cb.read(directory/"reference.csv")
            if float(r["regional"]) in MAIN}
    base = {r["country"]: r for r in cb.read(directory/"policies.csv")
            if (float(r["low"]), float(r["high"])) == MAIN
            and r["rule"] == "local" and r["objective"] == "W"
            and float(r["share"]) == 1 and int(r["K"]) == 20
            and r["assignment"] == "flexible"}
    assert refs.keys() == base.keys() and len(refs) == 23
    assert {k for k, r in base.items() if float(r["raise_amount"]) > 0} == set(OFFERS)-{"Denmark"}
    rows = []
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        for country, ref in sorted(refs.items()):
            raw = np.array(db.execute(
                "SELECT net_econ_value, biodiversity, net_ghg_co2e FROM value "
                "WHERE country=? ORDER BY sdu,scenario_id", (country,)
            ).fetchall()).reshape(-1, 13, 3)
            assert len(raw) == int(ref["units"])
            src = cb.exact_arrays(raw)
            targets = tuple(float(ref[k]) for k in ("E0", "Bmin", "Cmin"))
            cap = Q(ref["cap_exact"])
            _, original = check_point(src, float(ref["regional"]), Q(float(ref["beta"])),
                                      {"full": targets})
            assert original["W"] == cap
            assert tuple(float(original[f]) for f in ("Bmin", "Cmin")) == targets[1:]
            old = base[country]
            rate, beta = OFFERS.get(country, (float(old["rate"]), float(old["beta"])))
            check, row = check_point(eligibility(src, "local"), rate, Q(beta),
                                     {"full": targets})
            assert check["exact_pass"]["full"] and check["guarded_pass"]["full"]
            if country not in OFFERS:
                assert float(old["W"]) == float(row["W"])
            deficit = max(Q(0), row["W"]-cap)
            assert (deficit > 0) == (country == "Netherlands")
            rows.append(dict(country=country, rate=rate, **row, E_floor=targets[0],
                             B_floor=targets[1], C_floor=targets[2], cap=cap,
                             deficit=deficit, uplift_percent=100*deficit/cap))
    write_csv(output, rows, ("W", "cap", "deficit"))
    print("Distinct climate rates", len({r["rate"] for r in rows}))
    print("Countries with a supplement", sum(r["beta"] > 0 for r in rows))
    for f in ("W", "cap", "deficit"):
        print(f, float(sum(r[f] for r in rows)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("safeguards", type=Path, help="Directory containing the main results")
    parser.add_argument("output", type=Path, help="CSV file for the national offers")
    args = parser.parse_args()
    verify(args.database, args.safeguards, args.output)
