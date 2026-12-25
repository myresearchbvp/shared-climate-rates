"""Verify necessary climate-rate intervals for five countries."""
from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction as Q
import math
from pathlib import Path
import sqlite3

from continuous import coefficients, rectangle, split, covers
from envelope import S, D, BAND, integer, effective, reference, write_csv

# Amounts are annual 2015 US dollars. Use the same Dutch lower bound as the
# full-band continuous certificate. A total deficit <= 8,308,000 leaves less
# than 640 for each of the four other countries.
TOTAL = 8308000
REST = 640
LIMITS = {
    # rate must strictly exceed the lower end and be below the upper end.
    # None denotes no restriction at that end beyond nonnegativity.
    "Italy": (None, ".181", 64),
    "Belgium": (".181", ".2", 512),
    "Netherlands": (".2", ".25", 128),
    "Slovenia": (".25", ".270021", 64),
    "Latvia": (".270021", None, 4096),
}


def exclusion(units, floors, threshold, beta_max, low, high):
    limit = 8*D
    top = beta_max*D
    climate, size_l, size_b = 0, 0, 0
    for e, b, c, g, base, slope, gap in units:
        j = g.index(max(g))
        climate += limit*g[j] + D*(e[j]-max(e))
        size_l += max(g)
        size_b += max(slope)
    bio = top*floors[1]
    assert min(climate, bio) > threshold
    roots = {}
    if low:
        roots["lower"] = (0, math.ceil(Q(low)*D), 0, top)
    if high:
        roots["upper"] = (math.floor(Q(high)*D), limit, 0, top)
    leaves = []
    for side, root in roots.items():
        pending = [("", root)]
        while pending:
            path, box = pending.pop()
            l, h, u, v = box
            bill, bounds = rectangle(units, box, floors, BAND)
            if bill > threshold:
                reason = "W"
                residual = Q(bill-threshold, S*D)
            elif any(x < y for x, y in zip(bounds, floors)):
                j = next(i for i in range(3) if bounds[i] < floors[i])
                reason = ("E", "B", "C")[j]
                residual = Q(floors[j]-bounds[j], S)
            else:
                if len(path) > 100:
                    raise RuntimeError("The chosen interval is inconclusive")
                axis = "l" if (h-l)*size_l >= (v-u)*size_b else "b"
                lower, upper = split(box, axis)
                pending.extend([(path+axis.upper(), upper), (path+axis, lower)])
                continue
            assert residual > 0
            leaves.append((side, path, *(str(Q(x, D)) for x in box),
                           reason, str(residual)))
        covers(row[1] for row in leaves if row[0] == side)
    return leaves, climate/(S*D), bio/(S*D)


def main(database, policy, output):
    with policy.open(newline="", encoding="utf-8-sig") as file:
        plans = {r["country"]: r for r in csv.DictReader(file)}
    with (output/"continuous_summary.csv").open(newline="") as file:
        dutch = next(r for r in csv.DictReader(file) if float(r["band"]) == BAND)
    width = integer(BAND, D)
    leaves, summary = [], []
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        for country, (low, high, top) in LIMITS.items():
            raw = db.execute("SELECT net_econ_value, biodiversity, net_ghg_co2e "
                             "FROM value WHERE country=? ORDER BY sdu,scenario_id",
                             (country,)).fetchall()
            assert len(raw) % 13 == 0
            blocks = [raw[i:i+13] for i in range(0, len(raw), 13)]
            p = plans[country]
            cap, anchor, _ = reference(blocks, float(p["lambda_climate"]),
                                        float(p["beta_B"]), width)
            floors = [effective(float(p["E_floor"])), effective(anchor[1]/S),
                      effective(anchor[2]/S)]
            units = [coefficients(v, width) for v in blocks]
            margin = REST
            if country == "Netherlands":
                assert Q(dutch["lower_bound_exact"])-Q(cap, S*D) > TOTAL-REST
                margin = TOTAL
            entries, outside_l, outside_b = exclusion(
                units, floors, cap+margin*S*D, top, low, high)
            leaves.extend((country, *entry) for entry in entries)
            tally = Counter(row[-2] for row in entries)
            summary.append((country, low, high, cap/(S*D), margin, 8, top,
                            outside_l, outside_b, len(entries),
                            *(tally[x] for x in ("E", "B", "C", "W"))))
            print(country, len(entries), tally, flush=True)
    write_csv(output/"rate_count_leaves.csv",
              "country side path rate_low rate_high beta_low beta_high reason residual_exact", leaves)
    write_csv(output/"rate_count.csv",
              "country open_lower open_upper cap extra_allowed rate_max beta_max "
              "outside_rate outside_beta leaves E B C W", summary)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("output", type=Path, help="Directory holding continuous_summary.csv")
    args = parser.parse_args()
    main(args.database, args.policy, args.output)
