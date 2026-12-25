"""Check the rectangular certificate using its saved boundaries and the raw records."""

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from argparse import ArgumentParser
import csv
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
import sqlite3

# Fixed scales for outcomes and rates. Every conversion must be exact.
A = 1 << 196
R = 1 << 100
Z = A * R


def as_int(x, scale):
    y = Q(x) * scale
    assert y.denominator == 1
    return y.numerator


def table(path):
    with path.open(newline="", encoding="utf-8-sig") as source:
        return list(csv.DictReader(source))


def benchmark(database, policy):
    (row,) = [v for v in table(policy) if v["country"] == "Netherlands"]
    assert float(row["beta_B"]) == 0 and float(row["lambda_climate"]) == 0.18
    conn = sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True)
    records = conn.execute(
        "SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
        "FROM value WHERE country='Netherlands' ORDER BY sdu,scenario_id"
    )
    units = []
    limit = bsum = csum = 0
    outside = 0
    for _, group in groupby(records, lambda t: t[0]):
        rows = list(group)
        assert [x[1] for x in rows] == list(range(13))
        econ, bio, climate = [[as_int(x[k], A) for x in rows] for k in (2, 3, 4)]
        gain = [as_int(max(0.0, x[4] - rows[0][4]), A) for x in rows]
        cash = [as_int(0.18, R) * g for g in gain]
        payoff = [a * R + p for a, p in zip(econ, cash)]
        scale = max(A, max(map(abs, econ)))
        boundary = max(payoff) - as_int(0.0001, R) * scale
        admitted = [i for i in range(13) if payoff[i] >= boundary]
        limit += max(cash[i] for i in admitted)
        bsum += min(bio[i] for i in admitted)
        csum += min(climate[i] for i in admitted)
        assert min(bio) >= 0
        local = [g if b >= bio[0] else 0 for g, b in zip(gain, bio)]
        j = local.index(max(local))
        outside += 4 * local[j] + econ[j] - max(econ)
        units.append((econ, bio, climate, local, scale, min(bio)))
    conn.close()
    assert len(units) == 891
    floors = [
        as_int(x - 1e-8 * max(1.0, abs(x)), A)
        for x in (float(row["E_floor"]), bsum / A, csum / A)
    ]
    return units, limit, floors, (outside * R, 128 * floors[1] * R)


def read_boxes(rows):
    boxes = []
    area = 0
    for row in rows:
        l, h, b, t = [
            as_int(row[k], R)
            for k in ("rate_low", "rate_high", "beta_low", "beta_high")
        ]
        assert 0 <= l < h <= 4 * R and 0 <= b < t <= 128 * R
        assert all(h <= x or l >= y or t <= u or b >= v for x, y, u, v, _ in boxes)
        x, y, u, v = 0, 4 * R, 0, 128 * R
        for step in row["path"]:
            if step == "l":
                y = (x + y) // 2
            elif step == "L":
                x = (x + y) // 2
            elif step == "b":
                v = (u + v) // 2
            elif step == "B":
                u = (u + v) // 2
            else:
                raise ValueError(step)
        assert (x, y, u, v) == (l, h, b, t)
        x,y,u,v=0,4*R,0,128*R
        for step in row["path"]:
            if step=="l":y=(x+y)//2
            elif step=="L":x=(x+y)//2
            elif step=="b":v=(u+v)//2
            elif step=="B":u=(u+v)//2
            else:raise ValueError(step)
        assert (x,y,u,v)==(l,h,b,t)
        area += (h - l) * (t - b)
        boxes.append((l, h, b, t, row))
    # A finite union of closed boxes with disjoint interiors and the full
    # area of the root cannot omit any point of that rectangle.
    assert area == 512 * R * R
    return boxes


def verify(units, limit, floors, outside, rows, summary):
    factor = 1 + Q(summary["increase_percent"]) / 100
    threshold = limit * factor
    for key, value in zip(
        ("cap", "threshold", "outside_rate", "outside_beta"),
        (limit, threshold, *outside),
    ):
        assert float(summary[key]) == float(Q(value, Z))
    outside = min(outside)
    assert outside > threshold
    assert summary["lower_bound"] == str(float(Q(summary["lower_bound_exact"])))
    assert int(summary["depth"]) == max(len(r["path"]) for r in rows)
    for reason in "EBCW":
        assert int(summary[reason]) == sum(row["reason"] == reason for row in rows)
    assert all(r["increase_percent"] == summary["increase_percent"] for r in rows)
    width = as_int(float(summary["band"]), R)
    bound = outside
    boxes = read_boxes(rows)
    assert len(boxes) == int(summary["leaves"])
    for l, h, b, t, row in boxes:
        kind = "EBCW".index(row["reason"])
        total = 0
        for unit in units:
            e, bio, _, g, scale, shift = unit
            low = [e[i] * R + g[i] * l + bio[i] * b for i in range(13)]
            high = [e[i] * R + g[i] * h + bio[i] * t for i in range(13)]
            adjustment = (t - b) * shift
            must = max(high) - adjustment - width * scale
            values = [unit[kind][i] for i in range(13) if low[i] >= must]
            if values:
                total += max(values) if kind == 3 else min(values)
            else:
                possible = max(low) + adjustment
                values = [unit[kind][i] for i in range(13) if high[i] >= possible]
                total += min(values) if kind == 3 else max(values)
        if kind == 3:
            payment = total * l + floors[1] * b
            margin = (payment - threshold) / Z
            bound = min(bound, payment)
        else:
            margin = Q(floors[kind] - total, A)
        assert margin == Q(row["residual_exact"]) > 0
    assert Q(bound, Z) == Q(summary["lower_bound_exact"])
    print("Verified", len(boxes), "rectangles at band", summary["band"])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    base = benchmark(args.database, args.policy)
    leaves = table(args.results / "continuous_leaves.csv")
    summaries = table(args.results / "continuous_summary.csv")
    assert len(summaries) == 2
    assert {r["band"] for r in leaves} == {"0.0001", "0.0"}
    assert {(r["band"], Q(r["increase_percent"])) for r in summaries} == {
        ("0.0001", Q("23.03")),
        ("0.0", Q(22)),
    }
    for row in summaries:
        verify(*base, [r for r in leaves if r["band"] == row["band"]], row)


if __name__ == "__main__":
    main()
