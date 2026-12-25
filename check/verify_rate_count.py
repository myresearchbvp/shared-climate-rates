"""Recalculate the five rate exclusions from the input records and saved boxes."""

import argparse
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
import sqlite3

# Independent integer scales for outcomes and payment rates.
A = 1 << 196
R = 1 << 100
Z = A*R
BAND = Q(1e-4)
COUNTRIES = ("Italy", "Belgium", "Netherlands", "Slovenia", "Latvia")
DIVIDERS = tuple(map(Q, (".181", ".2", ".25", ".270021")))


def as_int(x, scale):
    v = Q(x)*scale
    assert v.denominator == 1
    return v.numerator


def table(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def benchmark(conn, country, policy, rate_max, beta_max):
    """Derive guarantees, limits and exterior bounds without the search code."""
    l = as_int(float(policy["lambda_climate"]), R)
    u = as_int(float(policy["beta_B"]), R)
    records = conn.execute(
        "SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
        "FROM value WHERE country=? ORDER BY sdu,scenario_id", (country,))
    units = []
    limit = bsum = csum = outside = 0
    for _, group in groupby(records, lambda t: t[0]):
        rows = list(group)
        assert [x[1] for x in rows] == list(range(13))
        e, b, c = [[as_int(x[k], A) for x in rows] for k in (2, 3, 4)]
        gain = [as_int(max(0., x[4]-rows[0][4]), A) for x in rows]
        cash = [l*g+u*score for g, score in zip(gain, b)]
        payoff = [a*R+p for a, p in zip(e, cash)]
        tolerance = as_int(BAND, R)*max(A, max(map(abs, e)))
        threshold = max(payoff)-tolerance
        admitted = [i for i in range(13) if payoff[i] >= threshold]
        limit += max(cash[i] for i in admitted)
        bsum += min(b[i] for i in admitted)
        csum += min(c[i] for i in admitted)
        assert min(b) >= 0
        local = [g if score >= b[0] else 0 for g, score in zip(gain, b)]
        j = local.index(max(local))
        outside += rate_max*local[j]+e[j]-max(e)
        units.append((e, b, c, local, tolerance, min(b)))
    targets = float(policy["E_floor"]), bsum/A, csum/A
    floors = [as_int(x-1e-8*max(1., abs(x)), A) for x in targets]
    return units, limit, floors, outside*R, beta_max*floors[1]*R


def coverage(rows, low, high, top):
    boxes = []
    area = 0
    for row in rows:
        l, h, u, v = [as_int(row[k], R) for k in
                      ("rate_low", "rate_high", "beta_low", "beta_high")]
        assert 0 <= l < h and 0 <= u < v <= top
        assert all(h <= x or l >= y or v <= s or u >= t
                   for x, y, s, t, _ in boxes)
        area += (h-l)*(v-u)
        boxes.append((l, h, u, v, row))
    # A finite collection of closed rectangles with disjoint interiors and
    # full area covers its bounding rectangle including every boundary.
    left = min(box[0] for box in boxes)
    right = max(box[1] for box in boxes)
    assert Q(left, R) <= low < high <= Q(right, R)
    assert area == (right-left)*top
    return boxes


def residual(units, floors, budget, box):
    l, h, u, v, row = box
    kind = "EBCW".index(row["reason"])
    total = 0
    for unit in units:
        e, b, _, g, tol, shift = unit
        low = [e[i]*R+g[i]*l+b[i]*u for i in range(13)]
        high = [e[i]*R+g[i]*h+b[i]*v for i in range(13)]
        adjustment = (v-u)*shift
        threshold = max(high)-adjustment-tol
        values = [unit[kind][i] for i in range(13) if low[i] >= threshold]
        if values:
            total += max(values) if kind == 3 else min(values)
        else:
            threshold = max(low)+adjustment
            values = [unit[kind][i] for i in range(13) if high[i] >= threshold]
            total += min(values) if kind == 3 else max(values)
    if kind == 3:
        margin = Q(total*l+floors[1]*u-budget, Z)
    else:
        margin = Q(floors[kind]-total, A)
    assert margin == Q(row["residual_exact"]) > 0


def verify(database, policy, results):
    plans = {p["country"]: p for p in table(policy)}
    report = {r["country"]: r for r in table(results/"rate_count.csv")}
    assert set(report) == set(COUNTRIES)
    leaves = table(results/"rate_count_leaves.csv")
    dutch, = [r for r in table(results/"continuous_summary.csv")
              if float(r["band"]) == float(BAND)]
    strips = verified = 0
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        for i, country in enumerate(COUNTRIES):
            info = report[country]
            rate_max, beta_max = int(info["rate_max"]), int(info["beta_max"])
            units, limit, floors, out_l, out_b = benchmark(
                db, country, plans[country], rate_max, beta_max)
            assert float(info["cap"]) == limit/Z
            allowed = int(info["extra_allowed"])
            if country == "Netherlands":
                assert allowed == 8308000
                assert Q(dutch["lower_bound_exact"])-Q(limit, Z) > 8308000-640
            else:
                assert allowed == 640
            budget = limit + allowed*Z
            assert min(out_l, out_b) > budget
            assert (out_l/Z, out_b/Z) == tuple(float(info[k]) for k in
                                              ("outside_rate", "outside_beta"))
            group = [r for r in leaves if r["country"] == country]
            assert len(group) == int(info["leaves"])
            counts = Counter(r["reason"] for r in group)
            assert all(counts[k] == int(info[k]) for k in "EBCW")
            partitions = {}
            if i:
                assert Q(info["open_lower"]) == DIVIDERS[i-1]
                partitions["lower"] = 0, DIVIDERS[i-1]
            else:
                assert info["open_lower"] == ""
            if i < 4:
                assert Q(info["open_upper"]) == DIVIDERS[i]
                partitions["upper"] = DIVIDERS[i], rate_max
            else:
                assert info["open_upper"] == ""
            for side, (lo, hi) in partitions.items():
                rows = [r for r in group if r["side"] == side]
                boxes = coverage(rows, lo, hi, beta_max*R)
                for box in boxes:
                    residual(units, floors, budget, box)
                verified += len(boxes)
                strips += 1
            print(country, len(group), "rectangles verified", flush=True)
    assert strips == 8 and verified == len(leaves)
    print("Verified", verified, "rectangles, 8 strips and 10 exterior bounds.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    verify(args.database, args.policy, args.results)
