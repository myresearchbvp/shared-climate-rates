"""Check the four-claimant rectangles from the coefficients, without the search."""

import argparse
import csv
import sqlite3
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import groupby
from math import ceil, floor
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

S = 2**192
S2 = S*S
CASES = (
    ("Denmark", 0, "0", ".179", 128, 27),
    ("Denmark", 0, ".1804", "8", 128, 19),
    ("Slovakia", 0, "0", ".2695", 4096, 51),
    ("Netherlands", 18300000, ".179", ".1804", 256, 10),
    ("Netherlands", 18300000, ".2695", "8", 256, 14),
    ("Greece", 6200000, ".179", ".1804", 2048, 352),
    ("Greece", 6200000, ".2695", "8", 2048, 341),
    ("Belgium", 1000000, ".179", ".1804", 512, 29),
    ("Belgium", 1000000, ".2695", "8", 512, 14),
)
FIELDS = "country allowance left right top rate_low rate_high beta_low beta_high reason residual_exact".split()


def table(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def scaled(value):
    q = Q(value)*S
    assert q.denominator == 1
    return q.numerator


def partitions(rows):
    groups = defaultdict(list)
    for row in rows:
        key = (row["country"], int(row["allowance"]), Q(row["left"]), Q(row["right"]), int(row["top"]))
        groups[key].append(row)
    expected = {(n, a, Q(l), Q(r), h): k for n, a, l, r, h, k in CASES}
    assert groups.keys() == expected.keys()
    result = {}
    for key, count in expected.items():
        _, _, left, right, top = key
        L, R, H = floor(left*S), ceil(right*S), top*S
        boxes = []
        area = 0
        assert len(groups[key]) == count
        for row in groups[key]:
            l, r, u, v = (scaled(row[k]) for k in FIELDS[5:9])
            assert L <= l < r <= R and 0 <= u < v <= H
            assert all(r <= x or l >= y or v <= a or u >= b for x,y,a,b,_,_ in boxes)
            reason, gap = row["reason"], Q(row["residual_exact"])
            assert reason in ("E", "B", "C", "W") and gap > 0
            area += (r-l)*(v-u)
            boxes.append((l,r,u,v,reason,gap))
        # Closed rectangles, no interior overlap and full area cover the root.
        assert area == (R-L)*H
        result[key] = boxes
    assert sum(map(len, result.values())) == 857
    return result


def inputs(database, row):
    rate, beta = (scaled(float(row[k])) for k in ("lambda_climate", "beta_B"))
    width = scaled(0.0001)
    cap = bsum = csum = e0 = outside = 0
    units = []
    with sqlite3.connect(Path(database).resolve().as_uri()+"?mode=ro", uri=True) as db:
        records = db.execute("SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
                             "FROM value WHERE country=? ORDER BY sdu,scenario_id", (row["country"],))
        for _, group in groupby(records, lambda r:r[0]):
            g = list(group)
            assert [r[1] for r in g] == list(range(13))
            e,b,c = [tuple(scaled(r[k]) for r in g) for k in (2,3,4)]
            raw = tuple(scaled(max(0., r[4]-g[0][4])) for r in g)
            local = tuple(a if z >= b[0] else 0 for a,z in zip(raw,b))
            assert min(b) >= 0
            tol = width*max(S,max(map(abs,e)))
            pay = [rate*a+beta*z for a,z in zip(raw,b)]
            intercept = tuple(x*S for x in e)
            utility = [x+y for x,y in zip(intercept,pay)]
            cutoff = max(utility)-tol
            admitted = [i for i,x in enumerate(utility) if x >= cutoff]
            cap += max(pay[i] for i in admitted)
            bsum += min(b[i] for i in admitted)
            csum += min(c[i] for i in admitted)
            e0 += e[0]
            outside += max(x+8*a for x,a in zip(e,local))-max(e)
            shifted = tuple(z-min(b) for z in b)
            units.append((e,b,c,local,intercept,shifted,tol))
    assert abs(e0/S-float(row["E_floor"])) < .0001
    floors = [scaled(x-1e-8*max(1.,abs(x))) for x in (float(row["E_floor"]),bsum/S,csum/S)]
    return units, floors, Q(cap,S2), Q(outside,S)


def residual(units, floors, budget, box):
    l,r,u,v,reason,recorded = box
    total = pay = gain = 0
    k = "EBCW".index(reason)
    # Every action is considered, even if the generator pruned it in an ancestor.
    for unit in units:
        e,b,c,g,a,z,tol = unit
        low = [x+y*l+h*u for x,y,h in zip(a,g,z)]
        high = [x+y*r+h*v for x,y,h in zip(a,g,z)]
        cut = max(high)-tol
        admitted = [i for i,x in enumerate(low) if x >= cut]
        if admitted:
            if k == 3:
                gain += max(g[i] for i in admitted)
                pay += max(l*g[i]+u*b[i] for i in admitted)
            else:
                total += min(unit[k][i] for i in admitted)
        else:
            cut = max(low)
            possible = [i for i,x in enumerate(high) if x >= cut]
            if k == 3:
                gain += min(g[i] for i in possible)
                pay += min(l*g[i]+u*b[i] for i in possible)
            else:
                total += max(unit[k][i] for i in possible)
    gap = Q(max(pay,l*gain+u*floors[1]), S2)-budget if k == 3 else Q(floors[k]-total,S)
    assert gap == recorded and gap > 0, (reason, gap, recorded, box[:4])


def verify_country(args):
    database, plan, cases = args
    units, floors, cap, outside = inputs(database, plan)
    count = 0
    for (_,extra,_,_,top), boxes in cases:
        budget = cap+extra
        assert outside > budget and Q(top*floors[1],S) > budget
        for box in boxes:
            residual(units,floors,budget,box)
        count += len(boxes)
    return count


def verify(database, schedule, rows, workers=1, geometry_only=False):
    groups = partitions(rows)
    if geometry_only:
        return sum(map(len,groups.values()))
    plans = {r["country"]:r for r in table(schedule)}
    by_country = defaultdict(list)
    for key,boxes in groups.items():
        by_country[key[0]].append((key,boxes))
    jobs = [(database,plans[name],cases) for name,cases in by_country.items()]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        total = sum(pool.map(verify_country,jobs))
    assert total == 857
    return total


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("database", type=Path)
    p.add_argument("schedule", type=Path)
    p.add_argument("certificate", type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--geometry-only", action="store_true")
    args = p.parse_args()
    count = verify(args.database,args.schedule,table(args.certificate),args.workers,args.geometry_only)
    print("Verified",count,"rectangles"+(" (coverage)" if args.geometry_only else " and exact residuals"),flush=True)


if __name__ == "__main__":
    main()
