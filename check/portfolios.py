"""Construct the portfolios in Sections 3 and S6 and check all national accounts."""

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from domain import get, test, read, baseline, N, NL, F, sqlite3, sys, Path, integer
from math import ceil, floor
import csv
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor


def offer(row, m):
    name = row["country"]
    x = float(row["rate"])
    y = float(row["beta"])
    if x == 0.22261803:
        x = 0.22262
    if m < 5 and x in (0.27, 0.28):
        x = 0.27004
        if name == "Latvia":
            y = 2040.68
    if m == 3 and name in ["Italy", "Denmark", "Belgium"]:
        x = 0.1812
        if name == "Belgium":
            y = 334.56
    if m == 2:
        if name in ["Italy", "Denmark", "Belgium", "Greece"]:
            x = 0.1845
            if name == "Belgium":
                y = 329.61
            if name == "Greece":
                y = 1185.99
        if name == NL:
            x = 0.27004
    return (x, y)


BONUSES = {
    "Belgium": {786: (4, 1000)},
    "Greece": {4312: (4, 100)},
    "Italy": {10614: (2, 400)},
    "Latvia": {2181: (11, 100)},
    "Netherlands": {403: (11, 7000), 1377: (2, 27000)},
}


def evaluate(data, x, y, extra, details, guard=False):
    # A common denominator covers both decimal grids and stored binary prices.
    d = N * 100000
    a, b = F(x) * d, F(y) * d
    assert a.denominator == b.denominator == 1
    a, b = a.numerator, b.numerator
    totals = [0] * 8
    for s, (e, z, c, g, t, _) in data.items():
        p = [a * h + b * j for h, j in zip(g, z)]
        if s in extra:
            k, v = extra[s]
            assert z[k] > z[0] and c[k] > c[0]
            p[k] += v * N * d
        u = [q + i * d for q, i in zip(p, e)]
        w = u.index(max(u))
        delta = t * 100000
        r = u[w] - delta
        if guard:
            r -= (
                max(N * d, max(abs(i) * d + j for i, j in zip(e, p))) + 2**47 - 1
            ) // 2**47
        sel = [i for i, h in enumerate(u) if h >= r]
        if s in extra:
            assert sel == [k]
            if not guard:
                details.append(
                    [
                        s,
                        k,
                        v,
                        (u[k] - max(u[:k] + u[k + 1 :]) - delta) / (d * N),
                        (z[k] - z[0]) / N,
                        (c[k] - c[0]) / N,
                    ]
                )
        for i, h in enumerate((e, z, c)):
            totals[i] += min(h[j] for j in sel)
        totals[3] += max(p[j] for j in sel)
        totals[4] += p[w]
        totals[5] += z[w] < z[0]
        totals[6] += all(z[j] < z[0] for j in sel)
        totals[7] += any(z[j] < z[0] for j in sel)
    return (*totals[:3], F(totals[3], N * d), F(totals[4], N * d), *totals[5:])


def cases(n, row, plan, p):
    x, y = float(row["rate"]), float(row["beta"])
    for k in (19, 20):
        a, b = p[k]
        yield "L" + str(k), a, b
        yield "Print" + str(k), a, round(b, 8)
    yield "Five", x, y
    yield "Print5", x, round(y, 8)
    yield "Alt4", *(p[20] if n == "Latvia" else (x, y))
    for m in (2, 3, 4):
        yield "Budget" + str(m), *offer(row, m)
    for m in (2, 3):
        l, h = offer(row, 4)
        if n == "Belgium":
            l, h = 0.1801, 342.58
        if m == 2 and n == "Greece":
            l, h = 0.1801, 1193.16
        if m == 2 and n == NL:
            l = 0.27004
        yield "Count" + str(m), l, h
    yield "Grid5", F(str(round(x, 5))), F(ceil(100 * y), 100)
    a, b = p[20]
    yield "Cents20", F(str(a)), F(ceil(100 * b), 100)
    if n in BONUSES:
        a, b = float(plan["lambda_climate"]), float(plan["beta_B"])
        b = floor(100 * b) / 100
    else:
        b = ceil(100 * b) / 100
    yield "Mixed", a, b
    yield "Bonus", a, b


def country(args):
    db, n, row, plan, p = args
    with sqlite3.connect(db) as con:
        data = get(con, n)
    floors, cap, nom = baseline(data, plan)
    details = []
    rows = []
    cache = {}
    for label, x, y in cases(n, row, plan, p):
        bonuses = BONUSES.get(n, {}) if label == "Bonus" else {}
        key = x, y, bool(bonuses)
        if key not in cache:
            cache[key] = [
                evaluate(data, x, y, bonuses, details, guard) for guard in (False, True)
            ]
        q, g = cache[key]
        valid = all(a >= b for a, b in zip(q, nom))
        checked = all(a >= b for a, b in zip(g, floors))
        if not label.startswith("Print") and label != "Mixed":
            assert valid and checked, (label, n)
        if label == "Bonus":
            assert max(q[3], g[3]) <= cap
        rows.append(
            [
                label,
                n,
                x,
                y,
                *[(a - b) / N for a, b in zip(q, nom)],
                int(checked),
                cap,
                q[3],
                q[4],
                max(0, q[3] - cap),
                max(0, cap - q[3]),
                *q[5:],
            ]
        )
    assert len(details) == len(BONUSES.get(n, {}))
    return rows, [[n, *v] for v in details]


def write(file, header, rows):
    with file.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header.split())
        for row in rows:
            w.writerow([float(x) if isinstance(x, F) else x for x in row])


if __name__ == "__main__":
    db, schedule, policy, out = map(Path, sys.argv[1:5])
    plans = {r["country"]: r for r in read(schedule)}
    prices = defaultdict(dict)
    for r in read(policy):
        if (
            r["rule"] == "local"
            and r["assignment"] == "flexible"
            and float(r["share"]) == 1
            and r["objective"] == "W"
            and float(r["low"]) == 0.18
            and float(r["high"]) == 0.27
        ):
            prices[r["country"]][int(r["K"])] = (float(r["rate"]), float(r["beta"]))
    rows = []
    sites = []
    sets = defaultdict(list)
    with ProcessPoolExecutor(int(sys.argv[5])) as pool:
        for records, details in pool.map(
            country,
            [
                (db, n, r, plans[n], prices[n])
                for r in read(out / "national.csv")
                for n in [r["country"]]
            ],
        ):
            rows.extend(records)
            sites.extend(details)
            for rec in records:
                sets[rec[0]].append(rec)
    assert len(sites) == 6 and sum(s[3] for s in sites) == 35600
    totals = []
    for name, q in sets.items():
        bad = sum(min(r[4:7]) < 0 for r in q)
        assert len(q) == 23
        if name.startswith("Print"):
            assert bad == (8 if name == "Print20" else 7)
        m = len(set(r[2] for r in q))
        k = sum(r[3] > 0 for r in q)
        w, t, d, s, loss, lo, hi = [sum(z) for z in list(zip(*q))[9:]]
        count = sum(r[11] > 0 for r in q)
        if name.startswith(("Count", "Budget")) or name in ("Five", "Grid5"):
            assert k == 19 and (
                m == 5 if name in ("Five", "Grid5") else m == int(name[-1])
            )
            if not name.startswith("Count"):
                assert d <= {2: 25000000, 3: 10000000, 4: 8310000, 5: 8308000}[m]
            if name not in ("Budget2", "Budget3"):
                assert count == 6 - m
        totals.append(
            [name, m, k, bad, count, w, t, d, s, 100 * d / s if s else "", loss, lo, hi]
        )
    write(
        out / "portfolios.csv",
        "offer country rate beta E_margin B_margin C_margin guarded cap W T D S loss low high",
        rows,
    )
    write(
        out / "portfolio_total.csv",
        "offer rates K failures over W T D S percent loss low high",
        totals,
    )
    write(out / "bonuses.csv", "country sdu action bonus gap gain_B gain_C", sites)
