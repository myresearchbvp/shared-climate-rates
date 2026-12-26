"""Exact arithmetic for the national contracts. Entries use units of 2**-192."""

from math import floor, ceil
import csv, sqlite3, sys
from fractions import Fraction as F
from pathlib import Path
from itertools import groupby, product
from concurrent.futures import ProcessPoolExecutor

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
N = 2**192
A = range(13)
NL = "Netherlands"


def integer(x):
    p, q = x.as_integer_ratio()
    assert N % q == 0
    return p * (N // q)


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def get(db, name):
    x = db.execute(
        "select sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e from value where country=? order by sdu,scenario_id",
        (name,),
    )
    records = {}
    for key, group in groupby(x, lambda v: v[0]):
        g = list(group)
        assert [r[1] for r in g] == list(A)
        e, b, c = (tuple(integer(r[i]) for r in g) for i in [2, 3, 4])
        assert min(b) >= 0
        # Same convention as S3: the difference in C is evaluated in binary64.
        raw = tuple(integer(max(0.0, r[4] - g[0][4])) for r in g)
        local = tuple(q * (v >= b[0]) for q, v in zip(raw, b))
        tol = max(N, max(map(abs, e))) * integer(0.0001)
        records[key] = (e, b, c, local, tol, raw)
    return records


def test(data, lam, beta, posted=False, exact_choice=False, guard=False):
    """Sum of worst outcomes, maximum payments, canonical T and both loss extremes."""
    x, y = integer(lam), integer(beta)
    sums = [0] * 8
    for e, b, c, local, tol, raw in data.values():
        gains = raw if posted else local
        pay = [x * k + y * h for k, h in zip(gains, b)]
        u = [p + v * N for p, v in zip(pay, e)]
        winner = u.index(max(u))
        lim = u[winner] - (0 if exact_choice else tol)
        if guard:
            # S3's enlarged band, evaluated exactly with upward rounding by < 2^-384.
            magnitude = max(N * N, max(abs(v) * N + p for v, p in zip(e, pay)))
            lim -= (magnitude + 2**47 - 1) // 2**47
        R = [j for j in A if u[j] >= lim]
        for k, vals in enumerate((e, b, c)):
            sums[k] += min(vals[j] for j in R)
        sums[3] += max(pay[j] for j in R)
        sums[4] += pay[winner]
        sums[5] += b[winner] < b[0]
        sums[6] += all(b[j] < b[0] for j in R)
        sums[7] += any(b[j] < b[0] for j in R)
    return (*sums[:3], F(sums[3], N * N), F(sums[4], N * N), *sums[5:])


def baseline(data, policy):
    r = test(data, float(policy["lambda_climate"]), float(policy["beta_B"]), True)
    base = sum(v[0][0] for v in data.values())
    assert abs(base / N - float(policy["E_floor"])) < 1e-4
    nominal = [float(policy["E_floor"]), r[1] / N, r[2] / N]
    return (
        [integer(v - 1e-8 * max(1.0, abs(v))) for v in nominal],
        r[3],
        (base, r[1], r[2]),
    )


def sharpen(data, floors, box):
    """Exact minimization within the remaining rectangle, independent of S6's relaxation."""
    corners = [tuple(map(integer, p)) for p in product(box[:2], box[2:])]
    base = [0, 0, 0]
    gain = 0
    changes = []
    for key, (e, b, c, g, t, _) in data.items():
        values = [[e[a] * N + x * g[a] + y * b[a] for a in A] for x, y in corners]
        # At least one action is optimal throughout the rectangle by affinity.
        common = set(A)
        for vector in values:
            peak = max(vector)
            common.intersection_update(a for a in A if vector[a] == peak)
        assert common
        w = min(common)
        always = []
        for a in A:
            m = [v[w] - v[a] - t for v in values]
            if max(m) <= 0:
                always.append(a)
            elif min(m) <= 0:
                changes.append((key, w, a, tuple(always)))
        gain += max(g[a] for a in always)
        for k, arr in enumerate((e, b, c)):
            base[k] += min(arr[a] for a in always)
    assert len(changes) == 1
    key, w, a, _ = changes[0]
    assert (key, w, a) == (408, 2, 9)
    e, b, c, g, t, _ = data[key]
    # Check the winner is the sole permanently admitted choice at this SDU.
    assert g[w] > g[a] and b[w] > b[a]
    assert all(
        (e[w] - e[j]) * N + x * (g[w] - g[j]) + y * (b[w] - b[j]) > t
        for j in A
        if j not in (w, a)
        for x, y in corners
    )
    assert base[1] + b[a] - b[w] < floors[1] and all(
        x >= y for x, y in zip(base, floors)
    )
    x0 = F(t + (e[a] - e[w]) * N, N * (g[w] - g[a]))
    r = F(b[w] - b[a], g[w] - g[a])
    assert box[0] < x0 < box[1] and box[2] == 0
    # Every feasible schedule satisfies lambda > x0 - r*beta.
    # Exposure >= lambda*gain + beta*F_B. At beta=0 it equals lambda*gain.
    slope = F(floors[1], N) - r * F(gain, N)
    assert slope > 0
    return (
        x0 * F(gain, N),
        x0,
        r,
        F(gain, N),
        slope,
        F(base[1] + b[a] - b[w], N),
        F(base[1], N),
    )


def greece(db, plans, x0):
    # Bound outcomes and outlay on a continuum of offers sharing the Dutch rate.
    data = get(db, "Greece")
    _, cap, nom = baseline(data, plans["Greece"])
    x1 = F(0.22261803)
    assert x0 < x1
    a = [0, 0, 0, 0]
    for e, b, c, g, t, raw in data.values():
        L = [(e[j] + 1110 * b[j]) * x0.denominator + x0.numerator * g[j] for j in A]
        H = [(e[j] + 1110 * b[j]) * x1.denominator + x1.numerator * g[j] for j in A]
        cut = (max(L) * N - t * x0.denominator) * x1.denominator
        R = [j for j in A if H[j] * x0.denominator * N >= cut]
        for k, v in enumerate((e, b, c)):
            a[k] += min(v[i] for i in R)
        a[3] += max(1110 * b[i] * x1.denominator + x1.numerator * g[i] for i in R)
    balance = cap - F(a[3], N * x1.denominator)
    assert balance > 0 and all(x >= y for x, y in zip(a, nom))
    return [F(x - y, N) for x, y in zip(a, nom)] + [balance]


def first(data, targets, right, band):
    """Sweep all open intervals in [0,right]. Events cannot improve universal floors."""
    events = []
    for s, (e, b, c, local, t, g) in data.items():
        for j in range(13):
            lo, hi = 0, right
            for k in range(13):
                den = (g[j] - g[k]) * N
                num = (e[k] - e[j]) * N - (t if band else 0)
                if den == 0:
                    if num > 0:
                        break
                elif den > 0:
                    if num >= hi * den:
                        break
                    if num > lo * den:
                        lo = F(num, den)
                else:
                    if num >= lo * den:
                        break
                    if num > hi * den:
                        hi = F(num, den)
            else:
                events.append((lo, s, j, True))
                if hi < right:
                    events.append((hi, s, j, False))
    events.sort()
    R = {s: set() for s in data}
    values = [0, 0, 0]
    for x, group in groupby(events, lambda row: row[0]):
        block = list(group)
        changed = {s for _, s, _, _ in block}
        for s in changed:
            if R[s]:
                for k in range(3):
                    values[k] -= min(data[s][k][i] for i in R[s])
        for _, s, j, add in block:
            if add:
                R[s].add(j)
            else:
                R[s].remove(j)
        for s in changed:
            for k in range(3):
                values[k] += min(data[s][k][i] for i in R[s])
        if all(a >= b for a, b in zip(values, targets)):
            return F(x)
    return None


def exclude(data, f, cap, extra, lo, hi, top):
    """Cover this closed strip including boundaries. Adaptive, exact dyadic cuts."""
    P = cap + extra
    h = sum(
        max(8 * q + z for q, z in zip(g, e)) - max(e)
        for e, b, c, g, t, raw in data.values()
    )
    assert F(h, N) > P and F(top * f[1], N) > P
    sx = sum(max(g) for e, b, c, g, t, raw in data.values())
    sy = sum(max(b) - min(b) for e, b, c, g, t, raw in data.values())
    # In a descendant, an action below max(L) - t even at the upper
    # corner can never enter the response set. Carry singletons as sums.
    active = [(e, b, c, g, t, min(b), A) for e, b, c, g, t, _ in data.values()]
    queue = [(floor(F(lo) * N), ceil(F(hi) * N), 0, top * N, 0, active, (0, 0, 0, 0))]
    leaves = []
    while queue:
        l, r, u, v, d, active, fixed = queue.pop()
        assert d < 70
        E, B, C, G = fixed
        pay = l * G + u * B
        fe, fb, fc, fg = fixed
        more = []
        for e, b, c, g, t, base, ids in active:
            L = [e[i] * N + g[i] * l + (b[i] - base) * u for i in ids]
            H = [e[i] * N + g[i] * r + (b[i] - base) * v for i in ids]
            best = max(L)
            keep = [i for i, h in zip(ids, H) if h >= best - t]
            if len(keep) == 1:
                i = keep[0]
                fe += e[i]
                fb += b[i]
                fc += c[i]
                fg += g[i]
                E += e[i]
                B += b[i]
                C += c[i]
                G += g[i]
                pay += l * g[i] + u * b[i]
                continue
            more.append((e, b, c, g, t, base, keep))
            cut = max(H) - t
            must = [i for i, q in zip(ids, L) if q >= cut]
            if must:
                E += min(e[i] for i in must)
                B += min(b[i] for i in must)
                C += min(c[i] for i in must)
                G += max(g[i] for i in must)
                pay += max(l * g[i] + u * b[i] for i in must)
            else:
                may = [i for i, h in zip(ids, H) if h >= best]
                E += max(e[i] for i in may)
                B += max(b[i] for i in may)
                C += max(c[i] for i in may)
                G += min(g[i] for i in may)
                pay += min(l * g[i] + u * b[i] for i in may)
        fixed = (fe, fb, fc, fg)
        if E < f[0]:
            reason, gap = "E", F(f[0] - E, N)
        elif B < f[1]:
            reason, gap = "B", F(f[1] - B, N)
        elif C < f[2]:
            reason, gap = "C", F(f[2] - C, N)
        elif F(max(pay, l * G + u * f[1]), N * N) > P:
            reason, gap = "W", F(max(pay, l * G + u * f[1]), N * N) - P
        elif (r - l) * sx > (v - u) * sy:
            m = (l + r) // 2
            queue.extend(
                [(l, m, u, v, d + 1, more, fixed), (m, r, u, v, d + 1, more, fixed)]
            )
            continue
        else:
            m = (u + v) // 2
            queue.extend(
                [(l, r, u, m, d + 1, more, fixed), (l, r, m, v, d + 1, more, fixed)]
            )
            continue
        leaves.append([F(l, N), F(r, N), F(u, N), F(v, N), reason, gap])
    return leaves


def analysis(db, plans, out):
    data = get(db, NL)
    floors, cap, nom = baseline(data, plans[NL])
    # Sharpen the least expensive surviving payment bound in the verified partition.
    rows = read(out / "continuous_leaves.csv")
    bounds = sorted(
        (
            cap * F(12303, 10000) + F(p["residual_exact"]),
            [F(p[k]) for k in ("rate_low", "rate_high", "beta_low", "beta_high")],
        )
        for p in rows
        if p["reason"] == "W" and float(p["band"]) > 0
    )
    w, x, r, g, s, below, above = sharpen(data, floors, bounds[0][1])
    y = test(data, 0.22261803, 0)
    assert bounds[0][0] < w < y[3] < bounds[1][0]
    assert all(v >= t for v, t in zip(y, nom))
    assert above >= F(nom[1], N)
    assert (
        min(
            F(128 * floors[1], N),
            F(
                sum(
                    max(4 * k + z for k, z in zip(q, e)) - max(e)
                    for e, b, c, q, t, _ in data.values()
                ),
                N,
            ),
        )
        > w
    )
    vals = dict(
        cap=cap,
        W_inf=w,
        D_inf=w - cap,
        critical_rate=x,
        slope_ratio=r,
        gain=g,
        net_slope=s,
        B_in=below,
        B_out=above,
        second_bound=bounds[1][0],
        witness_gap=y[3] - w,
    )
    vals.update(
        zip(
            ["Greece_E", "Greece_B", "Greece_C", "Greece_balance"], greece(db, plans, x)
        )
    )
    data = get(db, "Romania")
    primary = [sum(items[k][0] for items in data.values()) for k in range(3)]
    primary[1] = F(19 * primary[1] + sum(max(v[1]) for v in data.values()), 20)
    f = [v - F(v, 100000000) for v in primary]
    for band, label in [(False, "exact"), (True, "band")]:
        root = first(data, f, F(7, 10), band)
        vals["Romania_" + label] = root
        vals["Romania_B_" + label] = F(
            test(data, 0.693744, 0, True, not band)[1] - f[1], N
        )
        # At the boundary the adverse response is still available.
        a, d = root.numerator, root.denominator
        total = 0
        for e, b, c, _, t, g in data.values():
            z = [(v * d + u * a) * N for v, u in zip(e, g)]
            lim = max(z) - (d * t if band else 0)
            total += min(b[i] for i in A if z[i] >= lim)
        assert total < f[1]
    with (out / "boundaries.csv").open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["quantity", "value", "exact"])
        for key, v in vals.items():
            writer.writerow([key, float(v), v])


def ranges():
    tests = {
        NL: [(10000000, 0, ".19", 256), (10000000, ".25", 8, 256)],
        "Belgium": [(25000000, ".19", 8, 512), (1700000, 0, ".18", 512)],
        "Slovenia": [(1700000, 0, ".25", 256), (16700000, 0, ".19", 256)],
    }
    # D <= 9 million leaves less than $700,000 besides NL. If only three
    # rates are allowed, Belgium, Italy and Denmark must share a low rate.
    # Prove their combined shortfall is too large on every subinterval.
    joint = {
        "Belgium": [
            (0, ".1809", 700),
            (".1809", ".18105", 345),
            (".18105", ".1811", 175),
        ],
        "Italy": [
            (".19", 8, 700),
            (".1809", ".18105", 215),
            (".18105", ".1811", 280),
            (".1811", ".19", 410),
        ],
        "Denmark": [
            (".19", 8, 700),
            (".1809", ".18105", 165),
            (".18105", ".1811", 280),
            (".1811", ".19", 295),
        ],
    }
    for key, rows in joint.items():
        top = {"Belgium": 512, "Italy": 64, "Denmark": 128}[key]
        tests.setdefault(key, []).extend((b * 1000, l, h, top) for l, h, b in rows)

    for name, pairs, top in [
        ("Belgium", [(".18475", 8)], 512),
        ("Slovenia", [(0, ".26")], 128),
        ("Greece", [(0, ".18475"), (".26", 8)], 2048),
    ]:
        tests.setdefault(name, []).extend((0, l, h, top) for l, h in pairs)
    tests[NL].extend(
        [(8308000, 0, ".2226100001", 128), (8308000, ".2226299999", 8, 128)]
    )
    return tests


def certify_country(args):
    db, plan, cases = args
    name = plan["country"]
    with sqlite3.connect(db) as con:
        data = get(con, name)
    floors, cap, _ = baseline(data, plan)
    return [[name, *case, *box] for case in cases
            for box in exclude(data, floors, cap, *case)]


def certify(args):
    db, plan, case = args
    name = plan["country"]
    with sqlite3.connect(db) as con:
        data = get(con, name)
    floors, cap, _ = baseline(data, plan)
    return [[name, *case, *box] for box in exclude(data, floors, cap, *case)]


if __name__ == "__main__":
    db, schedule, out = map(Path, sys.argv[1:4])
    plans = {r["country"]: r for r in read(schedule)}
    with sqlite3.connect(db) as con:
        analysis(con, plans, out)
    if len(sys.argv) > 4:
        tasks = [(db, plans[n], t) for n, tests in ranges().items() for t in tests]
        with (
            ProcessPoolExecutor(int(sys.argv[4])) as pool,
            (out / "strips.csv").open("w", newline="") as f,
        ):
            w = csv.writer(f)
            w.writerow(
                "country allowance left right top rate_low rate_high beta_low beta_high reason residual_exact".split()
            )
            for block in pool.map(certify, tasks):
                w.writerows(block)

        if "--four-claimants" in sys.argv[5:]:
            from verify_strips import CASES, FIELDS
            groups = {}
            for name, extra, left, right, top, _ in CASES:
                groups.setdefault(name, []).append((extra, left, right, top))
            jobs = [(db, plans[name], cases) for name, cases in groups.items()]
            with (ProcessPoolExecutor(int(sys.argv[4])) as pool,
                  (out / "four_claimants.csv").open("w", newline="") as f):
                writer = csv.writer(f)
                writer.writerow(FIELDS)
                for block in pool.map(certify_country, jobs):
                    writer.writerows(block)
