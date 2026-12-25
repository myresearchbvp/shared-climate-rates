"""Fixed national commitments, alternative payment bases and response scales."""

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from pathlib import Path
import csv, sqlite3, itertools, sys
from fractions import Fraction as Q
from concurrent.futures import ProcessPoolExecutor
import envelope as env
import bands
from domain import read

S, D = env.S, env.D


def job(args):
    db, row, width, rule = args
    name = row["country"]
    cap = Q(row["cap_exact"])
    floors = [env.effective(float(row[k])) for k in ["E0", "Bmin", "Cmin"]]
    con = sqlite3.connect(db)
    u = [
        [r[1:] for r in grp]
        for _, grp in itertools.groupby(
            con.execute(
                "select sdu,net_econ_value,biodiversity,net_ghg_co2e from value where country=? order by sdu,scenario_id",
                (name,),
            ),
            lambda r: r[0],
        )
    ]
    con.close()
    ret = []
    # For clipping, use slopes max(B-B0,0) in utility and transfers but restore raw scores for all outcome guarantees.
    if rule == "clip":

        def compile_one(rate):
            from collections import defaultdict

            series = defaultdict(lambda: [0] * 18)
            for unit in u:
                e, b, c, t, y, d = env.lines(
                    unit, env.integer(rate, D), "local", env.integer(width, D)
                )
                slopes = [max(0, a - b[0]) for a in b]
                data = (e, slopes, c, t, y, d)

                def res(a, p):
                    v, ids = env.respond(data, a, p)
                    return (v[0], min(b[i] for i in ids)) + v[2:]

                pts = env.breaks(data)
                left = (0,) * 9
                for lo, hi in zip(pts, pts[1:] + [None]):
                    at = res(lo.numerator, lo.denominator)
                    right = res(*env.interior(lo, hi))
                    if at != left or right != left:
                        env.add_event(series, lo, left, at, right)
                    left = right
            return series
    else:

        def compile_one(rate):
            return env.compile_country(u, rate, rule, env.integer(width, D))

    for rate in (0.18, 0.27):
        series = compile_one(rate)
        best = {}
        for x, h, z in env.cells(series):
            if any(z[i] < floors[i] for i in range(3)):
                continue
            for grid in [0, 100, 10000] if width == 0.0001 and rule == "local" else [0]:
                if grid:
                    if x == h:
                        if (x * grid / D).denominator > 1:
                            continue
                        a = x
                    else:
                        a = Q((int(x * grid / D) + 1) * D, grid)
                        if h is not None and a >= h:
                            continue
                else:
                    a = x
                positive = int(x != 0 or h != x)
                w = (z[5] + z[6] * a) / (S * D)
                v = (w, int(x != h and grid == 0 and z[6] > 0), a / D)
                if grid not in best or v < best[grid][:3]:
                    best[grid] = (*v, positive, z[:3])
        for grid, (w, op, a, k, mins) in best.items():
            ret.append(
                dict(
                    country=name,
                    rule=rule,
                    width=width,
                    grid=grid,
                    rate=rate,
                    beta=float(a),
                    positive=k,
                    W=float(w),
                    open=op,
                    cap=float(cap),
                    deficit=float(max(w - cap, 0)),
                    unaffordable=int(w > cap or (w == cap and op)),
                    marginE=(mins[0] - floors[0]) / S,
                    marginB=(mins[1] - floors[1]) / S,
                    marginC=(mins[2] - floors[2]) / S,
                )
            )
    return ret


old = env.lines


def scale_job(args):
    db, row, mode = args

    def redefined(records, lam, rule, width):
        e, b, c, t, y, d = old(records, lam, rule, width)
        scale = max(S, max(e)) if mode == "max_E" else max(S, abs(e[0]))
        return e, b, c, t, y, width * scale

    env.lines = redefined
    env.SHARES = (0, 1)
    try:
        return env.country_job(
            (db, row, (0.18, 0.27), ("local",), env.integer(0.0001, D))
        )

    finally:
        env.lines = old


if __name__ == "__main__":
    db, schedule, reference, out = map(Path, sys.argv[1:5])
    rs = [r for r in read(reference) if float(r["regional"]) in (0.18, 0.27)]
    assert len(rs) == 23
    with ProcessPoolExecutor(int(sys.argv[5])) as pool:
        rows = [
            z
            for block in pool.map(
                job,
                [
                    (db, r, width, rule)
                    for width, rule in [
                        (1e-4, "local"),
                        (0.00011, "local"),
                        (0.0002, "local"),
                        (0.0, "local"),
                        (1e-4, "clip"),
                        (0.00011, "original"),
                        (0.0002, "original"),
                    ]
                    for r in rs
                ],
            )
            for z in block
        ]
        with (out / "reoptimized.csv").open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=rows[0])
            w.writeheader()
            w.writerows(rows)
        totals = []
        for s in sorted({(x["rule"], x["width"], x["grid"]) for x in rows}):
            v = {}
            missing = []
            for r in rs:
                n = r["country"]
                cand = [
                    x
                    for x in rows
                    if (x["rule"], x["width"], x["grid"]) == s and x["country"] == n
                ]
                if not cand:
                    missing.append(n)
                else:
                    v[n] = min(cand, key=lambda q: (q["W"], q["open"]))
            if missing:
                totals.append((*s, "|".join(missing), *[""] * 7))
                continue
            d = sum(x["deficit"] for x in v.values())
            w = sum(x["W"] for x in v.values())
            surplus = sum(max(x["cap"] - x["W"], 0) for x in v.values())
            totals.append(
                (
                    *s,
                    "",
                    sum(x["positive"] for x in v.values()),
                    sum(x["unaffordable"] for x in v.values()),
                    d,
                    w,
                    surplus,
                    100 * d / surplus if surplus else "",
                    int(not any(x["open"] for x in v.values())),
                )
            )
        env.write_csv(
            out / "fixed_targets.csv",
            "rule width grid missing K countries D W S percent attained_W",
            totals,
        )
        data = {
            mode: list(pool.map(scale_job, [(db, r, mode) for r in read(schedule)]))
            for mode in ("max_E", "abs_E0")
        }
        env.write_csv(
            out / "scale_national.csv",
            "scale assignment country regional cap feasible smallest_positive rate positive W attained net forced lower upper exact",
            bands.national_rows(data),
        )
        env.write_csv(
            out / "scale_total.csv",
            "scale assignment cap feasible missing K W attained D D_attained constrained countries",
            bands.summary_rows(data),
        )
