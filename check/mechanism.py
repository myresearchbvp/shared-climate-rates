"""Decompose Italy's change in guaranteed climate performance and local losses."""

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from domain import get, read, integer, baseline, N, A, Path, sys, sqlite3
from statistics import median
import csv

db, schedule, policy, out = map(Path, sys.argv[1:5])
with sqlite3.connect(db) as con:
    data = get(con, "Italy")
(p,) = [r for r in read(schedule) if r["country"] == "Italy"]
f, cap, nom = baseline(data, p)
(r,) = [
    r
    for r in read(policy)
    if r["country"] == "Italy"
    and r["rule"] == "local"
    and r["assignment"] == "flexible"
    and float(r["share"]) == 1
    and r["objective"] == "W"
    and float(r["low"]) == 0.18
    and float(r["high"]) == 0.27
    and int(r["K"]) == 20
]
b = float(r["beta"])


def responses(x, y, cost):
    for i, (e, z, c, g, t, _) in data.items():
        e = list(e)
        if i == 10614:
            e[1] -= integer(cost)
            assert -e[1] == max(map(abs, e))
            t = integer(0.0001) * (-e[1])
        a = [integer(x) * v for v in g]
        h = [integer(y) * v for v in z]
        p = [j + k for j, k in zip(a, h)]
        u = [q * N + v for q, v in zip(e, p)]
        w = u.index(max(u))
        sel = tuple(j for j in A if u[j] >= u[w] - t)
        yield (
            i,
            dict(
                w=w,
                R=sel,
                loss=z[w] < z[0],
                B=z[w],
                C=c[w],
                T=p[w],
                W=max(p[j] for j in sel),
                climate=a[w],
                Emin=min(e[j] for j in sel),
                Bmin=min(z[j] for j in sel),
                Cmin=min(c[j] for j in sel),
                gap=(u[2] - u[4] - t) / (N * N),
            ),
        )


results = {}
with (out / "italy_test.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(
        "rate beta cost_change climate supplement T W E_margin B_margin C_margin loss choice10614 set10614 excess10614".split()
    )
    for x, y, cost in [
        (0.27, 0, 0),
        (0.27, b, 0),
        (0.18, 0, 0),
        (0.18, b, 0),
        (0.18, b, 1),
        (0.18, 0.2773, 0),
        (0.18, 0.2773, 1),
    ]:
        m = results[x, y, cost] = dict(responses(x, y, cost))

        def total(k):
            return sum(r[k] for r in m.values())

        focus = m[10614]
        writer.writerow(
            [
                x,
                y,
                cost,
                total("climate") / N**2,
                (total("T") - total("climate")) / N**2,
                total("T") / N**2,
                total("W") / N**2,
                *[(total(k) - v) / N for k, v in zip(["Emin", "Bmin", "Cmin"], nom)],
                total("loss"),
                focus["w"],
                "|".join(map(str, focus["R"])),
                focus["gap"],
            ]
        )
H, L, U = results[0.27, 0, 0], results[0.18, 0, 0], results[0.18, b, 0]
assert [i for i in L if L[i]["Cmin"] != U[i]["Cmin"]] == [10614]
new = [i for i in H if U[i]["loss"] and not H[i]["loss"]]
severe = []
ties = 0
for i in new:
    e, z, c, *_ = data[i]
    assert z[0] > 0
    severe.append(100 * (z[0] - U[i]["B"]) / z[0])
    ties += U[i]["w"] == 5 and all(v[5] == v[9] for v in (e, z, c))
same = [i for i in H if H[i]["w"] == U[i]["w"] and H[i]["climate"] > 0]
assert all(H[i]["climate"] or not U[i]["climate"] for i in H)


def cut(keys):
    return sum(H[i]["climate"] - U[i]["climate"] for i in keys)


stats = dict(
    new=len(new),
    median=median(severe),
    above1=sum(x > 1 for x in severe),
    above5=sum(x > 5 for x in severe),
    maximum=max(severe),
    ties=ties,
    continuing_same=len(same),
    share=100 * cut(same) / cut(H),
    changed_sets=sum(L[i]["R"] != U[i]["R"] for i in L),
    changed_choices=sum(L[i]["w"] != U[i]["w"] for i in L),
)
with (out / "italy_loss.csv").open("w", newline="") as file:
    w = csv.DictWriter(file, fieldnames=stats)
    w.writeheader()
    w.writerow(stats)
