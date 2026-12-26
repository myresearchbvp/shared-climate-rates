"""Follow the original paid cohort, vary the contract and perturb fixed offers."""

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from domain import read
from pathlib import Path
from fractions import Fraction as F
import numpy as np
import csv, math, sqlite3, sys

db, schedule, policy, out = map(Path, sys.argv[1:5])


def dump(n, rows):
    with (out / (n + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


conn = sqlite3.connect(db)
a = read(schedule)
pol = read(policy)
nat = {r["country"]: r for r in read(out / "national.csv")}
by = {}
tbl = []
valid = []
stress = []
ind = []
cohorts = []
for r in pol:
    if (
        r["objective"] == "W"
        and float(r["share"]) == 1
        and float(r["low"]) == 0.18
        and float(r["high"]) == 0.27
    ):
        by[r["country"], r["rule"], r["assignment"], int(r["K"])] = r


def n(x):
    return int(x.sum())


def tot(x):
    return math.fsum(x)


for row in a:
    name = row["country"]
    o = float(row["lambda_climate"])
    b0 = float(row["beta_B"])
    arr = np.array(
        conn.execute(
            "select sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e,carbon,grazing_methane,forestry_value,grazing_value,cropland_value,transition_cost from value where country=? order by sdu,scenario_id",
            (name,),
        ).fetchall()
    ).reshape(-1, 13, 11)
    assert np.isfinite(arr).all()
    id, code, E, B, C, H, M, fr, gr, cr, tr = arr.transpose(2, 0, 1)
    assert (
        (code == np.arange(13)).all()
        and (id == id[:, [0]]).all()
        and len(set(id[:, 0])) == len(id)
    )
    A = np.maximum(C - C[:, [0]], 0)
    L = B < B[:, [0]]
    G = np.where(L, 0.0, A)
    R = np.arange(len(E))
    E0, B0, C0 = map(lambda x: tot(x[:, 0]), [E, B, C])
    B5 = B0 + 0.05 * (tot(B.max(1)) - B0)
    valid.append(
        dict(
            country=name,
            units=len(E),
            values=E.size,
            errE=np.abs(E - (fr + gr + cr - tr)).max(),
            errC=np.abs(C - (44 / 12 * H - 0.02 * M)).max(),
            minB=B.min(),
            zeroB0=n(B[:, 0] == 0),
            errE0=abs(E0 - float(row["E_floor"])),
            errB5=abs(B5 - float(row["B_floor"])),
            errC0=abs(C0 - float(row["C20_floor"])),
        )
    )

    def solve(l, b, g, band=0.0001, change=0):
        e = E + change
        pay = l * g + b * B
        # Extended precision with exact fallback for possible nontrivial ties and band boundaries.
        T = np.longdouble(l) * g.astype(np.longdouble) + np.longdouble(b) * B.astype(
            np.longdouble
        )
        U = T + e
        y = U.argmax(1)
        X = (R, y)
        diff = U[X][:, None] - U
        D = np.longdouble(band) * np.maximum(1, abs(e).max(1))
        m = diff <= D[:, None]
        fuzz = 64 * np.finfo(np.longdouble).eps * np.maximum(1, (abs(e) + T).max(1))
        same = (
            (e == e[X][:, None])
            & ((g == g[X][:, None]) | (l == 0))
            & ((B == B[X][:, None]) | (b == 0))
        )
        danger = ((diff <= fuzz[:, None]) & ~same) | (
            abs(diff - D[:, None]) <= fuzz[:, None]
        )
        for i in np.where(danger.any(1))[0]:
            v = [F(x) + F(l) * F(z) + F(b) * F(k) for x, z, k in zip(e[i], g[i], B[i])]
            y[i] = v.index(max(v))
            d = F(band) * max(1, max(abs(F(u)) for u in e[i]))
            m[i] = [max(v) - u <= d for u in v]

        def low(z):
            return tot(np.where(m, z, np.inf).min(1))

        loss = L[X]
        paid = (g[X] > 0) & (l > 0)
        pl = paid & loss
        z = dict(
            E=tot(e[X]),
            B=tot(B[X]),
            C20=tot(C[X]),
            T=tot(T[X]),
            W=tot(np.where(m, T, 0).max(1)),
            Emin=low(e),
            Bmin=low(B),
            Cmin=low(C),
            losses=n(loss),
            lo=n((L | ~m).all(1)),
            hi=n((L & m).any(1)),
            paid=n(paid),
            paid_loss=n(pl),
            loss1=n(paid & (B[X] < 0.99 * B[:, 0])),
            loss5=n(paid & (B[X] < 0.95 * B[:, 0])),
            climate=l * tot(g[X]),
            on_loss=l * tot(g[X][pl]),
            relative_loss_sum=tot(
                np.maximum(0, B[:, 0] - B[X]) / np.where(B[:, 0] == 0, 1, B[:, 0])
            ),
            gross_loss=tot(np.maximum(0, B[:, 0] - B[X])),
            gross_loss_pct=100 * tot(np.maximum(0, B[:, 0] - B[X])) / B0,
        )
        return y, m, z

    yo, mo, zo = solve(o, b0, A)
    yg, mg, zg = solve(o, b0, G)
    cap = zo["W"]
    floors = np.array([E0, zo["Bmin"], zo["Cmin"]])

    def gap(z):
        return (
            np.array([z[i] for i in ("Emin", "Bmin", "Cmin")])
            - floors
            + 1e-8 * np.maximum(1, abs(floors))
        )

    labels = [
        ("posted", o, b0, A, None),
        ("screen", o, b0, G, None),
        ("no_climate", 0.0, b0, G, None),
        ("no_transfers", 0.0, 0.0, G, None),
    ]
    for label, rule, ass, k in [
        ("O19", "original", "flexible", 19),
        ("OF19", "original", "fixed", 19),
        ("L21", "local", "fixed", 21),
        ("L19", "local", "flexible", 19),
        ("L20", "local", "flexible", 20),
        ("L5", "local", "flexible", 19),
    ]:
        r = nat[name] if label == "L5" else by[name, rule, ass, k]
        labels.append(
            (
                label,
                float(r["rate"]),
                float(r["beta"]),
                A if rule == "original" else G,
                r,
            )
        )
    P = L & (A > 0)
    po = P[R, yo]
    old = L[R, yo]
    ch = yo != yg
    # Compare stored scores exactly at the strict five-percent boundary.
    paid = po & (o > 0)
    severe = np.zeros(len(yo), dtype=bool)
    for i in np.flatnonzero(paid):
        severe[i] = 20 * F(float(B[i, yo[i]])) < 19 * F(float(B[i, 0]))
    restored = B[R, yg] >= B[:, 0]
    for group, mask in (("paid_loss", paid), ("loss_over_5_percent", severe)):
        cohorts.append(dict(country=name, group=group, units=n(mask),
                            changed=n(mask & ch), recovered=n(mask & restored)))
    data = {}
    for label, l, b, g, r in labels:
        y, m, z = solve(l, b, g)
        data[label] = (y, m, z)
        loss = L[R, y]
        if r:
            for key in ("E", "B", "C20", "T", "W", "Emin", "Bmin", "Cmin"):
                assert abs(z[key] - float(r[key])) < 0.00002, (
                    name,
                    label,
                    key,
                    z[key],
                    r[key],
                )
            assert min(gap(z)) >= -1e-6
        tbl.append(
            dict(
                country=name,
                offer=label,
                rate=l,
                beta=b,
                cap=cap,
                D=max(0, z["W"] - cap),
                S=max(0, cap - z["W"]),
                **z,
                recovered=n(old & ~loss),
                new=n(~old & loss),
                recovered_paid=n(po & ~loss),
                changed=n(yo != y),
                E_margin=gap(z)[0],
                B_margin=gap(z)[1],
                C_margin=gap(z)[2],
            )
        )
        if label == "L20":
            for test, band, delta in [
                ("wide", 0.00011, 0),
                ("double", 0.0002, 0),
                ("crop+1%", 0.0001, cr * 0.01),
                ("crop-1%", 0.0001, -cr * 0.01),
            ]:
                yt, mt, zt = solve(l, b, g, band, delta)
                # Posted nominal targets and original spending caps fixed. Production revalued also for reference use.
                gg = gap(zt)
                if type(delta) != int:
                    gg[0] -= tot(delta[:, 0]) * (1 - 1e-8)
                stress.append(
                    dict(
                        country=name,
                        offer=label,
                        test=test,
                        losses=zt["losses"],
                        paid_loss=zt["paid_loss"],
                        E_margin=gg[0],
                        B_margin=gg[1],
                        C_margin=gg[2],
                        W=zt["W"],
                        D=max(0, zt["W"] - cap),
                    )
                )
    y0, m0, z0 = data["no_climate"]
    yn, mn, zn = data["no_transfers"]
    mnP = (~mo | P).all(1)
    mxP = (mo & P).any(1)
    ind.append(
        dict(
            country=name,
            paid=n(po),
            changed=n(ch),
            persistent=n(po & L[R, yg]),
            worse=n(ch & (B[R, yg] < B[R, yo])),
            better=n(ch & (B[R, yg] > B[R, yo])),
            upC=n(ch & (C[R, yg] > C[R, yo])),
            pmin=n(mnP),
            pmax=n(mxP),
            persist_min=n(mnP & (L | ~mg).all(1)),
            persist_max=n(mxP & (L & mg).any(1)),
            recover_min=n(mnP & (~L | ~mg).all(1)),
            recover_max=n(mxP & (~L & mg).any(1)),
            loss_if_no_climate=n(po & L[R, y0]),
            loss_if_no_program=n(po & L[R, yn]),
            same_if_no_climate=n(po & (yo == y0)),
            same_if_no_program=n(po & (yo == yn)),
            must_lose_no_climate=n(po & (L | ~m0).all(1)),
            must_lose_no_program=n(po & (L | ~mn).all(1)),
            score_higher_no_climate=n(po & (B[R, y0] > B[R, yo])),
            score_lower_no_climate=n(po & (B[R, y0] < B[R, yo])),
            same_B_no_climate=n(po & (B[R, y0] == B[R, yo])),
        )
    )

assert sum(r["values"] for r in valid) == 13 * sum(r["units"] for r in valid)
assert sum(r["zeroB0"] for r in valid) == 1
for col in ["errE", "errC", "errE0", "errB5", "errC0"]:
    assert max(r[col] for r in valid) < 0.0001
for name_, rows in [("outcomes", tbl), ("stress", stress), ("cohort", ind)]:
    dump(name_, rows)
base = [row for row in tbl if row["offer"] == "L20"]
d = math.fsum(r["D"] for r in base)
s = math.fsum(r["S"] for r in base)
contributors = sorted(base, key=lambda r: -r["S"])
pool = []
for k in (0, 1, 2, 5):
    missing = math.fsum(r["S"] for r in contributors[:k])
    pool.append(
        dict(
            excluded="|".join(r["country"] for r in contributors[:k]),
            D=d,
            S=s - missing,
            excluded_percent=100 * missing / s,
            required_percent=100 * d / (s - missing),
            buffer=0.0057 * (s - missing) - d,
        )
    )
dump("pool", pool)
for group in ("paid_loss", "loss_over_5_percent"):
    rows = [r for r in cohorts if r["group"] == group]
    cohorts.append(dict(country="Total", group=group,
                        **{k: sum(r[k] for r in rows) for k in ("units", "changed", "recovered")}))
dump("loss_cohorts", cohorts)
conn.close()
