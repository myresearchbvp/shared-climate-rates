"""Recompute the cost of local safeguards and national spending limits."""

import argparse
import csv
import gzip
import hashlib
import itertools
import multiprocessing
import os
from collections import defaultdict
from fractions import Fraction as Q
import math
from pathlib import Path
import shutil
import sqlite3
import tempfile
import time

import numpy as np
import continuous_beta as cb

ROOT = Path(__file__).resolve().parents[1]
MAIN = (.18, .27)
PAIRS = tuple(itertools.product((.17, .18), (.27, .30, .35)))
SHARES = (0, .5, .9, .95, .99, .995, .999, .9992, 1)
RULES = ("original", "local", "strict", "loss1", "loss5")
BAND = Q(1e-4)
ZERO = Q(0)


def eligibility(inputs, rule):
    """Only eligibility for the climate component changes."""
    arrays, ints, p = inputs
    if rule == "original":
        return inputs
    B = arrays[1]
    ref = B[:, [0]]
    eligible = B > ref if rule == "strict" else B >= ref * {
        "local": 1., "loss1": .99, "loss5": .95
    }[rule]
    A = np.where(eligible, arrays[3], 0.)
    a = [[x if ok else 0 for x, ok in zip(row, mask)]
         for row, mask in zip(ints[3], eligible)]
    return arrays[:3] + [A], ints[:3] + [a], p


def exposure(prepared, rate, beta, incidence=False):
    """Evaluate the largest transfer among admissible choices, unit by unit."""
    _, (e, b, _, a), p = prepared
    l, r = Q(rate), Q(beta)
    den = math.lcm(l.denominator, r.denominator)
    u, v = int(l * den), int(r * den)
    total = paid = losses = losses1 = losses5 = minimum = maximum = loss_pay = 0
    for ei, bi, ai in zip(e, b, a):
        T = [u*x + v*y for x, y in zip(ai, bi)]
        U = [den*x + y for x, y in zip(ei, T)]
        tol = BAND.numerator * den * max(1 << p, max(map(abs, ei)))
        top = max(U)
        allow = [j for j, x in enumerate(U) if (top-x)*BAND.denominator <= tol]
        total += max(T[j] for j in allow)
        if incidence:
            s = U.index(top)
            paid += ai[s] > 0
            if ai[s] > 0 and bi[s] < bi[0]:
                losses += 1
                losses1 += 100*bi[s] < 99*bi[0]
                losses5 += 100*bi[s] < 95*bi[0]
                loss_pay += u * ai[s]
            hit = [ai[j] > 0 and bi[j] < bi[0] for j in allow]
            minimum += all(hit)
            maximum += any(hit)
    W = Q(total, den << p)
    if not incidence:
        return W
    return W, dict(units=len(e), paid=paid, losses=losses,
                   min_losses=minimum, max_losses=maximum, losses1=losses1,
                   losses5=losses5, loss_payment=Q(loss_pay, den << p))


def transfer_crossings(events, b, a, l):
    """Add switches in the highest transfer over actions admitted together."""
    spans = [[] for _ in b]
    ends = {}
    for q, changes in events.items():
        for i, j, kind, sign in changes:
            if kind == 1:
                if sign > 0:
                    spans[i].append((j, q))
                else:
                    ends[i, j] = q
    count = 0
    for i, choices in enumerate(spans):
        for (j, x), (k, y) in itertools.combinations(choices, 2):
            # T_j = T_k at l*(a_j-a_k)/(b_k-b_j). Equal slopes never switch.
            da, db = a[i][j]-a[i][k], b[i][k]-b[i][j]
            if da * db <= 0:
                continue
            q = Q(l.numerator*da, l.denominator*db)
            if (q > x and q > y and
                    ((i, j) not in ends or q < ends[i, j]) and
                    ((i, k) not in ends or q < ends[i, k])):
                events[q].append((i, j, 2, 1))
                count += 1
    return count


def sweep(prepared, rate, targets):
    """Exact T and W infima over positive beta, including all singletons."""
    _, ints, p = prepared
    e, b, c, a = ints
    scale = 1 << p
    l = Q(rate)
    events = cb.intervals(ints, p, rate)[0]
    crossings = transfer_crossings(events, b, a, l)
    ordered = cb.ordered_events(events)
    assert ordered[0][0] == 0
    # Totals for minimum E, B, C, then A and B of the two transfer lines.
    total = [0]*7
    rows = [[0]*7 for _ in e]
    masks = [[0]*len(e) for _ in range(2)]
    best = {k: {} for k in targets}
    floors = {k: [math.ceil(Q(cb.floor_effective(float(x))) * scale)
                  for x in t] for k, t in targets.items()}
    counts = {k: [0, 0] for k in targets}

    def update(changes, sign, u, v):
        changed = set()
        for i, j, kind, direction in changes:
            if sign == direction:
                changed.add(i)
                if kind < 2:
                    if sign == 1:
                        masks[kind][i] |= 1 << j
                    else:
                        masks[kind][i] &= ~(1 << j)
        for i in changed:
            cm, bm = masks[0][i], masks[1][i]
            assert cm and bm and cm & bm == cm
            s = (cm & -cm).bit_length()-1
            ei, bi, ci, ai = e[i], b[i], c[i], a[i]
            j = (bm & -bm).bit_length() - 1
            em, bm_min, cm_min = ei[j], bi[j], ci[j]
            z = j
            rest = bm & (bm - 1)
            if rest:
                payment = u*ai[j] + v*bi[j]
                while rest:
                    j = (rest & -rest).bit_length() - 1
                    rest &= rest - 1
                    em = min(em, ei[j])
                    bm_min = min(bm_min, bi[j])
                    cm_min = min(cm_min, ci[j])
                    value = u*ai[j] + v*bi[j]
                    if value > payment or (value == payment and bi[j] > bi[z]):
                        payment, z = value, j
            row = [em, bm_min, cm_min, ai[s], bi[s], ai[z], bi[z]]
            for j in range(7):
                total[j] += row[j] - rows[i][j]
            rows[i] = row

    def record(left, right, point, u, v, den):
        eligible = [k for k, (E, B, C) in floors.items()
                    if total[0] >= E and total[1] >= B and total[2] >= C]
        if not eligible:
            return
        assert total[1] > 0
        for k in eligible:
            counts[k][0 if point else 1] += 1
        T = u*total[3] + v*total[4]
        W = u*total[5] + v*total[6]
        assert W >= T
        for name, num in (("T", T), ("W", W)):
            selected = None
            for k in eligible:
                old = best[k].get(name)
                if old:
                    d = num*old["value"].denominator - den*old["value"].numerator
                    if d > 0 or (d == 0 and (old["point"] or not point)):
                        continue
                if selected is None:
                    selected = dict(value=Q(num, den), left=left, right=right,
                                    point=point, sums=tuple(total))
                best[k][name] = selected

    for idx, (x, changes) in enumerate(ordered):
        y = ordered[idx+1][0] if idx+1 < len(ordered) else None
        u = l.numerator * x.denominator
        v = x.numerator * l.denominator
        den = l.denominator * x.denominator * scale
        update(changes, 1, u, v)
        if x:
            record(x, x, True, u, v, den)
        update(changes, -1, u, v)
        record(x, y, False, u, v, den)
    return best, counts, len(ordered), crossings


def probes(best):
    """Use a stored binary64 rate safely inside each minimizing interval."""
    x, y = best["left"], best["right"]
    if best["point"]:
        yield x
    else:
        for i in range(13, 5, -1):
            t = Q(float(x + max(1, x)*Q(1, 10**i)))
            if t > x and (y is None or t < y):
                yield t
        t = Q(float((x+y)/2 if y is not None else x+1))
        if t > x and (y is None or t < y):
            yield t


def check_point(prepared, rate, beta, targets):
    replay = cb.evaluate(*prepared, rate, beta, targets)
    E, B, C = map(Q, replay["floors_exact"])
    a = {name: Q(x) for name, x in replay["accounts_exact"].items()}
    row = dict(beta=float(beta), beta_exact=str(beta), E=a["E"], B=a["B"],
               C20=a["C"], T=a["T"], W=exposure(prepared, rate, beta),
               Emin=E, Bmin=B, Cmin=C)
    assert row["W"] >= row["T"]
    return replay, row


def verify_candidate(prepared, rate, objective, best, targets, key, evaluated):
    _, _, p = prepared
    a, b = best["sums"][3:5] if objective == "T" else best["sums"][5:]
    for beta in probes(best):
        if beta not in evaluated:
            evaluated[beta] = check_point(prepared, rate, beta, targets)
        replay, row = evaluated[beta]
        assert replay["exact_pass"][key]
        assert row[objective] == (Q(rate)*a + beta*b)/(1 << p)
        assert [row[f] for f in ("Emin", "Bmin", "Cmin")] == [
            Q(x, 1 << p) for x in best["sums"][:3]]
        if replay["guarded_pass"][key] and replay["stored_float_same_allocation"]:
            assert row[objective] >= best["value"]
            return row
    raise ArithmeticError(f"No guarded witness for {rate}, {key}, {objective}")


def country_analysis(job):
    country, dbpath, base, anchor, mode = job
    with sqlite3.connect(dbpath.as_uri() + "?mode=ro", uri=True) as db:
        raw = np.asarray(db.execute(
            "SELECT net_econ_value,biodiversity,net_ghg_co2e FROM value "
            "WHERE country=? ORDER BY sdu,scenario_id", (country,)
        ).fetchall(), float).reshape(-1, 13, 3)
    assert len(raw) == int(base["n_sdu"])
    source = cb.exact_arrays(raw)
    E0, B0, Bmax, C0 = [float(base[k]) for k in ("E0", "B0", "Bmax", "C0")]
    B5 = B0 + .05*(Bmax-B0)
    regional, beta = float(anchor["rate"]), float(anchor["beta"])
    region = MAIN.index(regional)
    refs = {}
    for ref in sorted({pair[region] for pair in PAIRS}):
        ev = cb.evaluate(*source, ref, Q(beta), {"basic": (E0, B5, C0)})
        assert ev["guarded_pass"]["basic"] and ev["exact_pass"]["basic"]
        cap, info = exposure(source, ref, beta, True)
        a = {k: Q(v) for k, v in ev["accounts_exact"].items()}
        g = list(map(Q, ev["floors_exact"]))
        if ref == regional:
            assert abs(float(a["T"])-float(anchor["transfer"])) < .001
            for name, val in zip(("Emin", "Bmin", "Cmin"), g):
                assert math.isclose(float(anchor[name]), float(val), rel_tol=1e-13)
        refs[ref] = dict(country=country, regional=ref, beta=beta,
                         E0=E0, B0=B0, Bmax=Bmax, C0=C0, B5=B5,
                         E=a["E"], B=a["B"], C20=a["C"], T=a["T"],
                         climate=Q(ref)*a["A"], cap=cap, Emin=g[0],
                         Bmin=g[1], Cmin=g[2], **info)
    options = []
    for rule in RULES if mode == "all" else RULES[:2]:
        inputs = eligibility(source, rule)
        pairs = PAIRS if rule == "local" and mode == "all" else (MAIN,)
        for rate in sorted(set(itertools.chain(*pairs))):
            targets = {}
            for pair in pairs:
                if rate not in pair:
                    continue
                ref = pair[region]
                B, C = (float(refs[ref][k]) for k in ("Bmin", "Cmin"))
                if ref == regional:
                    B, C = float(anchor["Bmin"]), float(anchor["Cmin"])
                shares = SHARES if pair == MAIN and rule in RULES[:2] else (0, 1)
                for share in shares:
                    targets[ref, share] = (E0, B5+share*(B-B5), C0+share*(C-C0))
            if rule == "local" and rate == regional:
                ev, row = check_point(inputs, rate, Q(beta), targets)
                for name in ("E", "B", "C20", "T", "W", "Emin", "Bmin", "Cmin"):
                    refs[regional]["local_"+name] = row[name]
                for share, label in ((0, "primary"), (1, "full")):
                    refs[regional]["local_"+label] = int(ev["exact_pass"][regional, share])
            best, counts, points, switches = sweep(inputs, rate, targets)
            z, zero_row = check_point(inputs, rate, ZERO, targets)
            evaluated = {}
            for key, floor in targets.items():
                ref, share = key
                header = dict(rule=rule, share=share, country=country,
                              regional=ref, rate=rate, cap=refs[ref]["cap"],
                              E_floor=E0, B_floor=floor[1], C_floor=floor[2])
                assert z["exact_pass"][key] == z["guarded_pass"][key]
                for objective in ("T", "W"):
                    ok = z["exact_pass"][key]
                    options.append(dict(**header, positive=0, objective=objective,
                                        feasible=int(ok), **zero_row,
                                        infimum=zero_row[objective] if ok else None,
                                        attained=1 if ok else None, left="0", right="0",
                                        points=1, open_cells=0, crossings=0,
                                        feasible_points=int(ok), feasible_cells=0))
                    opt = best[key].get(objective)
                    replay = verify_candidate(inputs, rate, objective, opt, targets,
                                              key, evaluated) if opt else {}
                    options.append(dict(**header, positive=1, objective=objective,
                                        feasible=int(bool(opt)), **replay,
                                        infimum=opt["value"] if opt else None,
                                        attained=int(opt["point"]) if opt else None,
                                        left=str(opt["left"]) if opt else "",
                                        right=str(opt["right"]) if opt else "",
                                        points=points-1, open_cells=points, crossings=switches,
                                        feasible_points=counts[key][0], feasible_cells=counts[key][1]))
    return list(refs.values()), options


def costs(row, objective):
    """Return infimum, nonattainment flag and a tie breaker."""
    value, cap = row["infimum"], row["cap"]
    if objective == "raise":
        return max(ZERO, value-cap), int(value >= cap and not row["attained"]), value
    return value, 1-row["attained"], row["W"] if objective == "T" else row["T"]


def minimize(pool, pair, objective):
    """Select one option per country and use both rates at each feasible K."""
    dp = {(0, 0): ((ZERO, 0, ZERO), [])}
    for country in sorted(pool):
        choices = {}
        for r in pool[country]:
            if r["objective"] != ("T" if objective == "T" else "W"):
                continue
            v, missing, other = costs(r, objective)
            bit = 1 << pair.index(r["rate"])
            for (mask, count), ((s, flag, aux), path) in dp.items():
                key = (mask | bit, count+r["positive"])
                score = (s+v, flag+missing, aux+other)
                if key not in choices or score < choices[key][0]:
                    choices[key] = (score, path + [r])
        dp = choices
    return {k: item for (mask, k), item in sorted(dp.items()) if mask == 3}


def summarize(options, countries, mode):
    frontier, policies, national = [], [], []
    groups = defaultdict(lambda: defaultdict(list))
    for row in options:
        if not row["feasible"]:
            continue
        for pair in PAIRS if row["rule"] == "local" and mode == "all" else (MAIN,):
            if pair != MAIN and row["share"] not in (0, 1):
                continue
            if row["rate"] in pair and row["regional"] in pair:
                key = row["rule"], pair, row["share"]
                groups[key][row["country"]].append(row)
    for (rule, pair, share), subset in sorted(groups.items()):
        assert set(subset) == set(countries)
        case = dict(rule=rule, low=pair[0], high=pair[1], share=share)
        for fixed in (True, False):
            case["assignment"] = "fixed" if fixed else "flexible"
            pool = {k: [r for r in subset[k] if not fixed or r["rate"] == r["regional"]]
                    for k in countries}
            cheapest, forced = [], []
            for name in countries:
                candidates = [r for r in pool[name] if r["objective"] == "W"]
                rec = min(candidates, key=lambda x: (costs(x, "W"), x["positive"]))
                cheapest.append(rec)
                deficit = rec["infimum"] - rec["cap"]
                fails = deficit > 0 or (deficit == 0 and not rec["attained"])
                if fails:
                    forced.append(name)
                national.append(dict(
                    **case, country=name, regional=rec["regional"], rate=rec["rate"],
                    beta=rec["beta"], cap=rec["cap"], inf_W=rec["infimum"],
                    attained=rec["attained"], W=rec["W"], deficit=deficit,
                    infeasible_cap=int(fails),
                    min_status=min(r["positive"] for r in candidates)))
            for objective in ("T", "W", "raise"):
                results = minimize(pool, pair, objective)
                assert results
                for k, ((infimum, missing, _), path) in results.items():
                    assert len(path) == 23 and sum(r["positive"] for r in path) == k
                    assert set(r["rate"] for r in path) == set(pair)
                    header = dict(**case, K=k, objective=objective)
                    totals = {f: sum(r[f] for r in path) for f in ("T", "W", "E", "C20", "cap")}
                    raise_sum = sum(max(ZERO, r["W"]-r["cap"]) for r in path)
                    achieved = raise_sum if objective == "raise" else totals[objective]
                    gap = achieved - infimum
                    assert gap >= 0
                    if missing == 0:
                        assert gap == 0
                    if objective == "W":
                        assert infimum <= totals["W"]
                    if objective == "T":
                        assert infimum <= totals["T"]
                    frontier.append(dict(**header, infimum=infimum, attained=int(missing == 0),
                                         **totals, raise_sum=raise_sum, gap=gap,
                                         over_cap=sum(r["W"] > r["cap"] for r in path),
                                         forced_caps=len(forced),
                                         reassigned=sum(r["rate"] != r["regional"] for r in path)))
                    for r in path:
                        value, failed, _ = costs(r, objective)
                        cols = {f: r[f] for f in (
                            "country", "regional", "rate", "positive", "beta",
                            "E", "B", "C20", "T", "W", "Emin", "Bmin", "Cmin", "cap")}
                        policies.append(dict(**header, **cols, infimum=value,
                                             attained=1-failed, raise_amount=max(ZERO, r["W"]-r["cap"])))
                if objective == "W":
                    # The countrywise optima choose both rates in these data.
                    assert min(s[0][0] for s in results.values()) == sum(r["infimum"] for r in cheapest)
                    assert min(results) == sum(min(r["positive"] for r in pool[c]) for c in countries)
    return frontier, policies, national


def write_csv(path, rows, exact=()):
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as file:
        out = csv.DictWriter(file, fieldnames=fields+[f+"_exact" for f in exact],
                             lineterminator="\n")
        out.writeheader()
        for row in rows:
            flat = {key: float(x) if isinstance(x, Q) else x for key, x in row.items()}
            for field in exact:
                flat[field+"_exact"] = str(row[field]) if row.get(field) is not None else ""
            out.writerow(flat)


def report(blocks, destination, mode):
    refs, options = [], []
    for a, b in sorted(blocks, key=lambda x: x[0][0]["country"]):
        refs.extend(a)
        options.extend(b)
    names = sorted({r["country"] for r in refs})
    assert len(names) == 23
    frontier, policies, national = summarize(options, names, mode)
    write_csv(destination/"reference.csv", refs, ("cap",))
    write_csv(destination/"options.csv", options, ("infimum",))
    write_csv(destination/"frontier.csv", frontier, ("infimum",))
    write_csv(destination/"policies.csv", policies)
    write_csv(destination/"country_caps.csv", national, ("inf_W",))
    print("Computed", len(frontier), "costs for", len(names), "countries.")


def extract(temp):
    parts = sorted((ROOT/"inputs").glob("eu23_coefficients.sqlite.gz.part*"))
    compressed = temp/"eu23.gz"
    with compressed.open("wb") as w:
        for part in parts:
            with part.open("rb") as f:
                shutil.copyfileobj(f, w)
    database = temp/"eu23.sqlite"
    with gzip.open(compressed, "rb") as g, database.open("wb") as f:
        shutil.copyfileobj(g, f)
    with database.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == cb.MATRIX_SHA
    return database


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True, help="A new directory")
    parser.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1))
    parser.add_argument("--main", action="store_true", help="Run only the main pair and two rules")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    mode = "main" if args.main else "all"
    anchors = {r["country"]: r for r in cb.read(ROOT/"data/controlled/candidate_accounts.csv")
               if r["id"] == r["anchor_id"]}
    base = {r["country"]: r for r in cb.read(ROOT/"certificates/Frozen_Baselines.csv")}
    assert set(anchors) == set(base) and sum(int(r["n_sdu"]) for r in base.values()) == 87644
    start = time.perf_counter()
    with tempfile.TemporaryDirectory() as tmp:
        dbpath = extract(Path(tmp).resolve())
        countries = sorted(anchors, key=lambda k: -int(base[k]["n_sdu"]))
        jobs = [(k, dbpath, base[k], anchors[k], mode) for k in countries]
        with multiprocessing.Pool(args.workers) as pool:
            blocks = []
            for i, block in enumerate(pool.imap_unordered(country_analysis, jobs), 1):
                blocks.append(block)
                if i % 5 == 0 or i == len(jobs):
                    print(f"{i} of {len(jobs)} countries complete.", flush=True)
    report(blocks, args.output, mode)
    print(f"Finished in {(time.perf_counter()-start)/60:.1f} minutes.")


if __name__ == "__main__":
    main()
