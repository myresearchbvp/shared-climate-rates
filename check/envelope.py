"""Recompute the payment frontier with upper envelopes, using only the standard library."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from argparse import ArgumentParser
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
import csv
import sqlite3

# Outcomes and gains are binary64 values. The code checks the common scale.
S = 2 ** 180
D = 2 ** 80
SHARES = (0, .5, .9, .95, .99, .995, .999, .9992, 1)
BAND = 1e-4
TOL = 1e-8


def integer(x, scale=S):
    n, d = x.as_integer_ratio()
    if scale % d:
        raise ValueError("Increase the common power of two")
    return n * (scale // d)


def hull(y, b, indices):
    """Upper envelope of y[i] + b[i] x, in order of increasing slope."""
    best = {}
    for i in indices:
        if b[i] not in best or y[i] > y[best[b[i]]]:
            best[b[i]] = i
    stack = []
    for slope in sorted(best):
        i = best[slope]
        while stack:
            start, j = stack[-1]
            n, d = y[j] - y[i], b[i] - b[j]
            if start is None or n * start.denominator > d * start.numerator:
                break
            stack.pop()
        stack.append((Q(n, d) if stack else None, i))
    return stack


def lines(records, lam, rule, width):
    e, b, c, t = [], [], [], []
    for ei, bi, ci in records:
        e.append(integer(ei))
        b.append(integer(bi))
        c.append(integer(ci))
        eligible = rule == 'original' or bi >= records[0][1]
        gain = max(0., ci - records[0][2]) if eligible else 0.
        t.append(lam * integer(gain))
    y = [u * D + v for u, v in zip(e, t)]
    return e, b, c, t, y, width * max(S, max(map(abs,e)))


def respond(data, num, den):
    """Direct comparison of all actions at x = num/den, with x = beta D."""
    e, b, c, t, y, band = data
    utility = [a * den + k * num for a, k in zip(y, b)]
    best = max(utility)
    canonical = utility.index(best)
    cut = best - band * den
    eligible = [i for i, u in enumerate(utility) if u >= cut]
    worst = max(eligible, key=lambda i: t[i] * den + b[i] * num)
    values = (min(e[i] for i in eligible), min(b[i] for i in eligible),
              min(c[i] for i in eligible), t[canonical], b[canonical],
              t[worst], b[worst], e[canonical], c[canonical])
    return values, eligible


def interior(lo, hi):
    # A mediant lies strictly inside an open interval.
    if hi is None:
        return lo.numerator + lo.denominator, lo.denominator
    return lo.numerator + hi.numerator, lo.denominator + hi.denominator


def breaks(data):
    """Find utility knots, intersections with the lower edge of the band
    and knots in the restricted upper envelope of payments."""
    e, b, c, t, y, band = data
    stack = hull(y, b, range(len(y)))
    points = {Q(0)}
    for j, (lo, i) in enumerate(stack):
        hi = stack[j+1][0] if j+1 < len(stack) else None
        if hi is not None and hi <= 0:
            continue
        lo = max(lo or Q(0), Q(0))
        points.add(lo)
        for k in range(len(y)):
            d = b[k] - b[i]
            if not d:
                continue
            n = y[i] - y[k] - band
            if d < 0:
                n, d = -n, -d
            if n * lo.denominator <= lo.numerator * d:
                continue
            if hi is None or n * hi.denominator < hi.numerator * d:
                points.add(Q(n,d))
    knots = sorted(points)
    for lo, hi in zip(knots, knots[1:] + [None]):
        num, den = interior(lo, hi)
        utility = [a * den + k * num for a, k in zip(y, b)]
        cut = max(utility) - band * den
        eligible = [i for i, value in enumerate(utility) if value >= cut]
        if len(eligible) > 1:
            for x, _ in hull(t, b, eligible)[1:]:
                if x > lo and (hi is None or x < hi):
                    points.add(x)
    return sorted(points)


def add_event(series, x, left, at, right):
    delta = series[x]
    for j in range(9):
        delta[j] += at[j] - left[j]
        delta[j + 9] += right[j] - left[j]


def compile_country(units, rate, rule, width):
    series = defaultdict(lambda: [0]*18)
    lam = integer(rate, D)
    for records in units:
        data = lines(records, lam, rule, width)
        points = breaks(data)
        left = (0,)*9
        for lo, hi in zip(points, points[1:] + [None]):
            at, _ = respond(data, lo.numerator, lo.denominator)
            right, _ = respond(data, *interior(lo,hi))
            if at != left or right != left:
                add_event(series, lo, left, at, right)
            left = right
    return series


def cells(series):
    current = [0]*9
    knots = sorted(series)
    for x, hi in zip(knots, knots[1:]+[None]):
        delta = series[x]
        yield x, x, [a + v for a, v in zip(current, delta)]
        current = [a + v for a, v in zip(current, delta[9:])]
        yield x, hi, current


def effective(z):
    return integer(z - TOL * max(1., abs(z)))


def reference(units, rate, beta, width):
    aggregate = [0]*9
    paid = loss = paid_sum = loss_sum = 0
    x = integer(beta, D)
    for records in units:
        data = lines(records, integer(rate,D), 'original', width)
        r, _ = respond(data, x, 1)
        aggregate = [a + z for a, z in zip(aggregate,r)]
        if r[3] > 0:
            paid += 1
            paid_sum += r[3]
            if r[4] < data[1][0]:
                loss += 1
                loss_sum += r[3]
    cap = aggregate[5] + aggregate[6] * x
    return cap, aggregate[:3], (paid, loss, paid_sum, loss_sum)


def analyze(series, primary, anchor, cap):
    """Find the infima for a set of fixed guarantees. Also find the highest
    common fraction of the two ecological surpluses that fits the cap."""
    e0, b0, c0 = primary
    br, cr = anchor
    floors = {s:(effective(b0+s*(br-b0)),effective(c0+s*(cr-c0))) for s in SHARES}
    e = effective(e0)
    # The limiting fraction uses real interpolation of the published floors.
    tol = Q(TOL)
    ratio = (1-tol)*S
    coeffs = []
    for initial, goal in ((b0,br),(c0,cr)):
        u, v = Q(initial)*ratio, Q(goal)*ratio
        assert v >= u
        coeffs.append((u,v-u))
    solutions = {}
    maxshare = {}
    for x, hi, z in cells(series):
        if z[0] < e or z[1] < floors[0][0] or z[2] < floors[0][1]:
            continue
        positive = int(x != 0 or hi != x)
        den, num = x.denominator, x.numerator
        point = hi == x
        t = z[3]*den + z[4]*num
        w = z[5]*den + z[6]*num
        assert w >= t
        if w < cap*den or (w == cap*den and (point or z[6] == 0)):
            limit = min(((value-u)/v for value, (u,v) in zip(z[1:3],coeffs) if v), default=Q(1))
            maxshare[positive] = max(maxshare.get(positive, Q(-1)), min(Q(1), limit))
        for share, (b,c) in floors.items():
            if z[1] < b or z[2] < c:
                break
            for obj, amount, slope in (("T",t,z[4]),("W",w,z[6])):
                key = (share,positive,obj)
                old = solutions.get(key)
                attained = point or slope == 0
                if old:
                    diff = amount*old[1] - den*old[0]
                    if diff > 0 or (diff == 0 and (old[2] or not attained)):
                        continue
                solutions[key] = amount,den,attained,x,hi,z
    return solutions,maxshare


def country_job(args):
    dbfile, policy, rates, rules, width = args
    country = policy["country"]
    regional = float(policy["lambda_climate"])
    beta = float(policy["beta_B"])
    db = sqlite3.connect(Path(dbfile).resolve().as_uri()+'?mode=ro', uri=True)
    records = db.execute("SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
                         "FROM value WHERE country=? ORDER BY sdu,scenario_id", (country,))
    units = []
    for sid, rows in groupby(records, lambda r:r[0]):
        rows = list(rows)
        assert [r[1] for r in rows] == list(range(13))
        units.append([r[2:] for r in rows])
    db.close()
    cap, totals, local = reference(units, regional, beta, width)
    primary = tuple(float(policy[k]) for k in ("E_floor","B_floor","C20_floor"))
    assert all(v >= effective(x) for v,x in zip(totals, primary))
    anchor = totals[1]/S, totals[2]/S
    results, shares = {}, {}
    for rule in rules:
        for rate in rates:
            series = compile_country(units, rate, rule, width)
            solutions, maxshare = analyze(series, primary, anchor, cap)
            for key, sol in solutions.items():
                results[(rule,rate)+key] = sol
            for p, limit in maxshare.items():
                shares[rule,rate,p] = limit
    print(country, flush=True)
    return country, regional, cap, anchor, local, results, shares


def write_csv(path,columns,rows):
    with open(path,"w",newline="",encoding="utf-8") as f:
        out = csv.writer(f)
        out.writerow(columns.split())
        out.writerows(rows)


def combine(records, rates, rules):
    """Choose one option per country and enforce both rates explicitly.
    For a fixed number of supplements the cost differences can be sorted."""
    for rule in rules:
        for share in SHARES:
            for arrangement in ("fixed","free"):
                for objective in ("T","W","extra"):
                    menu = {}
                    for name,regional,cap,anchor,local,opts,shares in records:
                        costs = {}
                        for l in rates:
                            if arrangement == "fixed" and l != regional:
                                continue
                            for p in (0,1):
                                option = opts.get((rule,l,share,p,"W" if objective=="extra" else objective))
                                if option:
                                    n,d,att,*_ = option
                                    cost = Q(n,d)
                                    if objective == "extra":
                                        att = att or cost < cap
                                        cost = max(Q(0),cost-cap)
                                    costs[l,p] = (cost,not att,l)
                        menu[name] = costs
                    # At these rates Belgium can only use the lower rate.
                    assert menu["Belgium"] and all(l == rates[0] for l,p in menu["Belgium"])
                    best = {}
                    for high in menu:
                        choices = {}
                        for name, pairs in menu.items():
                            opt = {}
                            for (l,p),v in pairs.items():
                                if name == high and l != rates[1]:
                                    continue
                                if p not in opt or v < opt[p]:
                                    opt[p] = v
                            if not opt:
                                break
                            choices[name] = opt
                        if len(choices) < len(menu):
                            continue
                        switches = sorted((o[1][0]-o[0][0],int(o[1][1])-int(o[0][1]),k)
                                          for k,o in choices.items() if len(o)==2)
                        selected = {k:int(0 not in o) for k,o in choices.items()}
                        for j in range(len(switches)+1):
                            if j:
                                selected[switches[j-1][2]] = 1
                            picks = [choices[k][v] for k,v in selected.items()]
                            k = sum(selected.values())
                            total = sum(v[0] for v in picks)
                            miss = sum(v[1] for v in picks)
                            candidate = (total,miss)
                            best[k] = min(best.get(k,candidate),candidate)
                    for k,(cost,missing) in sorted(best.items()):
                        yield rule,share,arrangement,objective,k,float(cost/(S*D)),int(not missing)


def export(path,records,rates,rules):
    path.mkdir(parents=True,exist_ok=True)
    def national():
        for name,regional,cap,anchor,local,opts,shares in records:
            for key, (n,d,att,x,hi,z) in sorted(opts.items()):
                yield (name,regional,cap/(S*D),*key,n/(d*S*D),int(att),
                       str(x/D),'inf' if hi is None else str(hi/D),*(v/S for v in z[:3]),
                       z[7]/S,z[4]/S,z[8]/S)
    write_csv(path/'envelope_country.csv',
              'country regional cap rule rate share positive objective infimum attained lower_beta upper_beta '
              'E_min B_min C_min E B C',national())
    write_csv(path/'envelope_total.csv','rule share group objective K infimum attained',
              combine(records,rates,rules))
    write_csv(path/'envelope_share.csv','country rule rate positive max_share',
              ((name,*k,float(v)) for name,reg,cap,an,loc,sol,shares in records
               for k,v in sorted(shares.items())))
    write_csv(path/'envelope_reference.csv',
              'country regional cap B_regional C_regional paid_units declining_units climate_transfer declining_transfer',
              ((name,reg,cap/(S*D),*anchor,*local[:2],local[2]/(S*D),local[3]/(S*D))
               for name,reg,cap,anchor,local,sol,shares in records))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers",type=int,default=2)
    parser.add_argument("--local-only",action='store_true')
    args = parser.parse_args()
    with args.policy.open(encoding="utf-8-sig",newline="") as f:
        countries = list(csv.DictReader(f))
    rates = (.18,.27)
    rules = ('local',) if args.local_only else ('local','original')
    jobs = [(args.database,row,rates,rules,integer(BAND,D)) for row in countries]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(country_job,jobs))
    export(args.output,records,rates,rules)


if __name__ == "__main__":
    main()
