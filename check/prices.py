"""Reassign climate rates while holding the reference targets and spending limits fixed."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
from pathlib import Path
from fractions import Fraction as Q
import csv
import sqlite3

from envelope import (S, D, BAND, integer, reference, compile_country,
                      cells, effective, write_csv)

LOW = (.16,.17,.175,.179,.18,.181,.185,.19,.20)
HIGH = (.25,.26,.269,.27,.271,.28,.29,.30)
MARGINS = (0,.001,.005,.01,.02,.05,.10,.20,.50,.52)


def costs(units, rate, floors, width):
    series = compile_country(units, rate, 'local', width)
    best = None
    e,b,c = floors
    for lo,hi,z in cells(series):
        if z[0] < e or z[1] < b or z[2] < c:
            continue
        den = lo.denominator
        amount = z[5] * den + z[6] * lo.numerator
        attained = lo == hi or z[6] == 0
        if best:
            diff = amount*best[1] - best[0]*den
            if diff > 0 or (diff == 0 and (best[2] or not attained)):
                continue
        best = amount,den,attained,lo,hi
    if best is None:
        return None
    n,d,att,lo,hi = best
    return Q(n,d), att, lo/D, hi/D if hi is not None else None


def job(args):
    dbfile,policy,rates = args
    country = policy["country"]
    regional = float(policy["lambda_climate"])
    beta = float(policy["beta_B"])
    db = sqlite3.connect(Path(dbfile).resolve().as_uri()+'?mode=ro', uri=True)
    raw = db.execute("SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
                     "FROM value WHERE country=? ORDER BY sdu,scenario_id", (country,))
    units = [[r[2:] for r in group] for _,group in groupby(raw,lambda r:r[0])]
    db.close()
    width = integer(BAND,D)
    cap, totals, _ = reference(units, regional, beta, width)
    floors = (effective(float(policy['E_floor'])),effective(totals[1]/S),effective(totals[2]/S))
    options = {r:costs(units,r,floors,width) for r in rates}
    print(country, rates[0], flush=True)
    return country,regional,cap,options


def country_rows(data):
    for name in sorted(data):
        ref,cap,opts = data[name]
        for rate in sorted(opts):
            values = opts[rate]
            if values is None:
                yield name,ref,rate,cap/(S*D),0,'','','','','',''
            else:
                w,att,lo,hi = values
                yield (name,ref,rate,cap/(S*D),1,float(w/(S*D)),int(att),
                       float((w-cap)/(S*D)),float((w/cap-1)*100),str(lo),str(hi) if hi is not None else 'inf')


def comparison(data,low,high,group):
    choices = {}
    for name in sorted(data):
        ref,cap,opts = data[name]
        if group == 'fixed':
            allowed = (low,) if ref == .18 else (high,)
        else:
            allowed = (low,high)
        choices[name] = [(opts[l][0],not opts[l][1],l) for l in allowed if opts[l] is not None]
    fails = [k for k in choices if not choices[k]]
    if fails:
        return fails,None
    selected = {k:min(v) for k,v in choices.items()}
    # In this grid, one state always prefers or requires each rate whenever
    # every country has an option. Test that property for every pair.
    assert {v[2] for v in selected.values()} == {low,high}
    return [],selected


def summarize(data,selected,margin):
    factor = 1 + Q(str(margin))
    short,amount,attained = [],Q(0),True
    for k,(w,miss,l) in selected.items():
        limit = factor*data[k][1]
        if w > limit or (w == limit and miss):
            short.append(k)
            amount += w-limit
            attained = attained and not miss
    return len(short),float(amount/(S*D)),int(attained),'|'.join(short)


def pairs(data):
    for group in ('fixed','free'):
        for low in LOW:
            for high in HIGH:
                fails,selected = comparison(data,low,high,group)
                if fails:
                    yield (group,low,high,0,'|'.join(fails)) + ('',)*9
                    continue
                total = sum(v[0] for v in selected.values())
                max_rel = max(v[0]/data[k][1]-1 for k,v in selected.items())
                users = '|'.join(k for k,v in selected.items() if v[2]==high)
                yield (group,low,high,1,'',float(total/(S*D)),int(all(not v[1] for v in selected.values())),
                       *summarize(data,selected,0),float(max_rel*100),users,
                       sum(1 for k,v in selected.items() if v[2]==high))


def margins(data):
    for group in ('fixed','free'):
        for low in LOW:
            for high in HIGH:
                _,selected = comparison(data,low,high,group)
                if selected:
                    for m in MARGINS:
                        yield group,low,high,m*100,*summarize(data,selected,m)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers",type=int,default=2)
    args = parser.parse_args()
    with args.policy.open(encoding="utf-8-sig",newline="") as f:
        policies = list(csv.DictReader(f))
    rates = LOW + HIGH
    db = sqlite3.connect(args.database.resolve().as_uri()+'?mode=ro', uri=True)
    sizes = dict(db.execute("SELECT country,COUNT(*) FROM value GROUP BY country"))
    db.close()
    jobs = []
    for row in sorted(policies,key=lambda r:-sizes[r['country']]):
        n = sizes[row['country']]
        step = 3 if n>80000 else 6 if n>40000 else len(rates)
        jobs.extend((args.database,row,rates[i:i+step]) for i in range(0,len(rates),step))
    data = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for name,reg,cap,opt in pool.map(job,jobs):
            data.setdefault(name,(reg,cap,{}))[2].update(opt)
    out = args.output
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/'prices_country.csv',
              'country regional rate cap feasible W attained W_minus_cap increase_percent lower_beta upper_beta',
              country_rows(data))
    write_csv(out/'prices_pairs.csv',
              'group low high feasible infeasible_countries W W_attained deficits extra extra_attained '
              'countries max_increase_percent high_rate_users n_high',pairs(data))
    write_csv(out/'prices_margin.csv',
              'group low high margin_percent deficits extra extra_attained countries',margins(data))


if __name__ == '__main__':
    main()
