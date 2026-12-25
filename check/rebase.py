"""Pay the biodiversity rate on the excess over the lowest score on each unit."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from itertools import groupby
from pathlib import Path
import envelope
import csv
import sqlite3

from envelope import (S, D, BAND, integer, reference, compile_country,
                      analyze, combine, write_csv)

RATES = (.18,.27)


def job(args):
    dbfile,policy = args
    country = policy["country"]
    regional = float(policy["lambda_climate"])
    beta = float(policy["beta_B"])
    db = sqlite3.connect(Path(dbfile).resolve().as_uri()+'?mode=ro', uri=True)
    raw = db.execute("SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
                     "FROM value WHERE country=? ORDER BY sdu,scenario_id", (country,))
    units = [[r[2:] for r in group] for _,group in groupby(raw,lambda r:r[0])]
    db.close()
    width = integer(BAND,D)
    cap, totals, local = reference(units, regional, beta, width)
    minimum = sum(integer(min(r[1] for r in unit)) for unit in units)
    cap -= minimum*integer(beta,D)
    assert cap >= 0
    primary = tuple(float(policy[k]) for k in ("E_floor","B_floor","C20_floor"))
    anchor = totals[1]/S, totals[2]/S
    opts = {}
    for rate in RATES:
        series = compile_country(units,rate,"local",width)
        # On every unit the deduction is identical for all actions. Only the
        # initial levels of the two aggregate transfer slopes change.
        for idx in (4,6,13,15):
            series[0][idx] -= minimum
        solutions,_ = analyze(series,primary,anchor,cap)
        for key,sol in solutions.items():
            share,p,obj = key
            if share != 1:
                continue
            assert sol[-1][4] >= 0 and sol[-1][6] >= 0
            opts["local",rate,share,p,obj] = sol
    print(country, flush=True)
    return country,regional,cap,anchor,local,opts,minimum


def country_rows(data):
    for name,reg,cap,anchor,local,options,minimum in data:
        for (_,l,share,p,obj),(n,d,att,lo,hi,z) in sorted(options.items()):
            w = n/(d*S*D)
            yield (name,reg,minimum/S,cap/(S*D),l,p,obj,w,int(att),str(lo/D),
                   str(hi/D) if hi is not None else 'inf',max(0,(n-cap*d)/(d*S*D)),
                   int(n>cap*d or (n==cap*d and not att)))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers",type=int,default=2)
    args = parser.parse_args()
    with args.policy.open(encoding="utf-8-sig",newline="") as f:
        policies = list(csv.DictReader(f))
    jobs = [(args.database,row) for row in policies]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        data = list(pool.map(job,jobs))
    out = args.output
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/'rebase_country.csv',
              'country regional minimum_score_sum cap rate positive objective infimum attained lower_beta upper_beta '
              'extra deficit',country_rows(data))
    envelope.SHARES = (1,)
    write_csv(out/'rebase_total.csv','rule share group objective K infimum attained',
              combine(data,RATES,('local',)))


if __name__ == '__main__':
    main()
