"""Identify the indicators and rates that limit the retained ecological gains."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

import csv
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
import sqlite3
from envelope import (S, D, TOL, BAND, integer, compile_country, cells,
                      effective, reference, write_csv)
from argparse import ArgumentParser


def retained(records, policy, rate, cap, target, width):
    e0, b0, c0 = [float(policy[k]) for k in ('E_floor','B_floor','C20_floor')]
    b1,c1 = target
    series = compile_country(records,rate,'local',width)
    e = effective(e0)
    ratio = (1-Q(TOL))*S
    results = {}
    for x, hi, z in cells(series):
        if z[0] < e or z[1] < effective(b0) or z[2] < effective(c0):
            continue
        positive = int(x != 0 or hi != x)
        w = z[5] + z[6]*x
        if w > cap or (w == cap and hi != x and z[6] > 0):
            continue
        b = (z[1]/ratio - Q(b0)) / (Q(b1)-Q(b0))
        c = (z[2]/ratio - Q(c0)) / (Q(c1)-Q(c0))
        t = min(b,c,Q(1))
        if positive in results and results[positive][0] >= t:
            continue
        upper = hi
        if z[6] and hi != x:
            limit = Q(cap-z[5],z[6])
            if upper is None or limit < upper:
                upper = limit
        beta = x if x==hi else (x+upper)/2 if upper is not None else x+D
        assert z[5]+z[6]*beta <= cap
        results[positive] = t,b,c,beta,z,(z[5]+z[6]*beta)/(S*D)
    for p,(t,b,c,beta,z,w) in results.items():
        yield (policy['country'],rate,p,float(t),float(b),float(c),str(beta/D),
               float(beta/D),z[0]/S,z[1]/S,z[2]/S,float(w),cap/(S*D))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('database',type=Path)
    parser.add_argument('policy',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    with args.policy.open(newline='',encoding='utf-8-sig') as file:
        policies = list(csv.DictReader(file))
    db = sqlite3.connect(args.database.resolve().as_uri()+'?mode=ro', uri=True)
    results = []
    width = integer(BAND,D)
    for policy in policies:
        country = policy['country']
        regional = float(policy['lambda_climate'])
        refbeta = float(policy['beta_B'])
        raw = db.execute("SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
                         "FROM value WHERE country=? ORDER BY sdu,scenario_id",(country,))
        records = [[x[2:] for x in group] for _,group in groupby(raw,lambda x:x[0])]
        cap, anchor, _ = reference(records,regional,refbeta,width)
        target = anchor[1]/S, anchor[2]/S
        for rate in (.18,.27):
            results.extend(retained(records,policy,rate,cap,target,width))
    db.close()
    write_csv(args.output,'country rate positive max_share B_share C_share exact_beta beta E_min B_min C_min W cap',results)


if __name__ == '__main__':
    main()
