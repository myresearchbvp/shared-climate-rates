"""Bound the maximum Dutch bill over all nonnegative rates and verify feasible policies."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from argparse import ArgumentParser
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import groupby
from pathlib import Path
import sqlite3

from envelope import S, D, BAND, integer, effective, reference, write_csv

# The benchmark retains the main response band for every comparison.
TRIALS = {'Belgium': (.182, 333.82), 'Greece': (.19, 1177.2),
          'Italy': (.1801, 0.), 'Latvia': (.28, 2019.),
          'Netherlands': (.22261803, 0.)}
ROOT = (0, 4*D, 0, 128*D)


def coefficients(records, width):
    """Utility after a common deduction on each unit. Actual payments use b."""
    e,b,c,g = [],[],[],[]
    for v,z,q in records:
        e.append(integer(v))
        b.append(integer(z))
        c.append(integer(q))
        g.append(integer(max(0.,q-records[0][2])) if z>=records[0][1] else 0)
    assert min(b)>=0
    shift = min(b)
    gap = width * max(S,max(map(abs,e)))
    # Subtracting the minimum unit score times beta from every utility
    # tightens the interval bounds. It has no effect on payment accounting.
    return e,b,c,g,[x*D for x in e],[x-shift for x in b],gap


def direct(units, rate, beta):
    totals = [0]*4
    x,y = integer(rate,D),integer(beta,D)
    assert min(x,y)>=0
    for e,b,c,g,base,slope,gap in units:
        paid = [x*a+y*k for a,k in zip(g,b)]
        utility = [a+p for a,p in zip(base,paid)]
        floor = max(utility)-gap
        actions = [i for i,v in enumerate(utility) if v>=floor]
        for j,values in enumerate((e,b,c)):
            totals[j] += min(values[i] for i in actions)
        totals[3] += max(paid[i] for i in actions)
    return totals


def rectangle(units, box, floors, width):
    """Necessary conditions over a closed rectangle of rate pairs."""
    l,h,u,v = box
    climate = 0
    bounds = [0,0,0]
    for e,b,c,g,base,slope,gap in units:
        lo = [a+l*q+u*k for a,q,k in zip(base,g,slope)]
        hi = [a+h*q+v*k for a,q,k in zip(base,g,slope)]
        cutoff = max(lo)
        # At least one potential maximizer is admitted at every point.
        possible = [j for j,t in enumerate(hi) if t>=cutoff]
        # All mandatory actions are admitted throughout the rectangle.
        cutoff = max(hi) - (gap if width else 0)
        mandatory = [j for j,t in enumerate(lo) if t>=cutoff]
        if mandatory:
            climate += max(g[j] for j in mandatory)
            for k,vals in enumerate((e,b,c)):
                bounds[k] += min(vals[j] for j in mandatory)
        else:
            climate += min(g[j] for j in possible)
            for k,vals in enumerate((e,b,c)):
                bounds[k] += max(vals[j] for j in possible)
    # Choose one admitted action on each unit with at least the indicated
    # climate gain. That allocation must also meet the biodiversity floor.
    return l*climate+u*floors[1],bounds


def split(box, axis):
    l,h,u,v = box
    if axis=='l':
        m = (l+h)//2
        assert l<m<h
        return (l,m,u,v),(m,h,u,v)
    assert axis=='b'
    m = (u+v)//2
    assert u<m<v
    return (l,h,u,m),(l,h,m,v)


def covers(paths):
    """Verify that the leaves partition the root, including every boundary."""
    tree = {}
    for path in paths:
        t = tree
        for step in path:
            assert step in 'lLbB' and 'end' not in t
            t = t.setdefault(step,{})
        assert not t
        t['end'] = True
    def verify(t):
        if 'end' in t:
            assert len(t)==1
            return
        assert set(t) in ({'l','L'},{'b','B'})
        for child in t.values():
            verify(child)
    verify(tree)


def certificate(units,floors,cap,width,bp):
    # Outside the rectangle either payment on biodiversity alone is too
    # high or the maximum utility exceeds land value by too much.
    _,high,_,top = ROOT
    climate = 0
    size_l = size_b = 0
    for e,b,c,g,base,slope,gap in units:
        j = g.index(max(g))
        climate += high*g[j] + D*(e[j]-max(e))
        size_l += max(g)
        size_b += max(slope)
    bio = top*floors[1]
    threshold = (10000+bp)*cap
    percent = bp/100
    assert 10000*min(climate,bio)>threshold
    pending = [('',ROOT)]
    leaves = []
    min_payment = min(climate,bio)
    while pending:
        path,box = pending.pop()
        l,h,u,v = box
        bill,bounds = rectangle(units,box,floors,width)
        if 10000*bill>threshold:
            reason = 'W'
            residual = Q(10000*bill-threshold,10000*S*D)
            min_payment = min(min_payment,bill)
        elif any(a<b for a,b in zip(bounds,floors)):
            i = next(i for i in range(3) if bounds[i]<floors[i])
            reason = ('E','B','C')[i]
            residual = Q(floors[i]-bounds[i],S)
        else:
            if len(path)>100:
                raise RuntimeError("The chosen bound is inconclusive")
            axis = 'l' if (h-l)*size_l >= (v-u)*size_b else 'b'
            lower,upper = split(box,axis)
            pending.append((path+axis.upper(),upper))
            pending.append((path+axis,lower))
            continue
        assert residual>0
        leaves.append((width,percent,path,str(Q(l,D)),str(Q(h,D)),str(Q(u,D)),
                       str(Q(v,D)),reason,str(residual)))
    covers(row[2] for row in leaves)
    counts = Counter(row[-2] for row in leaves)
    summary = (width,percent,cap/(S*D),threshold/(10000*S*D),climate/(S*D),bio/(S*D),
               min_payment/(S*D),str(Q(min_payment,S*D)),len(leaves),
               max(len(row[2]) for row in leaves),*(counts[x] for x in ('E','B','C','W')))
    return leaves,summary


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('database',type=Path)
    parser.add_argument('policy',type=Path)
    parser.add_argument('output',type=Path)
    args = parser.parse_args()
    with args.policy.open(newline='',encoding='utf-8-sig') as file:
        policies = {r['country']:r for r in csv.DictReader(file)}
    db = sqlite3.connect(args.database.resolve().as_uri()+'?mode=ro', uri=True)
    leaves,summary,witnesses = [],[],[]
    width = integer(BAND,D)
    for country,(rate,beta) in TRIALS.items():
        row = policies[country]
        raw = db.execute("SELECT sdu,scenario_id,net_econ_value,biodiversity,net_ghg_co2e "
                         "FROM value WHERE country=? ORDER BY sdu,scenario_id",(country,))
        records = []
        for _,group in groupby(raw,lambda r:r[0]):
            action = list(group)
            assert [r[1] for r in action]==list(range(13))
            records.append([r[2:] for r in action])
        cap,anchor,_ = reference(records,float(row['lambda_climate']),float(row['beta_B']),width)
        floors = [effective(float(row['E_floor'])),effective(anchor[1]/S),effective(anchor[2]/S)]
        units = [coefficients(r,width) for r in records]
        e,b,c,w = direct(units,rate,beta)
        assert all(a>=b for a,b in zip((e,b,c),floors))
        assert w<=cap if country!='Netherlands' else 100000*w<123031*cap
        witnesses.append((country,rate,beta,*(x/S for x in floors),e/S,b/S,c/S,cap/(S*D),
                          w/(S*D),(w-cap)/(S*D),100*(w-cap)/cap,str(Q(w,S*D)),str(Q(cap,S*D))))
        if country=='Netherlands':
            for tolerance,margin in ((BAND,2303),(0.,2200)):
                rows,z = certificate(units,floors,cap,tolerance,margin)
                assert Q(z[7])<=Q(w,S*D)
                leaves.extend(rows)
                summary.append(z)
    db.close()
    out = args.output
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/'continuous_witnesses.csv',
              'country rate beta E_floor B_floor C_floor E_min B_min C_min cap W gap percent W_exact cap_exact',
              witnesses)
    write_csv(out/'continuous_summary.csv',
              'band increase_percent cap threshold outside_rate outside_beta lower_bound lower_bound_exact '
              'leaves depth E B C W',summary)
    write_csv(out/'continuous_leaves.csv',
              'band increase_percent path rate_low rate_high beta_low beta_high reason residual_exact',leaves)


if __name__ == '__main__':
    main()
