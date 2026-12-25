"""Follow the same land units when rates are reset, using exact comparisons."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

import csv, sqlite3, argparse
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import continuous_beta as cb

def read(path):
    with open(path,encoding='utf-8-sig') as f: return list(csv.DictReader(f))

def run(folder,dbpath,out,national=None):
    reference={r['country']:r for r in read(folder/'reference.csv') if float(r['regional']) in (.18,.27)}
    cases=[r for r in read(folder/'policies.csv') if float(r['low'])==.18 and float(r['high'])==.27
           and r['objective']=='W' and float(r['share'])==1 and
           (r['rule'],r['assignment'],int(r['K'])) in [('original','flexible',19),('original','fixed',19),
            ('local','fixed',21),('local','flexible',19),('local','flexible',20)]]
    assert len(cases)==115
    if national is not None:
        cases=[dict(r,rule="local",assignment="five_rates",K=19) for r in read(national)]
        assert len(cases)==23 and sum(float(r["beta"])>0 for r in cases)==19
    db=sqlite3.connect(dbpath.resolve().as_uri()+'?mode=ro',uri=True)
    records=[]
    for country,ref in sorted(reference.items()):
        z=np.array(db.execute('SELECT net_econ_value,biodiversity,net_ghg_co2e FROM value WHERE country=? ORDER BY sdu,scenario_id',(country,)).fetchall(),float).reshape(-1,13,3)
        _,(e,b,c,a),p=cb.exact_arrays(z)
        def choices(r):
            cond=r['rule']=='local'
            L,R=Q(float(r['rate'])),Q(float(r['beta']))
            d=max(L.denominator,R.denominator)
            l,h=int(L*d),int(R*d)
            band=Q(1e-4)
            loss=[]; paidloss=[]; act=[]; blocked=[]; losses_low=losses_high=t=climate=0
            for ei,bi,ai in zip(e,b,a):
                g=[v if not cond or q>=bi[0] else 0 for v,q in zip(ai,bi)]
                payments=[l*v+h*q for v,q in zip(g,bi)]
                pay=[v*d+w for v,w in zip(ei,payments)]
                m=max(pay); k=pay.index(m)
                act.append(k); loss.append(bi[k]<bi[0])
                t+=payments[k]; climate+=l*g[k]
                paidloss.append(loss[-1] and g[k]>0)
                blocked.append(loss[-1] and ai[k]>0)
                tol=band.numerator*d*max(1<<p,max(map(abs,ei)))
                tests=[q<bi[0] for q,y in zip(bi,pay) if (m-y)*band.denominator<=tol]
                losses_low+=all(tests);losses_high+=any(tests)
            assert abs(float(r['T'])-t/(d<<p))<1e-4
            return np.array(act),np.array(loss),np.array(paidloss),dict(units=len(e),loss=sum(loss),
              low=losses_low,high=losses_high,loss_with_climate_gain=sum(blocked),paid_loss=sum(paidloss),
              climate=climate/(d<<p),supplement=(t-climate)/(d<<p))
        old,bad,paid,_=choices(dict(ref,rate=ref['regional'],rule='original'))
        for r in cases:
            if r['country']!=country:continue
            act,loss,_,measures=choices(r)
            counts={k:r[k] for k in ('country','rule','assignment','K')}
            counts.update(measures,changes=int((act!=old).sum()),recovered=int((bad&~loss).sum()),
                          new_losses=int((~bad&loss).sum()),recovered_paid=int((paid&~loss).sum()),
                          unchanged_paid=int((paid&(act==old)).sum()))
            records.append(counts)
    db.close()
    out.mkdir(exist_ok=True,parents=True)
    with (out/('sites.csv' if national is None else 'five_sites.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=records[0]);w.writeheader();w.writerows(records)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for k in ['results','database','output']:p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--national',type=Path,help='Evaluate the five-rate policy instead')
    args=p.parse_args()
    run(args.results,args.database,args.output,args.national)
