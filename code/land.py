"""Incidence of local losses, reoptimization and changes in land use at posted rates."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from pathlib import Path
import argparse, csv, sqlite3, math, hashlib
from fractions import Fraction as Q
import numpy as np

def actions(e,b,c,l,r):
    n=len(e)
    a=np.maximum(c-c[:,[0]],0.)
    mask=b<b[:,[0]]
    x=np.arange(n)
    exp=[]
    for rule in ("original","local"):
        gain=a.copy()
        if rule=="local":
            gain[mask]=0
        T=l*gain+r*b
        keep=[]
        bounds=[]
        for i in x:
            m=[[float(t).as_integer_ratio() for t in y[i]] for y in (e,b,gain)]
            den=max(d for row in m for _,d in row)
            E,B,A=([z*(den//d) for z,d in row] for row in m)
            lr,rr,band=Q(l),Q(r),Q(1e-4)
            w=max(lr.denominator,rr.denominator)
            L,R=int(lr*w),int(rr*w)
            U=[v*w+L*g+R*q for v,g,q in zip(E,A,B)]
            best=max(U)
            keep.append(U.index(best))
            gap=max(den,max(map(abs,E)))*band.numerator*w
            bounds.append([(best-v)*band.denominator<=gap for v in U])
        keep=np.array(keep)
        q=x,keep
        bounds=np.array(bounds)
        canonloss=mask[q]; paid=gain[q]>0
        paidloss=paid&canonloss
        nz=lambda v:int(v.sum())
        d=dict(units=n,loss=nz(canonloss),paid=nz(paid),paid_loss=nz(paidloss),
               paid_loss_min=nz(np.all(~bounds|(mask&(gain>0)),axis=1)),
               paid_loss_max=nz(np.any(bounds&mask&(gain>0),axis=1)),
               loss_min=nz(np.all(~bounds|mask,axis=1)),loss_max=nz(np.any(bounds&mask,axis=1)),
               loss1=nz((b[q]<.99*b[:,0])&paid),loss5=nz((b[q]<.95*b[:,0])&paid),
               climate=l*math.fsum(gain[q]),with_loss=l*math.fsum(gain[q][canonloss]),
               E=math.fsum(e[q]),T=math.fsum(T[q]),B=math.fsum(b[q]),C20=math.fsum(c[q]),
               Bmin=math.fsum(np.where(bounds,b,np.inf).min(1)),
               Emin=math.fsum(np.where(bounds,e,np.inf).min(1)),
               Cmin=math.fsum(np.where(bounds,c,np.inf).min(1)))
        exp.append((d,keep,bounds))
    before,ib,rb=exp[0];after,ia,ra=exp[1]
    change=ia!=ib
    assert np.all(~change | (mask[x,ib] & (a[x,ib]>0)))
    local=dict(switched=nz(change),restored=nz(change&~mask[x,ia]),
               remained=nz(change&mask[x,ia]),higher_B=nz(b[x,ia]>b[x,ib]),
               lower_B=nz(b[x,ia]<b[x,ib]),higher_C=nz(c[x,ia]>c[x,ib]),
               lower_C=nz(c[x,ia]<c[x,ib]),higher_E=nz(e[x,ia]>e[x,ib]),
               lower_E=nz(e[x,ia]<e[x,ib]))
    for event,test in [('persistent',mask),('recovered',~mask)]:
        origin=mask & (a>0)
        local[event+'_min']=nz(np.all(~rb|origin,1) & np.all(~ra|test,1))
        local[event+'_max']=nz(np.any(rb&origin,1) & np.any(ra&test,1))
    flows=[]
    for old,new in sorted(set(zip(ib[change],ia[change]))):
        ids=np.nonzero((ib==old)&(ia==new))[0]
        flows.append(dict(start=old,end=new,count=len(ids),
                          dE=math.fsum(e[ids,new]-e[ids,old]),dB=math.fsum(b[ids,new]-b[ids,old]),
                          dC20=math.fsum(c[ids,new]-c[ids,old])))
    return before,after,local,flows

def run(root,dbpath,out):
    ctl=root/'data/controlled/candidate_accounts.csv'
    with ctl.open(encoding='utf-8-sig') as f:
        ref={r['country']:r for r in csv.DictReader(f) if r['id']==r['anchor_id']}
    result=[]; trans=[]
    db=sqlite3.connect(dbpath.resolve().as_uri()+'?mode=ro',uri=True)
    for k,r in sorted(ref.items()):
        raw=np.array(db.execute('SELECT net_econ_value,biodiversity,net_ghg_co2e FROM value WHERE country=? ORDER BY sdu,scenario_id',(k,)).fetchall(),float).reshape(-1,13,3)
        e,b,c=raw.transpose(2,0,1)
        pre,post,local,flows=actions(e,b,c,float(r['rate']),float(r['beta']))
        for g in ['E','Cmin','Bmin','Emin','B']:
            assert math.isclose(pre[g],float(r[g]),rel_tol=1e-12), (k,g,pre[g],r[g])
        result.append(dict(country=k,**{f'base_{g}':v for g,v in pre.items()},
                           **{f'local_{g}':v for g,v in post.items()},**local))
        trans.extend(dict(country=k,**row) for row in flows)
    db.close()
    out.mkdir(exist_ok=True,parents=True)
    for name,rows in [('incidence',result),('changes',trans)]:
        with (out/(name+'.csv')).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=list(rows[0]))
            w.writeheader()
            w.writerows(rows)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root',type=Path,required=True)
    p.add_argument('--database',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    run(args.root,args.database,args.output)
