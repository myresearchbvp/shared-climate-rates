"""Cross-check the two searches and compute the release fractions."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

import csv, math, argparse
from pathlib import Path
from fractions import Fraction as Q

def read(path):
    with open(path,encoding='utf-8-sig',newline='') as f: return list(csv.DictReader(f))

def main(root,x):
    def a(n):return read(root/(n+'.csv'))
    def b(n):return read(x/('envelope_'+n+'.csv'))
    def key(r):return (r['country'],float(r['regional']),float(r['rate']),float(r['share']),r['rule'],r['objective'],int(r['positive']))
    def common(r):return r['rule'] in ('original','local') and float(r['regional']) in (.18,.27) and float(r['rate']) in (.18,.27)
    options={key(r):r for r in a('options') if common(r) and int(r['feasible'])}
    countries={key(r):r for r in b('country')}
    assert countries.keys()==options.keys() and len(options)==1844
    for k,z in options.items():
        for i,j in zip('cap infimum attained Emin Bmin Cmin E B C20'.split(),'cap infimum attained E_min B_min C_min E B C'.split()):
            assert float(z[i])==float(countries[k][j]),(k,i)
    refs={r['country']:r for r in a('reference') if float(r['regional']) in (.18,.27)}
    assert len(refs)==len(b('reference'))==23
    for r in b('reference'):
        for i,j in zip('cap Bmin Cmin paid losses climate loss_payment'.split(),'cap B_regional C_regional paid_units declining_units climate_transfer declining_transfer'.split()):
            assert float(refs[r['country']][i])==float(r[j])
    def given(r):return float(r['low'])==.18 and float(r['high'])==.27 and r['rule'] in ('original','local')
    def aggregate(r):
        group=r.get('group') or r['assignment']
        return r['rule'],float(r['share']),('flexible' if group=='free' else group),int(r['K']),r['objective'].replace('extra','raise')
    frontier={aggregate(r):r for r in a('frontier') if given(r)}
    check={aggregate(r):r for r in b('total')}
    assert check.keys()==frontier.keys() and len(check)==522
    for k,r in check.items():
        for j in ('infimum','attained'):assert float(r[j])==float(frontier[k][j])
    policies=[z for z in a('policies') if given(z)]
    summary=[]
    for rule,ass,K in [('original','fixed',19),('original','flexible',19),('local','fixed',21),('local','flexible',19),('local','flexible',20)]:
        k=rule,1.,ass,K
        rows=[z for z in policies if aggregate(z)==k+('W',)]
        assert len(rows)==23 and sum(int(z['positive']) for z in rows)==K and len({z['rate'] for z in rows})==2
        w=[Q(options[key(r)]['infimum_exact']) for r in rows]
        cap=[Q(refs[r['country']]['cap_exact']) for r in rows]
        D=sum(max(v-p,0) for v,p in zip(w,cap))
        S=sum(max(p-v,0) for v,p in zip(w,cap))
        assert D==Q(frontier[k+('raise',)]['infimum_exact'])
        assert sum(w)==Q(frontier[k+('W',)]['infimum_exact'])
        if rule=='local':
            for r,v in zip(rows,w):
                pool=[Q(z['infimum_exact']) for z in options.values()
                      if z['rule']==rule and z['country']==r['country'] and z['objective']=='W' and float(z['share'])==1 and
                      (ass=='flexible' or z['rate']==z['regional']) and
                      (K!=19 or z['positive']==r['positive'])]
                assert min(pool)==v
        dw=math.fsum(float(r['raise_amount']) for r in rows)
        sw=math.fsum(max(0,float(r['cap'])-float(r['W'])) for r in rows)
        for obj,total in [('raise',dw),('W',sum(float(r['W']) for r in rows)),('T',sum(float(r['T']) for r in rows))]:
            assert abs(float(frontier[k+(obj,)]['infimum'])-total)<.21
        summary.append(dict(rule=rule,assignment=ass,K=K,W_inf=float(sum(w)),D_inf=float(D),S_sup=float(S),
                     required_percent=float(100*D/S) if D<=S else 'insufficient',
                     D_at_offer=dw,S_at_offer=sw,percent_at_offer=100*dw/sw if dw<=sw else 'insufficient'))
    with (x/'financing.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=summary[0]);writer.writeheader();writer.writerows(summary)
    print('23 references, 1,844 national options and 522 portfolio bounds agree.')
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('primary',type=Path);p.add_argument('checks',type=Path)
    args=p.parse_args();main(args.primary,args.checks)
