"""Recompute the original benchmark, guarantees and limits for each response band."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
import csv
import envelope
from envelope import S, D, country_job, integer, combine, write_csv

WIDTHS = (0., 1e-6, 1e-4)
RATES = (.18,.27)
RULES = ('local',)


def job(args):
    width, data = args
    # Include the primary floors in the first feasibility check.
    envelope.SHARES = (0,1)
    result = country_job(data)
    return width, result


def reference_rows(results):
    for width,data in results.items():
        for name,regional,cap,anchor,local,opts,shares in data:
            yield (width,name,regional,cap/(S*D),*anchor,*local[:2],local[2]/(S*D),
                   local[3]/(S*D),str(Q(cap,S*D)))


def prices(country, arrangement):
    name,regional,cap,anchor,local,opts,shares = country
    menu = []
    for (rule,rate,share,p,obj),(n,d,att,lo,hi,z) in opts.items():
        if share!=1 or obj!='W' or (arrangement=='fixed' and rate!=regional):
            continue
        menu.append((Q(n,d),not att,p,rate,lo,hi))
    return menu


def national_rows(results):
    for width,data in results.items():
        for arrangement in ('fixed','free'):
            for country in data:
                name,regional,cap,*_ = country
                choices = prices(country,arrangement)
                if not choices:
                    yield (width,arrangement,name,regional,cap/(S*D),0)+('',)*10
                    continue
                w,miss,p,rate,lo,hi = min(choices)
                yield (width,arrangement,name,regional,cap/(S*D),1,
                       min(v[2] for v in choices),rate,p,float(w/(S*D)),int(not miss),
                       float((w-cap)/(S*D)),int(w>cap or (w==cap and miss)),
                       str(lo/D),str(hi/D) if hi is not None else 'inf',str(w/(S*D)))


def summary_rows(results):
    envelope.SHARES = (1,)
    for width,data in results.items():
        total_cap = sum(row[2] for row in data)
        for arrangement in ('fixed','free'):
            menus = [prices(row,arrangement) for row in data]
            if not all(menus):
                yield (width,arrangement,total_cap/(S*D),0,
                       '|'.join(row[0] for row,v in zip(data,menus) if not v))+('',)*7
                continue
            best = [min(v) for v in menus]
            # The country-level optima use both rates at all tested widths.
            assert {v[3] for v in best} == set(RATES)
            fails = [row[0] for row,(w,miss,*_) in zip(data,best)
                     if w>row[2] or (w==row[2] and miss)]
            w = sum(v[0] for v in best)
            extra = sum(max(0,v[0]-r[2]) for r,v in zip(data,best))
            extra_att = all(not v[1] or v[0]<r[2] for r,v in zip(data,best))
            yield (width,arrangement,total_cap/(S*D),1,'',sum(v[2] for v in best),
                   float(w/(S*D)),int(not any(v[1] for v in best)),
                   float(extra/(S*D)),int(extra_att),len(fails),'|'.join(fails))


def aggregate_rows(results):
    envelope.SHARES = (1,)
    for width,data in results.items():
        for row in combine(data,RATES,RULES):
            yield (width,*row)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policy", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers",type=int,default=2)
    args = parser.parse_args()
    with args.policy.open(encoding="utf-8-sig",newline="") as f:
        policies = list(csv.DictReader(f))
    jobs = [(width,(args.database,r,RATES,RULES,integer(width,D)))
            for r in policies for width in WIDTHS]
    results = {width:[] for width in WIDTHS}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for width,data in pool.map(job,jobs):
            results[width].append(data)
    out = args.output
    out.mkdir(parents=True,exist_ok=True)
    write_csv(out/'bands_reference.csv',
              'band country regional cap B_regional C_regional paid_units declining_units climate_transfer '
              'declining_transfer cap_exact', reference_rows(results))
    write_csv(out/'bands_country.csv',
              'band group country regional cap feasible min_positive rate positive W attained W_minus_cap '
              'deficit lower_beta upper_beta W_exact',national_rows(results))
    write_csv(out/'bands_summary.csv',
              'band group cap feasible infeasible_countries K_at_W W attained extra extra_attained '
              'deficits countries',summary_rows(results))
    write_csv(out/'bands_total.csv','band rule share group objective K infimum attained',
              aggregate_rows(results))


if __name__ == '__main__':
    main()
