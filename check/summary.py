"""Summarize the financing comparison using the checked national tables."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
from verify_strips import CASES, partitions, table

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def close(a, b):
    # The country-level tables store binary64 aggregates, not their full fractions.
    assert abs(Q(a)-Q(b)) < Q(1,10000), (a,b)


def best_allocation(menu, first):
    """Independent finite-menu check of both rates and the number of supplements."""
    states = {(0,0): (Q(0), Q(0), ())}
    for name in sorted(menu):
        nxt = {}
        for (k, mask), (w,d,assignment) in states.items():
            for row in menu[name]:
                rate, positive = Q(row["rate"]), int(row["positive"])
                assert rate in (Q(".18"), Q(".27")) and positive in (0,1)
                key = k+positive, mask | (1 if rate == Q(".18") else 2)
                v = w+Q(row["infimum"]), d+Q(row["extra"]), assignment+((name,rate,positive),)
                order = (v[first], v[1-first], v[2])
                if key not in nxt or order < (nxt[key][first], nxt[key][1-first], nxt[key][2]):
                    nxt[key] = v
        states = nxt
    return {k:v for (k,mask),v in states.items() if mask == 3}


def summarize(schedule, out):
    countries = {r["country"] for r in table(schedule)}
    assert len(countries) == 23
    posted = [r for r in table(out/"outcomes.csv") if r["offer"] == "posted"]
    assert len(posted) == 23 and {r["country"] for r in posted} == countries
    cap = sum(Q(r["cap"]) for r in posted)
    production = sum(Q(r["E_floor"]) for r in table(schedule))
    initial = sum(Q(r["T"]) for r in posted)
    climate = sum(Q(r["climate"]) for r in posted)
    result = {"initial_cap_to_reference_production": cap/production,
              "initial_biodiversity_payment_percent": 100*(1-climate/initial)}

    totals = {r["offer"]: r for r in table(out/"portfolio_total.csv")}
    offers = table(out/"portfolios.csv")
    deficits = {}
    for label in ("Count2", "Budget2"):
        rows = [r for r in offers if r["offer"] == label]
        assert len(rows) == 23 and {r["country"] for r in rows} == countries
        assert len({Q(r["rate"]) for r in rows}) == 2
        assert sum(Q(r["beta"]) > 0 for r in rows) == 19
        assert all(min(Q(r[k]) for k in ("E_margin","B_margin","C_margin")) >= 0
                   and r["guarded"] == "1" for r in rows)
        gaps = {r["country"]: Q(r["D"]) for r in rows}
        for r in rows:
            close(Q(r["D"]), max(0,Q(r["W"])-Q(r["cap"])))
        total = totals[label]
        assert (total["rates"],total["K"],total["failures"]) == ("2","19","0")
        assert int(total["over"]) == sum(x > 0 for x in gaps.values())
        close(sum(gaps.values()),total["D"])
        deficits[label] = gaps
        result[label+"_deficit"] = sum(gaps.values())
        result[label+"_claimants"] = sum(x > 0 for x in gaps.values())
    result["saving_between_offers"] = result["Count2_deficit"]-result["Budget2_deficit"]
    result["Greece_saving"] = deficits["Count2"]["Greece"]-deficits["Budget2"]["Greece"]

    # S6.4: five disjoint necessary rate intervals and the Dutch positive gap.
    rates = {r["country"]:r for r in table(out/"rate_count.csv")}
    assert rates["Italy"]["open_upper"] == ".181"
    assert rates["Belgium"]["open_lower"] == ".181"
    assert rates["Slovenia"]["open_upper"] == rates["Latvia"]["open_lower"] == ".270021"
    strips = table(out/"strips.csv")
    assert len(strips) == 2347
    keys = {(r["country"],int(r["allowance"]),Q(r["left"]),Q(r["right"])) for r in strips}
    assert {(n,0,Q(l),Q(h)) for n,l,h in (("Belgium",".18475","8"),
            ("Greece","0",".18475"),("Greece",".26","8"),("Slovenia","0",".26"))} <= keys
    dutch = next(r for r in table(out/"boundaries.csv") if r["quantity"] == "D_inf")
    assert Q(dutch["exact"]) > 0
    # Two rates can accommodate at most two of these five disjoint intervals;
    # the Netherlands is a sixth country. Exactly four deficits therefore
    # leave Denmark and Slovakia inside their ceilings. Their exclusions
    # force one rate in each of the two remaining open intervals.
    intervals = ((Q(0),Q(".181")),(Q(".181"),Q(".18475")),
                 (Q(".18475"),Q(".26")),(Q(".26"),Q(".270021")),
                 (Q(".270021"),None))
    assert all(a[1] == b[0] for a,b in zip(intervals,intervals[1:]))
    minimum_count = len(intervals)+1-2
    new = partitions(table(out/"four_claimants.csv"))
    assert len(new) == len(CASES)
    allowance = defaultdict(list)
    for n,a,l,h,H in new:
        allowance[n].append(a)
    strict_bound = sum(min(a) for a in allowance.values())
    assert result["Count2_claimants"] == minimum_count
    assert result["Budget2_deficit"] <= 25000000 < strict_bound
    assert result["Budget2_claimants"] == minimum_count+1
    result.update(four_claimants_strict_lower_bound=strict_bound,
                  Budget2_guaranteed_saving_strict_lower_bound=strict_bound-result["Budget2_deficit"],
                  minimum_claimants_at_25_million=result["Budget2_claimants"],
                  four_claimant_rectangles=sum(map(len,new.values())),
                  total_strip_rectangles=len(strips)+sum(map(len,new.values())))

    finance = next(r for r in table(out/"financing.csv") if
                   (r["rule"],r["assignment"],r["K"]) == ("local","flexible","20"))
    result["full_base_limiting_percent"] = 100*Q(finance["D_inf"])/Q(finance["S_sup"])
    result["full_base_buffer_at_0_57_percent"] = Q(57,10000)*Q(finance["S_at_offer"])-Q(finance["D_at_offer"])
    caps, menu = {}, defaultdict(list)
    for row in table(out/"rebase_country.csv"):
        name, amount = row["country"], Q(row["cap"])
        assert caps.setdefault(name,amount) == amount
        if row["objective"] == "W":
            close(row["extra"],max(0,Q(row["infimum"])-amount))
            menu[name].append(row)
    assert set(caps) == set(menu) == countries
    assert all(len({(r["rate"],r["positive"]) for r in rows}) == len(rows) for rows in menu.values())
    by_w, by_d = best_allocation(menu,0), best_allocation(menu,1)
    totals = {(int(r["K"]),r["objective"]):Q(r["infimum"])
              for r in table(out/"rebase_total.csv") if r["group"] == "free" and r["objective"] in ("W","extra")}
    assert {k for k,_ in totals} == by_w.keys() == by_d.keys()
    for k in by_w:
        close(by_w[k][0], totals[k,"W"])
        close(by_d[k][1], totals[k,"extra"])
    w = min(v for (k,obj),v in totals.items() if obj == "W")
    d = min(v for (k,obj),v in totals.items() if obj == "extra")
    joint = [k for k in sorted(by_w) if totals[k,"W"] == w and totals[k,"extra"] == d]
    assert joint
    for k in joint:
        close(by_w[k][0],w)
        close(by_w[k][1],d)
    k = joint[0]
    adjusted = sum(caps.values())
    s = adjusted-w+d
    result.update(reduced_base_K=k, reduced_base_cap=adjusted, reduced_base_W_inf=w,
                  reduced_base_D_inf=d, reduced_base_S_limit=s,
                  reduced_base_limiting_percent=100*d/s,
                  reduced_base_gap_at_0_57_percent=d-Q(57,10000)*s)
    # Exact comparisons above use the stored decimal values. Retain the joint
    # limiting allocation so its feasibility and both-rate condition are visible.
    with (out/"rebase_assignment.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("country","rate","positive"))
        writer.writerows((n,float(rate),positive) for n,rate,positive in by_w[k][2])
    with (out/"financing_summary.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("quantity","value"))
        writer.writerows((name,float(value) if isinstance(value,Q) else value) for name,value in result.items())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("schedule",type=Path)
    p.add_argument("results",type=Path)
    args = p.parse_args()
    summarize(args.schedule,args.results)


if __name__ == "__main__":
    main()
