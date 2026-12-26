"""Check the additional numerical results at the precision reported in the article."""

import csv
import sys
from fractions import Fraction as Q
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def check(out):
    s = {r["quantity"]:Q(r["value"]) for r in read(out/"financing_summary.csv")}
    for key, expected, tolerance in (
        ("initial_cap_to_reference_production", "3.7549927027", "0.0000000001"),
        ("initial_biodiversity_payment_percent", "98.45926764", "0.00000001"),
        ("Count2_deficit", "27609381.13", ".005"),
        ("Budget2_deficit", "23255204.39", ".005"),
        ("saving_between_offers", "4354176.74", ".005"),
        ("Greece_saving", "6390000", "5000"),
        ("full_base_limiting_percent", ".569553539", ".000000001"),
        ("full_base_buffer_at_0_57_percent", "22034.20", ".01"),
        ("reduced_base_cap", "12861229242.94", ".005"),
        ("reduced_base_W_inf", "12509637232.11", ".005"),
        ("reduced_base_D_inf", "3620408.72", ".005"),
        ("reduced_base_S_limit", "355212419.56", ".01"),
        ("reduced_base_limiting_percent", "1.01922357548", ".00000000001"),
        ("reduced_base_gap_at_0_57_percent", "1595697.93", ".005"),
    ):
        assert abs(s[key]-Q(expected)) <= Q(tolerance), (key,s[key])
    for key, value in (("four_claimants_strict_lower_bound",25500000),
                       ("Count2_claimants",4),("Budget2_claimants",5),
                       ("minimum_claimants_at_25_million",5),
                       ("four_claimant_rectangles",857),("total_strip_rectangles",3204),
                       ("reduced_base_K",21)):
        assert s[key] == value, key
    assert s["Budget2_guaranteed_saving_strict_lower_bound"] > 2240000
    rows = read(out/"portfolios.csv")
    for name, countries in (("Count2",{"Belgium","Greece","Netherlands","Slovenia"}),
            ("Budget2",{"Denmark","Greece","Italy","Netherlands","Slovenia"})):
        assert {r["country"] for r in rows if r["offer"] == name and Q(r["D"]) > 0} == countries
    rows = read(out/"loss_cohorts.csv")
    assert len(rows) == 48
    for name, target in (("paid_loss",(4343,169,145)),("loss_over_5_percent",(770,49,36))):
        group = [r for r in rows if r["group"] == name]
        total, = [r for r in group if r["country"] == "Total"]
        countries = [r for r in group if r["country"] != "Total"]
        assert len({r["country"] for r in countries}) == 23 and len(countries) == 23
        for k,v in zip(("units","changed","recovered"),target):
            assert int(total[k]) == v == sum(int(r[k]) for r in countries)
    severe = {r["country"]:r for r in rows if r["group"] == "loss_over_5_percent"}
    for r in rows:
        if r["group"] == "paid_loss":
            assert all(int(severe[r["country"]][k]) <= int(r[k]) for k in ("units","changed","recovered"))
    assignment = read(out/"rebase_assignment.csv")
    assert len(assignment) == 23 and len({r["country"] for r in assignment}) == 23
    assert {Q(r["rate"]) for r in assignment} == {Q(".18"),Q(".27")}
    assert sum(int(r["positive"]) for r in assignment) == 21


if __name__ == "__main__":
    check(Path(sys.argv[1]))
    print("Additional results agree with the reported values.")
