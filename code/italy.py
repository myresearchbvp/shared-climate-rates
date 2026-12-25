"""Compare land-use choices under the two reported Italian payment offers."""
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

from pathlib import Path
from fractions import Fraction as Q
import argparse
import csv
import math
import sqlite3

import numpy as np
import continuous_beta as cb


def read(path):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        return list(csv.DictReader(stream))


def compare(database, policies, output):
    offers = [r for r in read(policies) if r["country"] == "Italy"
              and r["rule"] == "local" and r["assignment"] == "flexible"
              and r["objective"] == "W" and float(r["low"]) == .18
              and float(r["high"]) == .27 and float(r["share"]) == 1
              and int(r["K"]) in (19, 20)]
    offers.sort(key=lambda r: int(r["K"]))
    assert len(offers) == 2
    with sqlite3.connect(database.resolve().as_uri() + "?mode=ro", uri=True) as db:
        raw = np.array(db.execute(
            "SELECT net_econ_value,biodiversity,net_ghg_co2e FROM value "
            "WHERE country='Italy' ORDER BY sdu,scenario_id"
        ).fetchall(), float).reshape(-1, 13, 3)
    _, (e, b, c, a), p = cb.exact_arrays(raw)
    scale = 1 << p
    band = Q(1e-4)
    actions = []
    accounts = []
    for offer in offers:
        lam, beta = Q(float(offer["rate"])), Q(float(offer["beta"]))
        denominator = max(lam.denominator, beta.denominator)
        l, h = int(lam * denominator), int(beta * denominator)
        selected = []
        total_e = total_b = total_c = total_t = total_w = 0
        for ei, bi, ci, ai in zip(e, b, c, a):
            gain = [g if score >= bi[0] else 0 for g, score in zip(ai, bi)]
            transfer = [l * g + h * score for g, score in zip(gain, bi)]
            utility = [x * denominator + t for x, t in zip(ei, transfer)]
            best = max(utility)
            chosen = utility.index(best)
            selected.append(chosen)
            tolerance = band.numerator * denominator * max(scale, max(map(abs, ei)))
            admitted = [i for i, u in enumerate(utility)
                        if (best - u) * band.denominator <= tolerance]
            total_e += ei[chosen]
            total_b += bi[chosen]
            total_c += ci[chosen]
            total_t += transfer[chosen]
            total_w += max(transfer[i] for i in admitted)
        account = dict(K=int(offer["K"]), rate=offer["rate"], beta=offer["beta"],
                       units=len(e), E=total_e / scale, B=total_b / scale,
                       C20=total_c / scale, T=total_t / (denominator * scale),
                       W=total_w / (denominator * scale))
        for key in ("E", "B", "C20", "T", "W"):
            assert math.isclose(account[key], float(offer[key]), rel_tol=2e-15, abs_tol=1e-5), key
        actions.append(np.array(selected))
        accounts.append(account)

    old, new = actions
    rows = np.arange(len(raw))
    old_loss = raw[rows, old, 1] < raw[:, 0, 1]
    new_loss = raw[rows, new, 1] < raw[:, 0, 1]
    transitions = []
    changed = old != new
    for start, end in sorted(set(zip(old[changed], new[changed]))):
        ids = np.flatnonzero((old == start) & (new == end))
        transitions.append(dict(
            start=int(start), end=int(end), units=len(ids),
            new_losses=int((~old_loss[ids] & new_loss[ids]).sum()),
            recoveries=int((old_loss[ids] & ~new_loss[ids]).sum()),
            losses_both=int((old_loss[ids] & new_loss[ids]).sum()),
            dE=math.fsum(raw[ids, end, 0] - raw[ids, start, 0]),
            dB=math.fsum(raw[ids, end, 1] - raw[ids, start, 1]),
            dC20=math.fsum(raw[ids, end, 2] - raw[ids, start, 2])
        ))
    assert int(old_loss.sum()) == 1738
    assert int(new_loss.sum()) == 1969
    assert sum(r["new_losses"] - r["recoveries"] for r in transitions) == 231
    for key, name in [("dE", "E"), ("dB", "B"), ("dC20", "C20")]:
        delta = accounts[1][name] - accounts[0][name]
        assert math.isclose(math.fsum(r[key] for r in transitions), delta, rel_tol=1e-11, abs_tol=1e-5)
    output.mkdir(parents=True, exist_ok=True)
    for name, records in [("italy_accounts.csv", accounts), ("italy_transitions.csv", transitions)]:
        with (output / name).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)
    print("Italian comparison: %d changed units, %d new losses and %d recoveries." % (
        changed.sum(), sum(r["new_losses"] for r in transitions),
        sum(r["recoveries"] for r in transitions)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("policies", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    compare(args.database, args.policies, args.output)
