"""Small exact checks for exposure, transfer costs and attainment."""

import itertools
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import continuous_beta as cb
import safeguards as sg


def direct(prepared, rate, beta, targets):
    """Enumerate all actions at a single beta without using response intervals."""
    _, (e, b, c, a), p = prepared
    floors = [0]*3
    costs = dict(T=0, W=0)
    for ei, bi, ci, ai in zip(e, b, c, a):
        transfers = [Q(rate)*d + beta*f for d, f in zip(ai, bi)]
        payoff = [d+y for d, y in zip(ei, transfers)]
        top = max(payoff)
        chosen = payoff.index(top)
        band = Q(1e-4)*max(1 << p, max(map(abs, ei)))
        admitted = [h for h, z in enumerate(payoff) if top-z <= band]
        costs["T"] += transfers[chosen]/(1 << p)
        costs["W"] += max(transfers[h] for h in admitted)/(1 << p)
        for k, row in enumerate((ei, bi, ci)):
            floors[k] += min(row[h] for h in admitted)
    feasible = {k for k, y in targets.items()
                if all(Q(v, 1 << p) >= Q(cb.floor_effective(float(f)))
                       for v, f in zip(floors, y))}
    return costs, feasible


def exhaustive(prepared, rate, targets):
    """Check all pairwise intersections, including irrelevant ones."""
    events = {Q(0)}
    _, (e, b, _, a), p = prepared
    for ei, bi, ai in zip(e, b, a):
        for i, j in itertools.combinations(range(13), 2):
            db = bi[i] - bi[j]
            if not db:
                continue
            dc = Q(rate)*(ai[j]-ai[i])
            du = dc + ei[j]-ei[i]
            band = Q(1e-4)*max(1 << p, max(map(abs, ei)))
            for diff in (dc, du, du-band, du+band):
                if diff/db > 0:
                    events.add(diff/db)
    ordered = sorted(events)
    best = {k: {} for k in targets}

    def update(costs, feasible, point):
        for k in feasible:
            for name, value in costs.items():
                pair = value, 1-point
                if name not in best[k] or pair < best[k][name]:
                    best[k][name] = pair

    # Two interior evaluations recover the limit of each affine segment.
    for x, y in zip(ordered, ordered[1:]+[ordered[-1]+1]):
        if x:
            update(*direct(prepared, rate, x, targets), True)
        z = (y-x)/3
        a1, g1 = direct(prepared, rate, x+z, targets)
        a2, g2 = direct(prepared, rate, x+2*z, targets)
        if g1 != g2:
            raise AssertionError("Feasibility changed inside an interval")
        update({o: 2*a1[o]-a2[o] for o in a1}, g1, False)
    return best


class SafeguardTests(unittest.TestCase):
    def test_sweep(self):
        targets = {"A": (-20, 1, -20), "B": (5, 2, 1), "C": (6, 7, 5)}
        for seed in range(8):
            raw = np.random.default_rng(seed).integers(-3, 4, (3, 13, 3)).astype(float)
            raw[:, :, 1] += 4
            raw[:, 12, :] = raw[:, 0, :]  # Include a duplicate action.
            for rule in sg.RULES:
                with self.subTest(seed=seed, rule=rule):
                    inputs = sg.eligibility(cb.exact_arrays(raw), rule)
                    best = sg.sweep(inputs, .5, targets)[0]
                    result = {k: {o: (x["value"], 1-x["point"]) for o, x in v.items()}
                              for k, v in best.items()}
                    self.assertEqual(result, exhaustive(inputs, .5, targets))

    def test_cap_attainment(self):
        # If W can approach 3 only from above, a cap of 3 cannot be met.
        for cap, amount, open_limit in [(4, 0, 0), (3, 0, 1), (2, 1, 1)]:
            row = dict(infimum=Q(3), cap=Q(cap), attained=False)
            self.assertEqual(sg.costs(row, "raise")[:2], (amount, open_limit))


if __name__ == "__main__":
    unittest.main()
