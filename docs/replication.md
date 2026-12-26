# Methods and file guide

The two input parts reconstruct the European extract from [Hawthorne et al. (2026)](https://doi.org/10.5061/dryad.b2rbnzsvt). The program joins them and checks the database checksum before use. `inputs/SOURCE.json` records its provenance. Supplementary material S1 gives the equations, units and proofs.

| Results | Location |
|---|---|
| Initial regional schedule and supporting bounds | `data/fixed_groups/`, `certificates/` |
| National feasible options and joint policies | `data/safeguards/` |
| Initially paid losses and responses | `data/experiments/incidence.csv`, `changes.csv` |
| National local outcomes after recalibration | `data/experiments/sites.csv`, `five_sites.csv` |
| Italian offers and land-use transitions | `data/experiments/italy_accounts.csv`, `italy_transitions.csv` |
| Financing and retention limits | `data/experiments/financing.csv`, `critical.csv` |
| Five-rate offer | `data/experiments/national.csv` |
| Dutch lower bound and minimum rate count | `data/experiments/continuous_*.csv`, `rate_count*.csv` |
| Independent calculation and sensitivity | `data/experiments/envelope_*.csv`, `bands_*.csv`, `prices_*.csv`, `rebase_*.csv` |

T is the payment at the canonical maximizing actions. W is the largest payment over admissible choices. K counts countries paying a biodiversity supplement. All monetary amounts are annual 2015 US dollars. An attainment flag of zero denotes an open bound. Exact rational rates and bounds are included where needed; rounded values in formatted tables are for presentation.

`code/plots.py` draws the article figures from these tables. `code/italy.py` compares the two reported Italian offers without optimizing a new policy. Both use the same action ordering and tie rule as the national calculations. The row-level transitions describe canonical choices, not observed land-use changes.

The initial regional construction is retained with its original verification records. `check/starting_policy.py DATABASE OUTPUT` rechecks its dominance exclusions, interval coverage and feasible offers. The interval certificate concerns the original contract and primary requirements; it is not a result for the later local eligibility condition.

## Additional comparisons

Quick checks the file manifest and database, reconstructs the posted offer and verifies both original partitions. It recomputes the additional exclusions from the coefficients, checks the Dutch boundary and tests the offers in the following tables. Core also builds the original partitions, solves the main national and joint problems, traces changes across sites and finds affordable retention levels. Core regenerates the four-claimant rectangles in Table S10; Quick checks their residuals directly from the coefficients. Full recomputes every experiment table, including the independent envelope estimates and the alternative rules, grids and response scales. The original model inputs and initial coverage certificates remain inputs in every mode.

| Question | Files in `data/experiments/` |
|---|---|
| Which initially paid losses persist? | `cohort.csv`, `loss_cohorts.csv` and `outcomes.csv` |
| What changes in Italy? | `italy_test.csv` and `italy_loss.csv` |
| Which rates can share a budget? | `boundaries.csv`, `strips.csv` and `four_claimants.csv` |
| Which offers meet the guarantees? | `portfolios.csv`, `portfolio_total.csv` and `bonuses.csv` |
| What if contributors withdraw or managers change their responses? | `pool.csv`, `stress.csv`, `fixed_targets.csv`, `reoptimized.csv` and `scale_*.csv` |

L19 and L20 refer to the flexible offers at 0.18 and 0.27. O19 uses the original rule. F in OF19 means fixed assignment. L5 and Five denote the five-rate offer. Count and Budget correspond to Table S9. Alt4 changes Latvia alone. Grid5 and Cents20 use exact decimal prices. Print rows test transcription of eight decimal places. Mixed precedes the six bonuses. Neither the Print rows nor Mixed meet all commitments. Portfolio margins use nominal floors. The guarded flag tests effective floors with the wider numerical band in Section S3. Other offers use the binary values obtained by reading the rate columns as doubles.

In `strips.csv`, allowance is the additional national budget. Left, right and top describe the tested domain. Each closed rectangle records a failed constraint and its positive residual. Section S6 explains the exterior bounds. `four_claimants.csv` contains the separate tests for Table S10 with the same columns. `check/domain.py` provides `certify((database, policy_row, (extra, left, right, H)))`; pass the interval endpoints as exact decimal strings. `check/verify_strips.py DATABASE SCHEDULE CERTIFICATE` independently checks coverage, exterior bounds and residuals. `financing_summary.csv` reports the financing comparisons and payment-base limits; `rebase_assignment.csv` gives the joint limiting allocation. The rate in an open cell of `reoptimized.csv` denotes its lower endpoint. Grid zero permits continuous rates. A positive grid is the number of increments per dollar. In the fixed-target tests, a missing country has no feasible offer at either climate rate.

To draw just the figures from the supplied data, use `python code/plots.py data/experiments new_figures`.
