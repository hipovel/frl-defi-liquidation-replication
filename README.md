# When preserving debt reduces liquidation costs in decentralized lending

All amounts are in debt-asset units, valued at one dollar each in this constructed example. Time is in years. This package evaluates analytical formulas. The two input arrays are model outputs. The grid contains no transaction sample or weights.

## Replication files and data provenance

This repository contains the code and model-generated data needed to
reproduce Figures 1 and 2 and the results in Table 1 of the article.

The two input arrays originate from the
[original reproduction repository, commit 1b1ba35](https://github.com/hipovel/defi-liquidation-reproduction/tree/1b1ba3515798a0019e2f3a1f8e380132896ba549).
Both arrays are included here.
The independent rational tests in this folder also verify the fixed-fee waiting condition in Eq. (6) and Appendix B. Use the tests below for the exact zero. Its proof does not follow from the cost of one deposit.

## Run the local checks

Use Python 3.9 or newer with the standard library. From this directory, run `python3 -B replicate.py` to recalculate the results and check the two saved CSV files byte for byte. Run `python3 -B replicate.py --write` to regenerate them. No installation or network access is required.

- `table.csv` gives the six A1 costs at each probability. The first three use incremental cost and the last three use limited liability. The 250-unit addition is the main illustration. The 220-unit addition checks that a cheaper feasible choice exists. Costs are rounded to four decimal places.
- `results.csv` records outward-rounded lower and upper endpoints and short exact fractions where available. Amounts, health factors, probabilities and years are in levels. Subtract unrounded costs to obtain comparisons. Both entry cutoffs ending in `_inf` are strict. The affordable principal limit is inclusive.
- `replicate.py` contains the inputs, the formulas and the consistency checks. To query a point, import `bounds` and call `bounds('1/8', 250)`. It returns pairs of exact rational endpoints. Use `None` for the probability 1 − exp(−24). The functions `geometry(250)` and `thresholds(250)` expose the account and probability comparisons.

## Table 1 and the two figures

Run `python3 -B table_values.py` to verify the four bold repayment optima and the final row of Table 1. The two 250 rows of `table.csv` supply the first three table rows. Bounds use unrounded rational intervals and truncate to cents. The low-probability wealth column uses the fixed fee test, independently of the sign of the deposit comparison.

Run `python3 -B paths.py` to check the 500 health factor pairs and `python3 -B window.py` for the exact account and budget calculations. The optional flag `--write` for paths.py updates paths.dat. These checks and the cost calculations need only the standard library.

### Rebuild the vector PDFs

The two original grid files are included in this package. If working directly from the source tree, copy `figure01.npz` and `figure02.npz` from the [pinned data directory](https://github.com/hipovel/defi-liquidation-reproduction/tree/1b1ba3515798a0019e2f3a1f8e380132896ba549/reproduction/data) into an empty working directory with this package's current Python scripts and requirements. Use plot_frl.py for both figures.

For optional rendering use CPython 3.12, NumPy 2.5.5 and Matplotlib 3.11.2 in a dedicated environment. The complete tested environment is pinned in `requirements.txt`. Once installed, no network access is needed.

```sh
python -m pip install -r requirements.txt
python -B window.py figure02.npz
python -B plot_frl.py
```

The plotter uses the non-interactive Agg backend, STIX fonts and embedded vector text. It verifies the SHA-256 of both original arrays, then writes `Figure_1.pdf` and `Figure_2.pdf`. Figure 1 traces both paths through the maximum affordable principal and marks the two actions at 250. Health ticks are 0.05 apart and debt ticks are 50 dollars apart. Open points are strict health cutoffs. The upper principal bound is inclusive. In continuous units the deposit threshold is 219.6144578313 and the maximum affordable amount is 254.8725637181 (both approximate). Panel (b) shows the continuous interval u₀ < U ≤ Ū. The endpoint at the health cutoff is open, and the budget endpoint is closed. Figure 2 uses the original 430 by 600 grid. Its leftmost ratio is 0.000001 percentage points inside the excluded boundary. At a common horizontal coordinate, choose a debt in the left panel and a principal share strictly between the two lines in the right panel. The color scale measures a lower bound in dollars. A 0–9 dollar scale in quarter-dollar steps covers all 82,448 valid grid points (about 1.477–8.057 dollars). Labels follow the 2, 4 and 6 dollar contours. The 14 grid values above 8 remain shaded. The exact 8 dollar level is retained in the numerical checks only. Line styles, point shapes and lightness preserve the comparisons in grayscale.

OpenAI Codex (CLI version 0.173.0-alpha.4.1) assisted with the FRL calculation and plotting code. Matplotlib renders the two figures directly from model arrays and analytical thresholds. No generative image tool is involved.

The 27.7% probability is sufficient across the joint region for the incremental-cost comparison. Figure 2 sets the probability to 30%. At 4% equity and 2,100 dollars of debt, the infimum of the conservative margin over allowable cash budgets is about 5.890922 dollars. This lower bound holds over the full eligible budget interval for that loan. Dividing by 2,100 and multiplying by 10,000 gives about 28.05 basis points over two days at P = 0.30. With cash fixed at 260, the same conservative calculation gives 6.398565 dollars. Subtracting the cost of the 250 deposit from the exact repayment optimum gives 10.255933 dollars there. All three numbers are lower bounds on the incremental value of deposit access at the illustrated budget. None is an optimized deposit value. The two probabilities in Table 1 serve a different comparison.

## Model and interpretation

The account starts with collateral 2,184, debt 2,100 and cash 260. Each positive action costs 5 plus 0.0005 times principal. The annual carrying rate is 0.03 and the horizon is two days. There are 96 independent opportunity steps and 24 decision dates, starting at time zero. At a later common time the opportunity is processed first. Liquidators request the applicable cap. The health factor is 0.83 times collateral divided by debt. Eligible accounts have a health factor below one. A0 uses a 50% cap above 0.95 and 100% otherwise. A1 also requires collateral and debt of at least 2,000 for the lower cap. The gross liquidation bonus is 5%.

Under A1 the first opportunity ends risk for every repay-only strategy on this account. The exact benchmark is the cheaper of waiting and repaying all affordable principal initially. The incremental-cost endpoints tie at 1140/2611. Limited liability favors waiting throughout the probability range. In both cases, a feasible addition enters the low cap and leaves a healthy position after liquidation, so carrying costs continue on remaining collateral until maturity.

The signed comparisons `gap` and `gap_ll` subtract the cost of a specified addition from the exact repay-only benchmark. A positive difference is a lower bound on the value of allowing addition. A negative difference alone is inconclusive. `coarse_gap` uses the uniform repayment lower bound and a conservative addition upper bound. `a0_same_hf_saving` compares two individual policies under A0. Matching the same health factor requires repayment D U / (V + U), which saves proportional fees.

For positive equity E, let b be the first liquidation charge floor in `reward_floor_b`. The separate waiting test `wait_margin_ll` equals the fixed fee minus P times max(E − b, 0). Conditional on a first intervention at a decision date, the probability of a subsequent opportunity is at most P. Gross collateral carrying cost cannot fall relative to waiting before the first opportunity. A nonnegative test therefore certifies zero limited-liability value for this account. The row `class_value_ll` appears only when this test succeeds. Its sufficient probability bound is distinct from a witness crossing.

### Charges on the liquidation event

Run `python3 -B table_values.py` for the repayment endpoints and Table 1 bounds. To check the interpretation in Section 5, waiting retires 2,184 / 1.05 = 2,080. The shortfall is 20, the liquidation charge is 104 and lost equity is 84. At maximum repayment the liquidation charge is 0.05 times (2,100 minus the affordable principal) or about 92.26. These amounts are conditional on liquidation. The expected costs in the table include the appropriate fees, event probability and carry.

## Numerical guarantees

For per-step survival q, horizon probability is P = 1 − q^96 and expected time to the first opportunity or maturity is a = (T/96) sum of q^j for j from 0 to 95. Alternating Taylor sums of orders 19 and 20 enclose exp(−1/4). For any specified rational P, integer comparisons enclose the 96th root of 1 − P. The script uses rational arithmetic throughout and rounds bounds outward only for display.

The witness crossing is isolated by bisecting q with exact signs. For either objective each endpoint cost less the addition cost is affine in P plus a positive multiple of a. The coefficient is 0.03 times (2,184 − 1,102.5). Since a is concave in P, the smaller difference is concave too. It is negative at the P = 0 limit and positive at the P = 1 limit, giving one crossing. The reported thresholds describe these comparisons. They do not locate the onset of positive value for the entire policy class.
