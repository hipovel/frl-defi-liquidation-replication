"""Check the joint account and budget window for the incremental-cost objective.

Run python3 -B window.py for exact rational checks with the standard library.
Optionally pass the path to figure02.npz to check all archived cells with NumPy.
The script reads inputs and prints diagnostics. It does not write any files.
"""
from argparse import ArgumentParser
from bisect import bisect_left, bisect_right
from fractions import Fraction as Q
from pathlib import Path

from replicate import B, BETA, C, D, G, GAMMA, HC, K, L, MD, MV, T, UB, V, bounds

P = Q(3, 10)  # Probability over the entire horizon, distinct from both table cases.
ALPHA = HC / L
Z_MIN = max(Q(0), (ALPHA-1)/(1-L), ALPHA+GAMMA-1)
Z_MAX = ALPHA
LEVELS = (2, 4, 6, 8)  # The plot labels 2, 4 and 6. Check 8 as an additional tail diagnostic.
# At the open upper budget limit, repayment r/D tends to L*z for these inputs.
SLOPE = P*BETA*L + K*L - C*T*(1-L)
INTERCEPT = -P*BETA*GAMMA - K - C*T


def debt_bounds(z):
    """Closed bounds in dollars for a ratio z in (Z_MIN, Z_MAX]."""
    return max(MD, MV/z), MD*ALPHA/z


def budget_bounds(z):
    """Both endpoints are excluded. The unit is affordable principal per debt."""
    return ALPHA-z, min(1-L*z, 1-GAMMA)


def margin(z, debt, xi):
    """Dollar comparison at xi = affordable principal / initial debt."""
    r = debt * min(1-xi, z/(1+BETA))
    return P*BETA*(r-GAMMA*debt) - G - debt*(K*xi+C*T*(z+xi))


def uniform_gap(z, debt):
    """Limit of margin as xi rises to its open upper endpoint, in dollars."""
    return debt*(SLOPE*z+INTERCEPT)-G


def contour_debt(z, level):
    return (level+G)/(SLOPE*z+INTERCEPT)


def check(ok, name):
    if not ok:
        raise ArithmeticError(name)


def check_window():
    check(MD == MV == 2000 and 0 < L < 1/(1+BETA), "balance and price inputs")
    check(HC >= max(L,1-GAMMA+L*(1+BETA)*GAMMA) and (1+BETA)*GAMMA <= 1,
          "post-liquidation conditions")
    check(Z_MIN == Q(1200,1411) and Z_MAX == Q(95,83), "ratio endpoints")
    x0, x1 = budget_bounds(Z_MIN)
    check(x0 == x1 == Q(5,17) < 1-GAMMA, "empty left endpoint and active upper bound")
    check(budget_bounds(Z_MAX) == (0,Q(1,20)) and debt_bounds(Z_MAX) == (MD,MD),
          "included right endpoint")
    check(debt_bounds(Z_MIN) == (Q(7055,3),Q(8075,3)), "limiting debt balances")
    check(L*Z_MIN == Q(12,17) and 1+(1-L)*Z_MAX == Q(1983,1660), "uniform limits")
    # G/debt <= G/MD. Bound xi and z+xi separately throughout the open window.
    cost_ceiling = G/MD + K*x1 + C*T*(1+(1-L)*Z_MAX)
    gain_floor = BETA*(L*Z_MIN-GAMMA)
    check(cost_ceiling < Q(".002844") < Q(".277")*gain_floor, "sufficient probability")
    check(cost_ceiling/gain_floor == Q(1464408,5301625) < Q(".277") < P,
          "conservative probability cutoff")
    print(f"z in ({Z_MIN}, {Z_MAX}], debt in [{MD}, {MD*ALPHA/Z_MIN}) USD across accounts")
    print(f"Conservative probability ratio {cost_ceiling/gain_floor} "
          f"({float(cost_ceiling/gain_floor):.10f}). P >= 0.277 suffices.")

    # With a positive coefficient of debt, extremize on the debt boundaries.
    # Along d=M/z the derivative has sign -INTERCEPT. Along d=MD it has sign SLOPE.
    check(SLOPE>0 and INTERCEPT<0 and SLOPE*Z_MIN+INTERCEPT>0, "monotonicity")
    infimum = uniform_gap(Z_MIN, MV/Z_MIN)
    maximum = uniform_gap(Z_MAX, MD)
    check(infimum == Q(6457,4380) and maximum == Q(976379,121180), "envelope extrema")
    print(f"All-budget dollar bound in ({float(infimum):.9f}, {float(maximum):.9f}] (rounded)")
    for level in LEVELS:
        # Left entry is on the upper debt boundary or the excluded ratio limit.
        # Right exit is on one of the two pieces of the lower debt boundary.
        left = max(Z_MIN, INTERCEPT/((level+G)/(MD*ALPHA)-SLOPE))
        right = (INTERCEPT/((level+G)/MV-SLOPE) if level < uniform_gap(Q(1),MD)
                 else ((level+G)/MD-INTERCEPT)/SLOPE)
        check(Z_MIN<=left<right<=Z_MAX, "contour domain")
        for z in (left,(left+right)/2,right):
            lo,hi = debt_bounds(z)
            d = contour_debt(z,level)
            check(lo<=d<=hi and margin(z,d,budget_bounds(z)[1])==level, "contour")
        bracket = "(" if left==Z_MIN else "["
        print(f"USD {level} contour, 100*(z-1) in {bracket}{float(100*(left-1)):.6f}, "
              f"{float(100*(right-1)):.6f}] percent (rounded)")

    z, xi = V/D, UB/D
    lo,hi = budget_bounds(z)
    check(z==Q(26,25) and D==2100 and B==260 and G+(1+K)*D*xi==B, "marker")
    check(debt_bounds(z)[0]<=D<=debt_bounds(z)[1] and lo<xi<hi, "marker feasibility")
    check((100*lo,100*xi,100*hi)==(Q(868,83),Q(170000,14007),Q(342,25)), "budget axis")
    cashlo, cashhi = (G+(1+K)*D*u for u in (lo,hi))
    check(Q("224.715")<cashlo<Q("224.725") and Q("292.415")<cashhi<Q("292.425"), "cash limits")
    print(f"Strict cash endpoints USD {float(cashlo):.9f} and {float(cashhi):.9f} (rounded)")
    whole = uniform_gap(z,D)
    actual = margin(z,D,xi)
    example = bounds(P,250)
    check(whole==margin(z,D,hi)==Q(10750933,1825000), "all-budget comparison")
    check(example["coarse_gap"]==(actual,actual) and 0<whole<actual<example["gap"][0],
          "fixed budget and exact repayment comparisons")
    print(f"Marker (4%, USD {D}), affordable principal {float(100*xi):.9f}% of debt")
    print(f"All-budget bound USD {float(whole):.9f}, fixed-budget bound USD {float(actual):.9f}, "
          f"repayment optimum less deposit cost USD {float(example['gap'][0]):.9f} (rounded)")


def check_archive(path):
    """Check original axes, mesh, exact inclusion mask and all 258,000 margins."""
    import numpy as np

    # The first archived coordinate is offset by 0.000001 percentage points.
    e0, e1 = 100*(Z_MIN-1)+Q(1,10**6), 100*(Z_MAX-1)
    equity = [e0+(e1-e0)*i/599 for i in range(600)]
    debts = [MD+(2710-MD)*j/429 for j in range(430)]
    e, d = np.array(equity,dtype=float), np.array(debts,dtype=float)
    shape = (len(d),len(e))
    mask = np.zeros(shape,dtype=bool)
    expected = np.empty(shape,dtype=float)
    for i,percent in enumerate(equity):
        z = 1+percent/100
        low,high = debt_bounds(z)
        mask[bisect_left(debts,low):bisect_right(debts,high),i] = True
        coefficient = SLOPE*z+INTERCEPT
        check(margin(z,MD,budget_bounds(z)[1]) == MD*coefficient-G, "column identity")
        expected[:,i] = [float(coefficient*debt-G) for debt in debts]

    with np.load(path,allow_pickle=False) as data:
        for key,reference,atol in (
            ("e",e,1e-12), ("d",d,1e-12), ("E",np.broadcast_to(e,shape),1e-12),
            ("DD",np.broadcast_to(d[:,None],shape),1e-12), ("margin",expected,1e-12)
        ):
            array = data[key]
            check(array.shape==reference.shape and np.isfinite(array).all(), key)
            np.testing.assert_allclose(array,reference,rtol=0,atol=atol,err_msg=key)
        check(data["inside"].dtype == bool and np.array_equal(data["inside"],mask), "mask")
        count = int(mask.sum())
        check(count==82448, "inside count")
        actual = data["margin"]
        counts = [int(np.count_nonzero(mask & (actual>level))) for level in LEVELS]
        check(counts==[79701,44553,12018,14], "counts above contours")
        print(f"PASS. {mask.size} archived cells, {count} inside. "
              f"Maximum absolute margin error {np.max(np.abs(actual-expected)):.3g} USD.")
        print(f"Inside cells above {LEVELS} USD respectively: {counts}.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("archive",nargs="?",type=Path,help="optional path to figure02.npz")
    args = parser.parse_args()
    check_window()
    print("PASS. Rational checks of window, contours and representative account.")
    if args.archive is not None:
        check_archive(args.archive)
