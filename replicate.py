"""Rational replication of the illustrative account. Python standard library only."""
import argparse
import csv
import io
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path

# Debt numeraire, normalized to one dollar in this illustration. Time is in years.
D, V, B = Q(2100), Q(2184), Q(260)
L, HC, BETA, GAMMA = Q(".83"), Q(".95"), Q(".05"), Q(".5")
MD, MV = Q(2000), Q(2000)
G, K, C, T, N = Q(5), Q(".0005"), Q(".03"), Q(2, 365), 96
STRIDE = 4  # Decisions at steps 0,4,...,92 after any co-timed opportunity.
UB = (B - G) / (1 + K)
E = V - D
SEIZED = (1 + BETA) * GAMMA * D
WAIT_LOSS = BETA * min(D, V / (1 + BETA))
REPAY_LOSS = BETA * min(D - UB, V / (1 + BETA))
ADD_LOSS = BETA * GAMMA * D
WAIT_LL, REPAY_LL = min(E, WAIT_LOSS), min(E + UB, REPAY_LOSS)
REWARD_FLOOR = BETA * min(GAMMA * (D-UB), V/(1+BETA))
MAX_SAVING = max(Q(0), E-REWARD_FLOOR)


def fee(u):
    return G + K * u if u > 0 else Q(0)


def geometry(addition=250):
    """Exact account data, including repayment matched on the post-action HF."""
    u = Q(str(addition))
    x = D * u / (V + u)
    return dict(
        debt=D, collateral=V, cash=B, equity=E, initial_hf=L*V/D,
        affordable_principal=UB, repay_gate_max=D-MD, repay_hf_inf=D-L*V/HC,
        add_hf_inf=HC*D/L-V, cure_min=D-L*V, affordable_repay_hf=L*V/(D-UB),
        add_hf=L*(V+u)/D, equal_principal_repay_hf=L*V/(D-u),
        equal_principal_debt=D-u, same_hf_repay=x, same_hf_debt=D-x,
        same_hf_fee=fee(x), add_fee=fee(u), fee_saving=fee(u)-fee(x),
        max_repay_fee=fee(UB), add_residual_debt=(1-GAMMA)*D,
        add_residual_collateral=V+u-SEIZED,
        add_post_hf=L*(V+u-SEIZED)/((1-GAMMA)*D),
        wait_loss=WAIT_LOSS, repay_loss=REPAY_LOSS, add_loss=ADD_LOSS,
        wait_loss_ll=WAIT_LL, repay_loss_ll=REPAY_LL,
        reward_floor_b=REWARD_FLOOR, max_wealth_saving=MAX_SAVING,
        principal_slack=UB-u, cash_after_add=B-u-fee(u),
        add_cost_excess_over_220=(u-220)*(K+C*T),
    )


def _duration(q):
    """Expected duration up to the first opportunity or maturity, q per-step survival."""
    return T if q == 1 else (T/N) * (1 - q**N) / (1 - q)


@lru_cache(maxsize=4096)
def _clock(p):
    if p is None:
        # Alternating Taylor sums of odd/even order bracket exp(-24/96).
        term = total = Q(1)
        for i in range(1, 21):
            term *= -Q(24, N*i)
            total += term
        lo, hi = total-term, total
        p_lo, p_hi = 1-hi**N, 1-lo**N
    else:
        if not 0 <= p <= 1:
            raise ValueError("Use a horizon probability in [0,1].")
        if p in (0, 1):
            return (p, p), (_duration(1-p),)*2
        # Enclose q=(1-P)^(1/N) on a decimal lattice using only integer powers.
        scale = 10**23
        left, right = 0, scale
        target = (p.denominator-p.numerator) * scale**N
        while right-left > 1:
            mid = (left+right)//2
            if p.denominator * mid**N <= target:
                left = mid
            else:
                right = mid
        lo, hi = Q(left,scale), Q(right,scale)
        p_lo = p_hi = p
    return (p_lo,p_hi), (_duration(lo),_duration(hi))


def _costs(p, a, u):
    """Point formulas for P and expected duration a. Only the specified account."""
    carry = C * V * a
    wait = carry + p*WAIT_LOSS
    repay = carry + fee(UB) + p*REPAY_LOSS
    wait_ll = carry + p*WAIT_LL
    repay_ll = carry + fee(UB) + p*REPAY_LL
    after = V + u - SEIZED
    add = fee(u) + p*ADD_LOSS + C*(after*T + SEIZED*a)
    add_ll = add - p*(ADD_LOSS - min(E+u, ADD_LOSS))
    x = D * u / (V+u)
    # Under A0 the HF-matched repayment reaches the same low cap.
    # Its collateral and debt are both scaled by V/(V+u).
    matched = fee(x) + (add-fee(u))*V/(V+u)
    return dict(
        P=p, a_T=a, wait=wait, repay=repay, add=add, repay_only=min(wait,repay),
        wait_ll=wait_ll, repay_ll=repay_ll, add_ll=add_ll,
        repay_only_ll=min(wait_ll,repay_ll), a0_same_hf_cost=matched,
        coarse_gap=p*(REPAY_LOSS-ADD_LOSS)-fee(UB)-C*T*(V+UB),
    )


def bounds(probability=None, addition=250):
    """Map metrics to certified (lower, upper) Fraction pairs. None gives 1-exp(-24)."""
    u = Q(str(addition))
    if not HC*D/L-V < u <= UB:
        raise ValueError("The witness must be affordable and strictly enter the low cap.")
    (p0,p1), (a0,a1) = _clock(None if probability is None else Q(str(probability)))
    # Each point cost above is nondecreasing in both inputs. Subtract outward.
    low, high = _costs(p0,a0,u), _costs(p1,a1,u)
    out = {k:(low[k],high[k]) for k in low}
    for k, x, y in (("gap","repay_only","add"), ("gap_ll","repay_only_ll","add_ll"),
                    ("a0_same_hf_saving","add","a0_same_hf_cost")):
        out[k] = low[x]-high[y], high[x]-low[y]
    # A first intervention costs at least G. Its conditional chance of a later
    # opportunity cannot exceed P. This is a sufficient test for waiting.
    out["wait_margin_ll"] = G-p1*MAX_SAVING, G-p0*MAX_SAVING
    out["class_lower_ll"] = tuple(max(Q(0), v) for v in out["gap_ll"])
    if out["wait_margin_ll"][0] >= 0:
        out["class_value_ll"] = Q(0), Q(0)
    return out


def _crossing(u, ll):
    """Bracket the unique zero of the witness comparison using per-step survival."""
    def gap(q):
        result = _costs(1-q**N, _duration(q), u)
        suffix = "_ll" if ll else ""
        return result["repay_only"+suffix] - result["add"+suffix]

    # With q=(1-P)^(1/N), the gap is a concave function of P for this account.
    # The signs at q=0 and q=1 correspond to the P=1 and P=0 limits.
    lo, hi = Q(0), Q(1)
    if not gap(lo) > 0 > gap(hi):
        raise ArithmeticError("The required endpoint signs failed.")
    for _ in range(68):
        mid = (lo+hi)/2
        if gap(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 1-hi**N, 1-lo**N


def thresholds(addition=250):
    """Exact switch or enclosing probability pairs. None means no interior switch."""
    u = Q(str(addition))
    bounds(0,u)  # Validate the witness.
    def switch(w,r):
        if w-r <= fee(UB):
            return None
        p = fee(UB)/(w-r)
        return p,p
    p = (fee(UB) + C*T*(V+UB))/(REPAY_LOSS-ADD_LOSS)
    return dict(switch=switch(WAIT_LOSS,REPAY_LOSS), switch_ll=switch(WAIT_LL,REPAY_LL),
                coarse_zero=(p,p), wait_sufficient_ll=(G/MAX_SAVING,)*2,
                witness_zero=_crossing(u,False),
                witness_zero_ll=_crossing(u,True))


def _decimal(x, upper=False, digits=14):
    """Display an endpoint with directed rounding, including negative amounts."""
    scale = 10**digits
    n = -((-x*scale)//1) if upper else (x*scale)//1
    whole, rest = divmod(abs(n),scale)
    return ("-" if n<0 else "") + f"{whole}.{rest:0{digits}d}"


def _require(test, label):
    if not test:
        raise ArithmeticError(label)


def report():
    buf = io.StringIO()
    rows = csv.writer(buf, lineterminator="\n")
    rows.writerow(["case","addition","metric","lower","upper","exact_if_short"])

    def emit(case,u,k,pair):
        if pair is None:
            rows.writerow([case,u,k,"","","no interior switch"])
            return
        lo,hi = pair
        _require(0 <= hi-lo < Q("1e-15"), k)
        exact = str(lo) if lo==hi and lo.denominator<10**23 else ""
        rows.writerow([case,u,k,_decimal(lo),_decimal(hi,True),exact])

    h0 = L*V/D
    _require(B>G and V>=MV and 0<h0<1 and E>0, "initial state")
    _require(1 <= D/MD <= HC/h0 and (HC-h0)/L < UB/D < min(1-h0,1-GAMMA),
             "joint debt and budget window")
    _require(HC>=max(L,1-GAMMA+L*SEIZED/D) and SEIZED<=D, "low-cap reset")
    _require((1-GAMMA)*MD>=1000 and (HC/L-(1+BETA)*GAMMA)*MD>=1000,
             "residual balances")
    _require(REWARD_FLOOR==Q(61535,1334) and G/MAX_SAVING==Q(6670,50521),
             "first-intervention bound")
    _require(N%STRIDE==0 and all(0<N-j<=N for j in range(0,N,STRIDE)),
             "remaining opportunity count")
    for u in (250,220):
        geo = geometry(u)
        x = geo["same_hf_repay"]
        _require(0 < x < u <= UB and D-x<MD and D-MD<D-L*V/HC, "branch checks")
        _require(HC<geo["add_hf"]==L*V/(D-x)<geo["equal_principal_repay_hf"]<1,
                 "health factors")
        _require(geo["add_post_hf"] >= 1 and E+u>=ADD_LOSS, "addition accounting")
        for k,v in geo.items():
            emit("account",u,k,(v,v))
        levels = thresholds(u)
        _require(levels["switch"]==(Q(1140,2611),)*2 and levels["switch_ll"] is None,
                 "repay-only endpoints")
        for k,v in levels.items():
            emit("threshold",u,k,v)
        for case,p in (("1-exp(-24)",None),("1/8",Q(1,8))):
            values = bounds(p,u)
            _require(values["a0_same_hf_saving"][0]>0, "A0 comparison")
            _require(values["gap"][0] > (Q("39.54") if p is None else Q("1.26")),
                     "incremental lower bound")
            if p is None:
                _require(values["wait_margin_ll"][1]<0, "waiting test inconclusive")
                _require(values["gap_ll"][0]>Q("26.16") and values["coarse_gap"][0]>0,
                         "high-probability bounds")
            else:
                _require(values["wait_margin_ll"]==(Q(2839,10672),)*2 and
                         values["class_value_ll"]==(0,0), "waiting certificate")
                _require(values["gap_ll"][1]<0 and values["coarse_gap"][1]<0,
                         "inconclusive signed comparisons")
            for k,v in values.items():
                emit(case,u,k,v)
    return buf.getvalue()


def table():
    """The six A1 costs rounded to nearest, with ties away from zero."""
    def display(pair):
        lo,hi = pair
        def rounded(v):
            return (v*10000+Q(1,2))//1
        _require(lo >= 0 and rounded(lo)==rounded(hi), "ambiguous table rounding")
        return _decimal(Q(rounded(lo),10000),digits=4)

    buf = io.StringIO()
    rows = csv.writer(buf, lineterminator="\n")
    keys = ("wait","repay","add","wait_ll","repay_ll","add_ll")
    rows.writerow(["case","addition",*keys])
    for u in (250,220):
        for case,p in (("1-exp(-24)",None),("1/8",Q(1,8))):
            vals = bounds(p,u)
            rows.writerow([case,u,*[display(vals[k]) for k in keys]])
    return buf.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate both CSV files")
    args = parser.parse_args()
    for filename,content in (("results.csv",report()),("table.csv",table())):
        target = Path(__file__).with_name(filename)
        data = content.encode("ascii")
        if args.write:
            target.write_bytes(data)
        elif not target.exists() or target.read_bytes()!=data:
            raise SystemExit(f"{filename} differs from the rational calculations.")
    print("PASS. Account, costs, thresholds and both CSV files verified.")

