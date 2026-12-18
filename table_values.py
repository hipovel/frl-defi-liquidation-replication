"""Certify the four repayment optima and the final row of FRL Table 1."""
from replicate import Q, bounds


def summary():
    high, low = bounds(None, 250), bounds("1/8", 250)
    best = []
    for scenario in (high, low):
        for suffix in ("", "_ll"):
            wait, pay = scenario["wait"+suffix], scenario["repay"+suffix]
            if wait[1] < pay[0]:
                key = "wait"
            elif pay[1] < wait[0]:
                key = "repay"
            else:
                raise ArithmeticError("Overlapping endpoint intervals")
            assert scenario[key+suffix] == scenario["repay_only"+suffix]
            best.append(key)
    assert best == ["repay", "wait", "wait", "wait"]

    # The feasible deposit bounds class value from below. Never round up.
    row = []
    for lo, hi in (high["gap"], high["gap_ll"], low["gap"]):
        cents = (100*lo)//1
        assert Q(cents, 100) < lo <= hi < Q(cents+1, 100)
        row.append(f">{cents//100}.{cents%100:02d}")
    assert row == [">39.54", ">26.16", ">1.26"]

    # A negative witness alone cannot prove the exact zero.
    assert low["gap_ll"][1] < 0
    assert low["wait_margin_ll"] == (Q(2839, 10672),)*2
    assert low["class_value_ll"] == (0, 0)
    row.append("=0")
    return best, row


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O for certification.")
    optima, values = summary()
    print("Repayment optima:", *optima)
    print("Value of deposit access (USD):", *values)
    print("Limited liability at P = 1/8: fee exceeds savings bound by 2839/10672 USD.")
