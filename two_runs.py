"""Minimum-cost continuation at valid unit-radius prices, with stopping allowed."""
from fractions import Fraction


def best_future(history, slope, hole, scale):
    """Return exact incremental cost and an optimal future for the given binary history.

    The caller supplies valid prices: scale*E - slope*M + hole*n >= 0 on
    every binary period. The last entry of history is the most recent bit.
    """
    if not history or any(bit not in (0, 1) for bit in history):
        raise ValueError("expected a nonempty binary history")
    if scale <= 0 or hole < 0:
        raise ValueError("expected a positive scale and a nonnegative hole price")
    k = len(history)
    horizon = 2*k+1
    # past[i] is the number of earlier history bits interacting with future site i.
    past = [0]*(horizon+1)
    for i in range(k, 0, -1):
        past[i] = past[i+1]+history[i-1]
    prefix = [0]
    for i in range(1, horizon+1):
        prefix.append(prefix[-1]+past[i])

    best = 0
    intervals = []
    end = 0
    for n in range(1, horizon+1):
        left_size = max(0, n-k-1)
        for a in range(1, n-left_size+1):
            start = n-a+1
            right_cost = a*(a-1)//2 + prefix[n]-prefix[start-1]
            cost = hole*n-slope*a + scale*right_cost
            l, r = 1, 0
            if left_size:
                turn = n-a-k
                center = min(left_size, max(1, turn))

                def field(i):
                    return past[i]+max(0, i-turn)

                # Fixed cardinality costs are minimized by an interval around
                # the valley. Expand in order of increasing marginal cost.
                l, r = center, center-1
                for count in range(left_size):
                    if count == 0:
                        site = center
                    elif l > 1 and (r == left_size or field(l-1) <= field(r+1)):
                        site = l-1
                    else:
                        site = r+1
                    marginal = scale*(count+field(site))-slope
                    if marginal >= 0:
                        break
                    cost += marginal
                    l, r = min(l, site), max(r, site)
            if cost < best:
                best = cost
                end = n
                intervals = [(l, r), (start, n)]
    future = [0]*end
    for l, r in intervals:
        for i in range(l-1, r):
            future[i] = 1
    return Fraction(best, scale), future
