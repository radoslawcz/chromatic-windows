"""Independent finite attacks on the two-run proof and its constructive algorithm."""
from fractions import Fraction
from itertools import product

from audit import check, corrupted
from checker import score, verify
from discover import solve
from two_runs import best_future
from unit_runs import compact_certificate, run_candidate


def ones_energy(bits, radius):
    return sum(bit*sum(bits[max(0, i-radius):i]) for i, bit in enumerate(bits))


def check_block_rearrangement():
    checked = 0
    for k in range(1, 6):
        width = k+1
        words = list(product((0, 1), repeat=width))
        for past in product((0, 1), repeat=k):
            base = ones_energy(past, k)
            canonical = {}
            for l in range(width+1):
                for a in range(width+1):
                    r = width-a  # zero-based first occupied site in the right block
                    right = (0,)*r + (1,)*a
                    if a and l:
                        options = []
                        for i in range(width-l+1):
                            if i <= r < i+l:
                                left = (0,)*i + (1,)*l + (0,)*(width-i-l)
                                options.append((ones_energy(past+left+right, k), i))
                        energy, i = min(options)
                        gap = width-i-l+r
                        kept = past + (0,)*i + (1,)*l
                        removed_pairs = energy-ones_energy(kept, k)
                        # Score the removed period independently by direct periodic indexing.
                        tile = (0,)*gap + (1,)*a
                        cyclic = sum(x*tile[(j+d) % len(tile)] for j,x in enumerate(tile)
                                     for d in range(1, k+1))
                        check(removed_pairs == cyclic and len(tile) >= width, ("deletion", k))
                    else:
                        # If the right block is empty only that block is discarded.
                        # The left block may still be packed towards the right.
                        left = (0,)*(width-l)+(1,)*l
                        energy = ones_energy(past+left+right, k)
                        if a == 0:
                            check(energy == ones_energy(past+left, k), ("empty final block", k))
                        else:
                            check(energy-base == a*(a-1)//2, ("isolated final run", k, a))
                    canonical[l, a] = energy-base
            for left in words:
                for right in words:
                    original = ones_energy(past+left+right, k)-base
                    check(canonical[sum(left), sum(right)] <= original, ("rearrangement", k, past, left, right))
                    checked += 1
    print(f"{checked} full history/block/block patterns passed the direct rearrangement check")


def raw_karp(k, price):
    """Fixed-source Karp DP for E-price*M. No stopping or run restriction."""
    size = 1 << k
    paths = [[None]*size]
    paths[0][0] = 0
    for _ in range(size):
        prev = paths[-1]
        row = []
        for state in range(size):
            x = state & 1
            predecessors = (state >> 1, (state >> 1) + size//2)
            row.append(min((prev[u] + x*(u.bit_count()-price) for u in predecessors
                            if prev[u] is not None), default=None))
        paths.append(row)
    return min(max(Fraction(end-paths[j][s], size-j) for j in range(size) if paths[j][s] is not None)
               for s,end in enumerate(paths[-1]))


def stopping_values(k, p, b, d):
    size = 1 << k
    mask = size-1
    value = [0]*size
    for _ in range(size+1):
        nxt = [min(0, b+value[(2*s)&mask], d*s.bit_count()+b-p+value[(2*s+1)&mask]) for s in range(size)]
        if nxt == value:
            return value
        value = nxt
    raise AssertionError("unrestricted Bellman iteration failed to settle")


def check_futures():
    histories = phases = 0
    for k in range(1, 10):
        prices = set()
        for t in (2, 3, 4):
            proposal = run_candidate(t, k)
            prices.add(proposal[2:] if proposal else (0, 0, 1))
        if k <= 7:
            for price in (-1, 0, 1, k//2+1, k+2, 2*k+3):
                mu = raw_karp(k, price)
                blocks = [Fraction(0)]
                for a in range(1,k+2):
                    for g in range(k+1-a, k+1):
                        tile = [1]*a + [0]*g
                        pairs = sum(x*tile[(i+j) % len(tile)] for i,x in enumerate(tile)
                                    for j in range(1,k+1))
                        blocks.append(Fraction(pairs-price*a,len(tile)))
                check(min(blocks) == mu, ("one-color hull", k, price))
                prices.add((price*mu.denominator, -mu.numerator, mu.denominator))
                phases += 1
        for p,b,d in prices:
            baseline = stopping_values(k, p, b, d)
            for s, expected in enumerate(baseline):
                past = [s >> j & 1 for j in reversed(range(k))]
                cost, future = best_future(past, p, b, d)
                runs = sum(v and (i == 0 or future[i-1] == 0) for i,v in enumerate(future))
                actual = d*(ones_energy(past+future,k)-ones_energy(past,k))-p*sum(future)+b*len(future)
                check(runs <= 2 and len(future) <= 2*k+1 and actual == expected == cost*d,
                      ("future", k, s, p, b, d, future, expected))
                histories += 1
    print(f"{phases} one-color support queries matched full Karp DP")
    print(f"{histories} history/price optima matched unrestricted Bellman iteration and direct witness counts")


def check_formula():
    cases = 0
    for k in range(1, 151):
        for q in range(1, min(k, 25)+1):
            values = []
            for s in range(q, k+1):
                l, r = divmod(s, q)
                pairs = (q-r)*l*(l-1)//2 + r*(l+1)*l//2 + q*(k-s)*(k-s+1)//2
                values.append(Fraction(pairs,s))
            cert = compact_certificate(q+1, k)
            minimum = min(values)
            check(verify(cert)[:2] == (minimum, minimum) and cert["gap"] == q+values.index(minimum),
                  ("first minimizing gap", k, q))
            cases += 1
    example = solve(3, [1]*1000, "unit")
    check(verify(example)[:2] == (Fraction(210939,895),)*2, "large radius")
    def overprice(cert):
        cert["proof"]["slope"] += cert["proof"]["scale"]
        cert["lower"] = str(Fraction(cert["lower"])+1)
    corrupted(example, overprice)
    print(f"{cases} square-root solutions matched direct enumeration, including the first optimum at ties")


def check_compact_witnesses():
    checked = 0
    for k in range(1, 26):
        for t in range(2, k+4):
            cert = compact_certificate(t, k)
            if t > k:
                word = list(range(k+1))
            else:
                q = t-1
                m, r = divmod(cert["gap"], q)
                lengths = [m+1]*r + [m]*(q-r)
                word = [i % t for i in range(t*q) for _ in range(lengths[i % q])]
            exact = Fraction(score(word, [1]*k), len(word))
            check(verify(cert)[:2] == (exact, exact), ("expanded compact word", t, k))
            checked += 1
    for k, t in [(10**100, 3), (10**100, 10**70), (10**100, 10**100+2)]:
        cert = compact_certificate(t, k)
        verify(cert)
        corrupted(cert, lambda c: c.update(mean=str(Fraction(c["mean"])+1)))
        corrupted(cert, lambda c: c.update(gap=0))
    cert = compact_certificate(3, 10**100)
    corrupted(cert, lambda c: c["proof"].update(scale=0))
    corrupted(cert, lambda c: c["proof"].update(hole=-1))
    corrupted(cert, lambda c: c["proof"].update(slope=c["proof"]["slope"]+1))
    print(f"{checked} compact witnesses matched explicit words; huge radii and corrupted certificates checked")


def check_sharp_history():
    history = list(map(int, "000010100010000011110"))
    k = len(history)
    _, _, p, b, d = run_candidate(3, k)

    def cost(word):
        incremental = ones_energy(history+word, k)-ones_energy(history, k)
        return Fraction(d*incremental-p*sum(word)+b*len(word), d)

    one = min(cost([0]*gap+[1]*length) for gap in range(k+1) for length in range(k+2))
    best, witness = best_future(history, p, b, d)
    check(one == Fraction(-57,19) and best == cost(witness) == Fraction(-61,19),
          "two runs are strictly necessary at radius 21")
    print("Radius-21 continuation beats every single-run future by 4/19")


if __name__ == "__main__":
    check_block_rearrangement()
    check_futures()
    check_formula()
    check_compact_witnesses()
    check_sharp_history()
