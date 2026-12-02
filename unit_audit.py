"""Reproduce the equal-weight checks, including the complete radius-32 survey."""
import argparse
import itertools
import json
from fractions import Fraction
from pathlib import Path

from audit import check, corrupted
from bellman_diagram import make_potential
from checker import score, verify
from discover import solve
from unit_runs import run_candidate


def expand(proof, mask):
    node = proof["root"]
    value = 0
    while node:
        bit, l, offset, r = proof["nodes"][node-1]
        node = r if mask & (1 << bit) else l
        if mask & (1 << bit):
            value += offset
    return value


def check_diagrams():
    for k in range(3, 13):
        expected, _, p, b, d = run_candidate(3, k)
        root, nodes = make_potential(k, p, b, d, 100000)
        cert = solve(3, [1]*k, "unit")
        cert["proof"] = dict(kind="bellman-diagram", slope=p, hole=b, scale=d, root=root, nodes=nodes)
        check(verify(cert) == (expected, expected, 2 << k), ("symbolic", k))
        mask_max = (1 << k)-1
        table = [expand(cert["proof"], s) for s in range(mask_max+1)]
        for s, value in enumerate(table):
            for x in (0, 1):
                target = (s >> 1) | (x << (k-1))
                slack = d*x*s.bit_count()+b-p*x + table[target]-value
                check(slack >= 0, ("expanded", k, s, x))
        reference = solve(3, [1]*k, "binary")
        check(Fraction(reference["lower"]) == expected, ("original binary graph", k))
    corrupted(cert, lambda c: c["proof"].update(root=0))
    corrupted(cert, lambda c: c["proof"]["nodes"][0].__setitem__(1, 1))
    print("Explicit histories and original binary solver agree at all ten radii 3..12")


def check_theorem():
    cases = 0
    for q in range(1, 13):
        for k in range(q, 2*q*q+2):
            cert = solve(q+1, [1]*k, "unit")
            m = k//q
            expected = (m-Fraction(q*m*(m+1), 2*k) if k <= 2*q*q
                        else q-Fraction(1, 2)+Fraction(1, 2*q))
            kind = "nonnegative" if k == q else "run-surgery"
            check(cert["proof"]["kind"] == kind and verify(cert)[:2] == (expected, expected),
                  ("surgery", q, k))
            cases += 1
    corrupted(cert, lambda c: c["proof"].update(hole=c["proof"]["scale"]+1))
    for n in range(1, 7):
        for word in itertools.product(range(3), repeat=n):
            for k in (1, n, 2*n+3):
                direct = sum(x == word[(i+j) % n] for i,x in enumerate(word)
                             for j in range(1, k+1))
                check(score(word, [1]*k) == direct, ("periodic score", word, k))
    print(f"{cases} analytic certificates and witnesses verified across the first transition")


def check_boundary_example():
    for k, history, gap, run, expected in [
            (15, "000100011000110", 13, 7, (-56, -61)),
            (21, "000010100010000011110", 18, 9, (-57, -61))]:
        _, _, slope, hole, scale = run_candidate(3, k)
        def cost(future):
            bits = list(map(int, history))
            value = 0
            for bit in future:
                value += scale*bit*sum(bits[-k:])-slope*bit+hole
                bits.append(bit)
            return value
        best = min(cost([0]*j+[1]*a) for j in range(k+1) for a in range(k+2))
        check((best, cost([1]+[0]*gap+[1]*run)) == expected, "one-run continuation obstruction")
    for count in (9, 10):
        tile = [1]*count + [0]*19
        energy = sum(x*tile[(i+j) % len(tile)] for i,x in enumerate(tile) for j in range(1,22))
        check(19*energy == 213*count-42*len(tile), "radius-21 contact line")
    print("Single-run continuation obstructions and both radius-21 contacts reproduced")


def continuation_counts(k):
    """Count histories by the fewest future runs in any cheapest continuation."""
    _, _, slope, hole, scale = run_candidate(3, k)
    size = 1 << k
    mask = size-1
    # Within the tested horizon the second component cannot carry into the first.
    radix = 8*k+1
    idle = radix*hole
    occupied = [radix*(scale*s.bit_count()+hole-slope) + int(s % 2 == 0) for s in range(size)]
    value = [0]*size
    for _ in range(5*k+1):
        nxt = [min(0, idle+value[(2*s)&mask], occupied[s]+value[(2*s+1)&mask]) for s in range(size)]
        if nxt == value:
            break
        value = nxt
    else:
        raise ValueError("continuation horizon exhausted")
    counts = {}
    for s, encoded in enumerate(value):
        left, right = value[(2*s)&mask], value[(2*s+1)&mask]
        # Check that the first component is itself a global Bellman potential.
        raw = min(0, hole+left//radix, occupied[s]//radix+right//radix)
        check(raw == encoded//radix, ("primary optimum", k, s))
        # Count a first appended one even when the history ends in a one.
        count = min(0, idle+left, occupied[s]+right+(s&1)) % radix
        counts[count] = counts.get(count, 0)+1
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--survey", action="store_true", help="regenerate every remaining case through radius 32")
    parser.add_argument("--continuations", action="store_true", help="census of optimal futures through radius 21")
    args = parser.parse_args()
    check_diagrams()
    check_theorem()
    check_boundary_example()
    stored = json.loads((Path(__file__).parent / "examples/unit-radius-32.json").read_text())
    check(verify(stored) == (Fraction(208,29), Fraction(208,29), 2 << 32), "radius 32 replay")
    if args.continuations:
        for k in range(3,22):
            counts = continuation_counts(k)
            check(max(counts) <= 2 and sum(counts.values()) == 1 << k, ("future runs", k))
            print(f"k={k} histories by number of future runs {counts}", flush=True)
    if args.survey:
        # Two colors follow by complement. For t>=5 the analytic range covers k<=32.
        for t in (3, 4):
            for k in range(2*(t-1)**2+2, 33):
                cert = solve(t, [1]*k, "diagram")
                lo, hi, _ = verify(cert)
                formula = solve(t, [1]*k, "unit")
                check(lo == hi == Fraction(formula["lower"]), ("diagram versus formula", t, k))
                print(f"t={t} k={k} exact={lo} method={cert['proof']['kind']}", flush=True)


if __name__ == "__main__":
    main()
