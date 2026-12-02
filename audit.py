"""Reproduce the exact comparisons and fail-closed certificate checks in the README."""
import copy
import itertools
import json
import random
from fractions import Fraction
from pathlib import Path

from checker import score, verify
from discover import candidates, gap_word, solve


def karp_labeled(colors, weights):
    """Independent fixed-source Karp DP on every labeled window (no symmetry reduction)."""
    width = len(weights)
    size = colors ** width
    paths = [[None] * size]
    paths[0][0] = 0
    incoming = [[] for _ in range(size)]
    for s in range(size):
        for x in range(colors):
            state = s
            cost = 0
            for w in weights:
                state, last = divmod(state, colors)
                cost += w * (last == x)
            incoming[(s * colors + x) % size].append((s, cost))
    for _ in range(size):
        prev = paths[-1]
        paths.append([min((prev[s] + w for s, w in incoming[t] if prev[s] is not None),
                          default=None) for t in range(size)])
    return min(max(Fraction(end - paths[j][s], size - j) for j in range(size)
                   if paths[j][s] is not None)
               for s, end in enumerate(paths[-1]) if end is not None)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def corrupted(cert, mutate):
    bad = copy.deepcopy(cert)
    mutate(bad)
    try:
        verify(bad)
    except ValueError:
        return
    raise AssertionError("checker accepted corruption")


def main():
    directory = Path(__file__).parent / "examples"
    examples = {p.stem: json.loads(p.read_text()) for p in directory.glob("*.json")}
    for cert in examples.values():
        verify(cert)

    rng = random.Random(4837)
    profiles = 0
    for t, k in [(2, 1), (2, 4), (2, 6), (3, 3), (3, 4), (4, 3)]:
        cases = [[1]*k, [0]*k] + [[rng.randrange(-2, 4) for _ in range(k)] for _ in range(10)]
        for weights in cases:
            expected = karp_labeled(t, weights)
            for method in ("orbits", "auto"):
                lo, hi, _ = verify(solve(t, weights, method))
                check(lo == expected == hi, (t, weights, expected, method))
            profiles += 1
    print(f"{profiles} unit, zero, and signed-weight instances matched full labeled Karp DP")

    grid = matches = 0
    for t, k in itertools.product(range(2, 7), range(1, 10)):
        binary = solve(t, [1]*k, "binary")
        exact = solve(t, [1]*k, "orbits", limit=25000)
        check(binary["lower"] == exact["lower"] == binary["upper"], (t, k))
        grid += 1
        if k >= t - 1:
            try:
                family = solve(t, [1]*k, "gaps")
            except ValueError as exc:
                if "does not certify" not in str(exc):
                    raise
            else:
                check(family["lower"] == exact["lower"], ("family", t, k))
                matches += 1
    print(f"{grid} unit-weight cases matched binary and orbit proofs; {matches} also used the gap theorem")

    # Directly attack the one-color charging lemma. Counts are computed from
    # modular positions, independently of gap arrays and graph potentials.
    tested = 0
    for length in range(1, 10):
        for word in itertools.product((0, 1), repeat=length):
            count = sum(word)
            total = 0
            for k in range(1, 13):
                total += sum(bit * word[(i+k) % length] for i, bit in enumerate(word))
                for rank in range(1, 5):
                    if rank > k:
                        continue
                    capacity = rank*(rank+1)//2
                    if sum(Fraction(k*r, k+1-r) for r in range(2, rank+1)) <= capacity:
                        check(k*(rank*count-total) <= capacity*(length-count), (word, k, rank))
                        tested += 1
    print(f"{tested} direct periodic-word/radius/rank checks of the charging inequality passed")

    expected = {"ten-colors-radius-47": ("100/47", "100/47"),
                "three-colors-radius-9": ("7/4", "7/4"),
                "assembled-period-seven": ("2/7", "2/7"),
                "weighted-relaxation": ("1/2", "3/5"), "weighted-orbits": ("10/17", "10/17")}
    for name, result in expected.items():
        cert = examples[name]
        check((cert["lower"], cert["upper"]) == result, name)
    w = gap_word(3, 9)
    collision_count = sum(w[i] == w[(i+d) % len(w)] for i in range(len(w)) for d in range(1, 10))
    check(Fraction(collision_count, len(w)) == Fraction(16, 9), "extrapolation control")
    weights = [0, 2, 1, 0, 1]
    best_template = min(Fraction(score(w, weights), len(w)) for w in candidates(3, 5))
    check(best_template == Fraction(2, 5), "run-template baseline")
    assembled = solve(3, weights)
    check(assembled["lower"] == "2/7" and assembled["proof"]["kind"] == "one-color",
          "assembly of binary witnesses")
    family = examples["ten-colors-radius-47"]
    corrupted(family, lambda c: c["proof"].update(rank=22))
    corrupted(family, lambda c: c.update(word=[0]))
    corrupted(family, lambda c: c["weights"].__setitem__(2, -1))
    orbit = examples["weighted-orbits"]
    corrupted(orbit, lambda c: c["proof"]["potential"].__setitem__(0, 100000))
    binary = examples["weighted-relaxation"]
    corrupted(binary, lambda c: c["proof"].update(slope=45))
    corrupted(binary, lambda c: c["proof"].update(contacts=[[0]]))
    print("Both counterexamples reproduced; all six certificate corruptions rejected")


if __name__ == "__main__":
    main()
