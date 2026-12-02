"""Small exact checker. This module has no dependency on the optimizer."""
import itertools
from collections import Counter
from fractions import Fraction
from functools import lru_cache


def canonical(word):
    names = {}
    return tuple(names.setdefault(x, len(names)) for x in word)


def states(width, colors):
    """Restricted growth strings, in lexicographic order."""
    def extend(prefix, used):
        if len(prefix) == width:
            yield prefix
        else:
            for x in range(min(colors, used + 1)):
                yield from extend(prefix + (x,), max(used, x + 1))

    yield from extend((), 0)


def score(word, weights):
    """Total forward-offset cost in the infinite repetition of word."""
    n = len(word)
    if weights and all(w == 1 for w in weights):
        complete, remainder = divmod(len(weights), n)
        total = complete*sum(c*c for c in Counter(word).values()) if complete else 0
        if remainder:
            recent = Counter(word[-remainder:])
            for i, x in enumerate(word):
                total += recent[x]
                recent[word[i-remainder]] -= 1
                recent[x] += 1
        return total
    return sum(weight * sum(x == word[(i + d) % n] for i, x in enumerate(word))
               for d, weight in enumerate(weights, 1))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify_diagram(width, proof, scale, slope, hole):
    """Minimize each Bellman slack over all histories by a paired traversal."""
    nodes = [(-1, 0, 0, 0)]
    for row in proof["nodes"]:
        require(isinstance(row, list) and len(row) == 4 and all(type(v) is int for v in row),
                "invalid decision node")
        bit, left, _, right = row
        require(0 <= bit < width and 0 <= left < len(nodes) and 0 <= right < len(nodes)
                and max(nodes[left][0], nodes[right][0]) < bit, "unordered decision diagram")
        nodes.append(row)
    root = proof["root"]
    require(type(root) is int and 0 <= root < len(nodes), "invalid decision root")

    def follow(node, bit, value):
        i, left, delta, right = nodes[node]
        if node and i == bit:
            return (delta, right) if value else (0, left)
        return 0, node

    for appended in (0, 1):
        @lru_cache(None)
        def worst(bit, old, new):
            if bit < 0:
                return 0
            costs = []
            for value in (0, 1):
                a, s = follow(old, bit, value)
                b, t = follow(new, bit-1, value)
                costs.append(scale*appended*value + b-a + worst(bit-1, s, t))
            return min(costs)

        edge, new = follow(root, width-1, appended)
        slack = hole - slope*appended + edge + worst(width-1, root, new)
        worst.cache_clear()
        require(slack >= 0, "negative Bellman slack in decision diagram")


def verify_compact(certificate):
    """Score the encoded run pattern and check its global affine lower bound."""
    t, k, s = (certificate[key] for key in ("colors", "radius", "gap"))
    require(type(t) is int and t >= 2 and type(k) is int and k >= 1 and type(s) is int,
            "invalid compact coloring parameters")
    proof = certificate["proof"]
    if t > k:
        # k+1 singleton runs in distinct colors have no matching offsets.
        require(s == k and proof["kind"] == "nonnegative", "invalid zero-cost coloring")
        lower = upper = Fraction(0)
    else:
        q = t-1
        require(q <= s <= k and proof["kind"] == "two-block", "invalid compact gap")
        m, r = divmod(s, q)
        u = k-s
        require(u <= m, "gap count exceeds the shorter neighboring run")
        internal = (q-r)*m*(m-1)//2 + r*m*(m+1)//2
        upper = Fraction(internal + q*u*(u+1)//2, s)

        p, b, d = (proof[key] for key in ("slope", "hole", "scale"))
        require(all(type(v) is int for v in (p,b,d)) and d > 0 and b >= 0,
                "invalid compact affine prices")
        # Minimize the two convex integer costs by their first differences.
        a = min(k+1, max(1, (p-b)//d+1))
        overlap = min(k, b//d)
        run_cost = d*a*(a-1)//2 - (p-b)*a
        gap_cost = d*overlap*(overlap+1)//2 + b*(k-overlap)
        require(run_cost + gap_cost >= 0, "negative elementary cost")
        lower = Fraction(p-t*b, d)
    require(lower == upper == Fraction(certificate["mean"]), "compact bounds disagree")
    return lower, upper, 0


def verify(certificate):
    if certificate["format"] == "chromatic-windows-compact-v1":
        return verify_compact(certificate)
    require(certificate["format"] == "chromatic-windows-v1", "unknown format")
    colors = certificate["colors"]
    weights = certificate["weights"]
    require(type(colors) is int and colors >= 2, "need at least two colors")
    require(isinstance(weights, list) and weights and all(type(w) is int for w in weights),
            "expected integer weights in order of increasing distance")
    width = len(weights)
    word = certificate["word"]
    require(isinstance(word, list) and word and
            all(type(x) is int and 0 <= x < colors for x in word), "invalid periodic word")
    upper = Fraction(score(word, weights), len(word))
    lower = Fraction(certificate["lower"])
    proof = certificate["proof"]
    method = proof["kind"]
    checked = 0

    if method == "nonnegative":
        require(min(weights) >= 0 and lower == 0, "invalid nonnegativity bound")
    elif method in ("run-surgery", "bellman-diagram", "two-block"):
        require(all(w == 1 for w in weights), "proof requires unit weights")
        p, b, d = (proof[key] for key in ("slope", "hole", "scale"))
        require(all(type(v) is int for v in (p, b, d)) and d > 0, "invalid affine bound")
        require(lower == Fraction(p-colors*b, d), "wrong one-color sum")
        if method == "two-block":
            require(b >= 0, "negative cost of an empty period")
            run = min(d*a*(a-1)//2 - (p-b)*a for a in range(1, width+2))
            gap = min(d*(width-g)*(width-g+1)//2 + b*g for g in range(width+1))
            require(run+gap >= 0, "elementary run and gap costs fail the lower bound")
        elif method == "run-surgery":
            require(0 <= b <= d and 0 <= p-b <= width*d, "invalid surgery prices")
            length = (p-b+d-1)//d
            require(d*length*(length-1)//2 - (p-b)*length + b*width >= 0,
                    "an isolated run exceeds the allowed deficit")
        else:
            verify_diagram(width, proof, d, p, b)
            checked = 2 << width
    elif method == "return-gaps":
        require(all(w == 1 for w in weights), "gap bound requires unit weights")
        rank = proof["rank"]
        require(type(rank) is int and 1 <= rank <= width, "invalid neighbor rank")
        capacity = rank * (rank + 1) // 2
        charge = sum(Fraction(width*r, width + 1 - r) for r in range(2, rank + 1))
        require(charge <= capacity, "short-gap charges exceed capacity")
        require(lower == rank - Fraction(capacity*(colors - 1), width), "wrong gap bound")
    else:
        potential = proof["potential"]
        require(isinstance(potential, list) and all(type(h) is int for h in potential),
                "expected integer potentials")
        if method == "color-orbits":
            words = list(states(width, colors))
            require(len(potential) == len(words), "incomplete orbit potential")
            lookup = dict(zip(words, potential))
            for source in words:
                for x in range(min(colors, max(source) + 2)):
                    target = canonical(source[1:] + (x,))
                    cost = sum(w for w, y in zip(weights, reversed(source)) if x == y)
                    require(lower.denominator * cost - lower.numerator >=
                            lookup[target] - lookup[source], "failed orbit inequality")
                    checked += 1
        elif method == "one-color":
            size = 1 << width
            require(len(potential) == size, "incomplete binary potential")
            p, b, d = (proof[k] for k in ("slope", "intercept", "scale"))
            require(all(type(i) is int for i in (p, b, d)) and d > 0, "bad affine bound")
            require(lower == Fraction(p + colors * b, d), "wrong sum over colors")
            for mask, x in itertools.product(range(size), (0, 1)):
                target = (2 * mask + x) % size
                cost = x * sum(w for i, w in enumerate(weights) if mask & (1 << i))
                require(d * cost - p * x - b >= potential[target] - potential[mask],
                        "failed one-color inequality")
                checked += 1
            densities = []
            for binary in proof["contacts"]:
                require(isinstance(binary, list) and binary and
                        all(type(bit) is int and bit in (0, 1) for bit in binary), "bad contact word")
                length = len(binary)
                energy = sum(w * sum(bit * binary[(i+j) % length] for i, bit in enumerate(binary))
                             for j, w in enumerate(weights, 1))
                require(d*energy == p*sum(binary) + b*length, "nontight contact word")
                densities.append(Fraction(sum(binary), length))
            require(densities and min(densities) <= Fraction(1, colors) <= max(densities),
                    "contacts do not bracket the required occupancy")
        else:
            raise ValueError("unknown proof kind")
    require(upper == Fraction(certificate["upper"]) and lower <= upper, "invalid upper bound")
    return lower, upper, checked
