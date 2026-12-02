"""Exact extremal bounds for integer-weighted local equalities of cyclic words."""
from collections import deque
from fractions import Fraction
from math import lcm
from typing import NamedTuple

from checker import canonical, score, verify
from bellman_diagram import make_potential
from unit_runs import run_candidate


class Edge(NamedTuple):
    source: int
    target: int
    symbol: int
    cost: int


def binary_graph(weights, limit):
    n = 1 << len(weights)
    if n > limit:
        raise ValueError(f"one-color graph needs {n} states (limit {limit})")
    costs = [sum(w for j, w in enumerate(weights) if mask >> j & 1) for mask in range(n)]
    return [Edge(s, (2*s + x) % n, x, x * costs[s]) for s in range(n) for x in (0, 1)]


def orbit_graph(colors, weights, limit):
    if (1 << (len(weights) - 1)) > limit:
        raise ValueError(f"even two colors exceed the {limit}-state orbit limit at this radius")
    start = (0,) * len(weights)
    seen = {start}
    queue = deque([start])
    transitions = []
    while queue:
        s = queue.popleft()
        for x in range(min(colors, max(s) + 2)):
            target = canonical(s[1:] + (x,))
            if target not in seen:
                if len(seen) >= limit:
                    raise ValueError(f"color-orbit graph exceeds {limit} states")
                seen.add(target)
                queue.append(target)
            cost = sum(w for y, w in zip(reversed(s), weights) if x == y)
            transitions.append((s, target, x, cost))
    words = sorted(seen)
    idx = {s: i for i, s in enumerate(words)}
    return words, [Edge(idx[s], idx[t], x, c) for s, t, x, c in transitions]


def negative_predecessor_cycle(parents, edges, costs):
    seen = [-1] * len(parents)
    for start in range(len(parents)):
        v = start
        while seen[v] == -1 and parents[v] != -1:
            seen[v] = start
            v = edges[parents[v]].source
        if seen[v] == start:
            cycle = []
            node = v
            while True:
                e = parents[node]
                cycle.append(e)
                node = edges[e].source
                if node == v:
                    break
            if sum(costs[e] for e in cycle) < 0:
                return cycle[::-1]
    return None


def potentials_or_cycle(n, edges, costs):
    # Bellman-Ford from a zero-cost super-source. A predecessor cycle can
    # yield a strict improvement well before the usual nth relaxation pass.
    h, parent = [0] * n, [-1] * n
    for _ in range(n):
        changed = False
        for i, (s, t, _, _) in enumerate(edges):
            value = h[s] + costs[i]
            if value < h[t]:
                h[t], parent[t], changed = value, i, True
        if not changed:
            return h, None
        cycle = negative_predecessor_cycle(parent, edges, costs)
        if cycle is not None:
            return None, cycle
    # The nth pass can settle the last distance. Check directly.
    if all(h[t] <= h[s] + c for (s, t, _, _), c in zip(edges, costs)):
        return h, None
    raise ArithmeticError("negative-cycle extraction failed")


def minimum_mean(n, edges, costs):
    mean = Fraction(max(costs) + 1)
    witness = None
    while True:
        adjusted = [mean.denominator*c - mean.numerator for c in costs]
        h, cycle = potentials_or_cycle(n, edges, adjusted)
        if cycle is None:
            if witness is None:
                raise ArithmeticError("missing cycle witness")
            return mean, h, witness
        witness = cycle
        mean = Fraction(sum(costs[e] for e in cycle), len(cycle))


def one_color(colors, weights, limit):
    """Lower convex envelope of (occupancy,energy) at occupancy 1/colors."""
    edges = binary_graph(weights, limit)
    n = 1 << len(weights)
    if colors == 2:
        # Swapping the two colors fixes the supporting slope at sum(weights).
        slope = sum(weights)
        mean, h, cycle = minimum_mean(n, edges, [e.cost - slope*e.symbol for e in edges])
        word = [edges[i].symbol for i in cycle]
        d = mean.denominator
        return slope + 2*mean, dict(kind="one-color", slope=d*slope, intercept=mean.numerator,
                                    scale=d, potential=h, contacts=[word, [1-x for x in word]])
    left = (Fraction(0), Fraction(0))
    right = (Fraction(1), Fraction(sum(weights)))
    left_word, right_word = [0], [1]
    target = Fraction(1, colors)
    while True:
        slope = (right[1] - left[1]) / (right[0] - left[0])
        a, q = slope.numerator, slope.denominator
        costs = [q*e.cost - a*e.symbol for e in edges]
        mean, h, cycle = minimum_mean(n, edges, costs)
        x = Fraction(sum(edges[i].symbol for i in cycle), len(cycle))
        y = Fraction(sum(edges[i].cost for i in cycle), len(cycle))
        word = [edges[i].symbol for i in cycle]
        if x == target or mean == q*left[1] - a*left[0]:
            p, b, d = a*mean.denominator, mean.numerator, q*mean.denominator
            return Fraction(p + colors*b, d), dict(kind="one-color", slope=p,
                                                   intercept=b, scale=d, potential=h,
                                                   contacts=[word] if x == target else [left_word, right_word])
        if x < target:
            left = (x, y)
            left_word = word
        else:
            right = (x, y)
            right_word = word


def glue_contacts(colors, contacts, max_period=256, node_limit=10000):
    """Try to partition the sites into translates of certified tight indicators."""
    if colors == 2:
        return contacts[0]  # The second supplied contact is its complement.
    period = lcm(*(len(word) for word in contacts))
    if period > max_period:
        return None
    full = (1 << period) - 1
    tiles = set()
    empty_allowed = False
    for word in contacts:
        mask = sum(word[i % len(word)] << i for i in range(period))
        if mask == 0:
            empty_allowed = True
            continue
        for _ in range(period):
            tiles.add(mask)
            mask = ((mask << 1) & full) | (mask >> (period - 1))
    covering = [[mask for mask in sorted(tiles) if mask & (1 << i)] for i in range(period)]
    remaining_nodes = node_limit

    def cover(uncovered, used):
        nonlocal remaining_nodes
        if not uncovered:
            return [] if used == colors or empty_allowed else None
        if used == colors or remaining_nodes <= 0:
            return None
        remaining_nodes -= 1
        first = (uncovered & -uncovered).bit_length() - 1
        for tile in covering[first]:
            if tile & uncovered == tile:
                rest = cover(uncovered ^ tile, used + 1)
                if rest is not None:
                    return [tile, *rest]
        return None

    partition = cover(full, 0)
    if partition is None:
        return None
    result = [0] * period
    for color, mask in enumerate(partition):
        for i in range(period):
            if mask & (1 << i):
                result[i] = color
    return result


def lift_cycle(words, edges, cycle, colors):
    """Lift one orbit cycle, then close the resulting permutation of colors."""
    start = words[edges[cycle[0]].source]
    current = list(start)
    block = []
    for i in cycle:
        used = list(dict.fromkeys(current))
        name = edges[i].symbol
        x = used[name] if name < len(used) else next(i for i in range(colors) if i not in used)
        block.append(x)
        current = current[1:] + [x]
    perm = dict(zip(start, current))
    # Only colors appearing in a window or in this block need to be permuted.
    active = set(start) | set(current) | set(block)
    perm.update(zip(sorted(active - perm.keys()), sorted(active - set(perm.values()))))
    result = block.copy()
    orbit = [perm[x] for x in block]
    while orbit != block:
        result.extend(orbit)
        orbit = [perm[x] for x in orbit]
    return result


def runs(colors, lengths):
    if len(set(lengths)) == 1:
        lengths = lengths[:1]
    count = lcm(colors, len(lengths))
    return [i % colors for i in range(count) for _ in range(lengths[i % len(lengths)])]


def gap_word(colors, gap):
    # Between runs of the same color, the t-1 intervening runs total gap sites.
    small, larger = divmod(gap, colors - 1)
    if not small:
        raise ValueError("radius is too small for positive runs")
    return runs(colors, [small + 1]*larger + [small]*(colors - 1 - larger))


def certified_rank(colors, width):
    small, larger = divmod(width, colors - 1)
    # At a shared endpoint the smaller rank also gives the same formula.
    for rank in ([small] if larger else [small - 1, small]):
        if rank >= 1:
            if rank*(rank + 1)*(rank - 1) > 3*width:
                # The sum of r(r-1)/(k+1-r) already exceeds one
                # when every denominator is enlarged to k.
                continue
            charge = sum(Fraction(width*r, width + 1 - r) for r in range(2, rank + 1))
            if charge <= rank*(rank + 1)//2:
                return rank
    return None


def candidates(colors, width):
    yield [0]
    # More than width+1 colors are indistinguishable as fresh symbols.
    used = min(colors, width + 1)
    for length in range(1, width + 2):
        yield runs(used, [length])
    for total in range(used - 1, 2 * width + 1):
        small, larger = divmod(total, used - 1)
        yield runs(used, [small + 1]*larger + [small]*(used - 1 - larger))


def solve(colors, weights, method="auto", limit=20000, node_limit=1200000):
    weights = list(weights)
    if type(colors) is not int or colors < 2 or not weights or any(type(w) is not int for w in weights):
        raise ValueError("expected at least two colors and a nonempty integer weight list")
    k = len(weights)
    unit = all(w == 1 for w in weights)
    if method in ("unit", "diagram") and not unit:
        raise ValueError("this method requires all weights to equal one")
    rank = certified_rank(colors, k) if method in ("auto", "gaps") and unit else None
    proposal = (run_candidate(colors, k) if unit and method in ("auto", "unit", "diagram")
                and rank is None and colors <= k else None)
    unit_proof = None
    if proposal is not None:
        lower, gap, p, b, d = proposal
        prices = dict(slope=p, hole=b, scale=d)
        if method == "diagram":
            root, nodes = make_potential(k, p, b, d, node_limit)
            unit_proof = dict(kind="bellman-diagram", root=root, nodes=nodes, **prices)
        elif b <= d:
            unit_proof = dict(kind="run-surgery", **prices)
        else:
            unit_proof = dict(kind="two-block", **prices)
    if method in ("auto", "unit", "diagram") and colors > k and min(weights) >= 0:
        word, lower, proof = list(range(k + 1)), Fraction(0), {"kind": "nonnegative"}
    elif rank is not None:
        word = gap_word(colors, k)
        lower = rank - Fraction(rank*(rank + 1)*(colors - 1), 2*k)
        proof = {"kind": "return-gaps", "rank": rank}
    elif unit_proof is not None:
        word, proof = gap_word(colors, gap), unit_proof
    elif method == "unit":
        raise ValueError("no run candidate with a supporting line")
    elif method == "gaps":
        raise ValueError("the return-gap theorem does not certify these parameters")
    elif method in ("auto", "binary", "orbits"):
        use_binary = method == "binary" or (method == "auto" and (1 << k) <= limit)
        if use_binary:
            lower, proof = one_color(colors, weights, limit)
            word = glue_contacts(colors, proof["contacts"])
            if word is None:
                word = min(candidates(colors, k), key=lambda w: Fraction(score(w, weights), len(w)))
        if not use_binary or (method == "auto" and lower < Fraction(score(word, weights), len(word))):
            words, edges = orbit_graph(colors, weights, limit)
            lower, h, cycle = minimum_mean(len(words), edges, [e.cost for e in edges])
            word = lift_cycle(words, edges, cycle, colors)
            proof = dict(kind="color-orbits", potential=h)
    else:
        raise ValueError("unknown solver method")
    cert = dict(format="chromatic-windows-v1", colors=colors, weights=weights, lower=str(lower),
                upper=str(Fraction(score(word, weights), len(word))), proof=proof, word=word)
    lo, hi, _ = verify(cert)
    if method != "binary" and lo != hi:
        raise ArithmeticError("witness and lower bound disagree")
    return cert
