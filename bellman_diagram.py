"""Exact min-plus Bellman iteration on edge-valued binary decision diagrams."""
from functools import lru_cache


class DiagramBudget(ValueError):
    pass


class BellmanDiagram:
    """Node 0 is constant zero. Each low edge has offset zero."""

    def __init__(self, scale, budget):
        self.nodes = [(-1, 0, 0, 0)]
        self.index = {}
        self.scale = scale
        self.budget = budget
        self.shift = lru_cache(None)(self._shift)
        self.add_ones = lru_cache(None)(self._add_ones)
        self.min_nodes = lru_cache(None)(self._min_nodes)

    def close(self):
        for cached in (self.shift, self.add_ones, self.min_nodes):
            cached.cache_clear()
        self.index.clear()
        self.nodes.clear()

    def node(self, bit, low, high):
        if low == high:
            return low
        base, left = low
        offset, right = high
        key = bit, left, offset-base, right
        index = self.index.get(key)
        if index is None:
            if len(self.nodes) >= self.budget:
                raise DiagramBudget(f"Bellman search exceeded {self.budget} diagram nodes")
            index = len(self.nodes)
            self.nodes.append(key)
            self.index[key] = index
        return base, index

    def branches(self, node, bit):
        top, left, offset, right = self.nodes[node]
        if bit == top:
            return (0, left), (offset, right)
        return (0, node), (0, node)

    def _shift(self, node):
        if node == 0:
            return 0
        bit, left, offset, right = self.nodes[node]
        return self.node(bit+1, (0, self.shift(left)), (offset, self.shift(right)))[1]

    def _add_ones(self, node, bit):
        if bit < 0:
            return node
        (a, left), (b, right) = self.branches(node, bit)
        return self.node(bit, (a, self.add_ones(left, bit-1)),
                         (b+self.scale, self.add_ones(right, bit-1)))[1]

    def minimum(self, first, second):
        a, left = first
        b, right = second
        if left == right:
            return min(a, b), left
        if left > right:
            a, b, left, right = b, a, right, left
        offset, node = self.min_nodes(left, right, b-a)
        return a+offset, node

    def _min_nodes(self, left, right, delta):
        bit = max(self.nodes[left][0], self.nodes[right][0])
        lo1, hi1 = self.branches(left, bit)
        lo2, hi2 = self.branches(right, bit)
        return self.node(bit, self.minimum(lo1, (delta+lo2[0], lo2[1])),
                         self.minimum(hi1, (delta+hi2[0], hi2[1])))

    def compact(self, root):
        nodes = []
        indices = {0: 0}

        def copy(node):
            if node not in indices:
                bit, l, d, r = self.nodes[node]
                entry = [bit, copy(l), d, copy(r)]
                nodes.append(entry)
                indices[node] = len(nodes)
            return indices[node]

        return copy(root), nodes


def make_potential(radius, slope, hole, scale, budget):
    graph = BellmanDiagram(scale, budget)
    try:
        # V is the minimum cost of a path that may stop at any point.
        value = (0, 0)
        for _ in range(5*radius + 1):
            (zero, left), (one, right) = graph.branches(value[1], radius-1)
            idle = (value[0] + zero + hole, graph.shift(left))
            occupied = (value[0] + one + hole - slope,
                        graph.add_ones(graph.shift(right), radius-1))
            nxt = graph.minimum((0, 0), graph.minimum(idle, occupied))
            graph.min_nodes.cache_clear()
            if nxt == value:
                return graph.compact(value[1])
            value = nxt
        raise DiagramBudget("no fixed potential within the Bellman iteration budget")
    except RecursionError as exc:
        raise DiagramBudget("decision diagram exceeds the Python recursion depth") from exc
    finally:
        graph.close()
