"""Verify the seven-vertex sparse-half certificate using integer sampling counts."""

import itertools
from fractions import Fraction
from functools import cache
from math import factorial, lcm

import numpy as np


def pairs(size):
    return [(i, j) for j in range(size) for i in range(j)]


@cache
def permutation_columns(size):
    edges = pairs(size)
    return np.array([[edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges]
                     for p in itertools.permutations(range(size))], dtype=np.int64)


def relabelings(size, graph):
    columns = permutation_columns(size)
    return (((graph >> columns) & 1) << np.arange(columns.shape[1])).sum(axis=1)


def triangle_free_representatives():
    representatives = [0]
    for size in range(1, 7):
        edges = pairs(size)
        seen = set()
        extended = []
        for graph in representatives:
            for neighbors in range(1 << size):
                if any(graph >> bit & 1 and neighbors >> i & neighbors >> j & 1
                       for bit, (i, j) in enumerate(edges)):
                    continue
                extension = graph | (neighbors << len(edges))
                if extension not in seen:
                    images = relabelings(size + 1, extension)
                    seen.update(int(x) for x in images)
                    extended.append(int(min(images)))
        representatives = sorted(extended)
    assert len(representatives) == 107
    return representatives


@cache
def extension_table(roots, order=7):
    """Encode an extension up to permutations of the added vertices only."""
    width = (order - roots) // 2
    edges = pairs(roots + width)[len(pairs(roots)):]
    permutations = []
    for tail in itertools.permutations(range(roots, roots + width)):
        order = tuple(range(roots)) + tail
        permutations.append([edges.index(tuple(sorted((order[i], order[j])))) for i, j in edges])
    return np.array([min(sum(((raw >> old) & 1) << new for new, old in enumerate(order))
                         for order in permutations) for raw in range(1 << len(edges))])


class Samples:
    def __init__(self, graph, order=7):
        self.order = order
        self.labeled = relabelings(order, graph)
        self.columns = {edge: (self.labeled >> i) & 1 for i, edge in enumerate(pairs(order))}
        self.by_size = {}

    def encode(self, edges):
        result = np.zeros(factorial(self.order), dtype=np.int64)
        for bit, edge in enumerate(edges):
            result |= self.columns[edge] << bit
        return result

    def flags(self, k, order=7):
        key = k, order
        if key not in self.by_size:
            width = (order - k) // 2
            extra = pairs(k + width)[len(pairs(k)):]
            other = [(i + width if i >= k else i, j + width) for i, j in extra]
            canonical = extension_table(k, order)
            self.by_size[key] = (
                self.labeled & ((1 << len(pairs(k))) - 1),
                self.encode([(i, k) for i in range(k)]),
                self.encode([(i, k + 1) for i in range(k)]),
                self.columns[k, k + 1],
                canonical[self.encode(extra)], canonical[self.encode(other)],
            )
        return self.by_size[key]


def scaled_coefficients(values):
    denom = lcm(*(v.denominator for v in values))
    return tuple(int(v * denom) for v in values)


def evaluator(term, upper, order=7, lower=None):
    tag, k, h, *args = term
    assert 0 <= k <= order-2 and 0 <= h < (1 << len(pairs(k)))
    if tag == "psd":
        values = np.zeros(len(extension_table(k, order)), dtype=np.int64)
        for flag, value in args[0]:
            assert 0 <= flag < len(values) and abs(value) <= 20000
            values[flag] = value

        def evaluate(samples):
            root, _, _, _, first, second = samples.flags(k, order)
            return -int(np.sum((root == h) * values[first] * values[second]))
        return evaluate

    if tag in ("density_hi", "density_lo"):
        endpoint = upper if tag == "density_hi" else lower
        assert endpoint is not None
        sign = 1 if tag == "density_hi" else -1
        def evaluate(samples):
            root, _, _, edge, _, _ = samples.flags(k, order)
            selected = root == h
            return sign * (endpoint.denominator * int(np.sum(selected * edge))
                           - endpoint.numerator * int(np.sum(selected)))
        return evaluate

    scale = 1
    if tag == "fcut":
        numerators, scale, tangent_string = args
        assert 1 <= scale <= 10000 and len(numerators) == 1 << k
        assert all(isinstance(v, int) and 0 <= v <= scale for v in numerators)
        weights = np.array(numerators, dtype=np.int64)
    elif tag == "cut":
        selection, tangent_string = args
        weights = np.array([(selection >> i) & 1 for i in range(1 << k)], dtype=np.int64)
    else:
        raise ValueError(tag)
    tangent = Fraction(tangent_string)
    assert tangent > 0
    a = Fraction(2, 25)
    curvature = (upper-2*a)/(2*tangent)-a
    coefficients = scaled_coefficients([
        -(upper-a+(upper-2*a)*tangent/2)-curvature,
        2*upper+4*curvature, -4*curvature, Fraction(-2)])

    def evaluate(samples):
        root, first, second, edge, _, _ = samples.flags(k, order)
        active = root == h
        in_first = weights[first]
        in_both = active * in_first * weights[second]
        counts = (scale**2 * int(np.sum(active)), scale * int(np.sum(active * in_first)),
                  int(np.sum(in_both)), int(np.sum(in_both * edge)))
        return sum(a*b for a, b in zip(coefficients, counts))
    return evaluate
