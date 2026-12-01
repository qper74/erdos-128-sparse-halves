"""Verify rational certificates combining cuts and sparse halves on eight positions."""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from pathlib import Path
import gzip
import json
import sys

import numpy as np

from check_cut_completion import cap as deletion_cap, envelope, verify as verify_scalar
from check_eight_vertex import eight_representatives
from check_seven_vertex import Samples, evaluator, extension_table, pairs, scaled_coefficients


@cache
def valid_patterns(k, h):
    edges = [edge for j, edge in enumerate(pairs(k)) if h >> j & 1]
    return [v for v in range(1 << k) if all(not (v >> i & v >> j & 1) for i, j in edges)]


def independent_family(mask, k, h):
    allowed = valid_patterns(k, h)
    family = [i for i in allowed if mask >> i & 1]
    return (sum(1 << i for i in family) == mask and 0 not in family
            and all(a & b for a, b in combinations(family, 2)))


def square_row(k, h, entries, order):
    size = len(extension_table(k, order))
    values = np.zeros(size, dtype=np.int64)
    for i, v in entries:
        assert 0 <= i < size and type(v) is int and abs(v) <= 20000
        values[i] = v

    def square(samples):
        key = ('square', k, h, order)
        if key not in samples.by_size:
            root, _, _, _, first, second = samples.flags(k, order)
            active = root == h
            codes, counts = np.unique(first[active]*size + second[active], return_counts=True)
            samples.by_size[key] = codes // size, codes % size, counts
        first, second, counts = samples.by_size[key]
        return -int((values[first] * values[second]) @ counts)
    return square


@cache
def validate_cap(a, high, q):
    assert 0 < a < F(1, 2)
    b = 1-a
    z = (F(1, 2)-a)/b
    y = q/deletion_cap(a, thresholds(q)[1])
    assert min(envelope(a), high*(1-(a/b)**2)/8,
               z*high/2-z*(1-z)*y) <= q


@cache
def peel_gain_boxes(q, three_parts=False):
    threshold = thresholds(q)[1]
    limit = threshold/(1-threshold)
    boxes = []
    factor = q
    for i in range(1000):
        u, v = F(i, 1000), F(i+1, 1000)
        t = min(u, limit)**2
        improvement = q*(1+u)**2*t/(1-t)
        if three_parts:
            factor = max(factor, q/(1-t))
            base = factor*(1+u)**2
            def upper_cost(y):
                return (1-u)*y/(1+u) + max(0, u/2-(4-u)*y/(1+u))**2
            if upper_cost(base) < q:
                # The upper cost is convex in y. If both endpoints fail,
                # every intermediate y fails as well.
                lo, hi = base, F(1, 2)
                for _ in range(35):
                    mid = (lo+hi)/2
                    if upper_cost(mid) <= q:
                        lo = mid
                    else:
                        hi = mid
                factor = max(factor, F(int(lo*10**9/(1+u)**2)-1, 10**9))
            improvement = (factor-q)*(1+u)**2
        uniform = u*improvement/(1+u)
        peel = u*improvement + q*u*u*(1+u) - (F(3, 4) if three_parts else 1)*v**3/8
        boxes.append((u, v, 4*min(improvement, max(uniform, peel))))
    return boxes


@cache
def checked_gain(low, q, tangent, numerator, three_parts=False):
    assert type(numerator) is int and numerator >= 0 and tangent > 0
    gain = F(numerator, 10**8)
    for u, v, improvement in peel_gain_boxes(q, three_parts):
        distance = max(0, u-tangent, tangent-v)
        assert gain <= improvement + (low-8*q)*distance**2/(2*tangent)
    return gain


def localized_square(k, h, tag, entries, low, high, q, budget):
    kind, *args = tag
    gain = 0
    if kind in ('peelhal', 'part3hal'):
        gain = checked_gain(low, q, F(args[1]), args.pop(), kind == 'part3hal')
        kind = 'hal'
    marked_cap = None
    if kind in ('deg_bound', 'major_bound'):
        kind = kind.removesuffix('_bound')
        marked_cap = F(args.pop())
        validate_cap(marked_cap, high, q)
    order = 7 if kind in ('deg', 'major') else 6
    assert k <= order-2 and (order-k) % 2 == 0
    size = len(extension_table(k, order))
    values = np.zeros(size, dtype=np.int64)
    for i, v in entries:
        assert 0 <= i < size and type(v) is int and abs(v) <= 20000
        values[i] = v
    patterns = np.arange(1 << k)
    if kind in ('deg', 'major'):
        assert len(args) == (1 if kind == 'deg' else 3)
        assert len(set(args)) == len(args) and all(0 <= j < k for j in args)
        cls = sum((patterns >> j) & 1 for j in args) > len(args)//2
        cap = F(37, 100) if q >= F(241, 10000) else F(2, 5)
        cap = marked_cap if marked_cap is not None else cap
        coef = scaled_coefficients([-cap, 1-cap])
    else:
        bits = args[0]
        assert len(bits) == len(valid_patterns(k, h)) and all(v in (0, 1) for v in bits)
        cls = np.zeros(1 << k, dtype=np.int64)
        cls[valid_patterns(k, h)] = bits
        if kind == 'cut':
            coef = scaled_coefficients([4*budget, 4*budget-2])
        else:
            assert kind == 'hal'
            t = F(args[1])
            assert t > 0
            c = 4*q
            curvature = (high-2*c)/(2*t)-c
            # A state encodes the occupancy sum (0, 1, 2) and the edge bit.
            coef = scaled_coefficients([
                high*occ - 2*edge*(occ==2) - (high-c+(high-2*c)*t/2) + gain
                - curvature*(4*(occ==2)-2*occ+1)
                for occ in range(3) for edge in range(2)])
    key = ('local', k, h, order, kind, tuple(cls.tolist()))

    def evaluate(samples):
        if key not in samples.by_size:
            root, _, _, _, x, y = samples.flags(k, order)
            active = root == h
            first = cls[samples.encode([(i, order) for i in range(k)])[active]]
            if order == 7:
                state = first
            else:
                second = cls[samples.encode([(i, 7) for i in range(k)])[active]]
                edge = samples.columns[6, 7][active]
                state = edge*(first==second) if kind == 'cut' else 2*(first+second)+edge
            code = (state.astype(np.int64)*size+x[active])*size + y[active]
            codes, counts = np.unique(code, return_counts=True)
            samples.by_size[key] = [(codes[z]//size % size, codes[z] % size, counts[z])
                                    for j in range(len(coef))
                                    for z in [codes//(size*size) == j]]
        return sum(c*int((values[i]*values[j]) @ counts)
                   for c,(i,j,counts) in zip(coef, samples.by_size[key]))
    return evaluate


def flag_row(term, low, high, q, budget):
    order = 8
    numerator = None
    three_parts = term[0] == 'part3'
    if term[0] in ('tight', 'part3'):
        _, source_order, term, numerator = term
        assert source_order in (7, 8)
        assert term[0] in ('sparse', 'legacy')
        if term[0] == 'legacy':
            assert term[1] == source_order and term[2][0] in ('cut', 'fcut')
        else:
            assert source_order == 8
    if term[0] == 'legacy':
        _, order, term = term
        assert order in (7, 8) and term[0] in ('psd', 'cut', 'fcut')
    tag, k, h, *args = term
    assert 0 <= k <= order-2 and 0 <= h < 1 << len(pairs(k))
    if tag in ('capind', 'indlow', 'indhi'):
        pattern_bits, *params = args
        allowed = valid_patterns(k, h)
        assert len(pattern_bits) == len(allowed) and all(v in (0, 1) for v in pattern_bits)
        mask = sum(v << i for i,v in zip(allowed, pattern_bits))
        assert independent_family(mask, k, h)
        selected = np.zeros(1 << k, dtype=np.int64)
        selected[allowed] = pattern_bits
        if tag == 'capind':
            bound, = map(F, params)
            validate_cap(bound, high, q)
            coeff = scaled_coefficients([-bound, F(1), F(0), F(0), F(0)])
        elif tag == 'indlow':
            t, = map(F, params)
            assert t > 0
            c = 2*q-high-q/(2*t*t)
            coeff = scaled_coefficients([c/2+2*q+q/t, -c, F(0), F(-1), F(0)])
        else:
            u, bound = map(F, params)
            validate_cap(bound, high, q)
            assert 0 <= u <= min(thresholds(q)[1], (F(1, 2)-bound)/(1-bound))
            c = 4*q/(1-(u/(1-u))**2)
            coeff = scaled_coefficients([c, -2*c, c, F(1), F(-1, 2)])
        def independent_row(samples):
            root, first, second, edge, _, _ = samples.flags(k, order)
            active = root == h
            f, g, e = selected[first[active]], selected[second[active]], edge[active]
            counts = int(active.sum()), int(f.sum()), int(f@g), int(f@e), int(e.sum())
            return sum(c*x for c,x in zip(coeff, counts))
        return independent_row
    if tag == 'weighted_square':
        return localized_square(k, h, *args, low, high, q, budget)
    if tag == 'psd':
        return square_row(k, h, args[0], order)
    if tag in ('density_hi', 'density_lo'):
        return evaluator(term, high, 8, low)
    if tag == 'pair':
        sm, tm = args
        assert k + 4 <= 8 and not (sm & tm)
        assert independent_family(sm, k, h) and independent_family(tm, k, h)
        def pair_cost(samples):
            root = samples.labeled & ((1 << len(pairs(k))) - 1)
            active = root == h
            flags = [samples.encode([(i, j) for i in range(k)])[active]
                     for j in range(k, k + 4)]
            s = [(sm >> v) & 1 for v in flags]
            r = [1 - a - ((tm >> v) & 1) for a, v in zip(s, flags)]
            edge = samples.columns[k+2, k+3][active]
            lhs = int(np.sum(r[0] * r[1]))
            rhs = int(np.sum((4 * (1-2*s[0]) * r[1] * s[2] * r[3]
                              + (1-2*s[0]) * (1-2*s[1]) * r[2] * r[3]) * edge))
            return 8 * q.numerator * lhs - q.denominator * rhs
        return pair_cost
    if tag == 'maxdeg':
        i, = args
        assert 0 <= i < k
        def degree(samples):
            root, first, *_ = samples.flags(k, 8)
            active = root == h
            cap = 37 if q >= F(241, 10000) else 40
            return 100 * int(np.sum(active * ((first >> i) & 1))) - cap * int(np.sum(active))
        return degree
    if tag in ('bicut', 'sparse'):
        values = np.zeros(1 << k, dtype=np.int64)
        values[valid_patterns(k, h)] = args[0]
    if tag == 'bicut':
        assert max(map(abs, args[0])) <= 100
        def internal(samples):
            root, first, second, edge, _, _ = samples.flags(k, 8)
            active = root == h
            signed = 10000 + values[first[active]] * values[second[active]]
            return (40000 * budget.numerator * int(active.sum())
                    - budget.denominator * int(signed @ edge[active]))
        return internal
    if tag == 'sparse':
        den, t = 500, F(args[1])
    elif tag == 'cut':
        mask, tangent = args
        values = np.array([(mask >> i) & 1 for i in range(1 << k)], dtype=np.int64)
        den, t = 1, F(tangent)
    else:
        assert tag == 'fcut'
        nums, den, tangent = args
        assert len(nums) == 1 << k and all(type(v) is int for v in nums)
        values, t = np.array(nums, dtype=np.int64), F(tangent)
    assert type(den) is int and 1 <= den <= 10000 and np.all((0 <= values) & (values <= den))
    assert t > 0
    gain = checked_gain(low, q, t, numerator, three_parts) if numerator is not None else 0
    a = 4*q
    curvature = (high - 2*a) / (2*t) - a
    coeff = scaled_coefficients([-(high-a+(high-2*a)*t/2)-curvature+gain,
                                 2*high+4*curvature, -4*curvature, F(-2)])
    def sparse_half(samples):
        root, first, second, edge, _, _ = samples.flags(k, order)
        active = root == h
        f = values[first[active]]
        ff = f * values[second[active]]
        counts = (den**2 * int(active.sum()), den * int(f.sum()), int(ff.sum()),
                  int(ff @ edge[active]))
        return sum(c*v for c, v in zip(coeff, counts))
    return sparse_half


def thresholds(q):
    from check_cut_completion import deletion_allowed

    def largest(density):
        lo, hi = 0, 5000
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if deletion_allowed(density, F(mid, 10000)):
                lo = mid
            else:
                hi = mid
        return F(lo, 10000)
    initial = largest(8*q)
    return initial, largest(8*q / (1 - (initial / (1-initial))**2))


def verify_records(records, graphs):
    functions = {}
    indices = []
    for record in records:
        low, high = map(F, record['interval'])
        q, budget = F(record['half']), F(record['cut'])
        assert F(1, 50) <= q and 8*q <= low < high <= F(1, 2)
        if 'sqrt_cap' in record:
            from check_cut_variance import verify as verify_tail
            verify_tail(q, low, F(record['sqrt_cap']), budget, refined=True)
        else:
            verify_scalar(q, budget, *thresholds(q), high/2,
                          peeling=record.get("peeling", False),
                          fill_factor=F(record.get("fill_factor", 1)))
        local = []
        for weight, term in record['terms']:
            assert type(weight) is int and weight > 0
            square = term[0] == 'psd' or (term[0] == 'legacy' and term[2][0] == 'psd')
            key = (json.dumps(term), None if square else (low, high, q, budget))
            if key not in functions:
                functions[key] = len(functions), flag_row(term, low, high, q, budget)
            local.append(functions[key][0])
        indices.append(local)
    rows = [fn for _, fn in functions.values()]
    data = []
    for graph in graphs:
        samples = Samples(graph, 8)
        data.append([fn(samples) for fn in rows])
    for record, idx in zip(records, indices):
        columns = [[col[i] for i in idx] for col in data]
        check_combination(record, columns)


def check_combination(record, columns):
    low, high = map(F, record['interval'])
    q = F(record['half'])
    weights, terms = zip(*record['terms'])
    norms = [max(map(abs, row)) for row in zip(*columns)]
    assert min(norms) > 0
    scale = 10**17
    lower_bound = min(sum((w*x*scale)//n for w, x, n in zip(weights, col, norms))
                      for col in columns)
    assert lower_bound > 0
    print(low, high, q, len(terms), 'rows; normalized margin above',
          lower_bound // sum(weights), '/ 10^17', flush=True)


def main():
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('cut_flags.json.gz')
    with gzip.open(source, 'rt') as f:
        records = json.load(f)
    if isinstance(records, dict):
        rows = records['rows']
        records = [{**rec, 'terms': [(w, rows[i]) for w, i in rec['terms']]}
                   for rec in records['intervals']]
    graphs = eight_representatives()
    verify_records(records, graphs)
    if len(sys.argv) == 1:
        from check_cut_variance import verify as verify_tail
        target = F('.0239')
        covered = F('.285')
        verify_scalar(target, F(2, 47), *thresholds(target), covered/2)
        for record in records:
            lo, hi = map(F, record['interval'])
            if F(record['half']) <= target and lo <= covered:
                covered = max(covered, hi)
        assert covered >= F('.3314')
        verify_tail(target, F('.3314'), F('.3715'), refined=True)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Verification requires Python assertions. Run without -O or -OO.")
    main()
