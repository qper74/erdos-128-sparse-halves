"""Exact scalar bounds for sparse halves obtained from an unbalanced cut."""
from fractions import Fraction as F

HALF = F(1, 2)


def envelope(a):
    if a < F(1, 3):
        return 1
    if a < F(3, 8):
        return 3 * a * a / 2 - 5 * a / 4 + F(9, 32)
    return a * (HALF - a) / 2


def deletion_allowed(r, t):
    return r >= t and 4 * (r - t) * (1 - t) >= r * t


def cap(a, threshold):
    b = 1 - a
    z = (HALF - a) / b
    u = min(z, threshold)
    return (1 - (u / (1 - u)) ** 2) / (4 * b * b)


def verify(q, budget, initial, improved, max_edges, max_shore=HALF, peeling=False, fill_factor=F(1)):
    assert fill_factor in (F(1), F(3, 4), F(2, 3), F(5, 8))
    assert deletion_allowed(8 * q, initial)
    density = 8 * q / (1 - (initial / (1 - initial)) ** 2)
    assert improved >= initial and deletion_allowed(density, improved)
    # If z < initial, the initial deletion already reaches z.
    stack = [(F(0), max_shore, F(0), max_edges or F(0), 0)]
    leaves = [0] * 5
    while stack:
        al, ah, ml, mh, depth = stack.pop()
        assert depth < 60, (al, ah, ml, mh)
        yl = q / cap(ah, improved)
        xh = budget - yl
        if peeling and max_edges is not None:
            # One-vertex flips in a maximum cut give C >= 2x, 2y.
            xh = min(xh, mh - 3*yl, (mh-yl)/3)
        if xh <= 0:
            leaves[0] += 1
            continue
        if xh + envelope(al) <= q:
            leaves[1] += 1
            continue
        zl, zh = (HALF - ah) / (1 - ah), (HALF - al) / (1 - al)
        if peeling and max_edges is not None:
            # Uniform-marginal fill by peeling independent sets of mass h.
            fill = fill_factor*(HALF-al)**3 / (2*(1-al))
            if (1-zl)*xh + max(zl*(mh-yl), zh*(mh-yl)) + fill <= q:
                leaves[2] += 1
                continue
        hx = (1 - zl) * xh + zh * mh
        if max_edges is not None and hx - zl * (1 - zh) * yl <= q:
            leaves[2] += 1
            continue
        t = (ml - budget) / ah
        if peeling and max_edges is not None:
            t = max(t, 2*yl/ah)
        if t >= HALF:
            leaves[3] += 1
            continue
        if max_edges is not None and t >= HALF - al:
            v = (HALF - ah) / (1 - al - t)
            if (1 - v) * hx <= q * (1 - v + zl):
                leaves[4] += 1
                continue
        if ah - al >= mh - ml:
            mid = (al + ah) / 2
            stack.extend([(al, mid, ml, mh, depth + 1),
                          (mid, ah, ml, mh, depth + 1)])
        else:
            mid = (ml + mh) / 2
            stack.extend([(al, ah, ml, mid, depth + 1),
                          (al, ah, mid, mh, depth + 1)])
    print(q, budget, sum(leaves), leaves)


if __name__ == '__main__':
    verify(F(199, 8000), F(2, 47), F(187, 1000), F(39, 200), F(3197, 20000))
    verify(F(2401, 100000), F(1, 25), F(1813, 10000), F(1813, 10000), None)
    verify(F(23999, 1000000), F(40001, 1000000),
           F(1813, 10000), F(187, 1000), None, F(39, 100))
