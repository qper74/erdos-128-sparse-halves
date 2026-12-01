"""Rational bounds for exact-mass selections with uniform vertex marginals."""
from fractions import Fraction as F
from math import isqrt

HALF = F(1, 2)
TARGET = F(5, 8)


def dense_half(mass_low, mass_high):
    """Expected cost of a fair half in a graph of total vertex mass one."""
    baseline = F(1, 32)
    if mass_low < F(1, 5):
        return baseline
    delta = F(1, 4) - mass_low
    scale = 10**6
    imbalance = F(isqrt(int(delta * scale**2)) + 1, scale)
    a = HALF + imbalance
    uncovered = 1 - 4*mass_low
    big = 0
    for i in range(12):
        al = HALF + i*imbalance/12
        ah = HALF + (i+1)*imbalance/12
        b = 1-al
        interior = uncovered*b
        if al > HALF:
            interior = min(interior, max(0, al*b-mass_low)*b/(2*al-1))
        big = max(big, (mass_high*(1-HALF/ah) + interior*HALF/al)/2)
    return min(baseline, max(uncovered/4, big))


def near_full(kl, kh, ml, mh):
    fair = dense_half(ml, mh)
    return 2*kh**2*(2-kl)*mh + 8*kh*(kh-1)**2*fair


def partition(kl, kh, edges):
    """Bound 2k times the fair selection cost, normalizing target mass to one."""
    if kh <= 2:
        return 2*(2-kl)*edges + kh*(kh-1)**2/4
    if kl >= 3:
        return kh/6
    assert 2 <= kl <= kh <= 3
    pl, ph = (3-kh)/(2*kh), (3-kl)/(2*kl)
    third = 2*kh*((ph**2+2*ph*(1-pl)/3)*edges + (1-pl)**2*kh**2/108)
    return min(kh/4, third)


def centered(kl, sl, sh):
    theta = min(1/(2-sl), (kl-1)/(kl+sh))
    trace = -sl**3 + 3*sh*(1-sl)**3/(3-2*sh)
    return sh + theta**2*min(0, trace)


def capped(kl, kh, sl, sh):
    edges = kh*sh/2
    direct = min(partition(kl, kh, edges), centered(kl, sl, sh))
    if direct <= TARGET:
        return direct
    # In a neighborhood choose an independent subset of mass s and top it up.
    # The fraction (1-s)/(k-s) decreases in both variables.
    pl, ph = (1-sh)/(kh-sh), (1-sl)/(kl-sl)
    cross_low = max(0, sl-kh*(1-sl))
    best = 0
    for i in range(8):
        cl = cross_low + i*(sh-cross_low)/8
        ch = cross_low + (i+1)*(sh-cross_low)/8
        part_edges = ph**2*edges + ph*(1-pl)*ch
        rest_edges = min((1-pl)**2*(edges-cl), (kh-1)**2/4, (kh-1)/2)
        best = max(best, 2*part_edges + partition(kl-1, kh-1, rest_edges))
    return min(direct, best)


def check(domain, bound):
    stack = [tuple(map(F, domain))]
    leaves = 0
    while stack:
        kl, kh, xl, xh = stack.pop()
        if bound(kl, kh, xl, xh) <= TARGET:
            leaves += 1
        elif kh-kl >= xh-xl and kh > kl:
            assert kh-kl > F(1, 10**8), (kl, kh, xl, xh)
            k = (kl+kh)/2
            stack.extend([(kl, k, xl, xh), (k, kh, xl, xh)])
        else:
            assert xh-xl > F(1, 10**8), (kl, kh, xl, xh)
            x = (xl+xh)/2
            stack.extend([(kl, kh, xl, x), (kl, kh, x, xh)])
    return leaves


if __name__ == '__main__':
    counts = [check((1, 2, 0, F(1, 4)), near_full)]
    for left, right in [(2, 3), (3, 4), (4, F(9, 2))]:
        counts.append(check((left, right, 0, 1), capped))
    counts.append(check((F(9, 2), F(9, 2), 0, 1), lambda k, _, sl, sh: centered(k, sl, sh)))
    print('Uniform-marginal coefficient', TARGET, 'on', sum(counts), 'rational boxes', counts)
