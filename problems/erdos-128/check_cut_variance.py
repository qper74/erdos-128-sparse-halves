"""Rational shore-size cover for the upper density tail."""
from fractions import Fraction as F
from math import isqrt

from check_cut_completion import HALF, cap, deletion_allowed, envelope


def deletion_threshold(q):
    density = 8*q
    for _ in range(5):
        lo, hi = 0, 5000
        while hi-lo > 1:
            mid = (lo+hi)//2
            if deletion_allowed(density, F(mid, 10000)):
                lo = mid
            else:
                hi = mid
        threshold = F(lo, 10000)
        density = 8*q/(1-(threshold/(1-threshold))**2)
    return threshold


def refined_variance(dl, dh, zl, zh, slack):
    # E[(z-d)_+] <= (sqrt(V+(rho-z)^2)-(rho-z))/2.
    gap = dl-zh
    multiplier = dh*zh/(1-zh)+max(0, slack)*(1/zl+(2-zl)/(1-zh)**2)
    additive = slack if slack <= 0 else slack*dh/zl
    discriminant = (gap-multiplier/4)**2+additive
    if discriminant <= 0:
        return 0
    scale = 10**11
    root_upper = F(isqrt(discriminant.numerator*scale**2//discriminant.denominator)+1,
                   scale)
    return (multiplier/4+root_upper)**2-gap**2


def variance_excludes(q, budget, min_edges, gamma, al, ah, yl, yh, refined=False):
    bl, bh = 1-ah, 1-al
    zl, zh = (HALF-ah)/bl, (HALF-al)/bh
    if zl == 0:
        return False
    dl, dh = 2*yl/bh**2, 2*yh/bl**2
    numerator = (1-2*zl)*yh-q
    slack = numerator/(bl**2 if numerator >= 0 else bh**2)
    if refined:
        v = refined_variance(dl, dh, zl, zh, slack)
        if v <= 0:
            return True
    else:
        if dl <= zh:
            return False
        kappa = dl*zh/(4*(1-zh)*(dl-zh))
        if kappa >= 1:
            return False
        if slack <= 0:
            return True
        v = slack*(dh/zl+1/(1-zh)**2)/(1-kappa)
        divisor = 1-kappa-slack/((dl-zh)**2*(1-zh)**2)
        if divisor > 0:
            v = min(v, slack*dh/(zl*divisor))

    s_lower = (min_edges-budget)/bh
    k_lower = 2*yl/bh
    if 2*k_lower >= gamma or s_lower+k_lower >= gamma:
        return True

    def max_variance(upper):
        if 2*s_lower <= upper:
            return upper**2/4
        return s_lower*(upper-s_lower)

    var_s = min(max_variance(min(ah, gamma)),
                max_variance(gamma)-k_lower*(gamma-k_lower)+bh**2*v)
    return s_lower > ah/2 and dl**2*(s_lower-ah/2)**2 >= v*var_s


def verify(q, min_density, gamma, budget=F(1, 25), refined=False):
    assert F(1, 3) <= gamma <= F(3, 8) and envelope(gamma) <= q
    assert min_density >= F(3197, 10000) and min_density/2 > budget
    threshold = deletion_threshold(q)
    stack = [(F(0), HALF, 0)]
    counts = [0, 0]
    while stack:
        al, ah, depth = stack.pop()
        assert depth < 45, (al, ah)
        yl = q/cap(ah, threshold)
        xl = max(0, q-envelope(al))
        yh = budget-xl
        m = min_density/2
        if (yh <= yl or m+xl-yh >= ah*gamma
                or m+2*yl-budget >= (1-al)*gamma or m-budget >= ah*gamma):
            counts[0] += 1
        elif variance_excludes(q, budget, m, gamma, al, ah, yl, yh, refined):
            counts[1] += 1
        else:
            mid = (al+ah)/2
            stack.extend([(al, mid, depth+1), (mid, ah, depth+1)])
    print(q, min_density, gamma, 'shore intervals', *counts)
    return sum(counts)


if __name__ == '__main__':
    verify(F('.02399'), F('.324'), F('.3708'))
    verify(F('.02395'), F('.3308'), F('.3711'))
    verify(F('.0239'), F('.3314'), F('.3715'), refined=True)
