# Filling a cut by independent sets and bounding the variance of the other shore

Write \(m=|E|/n^2, r=2m\), and let \(\beta\) be the least unordered product cost of a fractional half. All selections can be realized on the atomless equal blow-up of the input. A cheaper fractional half gives a cheaper floor half by concave transfers. [Cut completion](cut_completion.md) · [Eight-position inequalities and exact checks](cut_flags.md)

## A random small set with uniform marginals

In a triangle-free shore of mass \(b\), take a target mass \(0<h\le b\). There is a random fractional selection of exact mass \(h\) with marginal \(h/b\) at every point and expected internal cost at most \(h^3/(2b)\).

While the residual mass is at least \(2h\) and a residual neighborhood has mass at least \(h\), peel off an independent piece of that neighborhood of mass exactly \(h\). The process stops after finitely many peels. The remaining shore \(R\) has mass at least \(h\), and \(e(R)\le h|R|/2\). Indeed, either its degrees are at most \(h\), or its mass is below \(2h\) and Mantel's bound applies. Choose one piece, including the residual piece, with probability proportional to its mass. Take a peeled piece in full or take the constant fraction \(h/|R|\) of the residual piece. The latter event contributes at most \((|R|/b)(h/|R|)^2h|R|/2\), as claimed. At \(h=0\) take the empty profile.

Let the smaller shore have mass \(a=1-b\) and cost \(x\). Write \(y\) for the larger shore cost, \(C=m-x-y\), \(h=1/2-a\), and \(z=h/b\). Adding the random profile to the smaller shore gives
\[
 \beta\le x+zC+h^3/(2b).
\]
This estimate applies to every cut. When checking what follows from the *existence* of a cut of cost at most \(I\), one may choose a maximum cut. Moving a single vertex then gives internal degree at most crossing degree on either shore. In particular \(C\ge2x,2y\). The [scalar verifier](check_cut_completion.py) uses these extra inequalities only in the cut-to-half implication.

## Improving the coefficient by a balanced partition

For each weighted finite triangle-free graph of mass \(b\) and \(0<h\le b\), minimize the expected internal cost over random fractional selections of mass exactly \(h\) whose marginal everywhere is \(h/b\). Denote the minimum by \(K\), and let \(C_*\) be the supremum of \(2bK/h^3\) over all these inputs. The feasible probability measures on the compact profile polytope form a compact set, and the preceding lemma gives \(C_*\le1\). We prove \(C_*\le3/4\).

Peel as above and write the remaining mass as \(R=kh\). Conditional on choosing the remainder, its normalized cost contribution is \(2k/h^2\) times its conditional expected cost. In this remainder take a uniformly chosen class from a balanced partition into two or three parts. The respective expected costs are at most \(R^2/32\) and \(R^2/108\), by the sum-of-internal-edges bounds for these partitions. To apply the finite theorems, first take rational fiber weights, replace each vertex by twins, and take sufficiently many twins with total count divisible by six. Project each class to its vector of fractions in the fibers. This preserves its product cost, and the random class gives uniform marginals. Approximate real weights by positive rational weights on the same support and take a convergent subsequence of the finitely many vectors. [Balogh, Clemen and Lidický, *10 Problems for Partitions of Triangle-free Graphs*, Theorems 1.1 and 1.6](https://arxiv.org/abs/2203.15764)

* For \(2\le k\le3\), thin the chosen half to mass \(h\). Its cost is at most \(h^2/8\), giving a normalized contribution at most \(k/4\).
* For \(3\le k\le9/2\), thin the chosen third to obtain cost at most \(h^2/12\) and contribution at most \(k/6\).
* For \(1\le k\le2\), thin a chosen half to mass \((k-1)h\), then keep its complement. Uniform marginals and Mantel's inequality give cost at most \((2/k-1)R^2/4+(k-1)^2h^2/8\). The normalized contribution is at most \(k(1+2k-k^2)/4\le3/4\). Differentiating gives the maximum at \((2+\sqrt7)/3\).
* For \(k\ge9/2\), the mean degree in the remainder is at most \(h\). Choose a uniform-marginal profile \(f\) of mass \(\lambda h\) with \(\lambda=19/20\), then use \(c+(1-c)f\) with \(c=(1-\lambda)/(k-\lambda)\). Its expected cost is at most
  \[
  [c^2+2c(1-c)\lambda/k]kh^2/2+(1-c)^2 C_*\lambda^3h^2/(2k).
  \]
  Multiplication by \(2k/h^2\) gives \(1-X+\lambda X C_*\), where \(X=[\lambda(k-1)/(k-\lambda)]^2\ge17689/20164=X_0\).

The first three bounds are at most \(3/4\). Since \(\lambda C_*<1\), taking the supremum gives \(C_*\le\max(3/4,1-X_0+\lambda X_0 C_*)\). The second affine function has fixed point \(49500/67189<3/4\). This proves the claimed improvement to \(K\le3h^3/(8b)\).

## A centered neighborhood gives the coefficient two thirds

The preceding coefficient \(C_*\le3/4\) admits the sharper bound \(C_*\le2/3\). Keep the same peeling procedure and normalize its residual mass to one. Write \(z=h/R=1/k\), and let \(M\) be the integral operator of the residual adjacency function, with degree function \(d\) and mean degree \(r\). For \(k\ge2\) all degrees are at most \(z\). The normalized residual contribution of a uniform-marginal mass-\(z\) profile of expected unordered cost \(e\) is \(2e/z^3\), since the choice probability of the remainder is \(R/b\).

For \(1\le k\le2\) the complement construction above gives at most \((17+7\sqrt7)/54<2/3\). For \(2\le k\le8/3\) use the thinned half. For \(8/3\le k\le3\) top up a random third with a constant fraction of its complement. In the top-up calculation above put \(\lambda=k/3\). A random third has coefficient at most \(1/2\) at its own mass. The resulting bound is \(1-[(k-1)/2]^2(1-k/6)\le1-(5/6)^2/2<2/3\). For \(3\le k\le4\) thin the third.

For \(k\ge4\), put \(s=r/z\). If \(s\le2/3\), the constant profile suffices. Otherwise draw a uniform residual root \(v\) and take
\[
 f_v(x)=z+\tfrac35\big(M(v,x)-d(v)-d(x)+r\big).
\]
Both the integral in \(x\) and the marginal in \(v\) equal \(z\). The profile lies between \(z[1-(3/5)(2-s)]\ge0\) and \(z+(3/5)(1+r)\le1\). With \(P\) the orthogonal projection away from constants, its expected ordered cost is \(z^2 r+(9/25)\operatorname{tr}((PMP)^3)\). This follows by expanding the quadratic cost and using \(P^2=P\). For the weighted finite graph, the trace is an ordinary finite-dimensional one in the orthonormal fiber basis. Triangle-freeness gives \(\operatorname{tr}(M^3)=0\), and expansion yields
\[
 \operatorname{tr}((PMP)^3)=-r^3+3r\mathbb E d^2-3\langle d,Md\rangle .
\]
The maximum-degree bound gives \(\|M\|_{\rm op}\le z\) by Cauchy–Schwarz. If \(V=\operatorname{Var}(d)\), writing \(d=r+(d-r)\) therefore gives \(\langle d,Md\rangle\ge r^3+(2r-z)V\). As \(V\le r(z-r)\), the trace is at most \(-r^3+3r(z-r)^2\). After division by \(z^3\), the ordered cost is bounded by
\[
 s+(9/25)(2s^3-6s^2+3s)
 =16/25+\big[2(1-s)-18(1-s)^3\big]/25\le2/3 .
\]
Thus every finite weighted triangle-free shore has a uniform-marginal random selection of exact mass \(h\) and expected internal cost at most \(h^3/(3b)\).

## A uniform-marginal coefficient of five eighths

For a weighted triangle-free graph of mass \(b\) and any \(0<h\le b\), there is a random selection of exact mass \(h\) with uniform marginal \(h/b\) and expected unordered edge cost at most \(5h^3/(16b)\). We give the bounds used by the [rational verifier](check_fair_fill.py). As above, split fibers when assigning fractional parts. Peel independent groups of mass \(h\) until the remaining mass is less than \(2h\) or its maximum independent mass is less than \(h\). Select each peeled group with probability \(h/b\) and use the residual graph with probability equal to its mass divided by \(b\). By scaling it suffices to show that the residual contribution to \(2bK/h^3\) is at most \(5/8\).

**A dense graph and its fair bisection.** Normalize vertex mass to one, and call its unordered edge mass \(m\). There is a bisection whose randomly chosen side has expected cost \(B\le1/32\) by the balanced partition theorem above. For \(m\ge1/5\), sample an edge weighted by its endpoints. Their expected degree sum is \(\mathbb E d^2/m\ge4m\). Some edge therefore gives two disjoint independent neighborhoods leaving uncovered mass at most \(c=1-4m\). If both neighborhoods have mass at most a half, separate them, then complete each side to a half. Each internal edge meets the uncovered set, so the sum of internal costs is at most \(c/2\) and \(B\le c/4\) for this case.

If the larger neighborhood has mass \(a>1/2\), put \(b'=1-a\), and let \(y\) be the internal mass of its complement. All those internal edges touch the uncovered set, so \(y\le cb'\). On each such edge the two endpoints have disjoint neighbors in the independent set. Their missing degrees into that set sum to at least \(a\). Summing over edges and using internal degree at most \(b'\) gives \(ay\le b'(ab'-(m-y))\). Consequently \(a\le1/2+\sqrt{1/4-m}\) and \(y\le (ab'-m)b'/(2a-1)\). Take a half uniformly from the large neighborhood, with its complement as the other side of a bisection. The expected cost of a random side is \([m(1-1/(2a))+y/(2a)]/2\). In this formula the uniform fraction may be assigned deterministically in each fiber because the neighborhood is independent. The verifier takes the worse of the two cases, then the better of this bound and \(1/32\).

For residual mass \(k h\), \(1\le k\le2\), thin a random bisection side to mass \((k-1)h\) and take its complement. In terms of the unit-mass \(m,B\) above, its contribution is at most \(2k^2(2-k)m+8k(k-1)^2B\).

**A degree-moment refinement.** For \(k\ge2\) in the unpeeled remainder use unit total mass and put \(z=1/k\), \(r=sz\), \(V=tz^2\) with \(V=\operatorname{Var}(d)\). All degrees are at most \(z\). In addition to the norm estimate above, positivity of the kernel gives
\[
 0\le\langle z-d,M(z-d)\rangle
   =z^2r-2z\mathbb E d^2+\langle d,Md\rangle.
\]
After division by \(z^3\), the two upper bounds on the centered cubic trace are affine in \(t\). They are \(-s^3+3(1-s)t\) and \(2s^3-6s^2+3s-3(2-s)t\). Their slopes have opposite weak signs, so their minimum is bounded by the value at their intersection \(t=s(1-s)^2/(3-2s)\). This yields
\[
 T(s)=-s^3+3s(1-s)^3/(3-2s).
\]
In the centered-neighborhood profile use coefficient \(\theta=\min\{1/(2-s),(k-1)/(k+s)\}\). The lower and upper range bounds follow respectively from \(d\le z\) and \(M(v,x)\le1\). Taking also the constant profile gives a normalized contribution at most \(s+\theta^2\min(0,T(s))\). For \(k\ge9/2\) the same bound at \(k=9/2\) suffices because the allowable coefficient only increases.

**An independent neighborhood and its complement.** Here use units in which the requested mass is one, so total residual mass is \(k\), maximum degree is at most one, and edge mass is \(m=ks/2\). A maximum-degree neighborhood contains an independent set of mass \(s\). Its total incident edge mass \(C\) lies between \(\max(0,s-k(1-s))\) and \(s\), since the total degree deficit below one is \(k(1-s)\). Top up the set to mass one with a fraction \(p=(1-s)/(k-s)\) of each outside fiber to form a group \(F\). The group and its complement have internal costs
\[
 e_F=p^2m+p(1-p)C,\qquad M'=(1-p)^2(m-C).
\]
Choose \(F\) with probability \(1/k\), and otherwise make a fair unit selection in its complement. These choices give marginal \(1/k\) everywhere. If the contribution in the complement of mass \(k'=k-1\) is bounded by \(P(k',M')\), the total contribution is at most \(2e_F+P(k',M')\).

The function \(P(k,m)\) uses partitions without any degree assumption. For \(1\le k\le2\), complementing a thinned half gives \(2(2-k)m+k(k-1)^2/4\). For \(2\le k\le3\), choose the better of thinning a fair half, giving \(k/4\), and topping up a fair third with \(p=(3-k)/(2k)\), giving
\[
 2k\big[(p^2+2p(1-p)/3)m+(1-p)^2 k^2/108\big].
\]
For \(k\ge3\), thinning a fair third gives \(k/6\). The partition bound applies directly to the whole residual graph as well.

The verifier uses the ranges \([1,2],[2,3],[3,4],[4,9/2],[9/2,\infty)\). It bounds every factor by its rational interval endpoints and rounds square roots upward. In the first range it subdivides the possible larger-neighborhood mass into twelve intervals. In the middle ranges it subdivides the possible incident edge mass into eight intervals to retain its influence on both group costs. The five respective counts are 682, 149, 102, 220 and 17 terminal boxes. Together they prove the claimed coefficient. The uniform complete bipartite graph with two equal shores already requires coefficient at least \(16/27\) when the selected fraction is \(3/4\): each such selection has cost at least \((1/2)(1/4)\), since the minimum occurs when one shore is full.

## Better inequalities for every rooted subset

Assume \(\beta>q\). Mark a subset of mass \(s\), its complement, and write \(u=|2s-1|\), so \(b=(1+u)/2\) and \(z=u/(1+u)\). For a fractional marking split each original vertex interval in the prescribed proportions. The [deletion argument](cut_completion.md) gives
\[
 y\ge Y_0+D,\qquad Y_0=q(1+u)^2,\quad
 D=Y_0\frac{\min(u,L)^2}{1-\min(u,L)^2},\qquad L=T_2/(1-T_2),
\]
where \(T_2\) is the second verified deletion threshold at \(q\). For the smaller shore the previous lower bound was \(Y_0-um\). Filling uniformly gives a gain of at least \(uD/(1+u)\) above that lower bound. Filling by the random profile instead gives a gain of at least \(uD+qu^2(1+u)-u^3/8\). Both follow by solving the corresponding upper bound on \(\beta\) for \(x\).

Thus the right side of the [two-position subset inequality](seven_vertex.md) before tangency can be decreased by
\[
  G(u)=4\min\{D,\max(uD/(1+u),\ uD+qu^2(1+u)-u^3/8)\}.
\]
The factor four converts unordered costs to the normalization of that inequality. A tangent parameter \(t>0\) also leaves slack \((r-8q)(u-t)^2/(2t)\). On an interval of densities starting at \(r_0\), the verifier checks the sum of these gains on 1,000 rational intervals in \(u\). This permits a constant improvement in each ordinary or square-weighted tangent inequality. Check the last negative cubic at the upper end of each interval and the other monotone terms at its lower end. A strengthened row can still be evaluated with two fresh positions.

## A variance bound for an expensive deletion

Take a maximum cut with internal cost at most \(I\). In its larger shore use the probability measure normalized to one. Write \(d\) for a vertex's internal degree in this measure, \(\rho=2y/b^2\), \(D_v=\int_{N(v)}d\), and \(V=\operatorname{Var}(d)\). If every half costs more than \(q\), put
\[
 \Delta=\frac{(1-2z)y-q}{b^2},\qquad
 \kappa=\frac{\rho z}{4(1-z)(\rho-z)}.
\]
Use the bound where \(0<z<\rho\) and \(\kappa<1\). For \(d\ge z\), deleting fraction \(z/d\) of the independent neighborhood gives \(D_v-\rho d<\Delta d/z\). For \(d<z\), deleting all neighbors and thinning the rest gives
\[
 D_v-\rho d < \frac{\rho z}{1-z}(z-d)
                  +\Delta\frac{(1-d)^2}{(1-z)^2}.
\]
The same tangent calculation as in the deletion lemma gives this inequality. Under the deletion condition \(\Delta>0\). Averaging uses \(\mathbb E(D_v-\rho d)=V\) and \((z-d)_+\le(d-\rho)^2/[4(\rho-z)]\). Consequently
\[
 (1-\kappa)V\le\Delta\left[\rho/z+\Pr(d<z)/(1-z)^2\right].
\]
Use either one or \(V/(\rho-z)^2\) for the probability upper bound.

Let \(s\) now denote a vertex's cross degree in the original mass scale, \(\bar s=C/b\), \(k=bd\), \(K=\mathbb E k=2y/b\). On a larger-shore edge the cross neighborhoods are disjoint, hence its endpoint prices sum to at most \(a\). Summing gives \(\mathbb E(ds)\le\rho a/2\). Cauchy–Schwarz yields
\[
  \rho^2(\bar s-a/2)_+^2 \le V\operatorname{Var}(s).
\]
If \(F(\gamma)\le q\) in the independent-set envelope, every total degree is less than \(\gamma\) under failure. The maximum-cut property implies \(k\le s\le\gamma-k\). Average \((s-k)(\gamma-k-s)\ge0\) to get
\[
 \operatorname{Var}(s)\le\bar s(\gamma-\bar s)-K(\gamma-K)+b^2V.
\]
One can also use \(0\le s\le\min(a,\gamma)\).

[The rational tail verifier](check_cut_variance.py) bisects only the smaller shore mass. In each interval it uses the lower bound on \(y\) from deletion, \(x\ge\max(0,q-F(a))\), \(y\le I-x\), \(C\ge m-I\), and the degree bounds on both shores. It iterates the deletion threshold five times, stopping at \(z\) if that mass is reached sooner. The Balogh–Clemen–Lidický theorem supplies \(I=1/25\) throughout the upper density tail. For instance \(q=0.02395\), \(r\ge0.3308\), and \(\gamma=0.3711\) give 556 rational intervals. This tail has an explicit coefficient independent of compactness. [Max Cuts in Triangle-free Graphs](https://arxiv.org/abs/2103.14179)

## A deletion estimate on both sides of the degree threshold

Write \(t=\rho-z\), \(A=\rho z/(1-z)\), with \(0<z<1/2\). The two rooted deletion inequalities above also hold when \(\Delta\le0\). For \(d<z\), the upper estimate follows by multiplying the exact deletion cost by \((1-d)^2/(1-z)^2\) and collecting the term in \(\Delta\). All the remaining terms coincide with the tangent calculation at \(\Delta=0\). For \(d\ge z\) the inequality is the exact neighborhood deletion. Both coefficients of \(\Delta\) are at least one. For positive \(\Delta\), bound their average by
\[
 \rho/z + \big[1/z+(2-z)/(1-z)^2\big]\mathbb E(z-d)_+ .
\]
Indeed, for \(d<z\) subtract \(d/z\) from \((1-d)^2/(1-z)^2\) and factor out \(z-d\). The remaining term is \(1/z+(2-z-d)/(1-z)^2\). Cauchy–Schwarz bounds the shortfall by \((\sqrt{V+t^2}-t)/2\). Put
\[
 H=A+\Delta_+\big[1/z+(2-z)/(1-z)^2\big],\qquad
 D_0=\begin{cases}\Delta&\Delta\le0,\\\Delta\rho/z&\Delta>0.\end{cases}
\]
Averaging and completing the square gives
\[
 V < H(\sqrt{V+t^2}-t)/2+D_0,\qquad
 (\sqrt{V+t^2}-H/4)^2<(t-H/4)^2+D_0.
\]
The first bound is monotone in \(H,D_0\) and decreasing in \(t\) on its right side. Thus the rational verifier can replace them by interval upper, upper and lower bounds before completing the square. A nonpositive discriminant excludes the box. Otherwise an upward-rounded square root bounds \(V\) for use in the cross-degree inequality. With \(q=0.0239\), \(r\ge0.3314\), \(\gamma=0.3715\) and \(I=1/25\), the tail verifier covers 647 shore intervals.

There is also a consequence for an arbitrary marked subset. For \(\Delta\le0\), substituting \(v=\sqrt{V+t^2}\ge |t|\) gives
\[
 \sup_{V\ge0}\{A(\sqrt{V+t^2}-t)/2-V\}\le (A/4-t)_+^2 .
\]
For \(t\ge A/4\) the maximum is zero at \(V=0\); for \(t<A/4\) use the unrestricted completed-square maximum. In original units the resulting necessary inequality under failure is
\[
 q\le {1-u\over1+u}y+\left[u/2-(4-u)y/(1+u)\right]_+^2 .
\]
For \(\Delta>0\) its first term already exceeds \(q\). If every subset at one large-shore mass has cost at least \(Y\), uniform thinning gives a lower bound at every larger mass with the same ratio \(Y/(1+u)^2\). At each grid point the verifier carries forward that ratio, also using the previous deletion lower bound. The displayed right side is convex in \(y\), so testing both endpoints excludes the entire intervening range below \(q\) (strict failure supplies strict inequalities). This increases \(D\) in the subset tangent. The improved filling lemma also replaces \(u^3/8\) by \(3u^3/32\) in the smaller-shore gain. Only the cut-to-half implication uses maximality of the cut. The subset improvements apply to every marking. [Exact rational tangent checks](check_cut_flags.py)
