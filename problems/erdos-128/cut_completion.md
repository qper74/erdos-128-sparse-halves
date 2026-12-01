# A general sparse-half bound from a cut and a neighborhood

**Theorem.** Every finite triangle-free graph on \(n\) vertices has a set of \(\lfloor n/2\rfloor\) vertices spanning at most \(199n^2/8000=0.024875n^2\) edges. If \(2|E|/n^2\le0.2486\) or \(2|E|/n^2\ge0.3197\), the bound is \(0.02401n^2\). The conjectured coefficient is \(0.02\).

We use the maximum-cut theorem of Balogh, Clemen and Lidický (Theorem 2 of the linked arXiv version) and the independent-set completion inequality of Razborov with its extension down to independence ratio one third recorded by Pablo Miguel Argudo. Argudo introduced the use of these two estimates together by erasing the edges of the smaller shore. Here we retain a second independent set on the larger shore and use a degree-variance inequality to remove vertices from that shore. The final scalar inequalities have a short verifier using only rational arithmetic. No external review or claim of priority is implied. [Balogh–Clemen–Lidický](https://arxiv.org/abs/2103.14179) · [Razborov, Theorem 3.6](https://arxiv.org/abs/2104.09406) · [Argudo's cut argument and proof of the extension](https://raw.githubusercontent.com/pma1999/erdos-128-sparse-halves/main/outputs/cut-independent.tex) · [Exact verifier](check_cut_completion.py)

All vertex masses are divided by \(n\), and unordered edge counts by \(n^2\). Use fractional selections with the product cost on each edge. Equivalently replace each vertex by an interval of its mass and use measurable subsets in the resulting step graph. For a finite graph, moving mass between two fractional coordinates at fixed sum gives a concave quadratic, so repeated endpoint rounding and dropping a possible last half vertex produces the required floor half. Let \(\beta\) be the minimum fractional half cost.

## Deleting part of a triangle-free graph

Normalize the graph in this paragraph to total mass one. Write \(e\) for its edge mass, \(r=2e\), \(d_x\) for a degree and \(D_x=\int_{N(x)}d_y\,dy\). Thus \(\int D_x\,dx=\int d_x^2\,dx\). If \(0< u<1/2\) and
\[
 4(r-u)(1-u)\ge ru,
\]
one can remove mass \(u\) and leave cost at most \(e(1-2u)\).

Indeed, for \(d=d_x\ge u\), remove fraction \(u/d\) of the independent neighborhood. This works whenever \(D_x\ge rd\). For \(d<u\), remove all its neighbors and keep fraction \((1-u)/(1-d)\) of the rest. This works whenever
\[
 D_x\ge H(d)=e\left[1-\frac{(1-2u)(1-d)^2}{(1-u)^2}\right].
\]
The tangent at \(u\) to \(H(d)-rd\) gives \(H(d)-rd\le ru(u-d)/(1-u)\) for \(d<u\). Since \((d-r)^2\ge4(r-u)(u-d)\), in both cases the required threshold on \(D_x\) is at most \(rd+(d-r)^2\). This last expression has mean \(\int d_x^2\), so some root works. At \(u=0\) the assertion is immediate. Uniform thinning after this deletion shows that for \(z\ge u\), a retained mass \(1-z\) can have cost as small as
\[
 e(1-z)^2\left[1-\left(\frac{u}{1-u}\right)^2\right]. \tag{1}
\]

## Three halves using an independent set in the larger shore

In the original graph take a cut with shore masses \(a\le1/2\), \(b=1-a\), internal costs \(x,y\), and crossing cost \(C=m-x-y\), where \(m=|E|/n^2\). Set \(h=1/2-a\), \(z=h/b\). If \(a>0\), some vertex in the smaller shore has at least \(C/a\) neighbors by mass in the larger shore. Take an independent subset \(U\) of such a neighborhood of mass \(t\), with \(h\le t<1/2\). Write \(R=B\setminus U\), \(l=b-t\), \(v=h/l\), and \(e_R=e(R)\). A mass of at least \(1/2\) in the independent neighborhood already gives the result. The following construction is used only when \(h>0\).

* Start with the small shore and add mass \(h\) either uniformly from \(U\) or uniformly from \(R\), choosing the former with probability \(t/b\). Each point in the large shore has marginal \(z\). The expected cost is \(x+zC+zv e_R\).
* Take \(U\) and fraction \(1-v\) of \(R\). This half costs \((1-v)y-v(1-v)e_R\), since all edges inside \(B\) touch \(R\).

Multiply the second bound by \(z/(1-v)\) and add it to the first. The internal cost of \(R\) cancels, giving
\[
 \beta\le\frac{1-v}{1-v+z}\big[(1-z)x+zm\big]. \tag{2}
\]
The simpler uniform fill from all of \(B\) also gives
\[
 \beta\le(1-z)x+zm-z(1-z)y. \tag{3}
\]

## Combining the estimates

Take a cut with \(x+y\le I\), where \(I=2/47\) always works. In either density tail one may use \(I=1/25\). To transfer the large-order cut theorem to each finite graph, blow up all vertices equally. The cut cost is multilinear in the fraction of each twin class on one shore and has a minimum at integral class choices, so the normalized minimum is unchanged. At the lower tail endpoint, adjoining a vanishing fraction of isolated vertices puts the blow-ups below the stated binomial-density threshold and leaves the original cut cost unchanged in the limit.

Deleting the internal edges of the small shore gives
\[
 \beta\le x+F(a),\qquad
 F(a)=\begin{cases}
  3a^2/2-5a/4+9/32&1/3\le a\le3/8,\\
  a(1/2-a)/2&3/8\le a\le1/2.
 \end{cases} \tag{4}
\]
Indeed the modified graph has an independent set of at least the indicated size. The completion envelope is nonincreasing, and returning the removed edges raises any fixed fractional cost by at most \(x\).

Suppose \(\beta>q\). In the larger shore the relative degree density \(r=2y/b^2\) exceeds \(8q\) by choosing a uniform half there. For fixed \(T_1\le T_2\), first use (1) with \(u=\min(z,T_1)\). When \(z\ge T_1\), this improves the necessary lower bound on \(r\) to \(8q/[1-(T_1/(1-T_1))^2]\), so one may next use \(u=\min(z,T_2)\). The deletion hypothesis is increasing in \(r\) and decreasing in \(u\) on this range. If \(z<T_1\), the first deletion already reaches \(z\). Thus
\[
  y>q/k(a),\qquad k(a)=\frac{1-[u/(1-u)]^2}{4b^2},
  \qquad u=\min(z,T_2).
\]
Here \(k\) is nondecreasing: before the switch it is proportional to \(1/b^2\), and after the switch it equals \(a/b\). Use \((T_1,T_2)=(0.187,0.195)\) at \(q=199/8000\) and \((0.1813,0.1813)\) at \(q=0.02401\). The verifier checks the two deletion hypotheses exactly.

For the tails the inequalities \(x\ge0,\ x\le I-y\) and (4) suffice, in 272 intervals. For the middle band it is enough to use \(0\le m\le3197/20000\). For each closed box in \((a,m)\), substitute \(y\ge q/k(a_{\rm high})\), \(x\le I-q/k(a_{\rm high})\), and \(t\ge(m_{\rm low}-I)/a_{\rm high}\) whenever the latter lower bound is positive. One can choose \(U\) of exactly this lower-bound mass. The verifier applies (2) only when that mass covers the largest possible \(h\), using a lower bound on \(v\) and the fact that \((1-v)/(1-v+z)\) decreases in both variables. It also checks (3), (4) and nonnegativity. On 3,569 boxes these inequalities rule out \(\beta>199/8000\), covering the full closed rectangle.

~~~sh
python3 problems/erdos-128/check_cut_completion.py
~~~
