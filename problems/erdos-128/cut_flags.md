# Combining rooted cuts and sparse halves on eight positions

**Theorem.** Every finite triangle-free graph has a floor half spanning at most \(239n^2/10000=0.0239n^2\) edges. The conjectured coefficient is \(1/50\). [Exact certificate](cut_flags.json.gz) · [Independent integer verifier](check_cut_flags.py)

Write \(r=2|E|/n^2\), \(\beta\) for the normalized minimum fractional half cost and \(I(G)\) for the least total normalized internal cost over all bipartitions. Fix a density interval with upper endpoint \(R\). The [cut completion theorem](cut_completion.md) gives a threshold \(B\) such that \(I(G)\le B\) and \(r\le R\) imply \(\beta\le q\). Thus a failure at \(q\) forces *every* cut to have internal cost at least \(B\). This holds for fractional assignments to the two shores as well, by independent random rounding of an unweighted vertex partition.

For each of 410 triangle-free types on eight positions the certificate combines the following inequalities. All roots and extensions are sampled independently with replacement. Conditional on the fixed ordered roots having their specified labeled graph, let \(f(x)\) be a function of the adjacency pattern of a new position to those roots. Below, expectations over fresh positions \(x,y\) are conditional on the actual root placements. Multiply by the indicator of the prescribed root type before averaging.

* For a cut assignment represented by signs \(-1\le f\le1\), put the vertex on one side with probability \((1+f)/2\). Writing \(A_{xy}\) for adjacency, its expected unordered internal edge mass is \(\mathbb E[A_{xy}(1+f(x)f(y))]/4\). It must be at least the cut threshold.
* For \(0\le f\le1\) use the [subset inequality](seven_vertex.md) for a hypothetical \(\beta>q\). In its tangent form the nonpositive expression is
\[
 2rw-2e-(r-4q+(r-8q)t/2)
     -\big((r-8q)/(2t)-4q\big)(2w-1)^2 ,
\]
where \(w=\mathbb E f\), \(e=\mathbb E[A_{xy}f(x)f(y)]\), and the tangent parameter \(t>0\). Here \(e\) counts ordered edges. The coefficient of \(r\) is \(-(2w-1-t)^2/(2t)\), so substituting the upper endpoint of the density interval gives a valid inequality.
* A conditional density row compares the adjacency probability of two fresh positions with either interval endpoint. A square row is minus a conditional square, computed from two independent extensions given the roots. Every such row has nonpositive expectation.

* One can multiply either a conditional subset inequality or a conditional degree upper bound by any squared real function of the fixed roots. Every neighborhood is independent, giving a degree bound from the independent-set envelope or the density-dependent independent-set completion. The verifier checks each explicit threshold. The [uniform-marginal filling lemma](cut_profiles.md) improves a subset tangent by a verified positive constant, including inside the square-weighted version. To evaluate the square, draw two independent extensions assigned the same flag score, independently of the fresh positions in the inequality. The conditional expectation of their score product is the square of the expected score. Four roots, two scored extensions and two fresh positions suffice for one family of subset rows. The flags and the arithmetic are reconstructed directly by the verifier.

The certificate also uses one row with two disjoint rooted independent sets \(S,T\). Let \(s,t\) be their masses and \(d=1-s-t\) the mass of the rest \(D\). If either independent set contains half the vertices, the target follows immediately. Otherwise \(s,t<1/2\), and taking all of \(S\) and fraction \((1/2-s)/d\) of \(D\) gives an exact half. Write \(E_{SD}\) for the crossing edge mass and \(E_{DD}\) for twice the internal unordered edge mass of \(D\). Failure therefore implies
\[
8qd^2 \le 4(1-2s)dE_{SD}+(1-2s)^2 E_{DD}.
\]
Each product on the right can be measured with four independent fresh draws. Intersecting adjacency patterns certify independence because two vertices with a common root neighbor cannot be adjacent.

The verifier sums each row over all \(8!\) labelings at each graph type and divides by its maximum absolute coordinate. This is a fixed positive normalization. At each of the 410 types the nonnegative integer combination of the rows, divided by its total weight, exceeds the lower bounds below. The verifier rounds every normalized term down before summation. Consequently the combination cannot have nonpositive expectation for any probability law on these types. The sixteen combinations use 2,319 distinct row descriptors, including 992 square-weighted inequalities. This use of local cuts follows Balogh, Clemen and Lidický, who bound triangle-free bipartization. Here the hypothetical expensive half itself supplies the cut threshold, and the same type distribution is tested against both kinds of inequalities. [Max Cuts in Triangle-free Graphs, §2.1](https://arxiv.org/abs/2103.14179)

| Lower density | Upper density | Half target | Cut threshold | Rows | Normalized margin exceeds |
| --- | --- | --- | --- | --- | --- |
| 0.285 | 0.29 | 0.0239 | 0.04223 | 410 | \(179\cdot10^{-8}\) |
| 0.29 | 0.295 | 0.0239 | 0.04172 | 410 | \(259\cdot10^{-8}\) |
| 0.295 | 0.3 | 0.0239 | 0.04122 | 409 | \(262\cdot10^{-8}\) |
| 0.3 | 0.305 | 0.0239 | 0.04073 | 408 | \(363\cdot10^{-8}\) |
| 0.305 | 0.31 | 0.0239 | 0.04025 | 405 | \(347\cdot10^{-8}\) |
| 0.31 | 0.315 | 0.0239 | 0.03980 | 401 | \(371\cdot10^{-8}\) |
| 0.315 | 0.3197 | 0.0239 | 0.03974 | 399 | \(450\cdot10^{-8}\) |
| 0.3197 | 0.324 | 0.0239 | 0.03974 | 393 | \(280\cdot10^{-8}\) |
| 0.324 | 0.326 | 0.0239 | 0.03978 | 390 | \(348\cdot10^{-8}\) |
| 0.326 | 0.328 | 0.0239 | 0.03982 | 391 | \(113\cdot10^{-8}\) |
| 0.328 | 0.329 | 0.0239 | 0.03988 | 391 | \(328\cdot10^{-8}\) |
| 0.329 | 0.3295 | 0.0239 | 0.03991 | 391 | \(345\cdot10^{-8}\) |
| 0.3295 | 0.33 | 0.0239 | 0.03993 | 389 | \(280\cdot10^{-8}\) |
| 0.33 | 0.3305 | 0.0239 | 0.03994 | 390 | \(215\cdot10^{-8}\) |
| 0.3305 | 0.331 | 0.0239 | 0.03996 | 386 | \(150\cdot10^{-8}\) |
| 0.331 | 0.3314 | 0.0239 | 0.03998 | 388 | \(121\cdot10^{-8}\) |

For the first eight intervals the cut threshold follows from the scalar completion at the upper density endpoint. For the last eight, use the [variance inequality](cut_profiles.md) at the lower density endpoint with the indicated cut threshold. In either case a failure forces every cut to cost more than the displayed threshold. At density at most 0.285 the scalar argument gives 0.0239 with the published cut bound \(2/47\). At density at least 0.3314 the variance estimate gives 0.0239 with the published cut bound \(1/25\). The fractional half rounds by concave transfers.

~~~sh
uv run --with numpy python problems/erdos-128/check_cut_flags.py
~~~

**Search inputs.** As additional trial square directions, the search used the 48 uncolored blocks in Sonny's *Unconditional 253/10000 Sparse Halves in Triangle-Free Graphs* (version 1.0.0, CC BY 4.0). Their root labels were permuted into this census and their individual directions rescaled and rounded to integers. Other directions were recovered from small semidefinite programs, and the final nonnegative weights were computed for the sixteen intervals above. Every selected direction in the local certificate is checked as an explicit conditional square. [Sonny's original archive](https://doi.org/10.5281/zenodo.24632351) · [License](https://creativecommons.org/licenses/by/4.0/)
