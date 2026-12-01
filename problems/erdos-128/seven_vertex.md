# Subset inequalities for a fractional half

A fractional half assigns weights in \([0,1]\) of total \(n/2\). Its unordered edge cost is the sum of the products of endpoint weights. Pair-transfer rounding gives an integral floor half with no greater cost. The constant fractional half settles \(r\le4/25\). Assume \(4/25\le r\le R=49/256\) and suppose all fractional halves exceed the allowed cost. The empty graph is immediate.

## Two inequalities forced by failure

Choose an ordered list of \(k\) independent uniform vertices with replacement, called the roots. A root type \(H\) specifies the graph on these positions, with the positions labeled. Write \(P\) for its probability. The probability of that type and an edge between two additional positions is \(rP\le RP\), since those two draws are independent of the roots.

For a fixed root tuple, assign a weight \(f(x)\in[0,1]\) to each vertex by its pattern of adjacency to the roots. Write \(A\) for the adjacency indicator and take independent uniform vertices \(x,y\). Put
\[
 w=\mathbb E_x f(x),\qquad e=\mathbb E_{x,y} A_{xy}f(x)f(y),\qquad u=2w-1.
\]
The ordered normalization in \(e\) counts both orientations. Binary weights recover actual subsets. Intermediate weights let part of a pattern class contribute to the selection.
For every positive rational \(h\), the following expression is nonpositive:
\[
 2Rw-2e-
 [R-2/25+(R-4/25)h/2]
 -[(R-4/25)/(2h)-2/25]u^2. \tag{1}
\]
For the fractional version of the arbitrary-subset inequality, take \(B\) to be the heavier of \(f,1-f\), of mass \(y=(1+|u|)/2\), and put \(D=1-B\). In unnormalized unordered units, write \(X,Y\) for the product costs of \(D,B\) and \(C=m-X-Y\) for the cross term. With \(p=1/(2y)\), both \(pB\) and \(1-pB\) are fractional halves. If the minimum floor-half cost is \(b\), these give \(Y\ge b/p^2\) and
\[
 b\le X+(1-p)C+(1-p)^2Y=pX+(1-p)m-p(1-p)Y.
\]
Thus \(X\ge b/p^2-(1/p-1)m\). According as \(f=B\) or \(f=D\), the bound on \(Y\) or \(X\) gives \(mw-n^2 e/2\le my-4by^2\). Substituting \(b>n^2/50\) yields
\[
 2rw-2e\le r-2/25+(r-4/25)|u|-(2/25)u^2.
\]
Use \(|u|\le(h+u^2/h)/2\). The coefficient of \(r\) in the resulting left side minus right side is \(u-(h+u^2/h)/2=-(u-h)^2/(2h)\le0\). Replacing every occurrence of \(r\) by \(R\) therefore preserves the inequality. Multiply (1) by the indicator of any specified root type and average. In particular, three of five roots can determine \(f\), while the edges among all five specify the conditioning event.
