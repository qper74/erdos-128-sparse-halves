# Exact finite census of sparse halves

For a finite simple graph $G$ and an integer $k$, set
$s_k(G)=\min_{|S|=k}|E(G[S])|$. The floor column gives the maximum of
$s_{\lfloor n/2\rfloor}(G)$ over all triangle-free graphs of order $n$.
The ceiling column replaces the floor by a ceiling. The floor conjecture
requires $50s_{\lfloor n/2\rfloor}(G)\le n^2$. The table verifies that
bound for every graph in the indicated range. It therefore also excludes
counterexamples to Left to Solve's R2.H3 of those orders.

| Order | Maximal triangle-free graphs | Floor maximum | Ceiling maximum |
| ---: | ---: | ---: | ---: |
| 0–2 | Handled directly | 0 | 0 |
| 3 | 1 | 0 | 0 |
| 4 | 2 | 0 | 0 |
| 5 | 3 | 0 | 1 |
| 6 | 4 | 0 | 0 |
| 7 | 6 | 0 | 1 |
| 8 | 10 | 1 | 1 |
| 9 | 16 | 0 | 2 |
| 10 | 31 | 2 | 2 |
| 11 | 61 | 1 | 3 |
| 12 | 147 | 2 | 2 |
| 13 | 392 | 2 | 4 |
| 14 | 1,274 | 3 | 3 |
| 15 | 5,036 | 3 | 6 |
| 16 | 25,617 | 4 | 4 |
| 17 | 164,796 | 4 | 6 |
| 18 | 1,337,848 | 6 | 6 |
| 19 | 13,734,745 | 5 | 8 |

For $n\le2$, both choices select at most one vertex. Every floor maximum
satisfies the conjectured bound. The ceiling inequality fails at orders
5, 7, 9, 11, 13, 15, 17 and 19. At order 5 a cycle has at least one edge
among any three vertices, which exceeds $25/50$.

The floor bound also holds at orders 20 and 21. In either case, restrict
the graph to any 19 of its vertices and apply the ceiling result. The
resulting set has 10 vertices, the required floor half size in both orders,
and at most 8 edges. The inequality $50\cdot 8\le n^2$ holds at both orders.

The bound of 8 is attained at order 20 by the balanced blow-up of $C_5$
with classes of size four. For a half, let $a_i$ denote the number of
selected vertices in class $i$. Its edge count is
$\sum_{i=0}^4 a_i a_{i+1}$ with subscripts modulo five. If two class counts
are strictly between 0 and 4, fix their sum and transfer vertices between
them. The edge count is affine when the classes are nonadjacent and
concave quadratic when they are adjacent. Hence some endpoint of the
feasible transfer interval has edge count at most the starting value, and
puts at least one more count at a boundary. Iterating shows that a minimum
occurs at counts $4,4,2,0,0$ in some order. Adjacent full classes contribute
16 edges. For nonadjacent full classes, the class of size two is adjacent
to at least one full class, contributing at least eight edges. Choosing
classes 0 and 2 in full plus two vertices from class 3 gives exactly eight.

## Pruning the generation tree at orders 22 and 23

Every triangle-free graph on 22 vertices has an 11-vertex set spanning at
most nine edges. Taking any 22 vertices gives the same conclusion at order
23. Together with the preceding census this proves the floor-half
conjecture for every order through 23.

The canonical expansions in TriangleRamsey 1.1 add a vertex and may delete
edges between old vertices. Every edge they insert is incident with the
new vertex. A fixed 11-set with at most nine edges therefore retains that
property in every descendant. The generator can return immediately at any
such node. Maximal triangle-free completions on the same vertices suffice
by edge monotonicity.

The table counts visited nodes, followed by those which survive the
sparse-set test and retain their original canonical children. A node below
a discarded ancestor already has the desired 11-set.

| Order | Visited | Surviving |
| ---: | ---: | ---: |
| 16 | 22,170 | 17,847 |
| 17 | 122,291 | 76,856 |
| 18 | 763,679 | 242,974 |
| 19 | 3,750,160 | 155,906 |
| 20 | 2,870,299 | 687 |
| 21 | 8,943 | 1 |
| 22 | 0 | 0 |

An independent scan of all 164,796 unpruned House of Graphs records at
order 17, using the original subset test below, also gives 76,856
survivors. The unique surviving maximal graph at order 21 is the
Grötzsch graph with each of its five original cycle vertices tripled,
its five shadow vertices and apex left single. Its 11-set minimum is ten,
as also checked directly over all 352,716 choices. This threshold concerns
an 11-set at order 21, where the original floor half has size ten.

The [new subset test](census_prune.h) starts with every vertex kept and
branches on removing or retaining a candidate of maximum current degree.
With \(d\) vertices still to remove, the sum of the \(d\) largest current
candidate degrees bounds from above the number of edges that can disappear.
The test uses integer arithmetic. The [build driver](check_pruned_census.py)
checks the SHA-256 of both generator sources, inserts the pruning hook
before the original node count, builds in a temporary directory, prints
the counts and checks that no target-order counterexample survives.
Using the prepared TriangleRamsey source tree described below, run

~~~sh
python3 problems/erdos-128/check_pruned_census.py /path/to/triangleramsey-1.1 22 11 9
~~~

## Twelve vertices spanning at most eleven edges

Every triangle-free graph on 23 vertices contains a 12-set spanning at
most eleven edges. The same set is a floor half at orders 24 and 25 by
restricting to 23 vertices first. At both orders \(50\cdot11\le n^2\).
Consequently the finite floor-half bound holds through order 25.

Run the same pruner with the fixed set size 12 and budget 11. The counts
in its last levels are as follows.

| Order | Visited | Surviving |
| ---: | ---: | ---: |
| 17 | 153,189 | 131,989 |
| 18 | 1,125,795 | 829,768 |
| 19 | 9,965,215 | 4,650,973 |
| 20 | 79,612,305 | 11,728,793 |
| 21 | 274,700,666 | 1,466,582 |
| 22 | 48,467,705 | 239 |
| 23 | 1,029 | 0 |
| 24 | 0 | 0 |

An independent scan of all 164,796 unpruned catalogue graphs at order
17 using increasing 12-subsets gives the same 131,989 survivors. The
canonical-expansion pruning justification is the same as for the 11-set.

~~~sh
python3 problems/erdos-128/check_pruned_census.py /path/to/triangleramsey-1.1 24 12 11
~~~

## Coverage and arithmetic

Adding an edge can only increase $s_k(G)$. Every triangle-free graph has
a triangle-free supergraph on the same vertices that is maximal under edge
inclusion, by adding edges that create no triangle until none remain.
Therefore the maximum over maximal graphs equals the maximum over all
triangle-free graphs. Relabeling preserves $s_k(G)$, so one graph per
isomorphism class suffices.

The checker validates each decoded graph. For each pair of distinct vertices,
an edge requires no common neighbor and a nonedge requires a common neighbor.
The first condition establishes triangle-freeness and the second establishes
maximality. To test an edge budget it chooses the vertices in increasing
order, counts the edges to previously chosen vertices at each choice and
prunes a branch when its added edge count exceeds the remaining budget.
Such a branch cannot later drop back below the budget. For each order and
rounding the program keeps the highest minimum seen so far. It tests that
budget first on each new graph. On failure it increases the budget until a
set fits and uses this graph as an attainer of the new maximum. This gives
exact values using integer arithmetic. The search uses no randomness.
The C program shares its subset-search routine across both input formats.

Independently, the Python checker enumerates all halves of each recorded
attainer with explicit vertex combinations, counts their edges directly
and checks each attainer for triangles. This verifies the reported lower
bounds. The coverage argument, catalogue and C scan give the upper bounds.

## Reproduction

Compile the checker from the project root before changing directories.

```sh
cc -std=c11 -Wall -Wextra -Werror -O3 problems/erdos-128/census.c -o /tmp/erdos128-census
```

Download the graph6 data from the [House of Graphs maximal triangle-free catalogue](https://houseofgraphs.org/MTF).
The following commands use a fresh working directory.

```sh
set -e
set -o pipefail
for n in $(seq 3 17); do
    curl -fsSLO "https://houseofgraphs.org/data/mtf/MTF_N${n}.g6"
done
curl -fsSLO https://houseofgraphs.org/data/mtf/MTF_N18.g6.gz
(cat MTF_N*.g6 && gzip -dc MTF_N18.g6.gz) | shasum -a 256
(cat MTF_N*.g6 && gzip -dc MTF_N18.g6.gz) |
    /tmp/erdos128-census graph6 > catalogue-results.txt
```

The concatenated, decompressed graph6 input had SHA-256
`5dbfd874fb1b049b664792b8ffbe78210e0183ddb4b06e137ba24d70e7d793d6`.
The catalogue contributes 1,535,244 records. The decoding follows the graph6
format definition. [Nauty and Traces User Guide, Section 20](https://users.cecs.anu.edu.au/~bdm/nauty/nug28.pdf)

Regenerate the census with Brinkmann, Goedgebeur and Schlage-Puchta's
`triangleramsey` 1.1, which enumerates all maximal triangle-free graphs
up to isomorphism. The generation algorithm is described in their paper.
[Ramsey numbers R(K3,G) for graphs of order 10](https://arxiv.org/abs/1208.0501)

Use the [generator release and manual](https://caagt.ugent.be/triangleramsey/)
and [nauty 2.9.3](https://pallini.di.uniroma1.it/nauty2_9_3.tar.gz).
The generator archive SHA-256 was
`6d16c21bcdb7a9adf24160cffacb08f880faa0db184d091a9814c1467c5f548a`.
The nauty archive SHA-256 was
`9fc4edae04f88a0f5883985be3b39cf7f898fd6cc96e96b9ee25452743cc1b5b`.

```sh
curl -fsSLO https://caagt.ugent.be/triangleramsey/triangleramsey-1.1.zip
curl -fsSLO https://pallini.di.uniroma1.it/nauty2_9_3.tar.gz
unzip triangleramsey-1.1.zip
tar xzf nauty2_9_3.tar.gz
(cd nauty2_9_3 && ./configure)
for item in naugraph.c nautil.c nauty.c nauty.h naurng.c naurng.h \
    schreier.c schreier.h sorttemplates.c naututil.h nausparse.h; do
    cp "nauty2_9_3/$item" triangleramsey-1.1/
done
make -C triangleramsey-1.1
./triangleramsey-1.1/triangleramsey 18 outputlevel 3 > generated18.mc
shasum -a 256 generated18.mc
/tmp/erdos128-census multicode < generated18.mc > generated18-results.txt
diff <(rg '^[0-9]' catalogue-results.txt) <(rg '^[0-9]' generated18-results.txt)
```

The locally generated multicode stream at order 18 had SHA-256
`650cc51142eed76ac76a6c12bb5fdb5aebad92d7bb6f6838374087990bc94333`.
The two runs agreed on all counts and exact maxima through order 18.

Extend the generator run through order 19 in Bash or Zsh.

```sh
set -o pipefail
./triangleramsey-1.1/triangleramsey 19 outputlevel 3 |
    tee >(shasum -a 256 > generated19.sha256) |
    /tmp/erdos128-census multicode > generated19-results.txt
```

The stream through order 19 contained 15,269,989 records and had SHA-256
`a0b2ed0787631688c121f97cd7119733b5fb2459a39c43edc5e86aa2d6dd0f36`.
The 19-vertex count agrees with the House of Graphs published count.
The recorded output comes from this run.

From the project root, check the recorded output's extremizers.

```sh
python3 problems/erdos-128/census_check_witnesses.py < problems/erdos-128/census-results.txt
```
