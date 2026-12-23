# Forty signed columns for a quadratic correction

For some absolute $\sigma>0$ put $H=\exp(\sigma(\ln K)^{1/9})$.
At the depths of [the wider interval construction](larger.md),
for every power of two $M\le K^2H$ and every integer $|r|\le67K/8$
there is a vector with at most **40 distinct signed columns** and
$$
                        F_0=0,\qquad W_K\equiv r\pmod M.
$$
Any bounded number of positions may be excluded. The same proof
works for $|r|\le K/2$ at the depths of the
[earlier construction](corrections.md#1-centering-the-interval).
In each case the conclusion holds for all but $o(X)$ depths in
the specified progression in $[X,1.01X]$.

At the quadratic modulus an initial three-column vector with
$F_0=1$ within the indicated distance of the midpoint can thus
be corrected using at most 43 columns in total. The initial
approximation is still needed.

## 1. Separate the parameters

Work at the largest power of two $M\le K^2H$, then reduce to
smaller powers. Fix the target, the corresponding three copies
of the prime construction, and the signs. We have
$\gg X^2/(\ln X)^{12}$ triples $(x,y,z)$ of good parameters
giving the required sum. Each parameter ranges over $O(X)$
possibilities. Any two determine the third. Each copy has an
integer weighted value affine with fixed nonzero slope in its
parameter, so in each copy the full labels modulo $M$ have
bounded multiplicity.

Take a vertex for each parameter in each copy, carrying its eight
physical positions. Join vertices whose positions intersect.
The graph has bounded degree by injectivity of the position maps.
Delete vertices meeting the exclusions, and triples that use
these vertices or contain an edge. This costs $O(X)$ triples by
the two-parameter property. Mark each remaining vertex independently
with probability $1/2$, keeping only marked vertices with no marked
neighbor. Each surviving candidate triple has a probability bounded
below of being kept, since its vertices are nonadjacent and have
bounded degree. Fix an outcome retaining
$\gg X^2/(\ln X)^{12}$ triples. Now the physical supports of
**all** distinct retained vertices are disjoint.

The signed copy $Y$ at a vertex consists of four pairs,
$$
                     Y=2P+2Q+R+S ,
$$
where $P,Q$ are the left pairs and $R,S$ the right pairs in
[the cofactor argument](README.md#2-replacing-doubled-columns-without-increasing-the-count).
All signs are included in the pairs. Each pair separately has
$F_0=0$. We identify a list with its label modulo $M$ when
comparing sums. A pair costs two columns, so our starting cost
is 18 pairs with repetitions. We can afford two extra pairs.

In each copy call a label of type $P$, $Q$ or $P+Q$ heavy if
it occurs at more than 1000 retained vertices of that copy for
that type. A repeated heavy term can be replaced by a fresh equal
term whenever needed. All other labels are light.

* If both pairs are heavy, or $P+Q$ is heavy, declare the vertex
  inactive. A doubled heavy sum can be handled as one unit.
* Otherwise the vertex is active. Its active part $A$ consists
  of the light pairs among $P,Q$. Let $d$ be their number.
  If $d=2$, we can use two light pairs or one light sum $P+Q$.

Partition the triples by these finitely many cases, including
which pairs are light. Work with a class of
$\gg X^2/(\ln X)^{12}$ triples. In all substitutions one can
defer the extra occurrences of heavy terms to the end and then
choose them greedily from the original retained pools, avoiding
every vertex already used. A new full inactive copy also permits
this procedure.

## 2. Doubling across two or three copies

We use the [progression count](../../eleven.md#1-a-progression-bound)
with a slightly larger modulus. Any $M/H^4$ or more residues
contain $\gg M^2/(H^4 K^{1/2})$ progressions with distinct terms.
Indeed use a prime between $2M$ and $4M$ and random progressions
of length $\lfloor K^{1/4}\rfloor$ as there. The same
[Bloom–Sisask bound](https://arxiv.org/pdf/2309.02353#page=1)
applies for sufficiently small $\sigma$. This count exceeds
$O(X^3)$ for large $X$.

Take lists consisting of a light pair or a light sum in each of
two distinct copies of a triple. The types in each role are fixed.
We may also take lists using all three copies. Each vertex occurs
in $O(X)$ lists, by uniqueness of completion. A label $s$ is
usable if $2s$ is a sum of the labels of two vertex-disjoint
lists of the same types. There are fewer than $M/H^4$ unusable
labels occurring among the lists. Otherwise select a representative
list for each such label and apply the progression count. The two
outer lists of every progression must intersect. There are $O(X^3)$
intersecting ordered pairs and at most two middle labels per pair.

For two copies any unusable sum occurs in only $O(1)$ parameter
pairs. All its representations meet any one of them, and fixing
one vertex leaves a prescribed light label for the other. Thus
at most
$$
          O(M/H^4)=o(X^2/(\ln X)^{12})
$$
triples fail any specified two-copy doubling. We can require all
the finitely many such doublings to be available simultaneously.
When doubling a matched sum, replace **both** occurrences of
each of its terms. The two lists used are disjoint from each
other. Other matches use different pair slots, so they can even
use the same vertices without a physical overlap. All right
pairs are untouched.

With no active copy we are done. With two, match their active
parts as units. With three, if one has $d=2$, match its two
pairs separately with the active parts of the other two copies.
All these cases cost only 36 columns. The remaining cases are
three copies with $d=1$ and a single active copy.

## 3. Counting sums with few disjoint representations

For specified pools of terms, one term per vertex per role, call
a sum rich if it has at least 100 representations with mutually
disjoint vertex sets. Require distinct vertices within each
representation. Otherwise call the sum poor. We use light pairs,
light active parts, and full inactive copies. All three kinds
have bounded label multiplicity. Roles may use the same pool.

A poor pair sum has $O(1)$ representations. A maximal disjoint
family gives a bounded set of vertices meeting every representation.
Fixing such a vertex and its role leaves a bounded choice in the
other role. Likewise there are $O(M)$ ordered triples of terms
for which the full sum and each of the three pair sums are poor.
For each poor full sum fix one vertex and its role using a
maximal family again, then count representations of the remaining
poor pair sum. A rich sum can always be realized off the vertices
of the current construction, as we use fewer than 100 vertices.

## 4. Three active copies with one light pair each

Write $a,b,c$ for their active pairs. Suppose there is no
40-column solution. At any retained triple we may double $b+c$
by Section 2. Thus we cannot express $a$ by at most three signed
pairs on distinct vertices away from those used by the originals
and this doubling. Such an expression would replace the second
occurrence of $a$ with an extra cost of at most two pairs.

For each vertex carrying $a$, choose one such triple and doubling
and record their bounded set of vertices. If a vertex carrying $b$
is outside this set, $a+b$ must be poor. Indeed a fresh
representation of $a+b$ minus $b$ would give the prohibited
expression. Here and below the new representation also avoids
the subtracted vertex. The same applies to all ordered role pairs.
The exceptional pairs cost only $O(X)$ triples by unique completion.

We can therefore assume all three pair sums are poor. A rich
full sum $a+b+c$ immediately replaces one occurrence of each,
so the full sum must be poor as well. For each fixed full sum
there are then only $O(1)$ triples by Section 3. By Section 2
fewer than $M/H^4$ full labels are unusable. This leaves a triple
for which we can double all three pairs together, a contradiction.

## 5. A single active copy

Call the active vertex $x$ and the other vertices $y,z$. Again
suppose 40 columns do not suffice. With $d=1$ the active pair
cannot have a rich sum with the full inactive copy $Y(y)$,
since a fresh representation replaces one occurrence of the
pair and that copy. With $d=2$ we cannot have both $P(x)+Y(y)$
and $Q(x)+Y(z)$ rich, since we could replace the two sums in
turn at no additional cost. Consequently, after permuting the
inactive roles and retaining a constant fraction, we have a
fixed active constituent $D$ with
$$
                             D(x)+Y(y)\ \text{poor}
$$
at every retained triple. Use the corresponding active and
inactive pools throughout.

Likewise $A(x)+Y(y)$ must be poor, since a fresh representation
would replace one entire active part and the inactive copy.
For each $x$ choose one witnessing triple. For all $x'$ outside
its three vertices, $A(x)+D(x')$ is poor. Otherwise use a fresh
representation minus $D(x')$ to replace one occurrence of the
active part. This costs only two extra pairs.

Count ordered pairs of retained triples $(x,y,z),(x',y,z')$
sharing $y$. By Cauchy–Schwarz there are
$\gg X^3/(\ln X)^{24}$ choices. They determine distinct
ordered lists $(x,y,x')$ by unique completion. Dropping $x'$
in the bounded forbidden set for $x$ costs only $O(X^2)$.
All three pair sums in
$$
                          A(x),\quad Y(y),\quad D(x')
$$
are poor. Section 3 shows that only $O(M)$ of these lists
can have poor full sum. Hence we can realize the full sum on
fresh vertices and subtract $D(x')$, replacing $A(x)+Y(y)$
at an extra cost of two pairs. Here $x'$ is in the active
copy and is distinct from $x$, so it misses all three original
vertices. This last contradiction proves the bound.
