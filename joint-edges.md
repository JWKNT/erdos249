# Consecutive large prime factors break the three-quarter exponent

The [weighted counting refinement](popular-edges.md) improves both exponents below.

Fix $2.1<\alpha<\beta<3$, and take $X\le K\le1.05X$.
Use the [column notation](four-count.md) and a power of two
$X\le M\le 2^K$. At endpoints $\alpha X<j<\beta X$ put
$$
                  A_j=W_K(j-K)\pmod M.
$$
Form $A$ from the labels in this interval after **any** $o(X)$
deletions. In particular we can keep only positions of even
current entry. Then, uniformly in the depth and modulus,
$$
                  |A-A|\ \ge\ X^{40/53-o(1)}.                \tag{1}
$$
This exponent is $0.75471698\ldots$. There is also a dichotomy
useful for growth questions. For $H=|A|$ one has
$$
  |A-A|\ \ge\ \frac{X^{14-o(1)}}{H^{26}},\qquad
  |A+A|\ \ge\ \frac{X^{20-o(1)}}{H^{38}}.                     \tag{2}
$$
Thus a set of size $X^{1/2+o(1)}$ forces both two-term projections
to have size $X^{1-o(1)}$ or greater. Repeated positions in a sum
can be removed at cost $H$, and zero can be removed freely in the
difference count at cost one.

The arithmetic input is the
[ordinary joint Dickman law, Theorem 1.1](https://github.com/openai/math/blob/main/preprints/The-joint-Dickman-law-for-consecutive-integers-September-24-2026/paper.pdf).
See also the [statement of the Lean result](https://github.com/openai/math/blob/main/lean/docs/012.md).
We use natural density to subtract counts on proportional intervals. The deduction below
uses that theorem as a black box.

## 1. A dense graph at every scale

There are $N=X^{1-o(1)}$ different integers $j$ in the endpoint
interval at which all four labels $A_{j-2},A_{j-1},A_j,A_{j+1}$
are retained, with the following properties.

1. Each of $a_{j-1},a_j,a_{j+1}$ is separately injective on
   the sample, where $a_i=\varphi(i)/2$.
2. For the representatives in $[0,M)$, put
   $u=A_{j-1}$, $v=A_j$, $w=A_{j+1}$. There are fixed real
   constants $r,s,t$ with $rs\ne0$ such that
   $$
                        w=rv+su+t                            \tag{3}
   $$
   on the whole sample. The differences $v-2u$ are all
   different even modulo $M$.

In fact fix a small constant $\epsilon>0$. The joint Dickman law
and inclusion-exclusion give $\gg_\epsilon X$ integers $j$ in
the interval with $P^+(j),P^+(j+1)>j^{1-\epsilon}$, using
$(j+1)^{1-\epsilon}$ for the second threshold. The limiting
density is $(1-\rho(1/(1-\epsilon)))^2>0$, where $\rho$
is the Dickman function. The fixed interval follows by subtracting
the two initial-segment asymptotics. Thus
$$
      j=mp,\qquad j+1=m'p',\qquad m,m'\ll X^\epsilon
$$
for primes $p,p'$ coprime to the respective multipliers.
We can discard all points touched by the deletions or the
ends of the interval.

For completeness, all but $o(X)$ integers $i\le 4X$ have
$\Omega(i)=O(\ln\ln X)$ and $\Omega(q-1)=O(\ln\ln X)$ for
every prime divisor $q$ of $i$. Here $\Omega$ counts prime
factors with multiplicity. Indeed for $T=20\ln\ln X$ the
number of exceptions to either bound is at most
$$
  O\left(X (3/2)^{-T}\sum_{h\le4X}(3/2)^{\Omega(h)}/h\right)
  \ll X(3/2)^{-T}(\ln X)^{3/2}=o(X).
$$
For the second bound count multiples of each $q$ and replace
$q$ by $h=q-1$. On the remaining set every totient value has
multiplicity $X^{o(1)}$ by the
[ordered factorization argument](experiments/support/counts.md#2-finding-the-primes):
$\Omega(\varphi(i))=O((\ln\ln X)^2)$ and the ordered factors
$i/\operatorname{rad}(i)$ and $q-1$ for successive prime
divisors of $i$ determine $i$. The number of slots is
$O(\ln\ln X)$. This bound survives reduction of $a_i$ modulo
$M$ by size. Apply it simultaneously at the three indices and
discard exceptions.

Fix $m,m'$ by pigeonholing the remaining sample. Then $a_j$
is a positive affine function of $j$ with slope
$\varphi(m)/(2m)$, and $a_{j+1}$ likewise with slope
$\varphi(m')/(2m')$. Since
$$
       v-2u\equiv a_j,\qquad w-2v\equiv a_{j+1}\pmod M,
$$
each congruence lifts to an integer equality after fixing
one of boundedly many multiples of $M$. Pigeonhole these
multiples too. We obtain (3) with $r=2+\lambda$, $s=-2\lambda$
and $\lambda=(\varphi(m')/m')/(\varphi(m)/m)>0$.
Greedily remove clashes in any of the three residues.
This leaves $\gg_\epsilon X^{1-2\epsilon-o(1)}$ points.
Letting $\epsilon$ decrease arbitrarily slowly proves the claim.
There is **no bound on the heights** of $r,s$ required below.

## 2. Three small projections force a large ordinary difference set

Write $D_\pm=|A\pm A|$. Suppose the $u,v,w$ in (3) each
range over at most $H$ different labels. Set $\delta=N/H^2$,
which is at most one since the pairs $(u,v)$ are distinct.
We prove
$$
              D_-\gg N\delta^{13},\qquad
              D_+\gg N\delta^{19}.                            \tag{4}
$$

Join $u$ to $v$ in a bipartite graph. Delete left vertices of
degree below $\delta H/2$, retaining at least $N/2$ edges.
There is a subset $C$ of the remaining left vertices with
$$
             |C|\gg\delta H,\qquad |C-C|\ll H\delta^{-5}.     \tag{5}
$$
Here the difference estimate holds even in the integers.
To see it, call a pair of left vertices bad if it has fewer
than $\eta\delta^2H$ common neighbors, with a small absolute
$\eta>0$. Summed over the right vertices, the number of
ordered bad pairs within their neighborhoods is at most
$\eta\delta^2H^3$. The sum of squared neighborhood sizes
over the right vertices of degree $\ge\delta H/4$ is at least
$\delta^2H^3/16$ by Cauchy–Schwarz. Thus some such
neighborhood $T$ has at most $16\eta |T|^2$ bad pairs. Take
$C$ to be its vertices with at most $|T|/4$ bad partners in
$T$. For $\eta=1/512$ this retains at least half.

Every pair $u,u'\in C$ now has $\gg\delta^5 H^3$ walks
$u,v_1,z,v_2,u'$ of length four, since $\ge |T|/2$ vertices
$z$ are good partners of both. The four successive edge
labels $w$ given by (3) have alternating sum $s(u-u')$.
Given the first vertex the four labels determine the walk
since $r,s$ are nonzero. Fix one pair per distinct difference.
There are at most $H^4$ label sequences in total, proving (5).

Reduce $C$ modulo $M$, and set $d=|C-C|/|C|\ll\delta^{-6}$.
Use the [minimal growth lemma](experiments/support/counts.md#1-a-graph-estimate)
to choose a nonempty $Z\subset -C$ with
$|Z+C+C|\le d^2|Z|$. Every edge out of $C$ gives a different
$x=v-2u$. For each such $x$ and each $z\in Z$ use
$$
                    (v+z,\,u+u+z).
$$
Their difference recovers $x$, hence the edge, hence $z$.
The coordinates lie in $A-A$ and $C+C+Z$. Consequently
$$
             |C|\delta H/2\le D_-d^2.
$$
This gives the first estimate in (4).
For sums take $Z=C$. The
[iterated sumset bound](six.md#2-an-upper-bound-for-translates-by-kt)
gives $|C+C+C|\le d^3|C|$ since $|C-C|=d|C|$. The same
encoding therefore gives $|C|\delta H/2\le D_+d^3$. This proves
both parts of (4).
Taking $H=|A|$ gives (2).

## 3. Forcing small projections if ordinary differences are scarce

We need an upper bound for the number of labels used by most
of the sample. At each of the three indices for $u,v,w$, order
the labels by decreasing frequency. The $j$-th frequency
is at most $D_-^2/j^2$. Indeed take the first $j$ labels and
apply the minimal growth lemma to find a nonempty subset $Z$
of them with
$$
                |Z-A-A|\le(D_-/j)^2|Z|.
$$
The current label minus twice its predecessor gives an injective
map of all the sample positions at this index, including those
whose label belongs to $Z$. This proves the frequency bound,
as in the [two-position argument](experiments/support/counts.md#1-a-graph-estimate).

Thus, retaining only the most frequent
$H=\lceil 10D_-^2/N\rceil$ labels at each index loses at most
$3D_-^2/H\le 3N/10$ edges. Apply (4) to what remains. Since
$D_-\gg\sqrt N$ already by summing the frequency bound or by
$N\le |A|^2$ and $|A|\le D_-$, we have $H\ll D_-^2/N$ and obtain
$$
              D_-\gg N(N^3/D_-^4)^{13},
              \qquad D_-^{53}\gg N^{40}.
$$
This is (1).

The estimate concerns aggregate differences. It does not show
that $|A|$ itself exceeds $X^{1/2+c}$. If it does not, (2)
forces both aggregate projections to be much larger than (1).
None of these estimates alone is a superlinear count.

## 4. Sums and the odd pairing

The same method also gives
$$
                       D_+\ge X^{39/58-o(1)} .               \tag{6}
$$
Indeed at each of the three indices let $T$ denote the first
$j$ labels in frequency order. If the $j$th frequency is $d_j$
then $jd_j\le |T-A-A|$ by the same injectivity. As in
[the argument for sums](consecutive-growth.md#4-pair-sums-and-differences),
there is a nonempty $E\subseteq T$ with
$|E+A+A|\le(D_+/j)^2|E|$. The triangle inequality gives
$$
           jd_j\le |T+E|\,|E+A+A|/|E|\le D_+^3/j^2.
$$
Consequently the top $H=\lceil 4(D_+^3/N)^{1/2}\rceil$ labels
at each index suffice to retain a positive fraction of the
edges by summing $D_+^3/j^3$ in the tail. Apply the second
bound of (4) with these lists. Since $D_+\ge |A|\ge\sqrt N$,
we get $D_+\gg N(N^2/D_+^3)^{19}$, as claimed.

For the original two-position problem with odd pairing, take
$\alpha=2.4$, $\beta=2.7$ and $M$ the least power of two
at least $X$. With no deletions these labels are independent
of $K\in[X,1.05X]$ at the corresponding endpoints. Use one
distinct-position representation for each nonzero difference.
For sums we can retain a positive fraction of all outputs on
distinct positions by the fixed-translate observation in the
[consecutive argument](consecutive-growth.md#4-pair-sums-and-differences).
The [parity transfer](consecutive-growth.md#5-current-parity-on-the-original-columns)
then gives $\gg X/\ln X$ depths in **every** such interval,
for each sign separately, with at least $X^{40/53-o(1)}$
differences or $X^{39/58-o(1)}$ sums. One position is a positive
prime $3\bmod4$ and the other has even current entry. These
counts persist at all dyadic moduli from $K$ through $2^K$.
