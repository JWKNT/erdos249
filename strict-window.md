# Strict returns within an arbitrarily slowly growing precision window

Write
$$
  a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i,\quad
  s_i=\sum_{j\ge1}2^{-j}a_{i+j},\quad S=\sum_{i\ge1}2^{-i}\varphi(i).
$$
Here $i\ge3$ for $a_i,P_i$. For a signed vector on centers
$i\in[2.4X-1,2.7X]$ use
$$
    (P,T,W,A)(y)=\sum_i y_i(P_{i-1},s_{i-1},2a_i+a_{i+1},a_i).
$$
An entering split at level $m=1+v_2(P(y))$ has signed normalized
error $T(y)/2^m$. Visibility at depth $K$ requires $m\le K$.

## 1. A test with at most 28 signs

Let $X$ run over large integers and $H=H(X)$ be **any** positive
integer function tending to infinity, with $H\le X^{1/256}$.
For a sufficiently large absolute integer $C_*$ put
$$
 n=\lceil\log_2 X\rceil,\qquad r=n+\lfloor\log_2 H\rfloor-C_*,
 \qquad D=n+H+12 .
$$
The following finite test succeeds at unbounded $X$ if and
only if $S$ is irrational. Use at most **28 distinct centers**
with unit signs of total mass zero and ask for
$$
 \boxed{\quad W(y)=0,\quad A(y)\ne0,\qquad
                2^r\mid P(y),\qquad 2^D\nmid P(y).\quad}       \tag{1}
$$
Testing a vector requires only the $D$ preceding half-totients
per center and the two entries $a_i,a_{i+1}$.
One can take $H$ tending to infinity arbitrarily slowly.
No growth regularity is required. The six-sign result uses
[fewer terms](six-strict.md) with a much longer visibility test.

The three consecutive levels are
$$
              m,\quad 1+v_2(A(y)),\quad m+2,\qquad r<m\le D .
$$
Indeed $0<|A(y)|\le 56X$ and the labels are
$P(y),2P(y)+A(y),4P(y)$. Thus the middle level is lower
by at least $\log_2 H-O(1)$. The real errors are
$T(y),2T(y)-A(y),4T(y)$, so the two signed normalized endpoint
errors are identical and $O(1/H)$.

For each success the [translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ depths $K\in[X,1.03X]$ with **exactly one**
odd current half-totient at the positions $i-1-K$.
They stay legal at $K,K+1,K+2$ with the same signs. All three
levels are below the corresponding depth, so truncation leaves
the indicated midpoint residues unchanged.

If $S$ is rational with odd denominator part $q$, then
$q(P(y)+T(y))$ is divisible by $2^D$ for large $X$ since
$$
             P_{i-1}+s_{i-1}=2^{i-2}(S-3/4).                 \tag{2}
$$
Consequently a successful vector must have $|T(y)|/2^m\ge1/(2q)$,
which precludes unbounded successes.

The main step in the other direction gives a local conclusion.
If (1) fails at any sufficiently large $X,H$, a **single rational
number** approximates $S$ with denominator dividing
$2^{\lfloor 2.42X\rfloor}(2^g-1)$ for some $1\le g\le H/4$
and error $\le 2^{-2.43X}$. Thus a failure at all large scales
would give rationality. We do not yet rule out this alternative
for the totient series.

## 2. The effect of no visible return

For $j=r,D$ put $x_i(j)=(W_i,P_{i-1}\bmod 2^j)$, where
$W_i=2a_i+a_{i+1}$. Extend by addition to signed combinations.
Call these the low and high keys. Write $M=2^r$.
By [the six-sign theorem](six-strict.md#1-statement) reserve
a balanced ternary vector $z$ of at most six signs with
$W(z)=0$, $A(z)\ne0$ and $M\mid P(z)$. Indeed we can use
$b=1+1/256$, $t=0$ there, since $H\le X^{1/256}$.

Assume from now on that (1) fails. Then $2^D\mid P(z)$.
Moreover **every** balanced ternary relation on at most 22
other sites with zero low key must have zero high key.
Otherwise use the relation directly if its $A$ is nonzero,
or append $z$ if its $A$ vanishes. In either case we obtain (1).

## 3. A positive density of short corrections

Use centers $i=2p$ with $1.25X\le p\le1.3X$, excluding $i$ if
either $i$ or $i+1$ was reserved. We first work with the formal
combination $2[i]-[i+1]$, where $[u]$ denotes a unit sign on a
center. At either precision its key is
$$
          2x_i(j)-x_{i+1}(j)
            =(4a_i-a_{i+2},-a_i)
            =(4a_p-2a_{p+1},-a_p),                             \tag{3}
$$
with the second component reduced modulo $2^j$. We used
$\varphi(2p)=\varphi(p)$ and $\varphi(2p+2)=2\varphi(p+1)$.
Since $M>20X$ eventually, the low key of a sum of three
such expressions recovers the integer sums of both neighboring
totients. Its high second component has an integer representative
of absolute value at most $6X$.

We claim there is a collection $\mathcal C$ of corrections on at most ten distinct sites each with the following
properties.

* All have the same number of signs of each kind, and each site
  is used with only one sign across the collection.
* There are $\gg X^2$ different low keys.
* All high second components have the form $B_0+e\bmod 2^D$
  with a common $B_0$ and $|e|\le 6X$.

To prove this take a sufficiently large fixed number of disjoint
prime families of one type as in [the triple estimate](chen-triples.md).
Each has size $\gg X/(\ln X)^2$ after exclusions and they are
disjoint because the part of $p+1$ supported on primes through
$X^{.09}$ is exactly the chosen multiplier.

Whenever two sums of one, two or three starts, one per family
in the same list of families, have equal low key, they agree
at high precision by Section 2 after cancelling common terms.
We use this to replace one copy of each repeated start in (3).

If in three families at least half the starts have a second
start with the same low key in their own family, use these
starts. Replace their second copies individually. All triples
from these subsets are available, giving $\gg X^2$ different
low keys by (1) of the triple estimate. This uses six positive
sites and three negative sites, all different by disjointness
and parity.

Otherwise drop at most two families and in each remaining family
keep only starts with unique low key in that family.
For each pair of families color the edge red if at least a
tenth of cross pairs have a different cross pair with the
same low sum. Color the other edges blue. The alternative
pair must differ in both sites, by uniqueness. With enough
families there are either two vertex-disjoint red edges or
a blue triangle. Indeed in the absence of two disjoint red
edges, deleting the ends of any red edge leaves only blue.

* For two red edges use four families in order, pairing the
  first two and the last two. Fix a start $b$ in the fourth
  family with at least a tenth of the third family giving
  replaceable pairs with it. Take replaceable pairs in the
  first two and any such start in the third. Add $[b]$ to the
  three formal combinations. Replace one copy of each of the
  first two starts together by their alternative pair. Replace
  one copy of the third start together with $[b]$ by the other
  alternative pair. This gives seven different positive sites
  and three different negative sites, and translates all keys
  by $x_b(j)$ at each precision. In particular $B_0=P_{b-1}$
  is allowed.
* For a blue triangle at least seven tenths of the triples
  have no replaceable pair by the union bound. Except for
  $O(X M)$ triples, a different triple in the three families
  has the same low sum, by counting the possible keys of
  triples with no alternative. Any alternative is disjoint
  from the original triple since a shared start would give
  a replaceable pair. Use this alternative for one copy of
  each of the three starts. This again gives six different
  positive sites and three negative ones.

In both cases $\gg X^3/(\ln X)^6$ triples remain because
$XM\ll X^{2+1/256}$. Use the triple estimate again and retain
one correction per low key. All starts are even and successors
odd. This proves the claim with signs fixed by parity.

## 4. A short repetition at every starting point

Take **any** integer $b$ in $[2.41X,2.44X]$ and consider the
extra centers $i=b+u$ with $0\le u<\lfloor H/4\rfloor$, excluding
the reserved sites. There are at least $H/5$ choices for large
$H$, disjoint from the corrections. Form all sums of one such
center with one correction. There are $\gg H X^2$ choices and
only $O(XM)$ low keys. All constants are independent of $C_*$.
Since $M\le 2^{1-C_*}XH$, a sufficiently large fixed $C_*$
forces a collision.

It involves two different extra centers, say $b+u,b+v$ with
$u<v$, since the correction keys are distinct. The difference
is balanced and ternary by Section 3 and uses at most 22 sites,
so Section 2 forces a high collision too. Subtracting the common
translate $B_0$ gives
$$
      \operatorname{dist}(P_{b+v-1}-P_{b+u-1},2^D\mathbb Z)\le 12X.
$$
Put $\alpha_b=2^{b-2-D}(S-3/4)$. By (2) and $s_i\le 2X$
at the indices used, this implies
$$
       \|j_b\alpha_b\|_{\mathbb R/\mathbb Z}
            \le 16X/2^D < 2^{-H},\qquad
        j_b=2^v-2^u< 2^{H/4}.                                  \tag{4}
$$
Here the representation by two powers gives an odd part
$2^{v-u}-1$ of small order.

## 5. Propagation

Let $p_b$ be the nearest integer in (4). Since
$\alpha_{b+1}=2\alpha_b$,
$$
      |2p_bj_{b+1}-p_{b+1}j_b|\le 3\cdot 2^{-3H/4}<1 .
$$
Thus the rational number
$$
                R_X=\frac34+\frac{p_b}{j_b\,2^{b-2-D}}
$$
is independent of $b$.
Using the first $b$ shows its denominator divides
$2^{\lfloor2.42X\rfloor}(2^g-1)$ for some $g\le H/4$.
Using the last $b$ bounds the error by $2^{-2.43X}$
since $D=o(X)$. If all large scales failed, $R_X$ and
$R_{X+1}$ would have a common denominator of size at most
$2^{2.42X+o(X)}$ and difference at most $2^{1-2.43X}$.
They would therefore agree exactly. Their common value would
be $S$, proving the claimed converse.

## 6. A version with no unspecified threshold in the test

For a given integer $h=h(X)\to\infty$ with $h\le X^{1/256}$,
one may simply require
$$
     n+\lfloor(\log_2 h)/2\rfloor < m \le n+h+12
$$
instead, with all other conditions unchanged. Indeed use $H=h$.
For sufficiently large $h$ this widens the interval in (1),
while the rational lower bound still precludes success on
unbounded scales. Thus the test need not know $C_*$.
