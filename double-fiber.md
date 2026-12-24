# An exact split between two fixed neighboring totients

Take $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
Write $\Delta$ for the difference between two centers $n,n'$,
so $\Delta P_i=P_{n+i}-P_{n'+i}$ and similarly for $a,s$.

## 1. Result

We use [the count of middle totients](double-fiber-count.md)
with $\lambda=5/8$. This uses [Pascadi's triple convolution
estimate](https://arxiv.org/pdf/2505.00653#page=37) and assumes
[Theorem 1.2 of the OpenAI preprint on smooth shifted primes](https://github.com/openai/math/blob/main/preprints/Weighted-Dilation-Graphs-Smooth-Shifted-Primes-and-Totient-Fibers-September-24-2026/paper.pdf).
The preprint is an external input whose proof we have not
independently verified.

There is a [second proof with a weaker exponent](partial-smooth.md)
using only Pascadi for the distribution estimates. It gives
$\lambda=1/64$ and error $X^{127/128+o(1)}$ with exact doubling,
a growing midpoint level and odd pairing, independently of the
smooth-predecessor claim.

At every sufficiently large scale $X$ there are $X^{1-o(1)}$
disjoint pairs $n,n'$ in $[2.4X,2.7X]$ with
$$
 \Delta a_{-1}=\Delta a_1=0,\qquad \Delta a_0\ne0 .
$$
One common choice $i\in\{-2,0\}$ and one common level
$m\le D=\lceil\log_2(16X)\rceil$ work throughout. We have
$$
 \begin{aligned}
 v_2(\Delta P_i)&=m-1, & \Delta P_{i+1}&=2\Delta P_i,\\
 |\Delta s_{i+1}|&\le X^{11/16+o(1)},&
 \Delta s_{i+1}&=2\Delta s_i .
 \end{aligned}                                                     \tag{1}
$$
We can take $m\to\infty$. At $\gg X/\ln X$ common depths
$K\in[X,1.05X]$ we can retain $X^{1-o(1)}$ pairs with
$a_{n+i-K}-a_{n'+i-K}$ odd. Each such pair uses **the same two
positions** with coefficients $+1,-1$ at depths $K,K+1$.
Their midpoint levels are $m,m+1$ and the normalized errors
are identical. We can even require one common value for
$\varphi(n-1)$ and one for $\varphi(n+1)$ throughout a list
of $X^{5/8-o(1)}$ pairs, selected before selecting the depths.

More generally, fix $r,b\ge0$ with $r+b<\lambda/2$.
The absolute error bound in (1) can be replaced by $X^{1-r}$
with $m>b\log_2 X$. For example $r=1/4$ and $b=1/20$
give absolute error $\le X^{3/4}$ with normalized error
$\le X^{7/10}/2$. We can demand full order at both depths
as in [the denominator estimate](full-order-errors.md#1-results).

A [model with integer coefficients](double-fiber-limit.md) shows
that the two counts and the recurrences alone give no smaller
power even for the normalized error.

The normalized bound still grows. To see the issue, put
$S=\sum_{j\ge1}\varphi(j)2^{-j}$. If $S$ were rational with
odd denominator part $q$, then $qs_j$ would be integral
eventually since $s_j\equiv 2^{j-1}S\bmod1$. From
$P_j+s_j=2^m(P_{j-m}+s_{j-m})$ we get
$q\Delta s_i\equiv -q\Delta P_i\equiv 2^{m-1}\bmod 2^m$.
Thus every split in (1) would have $|\Delta s_i|/2^m\ge1/(2q)$.
It remains to get normalized errors tending to zero.

The [finite search](experiments/adjacent/double_fiber.md) checked
45,775 pairs with a verified common starting depth. Eleven had
normalized error below $1/\log_2 X$ on at least one side. Exactly
one had normalized errors below $1/2$ on both sides.

## 2. The two possible splits

Here is the counting principle. Suppose we have $X^{1-o(1)}$
centers $n$ with all $a_n$ different and at most
$X^{1-\lambda+o(1)}$ distinct **ordered pairs**
$(a_{n-1},a_{n+1})$. Keep one class of $n$ modulo
$\lceil(\ln X)^3\rceil$ to space the centers. Partition by

* the exact pair $(a_{n-1},a_{n+1})$,
* the two real bins of width $X^{1-r}$ containing
  $s_{n-1},s_{n+1}$ respectively,
* the two residues of $P_{n-2},P_n$ modulo
  $2^B$ with $B=\lfloor b\log_2 X\rfloor$.

There are at most $X^{1-\lambda+2r+2b+o(1)}$ groups,
since every real tail here lies between zero and $2X$.
Within each group the map
$$
          n\longmapsto(P_{n-2},P_n)\bmod 2^D                     \tag{2}
$$
is injective. In fact
$$
                   P_n-4P_{n-2}=2a_{n-1}+a_n
$$
recovers $a_n$ modulo $2^D$, hence exactly by its size.
So any two different centers split in at least one coordinate
$i=-2,0$, at a level $B<m\le D$. At that coordinate the
next half-totients are equal, so the two recurrences double
the differences exactly. The real bins give the claimed bound.

For the optional order condition, at both endpoints
$e=n+i,n+i+1$ require the following for its partner $f$,
interchanging $e,f$ if necessary to have $e<f$. With $g=f-e$
and $Q$ the reduced denominator of $(P_f-2^gP_e)/(2^g-1)$,
require $Q>2^{(1/2-1/\ln X)g}$ and $\operatorname{ord}_Q(2)=g$.
The denominator is identical at the two depths.
Indeed, writing $U(e,f)=(P_f-2^gP_e)/(2^g-1)$, equality of the
incoming half-totients gives
$U(e+1,f+1)=2U(e,f)-a_{e+1}$ and $Q$ is odd.
For fixed $n$ and $i$, the partners in a group failing the
test use only $O((\ln X)^2)$ different labels
$P_{n'+i}\bmod2^D$. Indeed apply the
[fixed endpoint bound](full-order-errors.md#2-a-fixed-endpoint-on-either-side)
with $\delta=1/\ln X$ on each side, in $O((\ln X)^2)$
distance intervals of ratio $1+\delta$. The spacing exceeds
$16\delta^{-1}\log_2 X$ for large $X$.

Within each group take a maximal disjoint matching using
either coordinate that splits and passes both tests. Fix
one unmatched center if there is one. At each coordinate
every other unmatched center either has its label or belongs
to the exceptional list just bounded. By (2) at most
$O((\ln X)^4)$ centers remain unmatched per group. The
total loss is negligible since $2r+2b<\lambda$.
Keep a most frequent coordinate and level at a further cost
$O(\ln X)$. All endpoints and their successors from different
pairs are distinct by spacing. If two common totient values
are wanted across the entire list, pigeonhole on the pair
of values now.

For each matched pair the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
supplies $\gg X/\ln X$ depths giving odd pairing, by taking
the first current position prime $3\bmod4$ and the other
with even half-totient. The positions are legal at both
depths and the columns reduce to the corresponding prefix
labels since $D+1<K$. Counting incidences gives the stated
common depths with a loss of at most a factor $O(\ln X)$
in the number of pairs. Finally take $r$ tending to
$\lambda/2$ and $b$ tending to zero sufficiently slowly
from above to get (1) with $m\to\infty$.

## 3. Many levels per anchor

For any fixed positive $r,b,c,d$ with
$$
                      r+b+c+d<\lambda/2 ,
$$
there is also one common $i$ and a set of $X^{1-o(1)}$ anchors
$n$ each admitting $\ge c\log_2 X$ levels $b\log_2 X<m\le D$,
each with at least $X^d$ partners. Partners may be shared.
Each comparison has the equalities and order conditions above
and $|\Delta s_{i+1}|\le X^{1-r}$. This holds with odd pairing
at $\gg X/\ln X$ depths, with the anchors selected per depth.
For instance take $r=1/4$ and $b=c=d=1/50$.

Use the groups from Section 2. In each group and at each
coordinate read the distinct full labels from their low bits
up. Choose $c'>c$ with $r+b+c'+d<\lambda/2$. Call a level
rich along a path if at least $T=\lceil4X^d\rceil$ distinct
labels lie on the other branch. The
[binary tree count](many-splits.md#2-counting-levels-with-many-choices)
bounds the number of labels with at most $c'\log_2 X$ rich
levels by $2T(D+1)X^{c'}$. Thus by (2) the total number
of centers with too few rich levels on both coordinates
is at most
$$
                  X^{1-\lambda+2(r+b+c'+d)+o(1)}.
$$
All the rich levels are above $B$. At each such level for
a fixed anchor delete the $O((\ln X)^2)$ failing labels
from Section 2. Fix $\lceil 2X^d\rceil$ surviving partners
with different labels. Keep the coordinate that supports
more anchors.

For a fixed anchor there are $\gg X/\ln X$ depths where
its current position is prime $3\bmod4$. For each fixed
partner only $o(X/\ln X)$ of these depths have odd
half-totient at the partner, uniformly by the same sieve.
By averaging, at all but $o(X/\ln X)$ of these depths the
fraction of rich levels losing half their partners is $o(1)$.
This leaves at least $c\log_2 X$ levels. Counting incidences
once more proves the claim.
