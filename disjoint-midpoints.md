# Disjoint two-position midpoints below the square-root error

Let $a_i=\varphi(i)/2$ for $i\ge3$ and put
$$
 s_i=\sum_{v\ge1}2^{-v}a_{i+v},\quad
 P_i=\sum_{j=3}^i2^{i-j}a_j,\quad A_m(i)=P_i\bmod 2^m .
$$
Given two different endpoints, let $g$ be their distance and $Q$
the reduced denominator of $(P_j-2^gP_i)/(2^g-1)$ in increasing
order $i<j$.

**Theorem.** For every sufficiently large integer $Z$, some
$Y=\lfloor53Z/j\rfloor$ with $1\le j\le53$ has the following
property. Fix $1/15<\gamma<1$. In **every** interval of
$h\ge Y^\gamma$ consecutive depths inside $[Y,1.05Y]$, at
$\gg_\gamma h$ depths $K$ there are $\gg_\gamma\log Y$ different
levels
$$
       \frac{\log_2 Y}{50\,000\,000}<m\le D=\lceil\log_2 Y\rceil.
$$
At each of these levels there are at least $Y/(\ln Y)^{933}$
pairs $i,j\in J=[2.4Y,2.7Y]\cap\mathbb Z$ such that
$$
 \begin{aligned}
  & A_m(i)-A_m(j)\equiv2^{m-1}\pmod{2^m},\qquad
      |s_i-s_j|\le Y^{1/2-1/4\,000\,000},\\
  & g\ge Y^{10^{-8}},\quad Q>2^{(1/2-Y^{-5\cdot10^{-9}})g},
         \qquad \operatorname{ord}_Q(2)=g,\\
  & i-K\text{ is prime }3\bmod4,\qquad a_{j-K}\text{ is even}.
 \end{aligned}                                                  \tag{1}
$$
At each such $K$ **no endpoint is reused**, even across the
different levels. In particular the positions $i-K,j-K$ lie in
$[K+3,2K+2]$. Their weighted columns
$W_K(u)=\sum_{v=1}^K2^{K-v}a_{u+v}$ reduce to the indicated
labels, and coefficients $+1,-1$ have odd current pairing.

The [earlier full-order estimate](full-order-errors.md) counted
many partners of individual endpoints. Here both endpoints are
drawn from one fixed slot relative to a family of consecutive
integers with affinely related half-totients. This permits us to
control how often partners are used. The normalized upper bound
$Y^{1/2-1/4\,000\,000-1/50\,000\,000}$ still grows. For the
[irrationality test](pair-split.md#2-when-the-equality-persists)
it would suffice for the normalized error on one pair to tend
to zero along unbounded scales.

## 1. Choosing the centers

Use the [affine entropy estimate](affine-entropy.md) with
$\theta=1/2+1/3\,300\,000$. Write $L=\ln Y$, $B=\ln L$.
We take $P\gg Y/L^{930}$ centers $n$ from a single pair of
forms. On any subset the labels $A_D$ at the three positions
$n-1,n,n+1$ determine the bound
$$
               \#\{\text{centers in subset}\}\ll N^{1/\theta}    \tag{2}
$$
where $N$ is the number of distinct labels over all three positions.

We also arrange the following bound in **each** slot
$\mathcal F=\{n+a\}$ with $a=-1,0,1$ fixed, using the whole sample.
$$
   \sum_{i\ne i'\in\mathcal F}G(i-i')\ll P^2,\qquad
   G(d)=\prod_{\substack{p\mid d\\p>2}}(1-2/p)^{-1}.             \tag{3}
$$
Here and below products indexed by $p$ are over primes.

For details let $x$ be the parameter of the
[quantitative 54-form sieve](experiments/adjacent/tuple.md#2-quantitative-prime-count),
$B_0=\ln\ln x$ and $z=B_0/\ln B_0$. Use $W=\prod_{p\le z}p$
in that argument. For each allowed class of $t\bmod W$ the
same proof gives $\gg x/(\ln x)^{924}$ two-hit choices, uniformly.
Indeed in [Maynard's estimates (Sections 4–6)](https://arxiv.org/pdf/1311.4600#page=5)
one can use $D_0=z$ here. The omitted-prime errors relative
to the main terms are $O(1/z)$ up to factors polynomial in
$\ln z$, the elementary one-dimensional sieve error has
$\ln z=o(\ln x)$, and $W=(\ln x)^{o(1)}$ leaves all the needed
room in the modulus bounds and the lower bound
$S_2-S_1\gg x(\ln x)^{53}$. The discrepancy estimates use
maxima over reduced classes. The fourth moment upper bound is
independent of the choice of class, so the exponent $17\cdot54+6$
still suffices.

Take an equal number in each allowed class before selecting the
most frequent pair, which retains at least a fixed fraction.
The centers have the form $n=\lambda t+u$ with fixed integer
$\lambda>0$. The finitely many prime factors of $\lambda$ cost
a constant. The [second moment calculation](many-splits.md#3-an-average-for-the-two-prime-sieve)
now applies to $t-t'$. For $p\le z$ use the independent uniform
allowed classes before selecting the pair, giving mean-square
Euler factors $1+O(p^{-2})$ for $p>108$. The entire product
for $z<p\le B_0$ is bounded by Mertens' theorem since
$\ln B_0/\ln z\to1$. Above $B_0$ the moment of order
$2\lceil B_0\rceil$ over nonzero differences of size $O(x)$
is $O(1)$ on average, by expanding over divisors. Indeed
$\sum_{p>B_0}((1-2/p)^{-2\lceil B_0\rceil}-1)/p\ll1$.
Hölder costs only $O((x/P)^{1/\lceil B_0\rceil})=O(1)$ for
the second moment. Combining the two second moments proves (3).

## 2. Counting unmatched labels

Use
$$
 \alpha=1/4\,000\,000,\quad \beta=1/50\,000\,000,\quad
 \tau=10^{-8},\quad b=\lfloor\beta\log_2Y\rfloor,\quad
 R=\lceil Y^\tau\rceil,\quad \delta=Y^{-\tau/2}.
$$
Call two endpoints compatible if their gap, denominator and
order satisfy the second line of (1). For any fixed endpoint,
the incompatible partners use at most $O(R)$ different labels $A_D$.

To check this, count distances below $R$ trivially. On each side
partition the other distances into intervals $[r,(1+\delta)r)$
starting at $R$. Within each interval partition partners further
by their positions modulo $M=\lceil 32\log_2 Y\rceil$.
The [five-label argument](full-order-errors.md#2-a-fixed-endpoint-on-either-side)
applies separately to each part. Its small-denominator comparison
needs $(1-2\delta)(1+\delta)r\le r-16\log_2 Y$, which follows
from $\delta R\gg\ln Y$ with room to spare. For the order test
the distances have ratio below $6/5$ and their halves are
separated by at least $M/2$, more than enough for the determinant
and final line estimate there. Thus apart from the short gaps
there are $O(\delta^{-1}L^2)=o(R)$ labels. The bound concerns
distinct labels and allows any multiplicity.

Work separately within each slot. Partition the endpoints by
$A_b$ and by the bin $\lfloor s_i/Y^{1/2-\alpha}\rfloor$.
There are $O(Y^{1/2+\alpha+\beta})$ groups as $0<s_i<2Y$.
In each group form a tree of the labels $A_D$ by reading bits
from low to high, starting immediately after bit $b$. Each leaf
retains **all** endpoints of its label. At every node choose any
maximal matching of compatible pairs across its two children,
using the full list at the node regardless of other levels.
Each of its edges has exact midpoint at the bit for that node.
At a fixed level these matchings are disjoint.

Suppose that both children of a node have unmatched endpoints.
By maximality every unmatched endpoint of one child is incompatible
with every unmatched endpoint of the other. Fix one such endpoint
in each child. The preceding label bound shows that **all**
unmatched endpoints at the node use just $O(R)$ distinct full
labels. If just one child has unmatched endpoints, the child is
determined.

Call an endpoint infrequent if matched at no more than
$w=\lfloor 5\cdot10^{-10}D\rfloor$ levels. In one group the
infrequent endpoints use at most
$$
       O\left((D+1)R\sum_{j=0}^{w}\binom Dj 2^j\right)           \tag{4}
$$
full labels. To encode such a label choose an infrequent endpoint
there, record its matched levels and its child bit at those levels.
At an unmatched step follow the unique unmatched child if one
exists. If there are two, stop and record the rank of the label
among the $O(R)$ possibilities at that node. The level of stopping
or reaching a leaf can also be recorded. This recovers the label
even if different endpoints there have different matching histories.

For $t=5\cdot10^{-10}$, the sum in (4) is at most
$2^{D(H_2(t)+t)}$ where $H_2$ is binary entropy in bits.
Since $H_2(t)+t\le t\log_2(2\mathrm e/t)<1.7\cdot10^{-8}$,
the number of labels used by infrequent endpoints across all
three slots is at most
$$
         Y^{1/2+\alpha+\beta+\tau+1.7\cdot10^{-8}+o(1)}
                     =o(Y^\theta/L^{1000}).
$$
By (2) only $o(P)$ centers can be infrequent in all three slots.
In some fixed slot at least $P/4$ endpoints are matched at more
than $w$ levels. Their total number of matched incidences is
$\gg PD$. Each level has at most $P$ incidences. Consequently
$\gg D$ levels each have a matching of $\gg P$ pairs within
this **same** slot.

## 3. Odd pairing and disjointness across levels

Fix an interval of $h$ depths as in the statement and one of
the retained matchings. Orient each edge arbitrarily before
choosing the depth. Mark an edge $(i,j)$ if $i-K$ is prime
$3\bmod4$. By [Koukoulopoulos, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3)
with $x=3Y$, $Q=4$ and the distinct starting points
$i-\max K-1$, all but $O_\gamma(Y/L^{940})$ first endpoints
have $\gg_\gamma h/L$ marks. Thus the total number of marks
is $\gg_\gamma hP/L$.

Discard marks where $a_{j-K}$ is odd. If $j-K$ is a prime or
twice a prime, the [simultaneous sieve](prime-pair-candidates.md#2-uniform-control-in-the-depth-block)
with two positions costs $O_\gamma(hPB^8/L^2)$ marks. The
remaining odd possibilities are higher prime powers or twice
such powers, by the [parity classification](seven.md#1-prime-endpoints-with-even-current-entries).
They cost $O(h\sqrt Y L)$ since the second endpoints in a
matching are distinct. Both costs are $o(hP/L)$.

Let $Z_m(K)$ count the surviving edges at this level. The
[two-prime sieve on the depth interval](many-splits.md#4-one-marked-endpoint-for-the-whole-list)
bounds simultaneous marks of distinct first endpoints by
$O_\gamma(hG(i-i')/L^2)$. Therefore by (3),
$$
   \sum_K Z_m(K)\gg_\gamma hP/L,\qquad
   \sum_K Z_m(K)^2\ll_\gamma hP+hP^2/L^2\ll_\gamma hP^2/L^2.
$$
Cauchy–Schwarz gives $\gg_\gamma h$ depths with
$Z_m(K)\gg_\gamma P/L$. Sum these incidences over the
$\gg D$ levels, then use the trivial upper bound $D$ levels
per depth. At $\gg_\gamma h$ depths there are $\gg_\gamma D$
levels with at least $c_\gamma P/L$ surviving edges each,
for a common constant $c_\gamma>0$.

Finally take $\lfloor c_\gamma P/(4DL)\rfloor$ pairs at each
of these levels successively. Each previously selected pair
precludes at most two edges of any new matching, so the choices
are possible. Since $P\gg Y/L^{930}$ this leaves at least
$Y/L^{933}$ pairs per level for large $Y$. This proves (1).
