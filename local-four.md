# Density in short intervals and prescribed low digits

Write $L=\ln K$, $B=\ln L$, $J=\ln B$ and use the labels, parity convention
and modulus $K\le M\le2^K$ of [Four signed columns](four-count.md).
Work with no exclusions. Fix
$$
 7/12<\rho<1,\qquad K^\rho\le H\le K/100,\qquad
 2\le D\le L^C
$$
for any fixed $C>0$, with $D$ dyadic. Fix any $c_1>0$ and set
$$
             P=L\exp(-c_1\sqrt J\ln J).
$$
The constants below may depend on $\rho,C,c_1$.

Take any integer $y\bmod M$, any low digits $b\bmod D$, and
any $R$ distinct labels $o$ of odd positions satisfying
$$
    o\equiv b\pmod2,\qquad
    y-o\equiv s_o\pmod M,\qquad 1.08K\le s_o\le1.42K.        \tag{1}
$$
For example the positive odd term can be required to occur at
a prime $3\bmod4$ by using only these anchors. No separation of
the $o$ is necessary beyond distinctness.

**Local count.** With one of these positive odd terms and two
distinct even positions of coefficients $+1,-2$, the number of
distinct sums in
$$
            |z-y|_M\le H/2,\qquad z\equiv b\pmod D
$$
is at least
$$
               \gg \frac{H}{D}\min\{1,R/P\}.            \tag{2}
$$
For ternary coefficients either there are already at least $K$
odd-pairing residues on at most three signed positions modulo $M$,
or the following statements both hold.

* Bound (2) holds on at most five distinct signed positions.
* Bound (2) holds on four distinct signed positions whenever
  $H\ge K\exp(-c L^{1/9})$ for some absolute $c>0$.
  For all shorter $H$ in the stated range the same conclusion
  holds if the $s_o$ in (1) avoid a common exceptional set of
  at most $K\exp(-c L^{1/9})$ integers, depending on $H,K,M$
  but independent of $D$ and $b$.

All the other terms in these realizations have even current
entry. By [the anchor count](four-count.md#1-many-different-odd-anchors-already-in-the-low-bits)
at least $\gg L^{1.1}$ different available prime labels can be
taken of one parity, without the location condition. Thus if
at least $P$ such labels cluster in an arc of length $0.1K$, there
is a common translated interval of length $0.2K$ on which
(2) gives positive density at every center simultaneously,
for every permitted low-digit class of that parity. In the
four-position case with shorter $H$, all but
$O(K\exp(-c L^{1/9}))$ centers of that interval work. Indeed
the mean fraction of discarded anchors when varying $y$ is
$O(\exp(-c L^{1/9}))$. One can alternatively take exactly
$\lceil P\rceil$ clustered anchors and use the union bound,
decreasing $c$.

This is a local statement even when $M$ is exponential in $K$.
Section 4 gives a global consequence for the distribution of clusters.
The local bound gives no conclusion for $y$ far from every translated anchor
and does not prove a ternary linear count at support three.

## 1. Preparing short intervals of semiprimes

The aim is to preserve the uniform off-diagonal bound of
[Four signed columns](four-count.md#3-uniform-difference-bound)
while obtaining more than $K/L$ semiprime values in a fixed
proportional interval. Two changes work together. Make the small
prime factor $u$ subpolynomial, so that the loss from sieving its
predecessor is recovered and the collision count at zero is small.
Then allow a controlled number of small prime divisors in $(u-1)/2$.
We need a bounded average common divisor. The frequency of
sharing a prime alone would give too little control.

Let $Z=L^5$, $Q=L^{1/J}$ and $k=\lceil (2c_1+1)\sqrt J\rceil$.
Let $\mathcal H$ consist of all products of $k$ distinct primes in
$(J^2,Q]$. Every $h\in\mathcal H$ is at most $L$ for large $K$.
Put $w=\sum_{J^2<l\le Q}1/l$ over primes $l$, so $w\sim J$ by
Mertens. We have
$$
     V_0=\sum_{h\in\mathcal H}1/h
       \sim w^k/k!=\exp(((2c_1+1)/2+o(1))\sqrt J\ln J),
     \qquad
     \sum_{h,h'\in\mathcal H}\frac{(h,h')}{hh'}\ll V_0^2.
                                                               \tag{3a}
$$
Indeed in the expansion of $w^k$ the fraction with repeated primes
is at most $\binom k2\sum_{l>J^2} l^{-2}/w^2=o(1)$, and then apply
Stirling. For the second assertion sum over divisors $d$ common
to $h,h'$ with weight $d$. For $d$ having $j$ allowed prime factors
the sum of $1/h$ over its multiples is at most
$w^{k-j}/(d(k-j)!)$. Thus the ratio to $(w^k/k!)^2$ is at most
$$
       \sum_{j=0}^k\frac{(k!/(k-j)!)^2}{j!w^j}
                      \le\exp(k^2/w)=O(1).
$$

Use primes $u$ with
$$
   e^{L^{1/3}}\le u\le e^{L^{1/2}},\qquad u\equiv3\pmod4,
   \qquad A_u=(u-1)/2=h m,\quad h\in\mathcal H,
$$
where $m$ is free of prime factors $\le Z$. The class $h$ of each
$u$ is unique. Uniformly in $h$, their reciprocal sum $V_h$ is
comparable to $1/h$. With an additional prescribed class modulo
any odd prime $l\le Z$ not dividing $h$, the reciprocal sum is
$O(1/(lh))$. In particular $V=\sum_h V_h\asymp V_0\gg L/P$.

Here are details adapting [Section 2 of Four signed columns](four-count.md#2-semiprime-endpoints-with-a-rough-coefficient).
Impose $u\equiv 3\bmod4$, $u\equiv1\bmod h$ and $u\not\equiv1\bmod r^2$
for each prime $r\mid h$. This uses $\varphi(h)$ reduced classes
modulo $4h^2$, of total relative density $1/(2h)$ among prime inputs.
At odd primes $r\le Z$ outside $h$ delete $u\equiv 1\bmod r$,
omitting also $l$ in the version with an additional allowed class.
The sieving product is comparable to $1/B$, since
$\sum_{r\mid h}1/r\le k/J^2=o(1)$. On each complete dyadic
interval $[U,2U)$ the same fundamental lemma and Siegel–Walfisz
argument gives $\asymp U/(hB\ln U)$ primes and
$\ll U/(lhB\ln U)$ after restriction. It applies uniformly
since $L\ll (\ln U)^3$, so all moduli and the number of terms
in the remainders are bounded by fixed powers of $\ln U$. Sum
over dyadic intervals, using $\sum_U 1/\ln U\asymp B$.

For each $s=s_o$ take endpoints $f=up$, $p$ prime, with
$$
        s<x_f=A_u(p-1)<s+H/8,\quad x_f\equiv b-o\pmod D.    \tag{3}
$$
Since $A_u$ is odd, this asks for one odd class of $p\bmod D$.
For every $u$ the interval of $p$ has length $H/(8A_u)$, endpoints
comparable to $K/u$, and the length exceeds $(K/u)^{7/12+\eta}$
for a fixed $\eta>0$. By
[Thorner–Zaman, Theorem 1.1 and Remark 1.2](https://arxiv.org/pdf/2108.10878v2#page=1),
there are $\asymp H/(D u L)$ such primes. Their condition on
the main term holds with any sufficiently small exponent loss
below $\eta$, since $D$ is polylogarithmic. The exceptional
factor is $1+o(1)$ by their (1.2) and the denominator in the
relative error exponent is $o(L)$. For $D=2$ this is the same
estimate for ordinary odd primes. The representation $up$ is
unique since $p=K^{1-o(1)}>u$ for large $K$.

The identity
$$
             0<f/2-x_f=(p+u-1)/2=o(K)
$$
puts every $f$ in $(2.1K,2.9K)$. By (3), $o+x_f$ lies in
the desired interval and class. Put $n=f-K$ and retain endpoints
with both $a_n,a_{n-1}$ even. As before the higher prime powers
and their doubles cost $O(\sqrt K L)$ globally. For each $u$
the remaining failures require $p$ prime and $up-K$ or $up-K-1$
prime or twice a prime. Sieve the two forms at odd primes,
omitting divisors of $uK(K+1)$, in the progression modulo $D$.
This leaves $O(HB^2/(Du L^2))$ possibilities. Here and below
the [fundamental lemma](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)
applies with level $K^\tau$ and sifting limit $K^{\tau/s_0}$
where $s_0$ is a large fixed constant and $\tau$ is chosen
sufficiently small in terms of $\rho$. Unless stated otherwise
the parameter intervals used have length at least a fixed positive
power of $K$, so the rounding errors $O(K^\tau L)$ are negligible. The odd
primes omitted divide a nonzero integer of size $K^{O(1)}$
and cost $O(B^2)$ by splitting at $L$.

Thus **each** anchor has $\asymp T=HV/(DL)$ retained endpoints.
The two even terms realize $x_f=W(n)-2W(n-1)\bmod M$.

## 2. Comparing even disjoint windows

For two anchors take their separate lists from (3). The number
of pairs with $x_f-x_{f'}=t$ for any fixed nonzero $|t|\le3K$
is
$$
                            O(D T^2/H).                      \tag{4}
$$
For identical lists and $t=0$ it is $O(T)$, with only
$O(T L^{-1/3}B^4)$ pairs of **distinct** endpoints. In particular
almost every endpoint in a list gives a value occurring just once.

Here are the adjustments to
[the uniform difference proof](four-count.md#3-uniform-difference-bound).
Write $A=A_u$, $A'=A_v$, $g=(A,A')$, $a=A/g$, $a'=A'/g$.
One must have $g\mid t$ and
$$
                  a p-a'p'=(t+A-A')/g .
$$
Zero on the right requires identical primes and $A=A'$,
since $p,p'$ exceed $a,a'$. For a nonzero right side the
parameter on this line lies in an interval of length at most
$O(Hg/(uv))$. Enlarge to this scale if necessary. The steps
$a',a$ are odd, so (3) restricts the parameter to at most one
class modulo $D$. The enlarged length is $\gg H/(D\exp(2\sqrt L))$,
a fixed power of $K$ up to constants. The upper sieve in that
parameter gives
$$
 \ll \frac{Hg}{DuvL^2}
     \prod_{\substack{l\mid AA'(t+A-A')\\ l>2\text{ prime}}}
                                    (1-2/l)^{-1}.             \tag{5}
$$
Both slopes after parametrizing include an extra factor $D$,
so at odd primes no new collisions of the two roots arise.
We claim that the sum of the factors following $H/(DL^2)$ in (5)
is $O(V^2)$ for $t\ne0$.

First suppose $g$ has no prime divisor above $Z$, so
$g=(h,h')$ for the two classes of $u,v$. The factors of the
product at primes above $Z$ have bounded product by size, as do
those at primes dividing $hh'$ since these exceed $J^2$ and
there are at most $2k$ of them. The remaining factors concern
only primes $l\le Z$ with $l\nmid hh'$ dividing $t+A-A'$.
For each fixed $u,h'$ their weighted average over $v$ of
class $h'$ with weights $1/v$ is bounded, by the same incremental
argument as in the linked proof. Indeed introducing $l$ in
increasing order costs at most $O((\ln(2l))^2/l)$ on a single
class of $v\bmod l$, of relative mass $O(1/l)$. Summing first
over $u,v$ in fixed classes and then over $h,h'$ gives
$O(V^2)$ by (3a).

Otherwise the part $d>1$ of $g$ composed of primes above $Z$
divides $|t|$, and $g\le Ld$. The full product is $O(B^2)$
by size. Summing over possible $d$, and using
$\sum_{u\equiv1\bmod d}1/u\ll L/d$ even over all integers
$1<u\le K$ in this class, bounds this contribution by
$$
 \ll B^2 L^3
       \left(\prod_{l\mid t,\ l>Z\text{ prime}}(1-1/l)^{-1}-1\right)
 \ll B^2 L^4/Z=o(1).
$$

At $t=0$ the identical pairs cost $O(T)$. For distinct endpoints
and $g\le \exp(L^{1/3}/2)$, Brun–Titchmarsh on dyadic intervals
gives
$$
 \sum_{u\equiv1\bmod g}\frac1u
 \ll \sum_{U\text{ dyadic}}\frac{1}{\varphi(g)\ln U}
 \ll \frac{B^2}{g}.
$$
Here and throughout, $u$ is restricted to the chosen primes.
In fact the right side is $O(B/g)$ since every $g$ that occurs
has at most $k$ prime factors below $Z$, all greater than $J^2$,
and $\ln g\le\sqrt L$. Summing (5) with product
$O(B^2)$ now costs
$$
           \ll \frac{H}{D L^2} B^4 L^{1/3}.
$$
For larger $g$ and distinct endpoints, $a\ne a'$ and
$$
              u=2ag+1,\quad v=2a'g+1,\quad
                     p=a'z+1,\quad p'=az+1 .
$$
Fix $a,a'$ and $G\le g<2G$ dyadic. For each $g$ the $z$ interval
has length $O(H/(aa'G))$ and a center depending on $g$.
Condition (3) fixes a class of $z\bmod D$ since $A a'$ is odd.
Apply the two-form upper sieve **first** in that class of $z$
with the bound uniform in the center. It costs
$O(HB^2/(Daa'G L^2))$ per $g$. This uses
$aa'G\le\exp(2\sqrt L)$ for any possible pair. Then sieve
the two forms in $g$ with level $G^{1/3}$ and sifting limit
$G^{1/(3s_0)}$, costing $O(GB^2/(\ln G)^2)$ choices. Both
counts omit only the odd primes dividing $aa'(a-a')$.
Since
$$
 \sum_{a,a'\le e^{\sqrt L}}\frac1{aa'}\ll L,\qquad
 \sum_{G\text{ dyadic},\ G\ge\exp(L^{1/3}/2)/2}
            \frac1{(\ln G)^2}\ll L^{-1/3},
$$
the total is $O(HB^4 L^{2/3}/(DL^2))$ as claimed. The saving
$L^{-1/3}B^4$ in the distinct-endpoint count can be replaced by
$L^{-1+\epsilon}$ for any fixed $0<\epsilon<1$. Use exponents
$\epsilon/4,\epsilon/2$ in place of $1/3,1/2$ in the two bounds
on $u$ and repeat. The constants then depend on $\epsilon$.

For any two distinct anchors a collision modulo $M$ uses only
$O(1)$ nonzero integer values $t$ in (4). Identical anchors
also permit zero. Applying Cauchy–Schwarz to the $\asymp RT$
choices now gives at least
$$
                 \gg \frac{H}{D}\frac{R^2}{R^2+RL/V}
$$
values, proving (2) before removal of the doubled term.

## 3. Ternary realizations

Write $A_0$ for the set of even labels. If $|A_0-A_0|\ge K$,
adjoining an odd anchor gives the stated three-position
alternative. If $|A_0+A_0|>2K$, deleting all possible contributions
from repeated positions still leaves at least $K$ distinct sums,
again giving the first alternative.

Otherwise the [replacement lemma](sparse-interpolation.md#1-a-replacement-lemma)
with subset size two and ten blockers shows that all but
$O(\sqrt K)$ even positions have their label expressible on
three other distinct even positions avoiding any ten further
positions. Remove exceptional $n-1$ from the lists. This loses
$o(T)$ per list. In $W(n)-2W(n-1)$ replace one copy of $W(n-1)$
in this way, avoiding $n$. This gives (2) on at most five
positions including the odd anchor.

For four positions use the [doubled-label lemma](six-count.md#1-removing-a-doubled-label-in-a-group-of-arbitrary-dyadic-order)
instead. Its proof when $|A_0-A_0|<K$ gives at most
$K\exp(-c_0 L^{1/9})$ bad even positions for some absolute
$c_0>0$. Indeed if the bad set were larger, the progression-free
set there would have size $\gg K\exp(-c_0 L^{1/9})$ and difference
ratio $O(\exp(c_0 L^{1/9}))$, contradicting the same progression
bound for sufficiently small $c_0$. Thus for
$H\ge K\exp(-c L^{1/9})$ and $c<c_0$ these losses are $o(T)$.
For smaller $H$, each bad position fixes $f$ and hence $x_f$,
so it occurs in at most $O(H)$ windows of (3). Hence outside
$O(K\exp(-c L^{1/9}))$ integer $s$, fewer than $H/L^{C+3}=o(T)$
positions in the window are bad. This exceptional set is
independent of $D,b$. The two replacements for the doubled
term are both even and may avoid $n$. This proves the claims.

## 4. A sum over clusters

For the modulus $M$ partition the cyclic group into
$\lceil 20 M/K\rceil$ consecutive arcs with sizes differing by
at most one. Let $R_i$ count **distinct** labels in arc $i$
among any family of available odd positions. In this section
one may exclude $K/L^3$ positions in advance. For a sufficiently
small absolute $\sigma>0$ we have
$$
 \frac{N_4(K,M)}K\gg
   \min\left\{e^{\sigma L^{1/9}},
        \sum_i \min(1,R_i/P)\right\}.                         \tag{6}
$$
The constants in (6) may depend on $c_1$. Thus if $N_4\le C_0 K$,
all but $O_{C_0,c_1}(P)$ of these labels lie in $O_{C_0,c_1}(1)$
arcs of length $K/20+O(1)$. This bound concerns the number of
distinct labels outside the main arcs, regardless of multiplicity.
It uses no rationality assumption. Rationality itself already
places every label in boundedly many arcs by the tail identity.

To prove (6) take a nonempty family. If the difference set of the
available even labels exceeds $K e^{\sigma L^{1/9}}$, add an anchor.
Otherwise the doubled-label lemma gives at most $K/L^4$ bad
positions. For each nonempty arc, keep a majority parity of the
labels, set $D=2$, use this parity for $b$, take $H=K/100$, and
choose $y$ to be the left endpoint of the arc plus
$\lfloor 1.25K\rfloor$, reduced modulo $M$. This satisfies (1).
Bad positions and exclusions together cost $o(T)$ even if all
affect the same list. Hence the four-position proof applies
with this $H$ for every arc, with no need to test the sumset
of the even labels. The intervals $|z-y|_M\le H/2$ from different
arcs are disjoint. Summing proves (6).

In fact the summand in (6) can be replaced by
$$
  \max_{0\le k\le\lfloor w\rfloor}\min\left\{
           e^{-k^2/w},\,\frac{R_i w^k}{L k!}\right\},          \tag{7}
$$
with an absolute implicit constant. Here $w$ is as in Section 1.
Indeed (3a) for these $k$ gives $V_0\asymp w^k/k!$ uniformly,
with the second bound multiplied by $e^{k^2/w}$.
Every $h$ is still at most $L$, and all products of local factors
over the prime divisors of $hh'$ remain bounded. Thus (4) loses
only $e^{k^2/w}$ and the zero-difference estimate is unchanged,
giving (7) by the same second moment argument. One may choose
$k$ independently in each arc. For example $k=\lfloor\delta J\rfloor$
with $0<\delta<1$ fixed gives
$$
       \min\left\{B^{-\delta^2+o(1)},\
                (R_i/L) B^{\delta(1-\ln\delta)+o(1)}\right\}.
$$
For (6), choosing $k\asymp\sqrt J$ keeps the off-diagonal
constant bounded while improving the diagonal threshold
$L B^6$ in the [earlier energy bound](four-count.md#6-a-quantitative-gain-from-separated-prime-labels)
to $P=o(L)$.
