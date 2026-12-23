# Three divisibility blocks for four prime columns

Here is a variant of [the translated-unit theorem](translated.md).
A bounded prime gap lets two middle columns share a divisibility block.
This increases the precision constant from $0.39853\ldots$ to
$0.46018\ldots$. The family has fewer shapes and the lower bound for
translations loses a larger fixed power of the logarithm.

Put $a_n=\varphi(n)/2$, $F_j(y)=\sum_n y_n a_{n+j}$ and
$$
 W_K(y)=\sum_n y_n\sum_{j=1}^K2^{K-j}a_{n+j},\qquad
 A_m(e)=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod {2^m}.
$$
For $K\ge m$ the label of a column $n$ in $W_K$ modulo $2^m$
is $A_m(n+K)$.

**Theorem.** Put $\theta=0.4736$ and fix
$$
 0<c<\sqrt{\frac{55\theta}{123}}=0.460187\ldots,\qquad
 m=\lfloor c\sqrt{\log_2 X}\rfloor.
$$
There are absolute integers $D,k$ with the following property for
all sufficiently large $X$. There is an even $d\in[2,D]$ such that
for $\gg X$ distinct integers $a\in[.04X,.08X]$, each of the shapes
$$
 (d_1,d_2,d_3,d_4)=(0,a,a+d,2a+d-2)                         \tag{1}
$$
has at least
$$
 X\,2^{-\frac32m^2-O_c(m\log m)}
$$
distinct translations $e_i=e+d_i$ with the following property.
For each such ordered quadruple, at $\gg X/(\ln X)^{k+2}$ distinct
depths $K\in[.64X,.78X]$, all $n_i=e_i-K$ are primes in
$[K+3,2K+2]$ and the signed vector on these columns with signs
$(-,+,+,-)$ satisfies
$$
 F_0(y)=1,\qquad W_K(y)\equiv2^{m-1}\pmod {2^m}.             \tag{2}
$$

The bounded gap $d$ may depend on $X$. The total number of endpoint
quadruples is at least $X^2\,2^{-3m^2/2-O_c(m\log m)}$. As in the
linked theorem one vector at the largest successful depth $K_*$
has $F_{K_*-K}(y)=1$ for every other successful $K$ of its frame.
Taking $X=2^{((m+1/2)/c)^2}$ along integer $m$ gives
$m=\lfloor c\sqrt{\log_2 K}\rfloor$ throughout the stated interval.
The quadratic modulus needed for the irrationality test remains
out of reach.

## 1. A bounded pair and two outer primes

Write $L=\ln X$. For fixed sufficiently large $k$ take
$H=\prod_{\ell\le k,\ \ell\ {\rm prime}}\ell$ and
$\mathcal H=\{0,H,\ldots,(k-1)H\}$, with $D=(k-1)H$.
These shifts are admissible. For some fixed $\eta>0$ there are
$\gg X/L^k$ integers $t\in[.845X,.855X]$ at which at least two of
$t+h$ for $h\in\mathcal H$ are prime, and every prime factor of
every $t+h$ exceeds $X^\eta$.

This is the [rough-tuple argument](../../prime-clusters.md#1-rough-tuples-with-many-prime-values)
with unit slope. To check the interval restriction in
[Maynard, *Dense clusters of primes in subsets*, proof of Theorem 3.1,
(6.2), (6.3), (6.10)](https://arxiv.org/pdf/1405.2593#page=8),
take $x=\lfloor .84X\rfloor$, the integer subset
$\mathcal A=[.845X,.855X]\cap\mathbb Z\subset[x,2x)$, all primes,
$B=1$ and level exponent $1/3$. The interval length is comparable
to $x$. Integer progressions have error $O(1)$, and the required
summed prime errors on each shifted interval follow from
Bombieri–Vinogradov at its two endpoints, with any fixed logarithmic
saving. The density hypothesis holds with $1/2$ by the prime number
theorem. Take Maynard's parameter $m=1$ and fix $k$ sufficiently
large for the bracket in (6.10) to be positive with fixed margin.
The sum is $\gg X L^k$, each positive term is $O(L^{2k})$, and each
such term requires the asserted primality and roughness, taking
$\eta$ smaller than the fixed exponent $\rho$ in (6.2).

By fixing two successful shifts $h_1<h_2$ we retain $\gg X/L^k$
distinct primes $p=t+h_1$ with
$$
 .84X\le p<p+d\le .86X,\qquad d=h_2-h_1,\qquad p+d\text{ prime}.
$$
Call this set $\mathcal P$. The additional rough conditions for
$p+h-h_1$, $h\in\mathcal H$, will be used for a second moment.

We need prime solutions to
$$
 q+r=2p+d-2,\qquad
 q\in[.78X,.80X],\quad r\in[.87X,.96X].                     \tag{3}
$$
The target is even and as $q$ ranges over its interval the forced
$r$ lies in $[.88X-O(1),.94X+O(1)]$. Thus the overlap has length
$.02X$. Except at $O(X/L^{k+1})$ targets, the number of such pairs
is $\gg X/L^2$.

For the last estimate apply the unweighted case of
[the prime-pair argument](../../bootstrap.md#3-prime-pairs-with-multiplier-one-or-two)
with both multipliers and signs positive and equal to one. Replace
its cutoff $R=L^{10000}$ by $R=L^{10000+100k}$. This is still a
fixed power of $L$, so Siegel–Walfisz through $R^2$ gives the same
$O(XR^{-100})$ progression errors. The minor arc logarithmic loss
$L^4$ is still at most $R^{1/2500}$. The same Bessel and singular
series tail bounds in Section 3.3 there give $O(XR^{-1/30})$ and
$O(XR^{-1/2})$ exceptions, respectively. Both fit the asserted
bound. The map $p\mapsto2p+d-2$ is injective, so the loss from
$\mathcal P$ is negligible.

## 2. A positive proportion of shapes

For each integer $a\in[.04X,.08X]$ let $T_a$ count the $p\in\mathcal P$
with (3) at $q=p-a$, $r=p+a+d-2$. Section 1 gives
$$
 \sum_a T_a\gg X^2/L^{k+2}.                                  \tag{4}
$$
The following second moment retains a positive proportion of shapes:
$$
 \sum_a T_a^2\ll X^3/L^{2k+4}.                               \tag{5}
$$

Indeed the triples $(p,p',a)$ counted in (5) avoid prime factors
$\le X^\sigma$ at all $2k+4$ forms
$$
 \begin{gathered}
 p+h-h_1,\quad p'+h-h_1\qquad (h\in\mathcal H),\\
 p-a,\quad p+a+d-2,\quad p'-a,\quad p'+a+d-2
 \end{gathered}
$$
for any sufficiently small fixed $0<\sigma<\eta$. At all primes
$\ell$ above a fixed constant the forbidden sets are $2k+4$
distinct planes in three variables modulo $\ell$. Parallel planes
from a single tuple are disjoint and any other two meet in
$\ell$ points. Hence the forbidden density is
$$
 g(\ell)=(2k+4)/\ell+O_k(\ell^{-2}),\qquad
 1/\ell\le g(\ell)<1 .
$$
We sieve the full box for $(p,p',a)$ and drop the finitely many
smaller primes. In particular the estimate includes the diagonal
$p=p'$ without any uniformity issue for nearly coincident pairs.

For detail, use the [Selberg upper bound](../../odd-valuations.md#11-a-sieve-in-one-progression)
with $B=X^{1/100}$ and these densities. For a squarefree modulus
$l\le B^2$ supported on the sieving primes, the number hitting
a forbidden plane at each prime dividing $l$ is
$$
 Vg(l)+O(X^2l),
$$
where $g$ is extended multiplicatively and $V\asymp X^3$ is the
box volume. Each of at most $l^3$ residue triples costs
$O((X/l)^2)$ in rounding. With weights
$b(l)=\prod_{\ell\mid l}g(\ell)/(1-g(\ell))$ the mean of
$\ln l$ over all squarefree products is
$\sum_\ell g(\ell)\ln\ell\le(2k+4)\sigma\ln X+O_k(1)$.
Taking $\sigma$ sufficiently small puts at least half the weight on
$l\le B$. By Mertens' theorem
$$
 G=\sum_{l\le B} b(l)\gg\prod_\ell(1-g(\ell))^{-1}
 \gg L^{2k+4}
$$
with the product restricted to sieving primes. The same diagonal
quadratic form as in the linked bound gives main term $V/G$
with coefficients $|\rho_l|\le1/g(l)\le l$. For the at most
$B^2$ coefficient pairs the product of weights and the least common
multiple are each $\le B^2$, so the total error is $O(X^2B^6)$.
This proves (5).

Discard $a$ with $T_a$ below a sufficiently small constant times
$X/L^{k+2}$. This loses at most half the lower bound (4).
Cauchy–Schwarz and (5) leave $\gg X$ shapes. For each retained $a$
the ordered primes are
$$
 (q,p,p+d,r)=q+(0,a,a+d,2a+d-2),
$$
and (3) gives the unit with signs $(-,+,+,-)$.

## 3. Sharing a block

Use [the movable distinguished coefficient](translated.md#2-a-movable-distinguished-coefficient)
with the following changes. Choose $\alpha>1/\theta$ with
$$
 \beta_0=\frac{2}{3\alpha c^2}>\frac{82}{55}.
$$
Take a fixed closed interval in $(82/55,\infty)$ containing
$\beta_0$ in its interior. In the [rough endpoint sieve](../../rough-endpoint.md#2-a-sieve-in-one-residue-class)
use $[1.45Y,1.55Y]$ in place of $[5Y/4,7Y/4]$.
The dimension-one sieve has main parameter $Z/10$ in place of
$Z/2$, with the same $O(1)$ rounding per modulus. The upper bounds
for losses hold by inclusion. Taking the fixed power of two in the
exclusion of large valuations larger if necessary proves the same
$\gg Y/(Q\log Y)$ lower bound with a possibly larger constant $C$
in $v_2(\varphi(u))\le C$.

Write $E=2^{m-C+1}u$, $Y=X/2^{m-C+1}$, with $u$ odd in that
interval. Once the sieve gives $v_2(\varphi(u))\le C$, put
$$
 j_0=m-v_2(\varphi(E))\in[0,C],\qquad e=E+j_0.
$$
At shifts $h\ne0$ in the union of $[d_i-m+1,d_i+C]$ prescribe
$2^{b_h}\mid\varphi(E+h)$, taking the **maximum** of the requests
$$
 b_h^{(i)}=m+1-\max(0,d_i-h)
$$
from intervals containing $h$. This still kills every term of the
four labels other than $2^{j_0}a_E$, which has exact valuation
$m-1$. In fact $h=d_i+j_0-j$ implies $j\ge\max(0,d_i-h)$ and,
since $a\ge.04X$, the shift zero occurs only in the first label.

A single full interval costs
$$
 B_m=\sum_{j=0}^{m-1}(m+1-j)+C(m+1)=m^2/2+O_c(m).
$$
On the overlap of the two middle intervals the earlier one has
the larger request. The later interval contributes at most $d$
extra positions of cost at most $m+1$ each. The outer intervals
are separate and omission of $h=0$ saves $m+1$, so
$$
 \sum_h b_h=3B_m-(m+1)+O_D(m)=\tfrac32m^2+O_c(m).            \tag{6}
$$

For clarity the prime pool and multiplicity estimates now read as
follows. Put $s=\lceil8\log_2 m\rceil$, $q_h=2^{s+b_h+1}$.
The [Harman pools](../../harman.md#2-replacing-the-auxiliary-pools)
give $\gg_\alpha q_h^{\alpha-1}/\log q_h$ choices of
$$
 P_h\equiv1+q_h/2\pmod {q_h},\qquad
 q_h^\alpha/(\log(q_h^\alpha))^2<P_h\le q_h^\alpha.
$$
Discard primes dividing $h$ and previous choices at a cost of
$O(\log X+m)=O_c(m^2)$ per pool, negligible even for the smallest
$q_h$. Impose $E\equiv-h\bmod P_h$. This forces the requests
and specifies a unit class for $u$ modulo $Q=\prod_h P_h$.
By (6) the odd squarefree product satisfies
$$
 \log_2 Q=\tfrac32\alpha m^2+O_c(m\log m),\qquad
 \frac{\log Y}{\log Q}\longrightarrow\beta_0.
$$
Its largest prime factor is $2^{O_c(m)}=Q^{o(1)}$ and the
reciprocal sum of its prime factors is $o(1)$ by the lower pool
endpoints. The stated rough sieve therefore applies. Summing its
lower bound over choices gives at least
$$
 \frac Y{\log Y}\prod_h\frac{c_\alpha}{q_h\log q_h}
 \ge X\,2^{-\frac32m^2-O_c(m\log m)}
$$
assignments for a sufficiently small constant $c_\alpha>0$.
Each $E$ arises at most $(O(\log X))^{O(m)}$ times since
$P_h\mid E+h=O(X)$, and each $e$ comes from at most $C+1$
centers. These losses fit in the error. The resulting labels are
$A_m(e)=2^{m-1}$ and $A_m(e+d_i)=0$ for $i=2,3,4$ modulo $2^m$.

Finally for each of the $T_a$ prime patterns take $K=e-q$.
Then $.65X\le K\le .77X+C$, so $q\ge K+3$ and $r\le2K+2$
for large $X$. Distinct $p$ give distinct $K$ for fixed $a,e$.
The first sign is negative, which preserves the midpoint residue.
The ordered endpoints recover $e,a,d$, proving the claimed counts.
