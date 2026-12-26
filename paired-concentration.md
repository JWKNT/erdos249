# Concentration of the actual alternating sums

Use $A_M,E_M,t,I$ in [the alternating test](paired-alternating.md#1-statement)
with the weights $(-1)^r$ from (1). Thus $A_M$ is computed from the centered
length-$m$ proper-divisor lists with the original strict pair. Set
$$
 B=\ln m,\qquad \sigma=(mB)^{-1/2},\qquad
 Q(u)=\sup_{c\in\mathbb R/\mathbb Z}
       \Pr_{t\in I}(\|A_M(t)-c\|\le u\sigma).
$$
The norm in this formula is distance to an integer and $t$ is uniform.
Keep an arbitrary allowed gap at each scale. The following estimates hold
for all but a proportion $o(1)$ of choices of the allowed prime $p_*$
and even $M\in[N,2N]$, sampled uniformly and independently.

* For every fixed $u>0$,
$$
 Q(u)\le \Pr_{t\in I}(|E_M(t)|\le u\sigma)+o(1)
        =\mathbb E_{t\in I}\Pr_Z(|\sqrt{v(t)}Z|\le u)+o(1),       \tag{1}
$$
where $v(t)$ is the [conditional variance](paired-resonance.md) there
and $Z$ is a standard normal. Under rationality, equality holds up to
$o(1)$ and the center zero suffices.
* Uniformly for $u\ge0$,
$$
                       Q(u)\ll u+1/B .                          \tag{2}
$$

Both upper bounds are unconditional. For instance, an arc of radius
$1/(\sqrt m\,(\ln m)^{3/2})$ can contain only $O(1/\ln m)$ of the
**actual** sums, even with a moving center. These results show
dispersion on the scale rationality requires. They leave open whether
the sums can be much more dispersed.

## 1. A doubling orbit and a moving center

Write $A=A_M,E=E_M$. The reference terms cancel modulo one since $M$
is even. The affine part of $D_\infty$ also cancels. By
[exact cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
there is a single real $\gamma$ with
$$
                  A(t)-E(t)\equiv 2^t\gamma=:\beta(t)\pmod1 .
$$
This identity needs no hypothesis on $S$. The
[mean square bound](paired-alternating.md#1-statement) gives
$\Pr(|E|>B\sigma)\ll B^{-2}$. Discard those times, calling the remaining
times with $\|A(t)-c\|\le u\sigma$ visits. For bounded $u$ each visit has
$\|\beta(t)-c\|\le 2B\sigma$.

Partition $I$ into blocks of length $D=\lfloor B/4\rfloor$ with a possible
short final block. If two visits in a block are $d$ steps apart, then
$\|(2^d-1)c\|\le (2^d+1)2B\sigma$. Hence $c$ is within $6B\sigma$
of a point $p$ of denominator dividing $2^d-1$. All such points for
all blocks and all $1\le d\le D$ must agree, since two distinct ones
are at distance at least $2^{-2D}\gg B\sigma$ with ratio tending to
infinity. If there is no such pair, the visit fraction is $O(1/B)$.
Otherwise, at the earlier visit we have
$$
 \|\beta(t)-p\|\le 8B\sigma\,2^{-d}.
$$
Indeed the initial norm is at most $8B\sigma$, so doubling $d$ times
causes no wrap, and $2^dp=p$ on the circle.

Put $L=\lceil 10\log_2 B\rceil$. Except at the last $L$ positions up to
and including the final visit of each block, every visit therefore gives
$$
                 |E(t)-x|\le (u+8B2^{-L})\sigma,                 \tag{3}
$$
where $x$ is the representative of $c-p$ nearest zero. The exceptional
positions have density $O(L/B)=o(1)$. The Gaussian mixture for $E/\sigma$
in [the variance calculation](paired-resonance.md) assigns the most
mass among intervals of given length to the one centered at zero, by
symmetry and monotonicity of each Gaussian density. The mixture
approximation holds uniformly for intervals, since variances are bounded
above and bounded away from zero in probability. Indeed discard arbitrarily
small mass to put them in a fixed compact subinterval of $(0,\infty)$,
then use uniform Gaussian tails and approximate interval indicators on a
fixed finite grid by continuous functions. This proves (1), including
the negligible enlargement in (3). Under rationality $A=E$ exactly
at all sufficiently large scales.

## 2. Two short sums

For clarity, we give the estimates needed to replace $L/B$ by $1/B$.
For $1\le d\le L$ put
$$
             J_d(t)= E(t)-2^{-d}E(t+d).
$$
The same formulas define $E$ on an interval extended by $2L$ slots.
We may equally discard the last $2L$ times in $I$. Uniformly over
real targets $x,y$, $1\le d,e\le L$ and $1/B\le a\le1$, we will use
$$
 \begin{aligned}
 \Pr(|J_d(t)-x|\le a\sigma)&\ll a,\\
 \Pr(|J_d(t)-x|\le a\sigma,\ |J_e(t+d)-y|\le a\sigma)&\ll L a^2 .
 \end{aligned}                                                    \tag{4}
$$
The first bound applies to $E$ as well by using $d=L$ and the mean
square bound for the last term. The two short sums in the second
bound occupy successive intervals of entering slots.

Assuming (4), (3) costs $O(u+1/B)$ in probability. For $u\ge1/L^3$
the earlier $O(L/B)$ bound for the exceptional visits already suffices.
For $u<1/L^3$ consider three of the remaining visits in one block,
at $t,t+d,t+d+e$, where $d,e\le L$. Doubling implies
$$
        \operatorname{dist}(J_d(t)-(1-2^{-d})c,\ 2^{-d}\mathbb Z)
                      \le 2u\sigma
$$
and the same holds for $J_e(t+d)$ with $e$ in place of $d$. Since
$|J_d(t)|,|J_e(t+d)|\le 2B\sigma$ here and $2^{-L}/(B\sigma)\to\infty$,
each gives a single real target depending only on $c$ and the spacing,
or is impossible. By (4) the fraction of possible first visits is
$O(L^3(u+1/B)^2)$ after summing over $d,e$. Each block has at most two
remaining visits that do not begin a triple. Thus the additional cost
is $O(u+1/B)$ as claimed in (2).

## 3. Prime bands for short sums

We prove (4) with details on uniformity. Take $R=m B^{40}$ and $T=3H$.
Define
$$
 b_p(z)=\sum_{r=N}^{N+M-1}(-1)^r
       (\mathbf1_{p\mid z+T+2rT}-\mathbf1_{p\mid z+2rT}).
$$
For $P<p\le R$, $p\nmid T$. Thus $|b_p|\le2$ by alternation on
progressions of odd step, and its average over a period is zero.

Partition $I$ into pieces of lengths comparable to $X^{.9}$. On each piece
freeze $t$ in linear prefactors at one value $t_0$ and put
$$
 f_{\delta,h}=\frac{t_0+\delta G}{2^m}F_P(t+m+h+\delta G)
      \qquad(\delta=0,1,\quad 1\le h\le 2L).
$$
Each $f$ lies between $c_0/B$ and $4$ by Mertens' theorem with
an absolute $c_0>0$. The first short sum has the model
$$
 J_d^*(t)=-\sum_{P<p\le R}\frac1p
      \sum_{h=1}^d 2^{-h}\sum_{\delta=0,1}(-1)^{1-\delta}
                    f_{\delta,h} b_p(t+m+h+\delta G).            \tag{5}
$$
The second has the model obtained by adding $d$ to each slot index,
retaining weights $2^{-1},\ldots,2^{-e}$. In each case the root mean
square error over $I$, ignoring the last $2L$ times, is
$O(\sigma B^{-20})$. Indeed use
[the divisor truncation (4)](paired-alternating.md#1-statement) at
both times. The common later slots cancel except the last $O(L)$ terms
at offsets beyond $m$, which cost $O(N2^{-m}\ln R)$ by the trivial
divisor bound. Only primes occur through $R<P^2$. The factors $F_{\Pi p_*}$
may be replaced by $F_P$ at cost $O(1/p_*)$ after summing the weighted
prime terms. Replacing the linear prefactors in the alternating sums
costs $O((X^{.9}+NH+m)/X)$ by partial summation on each prime
progression, using $\sum_{P<p\le R}1/p=O(1)$.

In the independent model, fix the piece and $t\bmod\Pi$, and sample
$t\bmod p$ independently and uniformly for each $P<p\le R$. We need
lower bounds on the variance of (5) and of linear combinations of
the two models. The following short-band estimates suffice.

For every $1\le k\le 2L$, take the primes
$$
 \mathcal P_k=\{100km<p\le 200km:\ p\nmid G+j\text{ for }|j|\le k\},
 \quad w_k=\sum_{p\in\mathcal P_k}p^{-2}\asymp\sigma^2/k.
$$
The prime number theorem and $\sum_{|j|\le k}\ln|G+j|\le(2k+1)m$
give the estimate. Write
$\rho_p(j)=p^{-1}\sum_{z\bmod p}b_p(z)b_p(z+j)$.
For typical $p_*,M$ as in the statement, simultaneously for these $k$,
$$
 \sum_{p\in\mathcal P_k}p^{-2}\rho_p(0)\gg w_k,\qquad
 \left|\sum_{p\in\mathcal P_k}p^{-2}\rho_p(j)\right|
                      \le B^{-8}w_k                              \tag{6}
$$
for nonzero differences $j$ between the shifts $h+\delta G$,
$1\le h\le k$, $\delta=0,1$.

Here are direct checks of (6). For the diagonal, averaging $M$ over
even residues modulo $2p$ gives a positive lower bound. If
$M\bmod 2p$ is between $p/4$ and $p/3$, full periods cancel and
the two remaining progressions in $b_p$ have disjoint supports,
as their $r$-coordinates differ by $1/2$ modulo $p$.
The diagonal is independent of the unit $T\bmod p$. For distinct
$p,q$ in the band the residue of $M/2$ modulo $pq$ has total variation
error $O(pq/N)$ from uniform, so the variance of the diagonal sum divided
by $w_k$ is $O(B/m+(km)^2/N)$, using
$\sum_{p\in\mathcal P_k}p^{-4}\ll w_k/(km)^2$.

For the other differences, fix $M$ and first sample $p_*$ uniformly
among integers in $[m^3,2m^3]$. Set the correlation to zero when
$p\mid p_*$. For a uniform unit $p_*\bmod p$, changing variables by
the unit $T$ in the correlation makes $j/T$ uniform among nonzero
residues. The average correlation is then $-\rho_p(0)/(p-1)$,
since $b_p$ has zero mean. Again the two-prime rounding error is
$O(pq/m^3)$, giving a normalized second moment
$O(B/m+k^2/m)$ including the diagonal terms. Restriction to the
allowed primes $p_*$ costs $O(B)$ in probability by the prime number
theorem and the exclusion bound in [the progression construction](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Chebyshev's inequality and the union bound prove (6).

Let $f=f_{0,1}$, $g=f_{0,d+1}$. For real $z_1,z_2$, apply (6) with
$k=2L$ to the sum of the first model times $z_1$ and the second times
$z_2$. The two slot ranges are disjoint. Keeping the diagonal terms
from their first slots, the variance divided by $\sigma^2$ is at least
$$
                       c (f^2 z_1^2+g^2 z_2^2)/L .              \tag{7}
$$
Indeed the off-diagonal cost is $O(B^{-8}(z_1^2+z_2^2)/L)$ and
$f,g\gg1/B$. Other primes add nonnegative variance.
For the first model alone take
$k=\lceil C+2\log_2(4/f)\rceil\le 2L$
with $C$ a sufficiently large fixed constant. In the band $\mathcal P_k$
the terms through slot $k$ give standard deviation $\gg f\sqrt{w_k}$
and all later terms together have standard deviation
$O(2^{-k}\sqrt{w_k})$ by independence across primes. Thus the
variance of the first model divided by $\sigma^2$ is $\gg f^2/k$.

## 4. Passing to short intervals of values

For either the one- or two-dimensional model let $Y$ denote its value
divided by $\sigma$. On each piece and class modulo $\Pi$, the actual
characteristic function $\mathbb E\exp(i z\cdot Y)$ differs from that
of the independent model by $O(B^{-20})$ uniformly for $|z|\le 4B$.
To see this, expand through degree $s-1$, where $s$ is the least even
integer at least $B^4$. For moments through degree $s$ the Chinese
remainder theorem gives an error at most
$$
       (1+R)^{O(s)}\Pi/X^{.9}=X^{-.7+o(1)}
                         \quad\text{or smaller}.
$$
Indeed each monomial uses at most $s$ prime residues with product
at most $R^s$, and the number and size of coefficients are each
$(1+R)^{O(s)}$. Here $\Pi=X^{.1/\ln2+o(1)}$.
In the independent model the summands of $z\cdot Y$ are centered
and bounded by $C|z|/(p\sigma)$, with sum of squared bounds
$O(|z|^2)$. The exponential moment bound for independent bounded
centered variables gives $\mathbb E|z\cdot Y|^s\le(C'|z|\sqrt s)^s$
by integrating the Gaussian tail bound. The Taylor remainder after
division by $s!$ is negligible in both models by the moment comparison.

On these frequencies the independent characteristic function is bounded
in modulus by $\exp(-c\operatorname{Var}(z\cdot Y))$. Indeed every
summand is $o(1)$ uniformly, so square the modulus of each factor and
use $1-\cos x\gg x^2$ on the difference of two independent copies.
Majorize a box of radius $a$ in each coordinate by a constant times
the product of $\big(\sin(v/a)/(v/a)\big)^2$ over coordinates $v$
measured from the center. In dimension $l=1,2$ its Fourier transform
for the convention $\exp(i z\cdot v)$ is bounded by $O(a^l)$ and
supported on $|z|\le 4/a\le4B$. Fourier inversion, the characteristic
function comparison and the variance bounds now give probabilities
$$
 O(a\sqrt k/f+B^{-20}),\qquad O(a^2 L/(fg)+B^{-20})
$$
respectively, by integrating the Gaussian upper bound.

The classes modulo $\Pi$ are uniform up to negligible rounding on each
piece. Each $f_{\delta,h}^{-1}$ has uniformly bounded fixed moments
over the classes, since for each fixed $r>0$ the relevant product is
bounded by a constant times
$\prod_{p\le P}(1+((1-1/p)^{-r}-1)/p)\ll_r1$.
Thus $\sqrt k/f$ and $1/(fg)$ have bounded means, the latter by
Cauchy–Schwarz. Finally the approximation error in (5) exceeds
$\sigma/B$ on a fraction $O(B^{-38})$ by the mean square bound.
Enlarging each interval by $\sigma/B$ gives (4). This completes
the concentration estimates.
