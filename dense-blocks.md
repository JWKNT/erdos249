# Binary sums for several blocks on almost linear support

Use $S=\sum_{n\ge1}\varphi(n)2^{-n}$, $a_n=\varphi(n)/2$ for
$n\ge3$, and $t_n=\sum_{j\ge1}2^{-j}a_{n+j}$. Fix an integer $b\ge1$.
Put $d=b+1$, $L=\ln K$, $N=\lceil K L^C\rceil$ for sufficiently
large fixed $C$ depending only on $b$, and $I=[K+3,N]\cap\mathbb Z$.
For arbitrary cuts $0=j_0<j_1<\cdots<j_b=K$ write
$$
 l_i=j_i-j_{i-1},\qquad
 W_{i,n}=\sum_{h=j_{i-1}+1}^{j_i}2^{j_i-h}a_{n+h},\qquad
 V_n=(a_n,(2^{-l_i}W_{i,n})_{1\le i\le b}).
$$
Let $Z=\sum_{n\in I}[0,V_n]$, $z=\tfrac12\sum_I V_n$,
$\Lambda=\mathbb Z\times\prod_{i=1}^b2^{-l_i}\mathbb Z$.
The binary sums $\mathcal B=\{\sum_I x_n V_n:x_n\in\{0,1\}\}$
lie in $\Lambda\cap Z$.

**Theorem.** If $S$ is irrational, there are unbounded depths at
which, uniformly over all choices of the cuts,
$$
 |\mathcal B|=(1+o(1))\,2^K\operatorname{vol}_d Z,\qquad
 Z-z\supseteq\{v:|v|\le N^2 L^{-O_b(1)}\}.
 \tag{1}
$$
One can take the depths from any given increasing sequence with
bounded successive ratios. At the same depths, for any fixed
$0<\eta<1$ and all sufficiently large $K$, **every** point of
$$
 \Lambda\cap(1-\eta)(Z-Z)
 \tag{2}
$$
has a ternary representation $\sum_I y_n V_n$, $y_n\in\{-1,0,1\}$.
For example one may prescribe the current pairing to be exactly
one and every weighted block sum to be exactly zero. The same
conclusion holds for any integer current value of size at most
$N^2 L^{-C_b}$ with a suitable fixed $C_b$.

If $S$ is irrational of finite irrationality exponent, these
claims hold at **all** large depths. In this case even the binary
sums cover every point of $\Lambda\cap(z+(1-\eta)(Z-z))$.
If $S$ is rational, $|\mathcal B|\ll_{S,b} N^{2(b+2)}$ and the
unit target is impossible for large $K$. Thus (1) and the unit
test at unbounded depths are each equivalent to irrationality.

This strengthens the support and the number of equations in
[the binary count](binary-sums.md). For an arbitrary irrational
$S$ the proof gives density tending to one and complete ternary
coverage in (2). The argument here allows holes among the binary sums. The
[full coverage proof](full-dense.md) removes that loss. The
main tool is a mean square estimate over the potentially
exponentially many frequencies. It costs only a power of
$K/N$ up to logarithms.

## 1. Concentration of the frequencies

All powers $L^{O_b(1)}$ in the estimates below have exponents
independent of $C$. We can take $C$ large enough for all the
estimates at once since $\ln N\sim L$. Constants may depend on
the fixed ratio bound, the chosen fair block lengths divided by
$K$, $\eta$ and fixed energy thresholds.

Use the torus with coordinates $\gamma,\theta_1,\ldots,\theta_b$,
corresponding to the **unscaled** integer rows. Put
$$
 J=[\lceil N/2\rceil,N]\cap\mathbb Z,\quad
 f_n=\gamma a_n+\sum_i\theta_i W_{i,n},\qquad
 E=\sum_{n\in J}\|f_n\|^2
$$
with $\|\cdot\|$ distance to an integer. Define
$$
 B_0=2^{l_1}\theta_1,\quad
 B_i=2^{l_{i+1}}\theta_{i+1}-\theta_i\ (1\le i<b),\quad
 B_b=-\theta_b .
$$
Then $f_n=\gamma a_n+\sum_{i=0}^b B_i t_{n+j_i}$ and
$$
 2f_n-f_{n+1}=2\gamma a_n+(B_0-\gamma)a_{n+1}
                     +\sum_{i=1}^b B_i a_{n+1+j_i}.
 \tag{3}
$$

We recall a quantitative consequence of the
[cube estimates](cube.md#3-removing-rational-frequencies)
for the $b+2$ distinct shifts on the right. On $[N/2,3N/4]$
their real Gram matrix is at least $N^3 L^{-O_b(1)}$ times
the identity. If $E\le AK$ for fixed $A$, all coefficients on
the right of (3) are within
$$
 L^{O_b(1)}\sqrt E\,N^{-3/2}
 \tag{4}
$$
of integers. Here are details about the larger threshold.
The energy after (3) is at most $9E$. By equation (3) of the
cube proof, for each coefficient $\xi$ there are
$\ge N L^{-O_b(1)}$ distinct positive integers $u\ll N$ with
$\sum_u\|D\xi u\|^2\ll K L^{O_b(1)}$ and $1\le D\le L^{O_b(1)}$.
At tolerance $\delta=(K/N)^{1/4}$ only
$\ll K\delta^{-2}L^{O_b(1)}$ fail, a negligible proportion.
Two good integers have difference $h\le L^{O_b(1)}$.
Writing $D\xi=r/h+\rho$ with $|h\rho|\le2\delta$, the number
of good integers for $\rho\ne0$ is
$O(Nh\delta+1+\delta/|\rho|)$ by counting values with
$\|h\rho u\|\le h\delta$. Thus $|\rho|\le \delta L^{O_b(1)}/N$.
The simultaneous rational approximation has common denominator
$Q\le L^{O_b(1)}$. As in Section 3 of the cube proof, any
nonintegral coordinate gives $\ge N L^{-O_b(1)}$ isolated
prime positions with distance at least $1/(2Q)$, since the
row error is at most $\delta L^{O_b(1)}$. This contradicts
$E\le AK$. The remaining errors are small enough that no row
wraps modulo one after subtracting the integers. The real Gram
bound then gives (4).

For later use, on writing $u=(\gamma,(2^{l_i}\theta_i)_i)$ over
the reals, the map to the coefficients in (3) has a left inverse
bounded in terms of $b$. Indeed one recovers $\gamma$ first,
then $2^{l_1}\theta_1$, then each successive entry by adding
a multiple of the preceding one with multiplier at most $1/2$.
It follows that
$$
 \sum_J |u\cdot V_n|^2\ge N^3 L^{-O_b(1)}|u|^2 .
 \tag{5}
$$
Since $|V_n|\ll_b N$, the support function
$\frac12\sum_J|u\cdot V_n|$ is at least $N^2 L^{-O_b(1)}$
for every unit vector. This proves the centered inball claim
even using only $J$.

## 2. One integer for all the cuts

At $E\le AK$ write $2\gamma=r+2g$, $B_0=r/2+k_0+\beta_0$,
$B_i=k_i+\beta_i$ for $1\le i\le b$, with $r,k_i$ integers
and all errors bounded as in (4). Set
$$
 m=r+2\sum_{i=0}^b 2^{j_i}k_i .
$$
This integer is independent of the lifts of the torus variables.
Indeed the errors are determined modulo one with the above small
representatives, and the telescoping identity
$\sum_i2^{j_i}B_i=0$ gives $m/2=-\sum_i2^{j_i}\beta_i$.
Thus for $1\le H\le 2AK$ and $E\le H$ in this region,
$$
 |m|\ll_b 2^K R_H,\qquad
 |g|,\ |\beta_i|\le R_H,\qquad R_H=L^{O_b(1)}\sqrt H\,N^{-3/2}.
 \tag{6}
$$
The implied power in $R_H$ is fixed sufficiently large hereafter.
Conversely $m,g,\beta_0,\ldots,\beta_{b-1}$ determine the point
on the torus by
$$
 \gamma\equiv m/2+g,\qquad
 \theta_i\equiv 2^{-j_i}\left(m/2+\sum_{s<i}2^{j_s}\beta_s\right)
 \pmod1 .
 \tag{7}
$$
This follows on summing the $B_s$ through $i-1$ and observing
that the remaining integer terms in $m/2$ are divisible by
$2^{j_i}$. The Jacobian is $2^{-K}$ by triangularity, so for
fixed $m$ the measure in (6) is $O_b(2^{-K}R_H^d)$.

Since $t_{n+j}\equiv2^jt_n\bmod1$ and
$a_n+t_n\equiv2^{n-1}S\bmod2$ for $n\ge4$, we get the single
phase identity, with $\alpha=2^{K+1}S$ and $n=K+3+h$,
$$
 f_n\equiv 2^h m\alpha +g a_n+\sum_{i=0}^b\beta_i t_{n+j_i}\pmod1 .
 \tag{8}
$$
No separation in several dimensions will be needed.

## 3. A mean square estimate for perturbed binary digits

For irrational $S$ choose unbounded depths with
$$
 \|l\alpha\|\ge2^{-A_0K}\qquad(1\le l\le2^K)
 \tag{9}
$$
for a fixed $A_0$ greater than twice the ratio bound minus one.
This is the [consecutive determinant argument](binary-sums.md#2-cancellation-from-the-first-binary-digits)
with the multiplier cutoff enlarged to $2^K$. Indeed failure
at all large successive depths $K,K'$ gives integer determinants
bounded by $2^{2K'-(1+A_0)K}+2^{K-A_0K'}=o(1)$, forcing
rationality. Take $F=\lceil A_0K+L^2\rceil$ independent fair
digits starting at $K+3$. In the finite exponent case take also
a second consecutive fair block of length
$F'=\lceil A_1 K+L^2\rceil$ starting at $K+3+F$. Both (9)
and its analogue for $\alpha'=2^F\alpha$ and $A_1$ hold at
every large depth upon choosing $A_0,A_1$ successively large.
Indeed for any fixed $t>\mu(S)$ one has $\|qS\|\gg q^{1-t}$,
and the respective multipliers of $S$ are at most $2^{2K+1}$
and $2^{2K+1+F}$. All fair positions are outside $J$.

For the first fair block put $M=2^F$, let $x_h(r)$ be bit $h$
of $0\le r<M$ (least significant first), and set
$$
 Z_r=\sum_{h=0}^{F-1}(x_h(r)-1/2)
       (a_n,(t_{n+j_i})_{0\le i\le b}),\qquad n=K+3+h
$$
with $n$ depending on $h$ in the summand. Use $e(t)=\exp(2\pi i t)$
and put
$$
 P(s,v)=M^{-1}\sum_{r=0}^{M-1} e(rs+v\cdot Z_r).
$$
By (8) the modulus of the fair product at frequency $m$ is
$|P(m\alpha,v)|$ for $v=(g,\beta_0,\ldots,\beta_b)$. Centering
$Z_r$ costs only a phase. For each fixed positive integer $a$,
$$
 M^{-1}\sum_r |Z_r|^{2a}\ll_{a,b} K^{3a}.
 \tag{10}
$$
Indeed every summand in $Z_r$ has size $O_b(K)$, and in each
coordinate moment at most $a$ distinct bit indices survive by
independence and symmetry.

For all $m\ne0$ in (6), write $s_m=m\alpha\bmod1$.
These points are separated from one another and zero by
$2^{-A_0 K}$, since the differences of indices are $\le2^K$
for large $K$. We claim
$$
 \sum_{m\ne0}\sup_{|v|_\infty\le R_H}|P(s_m,v)|^2
 \ll_b 2^{-2L^2}+\sum_{a=1}^{b+2}(K^3 R_H^2)^a .
 \tag{11}
$$
At $v=0$ use the geometric sum bound $(2M\|s_m\|)^{-1}$
and sum its square in order of increasing distance to zero.
For the difference use the elementary sampling bound
$$
 \sum_m\left|\sum_{r<M}c_r e(rs_m)\right|^2
       \ll M\sum_{r<M}|c_r|^2 .
 \tag{12}
$$
Indeed the arcs of length $1/M$ centered at the $s_m$ are
disjoint. For a polynomial $T$ as on the left, its squared
modulus at the center of each arc is at most its average on the
arc plus $2\int_{\rm arc}|T T'|$. Sum over the arcs and apply
Cauchy–Schwarz and Parseval, using $\|T'\|_2\le 2\pi M\|T\|_2$.

Now apply the fundamental theorem of calculus successively in
each coordinate to $P(s_m,R_H w)$, $w\in[-1,1]^{b+2}$, starting
from the origin. Besides its constant value at zero, this gives
one integral of a mixed derivative for each nonempty subset of
coordinates. The other coordinates are set to zero. The supremum
of the square of each integral is bounded by a constant times the
integral of the squared derivative over the corresponding full
face $[-1,1]^a$, by Cauchy–Schwarz. At each point of that face
the coefficients in (12) have magnitude at most
$M^{-1}(2\pi R_H |Z_r|)^a$. Equations (12) and (10) give
$O_b((R_H^2 K^3)^a)$ after summing over $m$. This proves (11).
The second block, when present, has the identical estimate with
$\alpha',F'$ in place of $\alpha,F$.

## 4. Filling almost all the lattice points

Fix a scaled center $c$ in $z+(1-\eta)(Z-z)$. Choose Bernoulli
probabilities $p_n\in[\eta/4,1-\eta/4]$ with
$\sum_I p_n V_n=c$, requiring all the fair digits above.
The contraction first allows probabilities in $[\eta/2,1-\eta/2]$.
Resetting the fair digits costs $O_b(K^2)$ in this mean, which
changing the probabilities on $J$ by at most $\eta/4$ can restore
by (5) and the choice of $C$.

Let $\Phi$ be the characteristic function of the unscaled
integer sum on the torus, using these independent probabilities.
Its modulus is bounded by $\exp(-c_\eta E)$ times the product
of the fair moduli, by
$|1-p+p e(t)|^2=1-4p(1-p)\sin^2(\pi t)$. Put
$$
 D_K=2^{-K}N^{-3d/2}.
$$
We separate the region $E\le AK,\ m=0$, called the central
region, from its complement. There is a fixed $c_1=c_1(b)$
such that
$$
 \int_{\rm complement} |\Phi|^2
 \ll_{\eta,b} D_K L^{c_1}(K/N)^3 .
 \tag{13}
$$
With two fair blocks the same holds for the integral of
$|\Phi|$. To see this, take $A$ sufficiently large in terms of
$\eta$ so $E>AK$ is negligible even compared with $D_K K^{-10}$.
For the rest, partition into $E\le1$ and $H/2<E\le H$ with
$H=2,4,8,\ldots$ up to $2AK$. Use the measure bound after (7)
for each $m$, the factor $O_\eta(\exp(-c_\eta H/2))$, and
(11). For two blocks apply Cauchy–Schwarz to the product over
the two blocks in the sum over $m$. The resulting bound in a
shell, in either case, is at most
$$
 D_K L^{O_b(1)} H^{d/2}e^{-c_\eta H/2}
 \left(2^{-2L^2}+\sum_{a=1}^{b+2}
       (H L^{O_b(1)}(K/N)^3)^a\right)
$$
up to constant factors. The exponential absorbs the powers of
$H$ on summing. This proves (13), uniformly in the center and cuts.

For any target $x\in\Lambda$ with
$$
 |x-c|\le r_0=N^{3/2}L^{-c_2},
 \tag{14}
$$
where $c_2$ is sufficiently large depending only on $b$, the
real part of the central contribution to its probability is
$\gg_b D_K$. Here the probability is the Fourier coefficient of
$\Phi$ at the corresponding unscaled integer target. To check
this, first discard $E>L^2$ within this region at cost $o(D_K)$
by the measure bound (6)–(7) and exponential decay. When $m=0$,
use (7) as real lifts of the torus variables. For $E\le L^2$
the scaled dual vector $u=(\gamma,(2^{l_i}\theta_i)_i)$
satisfies $|u|\le N^{-3/2}L^{O_b(1)}$. Thus
$\max_I |u\cdot V_n|\le N^{-1/2}L^{O_b(1)}$ and the sum of
absolute cubes is $o(1)$. Taylor expansion of the integrand gives
$$
 \exp\left(2\pi i u\cdot(c-x)
   -2\pi^2\sum_I p_n(1-p_n)(u\cdot V_n)^2+o(1)\right).
$$
By (14) the phase tends uniformly to zero. The real part is
positive throughout and bounded below on $|u|\le c_b N^{-3/2}$.
This ball lies in $E\le L^2,m=0$ by the definitions, and has
torus measure $\gg_b D_K$ after scaling. This proves the bound.

With two blocks the $L^1$ version of (13) is $o(D_K)$, so every
target in the contraction is attained. With just one block,
a missing target in (14) would require a Fourier coefficient
of $\Phi$ restricted to the complement of magnitude $\gg_b D_K$.
By Parseval and (13), at most
$$
 O_{\eta,b}(D_K^{-1} L^{c_1}(K/N)^3)
$$
targets in this ball are missing. Cover the contraction by
$O_b((N^2/r_0)^d)$ balls of this radius centered in it, taking
a different probability vector for each ball. The number missing
in total is
$$
 \ll_{\eta,b} 2^K N^{2d} L^{c_1+d c_2}(K/N)^3
    =o(2^K\operatorname{vol}_d Z)
$$
by (5) and sufficiently large $C$. All these choices of exponents
are independent of $\eta$.

The lattice $\Lambda$ has fundamental boxes of volume $2^{-K}$
and diameter at most $\sqrt d$. By the inball bound and convexity,
the count of lattice points in $Z$ is
$(1+o(1))2^K\operatorname{vol}_d Z$, and likewise for any fixed
central contraction. In detail, the union of the boxes centered
in the body lies between central scalings by $1\pm\sqrt d/r$
for centered inradius $r$. Letting $\eta$ decrease to zero gives
(1), including that the number of holes in $Z$ is
$o(2^K\operatorname{vol}_d Z)$.

## 5. Ternary differences and the rational bound

Write a point of (2) as $w=(1-\eta)(x_1-x_2)$ for $x_i\in Z$.
The translates $(1-\eta)x_i+\eta Z$ lie in $Z$ and differ by
the lattice vector $w$. Each contains
$(\eta^d+o(1))2^K\operatorname{vol}_d Z$ lattice points.
Since the number of holes in $Z$ is smaller than half this
quantity for large $K$, two binary sums in the respective
translates differ by $w$. Subtract the digits to obtain (2).

Finally suppose $S$ is rational with odd denominator part $q$.
As in [the rational bound](binary-sums.md), $C_n=qt_n$ is
integral and congruent to $a_n$ modulo two on $I$ and all
later positions for large $K$. Now
$q W_{i,n}=2^{l_i} C_{n+j_{i-1}}-C_{n+j_i}$. Each binary
sum is determined by the $b+2$ integer sums of $a_n$ and of
$C_{n+j_i}$ for $0\le i\le b$, each of size $O_q(N^2)$.
This proves the polynomial bound. If all weighted blocks vanish
for ternary digits, then
$\sum y_n C_n=2^{-K}\sum y_n C_{n+K}=o(1)$ is an integer and
hence zero. The current pairing must therefore be even.
