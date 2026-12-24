# Odd-modulus Fourier tests on the earlier translates of one close pair

Let $X$ be a large integer. Write $a_i=\varphi(i)/2$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$P_i=\sum_{j=3}^i2^{i-j}a_j$. Write $e(t)=\exp(2\pi i t)$,
$L=\ln X$, $B=\ln L$ and
$$
 r=\lfloor B/20\rfloor,\qquad Q=3^r,\qquad
 F=\lceil\log_2(X/\sqrt Q)\rceil,\qquad
 V_n=\sum_{j=1}^{F} 2^{-j}a_{n+j}.
$$

## 1. A test with two unit coefficients

Put $b=\lfloor1.9 B\rfloor$. Select **any** two endpoints $u,u+d$
in $[2.65X,2.69X]$ with
$$
          d\ge 2L,\qquad P_u\equiv P_{u+d}\equiv0\pmod{2^b},
          \qquad |s_{u+d}-s_u|<2^b/B.                         \tag{1}
$$
Such choices are plentiful and can use just the first $F$ terms
instead of the infinite tails, as detailed below.

Fix distinct positive integer slopes $a'_1,\ldots,a'_l$.
Take any integer offsets $b_j$ and interval $I$ of integers $t$
such that $n_j(t)=a'_jt+b_j\in[2.4X,2.6X]$ on $I$ for each $j$.
For a nonzero integer vector $w$ with
$\|w\|_\infty\le Q^{1/8}$ consider
$$
 \frac1X\sup_{\beta\in\mathbb R}\left|
 \sum_{t\in I} e\left(\beta t+\sum_{j=1}^l
       w_j\frac{V_{n_j(t)+d}-V_{n_j(t)}}{Q}\right)\right|.         \tag{2}
$$
At every sufficiently large scale, one of the following holds.

* Uniformly over these choices, (2) is at most $B^{-A}$, for
  any fixed prescribed $A>0$. The threshold for $X$ can depend
  on $A$ and the slopes.
* The **selected** pair gives
  $$
  P_{u+d}-P_u\equiv2^{m-1}\pmod{2^m},\qquad
  b<m\le u-\lceil2.4X\rceil,\qquad
  2^{-m}|s_{u+d}-s_u|<1/(2B).
  $$

The [pairing sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths $K\in[X,1.05X]$ with $u-K$ prime $3\bmod4$
and $a_{u+d-K}$ even. Thus the second alternative gives a genuine
two-position midpoint at odd pairing. Under rationality (1) implies
equal tails and all the indicated bits equal for large $X$, by
the [tail congruence](pair-split.md#2-when-the-equality-persists).
An excess in (2) at unbounded scales would prove irrationality.
We have no such lower bound. The test works at normalized frequencies
of order $X/Q$ already with one slope and $w=1$, and needs no
denominator of a putative rational sum.

To make the selection, use the [block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
on the translated interval. All but $o(X)$ endpoints have $2^b\mid P_i$
by divisibility of the preceding $b$ half-totients including $a_i$.
Group them by $\lfloor 2B V_i/2^b\rfloor$. The true tails differ
from $V_i$ by $O(\sqrt Q)=o(2^b/B)$, so each bin works.
There are $O(XB/2^b)$ bins. Pair within each bin until no pair
at distance $\ge2L$ remains. This leaves at most
$O(XLB/2^b)=o(X)$ indices unmatched. In particular all these
pairs can be selected without any earlier labels beyond $b$ bits.

## 2. Integer trajectories

Suppose the second alternative fails. For $N=\lceil2.4X\rceil$ we
then have $2^{u-N}\mid P_{u+d}-P_u$. Write $\Delta_n=s_{n+d}-s_n$.
Since $P_i+s_i=2^i(S/2-3/8)$, at every $N\le n\le2.61X$ we have
$$
                  \Delta_n\equiv 2^{n-u}\Delta_u\pmod1.
$$
The right side is exponentially small in $X$. Consequently the
nearest integers $C_n$ to $\Delta_n$ satisfy exactly
$$
                C_n=2 C_{n-1}+a_n-a_{n+d}                     \tag{3}
$$
on this interval, by rounding the same relation for $\Delta_n$.
Extend the trajectory over $[2X,4X]$ in $\mathbb Z_3$, using (3)
also backwards since two is a unit.

Two estimates are needed. First, uniformly for $2L\le d\le X$
and every initial state in $\mathbb Z_3$,
$$
         \#\{n\in[2X,4X]:v_3(C_n)>r/8\}\ll_A XB^{-A}           \tag{4}
$$
for every fixed $A$. This is [the two translated increments
bound](valuation-moments.md#5-two-translated-increments) with
scale $2X$, $p=3$, both multipliers units and moment order larger
than $2A+2$. Second,
$$
        \#\{n\in[2X,5X]:3^r\nmid a_n\}\ll X\exp(-0.3B).       \tag{5}
$$
Indeed count distinct prime factors $p\equiv1\bmod3$ between
$\exp(B^2)$ and $X^{1/(4J)}$, with $J$ the least even integer
$\ge100B$. Their count $v(n)$ is at most $v_3(a_n)$. By the
[Bonferroni estimate and prime reciprocal sum](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
with no primality restriction, weighting each hit by $\exp(-2)$,
$$
  \sum_n \exp(-2v(n))
  \ll X\exp\big(-(1-\exp(-2))(B/2-O(\ln B))\big)+Xe^{-10B}.
$$
The same proof uses the next model term at order $J+1$ and rounding
cost $O((J+1)X^{1/4})$. Multiplying by $\exp(2r)$ proves (5).

## 3. Rotation at powers of three

Put $H=2\cdot3^{r-1}$. For any coefficients $c_j\in\mathbb Z_3$
with at least one $v_3(c_j)\le r/4$, uniformly in $\beta$,
$$
 \frac1H\left|\sum_{v=0}^{H-1}e\left(\beta v+
               Q^{-1}\sum_j c_j2^{a'_jv}\right)\right|
                     \ll 3^{-c r}                              \tag{6}
$$
for some $c>0$ depending on the slopes. In phases reduce the
$3$-adic quantities modulo $Q$ first.

The order of $2$ modulo $Q$ is $H$, by
$v_3(4^m-1)=1+v_3(m)$ for positive $m$ (binomial expansion).
For $\beta=k/H$ expand the square of the normalized sum and group
by the cyclic difference $h$ of the two indices. Taking absolute
values gives an average over $h\bmod H$ of the absolute normalized
complete sums on units $z\bmod Q$ of
$$
                  e(P_h(z)/Q),\qquad
         P_h(z)=\sum_j c_j(2^{a'_jh}-1)z^{a'_j}.
$$
Outside a fraction $O(3^{-r/8})$ of differences,
$h\ne0$ and $v_3(h)\le r/8$, using representatives in $[0,H)$.
For such $h$, some coefficient of $P'_h$ has valuation
$\le3r/8+O(1)$ by distinctness of the slopes and the same
binomial identity.

Write $s=\lceil r/2\rceil$. Sum first over the lifts of a unit
modulo $3^s$. The linear Taylor expansion modulo $Q$ gives zero
unless $3^{r-s}\mid P'_h(z)$. Put $a=\max_j a'_j$ and
$\nu=\lfloor r/(16a)\rfloor$. There are fewer than $a$ classes
modulo $3^\nu$ containing such solutions. Indeed, with $a$ solutions
in distinct classes, Lagrange interpolation of the polynomial of
degree at most $a-1$ forces all coefficients to have valuation
at least $r-s-(a-1)\nu>3r/8+O(1)$ for large $r$, since each
denominator is a product of $a-1$ differences. The surviving
fraction is $O_a(3^{-\nu})$. This proves (6) for the discrete
frequencies after taking square roots. For real $\beta$, expand
$e(\beta v)$ on $0\le v<H$ in those discrete frequencies.
The sum of absolute coefficients is $O(\ln(2H))$ by the geometric
sum bound and is absorbed by decreasing $c$.

## 4. Applying the estimate

Replace the $V$ differences in (2) by $C_{n_j(t)}$. The error
is $O_l(Q^{-3/8})$ by Section 2 and the truncation bound.
Average the sum over forward shifts of $t$ by $0\le v<H$,
with boundary error $O(H/X)$. All shifted arguments are within
the trajectory interval for large $X$. Except at
$O_A(X B^{-A}+X H e^{-0.3B})$ starting positions $t$, (4)
holds in the sense $v_3(C_{n_j(t)})\le r/8$ for all $j$,
and every intervening increment in (3) vanishes modulo $Q$
by (5). Here we use injectivity of each affine argument and
a union bound over $O(H)$ translated arguments. Then
$$
      C_{n_j(t+v)}\equiv 2^{a'_j v} C_{n_j(t)}\pmod Q .
$$
Apply (6) with $c_j=w_j C_{n_j(t)}$. Since
$H\le\exp((\ln3)B/20)$, taking (4) with a larger exponent
gives the first alternative of Section 1.

In particular the same bound without any dichotomy holds for
the integer quantities $P_{n+d}-P_n$ or
$P_{n+d}-2^dP_n=2^d s_n-s_{n+d}$ in place of the $V$ difference,
uniformly for $2L\le d\le X$ and arguments within the ranges
of (4) and (5). The recurrences in these cases have two
$3$-adic unit coefficients, and the same proof applies directly.
This last identity involves an exponentially large multiplier
on one real tail. It does not give unconditional cancellation
for the unit difference (2).

## 5. A single-tail consequence without the choice of gap

Define $D_B=\operatorname{lcm}(1,\ldots,\lfloor\sqrt B\rfloor)$.
If $S$ is rational, (2) also holds with bound $B^{-A}$ for
$D_B V_{n_j(t)}$ in place of $V_{n_j(t)+d}-V_{n_j(t)}$,
with no condition (1). This is a predetermined frequency,
independent of the denominator, of normalized size
$X D_B/Q=X(\ln X)^{-(\ln3)/20+o(1)}$ for $w=1$.

Indeed write $q$ for the odd part of the reduced denominator.
Eventually $q\mid D_B$ and $q s_n$ is integral, with recurrence
$q s_n=2q s_{n-1}-q a_n$. If $3\mid q$ these integers are units at three,
since the denominator of $s_n$ is exactly $q$. Otherwise use the
[single-increment valuation bound](valuation-moments.md)
in (4). For $C_n=D_B s_n$ the additional valuation is at most
$O(\ln B)$, absorbed by using threshold $r/16$ in the single-
increment bound. The multiplicative factor $D_B$ in the truncation
error is harmless since $\ln D_B\le\sqrt B\ln B=o(B)$.
All other estimates apply unchanged.

For the actual prefix $P_n$ alone the same Fourier bound at $w/Q$
holds unconditionally by the single-increment result. This
illustrates the remaining issue. A trajectory whose states are
integer residues rotates on the long stretches where the totient
increment vanishes. The real trajectory modulo $Q$ need not lie
on any such finite orbit.

## 6. Polynomial twists

In all the bounds one can replace $\beta t$ by **any real
polynomial in $t$ of bounded degree**. To justify the uniformity,
strengthen (6) to intervals inside $[0,H)$, still with denominator
$H$ outside the sum. Allow some coefficient to have valuation
at most $\theta r$ for any fixed $0<\theta<1/2$. For linear
twists the same proof works with the exceptional shifts
$v_3(h)>(1/2-\theta)r/4$ and
$\nu=\lfloor(1/2-\theta)r/(4a)\rfloor$. The Fourier expansion
at the end includes the interval indicator and its normalized
coefficient sum is still $O(\ln(2H))$.

Induct on the degree, keeping the assertion for every such
$\theta$. Square the normalized sum, group by ordinary signed
differences $h$ and take absolute values. Each inner sum is
over an interval with a polynomial of one degree less. The
coefficient of $2^{a'_j v}$ changes to
$c_j(2^{a'_jh}-1)$, with negative exponents interpreted in
$\mathbb Z_3$. Except for $h=0$ and shifts with
$v_3(h)>(1/2-\theta)r/4$, the same selected coefficient has
valuation at most $\theta' r$ with
$\theta'=(\theta+1/2)/2<1/2$, for large $r$. The exceptional
fraction is exponentially small in $r$. The induction bound
on every other inner sum, followed by a square root, gives
(6) with another positive $c$. Substitution of $t+v$ into
the original polynomial preserves its degree bound, so the
sliding average in Section 4 completes the extension.
