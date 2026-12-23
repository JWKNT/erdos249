# Counting projected pairs and nearby integer witnesses

Use depth $K$, start $B=K+3$, width $j=\lfloor wK\rfloor$ for fixed
$0<w<1$, and $a_n=\varphi(n)/2$ for $n\ge3$. Write
$$
 x=2^{K+2}S,\qquad s_n=\sum_{r\ge1}2^{-r}a_{n+r},\qquad
 t_i=(s_{B+i},s_{B+i+K}),\qquad 0\le i<j.
$$
A witness is an integer vector $y$ with
$$
 W(y)=\sum_i y_i\sum_{r=1}^K2^{K-r}a_{B+i+r}=0,\qquad
 F_0(y)=\sum_i y_i a_{B+i}\text{ odd}.
$$
Let $M_j$ be the least sup norm of such a witness. As in
[the one-unit theorem](one-unit.md), call a pair of integers
$(U,p)$ with $p$ odd feasible at height $H$ if a real vector of
sup norm at most $H$ satisfies
$$
 \sum_i2^i y_i=U,\qquad
 \sum_i y_i t_i=(Ux-p)(1,2^K).
 \tag{1}
$$
Call it integrally feasible if the digits can be integral. Let $R_*$
be the least feasible height. Different moments count separately
even if the corresponding vectors are negatives. All constants
below can depend on $w$.

**Counting criterion.** Each of the following counts is bounded
along some unbounded sequence of depths if and only if $S$ is
irrational:

* the number of feasible pairs at height $R_*+1$,
* the number of integrally feasible pairs at height $M_j+1$,
* the number of witnesses within sup distance one of a given
  minimizing witness, including that witness.

If $S$ is irrational all three bounds hold at the same depths,
and the third count is exactly one there for every minimizer.
Under rationality the first two counts are $\gg_q 2^j$, where
$q$ is the odd part of the reduced denominator. The third count is
asymptotic to
$$
 \boxed{\displaystyle
  \frac{3^{j+1}}{4\pi q\sqrt{\det G}},\qquad
  G=\sum_{i<j} t_i t_i^{\mathsf T},\qquad
  \sqrt{\det G}\asymp K^3 .}
 \tag{2}
$$
In fact Sections 2–5 give these rational conclusions uniformly on
any fixed range $0<cK\le j\le CK$. This includes a full arithmetic
progression of $2^{j-o(K)}$ integrally feasible moments at $M_j+1$.

## 1. Balanced depths under irrationality

Put $A=2^{(K-j)/2}/K$, $Q=2^{(K+j)/2}/K$. By the unrestricted
minimum argument in [the prescribed-scale proof](target-step.md#1-scaling-the-planar-minima),
at unbounded depths we have
$$
 \min_{(U,p)\in\mathbb Z^2\setminus\{0\}}
     \max(|U|/Q,Q|Ux-p|)\gg1,\qquad M_j\ll A.
$$
Every pair feasible at height $M_j+1$ lies in a bounded square
in these scaled coordinates by (1), $|t_i|\ll K$ and $A\to\infty$.
Their differences have norm bounded below, so there are only
$O(1)$ pairs by packing. This also covers $R_*+1\le M_j+1$.

If two different witnesses have sup distance at most one, their
difference is a nonzero ternary vector satisfying (1) with some
integers $U,p$ and height one, now without a parity requirement.
The moment cannot vanish because the largest active power of two
exceeds the sum of all lower powers. Yet this pair has scaled norm
$O(1/A)$, a contradiction. Indeed at these depths **no nonzero
ternary vector satisfies $W=0$**, since the same argument applies
to it using $s_{B+i}\equiv2^i x\pmod1$.

## 2. All small moment shifts at one more real unit

Suppose $S$ rational, so eventually $x=2a/q$ with $q$ fixed and
odd, $\gcd(a,q)=1$. There is a real vector $z$ of norm at most one
with $\sum z_i t_i=0$ and
$$
 \sum 2^i z_i\ge 2^j(1-2^{-c_1 K})
 \tag{3}
$$
for some $c_1>0$. Set the final $\lfloor\delta K\rfloor$ digits
to one for a small fixed $\delta>0$. Their two sums are
$O(\delta K^2)$. Cancel these sums on the first $3cK/4$ positions
by digits of size $O(\delta)$ using
[the two-interval estimate](one-unit.md#41-approximating-the-real-program).
Choosing $\delta$ sufficiently small gives (3).

Starting at **any** feasible pair, one extra real unit of height
therefore gives every pair
$$
 (U+u,p+2au/q),\qquad q\mid u,\qquad |u|\le 2^j(1-2^{-c_1K}),
$$
using a multiple of $z$. This proves the first count bound and
also realizes **every** such shift from a minimizing witness
integrally at height $M_j+2$ by the fixed-pair rounding theorem.
We next show what one extra integer unit already gives.

More generally the same proof at height $R_*+\delta$ gives
$\gg_q 1+\delta 2^j$ pairs for every $0\le\delta\le1$. Thus one
may replace $R_*+1$ in the criterion by $R_*+\delta_K$ even for
$\delta_K\to0$ provided $2^j\delta_K\to\infty$.
In particular, for any fixed bound on the number of projected
pairs, examples like [the three-strip enumeration](experiments/rounding.md)
would suffice at unbounded depths if
$2^j(\lceil R_*\rceil-R_*)\to\infty$. One needs only a real lift
with that much slack and a bounded list of candidates at its
ceiling. No integer obstruction at the ceiling is required.

## 3. Almost all allowed moment shifts at $M_j+1$

For rational $S$ a ternary vector $z$ with $W(z)=0$ obeys
$\sum z_i t_i=0$ for large $K$. Indeed $q s_n$ is integral on
these columns and the first sum is $O(K^2 2^{-K})$. Conversely,
any ternary vector with both sums zero has $W=0$, moment $u$
divisible by $q$ and even $F_0$, by
$a_{B+i}+s_{B+i}\equiv2^i x\pmod2$.
Thus these vectors are exactly the displacements within one unit
from any witness to another.

For some $\delta>0$, all but $O(2^j\exp(-K^\delta))$ of the
multiples $u$ of $q$ with $|u|<2^j$ are such moments.
In fact each nonexceptional moment has $2^{\Omega(K)}$ lifts
within that unit box. This gives $(1-o(1))2^{j+1}/q$ distinct
projected shifts, asymptotically the maximum possible in the box.

Here is a useful consequence of [the moment hull proof](ternary-hull.md).
For width $h=\lfloor j/2\rfloor$ and all but
$O(2^h\exp(-K^{\delta_0}))$ integers $|u_0|<2^{h-1}$, every
two-vector of norm at most $K^{7/4}$ in the coset
$$
 u_0 x(1,2^K)+\mathbb Z^2
 \tag{4}
$$
is attained by a ternary vector of moment $u_0$ on the first $h$
positions. Indeed take the hull theorem with a fixed small
$\epsilon$, for example $1/4$. Its ball around zero has radius
$\gg K^2$. The proof of its deterministic reserve condition
uses only integrality of the difference from a legal path,
which is exactly membership in (4), and the interior ball
condition, which holds uniformly at this norm. Negative moments
follow by reflection.

Write $u=u_0+2^h v$, taking the centered remainder
$-2^{h-1}\le u_0<2^{h-1}$. Discard the lower endpoint and the
exceptional remainders of (4), at the cost asserted above after
decreasing $\delta$. Put $l=j-h$. We may also discard
$|v|\ge2^l$ and those $v$ whose absolute value, written in $l$
bits, starts with at least $K^{1/4}$ consecutive ones.

Write the leading ones as digits one. Reserve the next zero
position for a final carry. Represent the remaining bits, from
low to high, by the random signed-digit algorithm of
[the scalar construction](ternary-scalar.md).
For an ordinary bit plus carry even, output zero and pass half
the sum. Otherwise output a fair sign and pass half the difference.
This is an exact expansion after the final carry. Negate the digits
if $v<0$. The random digits have conditional mean zero, so their
two sums on the upper $l$ positions have expected squared norm
$O(K^3)$ before the final carry and the leading ones. These last
digits add $O(K^{5/4})$ in norm. Thus with probability at least
$1/2$ for large $K$ the upper two sums have norm at most $K^{7/4}$.

Outside another $O(2^l e^{-c_2K})$ values of $v$, the bottom
$\lfloor l/2\rfloor$ bits of $|v|$ contain $\gg K$ disjoint pairs
of consecutive unequal bits. Indeed the nonoverlapping pairs
for uniform bits are independent and unequal with probability
$1/2$, so the binomial lower tail is exponentially small.
Each such pair requires at least one fair choice on every path:
if both bit-plus-carry sums were even the carry would stay equal
to both bits. Consequently each possible signed expansion using
the algorithm has probability at most $2^{-\Omega(K)}$. There are
$2^{\Omega(K)}$ distinct acceptable upper expansions.

The negative of each upper two-vector belongs to (4) because
$q\mid u$ and the upper moment is $2^h v$. The lower block can
therefore cancel it exactly. Distinct upper expansions produce
distinct lifts. Each discarded upper value costs at most $2^h$
moments before the divisibility restriction, proving the assertion.

## 4. A progression without exceptions at $M_j+1$

One can realize **every** multiple of $q$ in a single interval
of length $2^{j-o(K)}$ by such displacements. Let
$L=\lceil 3K\exp(-\sqrt{\ln K})\rceil$. Reserve the last $L$
positions, and in their upper portion choose disjoint pairs
$i,i+1$ with vectors
$$
 b_i=2t_i-t_{i+1}=(a_{B+i+1},a_{B+i+K+1}).
$$
Use [the shrinking-band cube lemma](cube.md#6-a-growing-number-of-arbitrary-cuts)
with scale $K$, shifts $1,K+1$ replaced by $0,K$ at indices
$B+i+1$, and an interval of length $K\exp(-\sqrt{\ln K})$
inside the reserved positions. Its endpoints divided by $K$
stay in a fixed compact subset of $(0,\infty)$. The signed subset
sums of the $b_i$ for any given signs attain every integer point
within $K^{7/4}$ of their half sum.

Choose signs $\sigma_i$ such that
$|\sum \sigma_i(t_i-b_i/2)|\ll K^{3/2}$, possible by the second
moment of fair independent signs. Start each pair at $(\sigma_i,0)$,
of total moment $u_*$ over the selected pairs, with unused reserved
positions zero. For every $0\le v<2^{j-L}$ having
$q\mid(u_*+v)$, use the random signed-digit algorithm to represent
$v$ in the first $j-L$ positions with one carry in the first
reserved position. As above there is a choice with two sums
$O(K^{3/2})$ in norm. The whole vector has integer two sums
because its moment is a multiple of $q$. Their negative is
within $O(K^{3/2})$ of $-\frac12\sum\sigma_i b_i$.
The signed subset sum lemma therefore attains that negative
by a subset of the $-\sigma_i b_i$. Switching the selected pairs
to $(-\sigma_i,\sigma_i)$ adds exactly these vectors at unchanged
moment. This realizes all the stated shifts.

## 5. Exact asymptotic count in a unit box

Write $v_i=q t_i\in\mathbb Z^2$ in this section.
Let $Z$ have independent uniform ternary entries. By Section 3
the local witness count is exactly
$3^j\Pr(\sum Z_i v_i=0)$. Fourier inversion integrates
$$
 \prod_{i<j}\frac{1+2\cos(2\pi\xi\cdot v_i)}{3}
$$
over the frequency torus $\mathbb R^2/\mathbb Z^2$. Its magnitude
is bounded by $\exp(-c_3 E(\xi))$ with
$E(\xi)=\sum_i\|\xi\cdot v_i\|_{\mathbb R/\mathbb Z}^2$,
as follows by the quadratic expansion at the integers and
compactness elsewhere.

If $E(\xi)\le(\ln K)^2/10$, then
$$
 \sum_{i<j-1}\|q\xi\cdot b_i\|_{\mathbb R/\mathbb Z}^2
 \le 10 E(\xi).
$$
Apply [the small-energy implication](cube.md#3-removing-rational-frequencies)
on the two parity bands for shifts $0,K$ at $B+i+1$,
inside the column range.
Thus $q\xi=m+O(K^{-3/2}(\ln K)^{O(1)})$ for an integer vector
$m=(m_1,m_2)$. Necessarily $m_1+2^K m_2\equiv0\pmod q$.
Otherwise $m\cdot t_i$ is at least $1/q$ from an integer for
every $i$ by $t_i\equiv 2^{i+1}a(1,2^K)/q\pmod{\mathbb Z^2}$,
and the additional error in the scalar products is $o(1)$,
contradicting the energy bound. There are exactly $q$ such
resonances $m/q$ on the torus, each translating the integrand
to itself.

The matrix $G$ has eigenvalues $\asymp K^3$ by the two-interval
estimate and Cauchy–Schwarz. Around each resonance integrate on
a ball of radius $K^{-3/2}(\ln K)^D$ for a sufficiently large
fixed $D$. The balls are disjoint, cover the low-energy region,
and the integral outside is $o(K^{-3})$. In local coordinates
$\xi=m/q+\theta$ the product is uniformly
$$
 (1+o(1))\exp\left(-\frac{4\pi^2}3 q^2\theta^{\mathsf T}G\theta\right)
$$
since the sum of fourth-power errors is $O_q(K^{-1}(\ln K)^{4D})$.
Extending the Gaussian integral to the whole plane contributes
only $o(K^{-3})$ extra by the eigenvalue bounds. The resulting
integral per resonance is $3/(4\pi q^2\sqrt{\det G})$.
Multiplication by the $q$ resonances and $3^j$ proves (2).
