# Ternary witnesses with several separately cancelled blocks

Fix an arbitrary positive integer $d$ and any $\epsilon>0$. Write
$K=dH$, $B=K+3$, $a_n=\varphi(n)/2$ and $F_j(y)=\sum_n y_n a_{n+j}$.
Consider the $d$ equations
$$
 W_i(y)=\sum_{j=1}^H 2^{H-j} F_{iH+j}(y)=0
 \qquad(0\le i<d).
 \tag{1}
$$

**Theorem.** The sum $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is irrational
if and only if there are unbounded multiples $K$ of $d$ with a vector
$y_n\in\{-1,0,1\}$ supported in
$$
 K+3\le n\le (2+\epsilon)K
$$
satisfying (1) and $F_0(y)$ odd. The forward implication works along
a fixed bounded-gap progression of depths depending on $d,\epsilon$,
in the sense of infinitely many members of that progression.

The weighted sum of (1) with weights $2^{K-(i+1)H}$ gives the
[single equation](ternary-scalar.md). Thus the reverse implication
is immediate. One may let $d$ tend to infinity and $\epsilon$ to zero
along a subsequence by diagonal selection. The [quantitative argument](growing-blocks.md)
gives $d\asymp\log K/\log\log K$. Reaching $d=K$ remains open.

## 1. Endpoint adjustments

We extend the two-dimensional construction of
[ternary-scalar.md](ternary-scalar.md) to $d+1$ dimensions. Use the same
notation $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$, $z_n=(a_n+s_n)/2$ and
$D u$ for forward translation of the indices of a vector by one.
We will find a set $\mathcal M$ with disjoint pairs $\{m-1,m\}$ in
$(B+K,(2+\epsilon)K]$ such that, writing
$$
 v_m=(a_{m+iH})_{0\le i\le d},
$$
for any signs $\epsilon_m=\pm1$ the subset sums of $-\epsilon_m v_m$
contain all integer points within distance $c K^2$ of their half sum.
Here $c>0$ may depend on $d,\epsilon$, as may every implied constant below.

To see why this suffices, at these pairs put digits $(\epsilon_m,0)$,
choosing the signs to make
$$
 \left|\sum_{m\in\mathcal M}\epsilon_m
 \left((s_{m-1+iH})_{0\le i\le d}-v_m/2\right)\right|=O(K).
$$
As in [Section 2 of the single-equation proof](ternary-scalar.md#2-a-choice-of-signed-digits-with-two-exact-corrections),
move along dependences, leaving at most $d+1$ signs to round.
If $S$ is irrational, [Section 4 of that proof](ternary-scalar.md#4-only-k-free-digits-are-needed-at-unbounded-depths)
gives, at unbounded depths on the progression, signed digits in
$[B,B+K]$ whose addition gives
$$
 2\sum y_n z_n=2k+1+\tau,\qquad |\tau|=O(K2^{-K})
$$
and whose contribution to $\sum y_n(s_{n+iH})_{0\le i\le d}$ has
norm $O(K^{3/2})$. The same conditional-mean-zero digit argument
applies to vectors of any fixed dimension. All other digits are zero.

Set $x_0=F_0(y)-(2k+1)$ and $x_{i+1}=2^H x_i+W_i(y)$.
Since $W_i(y)=\sum y_n(2^H s_{n+iH}-s_{n+(i+1)H})$,
$$
 x_i=-\sum_n y_n s_{n+iH}+2^{iH}\tau\quad (0\le i\le d).
$$
These integers lie jointly within $O(K^{3/2})$ of the required half
sum. Choose the subset realizing $(x_i)$ and set $u_{m-1}=-\epsilon_m$
there, zero elsewhere. We have $F_{iH+1}(u)=x_i$. Replacing $y$ by
$y+2u-Du$ changes selected pairs to $(-\epsilon_m,\epsilon_m)$,
makes $F_0$ odd and adds $2^H x_i-x_{i+1}$ to each $W_i$.
Thus all equations hold.

## 2. The dilation bands

We may assume $0<\epsilon<1/2$. We construct the set of indices used
for the subset sums and bound the energy of any linear combination
$$
 L_m=\sum_{i=0}^d \theta_i a_{m+iH}.
$$
Use $|\cdot|_*$ either for absolute value throughout or for distance
to the nearest integer throughout.

Define
$$
 P(x)=\prod_{0\le i<j\le d}(x^{j-i}-1),\qquad D_0=\deg P.
$$
Choose a fixed odd prime $p>\max(D_0,d+1)$, and a sufficiently large
positive multiple $R$ of $p$. Take
$$
 \mathcal R=\{R+j,pR+j:1\le j\le d+1\},\qquad
 A=2\operatorname{lcm}_{r\in\mathcal R} r .
$$
In particular $p\nmid A$. Write $H=A l$ and $K=d A l$, where $l$
will run in a fixed residue class coprime to $p$.
Take all even $m$ in the open band $((2+\epsilon/5)K,(2+3\epsilon/5)K)$
and all odd $m$ in $((2+4\epsilon/5)K,(2+9\epsilon/10)K)$ as
$\mathcal M$. This gives disjoint pairs as required for large $K$.

Let $h_b(n)=\varphi(bn)/\varphi(n)$, a positive integer for all
positive $b,n$. Its formula is
$$
 h_b(n)=\prod_{q^e\parallel b}q^{e-1}
 (q-1+\mathbf1_{q\mid n}),\qquad
 J(n)=\prod_{q\mid A}(q-1+\mathbf1_{q\mid n}),
$$
with products over primes. For $r\in\mathcal R$, put $b=A/r$.
Then $J(n+i r l)/h_b(n+i r l)$ is independent of $i$: the only
uncancelled nonconstant factors have prime $q\mid A$, $q\nmid b$,
so $q\mid r$. Moreover $A J(n)/h_b(n)$ is an integer bounded
in terms of $A$. Consequently, for
$$
 f_i(n)=A J(n)\theta_i a_n,
$$
we have the exact identity
$$
 \sum_{i=0}^d f_i(n+i r l)=\frac{A J(n)}{h_b(n)} L_{bn}.
 \tag{2}
$$
The multiplier being integral is essential for the distance-modulo-one
version. We only use this identity at indices $bn$ in the even band.

## 3. Eliminating the other coordinates

Let $U$ denote translation of an argument by $l$. In (2) take
$r=R+j$, $j=1,\ldots,d+1$. The matrix acting on the sequences
$g_i(n)=f_i(n+iR l)$ has entries $U^{ij}$. Its determinant is
a monomial times $P(U)$ up to sign, by the Vandermonde identity.
Multiply by the adjugate, remove the monomial by translating back,
and write $C_d$ for a bound on the finitely many shifts used, in
units of $l$. For each $i$ this expresses
$$
 P(U)f_i(n+iR l)
$$
as an integral combination of translates of the right sides in (2),
at arguments $n+hl$ with $|h|\le C_d$. The same calculation for
$r=pR+j$ expresses $P(U)f_i(n'+i pR l)$ in the second group.

Here are the interval details for using these expressions. Let $n$
run over integers in
$$
 \mathcal I=[(2+0.35\epsilon)dR l,(2+0.45\epsilon)dR l].
$$
We can use the first calculation at $n+hl$ and the second at
$pn+hl$ for any fixed bounded list of integers $h$ depending on
$d,p$ alone. Indeed
$$
 \frac{(A/(R+j))(n+hl)}{K}=\frac{n/(dR l)+h/(dR)}{1+j/R},
$$
and the second ratio replaces $R,n$ by $pR,pn$. Both lie in the
even band after taking $R$ sufficiently large. The indices are even
since $A/r$ is even. All further shifts below depend only on $d,p$,
and the chosen $R$ can accommodate them and the adjugate shifts.

Fix $i$ and write $x=n+iR l$. We now have control of $P(U)f_i(x)$.
We also control $P(U^p)f_i(px)$, where $U^p$ advances the argument
$px$ by $pl$, since $P(z)$ divides $P(z^p)$ in $\mathbb Z[z]$.
But $J(px)=J(x)$ and $a_{px}=h_p(x)a_x$. Subtracting $p-1$ times
the first expression from the second controls
$$
 \sum_{j=0}^{D_0} P_j\mathbf1_{p\mid x+jl}\, f_i(x+jl),
 \qquad P(z)=\sum_j P_j z^j .
$$
More explicitly, every controlled expression is an integral combination
of boundedly many $L_m$ with bounded integer coefficients and $m$
affine in $n$ with nonzero slope. For $p\mid x$ only $j=0$ survives,
since $p\nmid l$ and $p>D_0$. We have $P_0=\pm1$, so this controls
$f_i(x)$ at multiples of $p$.

We only need the multiples of $p$. Set $x=pt$, so
$f_i(x)=A J(t)h_p(t)\theta_i a_t$. Take
$$
 C_*=A p(p-1)\prod_{q\mid A,\ q\ {\rm prime}} q(q-1).
$$
Then $C_*/(A J(t)h_p(t))$ is a bounded positive integer. Multiply
by this factor, square and sum over $t$. Every affine index of
an $L_m$ is used a bounded number of times, since each affine
function has nonzero slope and we have only a bounded list. Thus
$$
 \sum_{t\in(\mathcal I+iR l)/p}|C_*\theta_i a_t|_*^2
 \ll \sum_{m\in\mathcal M}|L_m|_*^2
 \qquad(0\le i\le d).
 \tag{3}
$$
All constants so far are independent of $l$ coprime to $p$.

## 4. Ruling out a fixed residual denominator

The real version of (3) yields
$\sum_m v_m v_m^{\mathsf T}\asymp K^3 I$ as quadratic forms.
Each interval on the left has length comparable to $K$ and positive
endpoints comparable to $K$. The mean of $1-\varphi(n)/n$ is at
most $\sum_{q\text{ prime}} q^{-2}+o(1)<1$ by the divisor count,
so the squared totients have sum $\gg K^3$ there.

Now use distance modulo one and take $\theta_i\in[-1/2,1/2]$.
If $\sum_m \|L_m\|^2\le\log^2 K$, the prime argument of
[Section 1.2](ternary-scalar.md#12-the-only-small-fourier-frequencies-are-near-zero)
on each interval in (3) shows that
$$
 \theta_i=b_i/C_*+O(K^{-3/2}\log^3 K),\qquad b_i\in\mathbb Z .
$$
Indeed only an interval of length and endpoints comparable to $K$
is needed there, and the constants in the energy bound are fixed.

Choose $d$ distinct fixed primes $r_1,\dots,r_d\equiv1\pmod{2C_*}$
larger than $A,d,p$, using the prime number theorem in fixed
progressions. Take $l\equiv1\pmod{p r_1\cdots r_d}$. This fixes a
bounded-gap progression of $K$. For each $i$ choose $m$ in the odd
band so that $m+iH$ is prime and is $-1\bmod 2C_*$. For the $d$
other $j$, require $m+jH$ divisible by a separate $r_k$.
These conditions on $m+iH$ form one reduced residue class modulo
$2C_*\prod r_k$: each difference $(i-j)H$ is a unit modulo $r_k$.
Also $H$ is even. The prime number theorem supplies $\gg K/\log K$
such positions uniformly over the finitely many possible classes.
At them $a_{m+iH}\equiv-1\bmod C_*$, and every other $a_{m+jH}$
is a multiple of $C_*$ because of its assigned prime factor.
If $C_*\nmid b_i$, each $\|L_m\|$ here is at least $1/(2C_*)$
for large $K$, a contradiction. This proves that all coordinates
are within $O(K^{-3/2}\log^3 K)$ of zero. There is now no wrapping
modulo one, and the real quadratic form bound gives
$|\theta|\ll K^{-3/2}\log K$.

Finally repeat [Section 1.3 of the subset sum proof](ternary-scalar.md#13-exact-integer-adjustment)
in dimension $d+1$. For clarity, the same adjusted Bernoulli
probabilities lie between $1/4$ and $3/4$ for targets at distance
$\le cK^2$ from the half sum. Outside the energy bound the integral
is $O(\exp(-c'\log^2 K))$. Inside, the Taylor error is uniformly
$O(K^{-1/2}\log^3 K)$ and the real part is nonnegative, bounded
below on a ball of radius $c''K^{-3/2}$. Its volume is
$\gg K^{-3(d+1)/2}$ since $d$ is fixed. This proves the required
subset sum statement and hence the theorem.
