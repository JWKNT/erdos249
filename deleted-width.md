# Odd pairings at geometric depths and after deleting prime powers

Use the widths $m_H,m_1,m_{\rm cuts}$ of
[the width theorem](width-rate.md#1-which-widths-are-measured).
Write $m(x,K)$ for any one of them at depth $K$, using the
coefficient sequence of the specified series $x$. We use base-two
logarithms except for $\ln$. Write
$$
 S=\sum_{n\ge1}\varphi(n)2^{-n}.
$$

## 1. A test for the full series on any geometric sequence

Let $K_i$ be a strictly increasing sequence of positive integers
with $R=\limsup_i K_{i+1}/K_i<\infty$. Then
$$
 \boxed{\quad S\text{ irrational}
 \quad\Longleftrightarrow\quad
 \liminf_i\frac{m(S,K_i)}{K_i}\le 2R-1.\quad}
 \tag{1}
$$
For example, at the depths $K=3^r$ it suffices to look for
width $(5+o(1))K$ along a subsequence. At any depths with ratios
tending to one, including the squares, the bound is $(1+o(1))K$.
This extends the bounded-gap freedom in the choice of depths.
The widths here involve a binary weighted cancellation on each
block, with an odd current pairing.

We will also give an exact test by alternating two deleted series,
and bounds on both limiting widths for a single deleted series.
The proofs use a finite converse to the construction of short
witnesses.

### 1.1. The finite converse

For clarity write $x=\sum_{n\ge1}u_n2^{-n}$ with $u_n=\varphi(n)$,
or with the terms at 1 and any subset of the positive powers of
one fixed odd prime removed. For $n\ge3$ put
$$
 a_n=u_n/2,\qquad s_n=\sum_{h\ge1}2^{-h}a_{n+h},\qquad
 F_j(y)=\sum_n y_n a_{n+j},\qquad
 W_{i,j}=\sum_{i<h\le j}2^{j-h}F_h .
$$
Positions start at $B=K+3$. The width $m_H$ permits integral
digits bounded by $H_K\ge1$ with $\log H_K=o(K)$, requiring
$F_0$ odd and $W_{0,K}=0$. The width $m_1$ takes $H_K=1$.
For $m_{\rm cuts}$ use ternary digits and require that every
partition $0=j_0<\cdots<j_b=K$ with
$b\le(1/2-\epsilon)\log\ln K$ for fixed $0<\epsilon<1/2$ has
its own odd witness with $W_{j_{i-1},j_i}=0$ at every cut.
As usual an impossible width is infinite.

Fix $A>1$. At every sufficiently large $K$, either
$$
 m_{\rm cuts}(x,K)\le (A+o(1))K,
 \tag{2}
$$
or there is an odd $d\le2^K$, $d\ge1$, such that
$$
 \|d2^{K+1}x\|<2^{-AK}.
 \tag{3}
$$
The error in (2) tends to zero uniformly in $K$ for the fixed $A$.

Here is a verification including the effect of the deletions.
By pigeonhole take a reduced $a/q$, $1\le q\le2^{\lceil AK\rceil}$
with $|q2^{K+1}x-a|<2^{-\lceil AK\rceil}$. In the absence of (3)
either $q$ is even or $q>2^K$. Thus the grid modulo one with
denominator $q$ reaches $1/2$ to within $2^{-K}$. Put
$n_0=\lceil\log q\rceil$ and $L=K\exp(-\tfrac12\sqrt{\ln K})$.

For each partition we need disjoint pairs $\{m-1,m\}$ in
$[B+n_0+L,B+n_0+2L]$ with the subset sum conclusion of
[the cube lemma](cube.md#61-size-of-the-cube-and-the-prime-progressions)
for $v_m=(a_{m+j_i})_{0\le i\le b}$. Remove from the possible
positions $m$ all those with $m+j_i$ a deleted power for some $i$.
There are $O_A(b+1)$ such points, since every argument lies between
$K$ and $(A+5)K$ and the powers have ratio at least three. The
remaining interval has a subinterval of length $\gg_A L/(b+1)$,
which exceeds $K\exp(-\sqrt{\ln K})+4$ for large $K$. Apply the
original cube lemma inside this subinterval, leaving a unit margin
at both ends. Its scaled endpoints stay in a fixed compact subset
of $(0,\infty)$ and the $v_m$ agree exactly with the undeleted
vectors. For any signs $\sigma_m$, the subset sums of
$-\sigma_m v_m$ contain all integer vectors within Euclidean
distance $K^{7/4}$ of their half sum. The tails $s_n$ themselves
need no preservation.

To see the correction explicitly, let $t_n=(s_{n+j_i})_i$.
Initialize each pair at $(\sigma_m,0)$ with signs satisfying
$$
 \left|\sum_m\sigma_m(t_{m-1}-v_m/2)\right|
   \ll_A\sqrt{b+1}\,K^{3/2},
$$
by the mean square over independent fair signs. Write
$U=\sum_{n\ge B}2^{n-B}y_n$. Choose the low part in $[0,q)$
so that, including the initialized high digits, $Ua/q$ hits
the grid point near $1/2$. Encode the low part in $n_0$ signed
binary digits and one final carry. As in
[the signed digit proof](cube.md#5-one-adjustment-for-each-cut),
choose either sign fairly when an incoming carry plus the bit is
odd, and zero otherwise, passing half the remainder onward. The
digits before the final carry have conditional mean zero, so their
contribution to $\sum_n y_n t_n$ can be kept within
$O_A(\sqrt{b+1}\,K^{3/2})$ by the second moment. The final carry
costs $O_A(\sqrt{b+1}\,K)$. Since $|U|\le q2^{2L+O(1)}$, we have
$$
 2^{K+2}Ux=h+\tau,\qquad h\text{ odd},\qquad
 |\tau|\ll 2^{-K}+2^{2L-\lceil AK\rceil}=O(2^{-K}).
$$
Indeed the high digits only enlarge the approximation error by
the indicated factor after division by $q$.

Since $a_n+s_n\equiv2^{n-1}x\pmod2$ for $n\ge4$, the number
$z=\tau-\sum_n y_n s_n$ is integral and $z\equiv F_0(y)-h\bmod 2$.
By the recurrence for $s_n$, the vector
$-\sum_n y_n t_n+(2^{j_i}\tau)_i$ has entries
$2^{j_i}z+W_{0,j_i}(y)$, hence is integral. The bounds
just proved put it within $o(K^{7/4})$ of the requisite half sum.
For a subset realizing this vector define $w_{m-1}=-\sigma_m$
on its pairs and zero otherwise. If $D$ translates digit positions
forward by one, $y+2w-Dw$ switches these pairs to
$(-\sigma_m,\sigma_m)$. Its current value is odd because
$F_1(w)=z\equiv F_0(y)-h\bmod 2$, and its new $W_{0,j_i}$ equals
$W_{0,j_i}(y)+2^{j_i}F_1(w)-F_{j_i+1}(w)=0$. Thus each block
vanishes, proving (2) with width at most $\lceil AK\rceil+2L+O(1)$.

### 1.2. Consecutive determinants

If the liminf in (1) exceeds $2R-1$, choose $A$ strictly between
them. Since $m\le m_{\rm cuts}$, at every sufficiently large $i$
we get (3) with odd $d_i$ and a nearest integer $h_i$ for $x=S$.
Writing $K=K_i$ and $K'=K_{i+1}$ yields
$$
 |2^{K'-K}d_{i+1}h_i-d_i h_{i+1}|
 \le 2^{2K'-(1+A)K}+2^{K-AK'}=o(1).
$$
The integer on the left vanishes eventually, so the fractions
$h_i/(2^{K_i+1}d_i)$ are eventually constant and converge to $S$.
Conversely if $x$ is rational then at large $K$ no such width
can be $O(K)$. Indeed any witness of width $m=O(K)$ would yield
$$
 2^{K+2}Ux=h+2^{-K}\sum_n y_n s_{n+K},
 \qquad h\text{ odd},\qquad
 \left|\sum_n y_n s_{n+K}\right|\ll H_K K^2.
 \tag{4}
$$
This follows from the same congruence and $W_{0,K}=0$. Multiplying
by the odd part of the denominator of $x$ makes the left side even
integral for large $K$, which is impossible. This proves (1).

## 2. Exponents for the deleted series

Fix an odd prime $p$ and delete at 1 and at powers
$N=p^r$ with $r$ in an infinite arithmetic progression of positive
integers with step $l$. Write $P=p^l$, so successive deleted powers
have ratio $P$. Denote the series by $C$, put $D=S-C$, and write
$D_N$ for its truncation through the deleted power $N$. We have
$$
 D-D_N\ll_P N2^{-PN}.
 \tag{5}
$$
Also the reduced denominator of $D_N$ is exactly $2^{N-c}$ for
large $N$, with $c=v_2(p-1)$, by the last term
$\varphi(N)=(p-1)N/p$. The following statements use any of the
three widths.
$$
\begin{array}{c|cc}
 & \liminf_K m(C,K)/K & \limsup_K m(C,K)/K\\ \hline
 S\text{ rational} & 0 & P-1\\
 S\text{ Liouville} & 0 & \ge P-1\\
 S\text{ algebraic irrational} & \ge 1/2 & \le 2
\end{array}
\tag{6}
$$

We use the two formulas of [the width theorem](width-rate.md)
with $S$ replaced by $C$. In its notation the limits are
$1/\lambda(C)-1$ and $\rho(C)$, where
$$
 \lambda(C)=\limsup_{q\to\infty}
 \frac{\min(v_2(q),-\log|qC-a|)}{\log q},
 \qquad
 \rho(C)=\limsup_{K\to\infty}\frac1K
     \max_{1\le d\le2^K,\ d\text{ odd}}(-\log\|d2^{K+1}C\|).
$$
In $\lambda$ take all reduced $a/q$ with $q$ even. For the upper
limit the sufficient width proof uses exactly (2)–(3), and the
necessary width proof uses (4). For the lower limit the construction
in [Section 3](width-rate.md#3-recovering-ternary-witnesses-with-arbitrary-cuts)
takes correcting pairs in $[J+L'/4,J+L'/2]$, where
$J=\log q$, $T=\min(v_2(q),-\log|qC-a|)$, $T\le J\le3T$,
$L'=T\exp(-\tfrac12\sqrt{\ln T})$ and $K=\lfloor T-L'\rfloor$.
This interval also has endpoints comparable to $K$ and after
removing the same $O(b+1)$ points has a subinterval wide enough
for the cube lemma. The exact correction just proved applies,
using the low part modulo $q/2^{K+1}$ to hit the half-grid point
exactly for the rational $a/q$. The even modulus, odd numerator,
and the error $O(2^{-K-L'/2})$ follow as in that section. All
remaining arguments of the width theorem involve only (4) and
rational approximations, and so apply without change.

### 2.1. Rational or Liouville $S$

If $S$ is rational with odd denominator part $b$, then $S-D_N$
has reduced denominator with odd part at most $b$ and two-part
$2^{N-c}$ for all large $N$. Equation (5) gives $\lambda(C)=1$.
At depth $K=N$, the odd multiplier $b$ gives
$\|b2^{N+1}C\|\ll_{P,b}N2^{-(P-1)N}$. In fact any witness of
width $m=O(N)$ at this depth must have
$$
 m\ge(P-1)N-o(N).
 \tag{7}
$$
Multiply (4) by $b$ and use the last bound with
$|U|\le 2^m H_N$ to get (7).

For the matching upper bound on $\rho$, write $u=K+1$ and take
the first deleted power $M>u+c$. Then $M\le P(u+c)$ for large
$K$, and $2^uD_{M/P}$ is integral. For every odd $d\le 2^K$,
$b d 2^u C$ differs from an integer minus
$b d\varphi(M)2^{u-M}$ by $O_{P,b}(M2^{2u-PM})$.
That dyadic term has distance at least $2^{u+c-M}$ from the
integers by its odd reduced numerator, and the error is
$o(2^{u+c-M})$ since $P\ge3$. Using $\|bt\|\le b\|t\|$
gives $\rho(C)\le P-1$.

For Liouville $S$, choose reduced approximants $a/q$ with
$|S-a/q|<q^{-A}$ along a sequence with $q,A\to\infty$.
Choose the largest deleted power $N$ with $PN\le A\log q$.
Then $N/\log q\to\infty$. The approximant $a/q-D_N$ to $C$
has error $O_P(N2^{-PN})$ and reduced denominator between
$2^{N-c}$ and $q2^N$, with two-part exactly $2^{N-c}$ for
large $N$. Thus $\lambda(C)=1$. Taking $K=N$ and $d$ the odd
part of $q$ gives $\rho(C)\ge P-1$ by the same error estimate.

### 2.2. Algebraic irrational $S$

There is a uniform restriction on the relevant odd multipliers.
For every fixed $\eta>0$, sufficiently large $u$ and odd
$1\le d\le 2^u$, put $v=\log d$. Then
$$
 \|d2^u C\|> 2^{-2v-\eta u}.
 \tag{8}
$$
Indeed suppose the reverse bound holds infinitely often. Let $a$
be a nearest integer, $q=d2^u$, $0<\delta<\eta/4$, and let $N$
be the smallest deleted power greater than $(1+\delta)u$.
Then $N/P\le(1+\delta)u$. Put
$E=|S-a/q-D_N|$. By (5)
$$
 E\ll_P 2^{-u-3v-\eta u}+N2^{-PN}.
 \tag{9}
$$

If $N\le u+v+\delta u$, the denominator of $a/q+D_N$ divides
$d2^N$. [Ridout's theorem](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=14)
in the form used in [the deleted sum argument](deleted-powers.md#3-transferring-lower-bounds)
gives $E\gg_{S,\epsilon'}2^{-N-2v-\epsilon'(N+v)}$ for each
$\epsilon'>0$. The first exponent in (9) exceeds $N+2v$ in
absolute size by at least $(\eta-\delta)u$ and
$PN-(N+2v)\ge 2\delta u$. Taking $\epsilon'$ sufficiently
small yields a contradiction.

If $N>u+v+\delta u$, form the integer vector
$$
 x_1=d2^N,\qquad x_2=a2^{N-u}+d2^N D_{N/P},
 \qquad x_3=d\varphi(N).
$$
Apply [the Subspace Theorem, Adamczewski and Bell, Theorem 4.10](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=16)
to the real forms $x_1,x_3,Sx_1-x_2-x_3$ and the coordinate
forms at two. Since $2^{N-\max(u,N/P)}\mid x_2$, the product
of the absolute values is at most
$$
 N d^3 2^{\max(u,N/P)} E
 \ll_P N2^{-(\eta-\delta)u}
            +N^2 2^{3v+(1+\delta)u-PN}.
$$
This decays exponentially in $u$ since $P\ge3$. The vector has
height $2^{O_P((1+\delta)u)}$. Hence there is a nonzero rational
linear relation on an infinite subsequence. Dividing by $x_1$
and using $x_2/x_1\to S$ and $x_3/x_1\to0$ forces the first
two coefficients to vanish by irrationality. This leaves the
impossible relation with $x_3\ne0$.

This proves (8) and hence $\rho(C)\le2$. If $\lambda(C)>2/3$,
there are infinitely many $q=d2^u$ with
$T=\min(u,-\log|qC-a|)>(2/3+\xi)(u+v)$ for fixed $\xi>0$.
Then $v<u/2$ and $T>2v+\xi u$, contradicting (8).
Thus $\lambda(C)\le2/3$, finishing (6).

## 3. Two tests involving deleted series

For $l=1$ denote $C$ by $C_p$. We obtain
$$
\begin{aligned}
 S\text{ irrational and non-Liouville}
 &\iff \exists\ p\ge3\text{ prime with }
       \limsup_K m(C_p,K)/K<p-1\\
 &\iff \limsup_K m(C_p,K)/K
   \text{ is bounded uniformly for all large primes }p.
\end{aligned}
$$
The first two rows of (6) exclude the other cases. Conversely for
irrational $S$ of finite irrationality exponent the exponents
$\mu(C_p)$ are bounded uniformly for sufficiently large $p$ by
[the two-way test](deleted-powers.md#1-a-two-way-test).
Use $\rho(C_p)\le2(\mu(C_p)-1)$ from
[the approximation inequality](width-rate.md#6-consequences-for-classes-of-real-numbers).

For $l=2$, let $C_{p,i}$ delete the powers whose exponents are
$i\bmod2$. Put $K=p^r$ and examine the width at $C_{p,r\bmod2}$.
Then
$$
\begin{aligned}
 S\text{ rational}\quad &\Longrightarrow\quad
 \lim_{r\to\infty}m(C_{p,r\bmod2},p^r)/p^r=p^2-1,\\
 S\text{ irrational}\quad &\Longrightarrow\quad
 \liminf_{r\to\infty}m(C_{p,r\bmod2},p^r)/p^r\le2p-1.
\end{aligned}
$$
The first statement is (7) and the matching upper limit in (6)
for each of the two progressions. For the second use (1) and
observe that every argument in a witness of width
$(2p-1+o(1))K$ is strictly between $K$ and $p^2 K$, because
$2p+1<p^2$ for $p\ge3$. The deleted and full rows on these
columns coincide exactly. Thus this last test is an equivalence
for irrationality, with the same narrow witnesses as the original
problem. No such unbounded sequence of witnesses is proved here.

## 4. Why the scalar argument in (1) cannot improve the constant

This comparison concerns a modified sequence. Fix a real $R>1$,
take $K_i=\lfloor R^i\rfloor$, and prescribe any allowed height
bounds $H_K$ with $\log H_K=o(K)$. We can construct an irrational
$$
 x=\sum_{n\ge1}u_n2^{-n},\quad
 u_1=\varphi(1),\quad u_2=\varphi(2),\quad
 u_n\in\{\varphi(n),\varphi(n)+2\}\quad(n\ge3),
$$
for which every witness of height at most $H_{K_i}$, odd current
pairing and $W_{0,K_i}=0$ needs width at least
$(2R-1-o(1))K_i$. Thus the necessary scalar condition (4) can
already force the constant in (1) for an irrational number.
This is a lower bound for a different coefficient sequence.
It makes no claim that (1) is sharp for the totient itself.

Put $L_i=2^{K_i-\sqrt{K_i}}/H_{K_i}$, so
$\log L_i=K_i-o(K_i)$ and $L_{i+1}/L_i\to\infty$. Starting
at an index $i_0$ sufficiently large, choose odd positive integers
$d_i\in[L_i/2,L_i]$ and integers $h_i$ coprime to $d_i$. For
the first index choose any such $d_i$, and $h_i\equiv1\pmod{2d_i}$
so that
$$
 x_i=\frac{h_i}{2^{K_i+1}d_i}\in(S+1/8,S+1/4).
$$
This is possible since the spacing is $2^{-K_i}$. At every later
step, with $K=K_i$ and $K'=K_{i+1}$, impose
$$
 2^{K'-K}h_i d_{i+1}\equiv -1\pmod {d_i},\qquad
 h_{i+1}=\frac{2^{K'-K}h_i d_{i+1}+1}{d_i}.
$$
The congruence together with oddness specifies one residue class
modulo $2d_i$, which meets the next interval since
$L_{i+1}/2>2d_i$. The formula gives an odd integer $h_{i+1}$
coprime to $d_{i+1}$, since any common divisor divides one.
These fractions increase by
$$
 x_{i+1}-x_i=\frac1{2^{K'+1}d_i d_{i+1}}.
$$
The ratio of consecutive increments is
$2^{K_{i+1}-K_{i+2}}d_i/d_{i+2}=o(1)$. They sum to a finite
limit increment, less than $1/8$ when $i_0$ is sufficiently large.
The limit $x=\lim_i x_i$ therefore satisfies $0<x-S<1/2$, and
$$
 0<d_i2^{K_i+1}x-h_i
 \le \frac{2\cdot 2^{K_i-K_{i+1}}}{d_{i+1}}
 =2^{-(2R-1-o(1))K_i}.
 \tag{10}
$$
For rational $x$ the strictly positive left side could not tend
to zero, proving irrationality. Write $(x-S)/2$ in binary with
digits in positions $n\ge3$, possible since it is in $(0,1/4)$.
Adding twice these digits to the corresponding totients realizes
the asserted coefficient sequence.

Now restrict to widths $m\le 2R K_i$, since larger widths already
satisfy the lower bound. Identity (4) is unchanged for these
coefficients, by evenness at $n\ge3$ and the bound $u_n\le n+2$.
Multiplication by the odd $d_i$ leaves an odd target, whereas its
error is $O_R(d_i H_{K_i} K_i^2 2^{-K_i})=o(1)$. By (10) the
same left side differs from the even integer $2U h_i$ by at most
$2|U|\,2^{-(2R-1-o(1))K_i}$. Thus
$$
 1-o(1)\le 2^{m+1}H_{K_i}\,2^{-(2R-1-o(1))K_i},
$$
which proves the lower bound.
