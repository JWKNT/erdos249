# The asymptotic minimum width and rational approximation

Put $S=\sum_{n\ge1}\varphi(n)2^{-n}$. This note gives an exact
formula for the best limiting width divided by depth. [Section 5](#5-the-upper-limit-and-odd-multipliers)
gives the companion formula at the worst depths. Together they
provide a test for the scale of the [experimental savings](experiments/minwidth.md).
A saving of a fixed positive fraction of the depth infinitely often
would imply **transcendence**. The observed savings of logarithmic
size would be compatible with an algebraic irrational.

All logarithms in the approximation formulas are base two. We use
$\ln$ for the natural logarithm. Let
$$
 \lambda=\limsup_{\substack{q\to\infty,\;p\in\mathbb Z\\
                q\ {\rm even},\;\gcd(p,q)=1}}
 \frac{\min\{v_2(q),-\log_2|qS-p|\}}{\log_2 q}.
 \tag{1}
$$
Here $v_2(q)$ is the exponent of two in $q$ and $-\log_2 0=+\infty$.
The numerator measures how many powers of two divide the denominator
and how many bits of accuracy remain after multiplying by that
denominator, taking the smaller count.

## 1. Which widths are measured

At depth $K$ and width $m$ the allowed positions are $K+3$ through
$K+2+m$. As usual let
$$
 a_n=\varphi(n)/2,\qquad F_j(y)=\sum_n y_n a_{n+j},\qquad
 W_{h,l}(y)=\sum_{j=h+1}^l2^{l-j}F_j(y).
$$
Require $F_0(y)$ odd. For any prescribed $H_K\ge1$ with
$\log_2 H_K=o(K)$, let $m_H(K)$ be the least width for integer
coefficients of magnitude at most $H_K$ satisfying $W_{0,K}=0$.
Write $m_1(K)$ for the ternary case. Fix $0<\epsilon<1/2$ and let
$m_{\rm cuts}(K)$ be the least width such that for **every** partition
$$
 0=j_0<\cdots<j_b=K,\qquad
 1\le b\le\max\{1,(1/2-\epsilon)\log_2\ln K\},
$$
there is a ternary vector, possibly different for each partition,
satisfying $W_{j_{i-1},j_i}=0$ for all $i$ and the odd pairing.
We consider only large $K$ and take missing minima to be infinite.
Clearly $m_H(K)\le m_1(K)\le m_{\rm cuts}(K)$.

**Theorem.** With $1/0=+\infty$,
$$
 \boxed{\displaystyle
 \liminf_{K\to\infty}\frac{m_H(K)}K
 =\liminf_{K\to\infty}\frac{m_1(K)}K
 =\liminf_{K\to\infty}\frac{m_{\rm cuts}(K)}K
 =\frac1\lambda-1.}
 \tag{2}
$$
Moreover $\lambda=0$ for rational $S$, while
$1/2\le\lambda\le1$ for irrational $S$. Determining which case holds
for this particular sum remains open.

## 2. A witness gives a denominator

Take any sequence of solutions for $m_H$ with $m=O(K)$. Write
$B=K+3$, $U=\sum_{j<m}2^j y_{B+j}$ with $j$ starting at zero, and
$s_n=\sum_{r\ge1}2^{-r}a_{n+r}$. Since
$a_n+s_n\equiv 2^{n-1} S\bmod 2$ for $n\ge4$, the odd pairing gives
an odd integer $p$ such that
$$
 2^{K+2}U S-p=\sum_n y_n s_n
              =2^{-K}\sum_n y_n s_{n+K}.
 \tag{3}
$$
The second equality uses $W_{0,K}(y)=0$. The right side is
$O(H_K K^2 2^{-K})$ because $s_n\le(n+2)/2$. In particular $U\ne0$
at large $K$, even with the enlarged digit set. Negate the witness
if necessary to take $U>0$. Reduce the fraction $p/(2^{K+2}U)$
to $p'/q$. Since $p$ is odd, reduction preserves the power of two.
Since $U<2^m H_K$,
$$
 v_2(q)\ge K+2,\qquad \log_2 q\le K+m+2+\log_2 H_K,\qquad
 |qS-p'|\ll H_K K^2 2^{-K}.
$$
Consequently if $m/K\to r<\infty$, then $\lambda\ge1/(1+r)$.
This proves the lower bound in (2) and shows that $\lambda=0$
would force the ratios to diverge.

For rational $S=a/b$ in lowest terms the errors of distinct
reduced fractions obey $|qS-p|\ge 1/b$. To see that the limsup
is at least zero, take $q=2^k$ with the nearest odd $p$ to $qS$.
This proves $\lambda=0$ in that case. For irrational $S$, pigeonhole gives
$1\le u_k\le2^k$ with $|2^k u_k S-p_k|<2^{-k}$. Then
$$
 |2p_k u_{k+1}-p_{k+1}u_k|<4+1/2.
$$
If $8\mid p_k$ eventually, these determinants vanish eventually.
This would make $p_k/(2^k u_k)$ eventually constant with limit
$S$. Thus infinitely often $v_2(p_k)\le2$. Reduction then leaves
$v_2(q)\ge k-2$, $\log_2 q\le2k$ and $|qS-p|<2^{-k}$.
This proves $\lambda\ge1/2$. The upper bound $\lambda\le1$
is automatic from $v_2(q)\le\log_2 q$.

## 3. Recovering ternary witnesses with arbitrary cuts

Here is the reverse construction, in a quantitative form. For a
reduced fraction $p/q$ with $q$ even put
$$
 J=\log_2 q,\qquad
 T=\min\{v_2(q),-\log_2|qS-p|\},\qquad
 R=T\exp(-\tfrac12\sqrt{\ln T}).
$$
Whenever $T$ is sufficiently large and $T\le J\le 3T$, take
$$
 K=\lfloor T-R\rfloor .
$$
We will obtain
$$
 m_{\rm cuts}(K)\le J-K+R/2+O(1).
 \tag{4}
$$

Fix the cuts at this depth. Put $v_m=(a_{m+j_i})_{0\le i\le b}$
and $t_n=(s_{n+j_i})_{0\le i\le b}$. By the
[subset sum lemma for arbitrary shifts](cube.md#61-size-of-the-cube-and-the-prime-progressions)
use disjoint pairs $\{m-1,m\}$ in
$$
 [J+R/4,J+R/2].
$$
Indeed the endpoints divided by $K$ lie in a fixed compact subinterval
of $(0,\infty)$ and the scaled length $R/(4K)$ exceeds
$\exp(-\sqrt{\ln K})$ for large $T$. For any signs $\sigma_m$ the
subset sums of $-\sigma_m v_m$ contain every integer point within
$K^{7/4}$ of their half sum.

Start the digits on these pairs at $(\sigma_m,0)$, with signs
chosen to give
$$
 \left|\sum_m\sigma_m(t_{m-1}-v_m/2)\right|
 \ll\sqrt{b+1}\,K^{3/2}.
 \tag{5}
$$
Independent fair signs give this bound in root mean square. Denote
the contribution of these digits to $U$ by $U_{\rm high}$.
Crucially,
$$
 Q=q/2^{K+1}
$$
is an **even integer**, since $v_2(q)\ge T\ge K+2$. Choose
$0\le U_{\rm low}<Q$ with
$$
 U_{\rm low}+U_{\rm high}\equiv Q/2\pmod Q .
$$
The choice works for every set of higher signs. Write $U_{\rm low}$
in signed binary starting at $B=K+3$ using
$N=\lceil\log_2 Q\rceil$ bits and one final carry. By the
[signed digit argument](ternary-scalar.md#4-only-k-free-digits-are-needed-at-unbounded-depths),
we can keep the norm of the contribution to $\sum_n y_n t_n$
at most $O(\sqrt{b+1}\,K^{3/2})$. These digits end at
$B+N=\lceil J\rceil+2$, below the pairs. Set unused digits to zero.

Since $p$ is odd, for the resulting $U$ we have
$2^{K+2}Up/q\equiv1\bmod2$. Also $2^{K+2}|U|\le 2^{J+R/2+O(1)}$
by the support and the ternary digits. Thus
$$
 2^{K+2}US\equiv1+\tau\bmod2,\qquad
 |\tau|\le 2^{J+R/2+O(1)}\,2^{-T}/q
          \ll 2^{-K-R/2}.
$$
The integer vector $x=-\sum_n y_n t_n+(2^{j_i}\tau)_{0\le i\le b}$
is now within $O(\sqrt{b+1}\,K^{3/2})$ of the required half sum
by (5). To check integrality, the first entry is $F_0(y)$ minus
an odd integer, and each next entry is $2^{j_i-j_{i-1}}$ times
the preceding one plus $W_{j_{i-1},j_i}(y)$. As in
[the adjustment at the cuts](cube.md#5-one-adjustment-for-each-cut),
choose the subset realizing $x$ and replace each selected pair
by $(-\sigma_m,\sigma_m)$. These changes preserve the moment,
make $F_0$ odd and cancel the weighted sums on all the blocks.
This proves (4).

If $\lambda>0$, choose fractions approaching the limsup in (1).
Then $T/J\to\lambda\ge1/2$ and $T\to\infty$, so (4) applies.
Since $K/T\to1$ and $R/T\to0$, it gives
$\liminf m_{\rm cuts}(K)/K\le1/\lambda-1$. This finishes (2).

## 4. What a linear saving would mean

Suppose $m_H(K)\le(1-\delta)K$ for some $\delta>0$ at unbounded
depths. By (2), $\lambda>1/2$. Choose $\eta>0$ so that
$1/2+\eta<\lambda$. Infinitely many reduced fractions then have
$$
 |p|_2 |q|_2 |S-p/q|
 \le 2^{-2T}/q < q^{-2-2\eta},
$$
where $|n|_2=2^{-v_2(n)}$. For algebraic irrational $S$ this
contradicts [Ridout's theorem, Adamczewski and Bell, Theorem 4.7](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=14)
with prime set $\{2\}$. Rationality was already excluded.
Thus a linear saving along an unbounded sequence would prove
transcendence. Conversely an algebraic irrational here would have
$\lambda=1/2$ and all three lower limits equal to one.

The finite width records leave open even the existence of an
unbounded sequence with width $O(K)$. The equivalence does not
show that sequences of approximations attaining the required
positive rate exist for $S$.

## 5. The upper limit and odd multipliers

For real $x$ write $\|x\|$ for distance to the nearest integer.
Set
$$
 \rho=\limsup_{K\to\infty}
 \frac1K\max_{\substack{1\le d\le 2^K\\ d\ {\rm odd}}}
        \big(-\log_2\|d\,2^{K+1} S\|\big).
 \tag{6}
$$
The odd multiplier in the [finite lower bound](experiments/README.md#one-weighted-equation)
turns out to describe all linear-scale increases above width $K$.

**Theorem.** For the same three widths as before,
$$
 \boxed{\displaystyle
 \limsup_{K\to\infty}\frac{m_H(K)}K
 =\limsup_{K\to\infty}\frac{m_1(K)}K
 =\limsup_{K\to\infty}\frac{m_{\rm cuts}(K)}K
 =\rho\ge 1.}
 \tag{7}
$$

### 5.1. Necessary width

First $\rho\ge1$. For rational $S$ take $d$ equal to the odd
part of its denominator, giving $\rho=\infty$. For irrational $S$
choose $1\le u_k\le2^k$ with $|2^{k+1}u_k S-p_k|<2^{-k}$ by
pigeonhole. As in Section 2 the consecutive determinants
$2p_k u_{k+1}-p_{k+1}u_k$ have magnitude $<4+1/2$.
If $8\mid u_k$ eventually, they vanish eventually and make
$S$ rational. Thus infinitely often $t=v_2(u_k)\le2$.
At $K=k+t$ take the odd $d=u_k/2^t\le2^K$. Then
$\|d\,2^{K+1}S\|<2^{-k}$, proving the claim.

Now assume the upper limit for $m_H(K)/K$
is finite and write it as $r$. Fix $\eta>0$ and take
$L=\lceil(1+\eta)K\rceil$. A witness at depth $L$, of width
$m=m_H(L)$ and moment $U$, has
$$
 \operatorname{dist}(U 2^{L+1}S,\mathbb Z+1/2)
 \le 2^{-L+o(L)}
$$
by (3). For each odd $d\le2^K$, multiplying by $d$ preserves
the half-integer target, so
$$
 \tfrac12\le
 |U|\,2^{L-K}\|d\,2^{K+1}S\|+2^{K-L+o(L)}.
$$
Using $|U|\le2^{m+o(L)}$ shows that
$\rho\le(1+\eta)r+\eta$. Let $\eta$ decrease to zero.
This proves the lower bound, including when $\rho=\infty$.

### 5.2. Sufficient width at every large depth

Suppose $\rho<\infty$. Fix $A>\rho$ and
$0<\delta<(A-1)/4$. At every sufficiently large $K$ choose by
pigeonhole a reduced fraction $p/q$ with
$$
 x=2^{K+1}S,\qquad
 1\le q\le2^N,\qquad |qx-p|<2^{-N},
 \qquad N=\lceil AK\rceil .
$$
By (6), either $q>2^K$ or $q$ is even. In the latter case the
grid of multiples of $p/q$ hits $1/2$ exactly. In the former
it approximates $1/2$ to within $2^{-K}$.

For each prescribed partition take $n=\lceil\log_2 q\rceil$
and use the subset sum construction of Section 3, now with pairs in
$$
 [B+n+\delta K,\ B+n+2\delta K],\qquad B=K+3.
$$
The scaled interval lies in a fixed compact subinterval of
$(0,\infty)$ and has fixed positive length. Again select signs
meeting (5), giving moment $U_{\rm high}$. Choose $0\le U_{\rm low}<q$
so $U=U_{\rm high}+U_{\rm low}$ realizes the grid point just described.
Encode $U_{\rm low}$ in the first $n$ low bits and one final
carry, using the same signed balancing argument. Then
$|U|\le q\,2^{2\delta K+O(1)}$, so
$$
 |Ux-Up/q|\le 2^{-N+2\delta K+O(1)}=o(2^{-K}).
$$
Thus the phase error $\tau$ of Section 3 is $O(2^{-K})$.
The integer adjustments apply without change and yield
$m_{\rm cuts}(K)\le N+2\delta K+O(1)$. Let $\delta$ tend to zero
and then $A$ decrease to $\rho$. This proves (7).

## 6. Consequences for classes of real numbers

* If $S$ is algebraic irrational, **all three widths divided by
  depth converge to one**. The lower limit follows from Section 4.
  If $\rho>1$, at infinitely many $K$ there are $Q=2^{K+1}d$
  with $d$ odd, $d\le2^K$, and integers $P$ such that
  $|QS-P|<2^{-(1+\delta)K}$ for fixed $\delta>0$. Then
  $|Q|_2 |S-P/Q|\le2^{-(2+\delta)K}/Q<Q^{-2-\delta/3}$ for
  large $K$, since $Q\le2^{2K+1}$. Reducing by a common divisor
  $g$ increases the left side by at most $g$ and the right side
  by $g^{2+\delta/3}$. The reduced fractions must be infinitely
  many by irrationality, contradicting Ridout again.
* If $S$ is irrational, the upper limit is infinite exactly when
  $S$ is a Liouville number, meaning that rational approximation
  exponents are unbounded. Indeed $\rho=\infty$ supplies
  $Q\le 2^{2K+1}$ with $\|QS\|\le2^{-AK}$ for arbitrarily large
  $A$, giving unbounded exponents. Conversely if $|S-p/q|<q^{-A}$
  for arbitrarily large $A$ and $q$, take $K=\lceil\log_2 q\rceil$
  and $d=q/2^{v_2(q)}$. Then $d\le2^K$ is odd,
  $q\mid 2^{K+1}d$ and
  $\|2^{K+1}d S\|\le 2^{2K+1}q^{-A}$. This forces $\rho=\infty$.
  More generally if $\mu$ is the supremum of the approximation
  exponents attained infinitely often, the same estimates give
  $\mu-2\le\rho\le 2(\mu-1)$. For the first inequality let $A$
  approach $\mu$ from below in the last construction. For the
  second take $A<\rho$ in the first construction, giving
  $|S-P/Q|\le Q^{-1-A/2+o(1)}$ at infinitely many denominators.
* If $S$ is rational, (2) already forces divergence to infinity.

In particular, a uniform linear width bound at every sufficiently
large depth is equivalent to $S$ being irrational and non-Liouville.
An unbounded sequence of depths with width at most $(1-\delta)K$,
or one requiring at least $(1+\delta)K$ combined with irrationality,
would exclude algebraic irrationality for any fixed $\delta>0$.
