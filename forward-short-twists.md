# Forward totients at frequency just below $X$ in very short intervals

If the totient sum is rational, the **truncated forward tails**
divided by a power of three of order $(\ln X)^\beta$ exhibit joint
exponential sum cancellation on almost every interval of length
$(\ln X)^\xi$, for arbitrarily small fixed $\xi>0$. Relative to
tails normalized by $X$, the frequency is of order $X/(\ln X)^\beta$.
The estimate is uniform in a linear twist chosen separately on
each interval. Section 6 also allows oscillations involving the
totient ratios throughout a logarithmic block.

The argument extends [the prime-prefix method](prime-prefix-phases.md)
to forward observations. A bias on **one** interval satisfying
two checkable conditions at each of unboundedly many scales
would prove irrationality. We do not establish such a bias.

## 1. Statement

Use full totients and let $X$ tend to infinity through integers.
Write $e(t)=\exp(2\pi i t)$,
$S=\sum_{j\ge1}2^{-j}\varphi(j)$, $L=\ln X$, $B=\ln L$.
Fix
$$
       0<\beta<\tfrac34\ln 3,\qquad 0<\lambda<1,\qquad 0<\xi<\xi_0(\beta),
$$
where $\xi_0(\beta)>0$ is a sufficiently small constant. Put
$$
  s=\lfloor\beta B/\ln 3\rfloor,\quad M=3^s,\quad
  N=\lceil L^\xi\rceil,\quad D=\lceil\log_2(X/M^{1-\lambda})\rceil,
  \qquad
  V_i=\frac1M\sum_{j=1}^D 2^{-j}\varphi(i+j).
$$
For fixed distinct positive integers $d_1,\ldots,d_k$, use
$i_\ell(n)=d_\ell n+r_\ell$. The integer offsets may depend
on $X$, subject to $X/C\le i_\ell(n)\le CX$ for
$X\le n\le 2X+N$, where $C$ is fixed.

**Consequence of rationality.** There is a fixed $\eta>0$ such
that for each fixed $A>0$, except for $O_A(XB^{-A})$ integer
starts $x\in[X,2X]$, simultaneously
$$
 \sup_{\alpha\in\mathbb R}
 \left|\frac1N\sum_{0\le t<N}
  e\left(\alpha t+\sum_{\ell=1}^k h_\ell V_{i_\ell(x+t)}\right)\right|
                          \le L^{-\eta}
 \qquad(0<\max |h_\ell|\le L^\eta).                            \tag{1}
$$
The $h_\ell$ are integers. The exceptional set can depend on
the affine rows, with a bound uniform in the offsets. The saving
$\eta$ is independent of $A$ and of the offsets. Each $V_i$
uses $\log_2 X-(1-\lambda)\beta\log_2 L+O(1)$ consecutive
totients. For $i(n)=n$ the entire interval uses $D+N-1$
consecutive entries. The extra length $N-1$ is $o(\ln X)$.
There is no trial denominator in (1).

**One interval.** For the single row $i(n)=n$, there are constants
$\eta,\theta>0$ such that under rationality the bound in (1)
for $h_1=1$ holds at **every** sufficiently large scale and
every integer start $x\in[X,2X]$ satisfying
$$
 \begin{split}
  & M\mid\varphi(x+t)\qquad(1\le t<N),\\
  &\left\|V_x-\frac ab\right\|>M^{-2\lambda/3}
           \qquad(a,b\in\mathbb Z,\ 1\le b\le M^\theta).
 \end{split}                                                   \tag{2}
$$
The norm denotes distance to the nearest integer. For rational
$\lambda,\theta$ and fixed $s,N,D$, the second condition can
be checked by integer arithmetic, clearing rational powers
and testing $a$ modulo $b$. In particular a normalized first
harmonic of magnitude $L^{-o(1)}$ on such intervals at unbounded
scales would suffice for irrationality.
Section 5 shows that for suitable $\theta$ almost all
starts would satisfy (2) under rationality.

## 2. A short sum for several powers of two

Put $v=v_3$ and $v(0)=+\infty$. For fixed $\omega>0$ there are
$c,\delta>0$ such that, for $m$ large, $Q=3^m$, $U\ge Q^\omega$,
and any integer coefficients $a_i$ with $\min_i v(a_i)\le cm$,
$$
 \sup_\alpha \left|\sum_{t=0}^{U-1}
 e\left(\alpha t+Q^{-1}\sum_i a_i2^{d_it}\right)\right|
                       \ll U Q^{-\delta}.                      \tag{3}
$$
Here $U$ is an integer and the constants may depend on the fixed
distinct $d_i$ and on $\omega$. We extend the
[incomplete sum bound (4)](prime-prefix-phases.md#3-an-incomplete-sum-estimate-for-growing-exponents)
by a fixed number of differences.

Choose an integer $r\ge1$ with $4/(r+1)<\omega$.
Let $b=\lfloor m/(r+1)\rfloor$, $D_0=2\cdot3^b$,
$c=1/(1000(r+1)^2)$ and $J=\lfloor Q^c\rfloor$.
At each step average translates of the sum by $D_0 u$ for
$1\le u\le J$. The normalized error is $O(D_0 J/U)$.
Cauchy–Schwarz and expansion in $u,u'$ bound the squared
normalized mean by
$$
  O\left(D_0 J/U+J^{-1}
     +\max_{1\le u'<u\le J}
     \left|U^{-1}\sum_{t=0}^{U-1} z_{t+D_0u}\overline{z_{t+D_0u'}}\right|\right),
$$
with $z_t$ the current summand. The new summands have the same
form up to a constant, with denominator divided by $3^{b+1}$
and coefficients
$$
 a'_i=a_i 2^{d_iD_0u'}\frac{4^{d_i3^b(u-u')}-1}{3^{b+1}} .
$$
Each quotient is integral and $v(a'_i)=v(a_i)+v(d_i)+v(u-u')$
by lifting the exponent. After $r$ such steps the remaining
exponent is $m'=m-r(b+1)=m/(r+1)+O_r(1)$. The initially
distinguished coefficient still has valuation at most
$(r+1)cm+O(1)$. Thus for that index $i$ we have
$$
 v(a_i^{(r)})+2v(d_i)+\sum_{j\ne i}(1+v(d_i-d_j))\le m'/100 .
$$
Now $U\ge 3^{.6m'}$, so the linked bound applies at modulus
$3^{m'}$ after placing this coefficient first. The term at
$t=0$ costs at most $1/U$ in the normalized sum.
Each differencing error saves a power of $Q$ since
$D_0 J/U\ll Q^{1/(r+1)+c-\omega}$ and $J^{-1}\ll Q^{-c}$.
There are only $r$ square roots to take when iterating back,
and $m'\sim m/(r+1)$. This proves (3).

## 3. Arithmetic on a clean interval

Suppose $S$ is rational with odd denominator part $q=3^a q_0$,
where $3\nmid q_0$.
Let $T_i=\sum_{j\ge1}2^{-j}\varphi(i+j)$ and $C_i=qT_i$.
Since $T_i=2^i S-\sum_{j=1}^i2^{i-j}\varphi(j)$, for all
sufficiently large $i$ in the stated range
$$
 C_i\in\mathbb Z,\qquad C_i=2C_{i-1}-q\varphi(i),\qquad
                 |V_i-T_i/M|\ll_C M^{-\lambda}
$$
where the error uses $(i+D+2)2^{-D}$ as the omitted tail bound.
Call the interval **clean** if $M$ divides every totient at indices
$i_\ell(x)+1,\ldots,i_\ell(x)+d_\ell(N-1)$ for each $\ell$.
On a clean interval iteration gives, for $0\le t<N$,
$$
 \frac{T_{i_\ell(x+t)}}{M}\equiv
    \frac{2^{d_\ell t}C_{i_\ell(x)}}{qM}\pmod1 .
$$
By CRT each right side is the sum of a periodic term in $t$
of bounded period dividing $\operatorname{ord}_{q_0}(2)$
(omit for $q_0=1$) and a term
$$
             \frac{2^{d_\ell t}u C_{i_\ell(x)}}{3^{s+a}},
                  \qquad u q_0\equiv1\bmod 3^{s+a}.
$$
The product of all periodic factors in the exponential has the
same period bound. By finite Fourier expansion it gives at most
$q_0$ linear twists with coefficients of magnitude at most one.

If $v(C_{i_\ell(x)})\le cs/3$ for every $\ell$, with $c$ from
(3) for $\omega=\xi/(2\beta)$, the coefficients after multiplication
by the $h_\ell$ meet that lemma for $\eta$ sufficiently small.
Indeed each nonzero frequency contributes at most
$\eta B/\ln3$ to the valuation and $N\ge(3^{s+a})^\omega$
eventually. With $\eta$ also small relative to $\lambda\beta$
and $\delta\beta$, the truncation error $O_C(L^\eta M^{-\lambda})$
and the bound in (3) give (1) on this interval. For example,
one can take $\eta<\min(c\beta/4,\lambda\beta/3,\delta\beta/2)$.

For the first harmonic in (2), dispense with the valuation
hypothesis. Cancel the common power of three in the numerator
and denominator of the CRT term to get denominator $3^{m}$,
$m=\max(0,s+a-v(C_x))$. Fix $0<\theta<\lambda/4$.
If $m\le\theta s/2$, then $T_x/M$
has reduced denominator at most $q_0 3^m\le M^\theta$
eventually. This contradicts (2) by the truncation error.
Otherwise apply (3) with a unit coefficient and modulus $3^m$,
which still saves a fixed power of $L$. This proves the second
assertion after decreasing $\eta$ as necessary.

## 4. Density of the good intervals

Put $\mathcal I=[X/C,2CX]\cap\mathbb Z$. There is a fixed
$\sigma=\sigma(\beta)>0$ such that
$$
        \#\{i\in\mathcal I: M\nmid\varphi(i)\}
                       \ll_C X L^{-\sigma}.                    \tag{4}
$$
To see this, take fixed $J_0$ with
$\mu=\sum_{j=1}^{J_0}1/\varphi(3^j)>\beta/\ln3$,
possible since the full sum is $3/4$. Give each prime $p$
weight $w_p=\min(J_0,v(p-1))$. Use primes up to
$y=X^{1/(500B)}$. The fixed-progression prime number theorem
and partial summation give $\sum_{p\le y}w_p/p=(\mu+o(1))B$
and $\sum_{p\le y}w_p^2/p=O_{J_0}(B)$.
For small fixed $\gamma>0$ the
[upper Bonferroni calculation](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
gives
$$
 \frac1X\sum_{i\in\mathcal I} \exp\left(-\gamma\sum_{p\mid i,\ p\le y}w_p\right)
 \ll_C \prod_{p\le y}\left(1-\frac{1-e^{-\gamma w_p}}p\right)
                      +O_C(e^{-10B}).
$$
Indeed use the least even truncation order above $100B$.
Rounding costs $X^{-1}y^{100B+O(1)}$ times a factor $O(B)$,
and the first omitted independent term is at most
$(2B)^{100B+O(1)}/\lfloor100B\rfloor!$.
Since $v(\varphi(i))\ge\sum_{p\mid i,p\le y}w_p$,
multiplication by $e^{\gamma s}$ gives (4), using exponent
$(-\gamma(\mu-\beta/\ln3)+O_{J_0}(\gamma^2)+o(1))B$.

Set $\xi_0=\min(1,\sigma/2)$.
Each fixed row and each individual offset within its clean
interval requirement give an injective map of starts into
$\mathcal I$. Thus (4) excludes $O(X L^{-\sigma/2})$ starts
by a union bound over $O(N)$ offsets.
The [valuation moment estimate (1)](valuation-moments.md)
at three excludes only $O_A(X B^{-A})$ other starts for violating
$v(C_{i_\ell(x)})\le cs/3$. Indeed when $3\nmid q$ this trajectory
has multiplier two and input unit $q$, with no defects. In
the linked estimate take threshold $cs/3\asymp B$ and any
integer moment order greater than $2A$. When $3\mid q$, all
$C_i$ are units at three for large $i$ by the exact denominator.
A bounded number of dyadic ranges covers all sampled indices.
Only the $k$ starting values need this valuation estimate, so
no factor $N$ multiplies the exceptional count here. This proves
(1).

## 5. Nonresonance and its scope

Take $\eta_0$ from the proof of (1) for the single row, before
any decrease for the separate assertion about (2). Choose
$\theta>0$ so small that $3\theta<2\lambda/3$ and
$4\beta\theta<\eta_0$. Put $K=\lfloor M^{2\theta}\rfloor$.
If $\|V_i-a/b\|\le M^{-2\lambda/3}$ for any
$1\le b\le M^\theta$, then
$\|b V_i\|\le M^{\theta-2\lambda/3}\le1/(2K)$ eventually.
For a given $b$ the majorant
$$
   \frac{4}{K^2}\left|\sum_{j=0}^{K-1} e(j b V_i)\right|^2
$$
is at least one on that event by the geometric sum formula.
On each good interval of (1) its average is
$O(1/K+L^{-\eta_0})$ by expansion, since $Kb\le L^{\eta_0}$.
Summing over $b$ gives a negative power of $L$.
Average over windows, allowing the trivial bound one for the
union of events on exceptional windows. Each interior site
occurs in $N$ windows, so the total number of exceptions is
$O_A(X B^{-A})$ for every fixed $A$, including boundary losses.
Together with (4) this proves the asserted abundance under
rationality.

A limitation of this argument is that the power-saving conclusion
on one interval depends on the valuation or nonresonance of its
initial value. Even for clean intervals the doubling recurrence
alone allows arbitrary rational starting points of low conductor.
We do not know whether the true forward blocks exhibit a violation
of the bound on any unbounded sequence of scales.

## 6. Uniformity against local multiplicative data

In (1), fix any $D_0>0$ and $0<\epsilon<1$. For each $X$
give a list of at most $L^{D_0}$ nonconstant integer affine
forms $u_j(n)$ taking values in $[1,CX]$ over the range
$X\le n\le 2X+N$. We can add to the phase in (1)
$$
        \sum_j \theta_j \frac{\varphi(u_j(x+t))}{u_j(x+t)},
        \qquad \sum_j |\theta_j|\le B^{1-\epsilon},
$$
while keeping the conclusion for some smaller $\eta>0$.
Even the coefficients $\theta_j$ can depend on the window.
The exceptional set can depend on the list, with a uniform
bound. For $D_0>1$ the list can include all $kD$ forms
$i_\ell(n)+j$, $1\le j\le D$, used in the forward sums,
enlarging $C$ by a fixed factor if necessary.

Indeed put $W=L^{D_0+4}$ and
$f_W(u)=\sum_{d\mid u,\ d\le W}\mu(d)/d$. For each form the mean
over $n$ of the absolute error in replacing $\varphi(u_j)/u_j$
by $f_W(u_j)$ is $O_C(1/W)$, by injectivity and
$\sum_{d>W}d^{-1}\lfloor CX/d\rfloor\ll_C X/W$.
By Markov and union bounds over the forms and the $N\le2L$
shifts, outside $O_C(X/L^2)$ starts all individual errors
are at most $1/L$. On every such window the modified twist
argument $z$ is at most $2B^{1-\epsilon}$ in magnitude.
As a linear combination of indicators of single residue classes
in $t$, its coefficient absolute sum is at most
$B^{1-\epsilon}\sum_{d\le W}1/d=O_{D_0}(B^2)$.

Write $\eta_0$ for the original saving in (1). Take
$D_1=\lfloor cB/\ln B\rfloor$ with fixed
$0<c<\eta_0/10$. The Taylor polynomial for $e(z)$ through
degree $D_1$ has uniform error
$$
 \le (4\pi B^{1-\epsilon})^{D_1+1}/(D_1+1)!
 \le L^{-c\epsilon/2}
$$
on these windows for large $X$. It has an expansion in
residue-class indicators of absolute sum at most $L^{2c+o(1)}$,
since products of indicators are zero or single class indicators.
Each such restriction costs no extra factor in (1), by finite
Fourier expansion and the uniformity in $\alpha$. Thus (1)
persists with a smaller saving, including the initial replacement
error $O(B^{1-\epsilon}/L)$. This conclusion is about the typical
intervals of (1). The test on a single interval in (2) uses
only a linear twist.

## 7. A quantitative exclusion using one interval

The single-interval implication is uniform enough to test
nearby rational numbers. There is a constant $\eta_1>0$
depending only on the fixed parameters of (2) such that the
following holds unconditionally for large $X$. If (2) holds
and the normalized first harmonic in (1), with the supremum
over linear twists, exceeds $L^{-\eta_1}$, then
$$
 \left| S-\frac{a'}{2^w q}\right|>2^{-(x+N)}
 \quad(a',w,q\in\mathbb Z,\quad 0\le w\le x,\quad
                  1\le q\le L^{\eta_1},\quad q\ \text{odd}).
$$

Indeed suppose such an approximant $S'$ is within the stated
distance. Replace $T_i$ for $x\le i<x+N$ by
$T'_i=T_i+2^i(S'-S)$. Then $qT'_i$ is integral and the exact
recurrence is unchanged. Also $|T'_i-T_i|\le1$,
absorbed by the previous truncation error after division by $M$.
Write $q=3^a q_0$ again. Taking $\eta_1<\beta\theta/2$ gives
$q_0\le M^{\theta/2}$ and $3^{s+a}\le M^{3/2}$ eventually.
Thus the denominator $3^m$ of the three-power term at $x$ must
exceed $M^{\theta/2}$ by (2). Estimate (3) still applies
with $\omega=\xi/(2\beta)$. Expanding the remaining periodic
factor uses at most $q_0$ twists with coefficients bounded by
one. The normalized mean is therefore
$O(M^{-\lambda}+L^{\eta_1}M^{-\delta\theta/2})$.
Taking $\eta_1<\min(\lambda\beta,\delta\beta\theta/4)$ as
well yields the contradiction.

One can check for a large linear twist on a finite grid.
The normalized sum as a function of $\alpha$ has derivative
bounded in magnitude by $\pi(N-1)$. Testing
$\alpha=j/N^2$ for $0\le j<N^2$ therefore approximates the
supremum to $O(1/N)$. Take also $\eta_1<\xi$, so this error
is $o(L^{-\eta_1})$. A value exceeding the threshold at
any one grid point suffices for the exclusion above.
