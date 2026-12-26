# The second term of the disjoint cosine test

The [Poisson exponent](paired-poisson.md) gives the constant $\rho=\exp(-1/(8\ln 2))$. Its first correction is negative in the cosine statistic. This gives an unconditional upper bound **strictly below** $\rho$ at every sufficiently large scale, with a margin tending to zero. Rationality predicts that same correction. No separation from rationality follows.

## 1. Result on the actual lists

Use the original [disjoint construction](paired-disjoint.md#1-the-statistic) and strict odd pairing, requiring the [controlled gaps](paired-gap-primes.md). Specifically, in addition to the original conditions we use
$$
     \#\{P<p\le m^2:p\mid G+e\}\ll\ln m \qquad (|e|\le m),
$$
counting primes. This holds for the gaps supplied by the linked construction, including with the prescribed power of two. Use
$$
 b=\ln2,\quad B=\ln m,\quad w=\sqrt B,\quad
 y=\frac{X2^{-L}}{m\exp(w/4)}\in[1,2),\quad
 t=3n-3+j,\quad a(t)=\frac{\sqrt{t(t+G)}}{X}.
$$
Let $I$ be the full consecutive exponent interval for $t$ and $V_*=\max I$. Write $\gamma$ for Euler's constant and put
$$
 C=\sum_p\frac{-\ln(1-1/p)}p,\qquad
 D(t)=\frac{\ln(20\pi y a(t))+\gamma-C-1/96}{b}-\frac12.
$$

**Theorem.** For every such gap, apart from a proportion $o(1)$ of admissible auxiliary primes $p_*$, both references separately satisfy
$$
 \min_{t\in I} C_i(t)
    \le \rho-\frac{\rho D(V_*)}{\sqrt B}
                        +O\left(\frac{\ln B}{B}\right)
    <\rho-\frac{5.72}{\sqrt B} .                                    \tag{1}
$$
Under rationality one has uniformly for the same parameters
$$
      C_i(t)=\rho-\frac{\rho D(t)}{\sqrt B}
                        +O\left(\frac{\ln B}{B}\right).              \tag{2}
$$
Thus the first inequality in (1) agrees through the second term with the predicted minimum since $a(t)$ increases. Keeping $y$ in these formulas matters because of the floor in $L$.

## 2. Retaining primes immediately above the sieve

Write $e(x)=\exp(2\pi i x)$ and $T(t,r)=D_\infty(2r)-D_L(2r)$ at exponent $t$. The unconditional estimate we need is
$$
   \mathbb E_r e(T(t,r))
           =\rho-\frac{\rho D(t)}{\sqrt B}
                      +O\left(\frac{\ln B}{B}\right)                 \tag{3}
$$
on any progression in $[N,2N)$ of length at least $\exp(2B^2)$ whose step has all prime factors at most $P$. We keep the notation
$$
 z=X2^{-L},\quad U_0=m\exp(2w),\quad K=\lceil 2w/b\rceil,
 \quad c_{vh}=\frac{t+vG}{X} F_P(t+vG+L+h)
$$
for $v=0,1$ and $1\le h\le K$, with $F_P(x)=\prod_{p\le P,\ p\mid x}(1-1/p)$. We have $1/B\ll c_{vh}\ll1$.

We first remove a small set of choices of $p_*$. Among primes $P<p\le U_0$ let $\mathcal B$ be those dividing a difference between distinct labels
$$
      3uH+vG+h,\qquad u,v=0,1,\quad 1\le h\le K .
$$
When $u$ is the same on both sides, the controlled gap condition bounds the sum of $1/p$ for the resulting bad primes by $O(K B/m)$, since the only relevant differences up to sign are $G+e$, $|e|\le K$. Otherwise write $H=H_0p_*$. For fixed $p$ and each $3H\pm G+e$ or $3H+e$, divisibility specifies one class of $p_*\bmod p$ since $p\nmid3H_0$. There are $O(K)$ such tests. Among admissible primes in $[m^3,2m^3]$ the fraction in one class is $O(B/p)$, by counting all integers in the class and using [the prime supply](paired-disjoint.md#2-disjointness-and-exact-cancellation). Thus
$$
 \mathbb E_{p_*}\sum_{p\in\mathcal B}1/p
          \ll KB/m +KB\sum_{p>P}p^{-2}\ll KB/m .
$$
Here $U_0<m^2$ for large $m$. Restrict henceforth to $p_*$ with this reciprocal sum at most $m^{-1/2}$, losing a proportion $o(1)$.

The [linearization](paired-poisson.md#2-reduction-to-individual-large-primes) at harmonic one replaces $T$ modulo one by the sum of
$$
          (-1)^{u+v}\,c_{vh} z2^{-h}/p
$$
over $P<p\le U_0$ dividing $t+6rH+3uH+vG+L+h$, with mean absolute error $O(e^{-w})$. Using $t$ in place of $3n$ in $c_{vh}$ is within the same error.
Drop only $\mathcal B$ in the prime interval. The probability of an occurrence from these primes is $O(Km^{-1/2}+K U_0 e^{-2B^2})$. All other labels are exclusive at each prime. The [stopped expansion](paired-poisson.md#3-which-primes-can-have-two-labels) through order $\lceil B\rceil$ changes the exponential average by $o(B^{-2})$ on passing to independent prime residues. It still applies since $4K\sum_{P<p\le U_0}1/p=O(1)$.

In the logarithm of the resulting product the quadratic error is $O(K^2\sum_{p>P}p^{-2})$. Restore $\mathcal B$ in the linear term at cost $O(Km^{-1/2})$ and pair opposite signs in $u$. This gives
$$
  \mathbb E_r e(T(t,r))=\exp(-\Lambda)+o(B^{-2}),\qquad
  \Lambda=2\sum_{v=0}^1\sum_{h=1}^K\sum_{P<p\le U_0}
                \frac{1-\cos(2\pi c_{vh} z2^{-h}/p)}p.                \tag{4}
$$

## 3. The transition in each slot

Set $d=\ln(z/P)=w/4+\ln(10y)$, $r_h=d-bh$, $\ell_{vh}=\ln(2\pi c_{vh})$. Partial summation with the [same prime number theorem error](paired-poisson.md#4-the-poisson-exponent-and-cancellation) as in the Poisson calculation replaces each innermost sum of (4) by
$$
       J(r_h+\ell_{vh}),\qquad
       J(q)=\int_0^\infty
             \frac{1-\cos(\exp(q-u))}{B-\ln10+u}\,du,                \tag{5}
$$
with total error $o(B^{-2})$. Indeed the derivative of the prime weight at $x\ge P$ is $O((1+z/P)/x^2)$, and the error $\pi(x)-\operatorname{li}(x)\ll x\exp(-(\ln x)^{.55})$ absorbs all factors polynomial in $B$ and $z/P$. Substitute $u=\ln(x/P)$ after replacing the sum by the integral and extend beyond $U_0$ at cost $O((z/U_0)^2)$ per slot.

For $q\le0$, $J(q)\ll e^{2q}/B$. For $0<q\ll w$,
$$
 J(q)=\frac{q+\gamma}{B}-\frac{q^2}{2B^2}
                   +O\left(\frac{e^{-q}}B+\frac{1+q}{B^2}
                                       +\frac{1+q^3}{B^3}\right).     \tag{6}
$$
To check the constant, put
$$
        H_1(x)=\int_0^x(1-\cos u)\,\frac{du}u
              =\ln x+\gamma+O(1/x)\qquad(x\ge1).
$$
Integration by parts on the cosine tail gives this formula with a constant. To identify it, integrate $H_1(u/\eta)$ against $e^{-u}du$ on $(0,\infty)$. Changing order gives $\tfrac12\ln(1+\eta^{-2})$, by differentiating the damped cosine integral in its frequency. As $\eta\downarrow0$, the asymptotic for $H_1$ gives the constant as $-\int_0^\infty e^{-u}\ln u\,du=\gamma$. The last identity follows also by replacing $e^{-u}$ by $(1-u/n)_+^n$ and integrating, giving $n(\ln n-\sum_{k=1}^{n+1}1/k)/(n+1)$ before the minus sign.

In (5) the integral of the numerator alone is $H_1(e^q)$. Its first moment in $u$ is $\int_0^\infty H_1(e^{q-v})\,dv=q^2/2+O(1+q)$ by the tail integral formula, and the second moment is $O(1+q^3)$ by splitting at $u=q$. Expanding the reciprocal denominator as $B^{-1}-(u-\ln10)B^{-2}+O((1+u^2)B^{-3})$ proves (6).

## 4. Summing through the transition

The geometric mean of the small prime factor over consecutive slots is needed. Uniformly for every integer interval $J_0$ of slots and either $v$,
$$
 \sum_{h\in J_0}\ln F_P(t+vG+L+h)
              =-C |J_0|+O(\ln B+|J_0|/P).                        \tag{7}
$$
Indeed at prime $p\le P$ count $|J_0|/p+O(1)$ multiples. The rounding cost sums to $O(\ln B)$ by Mertens' theorem, and the tail of the series defining $C$ costs $O(1/P)$. In particular a short interval of $O(\ln B)$ slots has $\sum_h|\ell_{vh}|\ll\ln B$.

We claim
$$
 \sum_{h=1}^K J(r_h+\ell_{vh})
   =\frac1B\sum_{r_h>0}(r_h+\ell_{vh}+\gamma)
         -\frac1{2B^2}\sum_{r_h>0}r_h^2+O\left(\frac{\ln B}B\right).    \tag{8}
$$
In these sums $h$ starts at one. Since $|\ell_{vh}|\le\ln B+O(1)$, for $r_h>3\ln B$ we can use (6) and sum its errors to $O(1/B)$. Replacing $(r_h+\ell_{vh})^2$ by $r_h^2$ costs $O(\ln B/B)$ after division by $2B^2$.
When $|r_h|\le3\ln B$, the two sides of (8) differ per slot by $O((1+|\ell_{vh}|)/B)$, by (6) and the estimate at nonpositive arguments. Sum using (7). Below this strip the integral contributions have a geometric bound from negative arguments. This proves (8).

The elementary sums are
$$
 \sum_{r_h>0}r_h=\frac{d^2}{2b}-\frac d2+O(1),\qquad
 \sum_{r_h>0}r_h^2=\frac{d^3}{3b}+O(d^2).
$$
By (7), writing $a_v=(t+vG)/X$, we therefore get
$$
 \sum_{h=1}^K J(r_h+\ell_{vh})
    =\frac{d^2}{2bB}-\frac d{2B}
      +\frac d{bB}\big(\ln(2\pi a_v)-C+\gamma\big)
      -\frac{d^3}{6bB^2}
      +O\left(\frac{\ln B}B\right).
$$
Sum over $v$ and multiply by two as in (4). Substituting $d=w/4+\ln(10y)$ gives
$$
         \Lambda=\frac1{8b}+\frac{D(t)}w+O\left(\frac{\ln B}B\right).
$$
In particular the term $-1/(96b)$ in $D(t)$ comes from the cubic above. Exponentiating proves (3). Under rationality the [common full phase and reference error](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists) give (2) directly, since the reference loss is $O(1/B)$.

## 5. Reaching the upper bound without assuming rationality

Fix either reference $i$, put $h_0=3H$, and write $d_\infty(t)=D_\infty(0)$, $M(t)=\mathbb E_{N\le r<2N} e(D_L(2r))$ as in the [moving arc argument](paired-bootstrap.md#2-moving-arcs-and-gaps). If some $C_i(t)\le .6$, the first inequality of (1) already holds for large $m$. Otherwise
$$
 \Re\big(M(t)e(-d_\infty(t+i h_0))\big)>.59
$$
throughout $I$ by the $O(1/B)$ reference error. Moreover $|M(t+2h_0)-M(t)|\le2/N$ by sliding the averaging interval. Thus for both $t,t+2h_0\in I$,
$$
 \|d_\infty(t+(i+2)h_0)-d_\infty(t+i h_0)\|
       \le\frac{\arccos(.58)}{\pi}<1/3.
$$
Here the norm denotes distance to the nearest integer. Both phases have projection above $.58$ on the direction of $M(t)$. These differences double modulo one on incrementing $t$, so as long as both consecutive norms are below $1/3$ the norm doubles exactly.

Take $t_*=V_*-5Nh_0$, which belongs to $I$ for large scales. The full phases at the remote arguments $t_*+2rh_0$ differ from one another modulo one by at most $N2^{-2m}$. Indeed each consecutive difference uses the preceding bound at $t=t_*+(2r-i)h_0$, with at least $2m$ further doublings available. Consequently
$$
 C_i(t_*)\le |M(t_*)|
       \le \left|\mathbb E_{N\le r<2N}e(-T(t_*,r))\right|+O(N2^{-2m}).
$$
Apply (3) and use $D(t_*)-D(V_*)=O(NH/X)$, a power saving since $H=X^{.1/b+o(1)}$. This proves the first bound of (1) without assuming any independence of the full phases and omitted sums.

### Numerical margin

For explicit lower estimates one can use
$$
 C<.5803,\qquad \gamma>.5772,\qquad
 \ln(20\pi y a(V_*))>5.1089,\qquad b<.69315,\qquad \rho>.83498 .
$$
Indeed $a(V_*)\ge V_*/X>2.6339$ eventually. For the first two constants the integer checks below use $Q=10^{12}$.

~~~python
from math import isqrt

Q = 10**12
primes = [p for p in range(2, 5001)
          if all(p % d for d in range(2, isqrt(p) + 1))]
assert sum(Q // (k * p**(k+1)) + 1 for p in primes
           for k in range(1, 21)) == 580037397628
assert sum(Q // j for j in range(1, 50001)) == 11397003924723
~~~

Divide by $Q$. In the first bound the missing powers in the logarithm series cost less than $2\sum_{n\ge2}n^{-22}<10^{-6}$, and primes above 5000 cost at most $\sum_{n>5000}1/(n(n-1))=1/5000$. In the second use $\gamma\ge\sum_{j=1}^{50000}1/j-\ln(50001)$ and $\ln(50001)<10.8198$. The elementary log and exponential comparisons here follow, for example, from $\pi>3.14159$ and the exponential series through degree 80 on $[0,11]$ with the tail bounded by twice the next term.

Consequently
$$
      \rho D(V_*)>
       .83498\left(\frac{5.1089+.5772-.5803-1/96}{.69315}
                                      -\frac12\right)>5.7204 .
$$
This leaves room for the error in (1). In fact for each sufficiently large $m$ some integer scale of bit length $m$ gives $y=2-O(2^{-m})$. Take the unique $Z=m\exp(w/4)2^k$ in $[2^{m-1},2^m)$ with $k$ integral. Use the largest integer strictly below $Z$ if it stays in that interval, and otherwise use $2^m-1$, just below $2Z$. The coefficient then gains $\rho+o(1)$ over the bound with $y=1$, so at these scales (1) holds with $6.555$ in place of $5.72$. Both margins still vanish as $m$ grows, and both are consistent with (2).

## 6. Counting starts below the leading constant

The second term improves a [frequency estimate](paired-density.md)
at shrinking thresholds. Under the parameter restrictions of Section 1,
each reference separately satisfies, unconditionally,
$$
 \#\{t\in I:C_i(t)\le\rho-5.72/\sqrt B\}\gg X/\sqrt B .             \tag{9}
$$
In fact, restrict to the final $10^{-4}X$ exponents of $I$. Either
both statistics meet this bound in value throughout the first half of
that interval, or for each reference there is a single progression of
translated starts in the interval with $\gg N/\sqrt B$ values at most
$.8$. These latter starts need not be the same for the two references.

We give a direct comparison valid at much finer precision. This part
works for **all** the parameters of the disjoint construction. Keep
$h_0=3H$ and use
$$
 R(t)=\left|\mathbb E_{N\le r<2N} e(-T(t,r))\right|,\qquad
 f_{i,s}(t)=\frac1N\#\{N\le r<2N:C_i(t+(2r-i)h_0+s)\le .8\}.
$$
For either $i$ and every positive integer $W$ such that all indicated
translates through $s=W-1$ stay in the scan,
$$
        \big||M(t)|-R(t)\big|
          \ll 2^{-W}+\sum_{s=0}^{W-1}2^{-s} f_{i,s}(t).             \tag{10}
$$
In particular, this compares both signs of deviation from the exact
omitted modulus with no error from the prime approximation.

Partition $N\le r<2N$ into 32 consecutive blocks with sizes differing
by at most one. Put $z_r=e(d_\infty(t+2rh_0))$. For two indices in
the same or consecutive blocks, the means at their two translated
starts at step $s$ differ by at most $2|r-r'|/N\le1/8+O(1/N)$.
If both tests at this step exceed $.8$, the two phases
$z_r^{2^s},z_{r'}^{2^s}$ have projections above $.6$ on a common
direction by the uniform reference error. They are therefore less
than $1/3$ of a turn apart. Until the first failed step their circular
distance doubles exactly as in Section 5. Hence
$$
 |z_r-z_{r'}|\ll 2^{-W}+
    \sum_{s<W}2^{-s}\big(\mathbf1_{r\ {\rm fails\ at}\ s}
                         +\mathbf1_{r'\ {\rm fails\ at}\ s}\big).
$$
Here failure means a value at most $.8$ in the definition of $f_{i,s}$.

For any two blocks take independent uniform indices in those blocks
and in each intervening block. Apply the triangle inequality along
the chain, using the same-block estimate if the two blocks coincide.
Every block has at least $N/33$ indices. Thus the expected distance
of the two endpoint phases is bounded by the right side of (10) up
to an absolute factor, since the sum of the block failure proportions
is at most $33 f_{i,s}(t)$. Averaging over the two blocks shows that
some $z_{r_*}$ differs from the $z_r$ in mean absolute value by at
most that bound. Replacing all $z_r$ by this one phase in
$M(t)=\mathbb E_r z_r e(-T(t,r))$ proves (10).

For (9), let $J$ be the final $\lfloor 10^{-4}X\rfloor$ points of
$I$, and $J_1$ its first half. Throughout $J$ we still have
$a(t)>2.6338$ eventually, so the numerical calculation with
$5.1088$ in place of $5.1089$ gives $\rho D(t)>5.7203$.
Thus (3) implies
$$
          R(t)\le \rho-5.7202/\sqrt B .
$$
Use $W=\lceil\log_2 B\rceil$ in (10). All translates of $J_1$
in that estimate stay in $J$ since $Nh_0=o(X)$. Whenever
$|M(t)|>\rho-5.72/\sqrt B$ in $J_1$, the weighted sum in (10)
is $\gg1/\sqrt B$ for either $i$. In particular one $s$ has
$f_{i,s}(t)\gg1/\sqrt B$, proving the progression assertion.
If at most half of $J_1$ has this excess then (9) follows at once
from $C_i\le |M|$. Otherwise sum the weighted bound over these
$t$. For fixed $r,s$ the translation in $f_{i,s}$ is injective,
and $\sum_s2^{-s}\le2$, so $\gg X/\sqrt B$ points in $J$ have
$C_i\le .8$. This also implies (9) at sufficiently large scales.
