# How much the individual prime equations force about a cross gcd

Fix an odd positive denominator $q$ and a nonnegative integer $h$.
Write $E=2^h$, $F=2E$, $a_n=\varphi(n)/2$ for $n\ge3$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$.
Use $L=\ln X$ and $V=\ln L$.

The [scaled anchor argument](scaled-anchors.md#3-matching-two-anchors-in-the-same-piece)
uses integers $b_p,c_p$ with
$$
           2c_p-b_p=q a_p,\qquad \gcd(b_p,c_p)\mid a_p.
$$
It forces a unit cross gcd from about $\exp(\kappa L/V)$
sufficiently rough prime anchors when $\kappa>(1-\lambda)\ln2$.
The following construction shows that this threshold is sharp for
the individual equations, at least for $0<\lambda<1/6$.
It incorporates actual primes, exact local recurrences, many true
label bits and approximations to the real tails. The artificial
coordinates are separate on disjoint intervals. They do **not**
provide a common solution across those intervals, or give evidence
that $S$ is rational.

## 1. Statement

Fix $0<\lambda<1/6$ and $0<\kappa<(1-\lambda)\ln2$.
Take any integer window length $W$ with
$$
             L^5\le W\le \exp(\kappa L/V).
$$
For every sufficiently large $X$ there is a window of length $W$
inside $[2.46X,2.51X]$ with $K=\lfloor W/L^4\rfloor$ selected
anchors $t=Fp$ there. These have prime $p\equiv3\bmod8$,
$a_p$ free of prime factors $\le X^\lambda$, and
$F\mid a_{t-j}$ for $1\le j\le h+1$. There is a fixed $c>0$
so that with $d=\lfloor c\log_2 X\rfloor$ the intervals
$[t-d,t+d]$ are disjoint. On their union one can assign positive
integers $H_i$ with
$$
 \begin{aligned}
 H_i&=2H_{i-1}-q a_i &&\text{on each interval},\\
 \gcd(H_i,q)&=1,\qquad
 H_i+q A_{h+d}(i)\equiv0\pmod{2^{h+d}},\qquad
 |H_i-q s_i|&\le X^{1-4c}.
 \end{aligned}                                                 \tag{1}
$$
Here the recurrence is required when both indices are in the
same interval. Then $b_p=H_t/E$ and $c_p=H_{t-1}/E$ are integers
of opposite parity, $b_p$ odd, each at most $2qX/E$. We arrange
$$
        2c_p-b_p=q a_p,\qquad
        \gcd(b_p,c_p)=g_p\mid a_p,\qquad
        \gcd(b_p,c_r)>1\quad\text{for every ordered pair }p,r. \tag{2}
$$
The $g_p$ are primes larger than $X^\lambda$ and the $a_p$
are pairwise coprime.

In particular even arbitrary fixed powers of $\ln X$ many
such anchors in a polylogarithmic window need not yield a unit
cross gcd from these conditions. At the upper window size,
$K=\exp((\kappa+o(1))L/V)$.

## 2. A supply of primes with a specified factor

Choose $\eta>0$ small enough that
$$
          3\lambda+\eta<1/2,\qquad
          \lambda+\eta+\kappa/\ln2<1 .
$$
We require also that $a_p$ have a prime factor $g_p$ in
$(X^\lambda,X^{\lambda+\eta}]$.
For fixed $h$, choose distinct fixed primes
$r_j\equiv1\bmod 2^{h+2}$, $r_j>F$, for $1\le j\le h+1$,
using the prime number theorem in fixed progressions. Put
$R=8\prod_j r_j$ and impose $p\equiv3\bmod8$ and
$Fp\equiv j\bmod r_j$. This gives a fixed reduced class
$b\bmod R$. No $r_j$ divides $a_p$, since $0<j<F<r_j$.
The conditions on the preceding half-totients follow by
multiplicativity.

Here is the modification of the
[lower linear sieve for rough shifted primes](one-bit-unit.md#1-a-short-interval-of-rough-shifted-primes).
For each prime $g\in(X^\lambda,X^{\lambda+\eta}]$ impose also
$p\equiv1\bmod g$. Sieve by the primes through $X^\lambda$
coprime to $R$ in $a_p$. At squarefree $l$ supported on these
primes the extra condition is $p\equiv1\bmod l$ and the
sieve density is $1/\varphi(l)$. Use main mass
$$
      \frac{\operatorname{li}(2.51X/F)-\operatorname{li}(2.46X/F)}
           {\varphi(R)(g-1)} .
$$
Take $2<s<3$ so close to two that
$\lambda+\eta+s\lambda<1/2$. The level
$Y=(X^\lambda+1)^s$ gives $R gY<X^{1/2-\epsilon}$ for some
fixed $\epsilon>0$. The total absolute remainder summed over
$g$ and squarefree $l\le Y$ is $O_A(X/L^A)$ for each fixed $A$
by Bombieri–Vinogradov at the two endpoints, as in the cited proof.
In fact $g$ is the only prime factor of $gl$ above $X^\lambda$.
Thus the moduli $Rgl$ have no repetitions. The positive lower
linear sieve factor at $s>2$ and the survival product
$\gg_h1/L$ give $\gg X/L^2$ pairs $(p,g)$ after summation,
since $\sum_g 1/(g-1)$ tends to $\ln((\lambda+\eta)/\lambda)>0$.
Primes of $R$ are already avoided in $a_p$.
Any one $p$ occurs only $O_\lambda(1)$ times. Keep one $g_p$
per prime.

Partition into windows of length $W$, allowing overlap at the
final partial window to keep full length. Some window has
$\gg W/L^2$ such anchors. Greedy spacing by more than
$2\log_2 X+2$ costs $O(L)$ per retained anchor, leaving
at least $K$ for large $X$. Distinct $a_p$ there have differences
less than $X^\lambda$, proving pairwise coprimality.

## 3. Independent congruence choices

Choose the smallest $k$ with
$\binom{k}{\lfloor k/2\rfloor}\ge K$.
By the elementary lower bound $2^k/(k+1)$ for that binomial
coefficient,
$$
 k\le \log_2 K+O(\ln\ln(3K))\le(\kappa/\ln2+o(1))L/V.
$$
Take the first $k$ odd primes not dividing $q$ as a set
$\mathcal R$, with product $P$. Their largest member is
$O_q(k\ln(2k))$ by the prime number theorem. Thus
$$
     P\le X^{\kappa/\ln2+o(1)},\qquad \gcd(P,a_p)=1
$$
at every selected prime. Assign distinct subsets
$S_p\subset\mathcal R$ of cardinality $\lfloor k/2\rfloor$
to the anchors.

Let $c=(1-\lambda-\eta-\kappa/\ln2)/8$ and
$d=\lfloor c\log_2 X\rfloor$. Work separately at each anchor
and put $m=h+2d$. Write $a_p=g_p u_p$. Seek
$$
       H_t=E g_p B_p,\qquad
       b_p=g_p B_p,\qquad c_p=g_p(B_p+q u_p)/2 .
$$
Impose the congruences
$$
 \begin{aligned}
 B_p&\equiv1\pmod q,\\
 g_p B_p&\equiv -q A_m(t)/E\pmod{2^{2d}},\\
 B_p&\equiv0\pmod\ell &&(\ell\in S_p),\\
 B_p&\equiv-q u_p\pmod\ell &&(\ell\in\mathcal R\setminus S_p).
 \end{aligned}
$$
Since $A_{h+1}(t)=E$ the second line is well-defined and
makes $B_p$ odd. The moduli are coprime, so these choices give
one progression of step $q2^{2d}P$. We can take $B_p$ within
$O_\lambda(q2^{2d}P)$ of $q s_t/(E g_p)$ while still requiring
$\gcd(B_p,u_p)=1$. Indeed $u_p$ has at most $O_\lambda(1)$ prime
divisors, each larger than $X^\lambda$ and coprime to the step.
Each forbids at most one of a fixed sufficiently long list of
consecutive terms in that progression. Hence
$$
 |H_t-q s_t|\ll_{h,q,\lambda}g_p 2^{2d}P
        \le X^{1-6c+o(1)}.
$$

Propagate by the recurrence in (1) from $t$ in both directions.
The anchor congruence gives $H_t+q A_m(t)\equiv0\bmod2^m$.
Stepping backwards preserves integrality while reducing the
precision by one each time, and stepping forwards preserves
at least the original precision. This proves the local label
conditions in (1). Coprimality to $q$ propagates since $q$ is
odd and $g_p>q$. The errors obey
$H_i-q s_i=2^{i-t}(H_t-q s_t)$, proving the error bound.
The usual bound $s_i\gg X/\ln\ln X$ from the first Euler
product and Mertens' theorem ensures positivity, and
$s_i\le(i+2)/2$ gives the stated upper bounds.

Finally $H_{t-1}=(H_t+q E a_p)/2$ gives the prescribed $c_p$,
which is even since $A_{h+1}(t-1)=0$. As $B_p$ is coprime to
$q u_p$ and odd, the diagonal gcd is exactly $g_p$.
For distinct $p,r$, take any $\ell\in S_p\setminus S_r$.
Then $\ell$ divides both $b_p$ and $c_r$, proving (2).

Section 3 only needs the sample and the size of $g_p$. For
$1/6\le\lambda<1/4$ it therefore gives the same obstruction
conditional on such a supply of anchors with
$X^\lambda<g_p\le X^{\lambda+\eta}$ and
$\lambda+\eta+\kappa/\ln2<1$. The sieve in Section 2 does
not provide those samples for this larger range.
