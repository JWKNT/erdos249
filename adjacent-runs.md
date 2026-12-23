# Four adjacent midpoints from one doubled prime

The [unrestricted scan](experiments/adjacent/free_gap.md) found that
14 of 15 winning one-bit adjacent pairs had earlier endpoint $2p$,
where $p$ is prime $3\bmod4$ and $3\mid2p+1$. We can obtain this
orientation and the [opposite orientation](doubling.md) together.
In fact the same two positions work for four consecutive depths.

Write $a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$A_m(n)=\sum_{j=0}^{m-1}2^j a_{n-j}\bmod 2^m$. For a fixed
integer $b\ge2$ put $\rho=\varphi(b)/b$ and $\nu=v_2(\varphi(b))$.

**Theorem.** Take either of the following choices.

* $b=2$, $h=4$.
* Any fixed $h\ge2$ and $b$ the product of all primes through
  a fixed $y\ge 2h+1$ large enough that
  $\rho<\varphi(h)/(2h)$. Such a $y$ exists by divergence of
  the prime reciprocal sum.

For every sufficiently large $X$ put
$d=\lfloor c\sqrt{\ln X}\rfloor$, $\delta=2^{-d}$ for a sufficiently
small $c=c(b,h)>0$. For **each** $1\le m\le d$ and either common
strict sign there are at least $X^{0.99}$ primes
$p\in[2.45X,2.65X]$ with the following properties. Write $n=bp$.
For all $0\le j<h$ put $m_j=m+\nu+\max(0,j-1)$. Then
$$
 \begin{aligned}
 A_{m_j}(n+j)-A_{m_j}(n+j-1)&=2^{m_j-1}\pmod{2^{m_j}},\\
                0<|s_{n+j}-s_{n+j-1}|&\le n\delta,             \tag{1}
 \end{aligned}
$$
with the indicated sign of every difference. We can require
$v_2((p-1)/2)=m-1$ and in the first case $3\mid2p+1$.

Take $K\in[bX,1.05bX]$ such that $q=n-K$ is prime $11\bmod20$.
There are $\gg_b X/\ln X$ choices by the prime number theorem
in this fixed progression. Then $a_q$ is odd and $a_{q-1}$ even
since $5\mid q-1$. The **same adjacent positions** $q,q-1$
are legal at depths $K+j$, with coefficients $+1,-1$ and odd
current pairing. The weighted columns at these depths reduce
to the labels in (1). When $b=2$ the precisions in order are
$m,m,m+1,m+2$. The case $m=1$ gives the observed orientation
at the second depth.

Four is maximal starting at $n=2p$ if all real differences must
be $o(n)$. Indeed
$$
            2(s_i-s_{i-1})=s_i-a_i.                             \tag{2}
$$
Five such differences would imply $a_{n+j}=a_n+o(n)$ for
$0\le j\le4$. But $a_n/n\to1/4$ and one of $n+2,n+4$ is a
multiple of six for every prime $p>3$, giving
$a_{n+j}/n\le1/6+o(1)$ there.

The theorem gives small errors relative to $n$. It leaves open
the needed improvement relative to $2^{m_j}$.

## 1. Choosing the small factors of the neighboring integers

Put $F(u)=\varphi(u)/u$. We want
$$
                  F(n+j)=\rho+o(\delta)\qquad(0\le j<h).       \tag{3}
$$
This is automatic at $j=0$ by primality. We prescribe at each
prime $r\le Y=2^{30d}$ exactly which of $n+1,\ldots,n+h-1$
it divides. Only nonzero residues of $p$ are used. A prime
dividing $b$ contributes precisely at multiples of $r$, so
the initial product at each $j$ is at least $\rho$.

For $b=2$ begin by fixing $n\equiv-1\bmod3$,
$n\equiv-3\bmod5$ and $n\equiv-3\bmod7$. Including the prime
two gives the three products $2/3,1/2,24/35$, all at least
$\rho=1/2$. For both choices of $b,h$ the remaining primes
exceed $h$ and admit nonzero $p$ avoiding every shift in
$1,\ldots,h-1$.

Use the smooth prime average $\mathcal P_X$ of
[prime transfer](prime-transfer.md) with weight inside
$(2.45,2.65)$ and put $Q=X^{1/100}$. For each odd prime $r$
let $H_r$ be the sum of $|\mathcal P_X\chi|$ over primitive
characters of conductor through $Q$ whose **largest odd prime
factor** of the conductor is $r$. By [the summability estimate](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
$$
                         \sum_r H_r\ll1 .                       \tag{4}
$$

For each product above $\rho$ decrease it using a separate set
of primes $r$ with $n\equiv-j\bmod r$. We can reach a log excess
$x=\ln(\text{product}/\rho)$ in $[0,2^{-3d}]$ using $O_h(d)$
primes per shift, each at most $2^{4d}$. Apart from a fixed
finite initial set all these primes satisfy $H_r\le r^{-1/2}$,
and the primes selected for each shift grow geometrically.

Here are details. For small $x>2^{-3d}$ choose
$r\in[1.1/x,1.3/x]$. The new excess $x+\ln(1-1/r)$ lies
between $0.05x$ and $0.3x$ for sufficiently small $x$. By the
prime number theorem there are $\gg 1/(x\ln(1/x))$ choices,
and (4) excludes only $O(x^{-1/2})$. Choose the small threshold
so these intervals contain enough good primes even after removing
the $O_h(1)$ choices in that interval for other shifts.

To initialize, use disjoint fixed primes above a sufficiently
large threshold for each shift, stopping just before the first
step that would take the product below $\rho$ (stop at equality
if it occurs). This gives arbitrarily small fixed positive
excess or equality. To ensure disjointness from the later
geometric choices, one can partition the available primes in
increasing order cyclically among the $h-1$ shifts from the
start. Each list has divergent reciprocal sum and a fixed
positive share of every sufficiently large interval of the
displayed relative length. The next geometric choice exceeds
the last initial prime since the skipped prime $r'$ has
$x<-\ln(1-1/r')$. These observations prove the claims.

Call the primes with prescribed residue outside the divisors
of $b$ the forced set $\mathcal R$, including $3,5,7$ in the
first case. Thus $\sum_{r\in\mathcal R,\ r>z}H_r=O_h(z^{-1/2})$
for $z$ beyond a fixed threshold, and
$\sum_{r\in\mathcal R,\ r>z}1/r=O_h(1/z)$ there. At every
unforced $r\le Y$ coprime to $b$ impose the avoidance of all
$h-1$ shifts. Primes above $Y$ change any product by
$O((\ln X)/Y)=o(\delta)$, proving (3).

## 2. Forcing the labels and counting the sample

Put $D_*=d+\nu+h$. Require $p\equiv1+2^m\bmod 2^{d+1}$.
For each nonzero $j$ from $-D_*$ to $h-1$, take a distinct
auxiliary prime $q_j\in[2^{40d},2^{40d+1}]$ with
$q_j\equiv1\bmod 2^{D_*+1}$ and $H_{q_j}\le2^{-20d}$.
The [auxiliary prime count](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums)
applies since $D_*-d$ is fixed. Impose
$bp\equiv-j\bmod q_j$. Then $2^{D_*}\mid a_{n+j}$ at all
these shifts. Since $a_n=\varphi(b)(p-1)/2$, the labels
through $D_*$ at $n-1,n,\ldots,n+h-1$ are congruent to
$$
                    0,\ a_n,\ 2a_n,\ \ldots,\ 2^{h-1}a_n .
$$
Subtracting consecutive entries proves the exact midpoint in (1).

The prescribed single class has modulus
$D=2^{d+1}\prod_{r\in\mathcal R}r\prod_j q_j\le X^{1/400}$
for sufficiently small $c$, since $\ln D=O_{b,h}(d^2)$.
Write $I_D$ for $\varphi(D)$ times its indicator. On the other
primes $r\le Y$ coprime to $b$ let $E$ be the avoidance event
of Section 1. Under independent uniform unit residues its mass is
$$
 \omega=\prod_{r\le Y,\ r\nmid bD}(1-(h-1)/(r-1))
                          \asymp_{b,h} d^{-(h-1)}              \tag{5}
$$
by Mertens and the reciprocal sum bound on $\mathcal R$.
We claim that
$$
              \mathcal P_X(I_D1_E)/\omega=\int w+o(1).           \tag{6}
$$
More generally, with any bounded function of a fixed finite
list of residues of $n$ inserted, the right side is multiplied
by its expectation in the corresponding independent conditional
model. Here primes of $b$ give $n=0$, forced primes give their
specified $n$, and at every other prime $n$ is uniform outside
$0,-1,\ldots,-(h-1)$. This description is for fixed primes
as $X\to\infty$.

To prove the claim, apply the [record approximation](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
with length parameter $J=32d+h$ and exponent 2, using only
the primes $r\le Y$ coprime to $bD$. The same proof works
on this subset of the primes. Use the polynomial approximation
to $1_E$ times the observable, of modulus at most one. Each
prime of any fixed observable is eventually within the fully
recorded range. The conductor cutoff $Q_0=\exp(CJ\ln Y)$
satisfies $DQ_0\le Q$ for small enough $c$.
After multiplication by $I_D$ and division by $\omega$, the
pointwise majorant for the approximation error contributes
$O(e^{-2J}/\omega)$ by (4) with conductor one and the pure
powers of two also included as in the original summability
estimate. Indeed the groups are coprime and every coefficient
of $I_D$ has absolute value one. Thus in the character expansion
through $Q$ we can use the actual Fourier coefficients of the
observable times $1_E/\omega$, times the class coefficients.
The total error in replacing polynomial coefficients by actual
ones is again $O(e^{-2J}/\omega)$ by that summability estimate.
Characters of the full group are counted once by primitive
conductor, since each primitive character has at most one lift.

Fix $z$ large enough to include the observable primes, the
divisors of $b$ and the initial forced primes. For terms whose
largest odd conductor prime is $r>z$ there are three bounds.

* At auxiliary primes the total contribution is $O(D_*2^{-20d})$.
* At forced primes the total is $O_h(z^{-1/2})$ by Section 1.
* At unforced primes the coefficient has size $O_h(1/r)$,
  since a nontrivial character averages to zero on all units
  and only $h-1$ residues are omitted. These terms cost
  $O_h(1/z)$ in total.

In the first two cases each coefficient is bounded by one.
The remaining terms **together** are precisely the expansion
obtained by dropping all conditions at odd primes above $z$,
including the corresponding normalization factors. Indeed each
discarded normalized local condition has mean one. For fixed
$z$ all terms of this restricted expansion lie within the
cutoffs for large $X$. Its modulus divides $2^{d+1}$ times a
fixed odd integer. The [prime number theorem used in the conditional comparison](gap-two-labels.md#2-the-conditional-law-is-unchanged-in-the-limit)
applies uniformly in the dyadic class. This treats the pure
powers of two and their products with bounded odd conductors
without summing individual progression errors over growing
moduli. Taking $z$ arbitrarily large proves (6) and the claim.

## 3. A local estimate with the avoidance conditions

Put $e=n+h-1$ and $V=2s_e/e$. Use the probability measure
proportional to the prime weights times $I_D1_E$ and write
$e_0(t)=\exp(2\pi i t)$. We claim that
$$
         |\mathbb E_X e_0(tV)|\ll_{b,h}(1+|t|)^{-4}
                         \qquad (|t|\le 2^{2d}).                \tag{7}
$$
Approximate $V$ by
$$
       Z=\sum_{j=1}^{32d}2^{-j}
              \prod_{r\le Y:\ n+h-1+j\equiv0\bmod r}(1-1/r).
$$
The deterministic error is $O(1/X+2^{-32d}+(\ln X)/Y)$.
Section 2's polynomial comparison applies to $1_E e_0(tZ)$,
since at most $32d+h-1$ hit residues are needed at each prime.
By the summability estimate it suffices to bound the maximum
absolute value of
$$
        \mathbb E_{\rm model}\big[e_0(tZ)\overline\chi\big]       \tag{8}
$$
over **all** twists on the unforced primes, with model residues
already conditioned on avoidance as in Section 2. This is the
normalization by $\omega$ in the previous calculation.

For large $t>0$ truncate to $J_t=\lceil12\log_2 t\rceil$ shifts
and to primes through $t^{12}$, retaining forced factors even
beyond that cutoff. This is within the original ranges.
The expected phase error in (8) is $O(t^{-9})$ since an
unforced hit has probability at most $1/(r-h)$, and
$\sum_{r>t^{12}}1/(r(r-h))\ll t^{-12}$. For fixed small primes
the same bound on the hit probability is used only where
$r>h$. Negative frequencies follow by conjugation.

Use the band $t^\alpha<r\le t^{1/2}$ for $\alpha>0$ sufficiently
small. Each unforced band prime has $r-h$ equally likely states,
of which $J_t$ hit one future shift each. The others are blanks.
The character may have large conductor compared to $t$, since
the cutoffs in Section 2 depend on $d$. At any band prime with
a nontrivial local twist, the sum over records of the absolute
twisted masses is at most
$$
                     (2J_t+h-1)/(r-h).
$$
Indeed the hit records cost $J_t/(r-h)$ and the blank character
sum is bounded by the number of excluded units. If there are
at least $l$ such primes, sum first over their records. The
phase is constant on each joint record after fixing all other
primes, giving a bound $O_l((J_t t^{-\alpha})^l)$ for the
truncated (8). Fix $l$ with $\alpha l>6$.

Otherwise remove those fewer than $l$ primes and the forced
primes from the band. The latter are $O_h(1+\ln t)$ in number
by geometric growth, and all deletions cost
$O_h((1+\ln t)t^{-\alpha})$ in reciprocal mass. Condition
on all remaining variables outside the retained band.
The [marked-prime calculation](gap-two.md#2-fourier-decay)
now applies with hit weight $1/(r-h-J_t)$ relative to a blank.
The band has reciprocal sum above 60 for small enough $\alpha$.
On restoring an early marked prime at $j\le(\log_2 t)/4$ the
phase has frequency parameter $t2^{-j}F_j^{\rm rest}$ between
$t^{3/4}/(C_h\ln t)$ and $t$ by Mertens, using the bounded
reciprocal sum of the forced primes. The removed primes cost
$O_h((1+\ln t)t^{-\alpha})$ in the reciprocal exponential
sum as well. All other steps, including marking sufficiently
many distinct shifts and summing the remaining probabilities,
are unchanged. This proves (7).

## 4. Positivity at the target

Along any sequence of scales and prescribed $m$, pass to a
subsequence on which the local rule for every fixed prime
is eventually constant. Write $U_r$ for the resulting
independent residues of $n$ in Section 2, and put
$$
        F_j=\prod_{r:\ U_r+h-1+j\equiv0\bmod r}(1-1/r),
              \qquad Z_\infty=\sum_{j\ge1}2^{-j}F_j .
$$
The limiting forced primes retain the reciprocal tail and
counting bounds of Section 1. The conditional prime laws of $V$
converge weakly to $Z_\infty$. In fact (6) handles any fixed
finite truncation. At an unforced $r\le Y$ the conditional
probability of a hit at any single shift is
$O(1/(r-h)+e^{-2J}/\omega)$ by the same polynomial comparison
applied to the avoidance and that hit. Every model coefficient
is bounded by the normalized hit probability. Summing with
weight $1/r$ above a fixed large cutoff gives arbitrarily
small mean error, including the forced prime tail by Section 1.
Shifts have geometrically decreasing weights. These estimates
justify the convergence.

For every possible limiting law we claim
$$
                        \Pr(Z_\infty>\rho)>0.                   \tag{9}
$$
For $b=2,h=4$ take $U_r=-8$ at all unforced primes through a
large fixed cutoff. These residues are allowed since $r\ge11$.
The first four shifts after $n+3$ give products through the cutoff
$$
                  1/3,\quad 1,\quad 1/2,\quad 2/3.
$$
Indeed the potential divisors above seven at those shifts divide
one of $-4,-3,-2,-1$ at unforced primes, and a positive integer
at most six at forced primes. The weighted sum is
$1/6+1/4+1/16+1/24=25/48>1/2$.
For the primorial choice take $U_r=1$ at all unforced primes
through a large cutoff. The first shift after $e$ then has
product $\varphi(h)/h$ since primes above $y$ cannot divide
$h+1$ or any $h-j$ with $1\le j<h$. Its contribution alone
exceeds $\rho$. In either case the expected loss from larger
primes can be made arbitrarily small, proving (9).

Choose a fixed $J_0$ with $2^{-J_0}<\rho/2$. Multiply the
first $J_0$ products in $Z_\infty$ by a common $z\in[0,1]$.
These modified variables have continuous densities uniformly
bounded in $z$. The same is true for the unmodified variable
after prescribing allowed residues throughout a fixed number
of prime intervals of bounded total reciprocal sum. Indeed
the proof of (7) in the independent model at all frequencies
can skip the first $J_0$ shifts when marking. Omit the extra
intervals from the band, retain their products at all cutoffs,
and decrease $\alpha$ in terms of the reciprocal sum bound.
The [reciprocal prime sum](carry-density.md#2-an-exponential-sum-over-primes)
is applied on a bounded number of pieces and all product lower
bounds lose only a constant factor. Fourier inversion gives
the uniform density bound.

On (9) the modified variable passes through $\rho$ as $z$
increases from zero to one. Averaging the probability of a
radius-$a$ interval about $\rho$ over $z$ and dividing by $2a$,
each such outcome contributes in the limit the positive
reciprocal of $\sum_{j\le J_0}2^{-j}F_j$. Fatou's lemma and
the uniform bound on densities give a fixed $0<z<1$ with
positive density at $\rho$.

Now take $J_0$ disjoint intervals of large primes, each with
product over **unforced** primes tending to $z$, and with
lower endpoints tending to infinity. This is possible since
the forced primes have summable reciprocals. On the interval
for $j$ prescribe $U_r=-(h-1+j)$ at each unforced prime,
an allowed residue for sufficiently large $r$. These laws
of the original variable converge weakly to the modified law.
At any fixed finite list of shifts each interval eventually
affects exactly its intended shift if present, while the old
random factors removed have negligible mean cost. The intervals
have bounded total reciprocal sum, so the uniform Fourier bound
gives convergence of the densities at $\rho$. For some fixed
intervals the conditional density is positive there, and the
event has positive probability. By continuity the unconditional
density $g$ therefore satisfies $g(\rho)>0$.

## 5. Both signs and all depths

For either sign, choose a nonzero smooth nonnegative function
$\psi$ supported inside $(1/4,1/2)$ or $(-1/2,-1/4)$ respectively.
On the subsequence from Section 4,
$$
      \delta^{-1}\mathbb E_X\psi((V-\rho)/\delta)
                       \longrightarrow g(\rho)\int\psi>0
$$
by [Fourier inversion at shrinking scales](gap-two.md#4-shrinking-the-interval),
using (7) through frequency $\delta^{-2}$. Every sequence has
such a subsequence, so the probability of the respective
interval is $\gg_{b,h}\delta$ uniformly. By (5) and (6) the
count is $\gg\delta\omega X/(D\ln X)\ge X^{0.99}$.

By (3) each $a_{n+j}=n\rho/2+o(n\delta)$ for $0\le j<h$.
At $e=n+h-1$ we have $s_e=n\rho/2+n(V-\rho)/2+O_h(1)$.
Iterating $s_{i-1}=(s_i+a_i)/2$ and using (2) gives
$$
 s_{n+j}-s_{n+j-1}
        =2^{-(h-1-j)}\,n(V-\rho)/4+o(n\delta).
$$
Since $h$ is fixed the leading term has the chosen strict sign
at every step and the magnitude satisfies (1).
