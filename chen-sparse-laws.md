# Recovering multiplicativity from sparse prime observations

The [rational comparisons](grid-infinite.md) can preserve a sparse
list of prime dilation laws and the true low bits almost everywhere.
Here we specify an arbitrarily sparse sequence of prime neighborhoods
where agreement suffices to recover every missing multiplicativity
equation. Each odd prime used in the construction contributes only
one dilation law. For functions with rational series we can use
forward observations alone. We do not require the primes in a pair
to have equal weighted sums $W(p)=f(p)+f(p+1)/2$.

Let $f$ be a positive integer-valued function on $\mathbb N_{\ge1}$
with $f(i)\le i$, $f(1)=f(2)=1$, and $2\mid f(i)$ for $i\ge3$. Use
$$
 a_i^f=f(i)/2,\quad P_2^f=0,\quad P_i^f=2P_{i-1}^f+a_i^f\ (i\ge3),\qquad
 T_i^f=\sum_{j\ge0}2^{-1-j}a_{i+j}^f,\qquad
 S_f=\sum_{i\ge1}2^{-i}f(i).
$$
Use the doubling law $f(2u)=(1+\mathbf1_{2\mid u})f(u)$.
For every odd prime $l$ in a set $\mathcal L$ we prescribe only
**one** additional equation at a specified positive $u_l$ coprime to $l$,
$$
                         f(lu_l)=(l-1)f(u_l).                  \tag{1}
$$
Values of $f$ at other primes need not be prescribed. There is no
hypothesis about preservation of the two-adic valuations.

## 1. Observations and conclusions

For any increasing function $F(x)\to\infty$ there is a list with
$\#(\mathcal L\cap[1,x])\le F(x)$ eventually, and a sequence of
observations at scales $X\to\infty$. Each has two primes
$p,p'\in[2.4X,2.7X]$, positive integral precision $H\to\infty$,
and integer weights $0\le A,C<2^H$. We can require $H\le F(X)$ and
$H=o(\ln X)$. We can use any prescribed increasing bound tending to
infinity in place of $F$ for the total number of observed primes
through $x$. The following hold for the same choices independently
of $f$.

1. Among all functions satisfying (1), doubling and the initial conditions,
   the equations
   $$
       A(P_{p+1}^f-p+1)-C(P_{p'+1}^f-p'+1)\equiv0\pmod{2^H}  \tag{2}
   $$
   at every sufficiently late observation characterize $\varphi$.
   This uses only the low $H$ bits of each prefix.
2. For any two functions satisfying (1), doubling and the initial
   conditions, with both series rational, agreement to $o(1)$ of
   the single real measurements
   $$
                      A T_{p+2}^f-C T_{p'+2}^f                \tag{3}
   $$
   forces equality of the functions. Alternatively one can use
   the two separate tails with error $o(1)$ each. The latter
   observation uses no weights.
3. Under (1), doubling and the initial conditions, if $S_f$ is
   rational an explicit forward test detects exactly whether
   $f=\varphi$. Let $Q_X$
   be the odd part of $\lfloor\ln\ln X\rfloor!$. For $l=p,p'$ read
   $R_l^f$ by truncating $Q_X T_{l+2}^f$ to
   $\lceil\log_2(100XQ_X)\rceil$ summands and rounding to the nearest
   integer. The test is
   $$
      A(R_p^f+Q_X(p-1))-C(R_{p'}^f+Q_X(p'-1))\equiv0\pmod{2^H}. \tag{4}
   $$
   If $S_f$ is rational, (4) holds at every sufficiently late
   observation if and only if $f=\varphi$. Thus for the totients
   themselves a failure at unbounded scales proves irrationality.
   We have no proof of such failures.

The weights will encode only a choice of factorization $n=\ell n'$
and the factors of two rough numbers. We use neither $\varphi(n)$
nor $\varphi(n')$ to set a target value.

## 2. A supply lemma

There is an absolute $E$ with the following property. Fix an odd
integer $n\ge1$, a precision $H$, and distinct odd primes
$b_i>2n+H+2$ for $1\le i\le H$, with $2^{H+1}\mid b_i-1$.
For all sufficiently large $X$ we can choose a prime $p$ in any
fixed one of $[2.4X,2.5X]$ and $[2.6X,2.7X]$ such that
$$
 p+1=2n t,\qquad t=q\ \text{or}\ t=q_1 q_2,\qquad
 v_2(\varphi(t))\le E,\qquad p\equiv i+b_i\bmod b_i^2.          \tag{5}
$$
The congruences hold for $1\le i\le H$. The factors of $t$ are
distinct primes exceeding $X^{.09}$.
The constant $E$ does not depend on the fixed data.

Indeed put $m=\prod_i b_i^2$, and let $a$ be the prescribed
residue of $p$ modulo $m$. Then $(m,2na(a+1))=1$. By
[Chen with an extra progression](chen-prog.md), at $c=1,d=2n$,
the count before imposing the valuation bound is at least an
absolute constant times
$$
 \frac{X}{2nm L^2}\mathfrak S(2n)
               \prod_{\lambda\mid m}\frac{\lambda}{\lambda-2},
          \qquad L=\ln X,\qquad
 \mathfrak S(d)=\prod_{\lambda\mid d,\ \lambda>2}
                              \frac{\lambda-1}{\lambda-2} .     \tag{6}
$$
Products over $\lambda$ are over primes. The possible exceptional
prime eventually avoids all fixed factors. All size restrictions
on $n,m$ in that estimate hold once $X$ is sufficiently large.

For fixed $e\ge2$, removing hits where any factor of $t$ is
$1\bmod 2^e$ costs $O(2^{-e})$ times (6), with an absolute
implied constant for sufficiently large $X$. To see this take
$t=lq$ where $l=1$ or $l$ is the smaller prime. At fixed $l$
we have $(l,2nm)=1$. The variable $q$ lies in a single class
modulo $m$ and the two prime tests are $q,2nlq-1$. Requiring
$q=1\bmod 2^e$ restricts to a class of step $2^e m$.
The parameter interval has length $\asymp X/(2nlm2^e)\gg X^{.48}$
for large $X$ at fixed data. The
[two-form upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
through a sufficiently small fixed power of $X$ gives a bound by
(6) times $O(2^{-e}/l)$. Indeed keep the actual survival product
as in [the last paragraph of the progression proof](chen-prog.md).
At odd primes there are zero forbidden roots for divisors of $m$,
one for divisors of $2nl$ and two otherwise. Relative to two
ordinary roots the extra factor at $l$ when prime is at most two.
This upper bound remains valid if $l$ exceeds the sieve cutoff,
since the extra factor is at least one. The factor at two is bounded.
Both prime tests exceed the sieve cutoff.
Without the extra condition on $q$ the same bound costs
$O(1/l)$ instead. Sum the former over $l=1$ and all eligible
primes $l$, and the latter only over primes $l\equiv1\pmod{2^e}$.
The full reciprocal sum for
$X^{.09}<l\le 2\sqrt X$ is bounded and the restricted one
is $O(2^{-e})$ by the
[prime number theorem in a fixed progression](https://kskedlaya.org/ant/chapter-11.html)
and partial summation. In fact the latter sum is
$\ln((1/2)/.09)/\varphi(2^e)+o_e(1)$. This proves the removal estimate.
Fix $e$ sufficiently large once and take $E=2e$.
This proves (5), still with a positive
constant times (6) choices.

## 3. Encoding one missing prime law

List all odd integers $n>1$ with each occurring infinitely often.
At the next stage choose one such $n$, let $\ell$ be its least
prime divisor, $n'=n/\ell$, and put
$$
             b=\ell-1+\mathbf1_{\ell\mid n'}.
$$
Choose $H$ tending to infinity with the stage and satisfying
$H>2E+1+\log_2 n$. Use (5) for $n$ and $n'$ at the same sufficiently
large scale in the two separate intervals, using disjoint auxiliary
primes. Write $p,t$ and $p',t'$ for the results. All factors of
$t,t'$ are distinct across the two choices. More precisely, we can
ensure this by choosing $p$ first and deleting from the second
interval the choices for which $p'+1$ is divisible by a prime
factor of $t$. This costs $O(X^{1-.09})$ at fixed
data, negligible compared to (6).

Give $p$ its one equation (1) with $u_p=1$. For a prime factor
$q$ of $t$ in increasing order prescribe (1) with $u_q$ equal
to $2n$ times the product of the preceding factors. Finally use
(1) at $b_i$ with $u_{b_i}=(p-i)/b_i$, a unit there by (5).
Do the same on the primed side. These primes are distinct, since
$2nt=p+1$, $2n't'=p'+1$, the rough factors are $\le1.36X$
and the auxiliary primes are fixed before taking $X$ large.
At each stage choose all new primes above the previous scale and
above every prime used so far. A bound on how many will be added
is $2H+6$, known beforehand. Require $F$ already to exceed the
total count including this bound at the smallest new prime.
The $b_i$ may be arbitrarily large by Dirichlet's theorem.
Then choose $X$ sufficiently large for all remaining requirements,
including $H\le F(X)$ and $H=o(\ln X)$ along the construction.
To impose a second growth bound on the number of observed
primes, take the minimum of the two bounds at the outset.
This proves the sparsity assertions.

In particular the laws give
$$
 2^H\mid a^f_{p-i}\quad(1\le i\le H),\qquad
 f(p)=p-1,\qquad f(p+1)=\varphi(t) f(n)
$$
where the last equality uses doubling at odd $n$. Thus
$$
     P_{p+1}^f\equiv p-1+c f(n)\pmod {2^H},
                     \qquad c=\varphi(t)/2.
$$
Use the corresponding formula with $c'=\varphi(t')/2$ at $p'$.
Choose $A=c'\bmod 2^H$ and $C=bc\bmod 2^H$ in the specified range.
The left side of (2) equals
$$
                      cc'\{f(n)-bf(n')\}\pmod {2^H}.           \tag{7}
$$
Since $v_2(cc')\le 2E$ and $|f(n)-bf(n')|\le n$, vanishing
is equivalent to the exact equation $f(n)=bf(n')$.
Repeated tests give every odd argument by induction, and doubling
recovers all the rest. This proves assertion 1.

## 4. Transferring to a real observation

The identity
$$
          P_{l+1}^f+T_{l+2}^f=2^l(S_f-3/4)                    \tag{8}
$$
shows that if $S_f$ is rational with odd denominator part $q$,
then $qT_{l+2}^f$ is integral for $l=p,p'$ at every sufficiently
late stage and congruent to $-qP_{l+1}^f$ modulo $2^H$.
Here $l-H\to\infty$. For two functions with rational sums as in
assertion 2 take a common odd denominator part. The difference
of their observations (3) is in $q^{-1}\mathbb Z$ eventually.
If it tends to zero it vanishes eventually. The same is true
for the separate tails if read individually to $o(1)$. Subtract
(8) in the weighted comparison and cancel $q$ modulo $2^H$.
By (7) the differences $f(n)-bf(n')$ are the same for the two
functions, since $2n<2^{H-2E}$ by the choice of precision.
Induction proves the claimed uniqueness.

For assertion 3, $q\mid Q_X$ eventually. For $J=\lceil\log_2(100XQ_X)\rceil$
the error before rounding is bounded by
$$
 Q_X\sum_{j\ge J}2^{-1-j}\frac{l+2+j}{2}
     =Q_X2^{-J}\frac{l+3+J}{2}<\frac14
$$
for large $X$, since $J=O(\ln X)$. Thus $R_l^f$ gives the exact
integer $Q_X T_{l+2}^f$ in the rational case. Equation (8) turns
(4) into (2) upon cancellation of the odd multiplier, proving the
result.

In particular, suppose a rational comparison satisfying (1) and
doubling agrees with the true data on the outcome of (4) at
all sufficiently late probes. If the comparison differs from
$\varphi$, then (4) fails infinitely often for the true data,
proving irrationality. Existence of such a distinct comparison
is open.

## 5. Many detecting primes using only laws at larger factors

Here is a tradeoff between the number of allowed prime dilations
and the number of unavoidable disagreements. In this variant
assume $f(p)=p-1$ at primes,
$v_2(f(m))\ge v_2(\varphi(m))$ at all $m$, and doubling as before.
For odd primes assume only
$$
             f(pu)=(p-1)f(u)\qquad (u\le p^{.92}).
$$
Write $P_i=P_i^\varphi$. If $f\ne\varphi$, there is a **fixed**
$H$ such that for every sufficiently large $X$ at least
$c_f X/(\ln X)^2$ primes in $[2.4X,2.7X]$ satisfy
$$
                       P_{p+1}^f\not\equiv P_{p+1}\pmod{2^H}.
$$
Here $c_f>0$ is independent of $X$.
In particular, agreement outside $o(X/(\ln X)^2)$ exceptional
primes at any diverging precision forces equality. For two such
functions with rational series, any difference likewise forces
a discrepancy bounded below by a positive constant in the
individual forward tails $T_{p+2}$ at this many primes.

Indeed choose a fixed odd $n$ where $f(n)\ne\varphi(n)$.
Use the [smaller factor refinement](chen-22.md#2-a-quantitative-restriction-on-the-smaller-factor)
at $c=1,d=2n$ without the auxiliary congruences. We can require
$q_1\le X^{.47715}$ when $t=q_1q_2$ with $q_1<q_2$.
We may still arrange $v_2(\varphi(t))\le E$ for a fixed $E$ by
the upper sieve in Section 2 with $m=1$, enlarging $E$ if needed
for the smaller numerical margin. Take $H>E+1+\log_2 n$.
By the [predecessor estimate](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
at the same fixed multipliers, the additional restrictions
$2^H\mid a_{p-i}$ for $1\le i\le H$ discard $o(X/L^2)$ hits.
Indeed that argument conditions on just the two roughness tests
and bounds the exceptions before imposing the smaller factor cutoff.
The same divisibilities hold for $f$ by the valuation assumption.
In the semiprime case $q_2\gg_n X^{.52285}$, so
$2nq_1\le q_2^{.92}$ for large $X$ since $.47715<.92\cdot.52285$.
Also $2n\le q_1^{.92}$. The prime case requires only $2n\le q^{.92}$.
We therefore recover the single-prefix formula of Section 3
for both functions, and their difference
$\varphi(t)(f(n)-\varphi(n))/2$ does not vanish modulo $2^H$.
The count follows. For two distinct functions use an odd $n$
where they differ, and use (8) with a common odd denominator
part $q_0$ to get a forward separation at least $1/q_0$.
