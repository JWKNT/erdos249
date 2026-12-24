# Multipliers with an exact common totient divisor

Let $L=\ln X$, $B=\ln L$, $s=\lfloor\sigma B\rfloor$ for fixed
$\sigma>0$. We construct odd squarefree multipliers in a set $\mathcal C$
of size $N$. We can take $C$ to be any sufficiently large fixed
constant. Put $R=\exp(Cs)$.

There are a real number $F$ and an odd integer $G$ such that
$$
 \ln F=Cs^2+O(s),\qquad \ln G=(1+o(1))s^2,\qquad
 \ln\frac{N^2 G}{F^2}\ge (1-o(1))\frac{s^2}{2\ln s}.             \tag{1}
$$
Here $G$ can be squarefree. Section 5 replaces the leading $1$
for both $\ln G$ and the lower bound in (1) by $\zeta(2)$ if prime
powers in $G$ are allowed. Section 6 proves optimality of both
constants for this count.

Each $c\in\mathcal C$ is a product of $s$ distinct primes in $[R,2R]$.
Uniformly in $c$,
$$
 \frac cF,\ \frac{\varphi(c)}F=1+O(R^{-.01}),\qquad
 \varphi(c)=2^s G V(c)
$$
where every prime factor of $V(c)$ is at least $R^{.1}$.
In particular $v_2(\varphi(c))=s$. For $c,c_1\in\mathcal C$ set $d=2c_1$.
Always $(c,\varphi(c_1))=1$, so $(c,\varphi(c))=1$ and
$(d,\varphi(d))=2$. For each $c$, all but $o(N)$ choices of $c_1$
satisfy
$$
 (c,d)=1,\qquad (\varphi(c),\varphi(d))=2^sG.                   \tag{2}
$$
All estimates hold with the additional exclusion of any prescribed
bounded number of odd primes from **both** $c$ and $\varphi(c)$,
including the exceptional prime at scale $X$ in the
[large multiplier estimate](chen-large-uniform.md).

Thus $F$ denotes the center of a narrow size range. The totients
can vary. The number of available multiplier pairs divided by
$F^2/G$ is at least
$\exp((\sigma^2/2-o(1))B^2/\ln B)$, or
$\exp((\zeta(2)\sigma^2/2-o(1))B^2/\ln B)$ in Section 5.
Section 6 proves optimality for the ratio in (1). The
[collision estimate for varying totients](chen-variable.md)
lets us use this count in a [strict two-position return](chen-precision.md).

## 1. Primes with prescribed small part of the predecessor

Take the constant $\eta$ of the
[large multiplier proof](chen-large-uniform.md#21-primes)
for a fixed choice of $\delta$, say $.05$, and take $C>10/\eta$.
Write $p_*$ for the possible exceptional odd prime of that proof
at scale $R$. It is $R^{o(1)}$ and tends to infinity when present.
Let $\mathcal E$ consist of this prime, when present, and all
prescribed exclusions from the statement.

For any odd $u\le e^{6s}$ with $P^+(u)\le 2s^2$ and no prime
factor in $\mathcal E$ there are
$$
            \gg \frac{R}{u(\ln R)^2}                           \tag{3}
$$
primes $p\in[R,2R]$ of the form
$$
       p=2uv+1,\qquad \ell\mid v\ \Longrightarrow\ \ell\ge R^{.1}
          \quad(\ell\ \text{prime}),
$$
with $p$ and $v$ free of primes in $\mathcal E$.

Indeed write $U=2u$. We have $U\le R^\eta$ and
$P^+(U)\le R^{\eta/\ln\ln R}$ for large $s$. The estimate in
[Sections 1 and 2.1](chen-large-uniform.md#21-primes)
at scale $R$ gives
$$
 \sum_{\substack{r\le R^{.3}\\p_*\nmid r}}
 \left|\#\{p\in[R,2R]\text{ prime}:p\equiv1\bmod Ur\}
       -\frac1{\varphi(Ur)}\int_R^{2R}\frac{dt}{\ln t}\right|
 \ll \frac{R}{U(\ln R)^{10}}.
$$
Omit the $p_*$ restriction if absent. This uses the prime
discrepancy proof with fixed multiplier $U$ and prime interval
$[R,2R]$. That proof takes absolute values after character expansion, so applies to every reduced
class, including $1$. The level $R^{.3}$ is below
$\lfloor R/U\rfloor^{1/2-\epsilon}$ there.

Apply the [linear lower sieve](chen-uniform.md#1-linear-forms-and-local-densities)
at level $R^{.3}$ through primes below $R^{.1}$ to
$v=(p-1)/U$ for these primes $p\equiv1\bmod U$, omitting $p_*$.
The density at an ordinary sieving prime $\ell$ is
$1/\ell$ for $\ell\mid U$ and $1/(\ell-1)$ otherwise.
Set the omitted density to zero by removing the $p_*$-part
from $v$ before sieving. The dimension-one condition follows
uniformly by Mertens and the survival product is
$\asymp 1/\ln R$, since at odd primes apart from $p_*$
the ratio to $1-1/\ell$ is either one or $1-1/(\ell-1)^2$,
and omission of $p_*$ changes the estimate by a bounded factor.
The sieve parameter is three, with positive lower function.
This yields $\gg R/(\varphi(U)(\ln R)^2)$ survivors.

If $p_*$ is present, those with $p_*\mid v$ have $v=p_*w$.
Apply the [elementary upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
to $w$ and $Up_*w+1$ through $R^\tau$ for a sufficiently small
absolute $\tau<.1$, skipping $p_*$. The length is
$\asymp R/(Up_*)\gg R^{.9}$. As in the
[exceptional-prime removal](chen-large-uniform.md#3-sieve-with-one-prime-omitted),
keep the actual survival product in the Bonferroni proof.
There is one forbidden class at primes dividing $U$ and two at
the other primes apart from $p_*$. This product is
$\ll (U/\varphi(U))(\ln R)^{-2}$, by Mertens and comparison
of $(\ell-1)/(\ell-2)$ with $\ell/(\ell-1)$ for odd $\ell$.
The cost is therefore
$\ll R/(p_*\varphi(U)(\ln R)^2)$, negligible.

For any other excluded prime $\ell$, a hit on $v$ is impossible
below $R^{.1}$, and otherwise costs at most $R/(u\ell)$
by $v<R/u$. A hit on $p$ costs at most one choice.
This proves (3) uniformly. Denote the set counted there by
$\mathcal P(u)$.

## 2. Allocating the small primes

Put $m=\lfloor s/(2\ln s)\rfloor$, $r=sm$.
Let $G$ be the product of the first $r$ odd primes outside
$\mathcal E$. The prime number theorem gives $P^+(G)\sim s^2$ and
$$
 \ln G=r(\ln r+\ln\ln r-1+o(1))
       =r(2\ln s-1+o(1)).
$$
For example, sum $\ln p_j=\ln j+\ln\ln j+o(1)$ for the $j$th prime,
using Stirling's formula and
$\sum_{2\le j\le r}\ln\ln j=r\ln\ln r+o(r)$.
The bounded omissions cost $O(\ln s)$ in $\ln G$.

Partition the primes of $G$ among $s$ ordered slots with $m$
in each. Denote the products by $u_i$. All $u_i$ satisfy Section 1
since $\ln u_i\le m\ln(2s^2)\le6s$. The number of allocations is
$$
 \mathcal A=\frac{r!}{(m!)^s},\qquad
 \ln\mathcal A=r\ln s+O(s\ln s).
$$
Consequently
$$
   2\ln\mathcal A-\ln G=(1+o(1))r
       =(1+o(1))\frac{s^2}{2\ln s}.                            \tag{4}
$$

## 3. Counting products and controlling common factors

For each allocation take $p_i$ independently from
$\mathcal P(u_i)$ and let $v_i=(p_i-1)/(2u_i)$. Each $v_i>1$
has at most ten prime factors counted with multiplicity. For
a fixed prime $\ell\ge R^{.1}$ the proportion of choices in
$\mathcal P(u_i)$ with $\ell\mid v_i$ is
$\ll(\ln R)^2/\ell$ by (3) and $v_i<R/u_i$. Conditional on one
$v_j$, the probability of a common prime with any particular
other slot is therefore $\ll(\ln R)^2 R^{-.1}$.
The bound holds across two independently chosen tuples as well,
uniformly in their allocations. By a union bound, a proportion
$1-O(s^2(\ln R)^2R^{-.1})$ have pairwise coprime residuals in
all the slots under consideration.

First retain ordered tuples with internally coprime residuals.
Each $p_i$ determines $u_i$ as $((p_i-1)/2,G)$, since the
prime divisors of $G$ are all below $R^{.1}$. A repeated $p_i$
would thus repeat a residual $v_i>1$, which is impossible.
Writing $c=\prod_i p_i$, every retained product occurs exactly
$s!$ times by unique factorization and permutation invariance.
Hence the number $N_0$ of distinct products satisfies
$$
 N_0\ge(1-o(1))
       \frac{\mathcal A R^s}{s!\, G\, (C_1(\ln R)^2)^s}
$$
for an absolute constant $C_1$. The two-tuple estimate shows
that at most $O(s^2(\ln R)^2R^{-.1})N_0^2$ ordered pairs have
any common prime between residuals, since the internally
retained tuples have relative proportion $1-o(1)$ and all
multiplicities are equal.

We have $\varphi(c)=2^s G\prod_i v_i$ with all $v_i$ odd.
Coprimality of the residuals across tuples implies both
conditions in (2), using $\varphi(2c_1)=\varphi(c_1)$.
Also no odd prime in $[R,2R]$ divides any $p_i-1$, a positive
even integer below $2R$. This gives the claimed cross-coprimality
without discarding any more products.

## 4. Narrowing the size range

Partition $[R^s,(2R)^s]$ into $O(s R^{.01})$ intervals of
ratio at most $1+R^{-.01}$. Retain a largest class and call its
lower endpoint $F$. The relative number of bad ordered pairs
in it is at most
$$
 O(s^4(\ln R)^2R^{-.08})=o(1).
$$
Delete products incident to more than the square root of this
upper bound times the class size in bad partners. At most an
$o(1)$ proportion is deleted, which gives (2) for every retained
product. Also $\varphi(c)/c=1+O(s/R)$ for every product.
The bin choice loses only $O_C(s)$ in $\ln N$.
Using $F\le(2R)^s$ and the estimate on $N_0$ gives
$$
 \ln(N^2G/F^2)\ge 2\ln\mathcal A-\ln G-O_C(s\ln s).
$$
This proves (1) by (4).

For later use, for every reduced residue $b\bmod t$ one has
$$
  \#\{c\in\mathcal C:c\equiv b\bmod t\}
     \le N\, t^{-1+6/C}\exp(O_C(s\ln s))
       \qquad (1\le t\le(2R)^s).
$$
Indeed fix an allocation and all but
$j=\lfloor\ln t/\ln(2R)\rfloor$ slots. For a solution the
fixed product is a unit modulo $t$. The remaining product is at
most $t$, hence uniquely specified, and admits at most $j!$
ordered prime factorizations of the required form. By (3)
this bounds the fraction of the original ordered choices by
$j!(C_1(\ln R)^2 e^{6s}/R)^j$. This is at most
$t^{-1+6/C}\exp(O_C(s\ln s))$, since
$j\ln(2R)>\ln t-\ln(2R)$. Sum over allocations and use the
retention and binning estimates above.

## 5. An improvement using repeated small primes

Replace Section 2 as follows. For odd primes $\ell\le s^2$
outside $\mathcal E$ put
$$
 J=\lfloor\ln s\rfloor,\qquad
 m_\ell=\min(J,\lfloor s/\sqrt\ell\rfloor),\qquad
 G=\prod_\ell\ell^{m_\ell}.
$$
Independently for each $\ell$, assign it to $m_\ell$ distinct
slots among the $s$ slots. Thus the individual $u_i$ are
squarefree even though $G$ need not be. By the prime number
theorem, uniformly for $1\le j\le J$ at $T_j=s^2/j^2$,
$$
 \ln G=\sum_{j=1}^J\ \sum_{\ell\le T_j}^{*}\ln\ell
       =(\zeta(2)+o(1))s^2,
$$
where the star omits 2 and $\mathcal E$. For a fixed slot
$\ln u_i$ is a sum of independent variables in $[0,2\ln s]$
of total expectation $\ln G/s<2s$. For $t=1/(2\ln s)$,
$e^{tx}\le 1+(\mathrm e-1)tx$ on this interval. Exponential
Markov therefore gives
$$
 \Pr(\ln u_i>6s)\le\exp((-6+2(\mathrm e-1))st).
$$
Discarding allocations violating $\ln u_i\le6s$ at any slot
costs only an $o(1)$ fraction by a union bound. The retained
allocations are still permutation invariant.

Their number $\mathcal A$ satisfies
$$
 \begin{aligned}
  2\ln\mathcal A-\ln G
     &= \sum_{j=1}^J\ \sum_{\ell\le T_j}^{*}\ln(T_j/\ell)
                         +O(s(\ln s)^2)\\
     &= (\zeta(2)+o(1))\frac{s^2}{2\ln s}.
 \end{aligned}
$$
Indeed expand $\ln\binom{s}{m_\ell}=
m_\ell\ln s-\ln(m_\ell!)+O(m_\ell^2/s)$.
The unrestricted inner sum over primes equals
$\int_2^{T_j}\pi(t)\,dt/t\sim T_j/\ln T_j$, uniformly since
$T_J\to\infty$. Here $\ln T_j\sim2\ln s$ uniformly, and
the total effect of the exclusions is $O((\ln s)^2)$.
The arguments of Sections 3 and 4 apply verbatim, since
$((p_i-1)/2,G)=u_i$ continues to hold. This proves the
improved constants.

## 6. A matching upper bound for a common divisor

The leading constant in Section 5 is optimal for this counting
quantity. Assume $F\ge1$ with $\ln F\le s^{O(1)}$, $G\ge1$
integral, and take **any** $N\ge1$ distinct odd integers $c\le2F$
with $v_2(\varphi(c))\le s$ and $G\mid\varphi(c)$. Then
$$
       \ln(N^2G/F^2)
          \le (\zeta(2)+o(1))\frac{s^2}{2\ln s}.                \tag{5}
$$
This applies also if $G$ includes the common two-part. For
squarefree $G$ the leading $\zeta(2)$ can be replaced by $1$.

Indeed, $c$ has $t\le s$ distinct prime divisors $p_1,\ldots,p_t$,
listed in increasing order. Write $T=c/\operatorname{rad}(c)$,
so $\varphi(c)=T\prod_i(p_i-1)$. Allocate $G$ to the $t+1$
factors, writing $G=\prod_{i=0}^t g_i$ with $g_0\mid T$,
$g_i\mid p_i-1$ for $i\ge1$. This can always be done by
distributing the powers of each prime separately. There are at
most $\tau_{s+1}(G)$ choices, the number of ordered factorizations
into $s+1$ positive factors, by padding with ones. For each such
allocation the tuple of quotients
$$
         T/g_0,\ (p_1-1)/g_1,\ \ldots,\ (p_t-1)/g_t
$$
determines $c$ and has product at most $2F/G$.
Sum the harmonic series in $t$ coordinates after bounding the
remaining count by the product constraint. This gives
$$
 N\le (s+1)\tau_{s+1}(G)(2F/G)(1+\ln(2F))^s.
$$
The contribution of all factors other than $F/G$ and
$\tau_{s+1}(G)$ to the logarithm is $O(s\ln s)$.

At a prime $\ell$, raising its exponent in $G$ from $j-1$ to
$j$ adds $\ln((1+s/j)^2/\ell)$ to
$2\ln\tau_{s+1}(G)-\ln G$. Keep every positive increment to
bound this quantity above by
$$
 \sum_{1\le j\le s/(\sqrt2-1)}
            \sum_{\ell\le (1+s/j)^2}
                   \ln\frac{(1+s/j)^2}{\ell}.
$$
For squarefree $G$ keep only $j=1$. The inner sum at
$Z=(1+s/j)^2$ is $\int_2^Z\pi(t)\,dt/t$. For $j>\sqrt s$
the bound $O(Z)$ costs $O(s^{3/2})$ in total. For $j\le\sqrt s$
the sum divided by $s^2/(2\ln s)$ is $O(j^{-2})$ and tends
to $1/j^2$ for each fixed $j$, by the prime number theorem.
Summing gives (5). This limits the common-divisor count, leaving
open approaches using other arithmetic structure of the sample.
