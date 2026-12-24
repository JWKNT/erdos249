# A supply of equal totients with distinct words at a power of two

This supplies the arithmetic input for [repeated logarithmic jumps](power-ties.md).
It separates the low bits of several shifted totients while
keeping their real values close to fixed linear functions.

Fix an integer $r\ge1$. Put $l=16(r+1)$ and take $k$ sufficiently
large in terms of $r$. Let
$$
 \mathcal J=\{-1,1,\ldots,k-1\},\qquad
 H=\left\lfloor\frac{\delta}{4(r+1)}\log_2 X\right\rfloor,
 \qquad Q=X^{2\delta},\qquad L=\ln X .
$$
Here $\delta>0$ may be any sufficiently small constant depending
on $k$. All asymptotics below are for these fixed choices.

## 1. Supply

At every sufficiently large scale there is a set $\mathcal C$
of $N=\lfloor X^{.65\delta}\rfloor$ odd positive integers of a single
totient with
$$
      Z=\min\mathcal C=X^{\delta+o(1)},\qquad
      \max\mathcal C\le\min(1.01Z,X^\delta).
$$
Set $U=X/Z$. There is a common set $I\subset\{1,\ldots,k-1\}$ of
$l(r+1)$ shifts such that for $\gg U/L^{2k}$ different $u\asymp U$
we have sets $\mathcal C_u\subseteq\mathcal C$ of size
$\gg N/L^{2k}$ as follows.

* The centers $n=cu$ for $c\in\mathcal C_u$ are in
  $[2.4X,2.7X]$ and have the same totient, since $(u,c)=1$.
* For all $j\in\mathcal J$,
  $$
     \varphi(n+j)=\frac{\varphi(|j|)}{|j|}(n+j)+O_k(X^{1-2\delta}).
                                                               \tag{1}
  $$
  In particular for fixed $u$ all these coordinates are strictly
  increasing in $c$, since two centers are at least $u$ apart.
* On **any** $l$ shifts from $I$, the joint values of
  $\varphi(cu+j)\bmod 2^H$ separate all members of $\mathcal C_u$.
  On any single shift in $I$, no residue has more than
  $N2^{-H/4}$ preimages.

In particular, split $I$ in increasing order into $r+1$ batches
of $l$ shifts. One can fix prefix labels modulo $2^{H+k}$
at the end of each batch and still keep a power of $X$ members.
The total cost is $O_k(X^{\delta/4})$. Binning any $O_k(1)$ real
quantities of size $O(X)$ to width $X^{1-\epsilon}$ for sufficiently
small $\epsilon>0$ is affordable as well.

## 2. Multipliers and progression hypotheses

Use the [progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
at scale $X$ with constants $H_0=1000k^2$, $J_0=10H_0$,
conductor list $\mathcal D$, and possible small member $d_*$.
Let $W=(k!)^2$. For $d_*$ reserve odd prime factors above $\ln L$
of product exceeding $L^{J_0}$, stopping at the first crossing,
as in [the same construction](gain-scale.md#3-choosing-the-core-progression).
There are $O_k(\ln L)$ such primes. If there is no such conductor,
reserve none.

Take $y=L^{3.25}$. As in
[the product construction](short-dyadic-collisions.md#4-enlarging-every-group),
the pool of primes in $(y,2y]$ whose predecessors have largest prime
factor at most $y^{.30}$ has size $y^{1-o(1)}$ by
[Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1).
Remove the reserved primes. Thin the pool so that, for every
squarefree product $c$ in it,
$$
                 d/(d,cW)>L^{J_0}\qquad (d\in\mathcal D).         \tag{2}
$$
Indeed for $d\ne d_*$ we have $\ln d>L^{2/3}$. If its pool
divisors have product below $\exp(L^{2/3}/2)$ the bound already
holds. Otherwise, deleting primes independently with probability
$1/2$ removes at least a quarter of those divisors except with
probability $\exp(-\Omega(L^{2/3}/\ln L))$. A union bound
over $L^{O_k(1)}$ conductors preserves (2) and at least a third
of the pool.

Take squarefree products of $\lfloor\delta L/\ln(2y)\rfloor$
different surviving primes. There are at least
$X^{\delta(1-1/3.25)-o(1)}$ choices by the binomial coefficient.
Their totients are supported on primes through $L^{.975}$ with
exponents $O(L)$, hence take only $X^{o(1)}$ values. Keep a
single value and a single multiplicative interval of ratio $1.01$,
then thin to $N$ members. All products have size
$X^{\delta+o(1)}$.

## 3. Prime hits with every cofactor rough

Take $k$ sufficiently large for at least $l(r+1)+1$ prime hits in
[Maynard's Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2)
with level $1/500$, coefficient exponent two and normalized density
$1/2$. Use the positive summands as in
[the rough tuple argument](local-equal-clusters.md#2-choosing-the-multipliers)
so there is also a fixed roughness exponent $\rho>0$ depending
only on $k$. Here we take $\rho$ small enough to pass from
parameter scales $x\ge X^{.99}$ to $X$. Choose
$$
              0<\delta<\min(\rho/4,1/(2000k)).
$$

For each $c\in\mathcal C$ take ordered distinct primes
$q_j\in[Q,2Q]$, $j\in\mathcal J$, avoiding all prime factors of
listed conductors. There are $\gg_k(Q/L)^k$ tuples by the prime
number theorem. Write $M=\prod_j q_j$ and set
$$
       u=u_0+WMw,\qquad 1\le u_0\le WM,\qquad
       u_0\equiv0\bmod W,\qquad cu_0\equiv-j\bmod q_j.
$$
Use
$$
 x=\lceil 2.45U/(WM)\rceil,\qquad x\le w<1.05x,\qquad
                 f_j(w)=\frac{cu+j}{|j|q_j}.
$$
The centers lie in the stated interval. The forms are integral
and distinct with distinct roots over the rationals. They are
units at every prime through $k$ because $(cu+j)/|j|$ is
$\operatorname{sgn}(j)$ modulo each such prime. At a prime
dividing $c$ each is a unit too. At $q_j$ all forms but $f_j$
are units and $f_j$ forbids only one class. Elsewhere each prime
exceeds $k$ and the forms forbid at most $k$ classes. This proves
admissibility and primitivity.

The interval has $x\ge X^{.99}$ and each slope
$a_j'=cWM/(|j|q_j)\le X^{.003}$ satisfies (2) in place of $cW$.
The positive intercepts are at most $2a_j'$. Thus the cited
progression estimate applies, using its fixed upper endpoint
$1.05x$ variant as in
[the progression calculation](avoidance-transfer.md#2-the-progression-and-the-exceptional-sign).
The prime intervals have size and length comparable to
$a_j' x\gg_k X^{1-2\delta}$.
As in [the unweighted tuple count](short-dyadic-collisions.md#2-prime-tuples-in-a-shrinking-interval),
this gives $\gg x/L^k$ parameters with the stated prime hits and
**all** $f_j$ free of prime divisors through $X^\rho$.

We can impose $(u,c)=1$ at negligible cost. For $p\mid c$ the
condition $p\mid u$ fixes one class modulo $p$. In this class
sieve by the $k$ forbidden roots of the $f_j$ at primes up to
a sufficiently small fixed power of $X$ below $X^\rho$, omitting
primes dividing $WcM$ or any nonzero difference of two shifts.
All remaining primes have $k$ distinct roots. The
[upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
as applied in [the coprimality check](short-dyadic-collisions.md#5-prime-predecessors-with-the-marker-and-early-levels)
costs $O_k(x/(pL^k)+X^{.06})$, since the omitted primes have
bounded reciprocal sum. Summation over the $O(L)$ divisors
$p>y$ is negligible.

Sum over the tuples. Each $u$ occurs $O_{k,\delta}(1)$ times
since the arguments have boundedly many prime factors above $Q$.
This gives $\gg U/L^{2k}$ successful parameters per $c$.
At each such incidence choose one tuple and $l(r+1)$ positive
hits. Across all incidences keep one most frequent list $I$ at
constant cost. For every $j\in\mathcal J$ the identity
$$
       \varphi(cu+j)=\varphi(|j|)(q_j-1)\varphi(f_j)
$$
holds because $q_j<X^\rho$ and the factors are coprime.
The roughness gives (1) by the Euler product and the bound
$O_\rho(1)$ on the number of prime factors of $f_j$.

## 4. Joint separation in the low bits

Fix distinct $c,c'\in\mathcal C$ and a set of $b$ positions
in $I$. We claim that the number of common retained parameters
$u$ with
$$
             \varphi(cu+j)\equiv\varphi(c'u+j)\pmod {2^H}
                         \quad\text{at all these positions}
$$
is $O_k(U2^{-bH/2})$. In fact allow all $u$ in $[2U,3U]$
and all possible choices of the two sets of $b$ primes in
$[Q,2Q]$ totaling $2b$ distinct primes. Distinctness across
the two sets holds automatically for actual witnesses. Any
shared prime would divide $j c'-j'c$, which is nonzero since
$c,c'$ are distinct and have only prime factors above $k$.
Its magnitude is below $Q$.

Fix first $u\bmod W2^H$ with $W\mid u$, and choose the $b$
primes for $c$ freely. For a given shift put
$A=(c'u+j)/|j|$, now known modulo $2^H$. A prime hit on the
second side gives
$$
  \varphi(c'u+j)=\varphi(|j|)(q_j'-1)(A/q_j'-1).
$$
The right side is evaluated modulo $2^H$ by inversion of $q_j'$.
The corresponding target on the first side is likewise known.
After removal of $\varphi(|j|)$, a soluble congruence requires
$$
     (q_j')^2-(A+1-t)q_j'+A\equiv0\pmod {2^{H-\nu_2(\varphi(|j|))}},
$$
where $t$ is the reduced target. Any monic quadratic modulo
$2^d$ has $O(2^{d/2})$ roots. Completing the square reduces this
to counting roots of $z^2\equiv v\bmod 2^d$. If $v=0$ the
root is divisible by $2^{\lceil d/2\rceil}$. Otherwise a root has
valuation $a$ with $2a=\nu_2(v)$, and removing $2^{2a}$ leaves
at most four odd square roots, hence at most $4\cdot2^a$
possibilities. The map to the completed square variable costs
at most a factor two.

Since $Q>2^H$, this leaves $O_k(Q2^{-H/2})$ choices at each
second position, even counting arbitrary integers instead of
primes. For each choice of all $2b$ primes, the divisibilities
on both sides and the fixed residue of $u$ specify one class
modulo $W2^H\prod q_j q_j'$, where the product is over the
$b$ positions. This modulus is at most
$W2^H(2Q)^{2k}=o(U)$. Hence summing the elementary interval
bound over all choices gives
$$
          \ll_k 2^H Q^b(Q2^{-H/2})^b\frac{U}{2^H Q^{2b}}
                       =U O_k(2^{-bH/2}),
$$
as claimed.

For $b=l$ the total collision count over all pairs and all
$l$-subsets is $O_k(N^2 U X^{-2\delta})$. Delete the incident
vertices, losing at most $O_k(NU X^{-1.35\delta})$ incidences.
For $b=1$ the total is $O_k(N^2 U 2^{-H/2})$. Delete vertices
whose residue multiplicity at any one hit exceeds $N2^{-H/4}$.
Each such vertex accounts for $\gg N2^{-H/4}$ ordered collisions
at that parameter and shift. Thus this costs
$O_k(NU2^{-H/4})$ further incidences. Both losses are negligible
against $\gg NU/L^{2k}$. Since there are $O(U)$ parameters
and at most $N$ vertices at each, we obtain the asserted number
of parameters and vertices per parameter.
