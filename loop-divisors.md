# Which short translated loops can have a nonzero sum?

Put $a_n=\varphi(n)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$L=\ln X$ and $B=\ln L$. We find a limitation on using an
exceptional totient to force an odd-prime obstruction in the
[translated loop test](translated-loops.md).

* For shifts up to $(1-\epsilon)B\log_2 B$, one can keep
  almost all original positions and have **every** short loop
  sum to zero.
* For shifts $R=O(B)$, apart from a set as small as
  $O_A(X/L^A)$, **one exceptional argument cannot suffice**.
  This applies even when that argument occurs repeatedly.
* More strongly, for $R=O(B)$ a nonzero short loop must either
  touch the very small set above, use **two distinct arguments**
  from a set of size $O_\epsilon(X/L^{1-\epsilon})$, or use
  $\gg_\epsilon\ln\ln B$ distinct failures of a weaker common divisor.

Here short means length at most $L^C$ and starting differences
$|s_e-s_f|\le L^C$ for any fixed $C>0$. These unconditional
restrictions leave open the existence of nonzero loops at
unbounded scales.

## 1. The divisor on a loop

Use the intervals and pairs of [the loop test](translated-loops.md#1-a-loop-test-using-only-the-forward-shifts).
A step $e+r\to f+r$ has weight
$$
           \sum_{j=1}^r 2^{r-j}(a_{e+j}-a_{f+j}),\qquad 0\le r\le R .
$$
On a closed walk of length $l$ with starting differences bounded by
$E$, collect the sum by actual totient argument. Then
$$
 \Delta=\sum_n c_n a_n=\sum_{\rm walk}2^r(s_e-s_f),\qquad
 |c_n|\le l2^R,\qquad |\Delta|\le lE2^R.                         \tag{1}
$$
The middle identity follows from $2s_i-s_{i+1}=a_{i+1}$.
An argument is used only if $c_n\ne0$. All arguments are in
$[X,4X]$ in our ranges. For a simple cycle even $|c_n|<2^R$.
At vertex $n+t$ the outgoing and incoming contributions combine
to $2^t(\mathbf1_{r_{\rm out}>t}-\mathbf1_{r_{\rm in}>t})$ for
$0\le t<R$. Each such vertex occurs at most once.

Let $M$ be the odd part of the product in
[the common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block),
with its $L$ replaced by $B$. Then
$$
            \ln M=B(\ln B-\ln\ln B+O(1)).
$$
At all but $o(X)$ starting positions $e$, every $a_{e+j}$ for
$1\le j\le B^2$ is a multiple of $M$. The same proof covers
$[X,4X]$ by changing the interval length by a bounded factor.
On keeping just those starts, $M\mid\Delta$. If
$R\le (1-\epsilon) B\log_2 B$ and $l,E\le L^C$ then
$l E 2^R<M$ eventually.

In particular the $\lceil X/500\rceil$ disjoint pairs in
[the short-cycle construction](translated-loops.md#2-many-short-cycles-are-guaranteed)
lose only $o(X)$ pairs on this deletion. For $R=\lceil c\log_2 L\rceil$,
$c>0$ fixed, there are still $\gg XR$ independent cycles of length
$O(L)$ by the same graph argument. **All of these have sum zero.**
The count of independent cycles alone cannot prove a split.

## 2. An isolated failure of divisibility

For odd $1<M\le\exp(2B\ln B)$, an integer $1\le D\le\exp(2B\ln B)$
and a list of $N$ nonzero integers $c$, the number of $n\in[X,4X]$
for which
$$
              c a_n\equiv d\pmod M,\qquad 0<|d|\le D            \tag{2}
$$
for some listed $c$ and some integer $d$ is
$$
       \ll X\exp(-B^2/2)+N D X\left(\frac{L}{M}+\exp(-B^2)\right).
                                                                    \tag{3}
$$

Indeed put $T=\exp(B^2)$. Integers with every prime factor at
most $T$ contribute at most
$$
 (4X)^\sigma\prod_{p\le T}(1-p^{-\sigma})^{-1}
      \ll X\exp(-L/B^2+O(\ln B)),\qquad \sigma=1-1/B^2 .
$$
This follows by summing $(4X/n)^\sigma$ and using
$p^{-\sigma}\le e/p$ and the prime harmonic sum.
Those divisible by $p^2$ for some prime $p>T$ contribute
$O(X/T)$. Write each remaining $n=vp$ with $p>T$ prime,
$p\nmid v$, so $2a_n=\varphi(v)(p-1)$.

Fix $v,c$ and let $g=\gcd(c\varphi(v),M)$. Then $g\mid d$
since $M$ is odd. There are at most $2D/g$ choices for $d$
because zero is excluded. For each, $p$ lies in one class
modulo $M/g$, giving at most $4Xg/(vM)+1$ choices, even
counting integers. The factor $g$ cancels from the main term.
Sum over $v\le4X/T$ and over the list to obtain (3).

Now suppose every used $a_n$ except possibly one is a multiple
of the $M$ of Section 1. If $\Delta\ne0$ the exceptional $n$
satisfies (2), with $D=\lceil L^{2C}2^R\rceil$. A common
list for all walks has $N\le 2L^C2^R$. Hence for
$R\le\theta B\log_2 B$ with $0<\theta<1/2$ the exceptional
argument must belong to a set of size at most
$$
                       X M^{-1+2\theta+o(1)} .                   \tag{4}
$$
For $R=O(B)$ this is $X M^{-1+o(1)}$.
If the argument appears **once before collecting terms**, then
$c=\pm 2^j$ for $0\le j<R$. With at most $2R$ choices the
bound improves to $X M^{-1+\theta+o(1)}$ for every
$0<\theta<1$. These sets are uniform over the choice of pairs,
their low bits, and the graph search.

## 3. Allow the common divisor to depend on the walk

Fix $0<\epsilon<1$ and constants $A,C>0$. For
$l,E,2^R\le L^C$ we construct three sets
$\mathcal Z,\mathcal U,\mathcal V\subset[X,4X]$ of sizes
$$
  |\mathcal Z|\ll X/L^A,\qquad
  |\mathcal U|\ll X/L^{1-\epsilon},\qquad
  |\mathcal V|=o(X).
$$
Every nonzero walk must use an argument in $\mathcal Z$, two
distinct arguments in $\mathcal U$, or at least
$c_\epsilon\ln\ln B$ distinct arguments in $\mathcal V$.

Take the odd primes $p\le\sqrt B$ and prescribe powers
$$
     b_p=\lfloor\delta B/(p-1)\rfloor,\qquad
     F(n)=\{p:v_p(a_n)<b_p\},\qquad
     w(F)=\sum_{p\in F}\frac1{p-1}.
$$
Here $\delta>0$ is a sufficiently small constant depending on
$\epsilon$. Put $\mathcal V=\{n:F(n)\ne\varnothing\}$.
The common divisor estimate from Section 1 gives
$|\mathcal V|=o(X)$, as the required powers are smaller.
For some sufficiently large constant $J=J(\epsilon)$,
$$
         \mathcal U=\{n:w(F(n))\ge J\}
              \quad\text{satisfies}\quad
         |\mathcal U|\ll X/L^{1-\epsilon}.                       \tag{5}
$$
We prove this in Section 4.

Suppose there is at most one used argument in $\mathcal U$.
Set it aside. If fewer than $(\ln\ln B)/(2J)$ arguments are
in $\mathcal V$, the union of the remaining failure sets
has weight below $\tfrac12\ln\ln B$. The weight of **all**
the primes considered is $\ln\ln B+O(1)$. Thus the primes
outside the union give a modulus $M'=\prod p^{b_p}$ with
$$
              \ln M'\gg_\epsilon B\ln\ln B,\qquad
              \ln M'\le 2B\ln B ,
$$
using $b_p\ge\delta B/(2(p-1))$ for large $B$ and the prime
harmonic sum weighted by $\ln p$ for the upper bound.
All remaining terms of (1) are divisible by $M'$. Without the
set-aside argument the sum must vanish by size. Otherwise use
(3) with $D=\lceil L^{3C}\rceil$ and all nonzero
$|c|\le L^{2C}$. Take $\mathcal Z$ to be the union of these
exceptional sets over all possible $M'$ satisfying the two
bounds above. There are at most $2^{\sqrt B}=L^{o(1)}$
choices. The union has size $O_A(X/L^A)$ for every fixed $A$.
This proves the alternative.

## 4. Bounding simultaneous failures

Choose $J$ so large that $1-e^{-J}>1-\epsilon/8$.
Any failure set in (5) contains a subset $F$ with
$J\le w(F)\le J+1$ by adding primes one at a time.
Fix such a subset and put
$$
  d=\prod_{p\in F}p,\qquad
  Z=\exp(\exp(B^{3/4})),\qquad
  Y=X^{1/(4H)},\quad H=2\lceil50B\rceil .
$$
Count the distinct prime divisors $q$ of $n$ in $(Z,Y]$ with
$q\equiv1\bmod p$ for at least one $p\in F$. Call the count
$N(n)$. By multiplicativity, $F\subseteq F(n)$ implies
$N(n)\le \delta (J+1)B$, since each such factor contributes
at least one to the corresponding valuation.

Among units modulo $d$ the allowed fraction is
$$
     \rho=1-\prod_{p\in F}(1-1/(p-1))\ge 1-e^{-J}.
$$
The sum of $1/q$ over these primes is $(\rho+o(1))B$ uniformly.
Indeed $\ln d=O(\sqrt B)$ by the prime number theorem, so
$d\le(\ln t)^{1/2}$ for $t\ge Z$. Apply the
[Siegel–Walfisz estimate used in the block proof](prime-collisions.md#1-a-common-divisor-on-a-short-block)
in each unit class and sum the partial summation errors
$O(d/(\ln Z)^3)=o(1)$. Also
$\ln\ln Y-\ln\ln Z=B-o(B)$.

For fixed $t>0$, the same upper Bonferroni calculation as in
[the block proof](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
gives
$$
       \sum_{X\le n\le4X}e^{-tN(n)}
        \ll X\exp(-(1-e^{-t})(\rho+o(1))B)+Xe^{-10B}.
$$
Explicitly, forbid divisibility by each selected $q$ independently
with probability $1-e^{-t}$. Truncating at the even order $H$
costs $O(HY^H)$ in rounding and
$O(X(2B)^{H+1}/(H+1)!)$ in the product estimate.
Take $t$ large enough that $1-e^{-t}>1-\epsilon/8$, then
$0<\delta<1/4$ small enough that $t\delta(J+1)<\epsilon/8$.
Multiplying by $\exp(t\delta(J+1)B)$ gives
$O(X/L^{1-\epsilon/2})$ for each fixed subset.
Summing over at most $2^{\sqrt B}$ choices proves (5).

The argument uses multiplicativity twice. It bounds the number
of arguments missing many small prime powers, then counts the
rare cases where a single remaining argument can supply a
small nonzero residue. Neither estimate gives a lower bound
for nonzero sums when several such arguments occur together.
