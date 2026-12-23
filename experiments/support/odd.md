# The support profile for odd pairing

Use $a_n,W(n),s_n,B$ and the interval $I_K$ of
[the long difference argument](sharp.md). Write $D_o(K,M;z)$ for
the minimum number of distinct signed columns in $I_K$ with
$W_K\equiv z\bmod M$ and **odd** $F_0$.

**Uniform bound.** For each $\epsilon>0$ there are constants
$c_\epsilon,C_\epsilon>0$ such that at **every** sufficiently
large depth $K$, for all powers of two $M\le c_\epsilon K^2$,
$$
    \max_z D_o(K,M;z)
       \le \left(\frac1{3B}+\epsilon\right)\frac MK+C_\epsilon.
                                                               \tag{1}
$$
Here $1/(3B)=0.42669173720766421977\ldots$.

**Conditional profile.** Let $M=M(K)$ be any powers of two with
$M/K\to\infty$ and $M/K^2\to0$. If $S$ is rational with odd
denominator part $q$, then uniformly in $z$, writing
$|x|_M$ for distance to $M\mathbb Z$,
$$
       \frac{K D_o(K,M;z)}M =
              \frac{2}{3B}\frac{|qz|_M}{qM}+o(1).           \tag{2}
$$
In particular the scaled midpoint and maximum both **converge**
to $1/(3qB)$. If $S$ is irrational their lower limits are both
zero by [the result with exact pairing one](law.md#3-irrationality-supplies-every-residue),
since the odd-pairing requirement is weaker. This gives no
unconditional choice between the two outcomes.

## 1. Large tails at every depth

Fix $r\ge1$, $b=2^r$ and $0<\delta<.01$, and take
$(2-\delta)K<n<(2-\delta/2)K$. There are $\gg_{r,\delta} K$
choices of $n$ with
$$
 \sum_{j=1}^r2^{-j}\frac{\varphi(K+n+j)}{K+n+j}\ge B_r-\delta,
 \qquad s_{K+n}\ge AK,\qquad A=(3-\delta)(B_r-\delta)/2 .    \tag{3}
$$
Both $a_n$ and $a_{n+r}$ can be required even, and all the
positions $n,n+r$ distinct over the pool.

For the maximizing residues $t_p$ in $B_r$, require
$K+n\equiv-t_p\bmod p$ for $p\le r$, and $K+n\equiv0\bmod p$
for $r<p\le Z$ with $Z$ sufficiently large and fixed. This
gives one class for $n$ for every $K$. Its modulus exceeds $r$.
The mean total reciprocal sum at these $r$ shifts over prime
divisors $p>Z$ is at most
$r\sum_{p>Z}p^{-2}+O_{r,Z,\delta}((\ln K)/K)$, by counting one
class per shift and prime. Markov's inequality and
$\prod(1-1/p)\ge1-\sum1/p$ give (3) for at least half the class.
Discarding odd entries loses $o(K)$ choices by the
[prime-power characterization](../../halfway.md#2-two-positions-within-42k-of-the-target).
All these positions lie above $1.99K$.

We will use a single column $n_0\in(1.86K,1.87K)$ with
odd $a_{n_0}$, supplied by a prime $3\bmod4$ by the
[prime number theorem in progressions](https://kskedlaya.org/ant/chapter-11.html).
For a final correction of any integer of size $O_C(K)$ we have
$O_C(1)$ signed positions with **even** current entries and
indices below $1.98K$. Split the integer into boundedly many
terms of magnitude at most $4.2K$, and use the
[21-column correction](../../halfway.md#3-exact-small-adjustments),
reducing from the largest dyadic modulus at most $K^2$.
Its prime endpoints are below $2.97K$. It allows any fixed bounded
number of forbidden positions, since these only discard a bounded
number of endpoints in its first step. We thus avoid the anchor
and all previous adjustments.

## 2. The unconditional upper bound

Include $[n_0]$ and take a centered residual modulo $M$.
Use the [long difference](sharp.md#4-a-long-difference)
on the pool of (3). With $b$ distinct remaining parameters
$n=n_1,n_2,\ldots,n_b$ whose labels lie together in an interval
of length $\delta K$, the vector
$$
                          [n+r]-\sum_{i=1}^b[n_i]
$$
has an integer representative for its weighted label between
$gK$ and $2bK$ where $g=b(A-\delta)$. This uses $b+1$ even
entries. Subtract with the appropriate sign until the residual
has magnitude at most $2bK$. This takes at most $M/(2gK)$
steps. Delete the $b$ parameters after each step.
As long as more than $(b-1)(1+M/(\delta K))$ remain the next
selection is possible by pigeonholing. The initial pool has
size $\gg_{r,\delta}K$, so $M\le c_\epsilon K^2$ with a
sufficiently small constant ensures this throughout. Finish with
Section 1. The leading coefficient $(b+1)/(2g)$ tends to
$1/(3B)$ on taking $\delta$ sufficiently small for each $r$
and $r$ sufficiently large. This proves (1).

## 3. The rational profile

Assume $S$ rational. The [tail bound](law.md#1-rational-lower-bound)
gives the required lower estimate for (2) regardless of current
pairing. In particular $qW(n)\equiv-qs_{K+n}\bmod M$ and
$qs_{K+n}$ is an integer in $(0,2qK]$ for large $K$.

Include $[n_0]$ and choose the centered representative $e$ of
$q(z-W(n_0))$ modulo $M$. Then $|e|\le |qz|_M+2qK$.
While $|e|>2qK$, add a fresh column $[n]$ from (3) with sign
opposite to $e$, updating $e$ by subtracting its signed
contribution $-qs_{K+n}$ with that sign. Each step decreases
$|e|$ by at least $qAK$ without crossing zero. Hence at most
$$
                      |qz|_M/(qAK)+O(1)
$$
such columns suffice. This is $o(K)$, so the pool is large enough.

As in [the integer division argument](law.md#2-rational-upper-bound),
when $q>1$ reserve $q-1$ additional positions in
$[1.84K,1.85K]$ in a common class modulo the order of 2 modulo $q$,
all with even current entries. There are enough since only
$o(K)$ entries are odd. Their $qs_{K+n}$ have one common invertible
residue modulo $q$. Add the needed number with positive sign
to make the updated error divisible by $q$. For $q=1$ skip this.
The ordinary integer $e/q$ now has magnitude $O_q(K)$, and since
$q$ is odd it represents the remaining error modulo $M$.
Use Section 1 avoiding the extra positions. This proves
$$
                 D_o(K,M;z)\le |qz|_M/(qAK)+O_{r,\delta,q}(1).
$$
Take $A$ arbitrarily close to $3B/2$ and use $K/M\to0$ to
obtain (2). Both upper bounds (1) and (2) use exactly one odd
entry.
