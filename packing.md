# Spacing the binary subset sums around a circle

At depth $K$ start at $B=K+3$. For $0\le i<j$ put
$$
 a_n=\varphi(n)/2,\qquad W_i=\sum_{r=1}^K 2^{K-r} a_{B+i+r}.
$$
Place the $N=2^j$ subset sums of the $W_i$ on the circle of
circumference $2^K$ by reducing modulo $2^K$. Let $g(K,j)$ be
their minimum cyclic gap, zero for any collision. Equivalently
$$
 g(K,j)=
 \min_{0\ne y\in\{-1,0,1\}^j}
       \left|\sum_i y_i W_i\right|_{2^K},
 \qquad |z|_M=\min_{p\in\mathbb Z}|z-pM|.
$$
There is no parity constraint here. The maximum possible minimum
gap is the mean gap $2^{K-j}$.

**Theorem.** Put $j=K-\lceil 2\log_2 K\rceil-4$ for large $K$.
The following are equivalent.

1. $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is irrational.
2. At unbounded depths $K$ all $2^j$ subset sums are distinct modulo $2^K$.
3. At unbounded depths $K$,
   $$
       g(K,j)\ge 2^{K-j}/16\ge K^2.
   $$

In the rational case a collision already occurs at
$j=\log_2 K+\tfrac12\log_2\log_2 K+O_S(1)$ or earlier.
[Exact gap calculations](experiments/packing.md) give (3) at
each depth $2^7,2^8,\ldots,2^{20}$. The implication from
irrationality uses the full sequence of depths. It gives no
assertion restricted to powers of two.

## 1. Separation under irrationality

Write $s_n=\sum_{r\ge1}2^{-r}a_{n+r}$ and $x_K=2^{K+2}S$.
Then $s_{B+i}\equiv2^i x_K\pmod1$ and
$W_i=2^K s_{B+i}-s_{B+i+K}$. A nonzero ternary vector has
$0<|U|<N$ for $U=\sum 2^i y_i$, by dominance of the highest
occupied position. Consequently
$$
 \left|\sum y_i W_i\right|_{2^K}
 \ge 2^K\|Ux_K\|_{\mathbb R/\mathbb Z}
        -\sum_{i<j}s_{B+i+K}.
 \tag{1}
$$
Since $s_n\le(n+2)/2$, the final sum is at most
$j(2K+j+4)/2\le 3K^2/2$ for all large $K$.

At infinitely many depths, simultaneously for $1\le U<N$,
$$
       \|Ux_K\|_{\mathbb R/\mathbb Z}\ge 4/(25N).
 \tag{2}
$$
Indeed if (2) fails at every sufficiently large depth, choose
a violating pair $U,p$ at each. The next depth has
$x_{K+1}=2x_K$ and $N'/N\in\{1,2\}$ eventually. Thus
$$
 |2pU'-p'U|<\tfrac4{25}(2N'/N+N/N')<1.
$$
This integer vanishes. The fractions $p/(2^{K+2}U)$ would be
eventually constant with limit $S$, a contradiction.

As $2^{K-j}\ge16K^2$, at every large depth satisfying (2)
we obtain from (1)
$$
 g(K,j)\ge\left(\tfrac4{25}-\tfrac3{32}\right)2^{K-j}
          >\tfrac1{16}2^{K-j}.
$$
This proves the third condition and therefore the second.
The same separation proof works for any positive widths
$j\le K-\lceil 2\log_2 K\rceil-4$ with increments zero or one.
It is the determinant argument from [the height test](target-step.md)
with explicit constants.

## 2. Collisions under rationality

Let $q$ be the odd part of the reduced denominator. Then for
large $K$, $q s_{B+i}$ and $q s_{B+i+K}$ are integers, so
$$
 qW_i\equiv-q s_{B+i+K}\pmod{2^K}.
$$
On the first $h\le K$ positions take a uniform random subset.
Its sum of the $q s_{B+i+K}$ is an integer of variance $O_q(hK^2)$.
By Chebyshev's inequality at least half of the $2^h$ subsets
have sums in an interval containing $O_q(K\sqrt h)$ integers.
For $h=\lceil \log_2 K+\tfrac12\log_2\log_2 K+C_q\rceil$
with $C_q$ sufficiently large this forces two subsets with the
same integer sum. Since $q$ is odd, these subsets also give
equal sums of the $W_i$ modulo $2^K$. Padding with zero digits
proves the claimed failure at all larger widths.

In particular, it would suffice to prove **injectivity alone**
at unbounded depths at any widths satisfying
$j-\log_2 K-\tfrac12\log_2\log_2 K\to+\infty$.
Even $j=\lceil\log_2 K+\log_2\log_2 K\rceil$ would do.
This leaves a gap from the [unconditional short-width estimate](local-injective.md)
for a related test at much shorter depth.
