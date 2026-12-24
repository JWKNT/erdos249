# A larger saving for strict two-position returns

For any fixed $\kappa<\pi^2/3$, $\kappa>0$, the
[two-position construction](two-unit-return.md) can attain
a normalized endpoint error of at most
$$
 \boxed{\displaystyle
         X\exp\left(-\kappa\,\frac{(\ln\ln X)^2}{\ln\ln\ln X}\right)} .
                                                                    \tag{1}
$$
The saving in the exponent grows faster than any constant
multiple of $\ln\ln X\,\ln\ln\ln X$ in the
[earlier estimate](chen-tradeoff.md). We can divide the saving
among four quantities, including the error at the middle step
and the distance between the two centers. The bound itself still
grows as $X^{1-o(1)}$. This is a working proof of an intermediate
result for Erdős #249.

Two ingredients account for the improvement.

* [Allocating small primes across the factors](chen-divisors.md)
  makes both totients divisible by a large common integer $G$.
  Their remaining factors may vary. Section 6 there gives a matching
  upper bound for the gain in the count from this common divisor.
* [A collision bound for varying totients](chen-variable.md)
  handles any set of multiplier pairs, even after grouping by their
  ratios. The three extra primes used there ensure that the
  determinant controlling the common progression can only vanish
  for identical fixed parameters.

No prime-tuple hypothesis or smooth shifted-prime conjecture is used.

## 1. Precise statement

Set $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$. Use
$$
 a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i\ (i\ge3),
 \quad s_i=\sum_{h\ge1}2^{-h}a_{i+h},\quad W(i)=2a_i+a_{i+1}.
$$
For $n>v$ put $\Delta f_j=f_{n+j}-f_{v+j}$,
$M_j=1+v_2(\Delta P_j)$ and $e_j=\Delta s_j/2^{M_j}$.

Fix $0<\sigma<2$, $0<\gamma<2-\sigma$ and $u,w,g,h\ge0$ with
$$
                   u+w+g+h<\frac{\zeta(2)\sigma^2}{2}.          \tag{2}
$$
Let $r_0=\lfloor2B-B^{4/5}\rfloor$ and $r=r_0+\lceil uQ/\ln2\rceil$.
At every sufficiently large $X$ we have $X^{1-o(1)}$ disjoint
pairs $n>v$ in $[2.4X,2.7X]$ such that
$$
 \begin{gathered}
   n-v\ll X\exp(-gQ),\qquad 0<|\Delta a_0|\ll X\exp(-hQ),\\
   W(n)=W(v),\qquad \Delta a_1=-2\Delta a_0,\\
   M_{-1}>r,\qquad (\sigma-o(1))B\le M_0\le r-\gamma B,
   \qquad M_1=M_{-1}+2=o(X),\\
   \Delta P_1=4\Delta P_{-1},\qquad \Delta s_1=4\Delta s_{-1},\\
   X\exp(-(u+w)Q-2B)<|\Delta s_1|\le X\exp(-wQ),\\
   |e_1|=|e_{-1}|\le X\exp(-(u+w)Q)\,2^{-r_0}.
 \end{gathered}                                                   \tag{3}
$$
In fact $M_1\ll X\exp(-gQ)$ and
$|\Delta s_0|\ll X\exp(-\min(w,h)Q)$.

For every such pair the same positions $n-1-K,v-1-K$ with
coefficients $+1,-1$ have odd current pairing for $\gg X/L$
depths $K\in[X,1.03X]$. The three levels are visible at depths
$K,K+1,K+2$. For each of $\gg X/L$ common depths there are
$X^{1-o(1)}$ disjoint pairs with these properties.

For (1) take $\sigma$ close enough to two, $u+w=\kappa$, $g=h=0$.
Choosing $w=\kappa$ alone already gives (1) for the absolute
endpoint differences. Choosing $u=\kappa$ alone gives
$M_{-1}>\kappa Q/\ln 2$. For simultaneous bounds take
$g=h=w=\kappa/3$, $u=0$. The gap, both increments and all three
absolute errors are then $O(X\exp(-\kappa Q/3))$.

## 2. Supply and grouping by two ratios

Use [Sections 1–5 of the divisor construction](chen-divisors.md)
at $s=\lfloor\sigma B\rfloor$, excluding the possible prime of
the individual Chen estimate at scale $2X$. Write $V$ for the
size parameter called $F$ there. In this note $G$ includes both
the odd divisor of that construction and the factor $2^s$.
Take the $P=(1-o(1))N^2$ ordered pairs $(c,d)$ with $d$ twice a
member, $(c,d)=1$ and $(\varphi(c),\varphi(d))=G$. They meet (1)
of the [variable multiplier estimate](chen-variable.md). In
particular the odd prime factors in the reciprocal sum there
are at least $\exp(\Omega(B))$ and $\ln V=O(B^2)$. We have
$$
 \ln\frac{PG}{V^2 L^2}
     =\left(\frac{\zeta(2)\sigma^2}{2}+o(1)\right)Q.             \tag{4}
$$
The lower bound alone suffices. The upper bound follows from
[the counting limit](chen-divisors.md#6-a-matching-upper-bound-for-a-common-divisor).

Write $\varphi(c)=GC$, $\varphi(d)=GD$. For each pair define
$$
    f=\frac{\varphi(c)}c,\quad f'=\frac{\varphi(d)}d,\quad
    b_1=f+\tfrac12 f',\qquad b_2=\frac f{2b_1}.
$$
For every center $n$ in the [supply](chen-variable.md#1-setup-and-supply),
$$
        W(n)/n=b_1+O(Z_1^{-1}),\qquad
        a_n/W(n)=b_2+O(Z_1^{-1}),\quad Z_1=\exp(B^3).
$$
This follows by multiplicativity, since all additional prime factors
are above $Z_1$ and their number is bounded. Also
$b_1=5/4+O(\exp(-c_0B))$ and $b_2=2/5+O(\exp(-c_0B))$
for some $c_0>0$ by the size of the prime factors of $c,d/2$.

Group multiplier pairs by
$(\lfloor b_1\exp(gQ)\rfloor,\lfloor b_2\exp(hQ)\rfloor)$.
There are $O(\exp((g+h)Q))$ groups. Discard those with fewer
than $c_1P\exp(-(g+h)Q)$ members for sufficiently small fixed
$c_1>0$, losing at most half the multiplier pairs. In a remaining
group any match of $W$ has
$$
 |n-v|\ll X\min(\exp(-gQ),\exp(-c_0 B)),\qquad
 |\Delta a_0|\ll X\exp(-hQ).
$$
This uses $W\asymp X$ and $b_1\asymp1$.

## 3. Matching and the strict drop

In a group of size $P_0$, use the supply with $2^{r_0}\mid P_{n-1}$
and keep the more numerous type. We have at least a fixed multiple of
$$
     M=\frac{XP_0}{V^2L^2}
$$
centers. Use the key
$$
  \left(W(n),\quad P_{n-1}\bmod 2^r,\quad
                      \left\lfloor s_{n+1}\exp(wQ)/X\right\rfloor\right).
$$
There are $O(A)$ keys with
$$
          A=(X/G)2^{r-r_0}\exp(wQ),
$$
because $G\mid 2W(n)$. By (2), (4) and the lower bound on $P_0$,
$$
      M/A\gg\exp\left(\left(\zeta(2)\sigma^2/2-g-h-u-w+o(1)\right)Q\right)
                       \longrightarrow\infty.
$$
Consequently every subset with at least a fixed positive multiple of
$M$ centers gives $\gg M^2/A$ ordered pairs of distinct centers
sharing a key, by Cauchy–Schwarz.

Put $k=\lfloor r-\gamma B-s\rfloor$, positive eventually. Among
pairs sharing a key call a pair bad when either
$$
   2^k\mid C(p-1)-C'(p'-1)
      \qquad\text{or}\qquad
   |\Delta s_1|\le X\exp(-(u+w)Q-2B),
$$
where $n=cp,v=c'p'$. Use the [collision bound (3)](chen-variable.md#2-a-uniform-collision-bound)
for this group's $P_0$ pairs with $(k,\lambda)=(k,wQ)$ and
$(0,(u+w)Q+2B)$ respectively. The ratio of the resulting upper
bound to $M^2/A$ is at most
$$
 \begin{aligned}
  &\exp(o(B))\,2^{r-r_0}\left(2^{-k}+\exp(-uQ-2B)\right)\\
  &\qquad\ll 2^{-(2-\gamma-\sigma+o(1))B}+\exp(-2B+o(B))=o(1).
 \end{aligned}
$$
All estimates are uniform in the group. Thus a maximal disjoint
matching of good pairs sharing a key contains $\gg M$ pairs,
since otherwise the remaining centers would force a further good
pair. Summing over groups gives $\gg XP/(V^2L^2)=X^{1-o(1)}$
disjoint pairs. No center can occur in two groups.

On these pairs $2^r\mid\Delta P_{-1}$ and
$$
  1+v_2(\Delta a_0)=s+v_2\big(C(p-1)-C'(p'-1)\big)\le r-\gamma B.
$$
In particular $\Delta a_0\ne0$, and $\Delta P_0=2\Delta P_{-1}
+\Delta a_0$ gives the stated bounds on $M_0$. Equal $W$ gives
both factors of four by the prefix and tail recurrences. It also
gives $\Delta s_0=\Delta s_1/2-\Delta a_0$, proving the middle
error estimate.

## 4. Visibility and odd pairing

Let $R$ be a sufficiently large constant times
$X\min(\exp(-gQ),\exp(-c_0 B))$. Partition the larger centers
into intervals of length $R$. All centers paired in each interval
are contained in an interval of length $2R$. Among the pairs with
$M_{-1}>\lfloor6R\rfloor$, the
[two-approximant calculation](two-unit-return.md#5-pairing-and-visibility)
gives, for any two in the interval with larger centers $n'>n$,
$$
                 |\Delta s'_1|\ge 2^{n'-n-1}|\Delta s_1|.
$$
By the lower and upper bounds on $|\Delta s_1|$ the larger
centers of all these pairs fit in a span $O(Q)$. Hence at most
$O(Q X/R)=X^{o(1)}$ pairs need to be discarded for visibility.
The [translated-prime sieve](two-unit-return.md#6-returning-to-the-two-columns)
now applies without change, since $M_1\ll R=o(X)$. Counting
incidences gives the common depths in Section 1.

If $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is rational with odd
denominator part $q_0$, the visible levels force
$|e_1|\ge1/(2q_0)$ eventually. The right side of (1) exceeds
this. For the argument above the exponent available in (4)
is optimal to leading order at fixed $\sigma$, under the
hypotheses of the common divisor count. The restriction
$\sigma<2$ enters in discarding pairs with highly divisible
first difference. The upper bound on (4) leaves entirely open
the possibility of much closer individual matches.
