# Higher levels and closer tails for the same two signs

The [two-position theorem](two-unit-return.md) gives a strict
drop and exact recovery. Here we improve its bound for the
normalized endpoint error from a fixed logarithmic saving to
$$
   \boxed{\quad X\exp\big(-\kappa\ln\ln X\,\ln\ln\ln X\big)
          \quad\text{for some fixed }\kappa>4/3 .\quad}        \tag{1}
$$
This is still $X^{1-o(1)}$. We can put the entire saving into
the **real** difference, or into the **binary precision**, or
divide it between the two.

We use published prime estimates, including
[Pascadi's Theorem 1.3(i)](https://arxiv.org/pdf/2505.00653#page=2)
and [Vaughan's inequality](https://arxiv.org/pdf/1309.2730#page=2).
There is no prime-tuple hypothesis or assumption on the
irrationality of the series. This is a working proof.

The [common divisor construction](chen-precision.md) improves
the exponent further by allowing the totients to vary.

## 1. Precise version

Write $L=\ln X$, $B=\ln L$, $Q=B\ln B$ and
$$
 a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i\ (i\ge3),
 \qquad s_i=\sum_{h\ge1}2^{-h}a_{i+h}.
$$
For $n>v$ write $\Delta f_j=f_{n+j}-f_{v+j}$,
$M_j=1+v_2(\Delta P_j)$ and $e_j=\Delta s_j/2^{M_j}$.

Choose $5/2\le a\le a_*$ from the [averaged Chen theorem](chen-average.md),
where $a_*>8/3$. Fix $0<\sigma<2$, $0<\gamma<2-\sigma$ and
$u,w\ge0$ with
$$
                      u+w<(a-2)\sigma.                         \tag{2}
$$
Put $r_0=\lfloor 2B-B^{4/5}\rfloor$ and
$r=r_0+\lceil uQ/\ln 2\rceil$.
At every sufficiently large $X$ there are at least
$X\exp(-(2\sigma+o(1))Q)$ disjoint pairs in $[2.4X,2.7X]$ with
$$
 \begin{gathered}
  0<n-v\ll X B^{1-a},\qquad \Delta a_0\ne0,\qquad
                 2\Delta a_0+\Delta a_1=0,\\
  M_{-1}>r,\qquad
  (\sigma-o(1))B\le M_0\le r-\gamma B,\qquad
  M_1=M_{-1}+2\ll X B^{1-a},\\
  X\exp(-(u+w)Q-2B)<|\Delta s_1|\le X\exp(-wQ),\\
  \Delta s_1=4\Delta s_{-1},\qquad
  \Delta P_1=4\Delta P_{-1},\qquad
  |e_1|=|e_{-1}|\le X\exp(-(u+w)Q)2^{-r_0}.
 \end{gathered}                                                \tag{3}
$$
The same positions $n-1-K,v-1-K$ with coefficients $+1,-1$
give odd current pairing for $\gg X/L$ choices of $K$ in
$[X,1.03X]$ per pair, and all three levels are visible at the
successive depths $K,K+1,K+2$. At each of $\gg X/L$ common
depths one can retain the same lower count up to the $o(1)$
in the exponent.

To obtain (1), take $a>8/3$ and $\sigma$ sufficiently close to two
that $(a-2)\sigma>4/3$, then choose $u+w=\kappa$ in between.
For $u=0$ the middle level stays $O(B)$ and the unnormalized
endpoint differences already satisfy (1). For $w=0$ the entering
level exceeds $\kappa Q/\ln 2$.

## 2. The supply and the available number of keys

Take $Y=\exp(a\sigma Q)$. The [averaged Chen theorem](chen-average.md)
gives $N=Y^{1-1/a+o(1)}$ odd multipliers of common totient
$F=Y^{1+o(1)}$ with
$$
                       v_2(F)=(\sigma+o(1))B .
$$
Here $\ln\ln Y\sim\ln B$. Take an odd member $c$ and twice
another member $d=2c_1$, coprime to $c$. Both $c/F$ and
$d/(2F)$ are $1+O(B^{1-a})$ since each odd member has $O(B)$
factors exceeding $(\ln Y)^a$. With $n\in[2.4X,2.7X]$ there
are at least a fixed positive multiple of
$$
            M:=\frac{XN^2}{F^2 L^2}
             =X\exp(-(2\sigma+o(1))Q)                         \tag{4}
$$
distinct centers
$$
               n=cp,\quad n+1=d\ell q,
$$
where $p,q$ are prime, and $\ell=1$ or a prime between
$X^{.09}$ and $X^{1/2-\delta}$ for a fixed $\delta>0$.
Keep one of these two types, losing at most half the count.

The [entering divisibility proof](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
still gives $2^{r_0}\mid P_{n-1}$ after deleting $o(M)$ centers.
Indeed the recorded primes above $L^{20}$ avoid all prime
divisors of $cd$, which are at most $5(\ln Y)^a$.
The CRT rounding bound there remains $X^{-1+o(1)}$ since
$cd=X^{o(1)}$, and the estimates per multiplier pair remain
$o(X/(cdL^2))$.

By multiplicativity
$$
       a_n=F(p-1)/2,\qquad
       W(n)=2a_n+a_{n+1}=F(2p+\varphi(\ell)(q-1)-2)/2.
$$
There are $O(X/F)$ possible sums. Also
$W(n)/n=5/4+O(B^{1-a})$ by the bounds on the multipliers,
so equal sums already force $|n-v|\ll XB^{1-a}$.

Use as key
$$
  \left(W(n),\quad P_{n-1}\bmod2^r,\quad
             \lfloor s_{n+1}\exp(wQ)/X\rfloor\right).
$$
There are at most $C_0 A$ keys for an absolute constant $C_0$,
where
$$
 A=\frac XF\,2^{r-r_0}\exp(wQ),\qquad
 \frac MA=\exp\big(((a-2)\sigma-u-w+o(1))Q\big)\to\infty.      \tag{5}
$$
The factor $2^{-r_0}$ is essential to the strict drop.

## 3. Matching without losing the window saving

Every subset containing a fixed positive multiple of $M$
centers gives $\gg M^2/A$ ordered pairs of distinct centers
sharing a key, by Cauchy–Schwarz and (5). Take
$$
                 k=\lfloor r-\gamma B-v_2(F)\rfloor .
$$
This is positive for large $X$. Call a pair bad if either
$p\equiv p'\pmod{2^k}$ or
$|\Delta s_1|\le X\exp(-(u+w)Q-2B)$. We count such pairs
over the **whole** sample, requiring the weighted sums to
agree and $|\Delta s_1|\le X\exp(-wQ)$, even ignoring the
prefix condition.

Apply the [joint collision bound](chen-windows.md#5-the-joint-collision-bound)
with parameters $(k,wQ)$ and $(0,(u+w)Q+2B)$. The second
window exponent is below $\ln N=((a-1)\sigma+o(1))Q$ by (2).
The ratio of the resulting upper bound to $M^2/A$ is at most
$$
 \begin{aligned}
  &\exp(o(B))\,2^{r-r_0}
       \left(2^{-k}+\exp(-uQ-2B)\right)\\
  &\qquad\ll 2^{-(2-\sigma-\gamma+o(1))B}
                   +\exp(-2B+o(B))=o(1).
 \end{aligned}                                                  \tag{6}
$$
In the first term it matters that the collision estimate
saves the same window factor as the cost of grouping by the
tail. It also matters that the arithmetic losses are
$\exp(o(B))$, since $\exp(o(Q))$ could swallow the margin.

Make a maximal disjoint matching of good pairs within keys.
It has size $\gg M$, since otherwise a fixed positive multiple
of $M$ centers would remain unmatched, forcing a good pair
among those centers. Now $M_{-1}>r$ and
$$
             1+v_2(\Delta a_0)
                  =v_2(F)+v_2(p-p')\le r-\gamma B .
$$
Since $p,p'$ are odd primes, this level is also at least
$v_2(F)+1$. Thus the prefix recurrence gives the stated
$M_0$. The exact match gives both identities with factor four
and the endpoint bounds in (3).

## 4. Visibility and the unresolved step

Put $R=C_1 X B^{1-a}$ large enough to bound the gaps.
Divide the larger centers into intervals of length $R$.
In each such interval all centers of the selected pairs,
including the smaller ones, lie in an interval of length $2R$.
For pairs with $M_{-1}>\lfloor6R\rfloor$ apply the
[two-approximant calculation](two-unit-return.md#5-pairing-and-visibility)
on this interval of length $2R$. It gives
$|\Delta s_1'|\ge 2^{n'-n-1}|\Delta s_1|$ for any two such
pairs with larger centers $n'>n$. The lower bound for the
real difference in (3) therefore confines all those larger
centers to a span $O(Q)$. Discarding the $O(Q B^{a-1})$ pairs
over all intervals leaves $\gg M$ pairs. This proves the
upper bound on $M_1$ and gives visibility, since $R=o(X)$.
Apply the [same translated-prime argument](two-unit-return.md#6-returning-to-the-two-columns)
to get odd pairing. The factor $L$ lost on going to common
depths is $\exp(o(Q))$.

If the series is rational with odd denominator part $q_0$,
then $|e_1|\ge1/(2q_0)$ for every such pair. The saving in
(1) beats every fixed power of $\ln X$, but the upper bound
itself tends to infinity. In the present proof the room in
(5) comes from the number of equal-totient multipliers. Taking
a much larger multiplier scale increases $v_2(F)$ and removes
the saving in (6). A further argument would have to address
that dependence or force a smaller error inside a matched class.
