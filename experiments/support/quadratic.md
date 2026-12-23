# How much of the interval is needed at quadratic precision?

**Theorem.** At every sufficiently large depth $K$, for every
power of two $M\le K^2$ and every residue $z$, there is a
signed sum of at most **$0.5867K$ distinct columns** in
$[K+3,2K+2]$ with odd pairing and weighted residue $z\bmod M$.

The number comes from an upper bound on the real tail distance
that the signs have to cover. Its limiting cost fraction lies in
$(0.5861,0.5867)$. This interval bounds the cost of covering a
prescribed **real distance** $K^2/2$. It gives only an upper bound
on the actual minimum support for an integer midpoint. The binary
phase can make the necessary distance much smaller.

## 1. A limit for the ordered weights

Use $s_{K+n}$, $D_0(z)$, $J_0$ and $w$ from the
[capacity estimate](capacity.md). The estimate gives
$D_0(z)=J_0(w)+O(\ln K)$, since $w\le M/2\le K^2/2$ is uniformly
below $C_0=(15/(2\pi^2)+o(1))K^2$.
Here $J_0$ takes the largest values of $s_{K+n}$ first,
with a possible fractional final position.

Independently choose a uniform residue $u_p$ at each prime $p$,
and a uniform real $X$ in $[2,3]$. Define
$$
 d_j=\prod_{p:\ u_p+j\equiv0\bmod p}(1-1/p),\qquad
 G=\sum_{j\ge1}2^{-j}d_j,\qquad Z=XG/2 .
$$
All the products are positive almost surely because the expected
sum of reciprocals in each is $\sum_p p^{-2}<\infty$.
Thus $Z>0$ almost surely and has no atoms by conditioning on $G$.

The empirical distribution of $s_{K+n}/K$ converges weakly to
the law of $Z$. Indeed first keep finitely many shifts and primes.
The Chinese remainder theorem and Riemann sums give precisely the
corresponding truncated distribution, since $(K+n)/K$ is asymptotically
uniform on $[2,3]$ in each fixed residue class. Replacing
$(K+n+j)/K$ by $(K+n)/K$ costs $O(1/K)$ in the weighted sum.
For a fixed shift the mean error from dropping primes above $y$
is bounded by $\sum_{p>y}p^{-2}+O((\ln K)/K)$ by counting multiples,
and by the same prime sum in the limit. The errors from later shifts
are geometrically small. This proves the convergence.

For $0\le r\le1$ let
$$
 H(r)=\min_{0\le t\le2}\left(rt+\mathbb E(Z-t)_+\right).
$$
This is the integral of the largest $r$ fraction of $Z$. At an
interior $r$, choose $t$ with $\Pr(Z>t)=r$ to see equality.
The same variational formula for the empirical measure allows
fractional positions and gives the largest total real tail at cost
$rK$, divided by $K^2$. The convergence in this formula is uniform
in $r$, since the functions of $t$ are uniformly Lipschitz and
the weights are bounded by two for large $K$. The function $H$
is continuous and strictly increasing from 0 to
$15/(2\pi^2)$ because $Z$ is positive almost surely.

Inverting gives, uniformly over all the stated moduli and targets,
$$
             D_0(z)/K=H^{-1}(w/K^2)+o(1).
$$
It remains to bound $\rho=H^{-1}(1/2)$. In particular, under
rationality with odd denominator part $q$, the cost fraction at the
midpoint for powers of two $K$ and $M=K^2$ would tend to
$H^{-1}(1/(2q))$. Only $q=1$ gives $\rho$.

## 2. A finite calculation and the contribution of the other primes

Take $y=13$, $Q=\prod_{p\le y}p=30030$, and
$g=\mathbb E(G\mid(u_p)_{p\le y})$. For $i\bmod Q$ corresponding
to the chosen residues, write
$$
 g(i)=c\sum_{j\ge1}2^{-j}d_y(i+j),\quad
 d_y(b)=\prod_{p\le y,\ p\mid b}(1-1/p),\quad
 c=\frac1{\zeta(2)\prod_{p\le y}(1-1/p^2)} .
$$
Put $Z_y=Xg/2$ and fix $t=0.714020$. Selecting $Z_y>t$ uses a
fraction $\Pr(Z_y>t)$ and contributes exactly
$\mathbb E[Z_y\mathbf1_{Z_y>t}]$ to the true expectation, by
conditioning. To bound the potential further gain put
$f(v)=\mathbb E_X(Xv/2-t)_+$. Its derivative is continuous, with
second derivative $2t^2/v^3$ on $2t/3<v<t$ and zero outside
the closed interval. Taylor's bound with the Lipschitz derivative
and $\mathbb E(G-g\mid(u_p)_{p\le y})=0$ give
$$
      \mathbb E(Z-t)_+\le\mathbb E(Z_y-t)_+
                    +\frac{27}{8t}\mathbb E(G-g)^2.             \tag{1}
$$

For one shift the expected conditional variance of $d_j$ is
$$
 \prod_{p\le y}(1-2/p^2+1/p^3)\ c^2
   \left(\prod_{p>y}\left(1+\frac{p-1}{(p^2-1)^2}\right)-1\right).
$$
This follows by taking the second moment and subtracting the
second moment of the conditional mean. Bound $c^2\le1$ and the
parenthesis by $a/(1-a)$ for $a=\sum_{p>y}(p-1)/(p^2-1)^2$,
using the exponential series. Call this variance bound $V$.

For distinct shifts with gap at most $y$, no prime above $y$
hits both, so the conditional covariance is nonpositive. Indeed
the joint factor $1-2/p^2$ is at most $(1-1/p^2)^2$.
For other gaps use Cauchy–Schwarz to bound the expected conditional
covariance by $V$. Thus
$$
      \mathbb E(G-g)^2\le (1/3+2^{1-y}/3)V,
$$
by summing $2^{-j-l}$ on the diagonal and over $|j-l|>y$.

## 3. Integer certificate

Run `python3 -B experiments/support/quadratic.py` from the
repository root. The [calculation](quadratic.py) uses all $Q$
classes, 48 shifts with a geometric remainder, integral bounds
on the tail of $\zeta(2)$ and the bound
$\sum_{p>1000}(p-1)/(p^2-1)^2<1/(2\cdot1000^2)$.
For $b=\min(3,\max(2,2t/g))$, the conditional mass and contribution
are $3-b$ and $g(9-b^2)/4$ respectively. Their difference after
multiplying the mass by $t$ gives the excess. In the upper bound
for the excess, rounding the spatial cutoff down by $\le10^{-15}$
includes a possible negative sliver of area below $10^{-15}$,
which is added back as an allowance.

| Quantity | Certified bound |
|---|---:|
| $\mathbb E[Z_y\mathbf1_{Z_y>t}]$ | $\ge0.500003552$ |
| $\Pr(Z_y>t)$ | $\le0.586699574$ |
| $\mathbb E(Z_y-t)_+$ | $\le0.081088324$ |
| $\mathbb E(G-g)^2$ | $\le0.000085471$ |

The first two bounds show $\rho<0.5867$. By (1) and the
definition of $H$, the last two imply
$$
 \rho\ge \frac{1/2-\mathbb E(Z_y-t)_+-(27/(8t))\mathbb E(G-g)^2}{t}
       >0.5861 .
$$
The strict inequality on the upper side absorbs the asymptotic
error in Section 1, proving the theorem.
