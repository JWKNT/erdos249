# A single occurrence with the optimal row margin

Consider one fixed start and all $N$ original rows.
Remove a single occurrence of one summand at one address
in one row. No other occurrence of the summand is changed.
The change in each average is at most $2/N$. We obtain
this margin up to $o(1/N)$ in both signed comparisons
at once, on top of lower bounds for the intact gains.
The deleted term is exactly a half turn. It is available
at a prescribed column in a band of depths, on
$N^{1-o(1)}$ different rows.

This uses the unchanged odd pairing and frequency one.
The estimate without the $2/N$ term permits both original
gains to vanish.

## 1. Statement

Use [Abundant Menus](paired-intact-abundant-menus.md)
with its consecutive starts $t$, strict gap $G$, legal
step $h=2p_*\Pi$, $m=1+\lfloor\log_2 X\rfloor$,
$B=\ln m$, $\Pi=\prod_{p\le m/10}p$, full row range
$N\le r<2N$, $N=\lfloor X^{.8}\rfloor$ and original
depths $m,L$. For $i=0,1$ abbreviate
$$
 \begin{aligned}
 A_i&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
 C_i&=\mathbb E_r\cos(2\pi A_i),\qquad
 H_i=\mathbb E_r\|Y_i\|,\qquad
 g_i=\Re\mathbb E_r e(U_i)-C_i,
 \end{aligned}
$$
where $e(x)=\exp(2\pi\mathrm i x)$ and $\|x\|$
is distance to an integer. For a permitted menu
$\mathcal D$ of finite reference tails use
$g_{i,k}=O_{i,k}-C_i$ with the same notation as there.

**Theorem.** At each legal gap and all but $o(1)$ of
its legal step primes, for any such menu at least
$X^{.08}$ starts have the following property.
Write $a=X^{-.05}$. The intact gains satisfy
$$
           g_i\ge aH_i,\qquad g_{i,k}\ge aH_i+2^{-k}m^{-3}
                           \quad (i=0,1,\ k\in\mathcal D).
$$
Pick any remote column $\sigma\in\{0,h,G,G+h\}$.
For all but a vanishing proportion of the depths
$$
          \sqrt m B\le j\le 2\sqrt m B ,
$$
one can specify a divisor $d=\exp(O(\sqrt m B^2))$
from $j$, $t+\sigma+j$ and $m$ alone, before choosing the
row. On each of $N^{1-o(1)}$ rows, deleting only
$\varphi(d)2^{-j}$ with its original sign from the
input $t+2rh+\sigma+j$ of that row yields
$$
 \boxed{\begin{aligned}
  g'_i&\ge (1-1/m)aH_i+(2-o(1))/N,\\
  g'_{i,k}&\ge (1-1/m)aH_i+2^{-k}m^{-3}+(2-o(1))/N .
 \end{aligned}}                                                  \tag{1}
$$
These bounds hold for each of the indicated single deletions.
In each case both references and all requested
tails use the same deletion. The true omissions are
unchanged, and $H_i$ always measures the intact error.
All the estimates are uniform.

## 2. An exact half turn on a long progression of rows

Use the starts of Abundant Menus with its numerical
parameters $\gamma=.0245$, $\beta=.05$, $\lambda=1/m$.
In fact the following construction works at every start.
Write $y=t+\sigma+j$, $H=2h=4p_*\Pi$, and $b=(y,4\Pi)$.
On the indicated interval of depths,
$$
          \sum_j\ln b\ll
          \sqrt m B\sum_{p\le m/10}\frac{\ln p}{p}
                    +\sum_{p\le m/10}\ln p\ll m ,
$$
by counting multiples (the extra factors at two cost
$O(\sqrt m B)$). Thus $\ln b\le\sqrt m$ outside a
vanishing proportion. For each such depth take
$$
          l=j-1-\nu_2(\varphi(b)),\qquad d=b\prod_{u=1}^l p_u,
$$
where $p_u$ are the first $l$ primes above $m^7$
congruent to three modulo four. Indeed $l>0$ by
$\nu_2(\varphi(b))\le\sqrt m/\ln2$. The primes fit below
$2m^7$ by the prime number theorem in this fixed progression.
Thus $d$ has the claimed size and
$\nu_2(\varphi(d))=j-1$.

There is a full class of rows modulo $d$ for which
$d\mid y+Hr$ and $((y+Hr)/d,\Pi)=1$. In fact $b$
divides $y+Hr$ identically. At each prime of $b$ avoid
divisibility of $y/b+(H/b)r$ by that prime, which is
possible since $(y/b,H/b)$ has no small prime factor.
At all remaining primes of $\Pi$ the test is automatic.
At each $p_u$ require $y+Hr\equiv0\bmod p_u$.
Choose any class modulo $d$ implementing these tests
by CRT. On every row in this class the chosen term occurs,
and either sign gives exactly a half turn.

## 3. The common rows

On this progression the two units $e(U_i)$ are both
$1+o(1)$ on at least $(\rho-o(1))N/d$ rows, where
$\rho=\exp(-1/(8\ln2))$. Indeed the remote omission on
the progression has the limiting law of
[Poisson §1](paired-poisson.md), an atom $\rho$ at
one and the rest uniform. To check the extension from
smooth step to step $d$, fix any nonzero integer
harmonic. In Poisson (4) the extra primes dividing the
step cost at most $\sum_{u\le l}1/p_u\le m^{-6}$
before multiplication by $O(X2^{-L})=m^{1+o(1)}$.
None are retained in Poisson (5), whose upper prime bound
is $m^{1+o(1)}$. The CRT estimates for the retained primes
are unchanged, with progression length $X^{.8-o(1)}$.
This proves the same harmonic limits uniformly. Use
shrinking neighborhoods sufficiently slowly and add the
uniform $O(1/B)$ reference tails from
[Disjoint (5)](paired-disjoint.md).

If $H_i\le 4m/(aN)$ then $\|Y_i\|\le X^{-.1}$ outside
$O(mX^{.15})$ rows, negligible even in this class.
Impose that restriction for each such reference.
Every retained row now has $\cos(2\pi A_i)=1-o(1)$
for these references. Hence the single deletion increases
each of their signed gains by $(2-o(1))/N$, since it
negates the actual unit of that row. For any remaining
reference the loss is at most $2/N$ and
$aH_i/m>4/N$. This gives (1) in all cases.

More generally, any $k'\le (\rho-o(1))N/d$ of the
available quiet rows can be changed together if
$k'\le X^{.6}$. Use $4mk'/(aN)$ instead of the
preceding threshold. The exceptional count is now
$O(mk'X^{.15})=o(N/d)$, giving the margin
$(2-o(1))k'/N$.
