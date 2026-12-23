# Four prime columns with many translated units

Put $a_n=\varphi(n)/2$, $F_j(y)=\sum_n y_n a_{n+j}$ and

$$
 W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j},\qquad
 W_K(y)=\sum_n y_n W_K(n).
$$

For $K\ge m$ the residue of $W_K(n)$ modulo $2^m$ depends only on the
endpoint $e=n+K$ through

$$
 A_m(e)=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod{2^m}.
$$

This permits selecting endpoint differences, their common translation,
and the depths separately. The [experiment](README.md) uses the full
quadratic modulus. The following unconditional result applies to
smaller moduli. A [variant with a bounded middle gap](triples.md)
raises the constant to $0.46018\ldots$ with fewer prime translations.

**Theorem.** Let $\theta=0.4736$, fix

$$
 0<c<\sqrt{\frac{55\theta}{164}}=0.39853\ldots,
 \qquad m=\lfloor c\sqrt{\log_2 X}\rfloor.
$$

For every sufficiently large $X$ there are at least

$$
 X^3\,2^{-2m^2-O_c(m\log m)}
$$

distinct quadruples $e_1<e_2<e_3<e_4$, each with $\gg X/(\log X)^4$
distinct depths $K\in[X/2,4X/5]$ with the following properties.

* All four $n_i=e_i-K$ are primes in $[K+3,2K+2]$.
* Writing $y$ for the vector supported there with signs $(+,-,-,+)$,
  one has $F_0(y)=1$ and $W_K(y)\equiv2^{m-1}\pmod{2^m}$.

In particular at the largest such $K_*$ the same vector has
$F_{K_*-K}(y)=1$ at all those shifts. We may take
$X=2^{((m+1/2)/c)^2}$ along integer $m$ to get
$m=\lfloor c\sqrt{\log_2 K}\rfloor$ throughout the interval.

The irrationality test needs much higher precision, for example
$m=\lfloor2\log_2 K\rfloor$. These witnesses leave irrationality open.

## 1. Many prime translations for almost all admissible shapes

Choose independent integers

$$
 .005 X\le a\le .010 X,\qquad .015 X\le b\le .020 X
$$

and offsets

$$
 (d_1,d_2,d_3,d_4)=(0,2a,2b,2a+2b+2).
$$

The outer sum minus the inner sum is 2. Thus any four primes $p+d_i$
give the desired unit. Call the shape admissible if the offsets miss
some residue modulo 3. The offsets are even and cannot exhaust a prime
modulus $\ge5$, so this is the only local test. Exactly five of the nine
possibilities for $(a,b)\bmod 3$ pass, namely $(0,0),(0,2),(2,0),(1,1),(2,2)$.

**Claim.** For any fixed interval $J=[l,r]\subset(0,\infty)$ of positive
length, all but $o(X^2)$ admissible shapes satisfy

$$
 R_J(a,b)=\#\{p\in XJ:\ p+d_i\text{ all prime}\}
 \gg_J X/(\log X)^4.
 \tag{1}
$$

This holds simultaneously for any fixed finite collection of such
intervals.

To prove it, write $\nu_\ell$ for the number of offset classes modulo
the prime $\ell$ and put

$$
 g_\ell(a,b)=\frac{1-\nu_\ell/\ell}{(1-1/\ell)^4},\qquad
 B_\ell=\mathbb E_{\bmod\ell}g_\ell,\qquad
 C_\ell=\mathbb E_{\bmod\ell}g_\ell^2.
$$

Let $\mathbb E$ average over the shape box and define
$T=R_J(\log X)^4/(X|J|)$ and $G_z=\prod_{\ell\le z}g_\ell$.

We use [Green and Tao, *Linear equations in primes*, Corollary 1.7,
(1.6) and (1.8)](https://arxiv.org/pdf/math/0606088#page=10)
for systems of complexity at most two. The four forms $p+d_i$ in
$p,a,b$ have any three gradients independent. For the second moment
take both $p+d_i$ and $p'+d_i$ in $p,p',a,b$. For any target, place
its copy with the other base variable in one class, both copies of two
other roles in a second, and both copies of the last role in a third.
The target is outside the first linear span by the base variables.
In the other classes first restrict to $p=p'$. Independence of the
three gradients then excludes the target. In particular the affine
span condition holds. All coefficients are fixed and all regions are
boxes of side lengths comparable to $X$. The first and second moment
local factors are $B_\ell,C_\ell$ respectively, by averaging first over
$p$ or the independent pair $p,p'$ modulo $\ell$. Both are
$1+O(\ell^{-2})$ for large primes by the same paper's Lemma 1.3.

For fixed $z$ we obtain

$$
 \begin{aligned}
 \lim_{X\to\infty}\mathbb E T^2&=\prod_\ell C_\ell,\\
 \lim_{X\to\infty}\mathbb E G_z^2&=\prod_{\ell\le z}C_\ell,\\
 \lim_{X\to\infty}\mathbb E(TG_z)
 &=\left(\prod_{\ell\le z}C_\ell\right)\prod_{\ell>z} B_\ell.
 \end{aligned}
$$

The middle formula is ordinary residue counting. For the last one
fix $a,b$ in classes modulo $\prod_{\ell\le z}\ell$, substitute these
progressions into the four forms and apply the same theorem. Complexity
is unchanged because this is an invertible affine substitution over
the rationals. At small primes the local factor is the specified
$g_\ell$ instead of $B_\ell$, and at larger primes nothing changes.
Multiplying by $G_z$ and averaging the classes proves the formula.

Thus $\lim_{z\to\infty}\lim_{X\to\infty}\mathbb E(T-G_z)^2=0$.
For admissible shapes $G_z$ is uniformly bounded below by a positive
constant since $\nu_2=1,\ \nu_3\le2$ and
$\prod_{\ell\ge5}(1-4/\ell)/(1-1/\ell)^4>0$ with the product taken
over the whole ratio. This proves (1) by the second moment inequality.
The exceptional set depends only on the shape variables, an important
point when choosing rare endpoints.

## 2. A movable distinguished coefficient

Fix any shape from the box. We produce
$X\,2^{-2m^2-O_c(m\log m)}$ distinct first endpoints $e$ in
$[5X/4,7X/4+O_c(1)]$ with

$$
 A_m(e)\equiv 2^{m-1},\qquad A_m(e+d_i)\equiv0\quad(2\le i\le4)
 \pmod {2^m}.
 \tag{2}
$$

Choose $\alpha>1/\theta$ so that $\beta_0=1/(2\alpha c^2)>82/55$.
Use [the sieve in one residue class](../../rough-endpoint.md#2-a-sieve-in-one-residue-class)
with a fixed closed interval $[82/55+\eta,B]$ containing $\beta_0$
in its interior, and let $C$ be the resulting positive integer bound
on $v_2(\varphi(u))$. We seek a center

$$
 E=2^{m-C+1}u,\qquad u\text{ odd},\quad v_2(\varphi(u))\le C.
$$

Then $m-C\le v_2(\varphi(E))\le m$. Once $E$ is found, set

$$
 j_0=m-v_2(\varphi(E)),\qquad e=E+j_0.
$$

The contribution $2^{j_0}a_E$ to $A_m(e)$ has exact valuation $m-1$.
To handle the other contributions for every possible $0\le j_0\le C$,
use the disjoint intervals $[d_i-m+1,d_i+C]$, omitting $h=0$.
For each integer $h$ in the interval indexed by $i$ prescribe

$$
 2^{b_h}\mid\varphi(E+h),\qquad b_h=m+1-\max(0,d_i-h).
$$

Indeed $h=d_i+j_0-j$ gives $j\ge\max(0,d_i-h)$.
Every term other than the distinguished one therefore vanishes
modulo $2^m$, giving (2). In total

$$
 \sum_h b_h
 =4\left(\sum_{j=0}^{m-1}(m+1-j)+C(m+1)\right)-(m+1)
 =2m^2+O_c(m).
 \tag{3}
$$

We detail the supply of centers because some shifts are comparable
to $X$. Set $s=\lceil8\log_2 m\rceil$ and $q_h=2^{s+b_h+1}$. By the
[prime pools from Harman's bound](../../harman.md#2-replacing-the-auxiliary-pools)
there are $\gg_\alpha q_h^{\alpha-1}/\log q_h$ primes $P_h$ with

$$
 \frac{q_h^\alpha}{(\log(q_h^\alpha))^2}<P_h\le q_h^\alpha,
 \qquad P_h\equiv1+q_h/2\pmod{q_h}.
$$

Discard the primes dividing $h$ and any already chosen primes.
The former cost $O(\log X)=O_c(m^2)$ since $h\ne0$ and $|h|=O(X)$.
The latter cost $O_c(m)$. These losses are negligible even in the
smallest pool. Thus the same lower bound up to a constant holds
at each step.

Put $Q=\prod_h P_h$ and $Y=X/2^{m-C+1}$. Impose
$E\equiv-h\bmod P_h$ at each shift. This specifies one unit class
for $u$ modulo $Q$, and ensures the required divisibilities since
$P_h-1\mid\varphi(E+h)$. By (3)

$$
 \log_2 Q=2\alpha m^2+O_c(m\log m),\qquad
 \frac{\log Y}{\log Q}\longrightarrow\beta_0.
$$

The modulus is odd and squarefree, has largest prime factor
$2^{O_c(m)}=Q^{o(1)}$, and $\sum_{P\mid Q,\ P\ {\rm prime}}1/P=o(1)$
by the lower ends of the pools. The cited sieve now gives
$\gg_c Y/(Q\log Y)$ odd $u\in[5Y/4,7Y/4]$ with
$v_2(\varphi(u))\le C$. Oddness follows from its exclusion of all
small prime factors.

Summing over the choices gives at least

$$
 \frac{Y}{\log Y}\prod_h\frac{c_\alpha}{q_h\log q_h}
 \ge X\,2^{-2m^2-O_c(m\log m)}
$$

center and prime assignments, for a sufficiently small constant
$c_\alpha>0$. For a given $E$, every $P_h$ divides $E+h=O(X)$, so
there are at most $(O(\log X))^{O_c(m)}$ assignments. Each $e$ comes
from at most $C+1$ possible $E$. Both losses fit in the displayed
error. This proves (2) with the claimed count, uniformly in the shape.

## 3. Combining the choices

For $r=0,\ldots,9$ put $z_r=1.25+r/20$ and take the intervals

$$
 J_r=[.55z_r+.03,\ .55z_r+.04].
$$

By (1) there are $\gg X^2$ admissible shapes having the prime supply
in every one of them. For any such shape and each $e$ supplied by
Section 2, choose $r$ with $E/X\in[z_r,z_r+.05]$ for one of its
centers $E$. Each $p\in XJ_r$ counted in (1) satisfies
$.55E\le p\le .582E$. Hence $K=e-p$ lies in $[X/2,4X/5]$ for large
$X$, and $p,p+d_2,p+d_3,p+d_4$ lie in $[K+3,2K+2]$ since
$d_4\le .061X$. Their endpoints are precisely $e+d_i$, so (2)
proves the midpoint condition. Distinct $p$ give distinct depths and
the ordered endpoints recover the shape and $e$. This proves the
theorem.
