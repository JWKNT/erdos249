# A growing number of separately cancelled blocks

Let $a_n=\varphi(n)/2$ for $n\ge3$, $F_j(y)=\sum_n y_n a_{n+j}$,
and $S=\sum_{n\ge1}\varphi(n)/2^n$. Logarithms are natural unless
a base is indicated.

**Theorem.** Fix $\nu>0$. Irrationality of $S$ is equivalent to the
existence of unbounded depths $K=dH$, with positive integers $d,H$
satisfying
$$
 d\asymp_\nu\frac{\log K}{\log\log K},
$$
and vectors $y_n\in\{-1,0,1\}$ supported on
$$
 K+3\le n\le (2+d^{-\nu})K
$$
such that $F_0(y)$ is odd and
$$
 W_i(y):=\sum_{j=1}^H2^{H-j}F_{iH+j}(y)=0
 \qquad(0\le i<d).
 \tag{1}
$$

This strengthens the [fixed number of blocks](aligned-blocks.md).
Multiplying the equations by $2^{K-(i+1)H}$ and adding gives the
[single equation](ternary-scalar.md), so the converse follows from
Section 3 of that note. We prove the forward implication. The proof
uses irrationality in the digit choice in Section 6. It leaves open
the existence of the witnesses and the stronger problem of cancelling
all $K$ individual rows.

## 1. A uniform adjustment problem

First work along any sequence with $K\to\infty$, $d\ge2$ and
$$
 d\log\log K=o(\log K).
 \tag{2}
$$
Write $\epsilon=d^{-\nu}$. Choose a prime $2d^2<p<4d^2$ by Bertrand's
postulate, and take $R$ to be the least multiple of $p$ at least
$10^6 d^{\nu+8}$. Fix the choice of $p$ for each $d$. Use
$$
 \mathcal R=\{R+j,pR+j:1\le j\le d+1\},\qquad
 A=2\operatorname{lcm}_{r\in\mathcal R}r,\qquad
 H=A l,\qquad K=dA l,\qquad l\equiv1\bmod p.
 \tag{3}
$$
In particular $p\nmid A$. We restrict to depths in (3) for now.
Since $p,R\le d^{O_\nu(1)}$,
$$
 \log(dAp)=O_\nu(d\log d),\qquad dAp=K^{o(1)}.
$$
Let $\mathcal M$ consist of all even $m$ in
$((2+0.2\epsilon)K,(2+0.6\epsilon)K)$ and all odd $m$ in
$((2+0.8\epsilon)K,(2+0.9\epsilon)K)$. The pairs $\{m-1,m\}$ are
disjoint for large $K$. For arbitrary signs $\sigma_m$ put
$$
 v_m=(a_{m+iH})_{0\le i\le d},\qquad b_m=-\sigma_m v_m
$$
as column vectors.

We will show that every integer point in the Euclidean ball
$$
 \left|z-\tfrac12\sum_{m\in\mathcal M}b_m\right|\le K^{7/4}
 \tag{4}
$$
is a subset sum of the $b_m$, eventually along every sequence
satisfying (2) and (3). The fixed exponent $7/4$ leaves room on both
sides between the digit error $K^{3/2+o(1)}$ and the size $K^{2-o(1)}$
available for the adjustment.

## 2. Isolating a coordinate with a polynomial of degree $d$

For real $\theta_0,\ldots,\theta_d$ put $L_m=\sum_{i=0}^d\theta_i a_{m+iH}$.
Write $|x|_*$ either for absolute value throughout an estimate or for
distance to the nearest integer throughout. Define products over primes
$$
 J(x)=\prod_{q\mid A}(q-1+\mathbf1_{q\mid x}),\qquad
 h_b(x)=\prod_{q^e\parallel b}q^{e-1}(q-1+\mathbf1_{q\mid x}),
 \qquad f_i(x)=A J(x)\theta_i a_x.
$$
For $r\in\mathcal R$ and $b=A/r$, the ratio $J(x)/h_b(x)$ is unchanged
when $x$ is replaced by $x+irl$. Indeed, the only remaining nonconstant
factors correspond to primes dividing $A$ but not $b$, hence dividing
$r$. The multiplier $A J(x)/h_b(x)$ is an integer of size at most
$A^2$, since $\prod_{q^e\parallel b}q^{e-1}$ divides $A$. Thus
$a_{bx}=h_b(x)a_x$ gives
$$
 \sum_{i=0}^d f_i(x+irl)=\frac{A J(x)}{h_b(x)}L_{bx}.
 \tag{5}
$$

Let $U$ denote translation of the argument by $l$. Take $r=R+j$
for $j=1,\ldots,d+1$ and put $g_k(x)=f_k(x+kRl)$. The left sides
of (5) are $\sum_k U^{jk}g_k(x)$. To isolate a fixed $i$, form
$$
 Q_i(Z)=\prod_{\substack{0\le k\le d\\ k\ne i}}(Z-U^k)
       =\sum_{j=1}^{d+1} q_j(U)Z^{j-1}.
$$
Apply $q_j(U)$ to row $j$ and sum. The result is
$$
 \sum_{k=0}^d U^k Q_i(U^k)g_k
 =\pm U^{e_i}P_i(U)g_i,\qquad
 P_i(Z)=\prod_{k\ne i}(Z^{|k-i|}-1),
 \quad e_i=i+\sum_{k\ne i}\min(i,k).
$$
Here $\deg P_i\le d^2$, $e_i\le d^2+d$, and the $q_j$ have degrees
at most $d^2$ and total absolute coefficient sum at most $2^d$.
Translate back by $e_i l$. This expresses $P_i(U)f_i(n+iRl)$ as
an integral combination of the right sides of (5) at arguments
$n+hl$. Using $pR$ in place of $R$ and $pn$ in place of $n$ gives
the corresponding expression at $p(n+iRl)$. At this second point
we may also apply the integral polynomial
$$
 \frac{P_i(U^p)}{P_i(U)}
 =\prod_{k\ne i}\left(\sum_{j=0}^{p-1}U^{j|k-i|}\right).
$$
Its degree is at most $pd^2$ and its coefficient sum is $p^d$.
All shifts used are therefore bounded by $5pd^2$ in units of $l$.

Let
$$
 \mathcal I=[(2+0.35\epsilon)dRl,(2+0.45\epsilon)dRl].
$$
For $n\in\mathcal I$ and $|h|\le5pd^2$, the indices on the right of
(5) lie in the even band. Indeed $A/r$ is even and, for the first
family,
$$
 \frac{(A/(R+j))(n+hl)}{K}
 =\frac{n/(dRl)+h/(dR)}{1+j/R}.
$$
This differs from $n/(dRl)$ by at most $(5pd+3(d+1))/R<0.01\epsilon$.
The second family has the same bound using $pn,pR$.

Write $x=n+iRl$. Subtract $(p-1)P_i(U)f_i(x)$ from
$P_i(U^p)f_i(px)$. Since $p\nmid A$, $J(pt)=J(t)$, so
$f_i(pt)=(p-1+\mathbf1_{p\mid t})f_i(t)$. The difference is
$$
 \sum_j [Z^j]P_i(Z)\,\mathbf1_{p\mid x+jl}\, f_i(x+jl).
$$
Restrict now to $x=pt$, with $t$ an integer in
$\mathcal I_i=(\mathcal I+iRl)/p$. As $p\nmid l$ and
$p>\deg P_i$, only the constant coefficient, equal to $\pm1$,
survives. The result is $\pm A J(t) h_p(t)\theta_i a_t$. Put
$$
 C_*=A p(p-1)\prod_{q\mid A}q(q-1).
$$
This is a common multiple of $A J(t) h_p(t)$ and is at most
$A^3p^2=K^{o(1)}$. Every prime divisor of $C_*$ is at most
$pR+d+1=d^{O_\nu(1)}$.

We have proved, uniformly in $i$,
$$
 \sum_{t\in\mathcal I_i}|C_*\theta_i a_t|_*^2
 \le K^{o(1)}\sum_{m\in\mathcal M}|L_m|_*^2 .
 \tag{6}
$$
Indeed after clearing to $C_*$ the sum of absolute coefficients
is at most $O(C_* A^2 2^d(p^d+p))=K^{o(1)}$. The same bound holds
using the maximum size of each multiplier over the whole interval.
For each term the index of $L_m$ is an affine function of $t$ with
nonzero slope. Thus the triangle inequality in Euclidean norm after
summing over $t$ proves (6), also for distance modulo one because
the multipliers are integers.

## 3. Small energy forces small frequencies

The intervals $\mathcal I_i$ have lengths $0.1\epsilon dRl/p$
and endpoints of order $dRl/p$. Both lengths and endpoints are
$K^{1-o(1)}$ and $O(K)$ uniformly. In each interval the mean of
$1-\varphi(t)/t$ is bounded above by
$\sum_{q\ge2}q^{-2}+O(\log K/|\mathcal I_i|)<0.7$
for large $K$, by counting multiples of the primes. Hence
$\sum_{t\in\mathcal I_i}a_t^2\ge K^{3-o(1)}$.
The real version of (6), summed over $i$, now gives
$$
 K^{3-o(1)}\operatorname{Id}\ \le\
 G:=\sum_m b_m b_m^{\mathsf T}
 \ \le\ K^{3+o(1)}\operatorname{Id}.
 \tag{7}
$$
The upper bound follows from $|b_m|\le K^{1+o(1)}$.

**Prime input.** In an interval $(x-h,x]$ with $x,h=K^{1+o(1)}$,
$h\le x$, every reduced residue class modulo $2\le q=K^{o(1)}$
contains $K^{1+o(1)}$ primes. This follows from
[Thorner and Zaman, Theorem 1.1 and (1.7)](https://arxiv.org/pdf/2108.10878v2).
Indeed their factor $\lambda$ is 1 in the absence of an exceptional
zero. Otherwise (1.7) and the bound $1-\beta_1\gg q^{-1/2}$ there
give $\lambda\ge K^{-o(1)}$. Thus $\lambda h/\varphi(q)=x^{1+o(1)}$
exceeds $x^{32/37+1/20}$, sufficient in either case. The denominator
in their error exponent is $o(\log x)$ since $\log q$ and
$\log(x/h)$ are both $o(\log x)$. Their relative error tends to zero,
and dividing the log-weighted lower bound by $\log x$ suffices.
We also use the consequence of Linnik's theorem stated in Section 1.2
of the same paper, that the least prime in a reduced class modulo $q$
is at most $q^{O(1)}$.

Take $\theta\in[-1/2,1/2]^{d+1}$ and use $\|\cdot\|$ for distance
to the nearest integer. Suppose
$$
 \mathcal E(\theta):=\sum_m\|L_m\|^2\le(d+1)\log^2 K.
 \tag{8}
$$
For $\alpha=C_*\theta_i$ the sum of $\|\alpha a_t\|^2$ on
$\mathcal I_i$ is $K^{o(1)}$ or smaller by (6). Restrict to odd primes
$P$ there. If $M_2$ is the mean square of $\|\alpha a_P\|$ over
these primes, then at least half of the $K^{1-o(1)}$ values $u=(P-1)/2$
satisfy $\|\alpha u\|\le\eta=(2M_2+K^{-1})^{1/2}=K^{-1/2+o(1)}$.
Two such $u$ differ by at most $K^{o(1)}$. This gives
$\alpha=b/h+\delta$ in lowest terms with $h\le K^{o(1)}$ and
$|h\delta|\le2\eta$. If $\delta\ne0$, count all integers $u=O(K)$
with $\|h\delta u\|\le h\eta$. There are at most
$$
 O((K|h\delta|+1)(1+\eta/|\delta|))
 \ll Kh\eta+1+\eta/|\delta|
$$
since each possible nearest integer gives an interval of length
$2\eta/|\delta|$. It follows that $|\delta|\le K^{-3/2+o(1)}$,
also true if $\delta=0$. If $h>1$, the prime input gives
$K^{1-o(1)}$ primes $P\equiv-1\bmod 2h$ in the interval. Each has
$u\equiv-1\bmod h$ and $\|\alpha u\|\ge1/(2h)$, a contradiction.
Thus for integers $b_i$ we have
$$
 \theta_i=b_i/C_*+O(K^{-3/2+o(1)}).
 \tag{9}
$$

## 4. Removing the denominator one prime at a time

Reduce the rational vector in (9) to $(c_i/D)_i$ with
$D\mid C_*$ and $\gcd(D,c_0,\ldots,c_d)=1$. If $D>1$ take a prime
$\ell\mid D$ and an $i$ with $\ell\nmid c_i$. The key size fact
is $\ell\le d^{O_\nu(1)}$. We only need the other $d$ coordinates
to vanish modulo $\ell$ at a test position.

Choose distinct primes $r_j$ for $j\ne i$ with
$$
 r_j\equiv1\bmod 2\ell,\qquad r_j>d,\qquad r_j\nmid H,\qquad
 r_j\le(\log K)^{O_\nu(1)}.
$$
For existence choose a prime $v$ between $M$ and $2M$ with
$M=2\ell+2d+2\lceil\log_2 K\rceil+10$. Combine the required class
modulo $2\ell$ with each nonzero class modulo $v$. Linnik's theorem
gives $v-1$ distinct primes, each at most $(2\ell v)^{O(1)}$.
Discarding those at most $d$ or dividing $H$ loses at most
$d+\log_2 K$ choices. The modulus
$$
 Q=2\ell\prod_{j\ne i}r_j
$$
therefore satisfies $\log Q=O_\nu(d\log\log K)=o(\log K)$.

Take $m$ in the odd band with $P=m+iH$ prime, requiring
$$
 P\equiv-1\bmod 2\ell,\qquad
 P\equiv(i-j)H\bmod r_j\quad(j\ne i).
$$
This is a reduced class modulo $Q$ because $0<|i-j|\le d<r_j$
and $r_j\nmid H$. Since $H$ is even, the prime condition ensures
the required parity of $m$. The prime input gives $K^{1-o(1)}$
choices. For these $m$, $a_{m+iH}\equiv-1\bmod\ell$ and
$a_{m+jH}\equiv0\bmod\ell$ for $j\ne i$, by the prime factor
$r_j$ of $m+jH$. Thus $\ell\nmid\sum_j c_j a_{m+jH}$ and (9) gives
$$
 \|L_m\|\ge 1/D-K^{-1/2+o(1)}\ge1/(2D).
$$
This contradicts (8), proving $D=1$. Since $\theta$ is in the
central unit cube, (9) now implies $|\theta|\le K^{-3/2+o(1)}$.

## 5. Exact adjustment and uniformity

For an integer $z$ in (4) set
$$
 p_m=\tfrac12+b_m^{\mathsf T}G^{-1}
             \left(z-\tfrac12\sum_j b_j\right).
$$
By (7), $|p_m-1/2|\le K^{-1/4+o(1)}$ and $\sum_m p_m b_m=z$.
For independent Bernoulli variables $X_m$ with means $p_m$,
Fourier inversion gives the probability that $\sum_m X_m b_m=z$
as the integral over the central unit cube of
$$
 \prod_m\mathbb E\exp(2\pi i (X_m-p_m)\theta\cdot b_m).
$$
Its modulus is at most $\exp(-c\mathcal E(\theta))$ for an absolute
$c>0$, since $p_m\in[1/4,3/4]$ for large $K$. On (8) the product is
$$
 \exp\left(-2\pi^2\sum_m p_m(1-p_m)(\theta\cdot b_m)^2
            +O(K^{-1/2+o(1)})\right).
$$
Indeed each argument is $O(K^{-1/2+o(1)})$ and there are $O(K)$
terms, so the sum of cubic errors tends to zero. Hence the real part
is positive on (8). It is at least $1/2$ throughout
$[-K^{-2},K^{-2}]^{d+1}$ for large $K$, since (7) bounds the sum
of squared arguments there by $K^{-1+o(1)}$, also ensuring (8).
The contribution from outside (8) is at most
$\exp(-c(d+1)\log^2 K)$ in absolute value, negligible compared to
$(2K^{-2})^{d+1}$. This proves positive probability and (4).

Consequently there exists a constant $\delta_\nu>0$ such that (4)
holds for all signs at all sufficiently large depths in (3) with
$$
 2\le d\le\delta_\nu\frac{\log K}{\log\log K}.
 \tag{10}
$$
Indeed if no such constant existed, taking the bound with $1/j$
in place of $\delta_\nu$ would provide a sequence of failures with
$K\to\infty$ satisfying (2), contradicting what we just proved.

## 6. Choosing the digits on a sequence of depths

On each dyadic range $X\le K<2X$ with $X=2^s$ sufficiently large,
fix $d=\lfloor c_\nu\log X/\log\log X\rfloor$. Take $c_\nu>0$ so
small that (10) holds throughout the range and the progression
in (3) has step $dAp\le X^{1/4}$, possible since $\log(dAp)=O_\nu(d\log d)$.
Keep all members of the progression in that range. This gives a
sequence of depths with gaps $O_\nu(K^{1/4})$, including at dyadic
boundaries. The displayed bands remain disjoint from the digits
used below since $K\epsilon/\sqrt K=\sqrt K\,d^{-\nu}\to\infty$.

Suppose $S$ is irrational. At unbounded retained depths, for
$N_K=K+\lceil\sqrt K\rceil$, the points
$$
 2^{K+1} U S\bmod1,\qquad 0\le U<2^{N_K},
$$
come within $O(2^{-K})$ of every point of the circle. To see this
choose by pigeonhole a reduced $p_K/q_K$ with
$1\le q_K\le2^{N_K}$ and
$|q_K 2^{K+1}S-p_K|<2^{-N_K}$. If $q_K\ge2^K$, use the grid with
$U<q_K$, whose points move by at most $2^{-N_K}$ on replacing
$p_K/q_K$ by $2^{K+1}S$. Otherwise, if $q_K<2^K$ eventually, at
successive retained depths $K,K'=K+h$ one has
$$
 |2^h p_K q_{K'}-p_{K'}q_K|
 <2^{h-N_K}q_{K'}+2^{-N_{K'}}q_K
 \le 2^{2h-\sqrt K}+2^{-h-\sqrt{K'}}=o(1).
$$
The integer on the left must vanish. Then $p_K/(2^{K+1}q_K)$
is eventually constant and converges to $S$, a contradiction.

At these good depths write
$$
 s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 z_n=(a_n+s_n)/2\equiv 2^{n-2}S\pmod1\quad(n\ge4),\qquad
 t_n=(s_{n+iH})_{0\le i\le d}.
$$
Start with digits $(\sigma_m,0)$ on the pairs $\{m-1,m\}$.
Choose the signs so that
$$
 \left|\sum_m\sigma_m(t_{m-1}-v_m/2)\right|\ll\sqrt{d+1}\,K^{3/2}.
$$
This follows by averaging the squared norm over independent uniform
signs since each entry of $t_n$ is $O(K)$ on the support. Now use
the grid to choose $U$ whose digits starting at $K+3$, together
with those signs, give
$$
 2\sum_n y_n z_n=2k+1+\tau,\qquad k\in\mathbb Z,\qquad
 |\tau|\ll2^{-K}.
$$
Use the [signed digit choice](ternary-scalar.md#4-only-k-free-digits-are-needed-at-unbounded-depths)
for $U$. Each digit has conditional mean zero except the final carry,
so the squared norm of the free digits' contribution to $\sum y_n t_n$
has expectation $O((d+1)K^3)$, including that carry by the triangle
inequality in mean square. Choose a representation with norm
$O(\sqrt{d+1}\,K^{3/2})$. It preserves the phase modulo one, allowing
a change of $k$. These digits end at $K+3+N_K$, below the pairs.
Set all remaining digits to zero.

Form integers $x_0=F_0(y)-(2k+1)$, $x_{i+1}=2^H x_i+W_i(y)$.
Since $W_i(y)=\sum_n y_n(2^H s_{n+iH}-s_{n+(i+1)H})$, they satisfy
$$
 (x_i)_{0\le i\le d}=-\sum_n y_n t_n+(2^{iH}\tau)_{0\le i\le d}.
$$
Their distance to $\tfrac12\sum b_m$ is $O(\sqrt{d+1}\,K^{3/2})$,
less than $K^{7/4}$. Select the subset in (4), putting
$u_{m-1}=-\sigma_m$ for its members and $u_n=0$ otherwise. Then
$F_{iH+1}(u)=x_i$. With $(Du)_{n+1}=u_n$, replace $y$ by $y+2u-Du$.
Each selected pair becomes $(-\sigma_m,\sigma_m)$, the change to
$W_i$ is $2^H x_i-x_{i+1}=-W_i(y)$, and the new $F_0$ is
$F_0(y)+2F_0(u)-x_0$, odd. This proves the theorem.
