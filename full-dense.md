# Every interior binary target on almost linear support

Use the notation and estimates of [the density theorem](dense-blocks.md).
In particular $b\ge1$ is fixed, $d=b+1$, $L=\ln K$,
$N=\lceil K L^C\rceil$ and $I=[B,N]\cap\mathbb Z$, $B=K+3$.
For arbitrary cuts $0=j_0<\cdots<j_b=K$, put $l_i=j_i-j_{i-1}$,
$$
 V_n=\left(a_n,(2^{-l_i}W_{i,n})_{1\le i\le b}\right),
 \qquad
 W_{i,n}=\sum_{h=j_{i-1}+1}^{j_i}2^{j_i-h}a_{n+h},
 \qquad a_n=\varphi(n)/2 .
$$
Write $Z=\sum_{n\in I}[0,V_n]$, $z=\tfrac12\sum_I V_n$ and
$\Lambda=\mathbb Z\times\prod_{i=1}^b 2^{-l_i}\mathbb Z$.

**Theorem.** Take $C$ sufficiently large depending only on $b$.
If $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is irrational, there are
unbounded depths $K$ at which every point of
$$
 \Lambda\cap\big(z+(1-\eta)(Z-z)\big)
 \tag{1}
$$
is a binary sum $\sum_I y_n V_n$, $y_n\in\{0,1\}$.
This holds for every fixed $0<\eta<1$ at all sufficiently large
depths in the selected sequence, uniformly over the cuts. The good
depths can be chosen from any given increasing unbounded sequence
with bounded successive ratios. For irrational $S$ of finite
irrationality exponent every sufficiently large depth works.

The new case is an arbitrary irrational $S$ without an exponent
bound. We use a second block of fair binary digits whenever the
rotation at some later start is sufficiently separated. If every
later start fails, the offending fractions coincide after rescaling.
This gives an exact integer carry model for the middle part of the
interval. Its odd denominator can be as large as $2^K$. We prove
binary coverage in its own lattice uniformly in that denominator,
then use the first digits to meet the single residue condition
left by projecting the lattice onto the prescribed rows.

All constants in powers $L^{O_b(1)}$ below are independent of $C$,
the fixed density margin $\eta$, and the choice of a fixed ratio
bound for successive depths. Multiplicative constants and lower
thresholds on $K$ may depend on those parameters.

## 1. Testing later starts

Fix $A_0>1$ and use the depths from
[equation (9) of the density theorem](dense-blocks.md#3-a-mean-square-estimate-for-perturbed-binary-digits)
with
$$
 \alpha=2^{K+1}S,\qquad
 \|l\alpha\|\ge 2^{-A_0 K}\qquad (1\le l\le 2^K),
 \tag{2}
$$
where $\|\cdot\|$ denotes distance to an integer. As proved there,
taking $A_0$ large enough gives the required choice of depths.
Set
$$
 F=\lceil A_0K+L^2\rceil,\qquad
 F'=\lceil3K+L^2\rceil,\qquad
 m_0=B+F,\qquad m_1=N-F'+1 .
$$
The first block is $I_0=[B,m_0-1]$. Suppose some integer
$m\in[m_0,m_1]$ satisfies
$$
 \|l2^{m-2}S\|\ge2^{-3K}\qquad(1\le l\le2^K).
 \tag{3}
$$
Then the two fair blocks $I_0,[m,m+F'-1]$ give (1) by
[Sections 1–4 of the density theorem](dense-blocks.md#1-concentration-of-the-frequencies).
Here are the changes needed for a moving second block.

Choose the energy interval $J$ to be one of
$[N/2,5N/8]$ and $[7N/8,N]$ disjoint from the second block,
always intersecting with the integers. This is possible since
$F'=o(N)$, and both intervals avoid $I_0$. The cube estimates
use two parity bands in a fixed interior subinterval of this $J$.
Thus the real Gram estimate and the frequency localization (4)–(5)
there hold unchanged. Resetting the fair probabilities now costs
$O_{A_0,b}(KN)$ in the mean, absorbed by the centered inball
of radius $N^2 L^{-O_b(1)}$ using sufficiently large $C$.
The second rotation in equation (8) there starts at $2^{m-2}S$.
The vector in the moment estimate (10) has $O(K)$ independent
summands of size $O_b(N)$, so the bound becomes
$O_{a,b}((K N^2)^a)$ by the same expansion. Consequently, in
equation (11) there one replaces $K^3 R_H^2$ by $K N^2 R_H^2$,
where $R_H=L^{O_b(1)}\sqrt H\,N^{-3/2}$. The first block obeys
this weaker estimate too. Applying Cauchy–Schwarz as in Section 4
there gives the following upper bound on the integral of the
absolute value off the central region,
$$
 O_{\eta,b,A_0}\left(
 2^{-K} N^{-3d/2} L^{O_b(1)}
 (2^{-2L^2}+K/N)\right)=o(2^{-K}N^{-3d/2}).
$$
Indeed the factors in the shell sum now have powers of
$H L^{O_b(1)} K/N$, and the exponential in $H$ absorbs every
fixed power. The central lower bound is unchanged, with the mean
set to the target, proving (1) in this case.

## 2. Failure at all later starts gives one rational number

Assume henceforth that (3) fails for each $m\in[m_0,m_1]$.
For each such $m$ there are integers $1\le d_m\le2^K$ and $h_m$
with
$$
 |d_m2^{m-2}S-h_m|<2^{-3K}.
$$
For adjacent starts the integer
$2d_{m+1}h_m-d_m h_{m+1}$ has absolute value at most
$3\cdot2^{-2K}$ and hence vanishes. Thus
$$
 X=\frac{h_m}{d_m2^{m-2}}=\frac{P}{2^v q}
 \qquad(m_0\le m\le m_1)
$$
is independent of $m$, with the last fraction reduced and $q$ odd.
The first and last starts give
$$
 q\le2^K,\qquad v\le m_0+K-2,\qquad
 |X-S|\le 2^{2-m_1-3K}.
 \tag{4}
$$

For $n\ge4$ define
$$
 t_n^*=2^{n-1}X-\sum_{h=1}^n 2^{n-h-1}\varphi(h).
$$
Then $t_n^*=t_n+2^{n-1}(X-S)$, where
$t_n=\sum_{i\ge1}2^{-i}a_{n+i}$. On $m_0+K\le n\le m_1$ we have
$|t_n^*|\ll N$ and, putting $C_n=qt_n^*$,
$$
 C_n\in\mathbb Z,\qquad C_n\equiv a_n\pmod2,\qquad
 C_n\equiv2^{n-1-v}P\pmod q .
 \tag{5}
$$
Indeed $n\ge v+2$ and the terms preceding $a_n$ in the finite sum
are even integers. Also $2t_n^*-t_{n+1}^*=a_{n+1}$, so **exactly**
$$
 W_{i,n}=2^{l_i}t_{n+j_{i-1}}^*-t_{n+j_i}^* .
 \tag{6}
$$
No rounding is needed in (5) or (6).

Use the interval $I_*=[m_0+K,m_1-K]\cap\mathbb Z$ for the
remaining digits. The indices $n+j_i$ for $n\in I_*$ lie in
the range of (5). Only $O_{A_0}(K)$ indices of $I$ lie outside
$I_*$, including the first block. All unused digits will be zero.

## 3. Binary sums in the carry lattice for a varying denominator

Put $k=b+2$ and introduce the scaled vectors and their lattice
$$
 U_n=(a_n,(t_{n+j_i}^*)_{0\le i\le b}),\qquad
 \mathcal L_q=\left\{
 (A,(Z_i/q)_{0\le i\le b}):
 \begin{array}{l}
 A,Z_i\in\mathbb Z,\quad Z_0\equiv A\pmod2,\\
 Z_i\equiv 2^{j_i}Z_0\pmod q
 \end{array}\right\}.
$$
By (5), $U_n\in\mathcal L_q$ for every $n\in I_*$.
We claim that binary sums of the $U_n$ fill every point of this
lattice in any fixed central contraction of
$Z_*=\sum_{I_*}[0,U_n]$. The constants are uniform in $q\le2^K$.

### 3.1. The possible frequencies

Use dual coordinates $\xi=(\gamma,\beta_0,\ldots,\beta_b)$
with periods $1,q,\ldots,q$. This torus has normalized measure
$q^{-(b+1)}d\xi$. Write $f_n=\xi\cdot U_n$. On a fixed energy
interval $J=[N/2,3N/4]\cap\mathbb Z\subset I_*$ set
$E=\sum_J\|f_n\|^2$. The transform $2-E_{\rm shift}$ gives
$$
 2f_n-f_{n+1}
   =2\gamma a_n+(\beta_0-\gamma)a_{n+1}
                       +\sum_{i=1}^b\beta_i a_{n+1+j_i}.
$$
The map to these coefficients is invertible over the reals.
The cube argument in
[Section 1 of the density theorem](dense-blocks.md#1-concentration-of-the-frequencies)
inside $J$ therefore gives
$$
 \sum_{n\in J}|w\cdot U_n|^2\ge N^3 L^{-O_b(1)}|w|^2,
 \qquad |U_n|\ll_b N\quad(n\in I_*).
 \tag{7}
$$
In particular the centered sum of the $J$ segments contains a
ball of radius $N^2 L^{-O_b(1)}$.

For $E\le D K$ with $D$ fixed, the same localization gives
$$
 \xi=\xi_*+w,\qquad
 \xi_*=\left(r/2,r/2+k_0,k_1,\ldots,k_b\right),
 \qquad
 |w|_\infty\le L^{O_b(1)}\sqrt E\,N^{-3/2}
 \tag{8}
$$
modulo the periods. Here $r\in\{0,1\}$ and $0\le k_i<q$ are
integers. These centers are distinct and the boxes are disjoint
for large $K$. Group them by
$$
 h=r+2\sum_{i=0}^b 2^{j_i}k_i\pmod q .
$$
There are exactly $2q^b$ centers at each $h$, since $q$ is odd
and $j_0=0$. For every $n\in I_*$,
$$
 \xi_*\cdot U_n\equiv h\,2^{n-2}X\pmod1.
 \tag{9}
$$
Indeed $(a_n+t_n^*)/2\equiv2^{n-2}X\pmod1$ and
$t_{n+j_i}^*\equiv 2^{j_i} t_n^*\pmod1$. Also
$2^{n-2}X$ has reduced denominator $q$ by $n\ge v+2$.
If $h=0$ then $\xi_*$ pairs integrally with the entire
$\mathcal L_q$. To verify this multiply the pairing by $2q$.
The result is
$r q A+(r+2k_0)Z_0+2\sum_{i\ge1}k_i Z_i$,
which is even by $Z_0\equiv A\pmod2$ and divisible by $q$ by
the definition of $h$.

### 3.2. Two blocks for the nonzero residues

Use two disjoint blocks of $G=\lceil K+L^2\rceil$ consecutive
fair digits at the start of $I_*$, both outside $J$. Take a
lattice target in the contraction by $1-\eta'$ with fixed
$0<\eta'<1$. Choose independent Bernoulli digits with the
prescribed fair blocks, the given mean, and probabilities in
$[\eta'/4,1-\eta'/4]$. As in Section 1, the cost of resetting
the two blocks is $O_b(KN)$ and is restored using the inball
from (7).

Let $\Phi$ be the characteristic function for their sum. Its
modulus is bounded by $\exp(-c_{\eta'}E)$ times the two fair
moduli. In a block starting at $s$, (9) gives the rotation
$h2^{s-2}X$ perturbed in each digit by $w\cdot U_n$.
The $q-1$ rotations for $h\ne0$ are distinct and separated
from one another and zero by at least $1/q\ge 2^{-K}$.
Thus for $R_H=L^{O_b(1)}\sqrt H\,N^{-3/2}$, the modulus
$P_s(h,w)$ of the fair characteristic function satisfies
$$
 \sum_{h\ne0}\sup_{|w|_\infty\le R_H} P_s(h,w)^2
 \ll_b 2^{-2L^2}+\sum_{a=1}^{k}
       (H L^{O_b(1)}K/N)^a .
 \tag{10}
$$
Here and below $h$ runs over residues modulo $q$. This is
[equations (10)–(12) of the density theorem](dense-blocks.md#3-a-mean-square-estimate-for-perturbed-binary-digits)
with $G$ in place of $F$. To spell out the substitutions, write
$r'$ for a uniform $G$-bit integer with bits $x_j$ and center
the perturbation vector at
$Z_{r'}=\sum_{j<G}(x_j-1/2)U_{s+j}$.
Its $2a$-th moment is $O_{a,b}((K N^2)^a)$ by independence
and (7). The unperturbed geometric sums have squared sum
$O((q/2^G)^2)$. Apply the sampling estimate there to the
mixed derivatives in the $k$ coordinates of $w/R_H$.
The order $a$ term costs $O_{a,b}((R_H^2 K N^2)^a)$.
This proves (10), also when $q=1$ with an empty sum. In particular
the bound is for the sum over distinct residues, without the
multiplicity of the centers.

Put
$$
 D_*=2q^{-1}N^{-3k/2}.
$$
The integral of $|\Phi|$ on $E>DK$ is $o(D_*)$ by choosing $D$
large in terms of $\eta',b$, since $q\le2^K$. On $E\le DK$
with $h\ne0$, use the shells $E\le1$ and $H/2<E\le H$ for
powers of two $H\le2DK$. Each center in a shell has measure
at most $O_b(q^{-(b+1)}R_H^k)$ there. Multiply by its
$2q^b$ multiplicity per residue, use Cauchy–Schwarz on the
two blocks in (10), and retain the energy damping. The result
per shell is at most a constant times
$$
 D_* L^{O_b(1)}H^{k/2}e^{-c_{\eta'} H/2}
 \left(2^{-2L^2}+\sum_{a=1}^{k}(H L^{O_b(1)}K/N)^a\right).
$$
For the first shell take $H=1$ and increase the constant.
This sums to $o(D_*)$ for sufficiently large fixed $C$.

### 3.3. The zero residue

For $h=0$ the centered Fourier integrand is unchanged under
translation by $\xi_*$, since the target and all possible sums
belong to $\mathcal L_q$. Within these boxes the contribution
of $L^2<E\le DK$ is $o(D_*)$ by the same shell measures and
exponential damping, without the fair moduli. On $E\le L^2$
we have $|w|\le N^{-3/2}L^{O_b(1)}$ and the unwrapped phases
$w\cdot U_n$ have maximum $N^{-1/2}L^{O_b(1)}$ by (7).
The sum of their absolute cubes is $o(1)$. The centered
Bernoulli Taylor expansion gives positive real part, bounded
below by a fixed positive constant on
$|w|\le c_b N^{-3/2}$ for small $c_b>0$. Each such ball lies
in $E\le L^2$ by (7). After multiplying by $2q^b$ for the
centers and the measure factor $q^{-(b+1)}$, this is a lower
bound $\gg_b D_*$ for the central real integral. Fourier
inversion proves the claim for $\mathcal L_q$.

## 4. Matching the endpoint residue

Write the target in (1) as
$(u,(2^{-l_i}v_i)_{1\le i\le b})$, with $u,v_i$ integers.
By (6) the projection from the carry lattice to the scaled rows
is
$$
 (A,(Z_i/q)_{0\le i\le b})\longmapsto
 \left(A,\left(\frac{Z_{i-1}-2^{-l_i}Z_i}{q}\right)_{1\le i\le b}\right).
$$
After the first digits are chosen, denote the residual unscaled
target by
$$
 A=u-\sum_{I_0} y_n a_n,\qquad
 V_i'=v_i-\sum_{I_0} y_n W_{i,n}.
$$
For one block we need $Z_0\equiv A\bmod2$ and
$2^K Z_0-Z_1=qV_1'$. These are equivalent to taking
$Z_1\equiv2^K A-qV_1'\bmod 2^{K+1}$ and solving back for $Z_0$.
For any number of blocks the identical procedure gives just
one residue requirement,
$$
 Z_b\equiv 2^K A-q\sum_{i=1}^b2^{K-j_i}V_i'
       \pmod {2^{K+1}}.
 \tag{11}
$$
Indeed for such an endpoint define
$Z_0=(Z_b+q\sum_i2^{K-j_i}V_i')/2^K$ and then recursively
$Z_i=2^{l_i}Z_{i-1}-qV_i'$. The constructed endpoint is the
specified one, $Z_0$ is integral with the required parity,
and all the congruences modulo $q$ for $\mathcal L_q$ follow.

Choose probabilities $p_n\in[\eta/2,1-\eta/2]$ representing the
original target as $\sum_I p_n V_n$, possible by (1). Let
$$
 (\bar A,(\bar T_i)_i)=\sum_{n\in I_*}p_n U_n.
$$
We choose the first digits so that (11) has a representative
with $|Z_b/q-\bar T_b|\ll_{A_0} K^2$. To see this, divide
the right side of (11) by $2^{K+1}$ and reduce modulo one.
Writing $U=\sum_{n\in I_0}2^{n-B}y_n$, we get
$$
 \frac u2-\frac{q}{2^{K+1}}\sum_{i=1}^b2^{K-j_i}v_i
       +q\alpha U
       -\frac{q}{2^{K+1}}\sum_{n\in I_0}y_n t_{n+K}
       \pmod1.
 \tag{12}
$$
Indeed $\sum_i2^{K-j_i}W_{i,n}=2^K t_n-t_{n+K}$ and
$(-a_n+qt_n)/2\equiv q(a_n+t_n)/2\pmod1$ since $q$ is odd.
Here $t_n$ are the actual tails at the first digits. The last
term is $O_{A_0}(qK^2 2^{-K})$.

The points $U q\alpha\bmod1$ for $0\le U<2^F$ come within
$O(q2^{-K})$ of every point of the circle. In fact choose a
reduced $a'/Q$ by pigeonhole with $1\le Q\le2^F$ and
$|Qq\alpha-a'|<2^{-F}$. Then $qQ>2^K$ by (2) since
$F>A_0K$. The first $Q$ multiples give a grid of mesh $1/Q$
with errors at most $2^{-F}$. Choose the first digits using
this grid to hit $q\bar T_b/2^{K+1}$ in (12), first ignoring
the last term. Restoring it and lifting the nearest residue
representative proves the required endpoint bound.

Finally all other normalized coordinates are close too. The
averages of the original projected rows lost outside $I_*$
cost $O_{A_0,b}(K N)$ since there are $O_{A_0}(K)$ such indices.
Subtracting the chosen low digits costs $O_{A_0,b}(K^2)$. Thus
$|A-\bar A|\ll K N$ and
$$
 \left|2^{-l_i}V_i'-(\bar T_{i-1}-2^{-l_i}\bar T_i)\right|
 \ll K N .
$$
Using $Z_{i-1}/q=2^{-l_i}V_i'+2^{-l_i}Z_i/q$ backwards, starting
at $i=b$, gives $|Z_i/q-\bar T_i|\ll K N$ for every $i$,
with constants depending only on the fixed parameters.
The point $(\bar A,(\bar T_i)_i)$ uses probabilities in
$[\eta/2,1-\eta/2]$. By (7), the available change on $J$
of at most $\eta/4$ per probability contains a ball of radius
$\gg_b\eta N^2 L^{-O_b(1)}$ about it. This absorbs the
$O(K N)$ error for sufficiently large $C$. Hence the constructed
lattice point belongs to the contraction of $Z_*$ by $1-\eta/2$
and Section 3 gives its binary representation. Project by (6),
add the first digits, and set all unused digits to zero. This
gives the original target exactly, proving the theorem.

The proof assumes irrationality to obtain (2). Without such
depths it gives no contradiction to the rational bound in the
density theorem.
