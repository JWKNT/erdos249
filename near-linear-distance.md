# A sharp distance estimate on nearly linear intervals

Write $a_n=\varphi(n)/2$ for $n\ge3$, $T_n=\sum_{j\ge1}2^{-j}\varphi(n+j)$, and let $E$ denote the forward shift. For positive integers $K,N$ and an integer $B$ satisfying
$$
 3\le B\le\lceil N/2\rceil,\qquad N\ge C K\log^8(2K)
 \tag{1}
$$
with a sufficiently large absolute $C$, we have
$$
 \boxed{\displaystyle
 \min_{v\in\mathbb R^K}
 \left(\sum_{n=B}^{N}\left|T_{n+K}-\sum_{j=1}^K v_j a_{n+j}\right|^2\right)^{1/2}
 \asymp N^{3/2}/\sqrt K .}
 \tag{2}
$$
All logarithms are natural. The upper bound is the [short-interval estimate](short-distance.md). We improve the length required for the [quadratic-interval lower bound](quadratic-distance.md). [A refinement](shorter-sampling.md) reduces the eighth power of the logarithm to a third power. A matching lower bound on the $3K$ experimental columns remains open.

We prove a more general estimate. Put $e(x)=\exp(2\pi i x)$, and use normalized Lebesgue measure on the circle $\mathbb R/\mathbb Z$. For any polynomial $W$ of degree at most $K+1$, set
$$
 R_n=(W(E)a)_n,\qquad
 D_0=\sqrt K\,N^{-3/2}\|R\|_{\ell^2[B,N-1]} .
$$
For every $D>D_0$,
$$
 \int_0^1 \log^+\frac{|W(e(x))|}{D}\,dx\ll 1,
 \qquad \log^+ t=\max(0,\log t),\quad \log^+0=0 .
 \tag{3}
$$
This also gives **subexponential coefficient recovery**. With the Euclidean coefficient norm,
$$
 \|W\|_2\le \max_{|z|=1}|W(z)|\le \exp(O(\sqrt K))D_0 .
 \tag{4}
$$
We give the deductions from (3) in Section 6.

Here is the strategy. Some rational frequencies can be very close to roots of $W$. At the other frequencies we construct test polynomials that localize both the test and its product with $W$. This gives a weighted sampling inequality with $O(K)$ missing samples. To control the largest values of the logarithm despite these omissions, we show that only a small fraction of its integral can lie where roots are too concentrated. A second moment of the number of squarefree-denominator samples in a short arc then gives enough samples near the remaining points.

## 1. Roots and the set of frequencies

We work first with sufficiently large $K$ and nonzero $W$. Write
$$
 J=\log(2K),\qquad Q=\lfloor\sqrt K\,J^3\rfloor,\qquad
 L=\frac{\eta N}{\log(2N)}
$$
for a sufficiently small fixed absolute $\eta>0$ chosen in Section 2. Since $N/\log(2N)$ increases for large $N$, (1) gives
$$
 Q^2\asymp KJ^6,\qquad L\gg KJ^7,\qquad Q^2\log(2N)/N\ll 1/J .
 \tag{5}
$$
Distances on the circle are denoted by $\|x-y\|$. Let $r_1,\ldots,r_k$ be the complex roots of $W$, with multiplicity, $k=\deg W$. Reflect each root outside the closed unit disk into the disk by setting $\rho_i=1/\bar r_i$ for $|r_i|>1$ and $\rho_i=r_i$ otherwise. Then
$$
 |W(e(x))|=c_W\prod_i |e(x)-\rho_i|,\qquad
 |e(x)-r_i|\ge |e(x)-\rho_i|
$$
for a positive constant $c_W$. Define
$$
 S(x)=\sum_i\frac1{|e(x)-\rho_i|},\qquad
 S_Q(x)=\sum_i\frac1{\max(Q^{-2},|e(x)-\rho_i|)} ,
$$
allowing $S=+\infty$ at a root. In particular, for $S(x)<\infty$,
$$
 \frac{|W(e(y))|}{|W(e(x))|}\le
 \exp(2\pi\|x-y\|S(x)),\qquad
 |W'(e(x))|\le S(x)|W(e(x))|.
 \tag{6}
$$

Let $\mathcal A$ be all reduced fractions $\alpha=h/q$ modulo one with squarefree $q\le Q$, including $0/1$. Denote the reduced denominator by $q_\alpha$. The frequencies are separated by at least $Q^{-2}$. Call $\alpha$ good when $S(\alpha)\le L$. At most $O(K)$ frequencies are not good.

Indeed for each $\rho$ in the closed disk,
$$
 \sum_{\alpha\in\mathcal A}
 \frac1{\max(Q^{-2},|e(\alpha)-\rho|)}\ll Q^2 J.
 \tag{7}
$$
For $|\rho|<1/2$ this is immediate. Otherwise the distance to $\rho$ is at least a constant times the circular distance to its argument in turns, by the chord formula. Order the points on each side of that argument and sum the reciprocal distances with the indicated cutoff. This gives (7), and the same bound holds without the cutoff after omitting the closest point on each side. Omit these at most $2k$ points for all roots together. On the remaining set the sum of $S$ is $O(KQ^2 J)$, so (5) proves the assertion.

## 2. A polynomial test at each good frequency

Fix a good $\alpha$ and write $\xi=e(\alpha)$, $d=\|x-\alpha\|$. For integers $m\ge1$ set
$$
 U_m(z)=\frac1m\sum_{j=0}^{m-1}(z/\xi)^j .
$$
Then $U_m(\xi)=1$, $|U_m(e(x))|\le\min(1,1/(2md))$ by the geometric sum, and $\max_{|z|=1}|U'_m(z)|\le m$. Use the product
$$
 F(z)=\prod_{\substack{m=2^j,\ j\ge0\\ m\le 2N}}
 U_m(z)^{\lfloor A L/m\rfloor},\qquad A=40 .
$$
Its degree is at most $A L(1+\log_2(2N))$. Choose $\eta$ small enough that this is at most $N/16$ for large $N$. The factor $F$ ensures
$$
 \max_{|z|=1}|F(z)W(z)|\ll |W(\xi)|.
 \tag{8}
$$
For $d<1/N$ this follows from (6). Otherwise take the least dyadic $m\ge1/d$, so $1\le md<2$. This one factor of $F$ has modulus at most
$2\exp(-(\log 2)A Ld/2)$, and every other factor has modulus at most one. Since $(\log 2)A/2>2\pi$, (6) proves (8).

Put $b=\lceil N/2\rceil$, $m_*=\lfloor N/64\rfloor$ and
$$
 H_\alpha(z)=(z/\xi)^b\,U_{m_*}(z)^4 F(z),\qquad
 V_\alpha(z)=H_\alpha(z)W(z).
$$
The coefficients of $H_\alpha$ are supported in $[b,b+N/8]\subset[B,N-1]$. We have
$$
 \begin{aligned}
 |H_\alpha(e(x))|&\ll (1+Nd)^{-4},\\
 |V_\alpha'(e(x))|&\ll N|W(\xi)|(1+Nd)^{-3},\\
 |V_\alpha'(\xi)|&\ge (N/3)|W(\xi)|.
 \end{aligned}
 \tag{9}
$$
The first estimate uses $m_*\asymp N$. For the second, $(z/\xi)^b F(z)W(z)$ has degree at most $2N$ and norm on the unit circle $O(|W(\xi)|)$ by (8). Its derivative there is $O(N|W(\xi)|)$ by Cauchy's estimate on disks of radius $1/N$, using the reversed polynomial and the maximum principle for growth out to radius $1+1/N$. Differentiate also the four factors $U_{m_*}$, leaving at least three undifferentiated. Finally $H_\alpha(\xi)=1$ and $\xi H_\alpha'(\xi)$ is real and at least $b$, since $\xi U_m'(\xi)=(m-1)/2$. Now use $|W'(\xi)|\le L|W(\xi)|$ and $L\le N/6$.

## 3. The weighted sampling inequality

We show
$$
 \sum_{\alpha\ {\rm good}}\frac{|W(e(\alpha))|^2}{q_\alpha^4}
 \le C_1 N^{-3}\|R\|_{\ell^2[B,N-1]}^2 < \frac{C_1 D^2}{K}
 \tag{10}
$$
with an absolute $C_1$.

Write $H_\alpha(z)=\sum_n h_{\alpha,n}z^n$. Then
$$
 2\sum_n h_{\alpha,n}R_n
 =\sum_l [z^l]V_\alpha(z)\,l f(l),\qquad f(l)=\varphi(l)/l .
$$
Only $3\le l\le 2N$ occur. Use the finite expansion
$$
 f(l)=\sum_{q\le N^2}\beta_q\sum_{h\bmod q}^{*}e(lh/q)
       +O(\tau(l)/N^2),\qquad
 \beta_q=\frac{\mu(q)}{q^2}\prod_{p\nmid q}(1-p^{-2}).
$$
Here the star denotes reduced residues including zero for $q=1$, and $\tau(l)$ counts divisors. This follows from the algebraic divisor coefficient bound (3) of [the short-interval proof](short-distance.md#1-finite-mean-square-approximation), valid for every cutoff. The error after multiplication by $l$ is $O(N^{-1/2})$ since $\tau(l)\le2\sqrt l$. By (8) and Parseval, $\|V_\alpha\|_1\ll\sqrt N|W(\xi)|$ for the coefficient $1$-norm. Consequently
$$
 2\sum_n h_{\alpha,n}R_n
 =\sum_{q\le N^2}\beta_q\sum_{h\bmod q}^{*}
 e(h/q)V_\alpha'(e(h/q))+O(|W(\xi)|).
 \tag{11}
$$
The term at $\alpha$ has modulus $\gg N|W(\xi)|/q_\alpha^2$ by (9), since $|\beta_q|\ge 1/(\zeta(2)q^2)$ for squarefree $q$.

For the other frequencies group $q$ into dyadic ranges $U\le q<2U$. Each group is $(4U^2)^{-1}$-separated, and every fraction remaining in it has distance at least $1/(2U q_\alpha)$ from $\alpha$. Ordering on both sides of $\alpha$ and bounding the terms after the first on each side by an integral gives
$$
 \sum_{\substack{h/q\ne\alpha\\ U\le q<2U}}^{*}
 (1+N\|h/q-\alpha\|)^{-3}
 \ll (1+N/(2U q_\alpha))^{-3}+U^2/N .
$$
After multiplication by $N/U^2$ this is $O(1+q_\alpha^2/N)$, since $x^2/(1+x)^3$ is bounded. By (9) and $|\beta_q|\le q^{-2}$, all the other terms in (11) together cost $O(\log(2N)|W(\xi)|)$. By (5) they and the remainder are absorbed for large $K$. Thus
$$
 \left|\sum_n h_{\alpha,n}R_n\right|\gg N|W(\xi)|/q_\alpha^2 .
$$

The coefficient vectors of the tests satisfy a joint bound. By Parseval and (9), their pairwise inner products have modulus
$$
 \ll N^{-1}(1+N\|\alpha-\alpha'\|)^{-4}.
$$
Indeed at every point at least one distance to the two centers is at least half their separation, and the integral of the other bound is $O(1/N)$. The Gram matrix has absolute row sums $O(1/N)$ by $Q^{-2}$ separation and $N\ge Q^2$. Applying the adjoint, with conjugation for the bilinear pairing, gives $\sum_{\alpha\ {\rm good}}|\sum_n h_{\alpha,n}R_n|^2\ll N^{-1}\|R\|_2^2$. This proves (10).

## 4. The lower levels of the logarithm

Set
$$
 w(x)=\log\frac{|W(e(x))|}{D},\qquad
 u(x)=\max(0,w(x)),\qquad Y=4\log J .
$$
We claim $\int\min(u,Y)\ll1$. For $100\log 100\le s\le Y$ apply the covering lemma in [Section 3 of the earlier lower bound](carry-distance.md#3-sampling-on-most-short-arcs) with
$$
 t=e^{s/100},\qquad M=\lceil\sqrt K\,t^2\rceil .
$$
Indeed $100\le t\le J^{1/25}\le K^{1/40}$ for sufficiently large $K$. The lemma gives disjoint open arcs of lengths at most $t^{1/4}/M^2$ covering all but $O(t^{-1/8})$ of the circle, each containing a reduced fraction of squarefree denominator at most $(t+1)M\le Q$. Choose one such sample per arc.

The boundary of $\{u>s\}$ consists of $O(K)$ points by the degree bound on $|W(e(x))|^2-D^2e^{2s}$, with the constant case immediate. Discard arcs containing boundary points and those whose sample is not good. There are $O(K)$ of these by Section 1. In every remaining arc meeting $\{u>s\}$ the sample has $|W|>De^s$. By (10) the number of these arcs is $O(((t+1)M)^4/(K e^{2s}))$. Thus
$$
 |\{u>s\}|\ll
 t^{-1/8}+\frac{Kt^{1/4}}{M^2}
 +\frac{t^{1/4}((t+1)M)^4}{M^2 K e^{2s}}
 \ll t^{-1/8}+t^{33/4}e^{-2s}.
$$
Integrating in $s$ up to $Y$, and using the trivial bound one below the fixed starting level, proves the claim.

## 5. The upper levels of the logarithm

### 5.1. A bound weighted by the root concentration

We first prove
$$
 \int u(x) S_Q(x)\,dx\ll KJ\int u(x)\,dx .
 \tag{12}
$$
Let $P_t$ denote Poisson convolution at radius $e^{-t}$, with Fourier multiplier $e^{-t|n|}$. Associate to $\rho_i$ the Poisson probability measure $\nu_i$ on the unit circle with density
$(1-|\rho_i|^2)/|e(x)-\rho_i|^2$ for $|\rho_i|<1$, and the unit point mass at $\rho_i$ for $|\rho_i|=1$. Put $\nu=\sum_i\nu_i$. Then for $t>0$,
$$
 \frac1t\int_0^t P_s\nu\,ds
 =k-\frac2t(w-P_t w).
 \tag{13}
$$
This is an identity of integrable functions. The constant coefficients are $k$ on both sides. For $n\ne0$ the Fourier coefficient of $w$ is $-\widehat\nu(n)/(2|n|)$, by expanding each $\log|1-\bar\rho_i e(x)|$. For a boundary root the same expansion follows by radial limits in $L^1$, since the logarithmic singularity is integrable and the absolute values are dominated near the boundary by a constant plus the absolute logarithm of angular distance. Multiplying coefficients gives (13).

The integral of the right side of (13) against $u$ is at most $k\int u$. In fact the Poisson kernel $p_t$ is symmetric and nonnegative, so
$$
 \int u(w-P_t w)
 =\frac12\iint p_t(x-y)(u(x)-u(y))(w(x)-w(y))\,dx\,dy\ge0 .
$$
The sign follows from monotonicity of the positive part. All integrals are finite since $u$ is bounded for fixed $W,D$ and $w$ is integrable.

If $|e(x)-\rho_i|\le t\le1$ and $t/2\le s\le t$, then
$$
 (P_s\nu_i)(x)=\frac{1-e^{-2s}|\rho_i|^2}{|e(x)-e^{-s}\rho_i|^2}\gg 1/t .
$$
The numerator is $\gg t$ and the denominator is at most $4t^2$. Sum (13) over dyadic $t=1,1/2,\ldots$ down to the smallest such $t\ge Q^{-2}$. For each root at distance at most one the sum on the left dominates a constant times its contribution to $S_Q$, by choosing the smallest available $t$ covering that distance. The other roots contribute at most $k$ to $S_Q$. There are $O(J)$ scales, proving (12).

Choose a sufficiently large fixed $A_0$ and let
$$
 \mathcal G=\{x:S_Q(x)\le A_0 KJ\}.
$$
It follows from (12) that
$$
 \int_{\mathcal G^c} u\le \tfrac14\int u .
 \tag{14}
$$

### 5.2. How far to look for enough samples

Let $M_0=|\mathcal A|$. We have $M_0\asymp Q^2$. For the lower bound there are $\gg Q$ squarefree integers $q$ in $(Q/2,Q]$ by the union bound over square divisors, since $\sum_{j\ge2}j^{-2}<1$. Also
$$
 \sum_{q\le Q}\frac q{\varphi(q)}
 =\sum_{q\le Q}\sum_{d\mid q}\frac{\mu^2(d)}{\varphi(d)}
 \le Q\prod_p\left(1+\frac1{p(p-1)}\right)\ll Q.
$$
Thus $\gg Q$ of those squarefree integers have $\varphi(q)\gg Q$.

For $Q^{-2}\le\delta\le1/2$ put $M_\delta(x)=\#\{\alpha\in\mathcal A:\|x-\alpha\|\le\delta\}$. We claim
$$
 \int |M_\delta-2\delta M_0|^2\ll Q^2\delta J^3 .
 \tag{15}
$$
Indeed for $n\ne0$,
$$
 \left|\sum_{\alpha\in\mathcal A}e(n\alpha)\right|
 \le \sum_{q\le Q}\sum_{d\mid(q,n)} d
 \le Q\tau(|n|),
$$
by the Ramanujan sum identity $\sum_{h\bmod q}^{*}e(nh/q)=\sum_{d\mid(q,n)}d\mu(q/d)$ from Möbius inversion. The indicator of the radius $\delta$ arc has nonconstant Fourier coefficients $O(\min(\delta,1/|n|))$. Parseval now gives (15) since
$$
 \sum_{1\le n\le X}\tau(n)^2\ll X\log^3(2X).
$$
For this last bound, $\tau(n)^2$ is at most the number of ordered factorizations into four positive integers, by $(a+1)^2\le\binom{a+3}{3}$ at prime powers of exponent $a$. Sum over three factors and bound the choices for the fourth by $X$ divided by their product. In Parseval, use this up to $1/\delta$ and then on dyadic ranges above it, noting $\log(2/\delta)\ll J$.

Take radii starting at $Q^{-2}$ and doubling until reaching $1/2$, using $1/2$ as the final radius if a doubling would exceed it. Let $\delta(x)$ be the first radius for which $M_\delta(x)\ge\delta M_0$. Such a radius exists. At each earlier scale $r$ the measure where $\delta(x)>r$ is $O(J^3/(rQ^2))$ by (15). Since there are $O(J)$ scales,
$$
 \int\delta(x)\,dx\ll J^4/Q^2 .
 \tag{16}
$$

### 5.3. Comparing to the samples and integrating

Fix $x\in\mathcal G$ and let $\delta=\delta(x)$. Among the $M_\delta(x)\gg\delta Q^2$ samples within distance $\delta$, at least half satisfy
$$
 S_Q(\alpha)\le A_1 KJ^2
 \tag{17}
$$
for a fixed large $A_1$. To prove this, first take roots with $|e(x)-\rho_i|>4\pi\delta$. Their total contribution at each sample is at most $2 S_Q(x)$ by the triangle inequality. There are at most $4\pi\delta S_Q(x)$ other roots since $\delta\ge Q^{-2}$. Each contributes $O(Q^2 J)$ summed over all samples by (7). Dividing by $M_\delta(x)$ proves the required average bound and hence (17).

Since $A_1 KJ^2<Q^2$ for large $K$, no summand in (17) is truncated. Thus $S(\alpha)=S_Q(\alpha)\le A_1 KJ^2\le L$ and these samples are good. By (6), for every one of them
$$
 (u(x)-Y)_+\le (u(\alpha)-Y)_+ + O(\delta KJ^2).
$$
Average this inequality over the samples satisfying (17), then enlarge the sum of nonnegative terms to all nearby good samples. For a fixed radius $\delta$, integrate over $x\in\mathcal G$ with $\delta(x)=\delta$. Each good sample occurs on a set of measure at most $2\delta$, with averaging weight $O(1/(\delta Q^2))$. Summing over radii and using (16) gives
$$
 \int_{\mathcal G}(u-Y)_+
 \ll \frac{J}{Q^2}\sum_{\alpha\ {\rm good}}(u(\alpha)-Y)_+
       +\frac{KJ^6}{Q^2}.
$$
The last term is bounded. By $(\log^+ v-Y)_+\le e^{-2Y}v^2$ for $Y\ge0$ and by (10), the first term is
$$
 \ll \frac{J}{Q^2}e^{-2Y}\frac{Q^4}{K}\ll1
$$
since $Y=4\log J$ and $Q^2\le KJ^6$. Together with Section 4 and (14), this gives
$$
 \int u\le\int\min(u,Y)+\int_{\mathcal G}(u-Y)_+ +\int_{\mathcal G^c}u
 \le O(1)+\tfrac14\int u .
$$
This proves (3).

## 6. Consequences of the logarithmic estimate

For $0<r<1$, the Poisson inequality for $\log|W/D|$ and the bound $(1+r)/(1-r)$ on the Poisson kernel give
$$
 \max_{|z|=r}|W(z)|\le D\exp(O(1/(1-r))).
$$
On the unit circle the maximum increases by at most a factor $r^{-k}$ from this smaller circle, by the maximum principle applied to the reversed polynomial. Take $r=\exp(-1/\sqrt K)$ and let $D$ decrease to $D_0$. This gives (4), including $D_0>0$ for nonzero $W$. At the fixed interior point $1/2$ we can apply the Poisson inequality to the reversed polynomial
$P(z)=z^{K+1}W(1/z)$, whose boundary absolute values are those of $W$ with the angle negated. Thus
$$
 |P(1/2)|\ll D_0 .
 \tag{18}
$$

For the finitely many smaller $K$, increase $C$ in (1) to meet the hypotheses of [the quadratic-interval estimate](quadratic-distance.md). Equations (6) and (8) there give $\|W\|_2\ll K N^{-3/2}\|R\|_2$, since its interval $I$ lies in $[B,N-1]$. Those estimates apply also to complex coefficients by the same proof or by taking real and imaginary parts. Cauchy–Schwarz gives (3) with an absolute constant on this bounded range of $K$, and (4) and (18) follow as above.

Finally put
$$
 G_n=T_{n+K}-\sum_{j=1}^K v_j a_{n+j},\qquad
 W(z)=2z^{K+1}-(2-z)\sum_{j=1}^K v_j z^j .
$$
We have $R=(2-E)G$ on $[B,N-1]$ by $2T_m-T_{m+1}=2a_{m+1}$. Hence $\|R\|_2\le3\|G\|_{\ell^2[B,N]}$. Since $P(1/2)=2^{-(K+1)}W(2)=2$, (18) gives the lower bound in (2). The coefficient estimate (4) controls real or complex linear combinations of shifted totients. It does not bound the cost of enforcing an odd integer pairing in their kernel.
