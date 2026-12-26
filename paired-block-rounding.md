# Rounding the optimized tail for every strict gap

For a bounded number of blocks, [the cube for arbitrary shifts](cube.md#2-isolating-a-coordinate-by-the-cube) can include all eight translates of every endpoint. This removes the logarithmic gap restriction for the bounded lists used here in [block interpolation](paired-block-interpolation.md#1-statements). Keeping polynomial losses in that argument lets us round an optimized real tail with a margin of $X$ times a fixed power of the bit length. We also give a tradeoff with the precision of the rounding.

## 1. The finite optimization and the bound

Keep any [original strict pair and allowed step](paired-disjoint.md#1-the-statistic), the original signs and odd pairing, and $m=\lfloor\log_2 X\rfloor+1$. Let $I$ be the consecutive scan of $.078X+O(1)$ starts. With $N\le r<2N$, $i=0,1$, use the [integer input](paired-block-interpolation.md#1-statements)
$$
 h=3H,\qquad R=(2r-i)h,\qquad
 P_b(t)=-\Delta_G\Delta_h\Delta_R a(t+ih+b),\qquad a(n)=\varphi(n)/2.
$$
Thus $P_b$ also equals the corresponding signed difference of proper-divisor sums divided by two. In particular $P_b(t+1)=P_{b+1}(t)$. The upper bound $G\le .075X$ suffices here with the original hypotheses on the step and the lower bound on $G$.

Fix a bound $s_0$ on the number of blocks. For a partition into integer blocks
$0=b_0<b_1<\cdots<b_s=M$, $1\le s\le s_0$, $m\le M<2m$, put
$$
 l_j=b_j-b_{j-1},\quad W_0=P_0,\quad
 W_j=\sum_{b=b_{j-1}+1}^{b_j}2^{b_j-b}P_b,\quad z=(1,0,\ldots,0).
$$
Write $U_n=\sum_{j\ge1}2^{-j}P_{n+j}$ and
$U_M^*=\sum_{j=1}^m2^{-j}P_{M+j}$. Define the finite maximum
$$
 \mathcal C_M=\max\left|\sum_t \mu_t U_M^*(t)\right|,
 \qquad \sum_t\mu_t W(t)=z,\quad |\mu_t|\le1
$$
over real means on admissible supports in $I$. Admissibility means disjointness throughout the support of all eight translates of $[0,2m]$ per start. All additional slots are arithmetic conditions only. This is a finite optimization by rational linear programs, one for each sign and support.

Use the following explicit, generous exponents
$$
 d=8(s_0+3),\qquad C=100\cdot 2^d,\qquad B=100Cd^2.
$$
For integer $K\ge1$ put $T=m+K$ and require $T\le X^{1/300}$. This includes every fixed polynomial in $m$ for $K$.

**Theorem.** At all sufficiently large scales, uniformly in these choices,
$$
 \mathcal C_M\ge X^2 m^{-10C}.
$$
Every admissible ternary solution of $\sum_t y_t W(t)=z$ has
$|\sum_t y_t U_M(t)|\le\mathcal C_M+O(X)$. Conversely for every odd integer $q$ with
$$
                  |q|2^M\le\mathcal C_M-Xm^{3B+2}T^{140},        \tag{1}
$$
there are admissible $y_t\in\{-1,0,1\}$ satisfying
$$
 \sum_t y_t W(t)=z,\qquad
 \left|\sum_t y_t U_M(t)-q2^M\right|\le Xm^{2B}T^{71}2^{-K}.      \tag{2}
$$
For example, taking $K=m^2$ gives the margin $Xm^{3B+283}$ and error $Xm^{2B+143}2^{-m^2}$, using the slightly larger displayed powers of $m$ for simplicity. The lower limit on $X$ need not be effective. [Section 7](#7-the-order-of-the-maximum-for-every-strict-gap) sharpens the size estimates to the order of the absolute tail, uniformly over the same gaps.

The parity restriction is essential to the proof. Under rationality the left side of the inequality in (2) would be a multiple of $2^{M+1}$ by [the current parity identity](paired-block-interpolation.md#74-the-tail-and-the-odd-current-sum). The construction leaves open whether that discrepancy is nonzero.

## 2. An inverse estimate with explicit losses

Take at most $d$ distinct shifts $0\le j_i\le X$ and the linear combination
$f(t)=\sum_i\alpha_i a(t+j_i)$. Use $I^-$ obtained by deleting the last point of $I$. Write $E=\sum_{I^-}\|f(t)\|^2$, where $\|\cdot\|$ denotes distance to the nearest integer. We show
$$
 \begin{aligned}
   \sum_{I^-}|f(t)|^2 &\ge X^3 m^{-5C}\sum_i|\alpha_i|^2,\\
   E\le Xm^{-B} &\quad\Longrightarrow\quad
   \sum_i\|\alpha_i\|^2\le m^{5C}X^{-3}E.                       \tag{3}
 \end{aligned}
$$

We give the quantitative details of [the cube estimate (3)](cube.md#2-isolating-a-coordinate-by-the-cube). Apply it on the fixed subinterval $[2.56X,2.63X]$ of $I^-$ with its two parity bands. For each $i$ choose an integer $1\le B_i\le m^C$ and a set of at least $Xm^{-C}$ distinct primes $\ell\in[Xm^{-C},5X]$ such that
$$
       \sum_{\ell}|B_i\alpha_i(\ell-1)/2|_*^2
           \le m^C\sum_{I^-}|f(t)|_*^2.                         \tag{4}
$$
Here either both norms are ordinary absolute values or both are distances to an integer.

Indeed in that proof take its prime $p$ in $[m^2,2m^2]$ avoiding the $O_d(m)$ prime divisors of the nonzero shift differences. The fixed primorial and the number of vertices depend only on the number of shifts. Each multiplier $e_v$ is at most $m^3$ eventually, and their product $D$ is at most $m^{3\cdot2^d}$. The factors $g,r$ there are at most $D$, so $B_i=(p-1)\varphi(g)\le pD$. The prime progression has modulus at most $2pD^2$ and interval length $\gg X/(pD)$, with the interval at scale $\asymp X/(pg)$. Thus [Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html) gives $\gg_d X/(mp^2D^3)$ primes there. We may use a fixed saving of $m^{-2C}$ in the prime number theorem. For each prime the cube expresses the quantity inside the norm on the left of (4) as a sum of $f$ values with integer weights of absolute sum at most $2^d m^3$. Each vertex is injective in $\ell$. This gives (4) and the first line of (3) by using a largest coefficient.

Now suppose $E\le Xm^{-B}$ and put $\delta=m^{-B/4}$. For each $i$, at least $Xm^{-C}/2$ distinct $u=(\ell-1)/2$ have
$\|B_i\alpha_i u\|\le\delta$ by (4). Two such integers have difference $1\le h_0\le m^{2C}$. Let $\beta$ be the centered fractional part of $h_0B_i\alpha_i$. We have $|\beta|\le2\delta$ and $\|\beta u\|\le h_0\delta$ for every such $u$. For $\beta\ne0$ there are at most
$$
 O((X|\beta|+1)(1+h_0\delta/|\beta|))
$$
possibilities, counting the nearest integer and then the integers in its interval. Comparing with the lower bound gives $|\beta|\le X^{-1}m^{4C}\delta$, also true at zero. Thus every $\alpha_i$ differs from a rational of denominator at most $m^{3C}$ by at most $X^{-1}m^{4C}\delta$. Use a common denominator $Q\le m^{3Cd}$, with corresponding numerators $u_i$.

If $Q\nmid u_i$ for some $i$, choose a distinct prime $q_j\equiv1\bmod 2Q$ for each other index $j$, avoiding divisors of $j_i-j_j$ and with $q_j\le m^{30Cd}$. To see the bound, choose an auxiliary prime between $m^2$ and $2m^2$ coprime to $2Q$ and refine the prescribed class by every nonzero class at that prime. [Xylouris, Theorem 1.1](https://arxiv.org/pdf/0906.2749#page=9) gives a prime of size $O((4Qm^2)^{5.2})$ for each refinement. Only $O_d(m)$ choices need be discarded. Require $t+j_i$ prime with
$$
        t+j_i\equiv-1\bmod 2Q,\qquad
        t+j_i\equiv j_i-j_j\bmod q_j\quad(j\ne i).
$$
This is one reduced class of modulus at most $m^{35Cd^2}$. Siegel–Walfisz with saving $m^{-40Cd^2}$ gives at least $Xm^{-36Cd^2}$ such $t\in I^-$. We have $a(t+j_i)\equiv-1\bmod Q$ while $Q\mid a(t+j_j)$ for $j\ne i$. As $O_d(m^{4C}\delta)=o(1/Q)$, we get $\|f(t)\|\ge1/(2Q)$, contradicting the energy bound. Hence all approximating rationals are integers. After subtracting these integers from the coefficients the new sum has absolute value $o(1)$ everywhere, so the first line of (3) proves its second line.

For $1\le n\le s_0+3$ and distinct ordered local offsets $0\le e_1<\dots<e_n\le M+K+1$, put $v(t)=(P_{e_j}(t))_{j\le n}$. All shifts after expanding $\xi\cdot v$ are in $[0,X]$ since $G\le .075X$, $(2r+1)h=o(X)$ and $M+K+1=o(X)$. Collect coincident shifts. The coefficients at $ih+e_j$ form an integral lower triangular transform of $\xi$ with diagonal one, because $G,h,R$ are positive. Its inverse has bounded integer entries depending only on $s_0$. This transfers (3), even with coincidences, to
$$
 \begin{aligned}
   \sum_{I^-}|\xi\cdot v|^2&\ge X^3 m^{-6C}|\xi|^2,\\
   E_v=\sum_{I^-}\|\xi\cdot v\|^2\le Xm^{-B}
     &\quad\Longrightarrow\quad
     \operatorname{dist}(\xi,\mathbb Z^n)
                         \le m^{3C}X^{-3/2}\sqrt{E_v}.          \tag{5}
 \end{aligned}
$$
This direct use of the cube accounts for the full range of strict gaps.

**Polynomial twists.** The second line of (5) also holds with energy
$\sum_{I^-}\|\xi\cdot v(t)+p(t)\|^2$ for the polynomial twists in the [original inverse estimate](paired-block-interpolation.md#1-statements). Here $p$ has fixed degree bound $k_0$ separately on each class of one modulus $1\le D_0\le X^{.9}$. For this variant replace $d$ by $8(s_0+3)(k_0+2)$ in the definitions of $C,B$, and use the hypothesis $E_v\le Xm^{-B-1}$ with the twisted energy. Apply $\Delta_{D_0}^{k_0+1}$ on the interval shortened by $(k_0+1)D_0$ at the right. This kills the twist, multiplies the energy bound by at most $4^{k_0+1}$ and leaves the two fixed parity bands available in (4). The prime count excluding rational coefficients still uses an interval of length comparable to $X$. The shifts are in $[0,X]$, and after collection the same triangular matrix argument has diagonal $(-1)^{k_0+1}$. Applying (3) gives the claimed bound, absorbing the constants in the passage from $5C$ to $6C$ in the squared estimate.

## 3. Appending the block before rounding

Put $b_{s+1}=M+K$, $l_{s+1}=K$ and append to $W$ the coordinate
$$
      W_{s+1}(t)=\sum_{j=1}^K 2^{K-j}P_{M+j}(t).
$$
Call the resulting integer column $\widehat W$. Use the normalized column and the endpoint column
$$
 A=(W_0,2^{-l_1}W_1,\ldots,2^{-K}W_{s+1},U_{M+K}),\qquad
 v=(P_0,P_1,P_{b_1+1},\ldots,P_{b_{s+1}+1}).
$$
Both have entries $O(X)$ uniformly throughout $I$ and its first $10m$ forward translates by $|P_j(t)|\ll X+j$. Also $|U_M-U_M^*|=O(1)$, proving the upper bound on ternary solutions.

We have $2\widehat W(t)-\widehat W(t+1)=D v(t)$ with
$$
 D(a,c_0,\ldots,c_{s+1})
    =(2a-c_0,2^{l_1}c_0-c_1,\ldots,2^Kc_s-c_{s+1}).
$$
For $A$ the analogous matrix is square, with the block rows normalized by $2^{-l_j}$ and a last unit row. Its inverse has norm $O_{s_0}(1)$ by backward substitution. Applying the first line of (5) to this matrix transposed and using the triangle inequality gives
$$
       \sum_I|\lambda\cdot A(t)|^2\ge X^3m^{-7C}
                        \qquad (|\lambda|=1).                  \tag{6}
$$
The same bound holds after deleting any $O(T^{62})$ points from $I$, by the spare factor in (5) and $T^{62}=o(Xm^{-7C})$.

Write $b(t)=\sum_{j\ge0}2^{-j-1}v(t+j)$, so $Db(t)=\widehat W(t)$ by telescoping and the last two entries of $b$ are $U_M,U_{M+K}$. For $V=q2^M$ and any integer $c$, the exact real mean
$$
         \sum_t\mu_t A(t)=(z,V-2^{-K}c,c)
$$
therefore gives
$$
 \sum_t\mu_t b(t)=((1+q)/2,q,2^{b_1}q,\ldots,2^M q,c)
                    \in\mathbb Z^{s+3}                         \tag{7}
$$
by the oddness of $q$. Its image under $D$ is $(z,2^K V-c)$.

## 4. Controlling small frequencies

We select a set of exceptional points to remove and a separate set that detects large values of the remaining frequencies. The conflict graph on $I$ joins starts whose input intervals through $2m$ meet. Each vertex has degree $O(m)$ by counting the possible differences of starts, and each start has disjoint intervals internally by the original exclusion on $p_*$.

For $\zeta\in[-1/2,1/2]^{s+2}$ let $r_\zeta(t)$ be the centered fractional part of $\zeta\cdot\widehat W(t)$. Call a frequency small if
$$
               \sum_I r_\zeta(t)^2\le H_0=Xm^{-2B}T^{-100}.
$$
For each such frequency (5) gives
$$
 D^{\mathsf T}\zeta=h_\zeta+\eta_\zeta,\qquad
 h_\zeta\in\mathbb Z^{s+3},\qquad
 |\eta_\zeta|\le X^{-1}T^{-50},                                \tag{8}
$$
since the endpoint energy on $I^-$ is at most $10H_0$. Give this frequency the integer mark $g\cdot h_\zeta$ with
$g=(1,2,2^{b_1+1},\ldots,2^{M+K+1})$. The marks have magnitude $O_{s_0}(2^{M+K})$ since $Dg=0$.

Whenever a signed sum of at most $10T$ marks vanishes, the same sum of centered rows has distance at most $T^{-48}$ to an integer at every point. In fact the sum of the $h_\zeta$ is orthogonal to $g$, hence lies in $D^{\mathsf T}\mathbb Z^{s+2}$ by backward substitution. Subtract this integer frequency from the signed sum of frequencies to obtain $u$ with $|D^{\mathsf T}u|\le 10X^{-1}T^{-49}$. Forward substitution gives
$|u_0|+\sum_j2^{l_j}|u_j|\ll_{s_0} X^{-1}T^{-49}$. Apply the entry bound for $A$.

Start with $J=I$. Whenever a small frequency has $|r_\zeta|>T^{-12}$ somewhere in $J$ but $|r_\zeta|>T^{-16}$ at most $T^{60}$ times there, record its mark and delete the latter points. Through $10T$ steps the marks must have distinct subset sums. In a signed relation take the last participating frequency. At its point above $T^{-12}$ each earlier row has magnitude at most $T^{-16}$, contradicting the preceding modular bound. Since $M+K\le2T$, there are fewer than $2^{10T}$ possible integer subset sums of $10T$ such marks. Thus the selection terminates before then.

Now build an independent set $R_1\subset J$, initially empty. While a small frequency has $\sum_{R_1}r_\zeta^2\le T^6$ but $|r_\zeta|>T^{-12}$ somewhere on $J$, record its mark and add $T^{50}$ points above $T^{-16}$ in magnitude, maintaining independence. There are more than $T^{60}$ candidates and only $O(T^{52})$ forbidden vertices through $10T$ steps. Again subset sums must be distinct, this time taking the first participating frequency. On its added points its row has Euclidean norm at least $T^9$. Every later participating row has norm at most $T^3$ there. The pointwise circle triangle inequality followed by the Euclidean triangle inequality would give
$$
               T^9\le 10T\cdot T^3+T^{25}T^{-48}.
$$
This proves termination before $10T$ steps and gives the implication
$$
 \zeta\text{ small},\qquad \sum_{R_1}r_\zeta^2\le T^6
                 \quad\Longrightarrow\quad \max_J|r_\zeta|\le T^{-12}.
$$

Let $J'$ be the points of $J$ with the next $10m$ consecutive integers also in $J$. Then $|I\setminus J'|=O(T^{62})$. For the frequencies satisfying the last implication's hypotheses, $2r_\zeta(t)-r_\zeta(t+1)=\eta_\zeta\cdot v(t)$ on adjacent points of $J$, since the difference is integral and both sides are $o(1)$. Iterating this equality $10m$ times gives
$$
       r_\zeta(t)=\eta_\zeta\cdot b(t)+O(X^{-9})
                           \qquad(t\in J').                    \tag{9}
$$
Both quantities at the far endpoint are bounded. We need (9) only where the means are nonzero.

## 5. A disjoint reserve and the loss in the maximum

Delete the closed neighborhoods of $R_1$ from $J$ to obtain $J_0$. Mark vertices of $J_0$ independently with probability
$$
                   \rho=m^{3B}T^{140}/X=o(1/m).
$$
Use the isolated marked vertices together with $R_1$ as an independent reserve $\mathcal R$. With probability tending to one, $|\mathcal R|\le2X\rho$ and
$$
 \begin{aligned}
   \sum_I r_\zeta^2>H_0
       &\quad\Longrightarrow\quad
             \sum_{\mathcal R}r_\zeta^2\gg\rho H_0,\\
   \sum_{\mathcal R\cap J'} |\lambda\cdot A(t)|
       &\ge \rho X^2m^{-8C}\qquad(|\lambda|=1).                \tag{10}
 \end{aligned}
$$
Indeed $|R_1|\ll T^{51}=o(X\rho)$, and the binomial upper tail bounds the total number of marks. For weights $0\le w_t\le1$ on $J_0$ the probability that the isolated marks carry less than $\rho\sum w_t/8$ is at most
$\exp(-c\rho\sum w_t/m^2)$ by the [isolated-mark estimate](paired-block-threshold.md#4-a-disjoint-sample-for-both-large-and-small-energies), using the coloring of the square of the graph. In the first line the discarded $O(T^{62})$ points cost $o(H_0)$ since $m^{2B}T^{162}=o(X)$. For the second line take weights $\mathbf1_{J'}|\lambda\cdot A|/(C'X)$ with a sufficiently large constant $C'$. Their sum is $\gg Xm^{-7C}$ by (6). Use nets of mesh $2^{-10T}$ on the frequency cube and the unit sphere. The entry bound $|\widehat W|\ll X2^{2T}$ gives negligible error even after summation, using the Lipschitz property of squared circle distance. It suffices to test the first bound on net points of energy at least $H_0/2$ on $J_0$. Both failure exponents dominate the $O_{s_0}(T)$ logarithm of the net sizes, since $\rho H_0=m^B T^{40}$.

By separation of convex sets the second line ensures that means of modulus at most $1/4$ on $\mathcal R\cap J'$ can realize every target for $A$ of norm at most $\rho X^2m^{-8C}/4$. To see feasibility of the original maximum first apply just the second sampling bound with marking probability $m^{-3}$ instead. The same proof gives a disjoint set realizing $(z,X^2m^{-9C},0)$ for the augmented $A$. Its $U_M$ mean is $X^2m^{-9C}$ by
$$
               U_M=2^{-K}(W_{s+1}+U_{M+K}).
$$
Replacing $U_M$ by $U_M^*$ costs $O(X)$ in total. This gives the stated lower bound, and compactness on each of the finitely many supports gives existence of a maximizing pair $(\mathcal T_*,\mu^*)$.

Fix this pair before the random marking with probability $\rho$ and put
$$
 V_*=\sum_{\mathcal T_*}\mu_t^* U_M(t),\qquad
 V_{**}=\sum_{\mathcal T_*}\mu_t^* U_{M+K}(t).
$$
Both are $O(X^2)$ and $\big||V_*|-\mathcal C_M\big|\ll X$. Begin with $\mathcal T_*\cap J_0\cap J'$. Discard any vertex having a mark in its closed neighborhood in $J_0$. Pad each neighborhood with fresh independent dummy trials of probability $\rho$ to a common size $D_0=O(m)$, also discarding the vertex on any dummy mark. The survivors $\mathcal T_1$ are disjoint from and nonconflicting with $\mathcal R$.

Each vertex survives with probability $p=(1-\rho)^{D_0}$. With probability tending to one,
$$
 \sum_{\mathcal T_1}\mu_t^* A(t)
    =p(z,V_*-2^{-K}V_{**},V_{**})+O(Xm^{2B}T^{70}).             \tag{11}
$$
The deterministic deletions cost $O(XT^{62})$. Two survival indicators are independent at graph distance greater than two, and otherwise have covariance $O(m\rho)$ by Cauchy–Schwarz. Thus the variance in each coordinate is
$O(X^3m^3\rho)=O(X^2m^{3B+3}T^{140})$, sufficient by Chebyshev's inequality.

Realize (10) and (11) together. The loss
$$
       \mathcal C_M-p|V_*|\ll X+X^2m\rho
                        =o(Xm^{3B+2}T^{140})
$$
shows that for $V=q2^M$ satisfying (1), $|V|\le p|V_*|$. Scale the surviving means by $V/(pV_*)$ and choose $c$ a nearest integer to $V V_{**}/V_*$. The distance to $(z,V-2^{-K}c,c)$ is $O(Xm^{2B}T^{70})$ by (11), which is $o(\rho X^2m^{-8C})$. Correct this discrepancy on $\mathcal R\cap J'$ as above. Give zero means to all other reserve points.

Preserving the contribution of $\mathcal T_1$ to this real vector, move its means to a vertex of their feasible polytope inside $[-1,1]^{\mathcal T_1}$. There are at most $s+3$ entries strictly between the endpoints by linear dependence of any larger set of free columns. The resulting means $\mu_t$ satisfy (7) and are supported on $J'$.

## 6. Exact integer rounding

Take independent $y_t=\pm1$ with the prescribed means on $\mathcal T_1$. On $\mathcal R$ use independently the probabilities $1/4\pm\mu_t/2$ at $\pm1$ and $1/2$ at zero. Elsewhere put $y_t=0$. For $z'=(z,2^K V-c)$ consider Fourier inversion for $\sum_t y_t\widehat W(t)=z'$. The integrand at frequency $\zeta$ is
$$
   e(-\zeta\cdot z')\prod_t\mathbb E e(y_t r_\zeta(t)),
                  \qquad e(x)=\exp(2\pi i x).
$$
Its absolute value is at most $\exp(-c_1\sum_{\mathcal R}r_\zeta^2)$ for an absolute $c_1>0$ by comparing the masses at zero and one on the reserve.

When the reserve energy is at most $T^6$, (10) implies smallness. The set $R_1$ then gives the pointwise bound $T^{-12}$ on $J$. Using (9) at every nonzero mean,
$$
 \sum_t\mu_t r_\zeta(t)=\eta_\zeta\cdot\sum_t\mu_t b(t)+O(X^{-8})
                      \equiv \zeta\cdot z'+O(X^{-8})\pmod1.
$$
Here (7) makes the contribution of $h_\zeta$ integral, and the image of (7) under $D$ is $z'$. The product after centering has logarithm
$$
  -2\pi^2\sum_t\operatorname{Var}(y_t)r_\zeta(t)^2
               +O\big(T^{-12}(T^6+s+3)\big).
$$
This follows by Taylor expansion on the reserve and the at most $s+3$ other nondeterministic variables. The integrand has positive real part throughout this region. On $[-2^{-10T},2^{-10T}]^{s+2}$ the real part is at least $1/2$ by the entry bound. Thus the positive contribution is at least $\exp(-O_{s_0}(T))$ while the remaining integral has modulus at most $\exp(-c_1 T^6)$.

The exact target therefore has probability at least $\exp(-O_{s_0}(T))$. Since the last coordinate has mean $c$ and there are at most $2X\rho+s+3$ nondeterministic variables of size $O(X)$ after weighting by $U_{M+K}$, Hoeffding's inequality gives
$$
 \Pr\left(\left|\sum_t y_t U_{M+K}(t)-c\right|>Xm^{2B}T^{71}\right)
                  \le 2\exp(-\Omega_{s_0}(m^B T^2)).
$$
We can meet both requirements. For this solution
$$
       \sum_t y_t U_M(t)-q2^M
           =2^{-K}\left(\sum_t y_t U_{M+K}(t)-c\right).
$$
This proves (2) with the original disjointness condition and completes the argument.

## 7. The order of the maximum for every strict gap

Put $B_0=\ln m$ and
$$
       A_*=\frac{XB_0}{m\ln B_0},\qquad D_*=\frac{X}{m} A_*.
$$
For all the parameters in Section 1 we have
$$
    \mathcal C_M\asymp_{s_0} D_*,\qquad
    \left|\sum_t y_t U_M(t)\right|\le\mathcal C_M+O(2^{-m}D_*)    \tag{12}
$$
for every admissible ternary solution. In particular (1) and (2) apply to odd $q$ with $|q|2^M\le c_{s_0}D_*$ for a sufficiently small positive constant. This extends the order of the [disjoint interpolation threshold](paired-block-threshold.md#1-the-bound) for the current-one target to every original strict gap. The [leading constant](paired-block-constant.md) for the special choices there is a separate calculation.

The [exponential moment bound (10)](paired-block-threshold.md#6-the-scale-of-the-tail) gives $\sum_{t\in\mathcal T}|P_b(t)|\ll D_*$ on every admissible support for $b\le4m$. Its proof uses the support size $O(X/m)$ and bounds on $V$ at arguments through $5X$ and works unchanged for all these gaps. This proves the upper bound on the maximum. We obtain an error $O(2^{-m}D_*)$ in passing to $U_M$ by summing through $2m$ terms after $M$, then using $O(2^{-2m}X^2)=O(1)$ for the rest.

For the lower bound drop the appended block and use
$$
  A_0=(W_0,2^{-l_1}W_1,\ldots,2^{-l_s}W_s,U_M),\qquad
  v_0=(P_0,P_1,P_{b_1+1},\ldots,P_{b_s+1}).
$$
Write $2A_0(t)-A_0(t+1)=E_0v_0(t)$ as in Section 3. We recall the [large-coordinate pools](paired-block-threshold.md#2-many-large-individual-coordinates) at $\theta=1$. For each coordinate $j$ one can take $\gg_{s_0}X/m$ candidate pairs $(t,t+1)$ such that
$$
       |(v_0)_j(t)|\ge c_0 A_*,\qquad
       \sum_{b\ne j}|(v_0)_b(t)|\le c_0 A_*/2                  \tag{13}
$$
for some $c_0>0$ depending only on $s_0$. All pairs over all coordinates can be taken mutually nonconflicting, with either choice of one member of each pair.

Here are the uniformity and selection details. The local offsets in $v_0$ are through $2m$. Distinct members of $ih+\{0,h\}+\{0,G\}+\{0,R\}$ differ by more than $2m$, by the size assumptions and the exclusion on $p_*$. Thus the pool proof has distinct arguments and needs to exclude only prime divisors of a bounded number of nonzero differences of size $O(X)$. Among primes in $[C_0m,2C_0m]$ this costs $O_{s_0}(m/B_0)$ choices, absorbed for sufficiently large fixed $C_0$. The cited proof prescribes $k=\lfloor B_0/(8\ln B_0)\rfloor$ of the remaining primes at one argument and supplies pools of sizes $\asymp X\lambda_j$ satisfying (13), with $\lambda_j=m^{-1/4+o(1)}$. Its conflicting pair bound is $O_{s_0}(mX\lambda_j\lambda_{j'})$ between pools $j,j'$. This uses the CRT for disjoint prime prescriptions. For a shared prime, each of the $k$ primes at the first argument permits only $O(1)$ conflicting differences, giving an additional $O(kX\lambda_j)$ already absorbed above. After deleting pairs with degree into any pool $j'$ above a sufficiently large constant times $m\lambda_{j'}$, at least half of each pool remains by averaging. Greedy choices now supply the claimed $\gg_{s_0} X/m$ pairs per coordinate.

Choose one member of each pair independently and uniformly. For each unit $\lambda$ take $j$ maximizing the absolute entries of $E_0^{\mathsf T}\lambda$. The largest entry in magnitude is $\gg_{s_0}1$ by the inverse norm bound. On every pair in pool $j$, (13) implies that at least one member $u$ has $|\lambda\cdot A_0(u)|\gg_{s_0} A_*$. A binomial tail estimate therefore gives, except with probability $\exp(-\Omega_{s_0}(X/m))$, a sum of these absolute values over the selected starts of size $\gg_{s_0}D_*$. This holds simultaneously on an $m^{-3}$ net on the sphere with positive probability. The bound $|A_0|\ll_{s_0}X$ and $O(X/m)$ selected starts allow passage to all directions. Convex separation now supplies means of modulus at most one on the selected support with $\sum_t\mu_t A_0(t)=(z,c_2 D_*)$ for some $c_2>0$ depending only on $s_0$. The truncation bound proves (12).
