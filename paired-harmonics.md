# High harmonics of the actual alternating sums

Keep the original strict pair, its odd pairing, and the [alternating sums](paired-alternating.md#1-statement) with weights $(-1)^r$ and either reference. Take the consecutive exponent interval $I$ there, $A=A_M$, $E=E_M$, $B=\ln m$, $\sigma=1/\sqrt{mB}$, and put
$$
             e(x)=\exp(2\pi i x),\qquad
             \mu(k)=\mathbb E_{t\in I}e(kA(t)).
$$
Here $\mu$ denotes the empirical Fourier coefficient. The input $2^m A$ is the sum of signed integer labels from the proper-divisor lists.

## 1. Bounds

For any allowed gap at each scale, the following bounds hold outside a fraction $o(1)$ of choices of the allowed prime $p_*$ and even $M\in[N,2N]$, sampled uniformly and independently. We use just the simultaneous good parameters of [the prime-band estimates (6)](paired-concentration.md#3-prime-bands-for-short-sums). There is no assumption on $S$.

* For integer $k$ with $|k|\sigma\to\infty$ and $|k|=o(m)$,
$$
                  |\mu(k)|\le \frac2\pi+\frac{3\pi}{128}+o(1)
                                  =0.71025085\ldots+o(1).            \tag{1}
$$
* For positive integers $k_0$ and integers $D\ge0$ with $k_0\sigma\to\infty$ and $2^D k_0=o(m)$,
$$
                    \sum_{a=0}^D |\mu(2^a k_0)|^2<.884.           \tag{2}
$$

Thus in a growing doubling sequence in this range the typical bias tends to zero. The range reaches above $\lambda/\sigma$ for any $\lambda=o(\sqrt{m/B})$. The proofs work uniformly along all sequences satisfying the bounds. Under rationality we would have $\mu(k)=o(1)$ for **each** such $k$, since $A=E$ eventually and the high harmonics of $E$ vanish. The unconditional bounds allow this behavior.

The starting point is the [doubling identity](paired-alternating-transfer.md#1-doubling-and-the-cross-term)
$$
               A(t)\equiv E(t)+\beta(t)\pmod1,\qquad
               \beta(t+1)\equiv2\beta(t)\pmod1.                  \tag{3}
$$
We will control the harmonics of $E$ and then allow arbitrary dependence between $E$ and the doubling orbit.

## 2. A common prime model for shifted sums

For any integer $0\le D\le 2B$ use $I_D=\{t\in I:t+D\in I\}$. Expectations and root mean squares in Sections 2 and 3 use the uniform measure on $I_D$. Partition this interval into pieces of length comparable to $X^{.9}$ and fix one $t_0$ in each piece. Write $R=P^2/2$, $T=3H$, and use the functions
$$
 \begin{aligned}
 b_p(z)&=\sum_{r=N}^{N+M-1}(-1)^r
    \left(\mathbf1_{p\mid z+T+2rT}-\mathbf1_{p\mid z+2rT}\right),\\
 f_{\delta,l}(t)&=\frac{t_0+\delta G}{2^m} F_P(t+m+l+\delta G),
 \qquad F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p).
 \end{aligned}
$$
For $P<p\le R$ we have $p\nmid 2T$, $|b_p|\le2$ by alternation, and the average of $b_p$ over its period is zero. The factors $f_{\delta,l}$ are constant on each piece and class modulo $\Pi=\prod_{p\le P}p$, and satisfy $1/B\ll f_{\delta,l}\le 4$ by Mertens' theorem.

For $0\le j\le D$ define
$$
 \widetilde E_j(t)=\sum_{P<p\le R}\frac1p
   \sum_{h\ge1}2^{-h}\sum_{\delta=0,1}(-1)^\delta
    f_{\delta,j+h}(t)b_p(t+m+j+h+\delta G).
$$
The use of the same $t_0$ at every shift makes $\widetilde E_j-2^{-d}\widetilde E_{j+d}$ exactly the sum through $h=d$ whenever $j+d\le D$. We have
$$
           \|E(t+j)-\widetilde E_j(t)\|_2\ll 1/(m\sqrt B).        \tag{4}
$$
Indeed [the divisor truncation (4)](paired-alternating.md#1-statement) at $R$ has this error, since $m\sqrt{N/X}$ is negligible. Restricting to $t+j\in I_D+j\subset I$ changes that bound by at most a factor $\sqrt{|I|/|I_D|}$. Only prime divisors remain through $R<P^2$. At each argument the factor from primes dividing $\Pi p_*$ is constant in $r$ and across the shift by $T$. Replacing it by $F_P$ after freezing the linear prefactor costs $O(p_*^{-1})$, since $\sum_{P<p\le R}1/p\ll1$. Freezing the linear prefactor on side $\delta$ to $(t_0+\delta G)/2^m$ costs $O((X^{.9}+NH+m)/X)$ by partial summation, since the signed count on each prime progression has magnitude at most one on all prefixes. Both costs are negligible in (4). Extending the frozen sums from $h\le m$ to infinity costs $O(2^{-m})$. This proves (4), with the signs as in [the prime expansion](paired-resonance.md#2-reduction-to-sums-over-primes).

## 3. Cancellation for the prime model

Replace $2^{-h}$ in $\widetilde E_j$ by any real coefficients $a_h$ with $|a_h|\le C2^{-h}$ and $|a_1|\ge 1/C$, for fixed $C\ge2$. Call the resulting sum $Y$. We claim for $1\le |k|=o(m)$,
$$
        \left|\mathbb E_{I_D} e(kY)\right|
            \ll_C (|k|\sigma)^{-2}+\exp(-c m/B)                 \tag{5}
$$
with $c>0$. This includes all the short sums $\widetilde E_j-2^{-d}\widetilde E_{j+d}$ with the same constant, regardless of $d\ge1$.

### Variance after fixing the small primes

On a fixed piece and class modulo $\Pi$, take the model $Y^*$ with $t$ in the arguments of $b_p$ independently uniform modulo each $p$ in $(P,R]$. Keep all the $f_{\delta,l}$ fixed. The summands indexed by $p$ are centered and bounded by $O_C(1/p)$. Put $f=f_{0,j+1}$ and
$$
    K=\left\lceil C_1+2\log_2(4/f)\right\rceil,\qquad
    \mathcal P_K=\{100Km<p\le200Km:p\nmid G+l\ \text{for }|l|\le K\},
    \qquad w_K=\sum_{p\in\mathcal P_K}p^{-2}.
$$
Choose $C_1$ sufficiently large depending only on $C$. Since $f\gg1/B$ we have $K\le 2\lceil 10\log_2 B\rceil$ eventually, so the band lies in $(P,R]$ and satisfies the simultaneous [prime-band bounds](paired-concentration.md#3-prime-bands-for-short-sums). In particular $w_K\asymp\sigma^2/K$. Writing $\rho_p(l)=p^{-1}\sum_{z\bmod p}b_p(z)b_p(z+l)$, those bounds give
$$
 \sum_{p\in\mathcal P_K}p^{-2}\rho_p(0)\gg w_K,\qquad
 \left|\sum_{p\in\mathcal P_K}p^{-2}\rho_p(l)\right|\le B^{-8}w_K
$$
for nonzero differences $l$ between the shifts $h+\delta G$ with $1\le h\le K$ and $\delta=0,1$. The starting shift $j$ cancels from these differences.

In the indicated band keep slots $h\le K$ first. Their variance is $\gg_C f^2w_K$ by retaining the diagonal from $h=1,\delta=0$. Indeed all shifts are distinct, other diagonals are nonnegative, and the off-diagonal cost is $O_C(B^{-8}w_K)$ by absolute summability of the weights. The later slots in this band have standard deviation $O_C(2^{-K}\sqrt{w_K})$ by independence over primes, less than half the first lower bound on standard deviation for our choice of $C_1$. Primes outside this band add nonnegative variance. Hence
$$
               \operatorname{Var}(Y^*)\gg_C \sigma^2 f^2/K.      \tag{6}
$$

### Comparison through order $c m/B$

Let $s$ be the largest even integer at most $.01m/B$. The piece and class together have $Q\gg X^{.9}/\Pi=X^{.9-.1/\ln2+o(1)}$ members. For $1\le l\le s$, expand $Y^l$ by prime indices. Each product of $l$ summands has period dividing the product of the distinct primes used, at most $R^l$ and coprime to $\Pi$. Its complete average equals the corresponding model expectation by the Chinese remainder theorem. The actual class average differs by at most $2R^l/Q$ times the product of the individual suprema. Since the sum of the suprema is $O_C(1)$, the errors in moments of $2\pi kY$ through order $s$, each divided by the corresponding factorial, sum to at most
$$
                     \frac{2R^s}Q \exp(O_C(|k|))\ll X^{-1/2}.
$$
Here $\ln R\le2B$, $\ln X=m\ln 2+O(1)$ and $|k|=o(m)$.

For the independent model the sum of squared bounds on the centered summands of $2\pi kY^*$ is $O_C(k^2\sigma^2)$ by the prime counting upper bound. The exponential moment inequality for independent bounded variables, followed by integration of its Gaussian tail bound, gives
$$
              \mathbb E|2\pi kY^*|^s\le (C_2|k|\sigma\sqrt s)^s .
$$
Indeed for a centered variable in $[-a,a]$ convexity bounds its exponential moment at $z$ by $\cosh(az)\le\exp(a^2 z^2/2)$. Multiply over primes and optimize in $z$. Expanding the characteristic function through degree $s-1$, the expected absolute remainder is bounded by this moment divided by $s!$, at most $(e C_2|k|\sigma/\sqrt s)^s\le 2^{-s}$ eventually since $|k|\sigma/\sqrt s=O(|k|/m)$. As $s$ is even the same estimate with $O(X^{-1/2})$ added applies on the actual piece and class. This proves the characteristic-function comparison to $O(\exp(-c m/B))$.

In the independent model the characteristic function has modulus at most $\exp(-c' k^2\operatorname{Var}(Y^*))$. To see this, square the modulus of each factor and use $1-\cos x\gg x^2$ on the difference of two independent copies after scaling by $2\pi k$, uniformly $o(1)$ since $|k|/P\to0$. By (6) the result is at most
$$
                O_C\big((|k|\sigma)^{-2}K/f^2\big).
$$
The class average of $K/f^2$ is bounded, since $K\ll_C1/f$ and the negative third moment of $F_P$ over a period equals
$$
             \prod_{p\le P}\left(1+\frac{(1-1/p)^{-3}-1}p\right)
                         \ll1.
$$
The class weights in each piece are at most twice uniform for large $X$. Averaging proves (5).

### Fixed windows of phases

For every fixed $L\ge1$, if $|k|\sigma\to\infty$ and $|k|=o(m)$, then on $I_{L-1}$
$$
       \big(k E(t),k E(t+1),\ldots,k E(t+L-1)\big)\pmod1         \tag{7}
$$
converges in distribution to $L$ independent uniform points on the circle. For a fixed nonzero vector of integer harmonics $(v_0,\ldots,v_{L-1})$, let $j$ be its first nonzero index. In $\sum_l v_l\widetilde E_l$ the weights relative to that shift are
$$
                 a_h=2^{-h}\sum_{l=j}^{\min(L-1,j+h-1)}
                                           2^{l-j}v_l .
$$
These meet the hypotheses of (5), since $a_1=v_j/2$. The error in the Fourier coefficient when using (4) is $O_v(|k|/(m\sqrt B))=o(1)$. Thus all nonconstant Fourier coefficients tend to zero, proving (7) by trigonometric approximation.

## 4. How much a doubling orbit can compensate

Let $U_1,\ldots,U_L$ be independent uniform points on the circle. We claim
$$
     \mathbb E\max_x\sum_{j=1}^L\cos\big(2\pi(U_j+2^{j-1}x)\big)
                 \le L\left(\frac2\pi+\frac{3\pi}{128}\right)+\pi.       \tag{8}
$$
This proves (1). Indeed write $|\mu(k)|$ as the real part after rotation by $e(-\theta)$, and average over $L$ consecutive times starting at uniform $t\in I_{L-1}$, changing the mean by $O(L/X)$. By (3) the sum over those $L$ times is bounded by the maximum in (8) with inputs $kE(t+j-1)-\theta$, since the actual starting point $x=k\beta(t)$ is allowed. For fixed $L$ the maximum depends continuously on the inputs. By (7) the expectation tends to that of (8), even with varying $\theta$ by compactness and translation invariance of the limiting law. Divide by $L$ and then send $L$ to infinity.

### Backward recursion

Let $F_0=0$ and for $1\le j\le L$ define the periodic function
$$
 F_j(x)=\max_{b=0,1}\left\{\cos\big(2\pi(U_j+(x+b)/2)\big)
                                      +F_{j-1}((x+b)/2)\right\}.
$$
Here $x$ is the orbit point immediately after the $j$th term. At each step both preimages are allowed, so $\max F_L$ is the maximum in (8). The Lipschitz constants obey $\operatorname{Lip}(F_j)\le\pi+\operatorname{Lip}(F_{j-1})/2\le 2\pi$. Hence $\max F_L\le \int F_L+\pi$, where integrals without limits use $[0,1]$ with Lebesgue measure.

Condition on $F=F_{j-1}$ and put
$$
        h(y)=\tfrac12(F(y)+F(y+1/2)),\qquad
        q(y)=\tfrac12(F(y)-F(y+1/2)),\qquad g(x)=2q(x/2).
$$
Take $0\le x\le1$ for the two preimages. The function $g$ is antiperiodic under a unit shift, and its square and every even function of $g$ are periodic. The two branches have values $h(x/2)\pm(\cos(2\pi(U_j+x/2))+g(x)/2)$. Since $h$ has period $1/2$, the conditional expected increase in the integral of $F$ is $\int H(g(x))\,dx$, where
$$
        H(v)=\mathbb E_U|\cos(2\pi U)+v/2|
                   \le \frac2\pi+\frac{\pi v^2}{32}.             \tag{9}
$$
For the inequality, $H$ is even and $H(0)=2/\pi$. For $0<v<2$ differentiation gives $H'(v)=\arcsin(v/2)/\pi$. Its power series has nonnegative coefficients at odd powers, so $(H(v)-H(0))/v^2$ increases up to $v=2$. For $v\ge2$, $H(v)=v/2$ and the same quotient is maximal at $8/\pi$, with value $\pi/32$.

### Derivative estimate

Write $J(F)=\int |F'|^2$. The two components $h,q$ have respectively even and odd Fourier frequencies. Thus $J(F)=J(h)+J(q)$ and
$$
                 \int g^2=4\int q^2\le J(q)/\pi^2               \tag{10}
$$
by Parseval, since $q$ has no constant term. The functions $F,h,q$ are Lipschitz on the circle, with derivatives defined almost everywhere.

At almost every $x$, for almost every $U_j$, the maximizing branch is unique. Its sign $\varepsilon=\pm1$ is determined by $\cos(2\pi(U_j+x/2))$ and $F$. The derivative there is
$$
     \tfrac12\big(h'(x/2)+\varepsilon q'(x/2)\big)
                        -\varepsilon\pi\sin(2\pi(U_j+x/2)).
$$
The cross term in its square has zero conditional mean by reflection of the angle, and the sine term contributes $\pi^2/2$. Use
$$
       (a\pm b)^2\le 4a^2+\tfrac43 b^2
$$
on the other term. Both squared derivatives of $h,q$ are periodic with period $1/2$, so
$$
            \mathbb E[J(F_j)\mid F]\le\frac{\pi^2}2+J(h)+\tfrac13 J(q)
                        =\frac{\pi^2}2+J(F)-\tfrac23 J(q).
$$
Summing these inequalities over $j$ shows that the sum of the expectations of $J(q)$ for the successive input functions is at most $3\pi^2 L/4$. By (9) and (10) the sum of expected increases of the integral is at most
$$
              2L/\pi+(1/(32\pi))\,3\pi^2 L/4 .
$$
This proves (8).

## 5. A doubling sequence of harmonics

Use $D,k_0$ as in (2), so $D\le 2B$ eventually. Put $k_a=2^a k_0$ and take $t$ uniform on $I_D$. Translate the average for $\mu(k_a)$ by $D-a$ steps. Then $k_a\beta(t+D-a)\equiv k_D\beta(t)$ modulo one. Thus by (3) and (4)
$$
  \mu(k_a)=\mathbb E_{I_D} e(k_D\beta(t))\,g_a(t)
              +O\left(\frac{D}{X}+\frac{k_a}{m\sqrt B}\right),
     \qquad g_a(t)=e\big(k_a\widetilde E_{D-a}(t)\big).
$$
The Euclidean norm of the vector of errors is $o(1)$, since $\sum_{a\le D}k_a^2\le4k_D^2/3$.

The Gram matrix of the $g_a$ has ones on the diagonal. For $a>b$, its entry is the mean exponential at frequency $k_a$ of
$$
                   \widetilde E_{D-a}-2^{b-a}\widetilde E_{D-b}.
$$
By (5) this has modulus $O((2^a k_0\sigma)^{-2}+\exp(-c m/B))$. Hence the sum of absolute off-diagonal entries in any row $a$ is
$$
        \ll \frac{a4^{-a}+\sum_{b>a}4^{-b}}{(k_0\sigma)^2}
                        +D\exp(-c m/B)=o(1).
$$
The operator norm of this Hermitian matrix is at most $1+o(1)$ by the maximum absolute row sum. Equivalently, the norm in mean square of any linear combination of the $g_a$ with coefficient vector of Euclidean norm one is at most $1+o(1)$. Cauchy–Schwarz against the common unit-modulus factor $e(k_D\beta(t))$ and Euclidean duality give (2) with $1+o(1)$ on the right. We next improve that constant.

## 6. Using the fourth and sixth moments

Let $Y=\sum_{a=0}^D c_a g_a$ with arbitrary complex coefficients satisfying $\sum |c_a|^2=1$. Put $u=\sum |c_a|^4$ and $v=\sum |c_a|^6$. We have, uniformly in the coefficient vector,
$$
 \begin{aligned}
 \mathbb E|Y|^2&=1+o(1),\\
 \mathbb E|Y|^4&=2-u+o(1),\\
 \mathbb E|Y|^6&=6-9u+4v+o(1).
 \end{aligned}                                                   \tag{11}
$$
In each expansion, cancel equal indices in conjugate and unconjugated positions of the same monomial. If any remain, let $a$ be the largest remaining index and let $n_b$ be the signed multiplicity of $b$ in the remainder. Thus $\sum_b|n_b|\le6$ and $n_a\ne0$. The product of the phase factors in this monomial is
$$
       e\left(k_a\sum_{b\le a} n_b 2^{b-a}\widetilde E_{D-b}\right).
$$
Starting at shift $D-a$, the weight of slot $h$ in the sum inside this exponential, before multiplying by $k_a$, is
$$
                    2^{-h}\sum_{0\le b\le a,\ a-b<h}n_b .
$$
The first weight is $n_a/2$. Thus (5) applies with $C=6$ and bounds this expectation in modulus by $O((2^a k_0\sigma)^{-2}+\exp(-cm/B))$.

For a fixed pattern of cancellations each cancelled pair can be summed in absolute values at cost $\sum|c_b|^2=1$ after dropping constraints on its index. The uncancelled positions have at most $(a+1)^6$ assignments with coefficients bounded by one. There are boundedly many patterns. The total cost of nonconstant products is therefore
$$
   \ll\sum_{a=0}^D(a+1)^6\big(4^{-a}(k_0\sigma)^{-2}+\exp(-cm/B)\big)=o(1).
$$
The remaining products give the same moments as for independent uniform phases. For the fourth moment the multiplicities are two equal or two distinct indices on each side, giving $u+2(1-u)$. For the sixth they are three equal, a double and a singleton, or three distinct, giving $v+9(u-v)+6(1-3u+2v)$. This proves (11).

Suppose along a subsequence that $S_2=\sum_{a=0}^D|\mu(k_a)|^2\ge.884$. Take $c_a=\overline{\mu(k_a)}/\sqrt{S_2}$. By Section 5,
$$
           \sqrt{S_2}\le\mathbb E_{I_D}|Y|+o(1).
$$
By (1), $\max_a |c_a|^2\le(2/\pi+3\pi/128+o(1))^2/.884<.571$ for large scales, so $u\le.571$ and $v\le.571u$.

For $x\ge0$ use the inequality
$$
         \sqrt x\le \frac{11}{36}+\frac{25}{27}x
                          -\frac{64}{243}x^2+\frac{256}{6561}x^3.
$$
The polynomial matches the value and first derivative at $9/16$ and $9/4$. The fourth derivative of the square root is negative on $(0,\infty)$, so the cubic Hermite remainder has nonpositive sign there. At zero use continuity. Applying this bound at $x=|Y|^2$ and using (11) gives
$$
 \mathbb E|Y|\le \frac{11}{36}+\frac{25}{27}
     -\frac{64}{243}(2-u)+\frac{256}{6561}(6-9u+4\cdot.571u)+o(1)
                    \le .93961+o(1).
$$
The affine upper bound is maximized at $u=.571$. Since $.93961^2<.884$, this proves (2).

Both arguments constrain the actual integer labels at frequencies where the omitted sum has strong cancellation. They give no positive lower bound on a bias that would be incompatible with rationality.
