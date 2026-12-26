# Mean cancellation in smoothed coprime counts

There is a power saving in the error of a smoothed version of the [coprime count](paired-periodic-lift.md). The estimate is for the sum of **absolute** errors over the slots, so it needs no assumption on their dependence. It gives a two-factor Möbius cutoff below the square root on a set of density one, with no prescribed prime divisors at the starts.

## 1. Statement

Take $m=\lfloor\log_2 X\rfloor+1$ for large integer $X$. Write $\ln$ for natural logarithms and put
$$
 y=1/\sqrt2,\qquad \lambda=3/2-\sqrt2=.085786\ldots.
$$
For any real $D>0$ set
$$
 f(v)=\max(0,1-|v-1|),\qquad
 w_D(a)=\sum_{\substack{j\ge1\\(j,a)=1}} f(jD/a),
 \qquad E_D(a)=w_D(a)-\varphi(a)/D .
$$

**Theorem.** Let $\omega(a)$ count distinct prime factors. Then
$$
 \frac1X\sum_{X\le a\le4X}\sup_{T>0}\sum_{h\in\mathbb Z}
                   |E_{2^h/T}(a)|
       \ll m^{1-\lambda}.                                      \tag{1}
$$
Estimating each Möbius term absolutely gives $O(m)$ here. The saving follows from a weighted second moment whose order we can determine,
$$
 \frac1X\sum_{X\le a\le4X} y^{\omega(a)}
       \sup_{T>0}\sum_{h\in\mathbb Z}|E_{2^h/T}(a)|^2
          \asymp m^{2y-1}.                                     \tag{1a}
$$
The lower bound also holds with the supremum replaced by averaging $dT/(T\ln2)$ on $[1,2]$.

For the paired application keep any [strict odd pair](paired-disjoint.md#1-the-statistic), with the same $G=3g$, and take $t=3n-3+j$ over the same scan, $4\mid n$, $.852X\le n\le .878X$, $0\le j\le11$. Let $0<\epsilon<.1$ and use
$$
 H=\lfloor(2\ln2-\epsilon)\log_2 m\rfloor,\qquad
 T=m^{1-\lambda+\epsilon},\qquad D_h=2^h/T .
$$
Outside a fraction $o(1)$ of these starts, uniformly in the chosen pair,
$$
  2^t(2^G-1)S \equiv \frac1T\sum_{h=H+1}^{2m}
             \big(w_{D_h}(t+G+h)-w_{D_h}(t+h)\big)
                    +O(m^{-\epsilon/2})\pmod1.                 \tag{2}
$$
The two-factor formulas for these counts use Möbius arguments at most
$$
 \left\lceil\sqrt{8X/D_h}\right\rceil
 \ll 1+\sqrt X\, m^{-(\ln2-1/2+\lambda/2)+\epsilon}
                            2^{-(h-H)/2}.                       \tag{3}
$$
The exponent $\ln2-1/2+\lambda/2$ is $.23604\ldots$. The large slot arguments still enter the divisor tests. As in the forced-start result, this cutoff compares formulas with the same number of Möbius factors.

Under rationality the left side of (2) eventually vanishes modulo one. We have no separation of the smoothed sum from the integers after division by $T$.

## 2. The smoothing error

Put $\Psi(v)=\sum_{j\ge1} f(j/v)$ for $v>0$. The identity
$$
 \sum_{j\ge1}(v-j)_+=\frac{v^2-v+\{v\}(1-\{v\})}{2}
$$
gives
$$
 \Psi(v)=v+g(v),\qquad
 g(v)=\frac{\{2v\}(1-\{2v\})-2\{v\}(1-\{v\})}{2v}
     =-\frac{\|v\|^2}{v}.
$$
Here $\|v\|$ is distance to the nearest integer. Indeed $v\Psi(v)$ is the sum of $(2v-j)_+-2(v-j)_+$ over positive $j$. Thus $g$ is continuous and piecewise smooth, with
$$
 |g(v)|\ll\min(v,1/v),\qquad |v g'(v)|\ll1                     \tag{4}
$$
where differentiable. Inclusion-exclusion gives
$$
 E_D(a)=\sum_{d\mid a}\mu(d)g(a/(Dd)).                          \tag{5}
$$
For fixed $a,d$ the bound from (4) sums geometrically to $O(1)$ over all $h$ with $D=2^h/T$. Summing over divisors costs $O(\tau(a))$, hence $O(m)$ on average.

## 3. Sampling on the logarithmic scale

Put $J(v)=g(e^v)$ and
$$
 K_a(v)=\sum_{d\mid a}\mu(d)J(v-\ln d).
$$
By (5), $E_{2^h/T}(a)=K_a(\ln(aT)-h\ln2)$. Use the Fourier transform $\widehat J(\xi)=\int_{\mathbb R} J(v)e^{-i\xi v}\,dv$, so
$$
 \widehat K_a(\xi)=\widehat J(\xi)
                    \prod_{p\mid a}(1-p^{-i\xi}).               \tag{6}
$$

For every $0<s<1$,
$$
          \int_{\mathbb R}(1+|\xi|)^{2s}|\widehat J(\xi)|^2\,d\xi
                 <\infty .                                     \tag{7}
$$
Indeed $J$ is Lipschitz by (4), and $|J(v)|\ll e^{-|v|}$. For $0<u<1/2$ split at $|v|=\ln(1/u)$ to obtain
$$
  \int_{\mathbb R}|J(v+u)-J(v)|^2\,dv\ll u^2(1+\ln(1/u)).
$$
Integrate against $du/u^{1+2s}$ and apply Plancherel. For $|\xi|\ge4$ the inner integral of $|e^{i\xi u}-1|^2$ against this measure is $\gg_s|\xi|^{2s}$ by restricting to $1\le|\xi|u\le2$. This proves (7).

Write $b=\ln2$. For any real $v$ the sampling estimate
$$
 \sum_{h\in\mathbb Z}|K_a(v-hb)|^2
    \ll\int_{\mathbb R}(1+|\xi|)^{4/3}|\widehat K_a(\xi)|^2\,d\xi \tag{8}
$$
follows by periodizing $e^{iv\xi}\widehat K_a(\xi)$ with period $2\pi/b$. Its Fourier coefficients are $b K_a(v-hb)$ by inversion, justified by (6) and (7), which give absolute integrability. On one period bound the square of the periodized sum by Cauchy–Schwarz with weights $(1+|\xi|)^{4/3}$ on the translates. Their reciprocals sum to a bounded amount there. Parseval gives (8). Conversely,
$$
 \frac1b\int_1^2\sum_{h\in\mathbb Z}|E_{2^h/T}(a)|^2\,\frac{dT}{T}
       =\frac1b\int_{\mathbb R}|K_a(v)|^2\,dv
       =\frac{1}{2\pi b}\int_{\mathbb R}|\widehat K_a(\xi)|^2\,d\xi.
                                                                    \tag{9}
$$

## 4. The multiplicative mean

For fixed $\xi$ set
$$
 B_\xi(a)=y^{\omega(a)}\prod_{p\mid a}|1-p^{-i\xi}|^2 .
$$
We show
$$
 \frac1X\sum_{X\le a\le4X} B_\xi(a)
        \ll m^{2y-1}(1+\ln(2+|\xi|))^{C}                        \tag{10}
$$
for an absolute $C$. The left side is $\gg m^{2y-1}$ uniformly on any fixed compact interval of positive frequencies, with a constant depending on the interval.

For any nonnegative multiplicative $B$ with uniformly bounded values on prime powers,
$$
 \sum_{n\le x}B(n)\ll \frac{x}{1+\ln x}
                  \exp\left(\sum_{p\le x} B(p)/p\right).        \tag{11}
$$
In fact $\sum_{n\le x} B(n)\ln n\ll x\sum_{l\le x}B(l)/l$ by separating exact prime powers and using $\sum_{p^j\le u} j\ln p\ll u$. For $n>\sqrt x$ divide by $(\ln x)/2$, and for the rest use $\sqrt x\sum_{l\le x}B(l)/l$. The Euler product for the harmonic sum gives (11) for $x\ge2$.

Here $B_\xi(p)=2y(1-\cos(\xi\ln p))$. For $\sigma=1+1/\ln x$, $x\ge3$, the Euler product gives
$$
 \sum_{p\le x}\frac{\cos(\xi\ln p)}{p}
             =\ln|\zeta(\sigma+i\xi)|+O(1) .                    \tag{12}
$$
The higher prime powers have bounded total weight. Replacing $p^{-1}$ by $p^{-\sigma}$ up to $x$ costs $\ll(\ln x)^{-1}\sum_{p\le x}(\ln p)/p\ll1$ and the tail $\sum_{p>x}p^{-\sigma}$ is bounded by partial summation from the prime counting upper bound.

For completeness, $|\zeta(\sigma+i\xi)|^{-1}\ll L^8$ for $1<\sigma\le2$, $L=1+\ln(2+|\xi|)$. Near the pole this follows directly from the Laurent expansion. Fix a small $\eta>0$ and suppose $|\xi|\ge\eta$. Truncation at $N=\lceil(2+|\xi|)^2\rceil$ gives
$$
 |\zeta(\sigma+2i\xi)|\ll_\eta L,\qquad
 |\zeta'(\sigma+i\xi)|\ll_\eta L^2.
$$
Indeed the tail at $s$ is $N^{1-s}/(s-1)-s\int_N^\infty\{v\}v^{-s-1}\,dv$, which also permits differentiation. Positivity of $3+4\cos\theta+\cos(2\theta)$ in the logarithm of the Euler product gives
$$
 |\zeta(\sigma+i\xi)|\gg_\eta(\sigma-1)^{3/4}L^{-1/4}.
$$
For $\sigma-1\ge cL^{-10}$ this suffices. For smaller $\sigma-1$ apply this at $1+cL^{-10}$ and use the derivative bound, with cost $O_\eta(cL^{-8})$, less than half the lower bound for fixed sufficiently small $c>0$. The range $|\xi|<\eta$ outside the pole neighborhood is bounded by absolute convergence away from $\sigma=1$. This proves the stated estimate. Now (11), (12) and Mertens' prime reciprocal estimate give (10).

For the lower bound restrict $\xi$ to $[u_0,u_1]$ with $0<u_0<u_1$ fixed. Here $|\zeta(\sigma+i\xi)|\ll_{u_0,u_1}1$, so (12) gives
$$
 \prod_{p\le X^\delta}(1+B_\xi(p)/p)\gg_{\delta,u_0,u_1}m^{2y}
$$
for fixed small $\delta>0$. At least half this mass comes from squarefree products $d\le X^{1/4}$. In the normalized product measure the expectation of $\ln d$ is at most $4y\sum_{p\le X^\delta}(\ln p)/p\ll\delta\ln X$, so this follows by choosing $\delta<1/4$ sufficiently small. For each $d$ adjoin a prime $P$ between $X/d$ and $4X/d$. Uniformly for large $V$,
$$
           \sum_{V\le P\le4V} B_\xi(P)\gg_{u_0,u_1}V/\ln V .
$$
By the prime number theorem the normalized sum differs by $o(1)$ from $\int_1^4 2y(1-\cos(\theta+\xi\ln v))\,dv$ at $\theta=\xi\ln V$. Uniformity follows by partial summation with uniformly bounded derivatives on $[1,4]$. This integral has a positive minimum on the compact parameter set with $\theta$ taken modulo $2\pi$. Since $P\ge X^{3/4}$, the products $dP$ are distinct. Summing over $d$ proves the matching lower bound.

## 5. Summing the errors

Use (8), (6) and (10) to bound the left side of (1a) by
$$
 \ll m^{2y-1}\int_{\mathbb R}(1+|\xi|)^{4/3}
       (1+\ln(2+|\xi|))^C|\widehat J(\xi)|^2\,d\xi
       \ll m^{2y-1}.
$$
The last step uses (7) with $s=5/6$. Since $J$ is nonpositive and not identically zero, $\widehat J$ is bounded away from zero on some compact interval of positive frequencies near zero. Apply (9) and the lower bound in Section 4 on that interval to prove (1a).

The supremum in (1) may use $1\le T\le2$ by reindexing. The terms with $|h|>2m$ cost $O(\tau(a)/X)$ by summing (4) geometrically. For the other terms apply Cauchy–Schwarz first in $h$ and then in $a$. By (11) the mean of $y^{-\omega(a)}$ is $O(m^{1/y-1})$, so (1a) bounds the main contribution by
$$
             \ll \sqrt m\,m^{(2y-1)/2}m^{(1/y-1)/2}
              =m^{\sqrt2-1/2}=m^{1-\lambda}.
$$
This proves (1).

## 6. Application to the pair

The terms at $t+h,t+G+h$ with $1\le h\le H$ contribute integers to the phase for almost every $t$. We include a quantitative justification. For fixed $A$ let $v(p)=\min(A,v_2(p-1))$ at odd primes and $v(2)=0$. Then $v_2(\varphi(a))\ge\sum_{p\mid a}v(p)$. For fixed $u>0$ use (11) for $\exp(-u\sum_{p\mid a}v(p))$. Its mean for $X\le a\le4X$ is at most
$$
 m^{\alpha(u)-1+o(1)},\qquad
 \alpha(u)=\sum_{j=1}^{A-1}2^{-j}e^{-uj}+2^{1-A}e^{-uA},
$$
by the prime number theorem in the fixed reduced classes modulo $2^A$ and partial summation. Here $\alpha(0)=1$ and $-\alpha'(0)=2-2^{1-A}$. Choose $A$ large enough that $2^{1-A}<\epsilon/\ln2$ and then $u$ small enough that
$$
            \alpha(u)-1+u(2-\epsilon/\ln2)<0 .
$$
Markov's inequality bounds the fraction with $v_2(\varphi(a))<H$ by a fixed negative power of $m$. Each of the $2H$ translations is injective over the scan of $\asymp X$ starts, so the union still has density zero.

Drop the integer prefixes of $2^t(2^G-1)S$ and these first $H$ terms. The tail past $2m$ costs $O(X2^{-2m})$. Over the remaining terms (1) and injectivity at each slot bound the mean of the absolute replacement errors by $O(m^{1-\lambda}/T)=O(m^{-\epsilon})$. A second application of Markov's inequality proves (2).

Finally $w_D=\mu*F_D$ under Dirichlet convolution, with $F_D(v)=\Psi(v/D)$ supported on $v>D/2$. Write $\mathbf1$ for the constant function one, $\epsilon_0$ for the convolution identity and $M$ for $\mu$ restricted to arguments through $Y=\lceil\sqrt{8X/D}\rceil$. Then $(\epsilon_0-\mathbf1*M)^{*2}*w_D$ vanishes through $4X$ by support. Expanding gives
$$
 w_D=2M*F_D-M*M*\mathbf1*F_D
                   \qquad\text{through }4X .
$$
This proves (3). On each slot $Y=o(X)$, so only the unit and nontrivial proper divisors occur as Möbius arguments. Summing the cutoffs over $h>H$ through $2m$ preserves the same order as the first cutoff. The estimate (1) controls the error in (2) and leaves open the fractional part of the actual smoothed sum.

## 7. Signed errors on consecutive starts

There is further cancellation across starts. Use $D_h=2^h/T$ with fixed $1\le T\le m^2$. For an integer $u$ put
$$
 \mathcal E(u)=\sum_{\substack{h\in\mathbb Z\\u+h\ge1}} E_{D_h}(u+h),
 \qquad
 \mathcal E_{>H}(u)=\sum_{h>H} E_{D_h}(u+h)
$$
where $H$ is as in (2) and the second sum is used at positive $u$. Average over the scan of $t$ in Section 1. For any integers $-X\le l<r\le X$ and either $\nu=0$ or $\nu=G$,
$$
 \begin{aligned}
 \mathbb E_t\left|\sum_{j=l}^{r-1}\mathcal E(t+\nu+j)\right|
       &\ll m^{1-\lambda},\\
 \mathbb E_t\left|\sum_{j=l}^{r-1}\mathcal E_{>H}(t+\nu+j)\right|
       &\ll m^{1-\lambda}+(r-l)\ln m .
 \end{aligned}                                                 \tag{13}
$$
The same estimates hold for the difference between the two sides of the pair. They are uniform in the endpoints, with no maximum inside the average. The first bound is independent of the length. The second sum has an explicit boundary term, which can be subtracted to recover that independence.

**A primitive on the dyadic scales.** Put
$$
 j_0(v)=\frac{\{v\}(1-\{v\})}{v},\qquad
 P_D(a)=\sum_{d\mid a}\mu(d)j_0(a/(Dd)).
$$
Then $g(v)=j_0(2v)-j_0(v)$ by Section 2, so
$$
                 E_{D_h}(a)=P_{D_{h-1}}(a)-P_{D_h}(a).         \tag{14}
$$
We claim the following analogue of (1),
$$
 \frac1X\sum_{X\le a\le4X}\sup_{T>0}
                  \sum_{h\in\mathbb Z}|P_{2^h/T}(a)|
                   \ll m^{1-\lambda}.                         \tag{15}
$$

To prove it, write $j_0(e^v)=U(v)+V(v)$ with $V(v)=\min(1,e^{-v})$. The function $U$ is Lipschitz and $O(e^{-|v|})$, so Sections 3–5 give the upper bound in (1a) for its contribution. For $a>1$ the function
$$
                    V_a(v)=\sum_{d\mid a}\mu(d)V(v-\ln d)
$$
vanishes for $v\le0$ and decays exponentially at positive infinity for fixed $a$. Differentiating and taking Fourier transforms gives
$$
            \widehat V_a(\xi)=
              -\frac{\prod_{p\mid a}(1-p^{-i\xi})}
                     {i\xi(1+i\xi)}\qquad(\xi\ne0).
$$
Its singularity at zero is removable. Apply (8) to $V_a$, which is continuous and has an absolutely integrable transform. On $|\xi|\ge1$ the bound (10) suffices since $(1+|\xi|)^{4/3}/|\xi(1+i\xi)|^2$ decays like $|\xi|^{-8/3}$.

For $1/m\le|\xi|\le1$, the proof of (10) gives
$$
 \frac1X\sum_{X\le a\le4X} B_\xi(a)
              \ll m^{2y-1}|\xi|^{2y}.                          \tag{16}
$$
Here $B_\xi$ in (16) is the multiplicative weight of Section 4. Indeed (11) and (12) give the factor $|\zeta(1+1/\ln(4X)+i\xi)|^{-2y}$, which is $O(|\xi|^{2y})$ near the pole in this range. Away from the pole use (10). The integral against $|\xi|^{-2}$ is $O(m^{2y-1})$ since $2y>1$. For $|\xi|\le1/m$ use $\omega(a)\ge1$ and $|1-p^{-i\xi}|\le|\xi|\ln p$ to get
$$
 B_\xi(a)\le (m|\xi|)^2\prod_{p\mid a} y(\ln p/m)^2 .
$$
The product has mean $O(1/m)$ by (11), since $\sum_{p\le4X}(\ln p)^2/p\ll m^2$ and the local factors are uniformly bounded for $p\le4X$. The integral on this last range therefore costs $O(1)$.

Together these give the upper bound in (1a) for the primitive. For $1\le T\le2$, the tails $|h|>2m$ again cost $O(\tau(a)/X)$ in absolute sum. At negative $h$ use $j_0(v)\le1/v$, and for large positive $h$ use $P_{D_h}(a)=-\varphi(a)/D_h$ when $D_h>a>1$ by $\sum_{d\mid a}\mu(d)=0$. The same Cauchy–Schwarz argument as in Section 5 proves (15).

**Telescoping in the start.** Define
$$
 C(u)=\sum_{\substack{h\in\mathbb Z\\u+h\ge1}} P_{D_h}(u+h),
 \qquad C_{>H}(u)=\sum_{h>H}P_{D_h}(u+h)
$$
on the ranges used in (13). The tails $|h|>3m$ cost $o(1)$ uniformly. Indeed for $h<-3m$ the absolute value of a term is at most $D_h\sum_{e\mid u+h}1/e\ll m2^h$, and for $h>3m$ it is at most $(u+h)T2^{-h}$. For $|h|\le3m$ and either endpoint $i=l,r$, the arguments $t+\nu+i+h$ lie in $[X,4X]$ and are injective in $t$. By (15),
$$
 \mathbb E_t\big(|C(t+\nu+i)|+|C_{>H}(t+\nu+i)|\big)
                         \ll m^{1-\lambda}.
$$
Reindexing (14) gives exact identities
$$
 \begin{aligned}
 \mathcal E(u)&=C(u+1)-C(u),\\
 \mathcal E_{>H}(u)&=C_{>H}(u+1)-C_{>H}(u)+P_{D_H}(u+H+1).
 \end{aligned}
$$
The lower endpoint $u+h=1$ in the first sum is preserved by the change $(u,h)\mapsto(u+1,h-1)$. The last term of the second identity has mean absolute value $O(\ln m)$ at each translated start. In fact $j_0(v)\le\min(1,1/v)$, so counting complementary divisors bounds this mean by
$$
             \ll\sum_{e\le4X}\frac1e\min(1,D_H/e)
               \ll 1+\ln(1+D_H)\ll\ln m.
$$
Summing the identities over the interval of starts proves (13).
