# The leading exponent for moderate deviations of alternating sums

There is a sharp version of the [Gaussian-order lower bound](paired-alternating-large.md) away from the endpoints of the deviation range. It gives a lower bound for the **actual integer labels** about every center on the circle. The leading exponent agrees with the one required at zero by rationality. No independence between the unknown series phase and the omitted tails is needed.

## 1. Statement

Use the consecutive exponent interval $I$, $A=A_M$ and $E=E_M$ from [the alternating test](paired-alternating.md#1-statement), with weights $(-1)^r$, the original strict pair and either reference. Put
$$
 B=\ln m,\qquad \sigma=(mB)^{-1/2},\qquad J=m/B,\qquad
 \lambda\longrightarrow\infty,\qquad \lambda=o(\sqrt J).
$$
Average uniformly over $t\in I$. With the [variance $v(t)$](paired-resonance.md#1-statement), define
$$
        \mathcal R(\lambda)=-\ln\mathbb E_t\exp(-\lambda^2/(2v(t))).
$$
We have $\mathcal R(\lambda)\asymp\lambda^2$ since $v$ is bounded above and exceeds an absolute positive constant on a positive fraction of $I$.

For every allowed gap, for all but a fraction $o(1)$ of the allowed pairs of $p_*$ and even $M\in[N,2N]$, uniformly in the center $y$ modulo one,
$$
 \boxed{\displaystyle
   \ln\Pr(\|A(t)-y\|\ge\lambda\sigma)
                   \ge -\mathcal R(\lambda)-o(\lambda^2).}       \tag{1}
$$
For the omitted sum, with either sign, we have unconditionally
$$
   \ln\Pr(\pm E(t)\ge\lambda\sigma)
                   =-\mathcal R(\lambda)+o(\lambda^2).          \tag{2}
$$
Under rationality (1) is sharp up to $o(\lambda^2)$ at $y=0$, by (2) and $A=E$ eventually. We use just the exceptional parameter set allowed in [the variance estimate (7)](paired-resonance.md#3-averaging-the-length-and-auxiliary-prime).

## 2. Accuracy of the prime approximation at small probabilities

Write $W_p(t)$ for the prime contributions in [the resonance calculation](paired-resonance.md#2-reduction-to-sums-over-primes) and $T=mB^4$. We claim for any fixed $\epsilon>0$ and $D>0$,
$$
 \Pr\left(\left|E-\sum_{P<p\le T}W_p\right|>\epsilon\lambda\sigma\right)
                       \ll_{\epsilon,D} e^{-D\lambda^2}.          \tag{3}
$$
Use the [band estimates](paired-alternating-deviations.md) with their notation $s,k_s,Y_s,Z_s$ and signed counts $W_d(u)$ there. The latter are counts before Fourier expansion and are distinct from the prime contributions $W_p(t)$ here. Truncation at $X^{1/32}$ costs an exceptional probability bounded by a negative power of $X$ at tolerance $\sigma$. The deterministic prefactor changes in the band and resonance proofs cost $o(\sigma)$ in total. It suffices to bound the remainder in each shifted divisor sum after deleting the primes through $T$.

Choose a sufficiently large fixed $S_0>32$. Above band $S_0$ the $Z_s$ bounds at threshold $\sigma/(s+1)^2$ cost a negative power of $X$. For $Y_s$ at slot $h$ use threshold
$$
               \epsilon' h\lambda\sigma/(s+1)^2,
$$
with $\epsilon'>0$ small in terms of $\epsilon$, and even $k=\min(k_s,2\lceil h^2\lambda^2\rceil)$. The [moment estimate (4)](paired-alternating-deviations.md#2-the-part-containing-many-small-primes) and period comparison give an exceptional probability
$$
          \ll e^{-c\min(sh^2\lambda^2,J)}+X^{-1/2}
$$
for an absolute $c>0$, once $S_0$ is large enough in terms of $\epsilon'$. Indeed $(s+1)^2e^{-2s}/\epsilon'$ is then less than a sufficiently small multiple of $e^{-s}$. Increase $S_0$ until $c S_0>2D$. The sum over $s>S_0$ and $1\le h\le m$ satisfies (3) by geometric summation and $m^2 e^{-cJ}=o(e^{-D\lambda^2})$.

For $s\le S_0$ treat the full remaining sum on each band in the complete model. Reveal the residues at primes $P<p\le T$ first. The sensitivity of the conditional mean to a single such residue is at most
$$
 \frac2p\left(
    \prod_{P<q\le T}(1+1/q)\prod_{q>T}(1+1/q^2)-1\right)
               \ll \frac{\ln B}{Bp}.
$$
Indeed the term $d=p$ was deleted, every other factor $q>T$ of $d$ gains $1/q$ by averaging, and $|W_d|\le1$ also for reduced divisors. The products are over primes. For the second group $p>T$ use the direct sensitivity $O_{S_0}(1/p)$ by the bounded band size on the logarithmic scale. As $\sum_{p>T}p^{-2}\ll\sigma^2 B^{-4}$, the sum of squared sensitivities is $o_{S_0}(\sigma^2)$. The complete mean is zero, so the bounded differences proof gives moments of order $k$ bounded by $(o_{S_0}(1)\sigma\sqrt k)^k$. Use the same $k$ and threshold as above. Now $k\gg_{S_0}\min(h^2\lambda^2,J)$, and the loss from the threshold and the constant in the moment bound is overcome by the factor tending to zero. The exceptional probabilities are
$$
       O_{\epsilon,D}\big(e^{-2D\min(h^2\lambda^2,J)}+X^{-1/2}\big)
$$
by the same period comparison. Sum over $h,s$ and use $\sum_{h\ge1}h2^{-h}=2$ to obtain (3).

## 3. The prime sum on a fixed class

Partition $I$ as in [the moment argument](paired-resonance.md#4-passing-to-the-distribution), into intervals of lengths comparable to $X/m^3$ and classes modulo $\Pi$ within each. Freeze the coefficients $c_{\delta h}$ at a representative of each piece. In the sum divided by $\sigma$ this costs $o(1)$ uniformly by signed counting. Write $Y$ for either sign of that frozen normalized sum and $Y^*$ for its independent version, with the residues at $P<p\le T$ sampled independently and uniformly. Let $w=\operatorname{Var}(Y^*)$. Then $w=v(t)+o(1)$ uniformly on the piece, by the variance estimate.

For fixed $a>0$ we will show, uniformly on pieces with $w\ge a$,
$$
             \ln\Pr(Y\ge\lambda)=-\lambda^2/(2w)+o_a(\lambda^2).   \tag{4}
$$
For $w<a$ we use only the upper bound with $w$ replaced by $a$. We need this distinction because the variance may approach zero on individual pieces.

The first $K+2$ moments of $Y$ agree with those of $Y^*$ up to $O(X^{-1/2})$ for any $K=O_a(\lambda^2)$. Indeed $K=o(m/B)$, so the product of the moduli in each monomial is at most $T^{K+2}=X^{o(1)}$. The sum of coefficient bounds through this degree is $X^{o(1)}$ as well, since each prime term is $O(1/(p\sigma))$, and each piece has $X^{1-.1/\ln2+o(1)}$ members. Apply the Chinese remainder theorem as for fixed moments.

Write $\psi(z)=\ln\mathbb E e^{zY^*}$. For $|z|=O_a(\lambda)$,
$$
        \psi''(z)=w(1+o_a(1)),\quad
        \psi'(z)=wz(1+o_a(1)),\quad
        \psi(z)=wz^2(1+o_a(1))/2 .
$$
Indeed each independent summand has mean zero and magnitude $O(1/\sqrt J)$. Tilting by its exponential changes the probability density by a factor $1+o_a(1)$ uniformly. Its variance changes by the same relative order by the formula using two independent copies. Summing the tilted variances and integrating proves the estimates.

For $\theta>0$ of order $\lambda$ with constants depending on $a$, take $K$ even, a sufficiently large constant times $\lambda^2$ rounded up, and set
$$
                   P_K(x)=\sum_{j=0}^K(\theta x)^j/j!.
$$
This polynomial is positive on the real line by the Taylor remainder sign at negative arguments. For $l=0,1,2$,
$$
       \mathbb E Y^l P_K(Y)=\mathbb E (Y^*)^l e^{\theta Y^*}+o(1).
$$
The moment errors cost $O(e^\theta X^{-1/2})$. The omitted series is bounded in absolute expectation by
$2^{-K}\mathbb E |Y^*|^l e^{2\theta|Y^*|}\ll2^{-K}(e^{\psi(3\theta)}+e^{\psi(-3\theta)})=o(1)$
for large enough fixed multiplier in $K$. Also $P_K(\lambda)=(1+o(1))e^{\theta\lambda}$ by the same tail bound.

For the upper bound take $\theta=\lambda/\max(w,a)$ and use Markov's inequality and monotonicity of $P_K$ on the positive axis. For the lower bound assume $w\ge a$, fix $0<\delta<1/4$ and use $\theta=(1+\delta)\lambda/w$. Under the probability measure on the actual piece with density $P_K(Y)/\mathbb E P_K(Y)$, the mean is $(1+\delta+o_a(1))\lambda$ and variance is $O(1)$ by the last three moment estimates and $\psi''(\theta)=O(1)$. The interval $[\lambda,(1+2\delta)\lambda]$ thus has tilted mass $1-o(1)$. There $P_K(Y)\le e^{\theta(1+2\delta)\lambda}$. Returning to the original measure gives log probability at least $\psi(\theta)-\theta(1+2\delta)\lambda+o(1)$. Sending $\delta$ to zero gives (4).

## 4. Averaging and the integer labels

There is an absolute $a_0>0$ with $v(t)\ge a_0$ on at least a fixed positive fraction of $I$. Take $a<a_0/10$ in Section 3. The pieces with $w<a$ are negligible both in the upper probability bound and in the defining average for $\mathcal R$. Indeed their exponents are at least $\lambda^2/(2(a+o(1)))$, whereas the latter average is at least a constant times $\exp(-\lambda^2/(2a_0))$. On the other pieces replacing $w$ by $v(t)$ costs $o(\lambda^2)$ in the logarithm. Summing (4) over the pieces therefore gives (2) for the frozen approximation. For $z$ close to one we have
$$
         \mathcal R(z\lambda)=\mathcal R(\lambda)
                                   +O(|z-1|\lambda^2).
$$
Indeed $r\mapsto-\ln\mathbb E\exp(-r/(2v))$ is increasing and concave by Hölder's inequality and vanishes at zero. This permits using $(1\pm 2\epsilon)\lambda$ in the estimates to cover both freezing and (3). Take $D$ sufficiently large in (3) and then let $\epsilon$ tend to zero. This proves (2).

To prove (1), use the [doubling congruence](paired-alternating-transfer.md#1-doubling-and-the-cross-term). For fixed $d\ge1$, if both $A(t)$ and $A(t+d)$ are within $\lambda\sigma$ of $y$ on the circle, then
$$
  \operatorname{dist}\big(E(t)-2^{-d}E(t+d)-(1-2^{-d})y,\,
                     2^{-d}\mathbb Z\big)\le(1+2^{-d})\lambda\sigma.       \tag{5}
$$
Choose a fixed large $C$ so that the probability of $|E|>C\lambda\sigma$ is negligible compared with $\exp(-\mathcal R(2\lambda))$, using [the Gaussian upper bound](paired-alternating-deviations.md). For fixed small $\epsilon>0$, choose $d$ with $(C+1)2^{-d}<\epsilon$. Take $E(t)$ of sign opposite to the representative of $(1-2^{-d})y$ nearest zero modulo $2^{-d}$, allowing either sign at zero. Require
$$
          (1+2\epsilon)\lambda\sigma\le |E(t)|\le C\lambda\sigma,
             \qquad |E(t+d)|\le C\lambda\sigma .
$$
Then (5) fails. Indeed the signed displacement $E(t)-2^{-d}E(t+d)$ exceeds the tolerance in magnitude and tends uniformly to zero, so no other translate of the target can be close. By (2) these times have log probability at least $-\mathcal R((1+2\epsilon)\lambda)-o(\lambda^2)$, since the two upper cutoffs and the last $d$ times cost negligible probability. Count at least one of $t,t+d$ per such time, losing a factor at most two. Letting $\epsilon$ decrease proves (1).

## 5. A constant for controlled gaps

For [gaps with controlled prime factors](paired-gap-primes.md) from the grouping with $G=o(X)$, define
$$
        C_2=\lim_{z\to\infty}\max_{a\in\mathbb Z}
                    \sum_{h\ge1}4^{-h}F_z(a+h)^2,
      \qquad v_* =20 C_2\,(\max I/2^m)^2 .
$$
The maximum is over a finite period and decreases with $z$. Its limit is positive by the mean of the first term. Then
$$
                      \mathcal R(\lambda)
                         =\lambda^2/(2v_*)+o(\lambda^2).
$$
Indeed the [simplification of the variance](paired-resonance.md#5-size-of-the-variance-and-a-constant-for-controlled-gaps) gives $v(t)\le v_*+o(1)$. For each fixed $\eta>0$, a positive fraction depending on $\eta$ have $v(t)\ge v_*-\eta$. To see this, retain a sufficiently large fixed number of slots, take $t$ in a sufficiently short fixed final fraction of $I$, and choose $t+m$ in a maximizing residue class for fixed large $z$. Since $Q_X\mid g$, every prime through $z$ divides $G$ eventually, giving the same record on both sides. Conditional on this class the mean loss per retained factor from primes $z<p\le P$ is $O(1/z)+o(1)$ by counting divisibility with probability $1/p+O_{\eta,z}(1/X)$ and using $1-(1-1/p)^2\le 2/p$. Markov's inequality proves the positive fraction assertion. Bounding the exponential average above and below and then letting $\eta$ tend to zero gives the formula.

Thus even the leading constant of the guaranteed deviations is compatible with rationality. No estimate above proves that larger deviations occur more frequently than that prediction permits.

### Integer check of the constant

Run `python3 -B experiments/paired_boundary.py` for the [integer computation](experiments/paired_boundary.py). It gives
$$
             0.2742578644923234319264\le C_2
                         \le 0.2742578644923234319265.
$$
At width $k=40$ maximize $\sum_{h=1}^k4^{-h}F_k(a+h)^2$ by choosing a residue at each prime through $k$, allowing every class even at two and three. The common denominator is $(2^k\prod_{p\le k}p)^2$. Further prime factors only decrease the sum, so the search prunes a branch whenever its current integer sum is at most the best completed one. The maximum for these $k$ terms is a lower bound on $C_2$ since each further prime can be assigned residue zero for $a$, avoiding all first $k$ slots. Adding $4^{-k}/3$ bounds the entire remaining tail from above.
