# Larger divisibility blocks from Harman's lower bound

Put $\theta=0.4736$ and $b=13/30$. For the auxiliary primes in the CRT arguments, a lower bound up to a given point suffices. This changes the constants as follows. All cutoff bounds on the right are strict.

| Application | Upper bound on the coefficient of $\sqrt{\log_2 n}$ |
|---|---:|
| [Individual bottom truncations](truncations.md), [bottom part in the two-edge theorem](edge-bits.md) | $\sqrt{2\theta}=0.97324\ldots$ |
| [Distinct positive asymptotic rates](crt-density.md), [sufficiently separated offsets](rough-endpoint.md) | $\sqrt{2\theta\cdot55/82}=0.79706\ldots$ |
| [Arbitrary eventually distinct dyadic cutoffs](isolated-residues.md) | $\sqrt{2\theta b}=0.64066\ldots$ |
| All offsets $\lfloor c\sqrt{\lfloor\log_2 n\rfloor}\rfloor+j$ at a fixed $c>0$ | $\sqrt2\,\theta=0.66977\ldots$ |

In the first three rows the remaining hypotheses in the linked results are unchanged. The third row and the precision tradeoff in Section 2 below use the [Chen–Gupta–Li preprint](https://arxiv.org/pdf/2507.08296v2#page=4) for a prime in a specified interval. The other rows use Harman for the primes. The last row uses Harman’s bound twice.

## 1. The prime input, including powers of two

We use [Harman, *Watt's mean value theorem and Carmichael numbers*, Theorem 1.2, in the form of Fan–Pollack, Proposition 3.1](https://arxiv.org/pdf/2510.14167#page=7). There is an absolute $\xi>0$ such that, for large $D<Y^\theta$ with $P^+(D)<D^\xi$, the following condition suffices for

$$
 \pi(Y;D,a)\gg Y/(\varphi(D)\log Y)\qquad ((a,D)=1). \tag{1}
$$

For every primitive character of conductor dividing $D$ we need no zero in

$$
 \Re z>1-(\log D)^{-3/4},\qquad |\Im z|\le\exp((\log D)^{3/4}). \tag{2}
$$

Here we fixed their height parameter at 1. We only apply (1) with $D$ tending to infinity.

For any large real $V$, all characters of conductor a power of two $f\le V$ are zero-free in (2) with $V$ in place of $D$. Put $U=(\log V)^{3/4}$. As in [the proof for high and low words](prime-bits.md#1-an-estimate-for-characters-of-conductor-a-power-of-two), split at $\log f=c_0 U$ for a sufficiently small absolute $c_0>0$. For the smaller conductors use the common modulus $2^{\lceil c_0 U/\log 2\rceil}$. [Thorner–Zaman (2.4) and the criterion preceding (3.2)](https://arxiv.org/html/2108.10878v2) give width at least

$$
 c/(c_0 U+O(1)+O(U^{2/3}(\log U)^{1/3}))>1/U
$$

with absolute $c>0$ on choosing $c_0<c/2$. For the larger conductors use [Banks–Shparlinski, Theorem 3.2](https://arxiv.org/pdf/1605.07553v2#page=6) on the primitive characters with $C=2/c_0$. We have $\exp(U)\le f^C$, and the resulting width is

$$
 \gg_{c_0}(\log V)^{-2/3}(\log\log V)^{-1/3}>1/U
$$

for sufficiently large $V$. More precisely the lower bound divided by $1/U$ tends to infinity. Hypothesis (2.1) there holds for large powers of two, and there is no primitive real character of conductor $2^j>8$ by the square argument in the linked proof. In particular (1) applies to $D$ a large power of two, with no odd-prime restriction.

For fixed $\alpha>1/\theta$, take $D$ a large power of two and $Y\ge D^\alpha$. The lower bound (1) holds with the primes restricted to

$$
 Y/(\log Y)^2<p\le Y . \tag{3}
$$

Indeed there are at most $Y/(D(\log Y)^2)+1$ integers in the class below this interval, negligible compared with (1). This argument also applies to general $D<Y^\theta$ satisfying Harman's hypotheses.

## 2. Replacing the auxiliary pools

In [Section 1 of the CRT count](crt-density.md#1-many-choices-of-the-crt-primes) choose $\alpha>1/\theta$ and use (3) with $D=q_j$, $Y=q_j^\alpha$ in the same prescribed residue classes. The pool size is still $\gg_\alpha q_j^{\alpha-1}/\log q_j$, each prime still exceeds $2K^A+2$, and $\log_2 p_j=\alpha\log_2 q_j+O(\log K)$. Thus (5)–(7) there hold unchanged with the new $\alpha$, including the $O(K\log K)$ error in the logarithm of the product. The product is odd and squarefree with largest prime factor $2^{O(K)}$. The reciprocal sum of its prime factors is $o(1)$. The same estimates apply to the distinguished class of [the bounded-error proof](rough-endpoint.md#3-inserting-the-distinguished-shift).

Consequently its two conditions on $\gamma$ are now $\gamma>1/(2\theta)$ for the basic count and $\gamma>(82/55)/(2\theta)$ for the simultaneous valuation estimates. Indeed these are exactly what is needed to choose $\alpha>1/\theta$ with $\alpha/2<\gamma$ and, in the second case, $2\gamma/\alpha>82/55$. The rest of both proofs uses only these estimates. The first two rows follow on taking reciprocal square roots. The [high-word theorem for forced blocks](conditional-bits.md) uses just $\gamma>1/(2\theta)$. In the [two-edge proof](edge-bits.md#2-the-scale-and-the-low-positions) the auxiliary primes also still exceed $2^{8d}$, since $q_j\ge2^{4d}$ and $\alpha>2$.

In the [prime-center argument with prescribed words](prime-bits.md), the new hypothesis replacing (1) there is

$$
 r+s+E/\theta\le (b-\delta)m. \tag{4}
$$

Indeed choose $\alpha>1/\theta$ close enough that $r+s+\alpha E\le(b-3\delta/4)m$. The change to (3) still leaves $\gg K^2$ choices at every shift and an $O(K\log K)$ error in the logarithm of the modulus. The deletion and counting arguments apply as written, including the upper sieve for high words. For a center in $(5X/4,7X/4]$ one may use the subinterval $(5X/4,3X/2]$ with $s=2$. The [isolation proof](isolated-residues.md#3-obtaining-the-prime) has total cost $E\le r^2+O(\sqrt m\log m)$, or $E\le r^2/2+O(\sqrt m\log m)$ in the congruence-preserving case. Thus its bounds become $\sqrt{\theta b}$ and $\sqrt{2\theta b}$ respectively, giving the third row.

## 3. A second use of Harman for a center in a wider interval

Take the same shifts, exponents and parameters as in [the prescribed-words theorem](prime-bits.md), with $X=2^m$, $K=\lfloor\sqrt m\rfloor$. Suppose for fixed $0<\delta<\theta$ that

$$
 r+E/\theta\le(\theta-\delta)m. \tag{5}
$$

Then for arbitrary even $a$ there are at least

$$
 X\,2^{-r-E-O(K\log K)}
$$

primes $X/(\log X)^2<P\le X$ satisfying $P\equiv1+a\bmod 2^r$ and $2^{e_h}\mid\varphi(P+h)$ for all the prescribed shifts. In this result we do not specify the upper word.

Choose $\alpha>1/\theta$ so that $r+\alpha E\le(\theta-3\delta/4)m$. Take the $q_h=2^{d+e_h+1}$ of [Section 2 of the previous proof](prime-bits.md#2-constructing-the-progressions). Set

$$
 r'=\max(r,\lceil\delta m/8\rceil),\qquad c_*=\delta/8 .
$$

Temporarily prescribe the central residue modulo $2^{r'}$ by taking any odd lift of $1+a$. We make the auxiliary primes large enough to delete a longer list of bad odd factors. For each shift use (3) in the same class modulo $q_h$ with

$$
 Y_h=q_h^\alpha \exp(B\sqrt K)
$$

for a large fixed $B$ to be chosen. This gives $\gg Y_h/(q_h\log Y_h)$ primes. For each selection the new modulus $R=2^{r'}\prod_h p_h$ has

$$
 c_*m\le\log_2 R\le r'+\alpha E+O_B(K^{3/2}+K\log K)
 \le(\theta-\delta/2)m,\qquad \log P^+(R)=O_B(K)
$$

for large $m$. In particular $P^+(R)<R^\xi$.

Put $\Delta=(c_*\log X)^{-3/4}$. The [log-free density bound, Lemma 8.1](https://archive.mpim-bonn.mpg.de/id/eprint/4591/1/mpim-preprint_2021-33.pdf#page=25) with $Q=T=3X$ gives at most

$$
 \ll ((3X)^3)^{(12/5+1/10)\Delta}\le\exp(C_\delta\sqrt K)
$$

primitive characters of conductor at most $3X$ with a zero in $\Re z\ge1-\Delta$, $|\Im z|\le3X$. Delete one odd conductor factor from every pool for each such character with an odd conductor factor. Choose $B>C_\delta+2$, so even after the deletions and choosing distinct primes successively we retain the claimed pool lower bounds up to constants. No conductor with an odd prime factor dividing the resulting modulus can violate (2) for $D=R$, since $\Delta\ge(\log R)^{-3/4}$ and $\exp((\log R)^{3/4})\le3X$. Conductors that are powers of two are covered by Section 1 with $V=R$. Thus (1) and (3) apply directly at $D=R$, $Y=X$.

Summing over the $2^{r'-\max(1,r)}$ disjoint odd lifts and the prime choices gives at least

$$
 \frac{cX}{2^{\max(1,r)}\log X}\prod_h\frac{c'}{q_h\log Y_h}
 \ge X\,2^{-r-E-O(K\log K)}
$$

incidences. The padding $\exp(B\sqrt K)$ cancels because the count in a pool is proportional to $Y_h$ up to the displayed factors. As before the multiplicity is at most $(\log_2(3X))^{CK}$. This proves the assertion.

## 4. Consecutive offsets

For each fixed $0<c<\sqrt2\,\theta$, the series with all cutoffs
$\lfloor c\sqrt{\lfloor\log_2 n\rfloor}\rfloor+j$ for integers $j\ge0$ are linearly independent together with 1. To see why the wider interval is enough, consider any nonzero finite integer combination of these truncations. Choose arbitrarily large integers $m$ such that the base cutoff $\lfloor c\sqrt l\rfloor$ is constant for all integers $|l-m|\le10\log_2 m$. Such $m$ occur by taking the midpoint of successive thresholds $(t/c)^2,((t+1)/c)^2$. The resulting function $f$ of the low bits is therefore the same throughout this range. It is nonconstant on even residues, since its values at $0$ and $2^{r-1}$ differ for the largest surviving cutoff $r$.

Use [the isolation step](isolated-residues.md#2-the-isolation-step) at this common function, with $B_0=r+\lceil\log_2 m\rceil$. The three positive shifts have exponent $r$, and the negative shifts $-B_0+j$ for $1\le j<B_0$ have exponent $\min(j,r)$. Thus $r=c\sqrt m+O(1)$ and $E\le r^2/2+O(\sqrt m\log m)$, so (5) holds with fixed slack. Choose the residue maximizing $|f(a)-f(0)|$ over the even residues and apply Section 3. All positions from $P-B_0$ to $2X$ are still in the same range of constant base cutoff for large $m$, since $P>X/(\log X)^2$. The remaining terms beyond $2X$ have coefficients $O(n+1)$ and contribute $o(1)$ even after multiplying by $2^P$. The isolation step gives the same nonzero distance tending to zero from the integers after multiplying the combination by $2^{P-B_0}$. This is impossible for a rational number.

The argument also works for any fixed finite family with distinct positive rates and fixed offsets at each rate, all below $\sqrt2\,\theta$. Among $m$ in $[M,2M]$, each rate excludes only $O(\sqrt M\log M)$ possible centers near changes of the base cutoff. Distinct rates separate eventually, so there is still a largest surviving cutoff, and the rest of the proof is unchanged.
