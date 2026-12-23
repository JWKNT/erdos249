# Isolating one prescribed low-bit value

Let $m=\lfloor\log_2 n\rfloor$. On each dyadic block choose a nonnegative integer $r_m$ and a function $f_m$ from residues modulo $2^{r_m}$ to the integers. Form
$$
 D_f=\sum_{n\ge1}2^{-n} f_m(\varphi(n)\bmod 2^{r_m}).
$$
Only even residues occur for $n\ge3$, with residue zero the only possibility if $r_m\le1$. We study two different size ranges. All conclusions concern unmodified binary weights.

## 1. Results

**Bounded observations.** Suppose $|f_m|\le C$ for a fixed constant and $r_m=o(m)$. Then $D_f$ is rational if and only if there is a single integer $a$ such that, for all large $m$, $f_m$ is identically $a$ on the even residues. This part needs only the classical existence of primes in progressions at a sufficiently large power of the modulus, in a dyadic interval.

For example, take any collection of bit positions $j_i(m)\ge1$, each $o(m)$, pairwise eventually distinct. Then $1$ and the series obtained by reading each single bit with weight one are linearly independent over $\mathbb Q$. In any nontrivial finite integer combination, the resulting function is nonconstant on even residues for all large blocks, as is seen by setting any one participating bit and no others. The [single-bit argument](single-bit.md) also treats individual positions outside this range.

**Observations of growing size.** Put $b=13/30$. Suppose $|f_m|\le C 2^{r_m}$ and $f_m$ is nonconstant on even residues for infinitely many $m$. Then $D_f$ is irrational if either of the following conditions holds.

1. $\limsup r_m/\sqrt m<b$.
2. $\limsup r_m/\sqrt m<\sqrt 2 b$, and for large $m$ and $0\le j\le r_m$, whenever $2^j\mid x$ we have
   $$
   f_m(x)\equiv f_m(0)\pmod{2^j}.
   \tag{1}
   $$

These constants use the prime-distribution input of [the prime-center proposition](prime-center.md). For (1), and also below, we evaluate the functions on integers via reduction to their domains.

In particular take the series
$$
 F(k)=\sum_{n\ge1}2^{-n}\big(\varphi(n)\bmod 2^{k_m}\big)
$$
with least nonnegative residues. For any family of cutoffs $k_m\ge2$ eventually, pairwise eventually distinct, with each $\limsup k_m/\sqrt m<13/(15\sqrt 2)$, the series are linearly independent together with $1$. Indeed in any finite combination use the largest cutoff $r_m$ among nonzero coefficients. The inputs $0$ and $2^{r_m-1}$ give different outputs and (1) holds. For example for every $0<c<13/(15\sqrt2)$ this includes **all consecutive offsets**
$$
 k_m=\lfloor c\sqrt m\rfloor+j,\qquad j=0,1,2,\ldots .
$$
The [bounded-error sieve](rough-endpoint.md) reaches larger $c$ when the offsets are sufficiently separated.

The functions may also be masks retaining an arbitrary subset of the lowest $r_m$ bits with their original weights. Such a mask satisfies (1). The series is irrational in the second range whenever any bits other than the units bit are kept on infinitely many blocks.

## 2. The isolation step

Fix a block where $f_m$ is nonconstant on even residues, write $r=r_m$ and $X=2^m$, and subtract the integer $f_m(0)$ to obtain $g$. Put
$$
 M=\max_{\text{even residues }a}|g(a)|\ge1
$$
and choose an even residue $a$ attaining this maximum. We want a prime $P\in(5X/4,7X/4]$ satisfying $P\equiv1+a\bmod 2^r$. Then $g(\varphi(P))=g(a)$.

Choose an integer $B\to\infty$ with $B=o(m)$ and $M2^{-B}\to0$. Write $N=P-B$. Require the following divisibilities:
$$
 \begin{aligned}
 2^r&\mid\varphi(P+h) &&(h=1,2,3),\\
 2^{e_j}&\mid\varphi(N+j) &&(1\le j<B).
 \end{aligned}
 \tag{2}
$$
Use $e_j=r$ except in the second growing-size case, where we take $e_j=\min(j,r)$. Then $2^j\mid g(\varphi(N+j))$ in both cases, since $e_j=r$ gives a zero and otherwise (1) applies.

In $2^N D_f\bmod1$ the terms up through $N$ disappear. We may subtract $f_m(0)$ throughout the remaining tail, since $\sum_{j\ge1}2^{-j}=1$. The terms before $P$ are integral by (2). The next three after $P$ vanish. Consequently
$$
 2^N D_f\equiv 2^{-B}\big(g(a)+E\big)\pmod1,\qquad
 |E|\le M/8+o(1).
 \tag{3}
$$
Indeed the later terms in the same block cost at most $M\sum_{h>3}2^{-h}=M/8$ before scaling. Beyond the block the coefficients are $O(n+1)$ under either size hypothesis, and $2X-P\ge X/4$. The contribution there is $o(1)$. Thus the right side is nonzero, has magnitude tending to zero, and cannot lie on any fixed rational grid.

## 3. Obtaining the prime

In the bounded case set $B=\lfloor\sqrt{m/(r+1)}\rfloor$. At each nonzero offset $h$ in (2) choose a distinct odd prime $p_h>B+3$ with $2^r\mid p_h-1$ and $\log p_h=O(r+\log(B+3))$. Use the distinct odd classes
$$
 1+i2^{r+\lceil\log_2(B+4)\rceil}
 \pmod{2^{r+2\lceil\log_2(B+4)\rceil}},\qquad 1\le i\le B+2 .
$$
They are reduced and any positive prime representative exceeds $B+3$. The requisite dyadic interval result is the [large-modulus consequence of Thorner and Zaman, Theorem 1.1, pages 3–4](https://arxiv.org/pdf/2108.10878v2#page=3). In detail, for a sufficiently large absolute exponent $C_0$ every reduced class modulo $q$ contains a prime in $(Y,2Y]$ once $Y\ge q^{C_0}$, by the positive lower bound there with $x=2Y,h=Y$. The same statement holds on $(5X/4,7X/4]$ when $X\ge q^{C_0}$, taking $x=7X/4,h=X/2$.

Now prescribe $P\equiv-h\bmod p_h$ for the indicated offsets and $P\equiv1+a\bmod 2^r$. These form a unit class modulo the product, whose logarithm is $O(B(r+\log(B+3)))=o(m)$. The same interval result gives the desired prime $P$, proving (3) along every sequence of nonconstant blocks.

If instead $f_m$ is eventually constant on even residues with respective values $c_m$ bounded by $C$, the tail starting at $2^m$ after scaling by $2^{2^m-1}$ differs from $c_m$ by at most $2C\,2^{-2^m}$. Under rationality the difference is on a fixed grid, hence zero for every large $m$. Splitting off the first dyadic block shows $c_m=c_{m+1}$ for every such $m$. Conversely a constant tail yields a rational value.

In the growing cases take $B=r+\lceil\log_2 m\rceil$. The total divisibility exponent requested in (2) is at most
$$
 \begin{cases}
 r^2+O(\sqrt m\log m)&\text{in the first range},\\
 r^2/2+O(\sqrt m\log m)&\text{in the second range}.
 \end{cases}
$$
In the second line use $\sum_{j<B}\min(j,r)$ plus $3r$. The strict bounds on the limsups give an upper bound $(13/30-\delta)^2 m$ for some fixed $\delta>0$. Thus [the prime-center proposition](prime-center.md) with $K=\lceil\sqrt m\rceil$ gives a prime as required, since all shifts and exponents are $O(\sqrt m)$ and the shifts are nonzero. This completes the proof.

Prescribing the prime does not make the unreduced neighbors small. In the full series the terms beyond the prime may be of order $X$, so (3) does not extend to it.
