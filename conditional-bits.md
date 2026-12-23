# A forced integral block and the next tail have independent high binary digits

The same positions where a long block of totient terms has no fractional contribution still have variation in **both** the block and the remaining tail. This note combines the [finite Fourier bounds](carry-density.md) with the [count of congruence classes](crt-density.md). It concerns the original untruncated totient series.

## 1. Statement

Fix $\gamma>15/13$, set $X=2^{\gamma K^2}$ for positive integers $K$, and put
$$
 I_n=\sum_{j=1}^K 2^{-j}\varphi(n+j),\qquad
 T_n=\sum_{j\ge1}2^{-j}\varphi(n+j)=I_n+2^{-K}T_{n+K}.
$$
For a sufficiently small fixed $c=c(\gamma)>0$, define
$$
 m=\lfloor cK\rfloor,\qquad L=\lfloor\log_2 X\rfloor-m,\qquad
 D(u)=\left\lfloor u/2^{L-m}\right\rfloor\bmod 2^m.
$$
Thus $D$ takes the bits in positions $L-m$ through $L-1$, numbering the units place zero. Take any fixed positive integer $b$.

**Theorem.** For every pair of $m$-bit words $d_0,d_1$ there are at least
$$
 X\,2^{-K^2/2-O_\gamma(K\log K)}
$$
integers $n\in[X,2X)$ with all of the following properties:
$$
 2^{j+1}\mid\varphi(n+j)\quad(1\le j\le K),\qquad
 D(b I_n)=d_0,\qquad D(bT_{n+K})=d_1 .
$$
In particular $I_n$ is an even integer. More precisely, on **each** of the individual progressions used in the proof, the proportion giving any prescribed pair is $(1+o(1))2^{-2m}$, uniformly over the words and the progressions. No uniformity in the fixed multiplier $b$ is needed. The same asymptotic holds if $D(bI_n)$ is replaced by $D(bT_n)$.

If the series is rational with odd denominator part $b$, we would have $bT_n\in\mathbb Z$ for all large $n$. The identity for $T_n$ would then impose
$$
 b T_{n+K}\equiv0\pmod{2^K}
$$
at all of these positions. The theorem would allow arbitrary words at the indicated high positions of this integer, independently of the word for the integral block. The positions are a distance of order $K^2$ above the units place. The result leaves the required low-bit constraint open.

## 2. Joint cancellation on long progressions with arbitrary prime factors

Let $0<\epsilon<1$ be fixed. Work on any progression $n\equiv a\bmod Q$ inside $[X,2X)$ with $1\le Q\le X^{1-\epsilon}$. We claim for fixed $A\ge1$ and sufficiently small $\lambda>0$ depending on $\epsilon,A,\gamma$ that
$$
 \left|\mathbb E_n\, e\big((u I_n+v T_{n+K})/X\big)\right|
 \ll_{\epsilon,A,\gamma} t^{-A},
 \quad t=\max(|u|,|v|),\quad
 \exp(\lambda K/10)\le t\le\exp(\lambda K).
 \tag{1}
$$
Here $e(x)=\exp(2\pi i x)$. We give the changes to [Sections 3–5 of the Fourier argument](carry-density.md) explicitly, since the two starting positions have the same slope, their separation grows, and $Q$ may have large prime factors.

Use $J=\lceil(A+4)\log_2 t\rceil$ and $y=t^{A+4}$. Choose $\lambda$ small enough that $J\le K/2$ for large $K$. Truncate both sums after $J$ terms. The two sets of shifts $1,\ldots,J$ and $K+1,\ldots,K+J$ are disjoint. The omitted terms after division by $n$ cost $O(2^{-J})$, and replacing the two linear numerators $n+j,n+K+j$ by $n$ costs $O(K/X)$.

In the residue model fix all primes dividing $Q$ at the residue forced by $a$. Among primes at most $y$, record the full residue for $p\le2K$, and just the hit among the $2J$ shifts, or no hit, for each $p>2K$. Ignore deterministic records in the count. For $p>2K$ all the roots are distinct and the no-hit probability at a free prime is $1-2J/p\ge1/2$. For the band $t^\alpha<p\le t^{1/2}$ of the Fourier argument, deleting all $p\mid Q$ costs at most
$$
 \sum_{p\mid Q,\ p>t^\alpha}p^{-1}
 \le (\log_2 Q)t^{-\alpha}=o(1).
$$
This is uniform because $\log X=O_\gamma(K^2)$ and the lower frequency bound is exponential in $K$. In applying the prime sum estimate (9) there, deleting these primes costs $O_\gamma(K^2t^{-\alpha})$, still a power saving. The parameter $\alpha$ may first be chosen in terms of $A$ alone, before fixing $\lambda$.

Use candidate shifts $1\le j\le(\log_2 t)/4$ in whichever of the two sums has coefficient of larger magnitude. In the second sum this refers to shifts $K+j$. Each marked prime changes only the chosen term, with reciprocal phase parameter of absolute value between a constant times $t^{3/4}/\log t$ and $2t$, also after simultaneous multiplication of $u,v$ by any number in $[1,2]$. Indeed the other factors in the product are at least $\prod_{p\le y}(1-1/p)\gg1/\log t$. Formula (7) in that proof now uses the weight $1/(p-2J)$. The lower bound on the reciprocal sum of the band, the count of active early shifts, the marked-label sum and the distinctness expansion therefore give $O_A(t^{-A})$ for the model. None of these arguments require independence between the two sums at primes below the band.

For an interval containing $M$ sampled integers, Section 4 there gives a comparison error
$$
 O(t^{-A-1})+\exp(C_A(\log t)^2+O(K\log K))/M .
$$
Indeed the small-prime record count is at most $(2K)^{2K}$, and the block expansions use at most $2J$ choices per positive hit in place of $J$. The coefficient $C_A$ of $(\log t)^2$ is independent of $\lambda$. The missing prime factors above $y$ at primes not dividing $Q$ cost $O(1/y+\log(3X)/M)$ in mean per weighted sum as in (12) there. Those dividing $Q$ cost at most $(\log_2 Q)/y$, even if they always hit. Multiplying these approximation errors by $O(t)$ is harmless.

Partition $[X,2X)$ into $\lceil t^{A+2}\rceil$ equal subintervals and freeze $n/X$ at the left endpoint divided by $X$ in each, as in the proof of (13) there. The variation in the phase is $O(t^{-A-1})$. Every subinterval contains $M\gg X^\epsilon/t^{A+2}\ge X^{\epsilon/2}$ samples for large $K$. Choose $\lambda$ so small that $C_A\lambda^2<\epsilon\gamma(\log 2)/4$. This absorbs all comparison errors and proves (1). The same proof works with $T_n$ in place of $I_n$, because both have the same truncation with error $O(2^{-J})$ after normalization.

## 3. From Fourier estimates to words

Use (1) with $A=12$, and choose $c=\lambda/(8\log 2)$, decreasing $\lambda$ further if necessary. Put $H=2^{6m}$. Every nonzero pair of integer frequencies $h_0,h_1$ of maximum magnitude at most $H$ gives
$$
 (u,v)=bX2^{-L}(h_0,h_1)
$$
in the range in (1) for large $K$. Here $b2^m\le bX2^{-L}<2b2^m$. Thus the nonconstant Fourier averages of
$$
 \left(bI_n/2^L,\ bT_{n+K}/2^L\right)\bmod 1
$$
in this range are $O(2^{-12m})$.

For clarity, each word specifies a half-open arc of length $2^{-m}$ on the unit circle. Enlarge and shrink each arc by a margin $\rho=2^{-3m}$ at both ends. Convolve its indicators with the Fejér kernel $H^{-1}|\sum_{k=0}^{H-1}e(kx)|^2$. The kernel has mass one and mass $O(1/(H\rho))$ beyond distance $\rho$ from zero, by the geometric sum bound. The products of the enlarged or shrunken convolutions therefore bound the rectangle indicator above or below up to additive $O(2^{-3m})$, including at the boundaries.

The constant coefficient of either product is $2^{-2m}+O(2^{-3m})$. The sum of the absolute Fourier coefficients is $O((1+\log H)^2)$ since each nonzero interval coefficient at $h$ has size at most $1/|h|$. Averaging the products gives the desired proportion $2^{-2m}+O(2^{-3m})$ on every such progression.

## 4. Counting the positions

Use the basic construction of [the counting argument](crt-density.md), with no endpoint restrictions. Pick a fixed $\alpha_0>30/13$ with $\alpha_0/2<\gamma$ and a fixed $\epsilon>0$ with $\alpha_0/2<(1-\epsilon)\gamma$. For $1\le j\le K$ use the prime pools there with $v_2(p_j-1)=j+s$, $s=\lceil6\log_2 K\rceil$. Each selection gives a progression
$$
 n\equiv-j\pmod{p_j},\qquad Q=\prod_j p_j,\qquad
 \log_2 Q=(\alpha_0/2)K^2+O_\gamma(K\log K).
$$
All have $Q\le X^{1-\epsilon}$ for large $K$ and ensure the required divisibilities. On each, Section 3 retains a proportion at least $2^{-2m-1}$ for any given pair of words. Summing over the prime choices and dividing by the bound $(\log_2(3X))^K$ on the multiplicity of any $n$ gives the stated count. The extra loss of $2m+1$ bits in the exponent is $O_\gamma(K)$.
