# Prescribing both ends of a prime totient inside a divisibility block

Write $b=13/30$, $X=2^m$ and $K=\lfloor\sqrt m\rfloor$, with $m$ a positive integer tending to infinity. Take fixed $A,C\ge1$ and $0<\delta<b$. For at most $CK$ distinct nonzero shifts $|h|\le K^A$ prescribe integers $1\le e_h\le CK$, and put $E=\sum_h e_h$.

**Theorem.** Suppose $r,s$ are nonnegative integers with

$$
 r+s+E/b\le (b-\delta)m. \tag{1}
$$

For arbitrary even $a$ and $0\le u<2^s$ integral, there are at least

$$
 X\,2^{-s-r-E-O(K\log K)} \tag{2}
$$

primes $P$ with

$$
 X+u2^{m-s}\le\varphi(P)< X+(u+1)2^{m-s},\qquad
 \varphi(P)\equiv a\pmod {2^r},\qquad
 2^{e_h}\mid\varphi(P+h)\quad\text{for every prescribed }h.
 \tag{3}
$$

Thus one can prescribe $s$ bits immediately after the leading one and $r$ bottom bits, subject to evenness. Both lengths can be proportional to $m$ while forcing a triangular block of length proportional to $\sqrt m$. For instance, $k=\lfloor\kappa\sqrt m\rfloor$ and $e_{j-k-1}=j+1$ for $1\le j\le k$ permit $r+s\le\rho m$ whenever $\rho+\kappa^2/(2b)<b$. All constants may depend on the fixed parameters, but the counts are uniform over the bits and shifts.

## 1. An estimate for characters of conductor a power of two

The extra precision compared with [the prime-center proposition](prime-center.md) requires allowing a power-of-two part of the modulus as large as $X^b$. Uniformly for every primitive character of conductor $f=2^j\le X$ (including $f=1$), there is a common zero-free region

$$
 \Re z\ge1-\frac{w(X)}{\log X},\qquad |\Im z|\le3X,\qquad w(X)\longrightarrow\infty.
 \tag{4}
$$

Here and below unmarked logarithms are natural. To prove this, fix an arbitrarily large constant $B$. For $f\le X^{1/B}$ induce to the modulus $q_*=2^{\lceil m/B\rceil}$. The [Thorner–Zaman estimate (2.4) and the criterion preceding (3.2)](https://arxiv.org/html/2108.10878v2) used in [Section 2 of the prime-center proof](prime-center.md#2-removing-possible-exceptional-conductors) give zero-free width at least

$$
 \frac{c}{\log q_*+(\log(3X))^{2/3}(\log\log(3X))^{1/3}}
 \ge\frac{cB}{2\log X}
$$

for sufficiently large $X$ depending on $B$, with $c>0$ absolute. The radical of $q_*$ is 2, excluding the exceptional case for large $X$. Induction does not remove zeros near 1.

For $X^{1/B}< f\le X$ apply [Banks and Shparlinski, Theorem 3.2 of arXiv:1605.07553v2](https://arxiv.org/pdf/1605.07553v2#page=6) with their constant $C=2B$ and modulus $f$. Their hypothesis (2.1) holds for every sufficiently high power of two, and $f^{2B}\ge3X$. The theorem gives width

$$
 \gg_B(\log X)^{-2/3}(\log\log X)^{-1/3}
$$

apart from a possible primitive real character. Every odd square is $1\bmod 8$, and conversely every residue $1\bmod8$ is a square modulo $2^j$ for $j\ge3$. Indeed a root modulo $2^l$ for $l\ge3$ can be lifted to either possible square modulo $2^{l+1}$ by adding $0$ or $2^{l-1}$ to the root. Real characters therefore factor through modulus 8. This excludes the exception. We used the theorem for primitive characters directly, since their Corollary 3.4 is stated for odd prime powers. Taking $B$ arbitrarily large proves (4), reducing the widths slightly to include the boundary.

## 2. Constructing the progressions

Take $\alpha>1/b$ so close to $1/b$ that $r+s+\alpha E\le(b-3\delta/4)m$ under (1). Put $d=\lceil(A+4)\log_2 K\rceil$ and $q_h=2^{d+e_h+1}$. As in [the prime pools of the CRT construction](crt-density.md#1-many-choices-of-the-crt-primes), [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4) provide

$$
 \gg_\alpha q_h^{\alpha-1}/\log q_h
$$

primes $p\in(q_h^\alpha,2q_h^\alpha]$ with $p\equiv 1+q_h/2\bmod q_h$. These primes exceed $2K^A+2$, and each pool contains $\gg K^2$ primes.

Set $\Delta=\min(w(X)/2,\sqrt{\log K})/\log X$. The [log-free estimate of Klurman, Mangerel and Teräväinen, Lemma 8.1](https://archive.mpim-bonn.mpg.de/id/eprint/4591/1/mpim-preprint_2021-33.pdf#page=25), with $Q=T=3X$, bounds the number of primitive characters of conductor at most $3X$ having a zero in $\Re z\ge1-\Delta$, $|\Im z|\le3X$ by

$$
 \ll ((3X)^3)^{(12/5+1/10)\Delta}=K^{o(1)} .
$$

For each such conductor with an odd prime factor delete one such factor from every pool. Select distinct $p_h$ successively from the remaining pools, retaining the stated lower bound up to a constant. Define

$$
 R=2^r\prod_h p_h,\qquad P\equiv 1+a\bmod 2^r,\qquad P\equiv-h\bmod p_h.
 \tag{5}
$$

These conditions specify a unit class. By (4) and the deletions, no primitive conductor dividing $R$ causes a zero in the indicated region. The extra Euler factors of induced characters have zeros only on $\Re z=0$. Uniformly,

$$
 \log_2 R=r+\alpha E+O(K\log K),\qquad R\,2^s\le X^{b-\delta/2},
 \qquad \log P^+(R)=O(K),
$$

where $P^+$ is the largest prime factor, with $P^+(1)=1$.

Let $L=2^{m-s}$ and $x=X+uL$. For primes, the interval in (3) is exactly $P\in(x,x+L]$. Apply [Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/pdf/2507.08296v2#page=4) to the smooth modulus $R$, taking their divisor $q_1=R$ and $0<\epsilon<\delta/8$. In fact

$$
 R<L/x^{17/30-\epsilon},\qquad
 P^+(R)\le x^{13/30-\epsilon/2}/R,\qquad
 L/\varphi(R)\ge x^{17/30+\epsilon}.
$$

The required height $x^{\epsilon/3}(x/L)^{1+o(1)}$ is below $3X$, and $\Delta\log x\to\infty$ uniformly. The von Mangoldt sum on each progression is therefore $(1+o(1))L/\varphi(R)$. Prime powers of higher exponent contribute $O(\sqrt X\log^2 X)=o(L/R)$ even without restricting to the progression. This leaves $\gg L/(R\log X)$ primes per progression. All satisfy (3) by the prime-power formula for $\varphi$.

Summing over the choices gives at least

$$
 \frac{cL}{2^r\log X}\prod_h\frac{c'_\alpha}{q_h\log q_h}
 \ge X\,2^{-s-r-E-O(K\log K)}
$$

incidences. Each prime occurs at most $(\log_2(3X))^{CK}$ times, since $p_h\mid P+h$. Dividing proves (2).

## 3. High words of the actual tails at these prime centers

Fix $\kappa>0$, $k=\lfloor\kappa\sqrt m\rfloor$, $n=P-k-1$ and a fixed positive integer multiplier $q$. Write

$$
 I_n=\sum_{j=1}^k2^{-j}\varphi(n+j),\qquad
 T_v=\sum_{j\ge1}2^{-j}\varphi(v+j).
$$

Choose $w=\lfloor c\sqrt m\rfloor$ with $c>0$ sufficiently small depending on $\kappa$. Put

$$
 D(z)=\left\lfloor z/2^{m-2w}\right\rfloor\bmod 2^w .
$$

On **each** of the retained progressions (5), sample primes uniformly in $(x,x+L]$. For any specified pair of words,

$$
 \Pr\big((D(qI_n),D(qT_P))=(d_0,d_1)\big)\ll 2^{-2w}. \tag{6}
$$

This also holds with $T_n$ in place of $I_n$. Thus the pair has min-entropy at least $2w-O(1)$ bits even after imposing (5) and the leading bits of the central totient. In particular a positive proportion of the possible pairs occur on every progression. This is an upper bound on individual probabilities and does not assert occurrence of every pair.

We can read further digits of $\varphi(P)$ at the same time. Fix $0<\eta<1/2$. Take $s'\ge0$ integral and $L'=L2^{-s'}$ such that $L'/R\ge X^\eta$. Fixing any additional $s'$ bits of $\varphi(P)$ immediately following the $s$ prescribed ones restricts $P$ to one of the corresponding subintervals of length $L'$. We claim that the joint probability of these additional bits and either pair in (6) is

$$
 \ll_\eta 2^{-s'-2w}, \tag{6a}
$$

where $c$ can also depend on $\eta$. In particular $s'=0$ with $\eta=1/3$ gives (6).

First take **all integers** $P$ on (5) in the subinterval with the extra restriction $l\mid P$, where $1\le l\le X^{\eta/4}$ and $(l,R)=1$. Their number is $Z/l+O(1)$ for $Z=L'/R\ge X^\eta$. For either pair of words the count among these integers is

$$
 \frac Zl\big(2^{-2w}+O(2^{-3w})\big). \tag{7}
$$

We spell out the changes to [Sections 2–3 of the joint Fourier estimate](conditional-bits.md#2-joint-cancellation-on-long-progressions-with-arbitrary-prime-factors). The variable is now $P$, and the two lists of shifts in the truncation after $J$ terms are $j-k-1$ and $j$, $1\le j\le J$. The argument only needs distinctness of the roots in the two lists at primes $>2k+2$, guaranteed by $J\le k/2$. Use $A=12$ there and frequencies $\exp(\lambda\sqrt m/10)\le t\le\exp(\lambda\sqrt m)$ with $\lambda$ sufficiently small depending on $\kappa,\eta$. Then $J=\lceil16\log_2 t\rceil\le k/2$. For $T_n$ and $I_n$ the first $J$ terms are identical. The numerator replacements by $P$ cost $O(k/X)$ after normalization, and the omitted terms cost $O(2^{-J})$. The modulus $Rl$ has $O(m)$ prime factors, so deleting those in the marked band costs $O(m t^{-\alpha'})$ for its fixed lower exponent $\alpha'>0$, as in that proof. All other model estimates are unchanged. Partition the selected interval of length $L'$ into $\lceil t^{14}\rceil$ equal parts. The variation of $P/X$ on each is $O(t^{-14})$ and there are $\gg X^{\eta/2}$ samples per part since $Z/l\ge X^{3\eta/4}$. Thus the comparison error with numerator $\exp(C_{12}(\log t)^2+O(k\log k))$ still gives the required power saving for small $\lambda$. Taking $c=\lambda/(8\log 2)$ puts every nonzero Fourier mode of maximum index at most $2^{6w}$ for the words in the stated frequency range, for large $m$ and fixed $q$. The Fejér bounds there give (7), absorbing the rounding of the sample count.

To pass to primes use elementary upper sieve weights. Set $D_0=\lfloor X^{\eta/8}\rfloor$ and let $\mathcal D$ be the squarefree numbers at most $D_0$ coprime to $R$. With $\mu$ the Möbius function, put

$$
 G=\sum_{a\in\mathcal D}\frac1{\varphi(a)},\qquad
 h_a=\frac{\mu(a)}{G\varphi(a)},\qquad
 \frac{\rho_d}{d}=\sum_{\substack{a\in\mathcal D\\d\mid a}}\mu(a/d)h_a
 \quad(d\in\mathcal D).
$$

We have $G\gg\log X$. Indeed group the harmonic sum through $D_0$ by the product $a$ of the distinct prime factors not dividing $R$. Extending each group to all positive integers with that product bounds its mass above by $R/(\varphi(R)\varphi(a))$, and $R/\varphi(R)\ll1$ by the sizes of the selected primes. Also $\rho_1=1$ and $|\rho_d|\le d/\varphi(d)$ by writing $a=db$. Möbius inversion and $\sum_{a\mid n}\varphi(a)=n$ give

$$
 \sum_{d,e\in\mathcal D}\frac{\rho_d\rho_e}{[d,e]}
 =\sum_{a\in\mathcal D}\varphi(a)
 \left(\sum_{\substack{d\in\mathcal D\\a\mid d}}\frac{\rho_d}{d}\right)^2
 =\sum_{a\in\mathcal D}\varphi(a) h_a^2=\frac1G,
$$

where $[d,e]$ denotes the least common multiple. The absolute sum is bounded by $\prod_{p\le D_0}(1+8/p)\ll(\log X)^8$ by Mertens' estimate, since each local weight $p/\varphi(p)$ is at most 2.

The square $(\sum_{d\in\mathcal D,\,d\mid P}\rho_d)^2$ equals 1 on the sampled primes and is nonnegative elsewhere. Expand it over the integers satisfying the specified words and apply (7) with $l=[d,e]$. Their weighted count is at most

$$
 Z\left(\frac{2^{-2w}}G+O(2^{-3w}(\log X)^8)\right)
 \ll \frac{Z}{\log X}\,2^{-2w}.
$$

The lower bound in Section 2 for the full original interval is $\gg 2^{s'}Z/\log X$, proving (6a).

**Sampling the union.** For fixed prescribed words of $\varphi(P)$, (6a) also holds for the uniform distribution on the union of all the constructed prime sets, provided $L'/R\ge X^\eta$ uniformly. Indeed, set $Z_0=L/R$. In any one progression, a prime occurring more than once must have another pool prime $p'$ dividing some $P+h$, different from the one selected at $h$. No prime selected at another shift can do this since the shift differences have magnitude less than the selected primes. Thus $p'$ is coprime to $R$, and there are at most $Z_0/p'+1$ candidate integers for that choice. In the pool of shift $h$ the reciprocal sum is $O((1+\log K)/q_h)$ even using only spacing $q_h$. This holds also in the wider pools $(Y/(\log Y)^2,Y]$ of [the improved prime bound](harman.md#2-replacing-the-auxiliary-pools), by summing the reciprocal of the first possible term and integrating $1/(q_h t)$ over the interval. The sum of all pool sizes is $\exp(O(K))$. Dividing the resulting bound by the prime count $\gg Z_0/\log X$, the proportion lost is therefore

$$
 \ll (\log X)\left(\sum_h\frac{1+\log K}{q_h}+\frac{\exp(O(K))}{Z_0}\right)=o(1).
$$

Consequently the union size is $(1+o(1))$ times the incidence count. The prime count for each class is $(1+o(1))L/(\varphi(R)\log X)$ by Section 2. The pools, deletions and moduli are independent of the words. Hence for uniform sampling over the union obtained by allowing **all** admissible words of $\varphi(P)$, each original central word pair has probability $(1+o(1))2^{-s-\max(0,r-1)}$. Together with (6a), the $s+s'$ upper bits and $r$ lower bits of $\varphi(P)$ and the two words of $q I_n$ and $q T_P$ have joint min-entropy at least $r+s+s'+2w-O(1)$. One may take any $s'$ satisfying

$$
 r+s+s'+E/b\le (1-\delta)m
$$

by the choice of $\alpha$ in Section 2, with $\eta=\delta/2$. The [improved prime pools](harman.md#2-replacing-the-auxiliary-pools) allow replacing $E/b$ by $E/0.4736$ both here and in (1).

## 4. The remaining low bits

For the triangular prescription in the theorem, with $\kappa$ chosen to satisfy (1), $I_n$ is even and

$$
 T_n=I_n+2^{-k-1}\big(\varphi(P)+T_P\big).
$$

If $\sum_{v\ge1}2^{-v}\varphi(v)$ were rational with odd denominator part $q$, then $qT_n$ and $qT_P$ would be integers for large $n$. With $r\ge k+1$ this would imply

$$
 qT_P\equiv -qa\pmod {2^{k+1}}.
$$

Under that hypothesis every permitted low word can therefore coexist with many pairs of high words. The unconditional results prescribe the low word of $\varphi(P)$ and control high words of the actual tails. They leave the displayed congruence for the tail untested.
