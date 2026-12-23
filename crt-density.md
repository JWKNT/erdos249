# Counting blocks of prescribed totient valuations

This supplement to [growing truncations](truncations.md) counts starting positions for the original, untruncated coefficients. It uses the improved prime and exponential sum inputs in [oubagaku’s truncation bounds, Sections 1 and 5.1](https://github.com/JWKNT/erdos249/blob/3c8093d9c23e7dfbd52927e8f4519333fbcda186/truncations.md) and gives quantitative witnesses for linear independence. Logarithms without a subscript are natural.

Write $v_2(m)$ for the exponent of two dividing $m\ge1$. Fix $\gamma>15/13$ and set $X=2^{\gamma K^2}$. For all sufficiently large positive integers $K$, at least

$$
 X\,2^{-K^2/2-O_\gamma(K\log K)} \tag{1}
$$

integers $n$ in $[X,2X]$ satisfy $2^j\mid\varphi(n+j)$ simultaneously for $1\le j\le K$. For

$$
 \gamma>\frac{15}{13}\cdot\frac{82}{55}=\frac{246}{143},
$$

the same count holds even with the following additional specifications. Fix $A\ge2$ and any integer $0\le t\le K$. For every $|h|\le K^A$ prescribe

$$
 b_h=\begin{cases}
 h&1\le h\le K,\\
 t&h=K+1,\\
 0&\text{otherwise}.
 \end{cases}
$$

We can require

$$
 b_h\le v_2(\varphi(n+h))\le b_h+O_{\gamma,A}(\log K)
 \qquad (|h|\le K^A). \tag{2}
$$

The constant in (1) may then also depend on $A$. In particular the restriction on the next coefficient is available at any chosen $t$, with no simultaneous assertion over different choices of $t$.

For a nonnegative integer function $k$, let

$$
 F(k)=\sum_{n\ge1}\frac{[\varphi(n)]_{2^{k(n)}}}{2^n},
$$

where the bracket denotes the least nonnegative residue. A consequence of (2) is that $1$ and any family with **distinct** positive limits

$$
 \lim_{n\to\infty}\frac{k(n)}{\sqrt{\log_2 n}}=c,
 \qquad 0<c<\sqrt{\frac{143}{246}},
 \tag{3}
$$

are linearly independent over $\mathbb Q$. This recovers the improved independence bound of oubagaku, with at least (1) witnessing positions at each sufficiently large $K$. Section 5 also treats smaller scales.

## 1. Many choices of the CRT primes

For the basic count take $A=2$ and use the shifts $J=\{1,\dots,K\}$. For (2) use $J=\{1,\dots,K+1\}$. In both cases set

$$
 s=\lceil(A+4)\log_2 K\rceil,\qquad
 e_j=s+b_j,\qquad q_j=2^{e_j+1}\quad(j\in J).
$$

Choose a fixed $\alpha>30/13$ with $\alpha/2<\gamma$. For (2) choose it close enough to $30/13$ that also

$$
 2\gamma/\alpha>82/55. \tag{4}
$$

For each $j$ use all primes $p$ in the interval $(q_j^\alpha,2q_j^\alpha]$ satisfying $p\equiv 1+q_j/2\pmod{q_j}$. The number in this set is

$$
 \gg_\alpha q_j^{\alpha-1}/\log q_j. \tag{5}
$$

Apply [Chen, Gupta and Li, Corollary 1.5, arXiv v2](https://arxiv.org/pdf/2507.08296v2#page=4) with $q=q_j$ and $h=x=q^\alpha$. The underlying prime is 2 and the residue class is odd. For fixed $0<\epsilon<13/30-1/\alpha$ we have $h/\varphi(q)=2x^{1-1/\alpha}\ge x^{17/30+\epsilon}$. Thus the von Mangoldt sum is $(1+o(1))h/\varphi(q)$ uniformly, as the smallest $q_j$ tends to infinity. Higher prime powers have total weight $O(\sqrt x\log^2 x)$ even without the congruence restriction. Dividing the remaining sum by $\log(2x)$ gives (5).

For a version independent of this preprint, take $\alpha>12/5$ and replace $15/13$ throughout by $6/5$, including in the product defining the stronger threshold. On $(q^\alpha/2,q^\alpha]$, [Thorner and Zaman, Corollary 3.1 and equation (3.2)](https://arxiv.org/pdf/2108.10878v2#page=7) give (5) directly for the primes. Indeed the radical of $q$ is 2, so their criterion immediately before (3.2) excludes the exceptional zero for all sufficiently large $q$ here. With $x=q^\alpha$ and $h=x/2$, we have $h/\varphi(q)=x^{1-1/\alpha}\ge x^{7/12+\epsilon}$ for some fixed $\epsilon>0$. The denominator in the exponential of (3.2) is $o(\log x)$, so the relative error tends to zero.

Select one prime $p_j$ per shift, without repetition. Distinct $e_j$ give disjoint sets since $v_2(p_j-1)=e_j$. Even if $e_{K+1}$ repeats an exponent, discarding the already used prime still leaves (5) valid with a smaller constant. All $p_j$ exceed $2K^A+2$ for large $K$. Put

$$
 M=\prod_{j\in J}p_j,\qquad n\equiv-j\pmod{p_j}\quad(j\in J).
 \tag{6}
$$

For every selection,

$$
 \log_2 M=(\alpha/2)K^2+O_{\alpha,A}(K\log K),\qquad
 \max_j\log p_j=O_{\alpha,A}(K).
 \tag{7}
$$

The Chinese remainder theorem gives one class modulo $M$, containing $(1+o(1))X/M$ integers in $[X,2X]$. Each satisfies $v_2(\varphi(n+j))\ge e_j$ by the prime-power formula.

Summing $X/M$ over choices gives at least

$$
 X\prod_{j\in J}\frac{c_\alpha}{q_j\log q_j}
 \ \ge\ X\,2^{-K^2/2-O_{\alpha,A}(K\log K)}
$$

for a positive constant $c_\alpha$, by successive use of (5). Each integer is counted at most $(\log_2(3X))^{|J|}$ times since $p_j$ divides $n+j$. This proves (1). It also shows that imposing any further conditions holding for at least half the class in (6), uniformly in the choices, retains the stated lower bound.

## 2. A modular hyperbola estimate for the products in (6)

Let $Q$ be a squarefree odd modulus tending to infinity with largest prime factor $Q^{o(1)}$. This includes $M$ and every $M/p_j$ in (7). Fix $\eta>0$. Suppose

$$
 Y=Q^\beta,\qquad \beta\ge82/55+\eta,\qquad \beta=O(1).
$$

For integer intervals $I,J'$ of lengths $U,V$ with $UV\le C Y$ for fixed $C$, and $(b,Q)=1$, we claim

$$
 \#\{(x,v)\in I\times J':xv\equiv b\pmod Q\}
 \ \ll\ \frac{UV}{Q}+\frac{Y}{Q}Q^{-\delta} \tag{8}
$$

with some $\delta>0$ depending on $\eta$. Intervals can start anywhere. This matters because the divisor condition in Section 3 translates one of the intervals modulo $Q$.

We use the calculation in [oubagaku, Section 5.1](https://github.com/JWKNT/erdos249/blob/3c8093d9c23e7dfbd52927e8f4519333fbcda186/truncations.md#51-using-the-factorization-of-the-crt-modulus), based on [A. J. Irving, Theorem 1.3](https://arxiv.org/pdf/1403.8031v2#page=3). Here is the precise error bound needed. Exchange the variables to make $U\le V$. When $V\ge Q$, fixing the first variable gives at most $V/Q+1$ choices and proves (8). Otherwise split $Q=Q_0Q_1Q_2Q_3$ with $Q_i=Q^{\alpha_i+o(1)}$ for $(\alpha_0,\alpha_1,\alpha_2,\alpha_3)=(20,10,12,13)/55$ by grouping its prime factors. Section 5.1 bounds the nonzero Fourier modes in the second variable, using only $U\ll\sqrt Y$, $V<Q$ and the unit condition. Its error, up to $Q^{o(1)}$, is

$$
 1+\sqrt Y/Q+Y^{1/4}Q_3^{1/2}+Y^{1/8}Q^{1/4}Q_2^{1/4}
 +Y^{1/16}Q^{3/8}(Q_1^{1/8}+Q_0^{1/16})+Q^{1/2}Q_0^{-1/16}.
$$

At $\beta=82/55$ all exponents in $Q$ are at most $27/55=\beta-1$, and their slopes in $\beta$ are at most $1/2$. The zero mode is at most $UV/Q$, proving (8) with $\delta=\min(1/4,\eta/4)$.

## 3. Uniform control of the other prime factors

Suppose that $Q,Y$ are as in Section 2, $\log Q\asymp K^2$ and $(a,Q)=1$. Put $Z=Y/Q$. Among positive $u\le 3Y$ in the class $a\bmod Q$, all but $o(Z K^{-A})$ satisfy

$$
 v_2(\varphi(u))=O_A(\log K). \tag{9}
$$

All estimates are uniform when the margins and growth bounds above are fixed.

First control the total contribution from odd primes $p\le\sqrt Z$ dividing $u$. For every $q=2^j$, $j\ge1$, we have

$$
 \sum_{\substack{p\le 3Y\\p\equiv1\bmod q}}\frac1p
 \ll \frac{1+\log\log(3Y)}{q}.
$$

Up to $2q$ there is at most the candidate $q+1$. Above $2q$, split into intervals $(2^i q,2^{i+1}q]$, $i\ge1$. By the [Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem), the number of primes in such an interval in the indicated class is $O(2^i/i)$. Consequently

$$
 \sum_{2<p\le3Y}\frac{2^{v_2(p-1)/2}}{p}
 \le \sum_{j\ge1}2^{j/2}\sum_{\substack{p\le3Y\\p\equiv1\bmod 2^j}}\frac1p
 \ll \log K.
$$

For an odd squarefree $d\le Z$ coprime to $Q$, the class contains at most $3Z/d+1\le4Z/d$ multiples up to $3Y$. For any $H>0$ the number of $u$ with such a divisor satisfying $v_2(\varphi(d))\ge H\log_2 K$ is therefore at most

$$
 4Z K^{-H/2}\prod_{2<p\le 3Y}
 \left(1+\frac{2^{v_2(p-1)/2}}p\right)
 \le 4Z K^{-H/2+O(1)}=o(Z K^{-A})
$$

on fixing $H$ large enough. For each remaining $u$, group its distinct odd prime factors $p\le\sqrt Z$ greedily into products at most $Z$. Each completed group except possibly the last has product greater than $\sqrt Z$, so there are at most $1+2\log(3Y)/\log Z=O(1)$ groups. Their combined valuation contribution is $O_A(\log K)$.

Put $D=2^{\lceil(2A+10)\log_2 K\rceil}$. Exclude multiples of $D$, of which there are at most $3Z/D+1$. Also exclude integers with a divisor $d>1$ congruent to $1\bmod D$. For such a divisor write $u=dv$ and $d=1+Dw$. Split into dyadic intervals $R\le d<2R$. Every nonempty interval has $R>D/2$, the $w$ interval has length $O(R/D)$ and $1\le v\le3Y/R$. The condition modulo $Q$ becomes

$$
 (w+D^{-1})v\equiv a D^{-1}\pmod Q.
$$

This is an instance of (8) of area $O(Y/D)$, since $D$ is coprime to $Q$. Summing over $O(\log Y)$ intervals excludes at most

$$
 O\big((Z/D+ZQ^{-\delta})\log Y\big)=o(Z K^{-A}).
$$

For the remaining integers the power of two in $u$ contributes at most $\log_2 D$ to $v_2(\varphi(u))$. There are at most $2\log(3Y)/\log Z=O(1)$ prime factors exceeding $\sqrt Z$, each contributing less than $\log_2 D$. Together with the small prime estimate this proves (9).

## 4. Applying the estimate to every shift

For (2), fix any choice of primes in (6). If $h\notin J$ and $|h|\le K^A$, then $n+h\equiv h-j\not\equiv0\pmod{p_j}$ for every $j\in J$. Thus $n+h$ is in a unit class modulo $M$. Use (9) with $Q=M,\ Y=X$. By (4) and (7) the ratio $\log Y/\log Q$ exceeds $82/55$ by a fixed margin.

For $j\in J$ use $u=(n+j)/p_j$, $Q=M/p_j$ and $Y=X/p_j$. Again $u$ is in a unit class modulo $Q$ and at most $3Y$. The change of logarithms by $O(K)$ leaves a fixed margin. In both cases $Z=X/M$ and the map from $n$ to the tested integer is injective. The prime-power formula gives

$$
 e_j\le v_2(\varphi(n+j))\le e_j+v_2(\varphi(u)).
$$

The upper inequality allows $p_j\mid u$. A union bound over all $O(K^A)$ shifts loses $o(X/M)$ members of the class. Since $s=O_A(\log K)$, this proves (2) with the count (1).

## 5. Separating the truncated series

Take a finite subfamily of (3), ordered by increasing limits $c_1<\cdots<c_d$. Write $c_0=0$. To exclude a rational linear relation it suffices to prove that $G=\sum_{i=1}^d a_i F(k_i)$ is irrational whenever the $a_i$ are integers and $a_d>0$.

Choose

$$
 \frac{246}{143}<\gamma<\frac1{c_d^2},\qquad
 c_{d-1}\sqrt\gamma<\theta<c_d\sqrt\gamma.
$$

Set $t=\lfloor\theta K\rfloor$ and use (2) at any of the counted $n$. For all $i$ and $j=1,\ldots,K$ the residue $[\varphi(n+j)]_{2^{k_i(n+j)}}$ is divisible by $2^j$. Thus with $P=n+K+1$ we have

$$
 2^nG\equiv 2^{-K-1}\sum_{h\ge0}2^{-h}
 \sum_i a_i[\varphi(P+h)]_{2^{k_i(P+h)}}\pmod1. \tag{10}
$$

At $P$, (2) puts $v_2(\varphi(P))$ between $t$ and $t+O(\log K)$, strictly below $k_d(P)$ for large $K$. The largest truncation therefore contributes at least $a_d 2^t$ to the sum before the factor $2^{-K-1}$, with all its subsequent terms nonnegative.

For $0\le h\le\lceil2\log_2 X\rceil$ we have $k_i(P+h)=(c_i\sqrt\gamma+o(1))K$ uniformly. Farther out, bound the residues by $P+h$ to get a total $O(X^{-1})$ before scaling. Thus the lower-index terms have combined absolute value at most $2^{(c_{d-1}\sqrt\gamma+o(1))K}$ there and throughout the sum, with no such terms if $d=1$. The right side of (10) is positive and at most $2^{-(1-c_d\sqrt\gamma+o(1))K}$. If $G$ were rational with denominator $q$, the right side would belong to $q^{-1}\mathbb Z$, a contradiction.

**Smaller scales.** The same conclusion holds for any fixed positive function $f$ satisfying

$$
 \log\log X=o(f(X)),\qquad f(X)=o(\sqrt{\log_2 X}),\qquad
 f(n)/f(X)\longrightarrow1\ \text{uniformly for integers }X\le n\le3X,
$$

when $k_i(n)/f(n)\to c_i$ with arbitrary distinct positive finite limits. Indeed fix any $\gamma>246/143$ and take $t=\lfloor (c_{d-1}+c_d)f(X)/2\rfloor$. Now $\log K=o(f(X))$ and $t=o(K)$. The preceding estimates compare a positive contribution of size at least $2^t$ to a lower-index bound $2^{(c_{d-1}+o(1))f(X)}$, while the scaled sum is at most $2^{-K+o(K)}$.

The individual irrationality bound $\sqrt{13/15}$ using Chen, Gupta and Li is unchanged. For the original $S=\sum\varphi(n)2^{-n}$, (1) gives many positions satisfying $2^n S\equiv 2^{-K}T_{n+K}\pmod1$, where $T_m=\sum_{j\ge1}\varphi(m+j)2^{-j}$. The size bound on the right in (10) depends on truncating the coefficients. In fact $2^{-K}T_{n+K}\ge2^{-K-1}\sqrt{(n+K+1)/2}$, which grows on this scale. Neither the count nor the valuation estimates settle its fractional part.
