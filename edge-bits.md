# Keeping both ends of each totient in their original positions

Let $m=m(n)=\lfloor\log_2 n\rfloor$. For a sequence of integers $0\le k_m\le m$ define
$$
 H(k)=\sum_{n\ge1}2^{-n}\,
       2^{m-k_m}\left\lfloor\frac{\varphi(n)}{2^{m-k_m}}\right\rfloor .
$$
This retains the top $k_m+1$ binary positions, including leading zeros, **with their original place values**. In particular the coefficient in the series can have order $n$, even when $k_m$ is small. We allow an additional series retaining low bits. The argument uses two centers in one dyadic interval, with identical rounded values at nearby shifts except at the center itself.

## 1. Theorem

Fix $0\le\lambda<\sqrt{13/15}$. There is a constant $\delta>0$ depending only on $\lambda$ with the following property. Suppose $w_n$ are integers satisfying, for all sufficiently large $n$,
$$
 |w_n|\le 2^{\lambda\sqrt{\log_2 n}},\qquad
 v_2(w_n)\ge v_2(\varphi(n))
$$
using $v_2(0)=+\infty$. Consider finitely many top cutoffs $k^{(i)}$ and fixed integer coefficients $a_i$. At each $m$ combine terms of equal cutoff by adding their coefficients, discarding zero sums. Suppose that for infinitely many $m$ the remaining list is nonempty and its largest cutoff $k$ satisfies $k\le\delta\sqrt m$. Then
$$
 \boxed{\displaystyle \sum_i a_i H(k^{(i)})+\sum_{n\ge1}w_n2^{-n}
          \quad\text{is irrational}.}
 \tag{1}
$$

Examples follow directly.

* One may retain the top $1+o(\sqrt{\log n})$ positions **and** the bottom $\lfloor c\sqrt{\log_2 n}\rfloor$ positions of $\varphi(n)$ for any $0<c<\sqrt{13/15}$, for any dyadically constant top cutoff of the specified size. The two groups of positions are disjoint eventually. Overlaps in finitely many initial terms change the sum by a rational number.
* For any dyadically specified $k_m=o(\sqrt m)$, the series $H(k+j)$, $j=0,1,\ldots$, are linearly independent together with $1$. Clip the finitely many oversize indices in each sequence to $m$. The family stays independent after adjoining any family of low-bit series already independent with $1$ and with each cutoff having limsup divided by $\sqrt{\log_2 n}$ strictly below $\sqrt{13/15}$. Indeed a fixed integer combination of these low parts obeys the hypotheses for some $\lambda$ below that threshold.
* In the first example one may retain a positive constant times $\sqrt m$ top positions as well, provided that constant is small enough in terms of $c$.

We use the prime input of [the CRT construction](crt-density.md) for the large range of $\lambda$. For $w_n=0$ the prime construction can be omitted. All constants used below are independent of $m$.

## 2. The scale and the low positions

Work on one of the indicated blocks, write $X=2^m$, and let $a_*$ be the nonzero combined coefficient at the finest surviving cutoff $k$. Put
$$
 d=k+\lceil\log_2 m\rceil,\qquad \ell=4d,\qquad y=2^{8d}.
$$
Choose constants $\beta>\lambda$ and $\alpha>30/13$ with $\alpha\beta^2/2<1$. Put $K=\lceil\beta\sqrt m\rceil$. For a center $P$ well inside $[X,2X)$ we will multiply the number in (1) by $2^N$ where
$$
 N=P-m+k-\ell .
$$
The factor $2^{m-k}$ in each retained upper part makes all such terms at indices $N<n\le P-\ell$ integral after scaling. Earlier terms are already integral. For the bottom series require
$$
 2^j\mid\varphi(N+j)\qquad(1\le j\le K).
 \tag{2}
$$
Use one prime $p_j$ in $(q_j^\alpha,2q_j^\alpha]$ congruent to $1+q_j/2\bmod q_j$, $q_j=2^{j+4d+1}$, available by [the prime count (5)](crt-density.md). The primes are distinct by valuation, and all exceed $y$. The conditions $P\equiv m-k+\ell-j\bmod p_j$ give (2). Their product $M$ satisfies
$$
 \log_2 M=(\alpha/2)K^2+O_\alpha(Kd).
$$
Take $\delta$ small enough that $M\le X^{1-\eta}$ for a fixed $\eta>0$ depending only on $\lambda$. We can decrease $\delta$ further while retaining the same $\eta$.

For every such $P$, all terms from $w_n$ through $N+K$ are integral after scaling. The remaining scaled sum is
$$
 O(2^{-K+\lambda\sqrt{m+1}}+X^{-1})=o(2^{-\ell})
 \tag{3}
$$
on making $4\delta<\beta-\lambda$. Indeed use the given bound through $N+2m$ within the same dyadic block, then $|w_n|\le n$ beyond it. When $w_n=0$ simply take $M=1$.

## 3. Two sets of conditions at the centers

Choose a prime $p$ between $m^2 2^{k+8}$ and $m^2 2^{k+9}$ by Bertrand's postulate. For large $m$ this gives $40d<p<y$. In both constructions prescribe $P\equiv1$ at every prime at most $40d$, with one exception for $k=0$, when $P\equiv0\bmod7$ instead at the prime seven. Write
$$
 R_h=\prod_{\substack{r\le40d\ {\rm prime}\\r\mid P+h}}(1-1/r)
 \qquad (|h|\le\ell).
$$
These are now fixed, with $1/(40d)\le R_h\le1$ by including all integer factors in the telescoping product. In particular $R_0=1$ for $k\ge1$ and $R_0=6/7$ for $k=0$.

At $p$ use two classes. For the first take $P\equiv\ell+1\bmod p$, so $p$ hits none of these shifts. For the second take $P\equiv0\bmod p$, so $p$ hits only $h=0$. In both constructions exclude every other prime in $(40d,y]$ from all the shifts $P+h$, $|h|\le\ell$. Section 4 establishes that both choices are possible inside a common short interval.

With $u=P/X$ these conditions give
$$
 \frac{\varphi(P+h)}X
 =u R_h\,b_h+O(m/y+\ell/X),
 \tag{4}
$$
where $b_h=1$ except at the center in the second construction, when $b_0=1-1/p$. Indeed $P+h$ has at most $m+2$ prime factors larger than $y$, and their reciprocal sum bounds the product error. The notation $b_h$ here is unrelated to the earlier coefficient $a_*$.

Set $\theta=1+2^{-k}$ for $k\ge1$, and $\theta=1$ for $k=0$. Restrict $u$ to
$$
 \theta+\frac1{4p}<u R_0<\theta+\frac1{2p}.
$$
Here $u-1\gg 2^{-k}$ and $2-u\gg1$, since $u=7/6+O(1/p)$ when $k=0$ and $u=1+2^{-k}+O(1/p)$ otherwise. Thus $P$ lies at least a constant times $X2^{-k}\gg m$ from either block boundary, with $X2^{-k}/m\to\infty$. At the center the two values in (4) are on opposite sides of $\theta$, with distances between $1/(8p)$ and $3/p$ for large $m$. Thus the floors after multiplying by $2^k$ differ by exactly one, with the first larger. When $k\ge1$ the grid numerator $2^k\theta$ is odd, so no coarser floor differs.

For each $0<|h|\le\ell$, remove the points of this $u$-interval where $uR_h$ is in $2^{-k}\mathbb Z$. There is at most one per shift since the interval has length $O(1/p)<2^{-k}$. Take the middle half of a longest remaining interval. This gives an interval $J$ of length $\gg1/(pd)$, throughout which each $uR_h$ is at distance $\gg1/(pd^2)$ from the grid, by the lower bound on $R_h$. This also covers grid points just outside the starting interval. The error in (4) is $o(1/(pd^2))$ since $d=k+\lceil\log_2 m\rceil$. Hence all these shifted floors agree across both constructions for every retained cutoff, provided $P/X\in J$.

## 4. Finding both centers

In $XJ$ each of the two initial progressions, using $M$, $p$ and all primes at most $40d$, has at least $X^{\eta/2}$ members for large $m$. This follows from $M\le X^{1-\eta}$ and the further costs $p$, $(40d)^{40d}$ and $1/|J|$, all $X^{o(1)}$. Denote the number of candidates in one progression by $Z$.

Here is the sieve detail ensuring that the simultaneous exclusions in Section 3 cost less than the available number. The proof uses the relative bounds behind [the joint residue comparison](carry-density.md), because the required pattern itself may have small probability.

For each remaining prime $r\in(40d,y]$, $r\ne p$, forbid $s=2\ell+1$ distinct residues, those giving $r\mid P+h$ for some $|h|\le\ell$. For any list of distinct such primes with a single specified residue at each, the probability on the progression differs from the independent uniform model by at most $1/Z$, by the Chinese remainder theorem. In the independent model the probability of no forbidden hits is
$$
 \Pi=\prod_r(1-s/r)\ge \exp(-O(d\log d))
$$
since $s/r<1/2$ and $\sum_{r\le y,\ r\ {\rm prime}}1/r=O(\log\log y)$.

Group primes in $(y^{2^{-i-1}},y^{2^{-i}}]$ for $i\ge0$, omitting empty groups. There are $O(\log d)$ groups. Write $Y_i$ for the hit count in group $i$. Its expectation in the independent model is $O(d)$ by the reciprocal prime estimate (5) in [the Fourier proof](carry-density.md). Thus $\pi_i=\Pr(Y_i=0)\ge\exp(-O(d))$. Take $b$ the least even integer at least $C d$ for a sufficiently large absolute $C$, and put
$$
 U_i=\sum_{j=0}^b(-1)^j\binom{Y_i}{j},\qquad V_i=\binom{Y_i}{b+1}.
$$
The binomial identity gives $0\le U_i-\mathbf1_{Y_i=0}\le V_i$. Independence bounds $\mathbb E V_i\le (e\,\mathbb E Y_i/(b+1))^{b+1}\le e^{-d}\pi_i$ with this choice of $C$. The expression
$$
 \prod_i U_i-\sum_i V_i\prod_{j\ne i}U_j
$$
is a lower bound for the indicator of no hits by telescoping. Its independent expectation is at least $(1-o(1))\Pi$ by independence of the groups. After expanding, an upper bound on the number of terms with multiplicity is
$$
 (1+\#\{\text{groups}\})\prod_i (b+2)(s y^{2^{-i}})^{b+1}
 \le \exp(C_1d^2)
$$
for an absolute constant $C_1$, since $\sum_i2^{-i}\le2$. Each term transfers with error at most $1/Z$. By decreasing $\delta$ so that $C_1d^2\le(\eta/4)\log X$ eventually, the total error is at most $X^{-\eta/4}=o(\Pi)$. Thus each progression supplies a center.

## 5. The difference on the rational grid

Let $P_1,P_2$ be the centers and $N_i=P_i-m+k-\ell$. Write $S_*$ for the real number in (1). In $2^{N_1}S_*-2^{N_2}S_*$, all upper-part terms through $P_i-\ell$ are integral as in Section 2. For $-\ell<h\le\ell$ all shifted upper-part floors agree at equal offsets except for a difference of one at $h=0$ at the finest cutoff. The weight there is $2^{N_i-P_i+m-k}=2^{-\ell}$. Beyond $P_i+\ell$ the upper-part contribution is $O(2^{k-2\ell})=o(2^{-\ell})$ by bounding each coefficient by a constant times its index. By (3) the bottom contributions also agree up to an integer and $o(2^{-\ell})$. We conclude
$$
 (2^{N_1}-2^{N_2})S_*\equiv a_*\,2^{-\ell}+o(2^{-\ell})\pmod1.
$$
The nonzero integer $a_*$ ranges over a fixed finite set. Thus the right side is nonzero and tends to zero in absolute value. If $S_*$ were rational it would lie on a fixed denominator grid, a contradiction.

The middle positions between the two retained ends still occupy most of the binary expansion of the typical coefficient. The proof does not bound their contribution to the difference in Section 5. That is the missing step for the original series.
