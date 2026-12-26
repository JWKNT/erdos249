# A Gaussian upper bound through the large-value range

Use $A=A_M$ and $E=E_M$ from [the alternating estimates](paired-alternating.md#1-statement), with $t$ uniform on $I$. Put $B=\ln m$, $\sigma=(mB)^{-1/2}$ and $J=m/B$.

**Theorem.** Uniformly for all the operators there and $1\le\lambda\le\sqrt J$,
$$
                \Pr(|E|\ge\lambda\sigma)\ll \exp(-c\lambda^2)       \tag{1}
$$
for an absolute $c>0$. In particular at threshold $a/B$ for fixed $a>0$, the probability is at most $\exp(-c_a m/B)$ at large scales. This upper bound for the omitted tails is unconditional. Rationality would give it for the actual labels $A$ too. At suitable lengths [the actual labels](paired-alternating-large.md) give a matching lower bound $\exp(-C_a m/B)$ at a sufficiently small constant times $1/B$. Thus counting those large values at the known rate does not separate the two alternatives.

The point is to compare moments with independent residues to an order that depends on the divisor size. Products made up of many primes close to $m$ have a small total reciprocal weight. This compensates for the lower moments available at larger divisors.

## 1. A sum with bounded signed counts

As in [the transfer proof](paired-alternating-transfer.md#2-a-shorter-divisor-sum), truncate at $R=X^{1/32}$. The error in root mean square is $O(X^{-1/65})$. For the truncated part use the sums
$$
 B(u)=\sum_{\substack{1<d\le R\\(d,U)=1}}\frac{\mu(d)}d W_d(u),
 \qquad W_d(u)=\mathcal W_r\mathbf1_{d\mid u+6Hr},
 \qquad U=\Pi p_* .
$$
The argument $u$ is $t$ plus a fixed shift. The letter $B$ without an argument always denotes $\ln m$. As before, $|W_d|\le1$, and the cost of removing $6Hr/2^m$ from the linear prefactors is $O((HN/X)\ln X)=o(\sigma)$ pointwise. The remaining multipliers of the sums $B(u)$ are bounded by $4\cdot 2^{-h}$ at each of four shifts for $1\le h\le m$.

We prove
$$
         \Pr(|B(u)|>C\lambda\sigma)\ll e^{-c\lambda^2}
                         \qquad(1\le\lambda\le\sqrt J).           \tag{2}
$$
Use bands $m^s<d\le\min(m^{s+1},R)$ for $s\ge1$, and $1<d\le m$ for $s=0$. Put $k_s$ equal to the largest even integer at most
$$
                  \frac{\ln X}{4(s+1)B}.
$$
For a nonempty band, $k_s\asymp J/(s+1)$ and $k_s\ge 2$ for large $m$. The complete model samples $u$ independently and uniformly modulo the primes in the sum. For any subsum of the band, and any even $2\le k\le k_s$, its $k$th moment differs from the model moment by at most
$$
             O\left(X^{-3/4}(1+(s+1)B)^k\right).
$$
Indeed each product has period at most $m^{(s+1)k}$ and magnitude at most one before inserting the reciprocal weights. After division by $(\sigma/(s+1)^2)^k$ this error is $O(X^{-1/2})$ uniformly. The logarithm of the loss is at most $k(B/2+3\ln(s+1)+O(\ln B))\le (1/8+o(1))\ln X$.

## 2. The part containing many small primes

Write each squarefree $d=bc$ with primes of $b$ at most $m^2$ and primes of $c$ above $m^2$. Let $Y_s$ be the sum for $b\ge c$ in band $s$. For $s\le32$ take instead the whole band in $Y_s$.

In the complete model $\mathbb E Y_s=0$ since the weights of $\mathcal W_r$ sum to zero and each individual divisibility test has mean $1/d$. Changing the residue at a single prime $p>P$ changes $Y_s$ by at most
$$
                 C_0 e^{-2s}/p                                    \tag{3}
$$
with an absolute $C_0$. For bounded $s$ this follows by summing $2/d$ over all multiples of $p$ in the band and using $\prod_{P<l\le m^{s+1}}(1+1/l)\ll s+1$ over primes $l$. For $s>32$ the factor $b$ is at least $\sqrt d>m^{s/2}$, so $d/p$ contains at least $\lfloor s/4\rfloor-1$ primes in $(P,m^2]$. The reciprocal sum of the primes in that range is bounded absolutely. In the preceding product bound, insert a factor $\exp(12)$ on every selected prime in this range. This increases the product by at most a fixed constant, and allows the saving $\exp(-12(\lfloor s/4\rfloor-1))$, proving (3).

Since $\sum_{p>P}p^{-2}\ll\sigma^2$, the even moments in the model satisfy
$$
                  \mathbb E |Y_s|^k
                      \le (C_1 e^{-2s}\sqrt k\,\sigma)^k.         \tag{4}
$$
Indeed reveal the independent residues successively. The increments of the conditional mean are centered conditionally and lie in intervals of lengths at most (3). Their conditional log moment generating functions at $z$ are bounded by $z^2$ times the squared length divided by eight, by the variance bound under exponential tilting. Iteration gives a Gaussian tail bound and integration gives (4).

Take $k=\min(k_s,2\lceil\lambda^2\rceil)$. For sufficiently large absolute $C_2$, Markov's inequality, (4) and Section 1 give
$$
 \Pr\big(|Y_s|> C_2\lambda\sigma/(s+1)^2\big)
       \le e^{-k(s+1)}+O(X^{-1/2})
       \ll e^{-c(\lambda^2+s)}+X^{-1/2}
$$
on $I$. Here $k\le4\lambda^2$ and $k(s+1)\gg\lambda^2+s$ since $\lambda^2\le J$ and $s\ll J$.

## 3. Products with a large part above $m^2$

For the remaining sum $Z_s$ in a band with $s>32$ we have $c>\sqrt d>m^{s/2}$. Take $k=k_s$. In the complete model the same [single-prime averaging argument](paired-alternating-transfer.md#4-high-moments-for-the-remaining-divisors) gives
$$
 \mathbb E |Z_s|^k\le
 m^{-sk/16}\prod_{P<p\le m^2}(1+1/p)^k
 \prod_{p>m^2}\left(1+\frac{k}{p^{15/8}}
              +\sum_{l=2}^k\binom{k}{l}p^{-7l/8}\right).
$$
Indeed insert $c^{1/8}m^{-s/16}\ge1$ for each factor. A prime above $m^2$ appearing in a single factor gives an extra $1/p$ upon averaging. All remaining signed counts are bounded by one. The logarithm of the products is $O(k)+O(k^2m^{-3/2})=O(k)$, since $k\ll m$.

At threshold $\sigma/(s+1)^2$, the logarithm of the model moment bound after division by the threshold to power $k$ is at most
$$
            k\left(-sB/16+B/2+2\ln(s+1)+O(\ln B)\right)
                          \le -ksB/32
$$
for all large $m$, uniformly for $s>32$. Since $ksB\gg\ln X$, Section 1 gives a power saving in the exceptional probability. Summing over the bands, including the bounds for $Y_s$, proves (2).

## 4. Returning to the tails and labels

Apply (2) at $\min(h\lambda,\sqrt J)$ for the four shifts at each $h$. The total exceptional probability is
$$
 \ll \sum_{h\ge1}e^{-ch^2\lambda^2}+m e^{-cJ}
                       \ll e^{-c'\lambda^2}.
$$
The weighted total outside this exception is $O(\lambda\sigma)$ by $\sum h2^{-h}=2$. The discarded error in Section 1 exceeds $\sigma$ with probability $O(X^{-1/33})$. Adjusting constants and using the trivial bound for bounded $\lambda$ gives (1).

For the [mean-square comparison](paired-alternating-transfer.md#1-doubling-and-the-cross-term), this also gives
$$
 \big|\mathbb E A^2-\mathbb E E^2-\mathbb E(A-E)^2\big|
 \ll \frac{\mathbb E(A-E)^2}B+\exp(-c' m/B).
$$
Use the same argument with threshold $1/B$ and $|E|\ll m$. Compared with the fixed-tolerance result, the relative error now tends to zero, with a weaker additive error.
