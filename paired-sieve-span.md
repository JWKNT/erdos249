# Short lists at a power-sized divisor cutoff

The [disjoint arithmetic progression](paired-disjoint.md) uses a complete sieve and two differences. We can lower the cutoff on the totient arguments further by using more translated lists. The translation weights can all belong to $\{-1,0,1\}$. There is a cost to requiring nonnegative multiplicities inside the lists. We determine its order for the class of sieves below.

## 1. Results

Write $X$ for an integer scale and $m=\lfloor\log_2 X\rfloor+1$. Keep one [strict pair](paired-one.md#1-the-test) with $G=3g$, $Q_X\mid g$, $4\mid g$, $G\ge m^{1.08}$ and $G\le .075X$. The same positions give the odd pairing at the original depth and the same strict drop and recovery. In each comparison take a difference of two lists, each of length $L$, with the original two signs. Each list uses sums of $\varphi(d)$ over **nontrivial proper divisors** $d$ of the argument. The four choices below give tests equivalent to irrationality at unbounded integer scales.

| Multiplicities inside a list | Require all intervals disjoint | Largest queried $d$, upper bound | $L/m$ |
|---|---|---|---|
| Nonnegative | Yes | $O(X^{3/4}/m^{1/4})$ | $7/4+o(1)$ |
| Nonnegative | No | $O(X^{3/4}/\sqrt m)$ | $7/4+o(1)$ |
| Signed | Yes | $O(\sqrt{Xm})$ | $3/2+o(1)$ |
| Signed | No | $O(\sqrt X)$ | $3/2+o(1)$ |

These bounds concern the test once the strict pair is fixed. Verifying a pair and reading the original outputs can use larger arguments. The number of translated comparisons can be large. For smaller savings one can take far fewer comparisons, as described below.

Use a finitely supported sequence $c_d\in\{-1,0,1\}$, $c_1=1$, and set
$$
 C(r)=\sum_{d\mid r}c_d,\qquad
 V(a)=\sum_{\substack{r\mid a\\1<r<a}} C(r)\varphi(a/r).
$$
We impose $C(r)=0$ for $1<r\le Y$ and for all even $r$. Thus each totient argument is below $4X/Y$ in our windows, and its odd part is a proper divisor of the original odd part. There is no divisor-one correction. In the first two rows $C(r)\ge0$ for every $r$.

For fixed $X$ select shifts $s_i\ge0$ divisible by four, and signs $\lambda_i=\pm1$ as in Section 3. Make this selection just once, independently of $n,j$. Take $4\mid n$ in $[.852X,.878X]$ and $0\le j\le11$. Put $a_i=3(n+s_i)-3+j$. The test is
$$
 \left\|\sum_i\lambda_i\sum_{h=1}^{L}2^{-h}
        \big(V(a_i+G+h)-V(a_i+h)\big)\right\|>1/4.              \tag{1}
$$
For all sufficiently large scales a success forces one of the [five forbidden-output tests](five-weights.md#1-test-on-the-same-two-positions) to hit between $n+s_i$ and $n+s_i+m+2$ for some $i$. Under irrationality there are unbounded scales where every admissible selection has a success, in fact with distance at least $1/3-o(1)$ for some $n,j$. In particular the signs for combining trials do not change the physical pair. We have no proof of these successes at unbounded scales without assuming irrationality.

## 2. What must be canceled

Let $S=\sum_{a\ge1}2^{-a}\varphi(a)$. The useful rational number here has a particularly simple form,
$$
 B_c=\sum_d\frac{c_d}{(2^d-1)^2},\qquad
           \sum_{a\ge1}2^{-a}V(a)=B_c-S+1/2.                  \tag{2}
$$
Indeed $\sum_{r\mid a}C(r)\varphi(a/r)=\sum_{d\mid a}c_d a/d$ by the totient divisor identity. Subtracting $\varphi(a)$ and $C(a)$ removes the endpoints, with one unit restored at $a=1$. The difference of the contributions from $a/d$ and one on multiples of $d$ is $\sum_{k\ge1}(k-1)2^{-dk}=1/(2^d-1)^2$.

Use the odd common denominator $\Lambda=\prod_{d:c_d\ne0}(2^d-1)^2$. The following costs in bits suffice:
$$
      \log_2\Lambda\ll
      \begin{cases}
           Y^4/(\ln Y)^2 &\text{nonnegative},\\
           Y^2 &\text{signed}.
      \end{cases}                                              \tag{3}
$$
For the signed choice simply take
$$
             C(r)=\mathbf1_{2\nmid r}
                      \sum_{\substack{d\mid r\\d\le Y}}\mu(d).
$$
Equivalently, for each odd $d\le Y$ set $c_d=\mu(d)$ and $c_{2d}=-\mu(d)$. All other coefficients vanish. This has the required zeros and $\log_2\Lambda\le6\sum_{d\le Y}d$.

For the nonnegative choice use the [truncated tree](paired-rough.md#3-a-nonnegative-truncated-sieve) on the odd primes through $Y$. Expand in decreasing order of primes and remove a whole subtree as soon as its product is above $Y$ at odd depth. Each removed subtree has nonpositive sum, namely minus the indicator of divisibility by its product times the indicator of avoiding all smaller odd primes in the expansion. The retained sum is therefore nonnegative. No term dividing $r\le Y$ was removed. Multiply the result by $\mathbf1_{2\nmid r}$ as before.

Each retained odd-depth product is at most $Y$. At even depth at least four the last prime is at most $Y^{1/3}$ since its parent contains at least three larger primes with product at most $Y$. Hence all odd products above $Y^{4/3}$ are products of two primes through $Y$. The sum of the retained odd products is
$$
               O(Y^{8/3})+O((Y\pi(Y))^2)=O(Y^4/(\ln Y)^2).
$$
The coefficients have magnitude at most one. Including doubles of the odd products and using $\log_2(2^d-1)\le d$ proves (3).

## 3. Choosing translates

For the disjoint case allow $K=\lfloor10^{-6}X/m\rfloor$ candidate shifts, and for the overlapping case $K=\lfloor10^{-6}X\rfloor$. Choose an integer $Y$ by rounding down
$$
      c K^{1/4}\sqrt{\ln K}\quad\text{or}\quad c\sqrt K
$$
in the nonnegative or signed case respectively, with $c>0$ a sufficiently small absolute constant. By (3) we can ensure $\log_2\Lambda<K-1$ for large $X$. Choose
$$
             L=\left\lceil m+\log_2 K-\log_2 Y+
                              \frac m{\sqrt{\ln m}}\right\rceil .
$$
This gives the four rows of Section 1, and $L<3m$ eventually.

In the overlapping case use $s_i=4i$, $0\le i<K$. For disjoint lists choose $K$ indices from $0\le i<2K$ and use $s_i=4mi$. Forbid a positive index difference $v$ if $|12mv-G|\le3m$. At most one $v$ is forbidden, so a greedy selection in increasing order works, losing at most one later index per selected index. This guarantees disjointness between the two sides of all distinct trials. Within a trial use $G>3m$. In either case $s_{\max}\le 8\cdot10^{-6}X$ and all required readings fit in the scan.

Pigeonhole the $2^K$ subset sums of $2^{3s_i}$ modulo $\Lambda$. Subtract two distinct subsets with equal residue and discard the common indices, giving
$$
             W=\sum_i\lambda_i 2^{3s_i}\ne0,\qquad \Lambda\mid W .
$$
Nonvanishing follows from binary uniqueness over the integers. This is an existence argument and could be expensive to implement. It uses equality of weighted sums modulo one denominator. Matching counts and first moments separately in every residue class is unnecessary.

One can reduce the support drastically for smaller $Y$. For example take candidates as in the disjoint case and any $Y\to\infty$ with $\log_2\Lambda=X^{o(1)}$. Among subsets of a single size $t=\lceil 3(1+\log_2\Lambda)/m\rceil$ there are at least $(K/t)^t>\Lambda$ choices for large $X$. Thus at most $2t$ shifts suffice. We can replace $K$ by the support size in the **length formula** in this version, retaining $L=m+o(m)$ when $Y=X^{o(1)}$. In particular $Y=\lfloor m^2\rfloor$ in the nonnegative case takes $O(m^7/(\ln m)^2)$ translated comparisons, with arguments below $4X/Y$.

## 4. The actual phase

Extend the weighted sum in (1) to infinite lists. Its residue modulo one is precisely
$$
    2^{3n-3+j}(2^G-1)W(B_c-S+1/2)
                   \equiv -2^{3n-3+j}(2^G-1)W S\pmod1.         \tag{4}
$$
All dropped prefixes are integers. For $a\le4X$ we have the uniform bound $|V(a)|\le (4X/Y)\tau(a)^2$, since every $C(r)$ has magnitude at most $\tau(a)$ and $\varphi(a/r)\le a/r$. Also $\tau(a)\le 2^{O(m/\ln m)}$. Indeed the primes through $\sqrt m$ cost at most $(m+4)^{\sqrt m}$ in the divisor count. The larger primes have $O(m/\ln m)$ factors with multiplicity, each costing at most two per occurrence. Even after summing over $K$ trials the tail through $a\le4X$ costs at most
$$
               O(K X\,2^{-L+O(m/\ln m)}/Y)=o(1).
$$
Beyond that range the offsets are $\gg X$ and the trivial polynomial bound on $V$ suffices.

If the indicated readings all avoid then the [local implication](paired-one.md#2-why-the-affine-terms-disappear) gives $\|2^{3(n+s_i)-3}(2^G-1)S\|\le(14/1024)8^{-m}$ for each $i$. Thus (4) has norm $O(2^{11}K8^{-m})=o(1)$. This proves the finite implication for large scales.

For the converse set $Q=(2^G-1)|W|$. Its bit length is at most $G+3s_{\max}+O(1)\le.0751X$ for large $X$. If at each sufficiently large scale some selection gave norms below $1/3$ throughout (4), the [adjacent-scale argument](paired-disjoint.md#5-why-the-test-is-also-necessary-for-irrationality) applies unchanged. The exponent interval has length $.078X+O(1)$, so the approximants agree eventually and $S$ is rational. This proves the claims.

## 5. The cost of nonnegative multiplicities

For any finitely supported $c_d\in\{-1,0,1\}$ satisfying $c_1=1$ and $C(r)=0$ for $1<r\le Y$, even the **reduced** denominator satisfies
$$
 \log_2\operatorname{den}(B_c)\gg
   \begin{cases}
     Y^4/(\ln Y)^2 &\text{if }C(r)\ge0\text{ for all }r,\\
     Y^2 &\text{without a sign restriction}.
   \end{cases}                                                  \tag{5}
$$
Evenness restrictions are unnecessary here. To prove this, call an index $d$ maximal if $c_d\ne0$ and no proper multiple of $d$ is supported. For each maximal $d$, the [full prime powers of order $d$](mersenne-denominator.md#1-cancellation-at-each-order) in $2^d-1$ have product $H_d$ with $\log_2 H_d=\varphi(d)+O(\ln(2d))$. The factors at different orders are coprime. Each $H_d^2$ divides the reduced denominator because $c_d=\pm1$ and no other summand has a denominator divisible by one of those primes. For large $d$ the error is negligible compared with $\varphi(d)$, for example by $\varphi(d)\ge\sqrt{d/2}$ from the prime powers.

For any set of supported indices $r\in[R/4,R]$, assign each $r$ to one maximal multiple $d$. Its total assigned totient weight at $d$ is $O(\varphi(d))$. Indeed $\varphi(r)\varphi(d/r)\le\varphi(d)$, and
$$
                   \sum_{d/R\le l\le4d/R}\frac1{\varphi(l)}\ll1 .
$$
For the last estimate use $\sum_{l\le T}l/\varphi(l)\ll T$ by expanding $l/\varphi(l)=\sum_{e\mid l}\mu^2(e)/\varphi(e)$ and using convergence of $\prod_p(1+1/(p(p-1)))$. Here $d/R\ge1/4$. We may therefore count the sum of $\varphi(r)$ in any such band as a lower bound up to a constant.

In the signed case Möbius inversion forces $c_r=\mu(r)$ through $Y$. Take all squarefree $r\in[Y/2,Y]$. There are $\gg Y$ by excluding multiples of squares, and their totient sum is $\gg Y^2$ by Cauchy–Schwarz and the preceding bound for $\sum r/\varphi(r)$. In the nonnegative case take distinct primes $p,q$ in $(Y/2,Y]$. Then
$$
                    C(pq)=1-1-1+c_{pq}\ge0,
$$
so every such $pq$ is supported. There are $\gg Y^2/(\ln Y)^2$ distinct products, with totients $\gg Y^2$. Applying the band bound with $R=Y^2$ proves (5).

In particular, if the rational part in (4) is cleared exactly using a nonzero multiplier of $O(X)$ bits, the respective limits on $Y$ are $O(X^{1/4}\sqrt{\ln X})$ and $O(\sqrt X)$. The overlapping versions attain both orders. This restriction is specific to these bounded coefficients and exact denominator clearing. It gives no general upper bound on savings from different identities or approximate cancellation.

## 6. Explicit shifts without a subset search

There is a direct construction at intermediate cutoffs. For instance take the nonnegative sieve and
$$
                 m\le Y\le m^{3/2-\epsilon},\qquad 0<\epsilon<1/2.
$$
We can realize $W$ with $2^k$ signed shifts where $k=O((Y/m)^2)$ and $L=m+O(k+\ln m)$. All intervals can be disjoint. At $Y=m\sqrt{\ln m}$ this uses polynomially many shifts in $m$ and lengths $m+O(\ln m)$.

To see this, take the prime $p_*$ from [the disjoint construction](paired-disjoint.md#2-disjointness-and-exact-cancellation). Put all primes through $.01m$ into a common set. Partition the larger primes through $Y$ greedily into $O(Y/m)$ batches, each of logarithmic mass at most $.01m$. This is possible by the prime number theorem since each prime costs $O(\ln m)$ in logarithmic mass. Each supported $d$ is squarefree, is at most $2Y^2$ and has at most two prime factors outside the common set. Indeed three such factors would have product above $2Y^2$ for large $m$.

For each unordered pair of batches, allowing repetition, make two copies of a step requirement. The step must be a multiple of four, of $p_*$, of all common primes and of all primes in those batches. The least such step is below $X^{.1}$ eventually. Order the requirements arbitrarily and for each choose a permitted step $H_i$ strictly larger than the sum of all previous steps, using the smallest such multiple. There are $k=O((Y/m)^2)=o(m)$ steps and their total is at most $2^k X^{.1}=o(X)$. Take
$$
                    W=\prod_{i=1}^k(2^{3H_i}-1).
$$
Expansion gives distinct shifts at all subset sums with signs $\pm1$. They are multiples of $p_*$, so disjointness follows as in the linked construction. For each supported $d$, two steps are divisible by $d$. Thus $(2^d-1)^2\mid W$ for that $d$. Here we only need $WB_c$ integral, which follows term by term. We need not have $\Lambda\mid W$ for the product denominator used in Section 3.

The argument of Section 4 applies with these shifts. For the length bound we can use $L=m+k+\lceil 3\log_2 m\rceil$ since $V(a)\le a\sum_{d\le2Y^2}1/d=O(a\ln m)$ by the divisor identity and nonnegativity. This makes the total omitted contribution $o(1)$.

### A finite example with four steps

The [integer verifier](experiments/paired_sieve_span.py) uses the strict pair at $m=23$, $X=2^{22}$, $G=3684$ with $Y=17$ and $L=36$. Take
$$
               H_i=20020,\ 26180,\ 30940,\ 48620.
$$
All 16 subset sums are distinct. Each of the 44 supported indices $d$ divides at least two of the $3H_i$, and the minimum distance between the 32 interval starts is 3336. Here the odd terms retained in the expansion are one, individual odd primes through 17 and products of two distinct such primes. At an odd input with $z$ distinct prime factors through 17 the multiplicity is $1-z+\binom z2\ge0$.

For this finite illustration take $n=3565160$ near the left edge of the full scan. Every translated reading through $m+2$ further times fits. Five of the twelve offsets satisfy (1). The largest distance is
$$
             \frac{30911907880}{68719476736}\quad(j=10).
$$
Avoidance would give at most $8858370049/68719476736$. Indeed $0\le V(a)\le44a$, giving at most $16\cdot44\cdot3X$ units of $2^{-36}$ in the omitted tail. The phase error costs less than one more unit. Separate direct readings verify a hit at all 16 translated starts within the allowed time. Run `python3 -B experiments/paired_sieve_span.py` to check the divisor sums, support, cancellation factors, original pairing, separations, distances and direct readings.
