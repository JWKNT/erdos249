# Nonnegative disjoint lists with a square-root cutoff

The [sieve-span construction](paired-sieve-span.md) requires the multiplicity of $\varphi(a/r)$ to be a fixed function of $r$. We allow the multiplicity to depend on $a$ and on divisibility at **one neighboring integer**. This gives a nonnegative version with the same length as the signed construction and a smaller cutoff in the disjoint case. The price is that some multiplicities grow, the complementary divisor can be even and the coefficient rule uses the adjacent slot. The result is a reduction in the arguments needed to evaluate the lists. It gives no cancellation estimate for the remaining phases.

## 1. Result

Use the strict odd pair, $X,m,G$, shifts $s_i$, signs $\lambda_i$, $n$ and $j$ of [the earlier test](paired-sieve-span.md#1-results), with the disjoint construction specified below. Put $a_i=3(n+s_i)-3+j$. There exists a single rule
$$
 U(a)=\sum_{\substack{f\mid a\\ 2\le f\le 2\sqrt X}} M_f(a)\varphi(f)
$$
on the required slots with the following properties.

* Each $M_f(a)$ is a nonnegative integer, independent of the offset in a list. Every $f$ used is a nontrivial proper divisor of $a$.
* The multiplicative stripping uses primes $p=O(m)$. The remainders use divisors $p-1$ with $p\le 2\sqrt X$. The rule uses integer arithmetic and divisibility, including $w-1$ for residual inputs $w$ that may themselves be large primes. Only a sum of remainders is needed at $a+1$.
* Uniformly on these slots, $U(a)\le X^{1/2+o(1)}$ and $M_f(a)\le X^{1/2+o(1)}/f$. Only factors $f\ll\sqrt{X/m}$ need a large reserve of positive copies.
* All lists, including their one extra slot for the coefficient rule, can be disjoint. The physical positions, signs and odd pairing of the original strict return are unchanged.

With $L=(3/2+o(1))m$, use the test
$$
 \left\|\sum_i\lambda_i\sum_{h=1}^L 2^{-h}
           (U(a_i+G+h)-U(a_i+h))\right\|>1/4.                 \tag{1}
$$
For all large scales a success forces a [forbidden output](five-weights.md) at one of the original translated starts during $n+s_i,\ldots,n+s_i+m+2$. Under irrationality there are unbounded integer scales where every admissible choice of the shifts and signs below succeeds at some $n,j$ with distance at least $1/3-o(1)$. No success at unbounded scales is proved here.

## 2. A signed sieve and a periodic reserve

Take
$$
 K=\lfloor 10^{-6}X/m\rfloor,\qquad
 Y=\lfloor c\sqrt K\rfloor,\qquad R=\lceil 4X/Y\rceil,
 \qquad u=\lceil R/Y\rceil,\qquad D=\lfloor 2\sqrt X\rfloor
$$
for a sufficiently small fixed $c>0$. Thus $u=O(m)$ and $\sqrt R<Y<D<R$ eventually. Use the signed sieve
$$
 C(r)=\mathbf1_{2\nmid r}\sum_{\substack{e\mid r\\ e\le Y}}\mu(e),\qquad
 V(a)=\sum_{\substack{r\mid a\\1<r<a}} C(r)\varphi(a/r).
$$
For every nonzero summand with $a\le4X$ we have $r>Y$ and $2\le d=a/r\le R$. Fix any explicit bound $T=X^{o(1)}$ for the divisor count through $4X$. For instance one may use
$$
 T=(2m+1)^{\lceil\sqrt m\rceil}\,2^{\lceil4m/\log_2 m\rceil}
$$
for large $m$, separating primes at $\sqrt m$ and bounding the number of larger factors with multiplicity. Add a reserve
$$
 H_f=\lceil 8RT^2/f\rceil,\qquad
 A(a)=\sum_{\substack{2\le f\le Y\\ f\mid a}} H_f\varphi(f).
$$
For some signed even integers $t(a)$ supported on odd $Y+2\le a\le 4X$, we will obtain the identity
$$
             U(a)=V(a)+A(a)+t(a)-t(a+1)/2 .                    \tag{2}
$$
Use the right side as definition outside $Y+2\le a\le 4X$. The last two terms have weighted sum zero over all $a\ge1$ since $t(1)=0$. In particular the adjacent correction does not increase the cost of clearing denominators.

## 3. The coefficient algorithm

Begin with $H_f$ copies at each $f\mid a$ through $Y$, $f\ge2$. Process each signed copy of $\varphi(d)$ in $V(a)$ separately. There are at most $T^2$ copies in all. We describe the coefficient changes by equalities, with subtractions always covered by the reserves.

Keep every term $\sigma\varphi(d)$, $\sigma=\pm1$, when $d\le Y$, and keep positive terms also when $Y<d\le D$. For other terms start with $w=d$, $b=1$. While $w>Y$ and $p\mid w$ for some prime $p\le u$, divide $w$ by the least such prime and multiply $b$ by $p$ if the new $w$ is still divisible by $p$, by $p-1$ otherwise. Thus
$$
              \varphi(d)=b\varphi(w),\qquad b\le d/w.
$$
This takes only small prime tests. At termination $w>Y/u>1$ and $b\le u^2$. If $w\le Y$, add $\sigma b$ copies at $w$. Otherwise all nontrivial proper divisors of $w$ are at most $R/u\le Y$. Use
$$
 \sigma b\varphi(w)=k-\sigma b
        \sum_{\substack{e\mid w\\1<e<w}}\varphi(e),
              \qquad k=\sigma b(w-1).                          \tag{3}
$$
Add the copies specified by the sum. We have $|k|\le R$.

For even $a$, enter $k$ copies at $f=2$. For odd $a$, choose the smallest prime $p\mid r$, where $r=a/d$ is the original complementary divisor of this term. It satisfies
$$
        p\le Y\quad(\sigma=-1),\qquad p\le D\quad(\sigma=1).
$$
Indeed a negative term has composite $r$ because $C(r)=1$ for every prime $r>Y$. Here $d>Y$, so $r\le R$ and $p\le\sqrt R$. A positive term remaining at (3) has $d>D$, so $r<2\sqrt X$. In both cases $p$ is odd. Divide
$$
        |k|=q(p-1)+v,\qquad 0\le v<p-1 .
$$
Since $w$ is odd, $v$ is even. Enter $\sigma q$ copies at $p$ and add $-\sigma v$ to $t(a)$, beginning with $t(a)=0$. This replaces $k$ by $\sigma q\varphi(p)=k-\sigma v$. Finally at each even $a$ add $-t(a+1)/2$ copies at $f=2$. This proves (2). In particular there is no encoding of an unknown totient in the correction. Each remainder comes from division of the explicit integer $b(w-1)$ by $p-1$.

All subtractions use $f\le Y$. For one signed copy, the number of copies charged at any such $f$ is at most $4R/f$ in absolute value. Indeed $b\le R/w\le R/f$ at all divisors of $w$ in use, $q\le R/(p-1)\le2R/p$, and $|k|\le R$ at $f=2$. The final adjustment costs at most $DT^2/2$ copies there, since $|t(a+1)|\le DT^2$. The reserves suffice. The same estimates, counting retained terms and reserves, give $M_f(a)\ll RT^2/f$ for every $f$ and $U(a)\ll RT^3$. This proves the claimed size bounds. On the lists $a>D$, so no endpoint is used.

## 4. Denominators and truncation

Let $c_e=\mu(e)$, $c_{2e}=-\mu(e)$ for odd $e\le Y$, zero elsewhere. The [generating identity](paired-sieve-span.md#2-what-must-be-canceled) and (2) give
$$
 \sum_{a\ge1}2^{-a}U(a)=
   \sum_e\frac{c_e}{(2^e-1)^2}
   +\sum_{f=2}^Y\frac{H_f\varphi(f)}{2^f-1}-S+1/2.
$$
The product of the denominators of the two finite sums has $O(Y^2)$ bits and hence fewer than $K-1$ for our choice of $c$. Apply the [disjoint subset construction](paired-sieve-span.md#3-choosing-translates) with that product. Thus $W=\sum_i\lambda_i2^{3s_i}\ne0$ clears both finite sums, $s_i\le8\cdot10^{-6}X$ and the intervals of up to $3m$ slots remain disjoint.

Take
$$
 L=\left\lceil m+\log_2 K-\log_2 Y +m/\sqrt{\ln m}\right\rceil .
$$
The cost of the tails after $L$ through $4X$ is $O(2^{-L}KRT^3)=o(1)$. All further terms have offsets $\gg X$ and polynomial size, so their weighted contribution is negligible. Dropping integer prefixes, (1) therefore measures
$$
              -2^{3n-3+j}(2^G-1)W S+o(1)\pmod1.
$$
The [original phase argument](paired-sieve-span.md#4-the-actual-phase) proves both implications since the same bounds on $W$, lengths of the scan and number of shifts apply. This construction retains signed coefficients between translated trials. Its nonnegative multiplicities **inside** each list fall outside the fixed-$C(r)$ class in the denominator lower bound.

## 5. Checking the conversion

Run `python3 -B experiments/paired_local_sieve.py` for a [finite check](experiments/paired_local_sieve.py) with $X=2048$, $Y=32$, $R=256$, $D=90$, $u=8$ and the exact maximum divisor count $T=64$. These finite parameters illustrate the conversion alone. Every branch occurs. The script checks all 8,102 inputs $D<a\le4X$ against (2) with an independent totient sieve and verifies nonnegativity, the argument cutoff and the multiplicity bounds. There are 257 nonzero corrections at even inputs. This calculation does not test (1).

## 6. A shorter version of (1)

For fixed $1/3\le\theta<1/2$ take $Y=\lceil 2X^\theta\rceil$, $K=\lceil 10Y^2\rceil$ and keep the other formulas. Then $\sqrt R<Y$ and $u<Y$, so every stripping step still leaves $w>1$. The finite denominator has fewer than $K-1$ bits since $6\sum_{e\le Y}e+\sum_{f\le Y}f< K-1$. Also $Km=o(X)$, so the same disjoint shift selection fits. This gives $O(X^{2\theta})$ translated comparisons and $L=(1+\theta+o(1))m$, down to $4m/3+o(m)$ at $\theta=1/3$. The cutoff $D$ is unchanged. The tradeoff is that the stripping now uses primes through $O(X^{1-2\theta})$ and the bound for $U(a)$ grows to $X^{1-\theta+o(1)}$.

## 7. Direct reencoding of the disjoint cosine statistic

For the original [positive lists](paired-disjoint.md#1-the-statistic) one can also keep the exact lengths, disjoint intervals and phases modulo one using only nonnegative multiples of $\varphi(f)$ at $2\le f\le D$. Here the saving is formal. The rule uses the prime formula $w-1=\varphi(w)$ directly in the coefficients for large primes $w>D$, and can use products of many prime factors. It does not give a new bound for the cosine statistic. Sections 2–4 instead keep a uniform rule across list endpoints and bound the sizes of the resulting slot values.

At an input $a\le4X$ consider a summand $\varphi(d)$ with $d>D$. If $d$ is composite and has a prime factor $w>D$, write $d=ws$. Then $2\le s\le D$, $w\nmid s$ and we use $w-1$ copies of $\varphi(s)$. For other composite $d$, strip smallest primes as in Section 3 until the argument is at most $D$. All primes of $d$ are at most $D$, so each argument before stripping is composite and the final divisor exceeds one.

The only remaining case is a prime $d>D$, with at most one such $d$ per input. Its complementary divisor $r=a/d$ is odd, $1<r\le D$, hence $a$ is odd. With $p$ the smallest prime of $r$, write
$$
                    d-1=q(p-1)+v,\qquad 0\le v<p-1 .
$$
Use $q$ copies of $\varphi(p)$ and move the even remainder $v$ to $v/2$ copies of $\varphi(2)$ at the preceding even slot of the same list. This preserves the weighted sum exactly by the ratio of consecutive weights. At the first slot simply drop the remainder, since it contributes the integer $v/2$. No transfer from beyond the list is included. Thus every list agrees modulo one, preserving both cosine references and the centered differences at length $m$.
