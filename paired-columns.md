# Holding all but one prime fixed in the proper-divisor test

What size of bias can one always produce by choosing the weights? For a version of the [large-divisor sum](paired-power.md) we get **matching exponents**. The elementary lower bound is the square-root size in the number of possible values of one prime. A gain of any fixed power over that baseline at unbounded scales would prove irrationality.

There is also a different test involving just **four starts** from a single column below. At every sufficiently large scale there are many nontrivial quadruples on which avoidance requires the signed sum of the four measurements to be close to an integer. In this direction one wants to find a single failure of alignment.

## 1. The sample and the bounds

Use the [notation, gap and observation $V$](paired-power.md#1-the-remaining-sum), with the following changes.

* Use $\lambda=m^{-.10}$ and $Y=m^{.70}$. Use $h=\lceil8\log_2 m\rceil$ and fix $0<\epsilon<1/4$ in the formula for $B_i$. Thus $K\asymp m^{.40}$. The sample $\mathcal S$ still forces the reading four in the retained bands.
* Keep the four prime intervals for $p,q,u,w$. Require a fifth prime in $(H,2H]$ with $H=X^\alpha$, where $\alpha>0$ is a sufficiently small fixed constant. Use the largest prime $t$ in this interval, requiring it to occur simply, just as for the other four primes. Put
$$
            z=3n+\ell=t x,\qquad x=pqus,\qquad s=w s_0 .
$$
Denote this sample of starts by $\mathcal T_5$ and its size by $N$. Keep the same definition of a hit during $n,\ldots,n+m+2$, with $E$ now its fraction on $\mathcal T_5$. In particular these are full readings on the original signed positions, preserving the odd pairing at the initial depth.

Each $x$ determines $p,q,u,s$ uniquely. View $x$ as a column and $t$ as its row. Sum only over occupied entries $(t,x)$, writing $V_t(x)=V((tx-\ell)/3)$, and let $N_x$ count the entries in column $x$. We have
$$
        N=X^{1-o(1)},\qquad
        \#\{x:N_x>0\}\ll X/H,\qquad N_x\le 2H .
$$
Fix $1\le |v|\le 2^{h/2}$ integral. For any complex numbers $A(t,q,u,s)$ of modulus one, consider the normalized second moment
$$
 \mathcal M(A)=\frac1N\sum_x
        \left|\sum_t A(t,q,u,s)e(v V_t(x))\right|^2.
$$
The weights can see everything in the column label except $p$.

**Theorem.** For some $\rho>0$ and all sufficiently small fixed $\alpha>0$,
$$
                 |\mathcal M(A)-1|\le X^{-\rho}+8HE.             \tag{1}
$$
The baseline one is exact on averaging over independent random signs for $A$, for **any** array of phases. Thus even a deviation from the baseline by $1/\log X$ at unbounded scales would suffice.

For the largest bias obtainable by separated weights put
$$
 \mathcal B=\sup_{|A|=|B|=1}
   \frac1N\left|\sum_{t,x} A(t,q,u,s)B(x)e(vV_t(x))\right|.
$$
Then for an absolute $c>0$,
$$
       c H^{-1/2}\ \le\ \mathcal B\
          \le\ 2E+\left(\frac{\#\{x:N_x>0\}}{N}
                       (1+X^{-\rho})\right)^{1/2}
          \le 2E+ X^{-\alpha/2+o(1)}.                          \tag{2}
$$
In particular a lower bound $X^{-\alpha/2+\delta}$ with any fixed $\delta>0$ along unbounded scales would suffice. There is no proved gain of this size here.

## 2. The off-diagonal estimate

The [progression and sieve calculation](paired-power.md#3-retaining-the-saving-on-the-forced-starts) gives $|\mathcal S|=X^{1-o(1)}$ since the progression modulus is $2^{O(m^{.80})+o(m)}$. It applies to each product $tpquw\le 2^{(.965+\alpha)m+1}$. The new reciprocal prime sum is $\asymp1/\log X$ by the prime number theorem. The number of representations per integer is bounded in terms of $\alpha$. Repeated primes in the new interval cost $O(X/H)$ integers. This gives $N=X^{1-o(1)}$ as asserted.

Use an auxiliary phase $F_t(x)$ of modulus one at each occupied entry. In [equation (5) of the power test](paired-power.md#4-accounting-for-the-deleted-ranges), put
$$
 F_t(x)= e\left(v\left(\beta\varphi(tx)+C(n)+
                         \sum_j R_j(n)\right)\right),
                \qquad n=(tx-\ell)/3 ,
$$
where the sum includes the late terms. Use the same formulas also at the exceptional smooth sites. Off hitting and exceptional starts this differs from $e(v V_t(x))$ by $O(|v|2^{-m})$. There are $2^{o(m)}$ smooth exceptions.

We claim for some $\nu_2>0$, independent of all sufficiently small fixed $\alpha$, and each fixed pair $t\ne t'$ in the fifth interval,
$$
 \left|\sum_{x\text{ with both entries}}
 A(t,q,u,s)\overline{A(t',q,u,s)}
           F_t(x)\overline{F_{t'}(x)}\right|
                          \ll X^{1-\nu_2}.                      \tag{3}
$$
It is important that the saving be independent of the width exponent of the fifth interval. Here are the details.

1. For fixed $t,t'$, we have $x\asymp X/H$. At every contributing column,
$$
            \varphi(tx)-\varphi(t'x)=(t-t')\varphi(x).
$$
The remaining largest-prime restrictions at the fifth interval require all its prime factors of $s_0$ to be smaller than $\min(t,t')$. This restriction is on $s_0$ alone. For any fixed progression and interval in $x$, and arbitrary affine twist, apply the [four-prime estimate](paired-power.md#2-power-saving-at-the-deleted-argument) with coefficient $v(t-t')\beta$ in place of $v\beta$. The weight $A\overline{A'}$ depends only on $q,u,s$ for this pair. The dyadic boxes have product $\asymp X/H$, so the old upper bound for $S_0$ still works and $S_0W_0\gg2^{(.955-\alpha)m}$. In the inverse estimate choose $\xi$ so that the losses before absorbing $|v(t-t')|$ are at most $2^{.0005m}$. For $\alpha<.0002$ the final $\Delta$ is still at most $2^{.001m}$. The count of exceptional $w$ therefore works unchanged, since $W_0 a'|\beta|\varphi(s_0)\gg 2^{(.055-\alpha)m}/m$. This gives an absolute bound $O(X2^{-\nu m})$ for some fixed $\nu>0$.

2. Intersect the two base progressions and intervals by substituting $n=(tx-\ell)/3$ and $n'=(t'x-\ell)/3$, including the integrality conditions. The result is a progression and interval or is empty. The joint exclusions now forbid at most $4(k+h+6)$ residues per sieving prime, since $t,t'$ exceed $y$ and the sieving primes exceed three. Their independent mean is still $O(h\ln m)$. The base progression has no such prime factor, since $t,t'$ are coprime to the original moduli and the sieve primes were outside those moduli. Using the [same Bonferroni cutoff](paired-power.md#3-retaining-the-saving-on-the-forced-starts) with sufficiently small fixed $c$, the **absolute** summed error on the base progression is $O(X2^{-cm/2}+2^{O(cm)})$. We need no lower bound for the size of the joint progression. Each prescription costs one further congruence. Hence a fixed affine twist on the joint sample, even restricted to one further progression, still has bound $O(X2^{-\nu_1m})$ for some $\nu_1>0$.

3. Refine into pairs of valuation records, costing $2^{O(m^{.70})}$ progressions in total. The difference of the two $C$ terms is affine in $x$ there. The [small-divisor bounds](paired-power.md#small-proper-divisors) still hold because $i\gg m^{.40}$ keeps $\sigma_i=1-\log_m i+\epsilon/2$ below $3/4$, and $i\gg\log m$. Substitution of either affine expression for the start turns the characters into characters of $x$ with unchanged costs. Apply the [weighted exponential expansion](paired-power.md#5-expanding-the-errors-and-testing-for-a-hit) to the difference of the two error sums, doubling the two input bounds. Choosing the expansion budget sufficiently small gives an error $O(2^{-c_1m})$ per entry and cost at most $2^{\nu_1m/4}$ on each pair of records, with $c_1>0$ fixed. This proves (3).

All power savings above can be chosen before shrinking $\alpha$ again. In particular they use absolute errors at scale $X$, so they require no uniform distribution statement for a rare pair of rows.

## 3. From cancellation to the baseline

First use $F_t$ in the second moment. The diagonal contributes exactly one. By (3) the off-diagonal contribution has magnitude
$$
                 O(H^2 X^{1-\nu_2}/N)\le X^{-2\rho}
$$
on choosing $2\alpha<\nu_2/2$ and then $\rho>0$ sufficiently small. Replacing one entry by another unit complex number changes the squared modulus of its column sum by at most $4N_x\le 8H$. The $2^{o(m)}$ smooth exceptions and the uniform error $O(|v|2^{-m})$ on ordinary nonhitting entries cost $o(X^{-\rho})$ after normalization. This proves (1). For the upper bound of (2) apply Cauchy–Schwarz over the occupied columns **before** replacing $F_t$ by the true phases. The replacement costs at most $2E+X^{-1+o(1)}$, with the small error absorbed by the slack in the exponent $\rho$.

For the lower bound take independent random signs at every $(t,q,u,s)$. Each column sum $Z_x$ has $\mathbb E|Z_x|^2=N_x$ and $\mathbb E|Z_x|^4\le 3N_x^2$ by expansion. Interpolation gives $\mathbb E|Z_x|\ge\sqrt{N_x/3}$. Choose $B(x)$ to align all columns. Since $N_x\le2H$ this proves the lower bound with $c=1/\sqrt6$. The different columns need no independence.

## 4. Four starts that should agree under avoidance

There are at least $X^{1+2\alpha-o(1)}$ ordered choices of $x$ and four **distinct** occupied rows in one valuation record, avoiding the smooth exceptions, with
$$
                         t_1+t_2=t_3+t_4 .                      \tag{4}
$$
Here the record must agree within a quadruple. Write
$$
              \Delta V=V_{t_1}(x)+V_{t_2}(x)-V_{t_3}(x)-V_{t_4}(x).
$$
If none of the four starts hits, then
$$
                          \|\Delta V\|=O(m^{-3}).               \tag{5}
$$
In particular **one** such quadruple with distance $>m^{-2}$ at arbitrarily large scales would force the desired forbidden outputs. This test does not require estimating the very small excess in (1).

For the count, discard the smooth exceptions. There are at most $X^{1-\alpha+o(1)}$ occupied combinations of column and record. If one such group contains $L$ rows, the number of ordered equal sums is at least $L^4/(4H+1)$ by Cauchy–Schwarz over the possible values of the sum. Summing and using Hölder with total mass $X^{1-o(1)}$ gives the claimed lower bound before repetitions. Repetitions contribute $O(L^2)$ per group, hence $O(HN)$ in total, which is negligible.

For (5), in a fixed column we have $\varphi(tx)=(t-1)\varphi(x)$, and $C((tx-\ell)/3)$ is affine in $t$ on a common record. Thus both terms cancel exactly in (4). The small-divisor errors sum to $2^{-\Omega_\epsilon(m^{.40})}$ by (6) of [the power test](paired-power.md#small-proper-divisors), and the late error at unit frequency is $\le m^{-3}$. The full-phase errors under avoidance are exponentially small. This proves (5). If $M$ ordered quadruples violate the displayed $m^{-2}$ test there are $\gg M/(mH^2)$ distinct hit times, since a single entry occurs in $O(H^2)$ quadruples and a time is used by $O(m)$ starts.

This is the opposite direction of measurement to (1). Within a column the common record makes the missing term and the known terms affine in the row. Between rows, averaging over the remaining primes instead forces cancellation. We do not know how to prove a violation in either direction for the actual sum.

## 5. Four finite discrepancies certified by proper divisors

Here is a version with a numerical threshold, valid without the five prime intervals. It uses the full proper-divisor range and a slightly longer window. Use four distinct starts $n_j\equiv0\bmod4$ with $n_1+n_2=n_3+n_4$ in the same scan, and use signs $+,+,-,-$ for $\Delta$ across starts. This leaves the original two unit signs at each start unchanged. Choose $J\ge\ell$ and form
$$
 V^{\rm full}(n)=\sum_{i=-2}^J 2^{-i-3}
             \big(L(3n+G+i)-L(3n+i)\big),\qquad
 L(a)=\sum_{f\mid r_a,\ 1<f<r_a}\varphi(d_a f),
$$
again putting $L(z)=0$ for the deleted term. Require the same $d_a$ at corresponding undeleted slots in all four starts, and $r_a>1$ throughout those slots. Require $\Delta\varphi(z)=0$, which holds in particular for four prime $z$ or the common-column case in Section 4. Then
$$
 \|\Delta V^{\rm full}\|>
      \frac{56}{1024}8^{-L_0}
       +2^{-J-3}\sum_{j=1}^4(3n_j+G+J+2)                         \tag{6}
$$
**certifies a forbidden output** during some $n_j,\ldots,n_j+L_0+2$, provided these times lie in the scan. Here $L_0\ge0$ is integral.

Indeed the weighted affine terms and the deleted contributions cancel exactly under $\Delta$. Thus $\Delta V^{\rm full}$ equals $-\Delta t_n$ modulo one up to the four displayed tail bounds. Under avoidance the three-step lemma gives $\|t_{n_j}\|\le (14/1024)8^{-L_0}$ at each start. This proves (6).

The [exact verifier](experiments/paired_columns.py) uses $J=64$, $Y=2$ and the following starts from the [finite retained-band trials](paired-band.md#4-checking-the-omitted-bits-on-seven-strict-gaps). All four $z$ are prime in every row. The small-prime record here consists of the powers of two alone.

| $m$ | $g$ | $\ell$ | $n_1,n_2$ | $n_3,n_4$ | $\|\Delta V^{\rm full}\|$ | $(u,\text{output})$ at $n_1$ |
|---:|---:|---:|---|---|---:|---:|
|22|5336|5|1801232, 1821968|1800336, 1822864|.3014815|$(-8,4)$|
|23|1228|13|3628908, 3637612|3607660, 3658860|.1047178|$(-2,3)$|
|23|1228|17|3576808, 3679720|3569128, 3687400|.0908505|$(-8,5)$|
|23|1228|19|3599888, 3633424|3573264, 3660048|.2663501|$(-8,5)$|

All four rows beat (6) with $L_0=0$, for which the right side is below $.054688$. The certificate uses only the proper divisors and the record checks. The last column independently checks a full reading with the actual Möbius correction. These are selected examples, with no inference about frequency or persistence.
