# A sharp test using the small primes at the actual starts

The [longest-run test](paired-runs.md) discards the small primes that distinguish one trial from another. Keeping those primes gives a different test, with any signed weights on a block of trials. The upper bound uses no future totient evaluations. For each fixed record of small primes it is attainable up to a vanishing additive error by the actual future sums. This describes a limitation of this use of multiplicativity.

## 1. Statement

Keep the [strict odd pair, gap, scan and lengths](paired-typical.md#1-definitions-and-results). Write $B=\ln m$, $W=\ln B$, $P=B^4$, $q=2^{-12}$. Take any $1\le N\le B^2$ consecutive trials with
$$
 n_i=n_0+4i,\qquad A_i=3n_i+J,\qquad
 R_i=R(n_i)/A_i,\qquad T_i=T(n_i)/A_i,\quad 0\le i<N .
$$
Fix the residues of $n_0/4$ modulo all primes from $5$ through $P$. The classes at two and three of the arguments in the boundary products are determined by $12\mid A_i,G$. Put $M=N+\lceil W\rceil$, and for $0\le j<M$, $1\le r\le12$ compute
$$
 f_{jr}^-=F_P(A_j+r),\qquad f_{jr}^+=F_P(A_j+G+r),\qquad
 F_P(t)=\prod_{\substack{p\le P\\p\mid t}}(1-1/p).
$$
Use two variables $0\le b_{jr}^\pm<1$ per slot and the set of vectors
$$
 \begin{aligned}
  Z_i(b)&=\sum_{j=i}^{M-1}q^{j-i}\sum_{r=1}^{12}2^{-r}
       \left(f_{jr}^+(1-b_{jr}^+)-f_{jr}^-(1-b_{jr}^-)\right),\\
  \mathcal K(H)&=\left\{Z(b):\
           \sum_{j,r,\pm}-\ln(1-b_{jr}^\pm)\le H\right\},\\
  H_0&=\sum_{P<p\le m/B}-\ln(1-1/p)
           = W-\ln W-\ln4+o(1).
 \end{aligned}                                                   \tag{1}
$$
The sum in $H_0$ is over primes. Use the actual sum for the error rates below. Each variable measures a fractional reduction of a totient ratio by primes above $P$.

**Claim.** There is an absolute $C_0$ such that, for all sufficiently large scales, with the pair fixed and uniformly in the prescribed residues and $N$,

* Every actual vector $T$ is within $O(B^{-5})$ in the sum of absolute errors of $\mathcal K(H_0+C_0 W/B)$.
* Every vector in $\mathcal K(H_0-C_0/B)$ is within $O(B^{-2})$ in the sum of absolute errors of some actual $T$ with these same residues. The realizing block can be taken with no unit correction, even inside any prescribed subinterval of the scan of length $X/B$.
* If all five weights avoid forbidden readings from $n_0$ through $n_{N-1}+J+2$, the first conclusion also holds for the actual **proper-divisor** vector $R$ there. Under avoidance on the scan, the second holds for $R$ as well.

The set $\mathcal K(H)$ is compact and convex, by the convexity of $-\ln(1-b)$ and the affine map in (1). In particular, for any $H\ge0$ enlarging $H$ by $\epsilon>0$ moves every new point by at most $\epsilon/(1-q)$ in the sum of absolute errors from the old set. Simply remove up to $\epsilon$ in logarithmic reductions, noting that $1-e^{-v}$ is 1-Lipschitz for $v\ge0$ and each slot is used with total weight at most $1/(1-q)$. Thus the set of actual $T$ vectors and $\mathcal K(H_0)$ are within $O(W/B)$ of each other in both directions, even for growing $N$.

## 2. Why the two bounds agree

Replacing each $T_i$ by the sum defining $Z_i$ with the exact ratios $\varphi(t)/t$ in place of $f(1-b)$ costs
$$
                     O((G+1)/X+q^{\lceil W\rceil})
$$
per trial by [the linear estimate](paired-runs.md#2-pricing-a-run) and geometric truncation. This costs $o(B^{-5})$ altogether since $G/X\ll m^{-1/24}$ and $12\ln 2>8$. For exact ratios use a logarithmic reduction of $-\ln(1-1/p)$ at every prime divisor $p>P$ of the slot.

Each prime $p>P$ occurs at most once on each side since $12M<P$. To occur on both sides requires $p\mid G+e$ for $|e|\le12M$. The [gap estimate (1)](paired-gap-primes.md) bounds the sum of logarithmic reductions over such primes by $O(M/B^3)=O(1/B)$. Distinct primes through $m/B$ cost at most $H_0$. From $m/B$ to $mB^4$ their extra cost is $O(W/B)$ by summing the prime counting upper bound over $O(W)$ dyadic intervals. Above $mB^4$ the total cost is $O(mM/(mB^4))$ since the product of the slots has logarithm $O(mM)$. This proves the first assertion.

For the other direction, use all primes $P<p\le m/B$ except those dividing some $G+e$, $|e|\le12M$. The available logarithmic sum is at least $H_0-O(1/B)$. For each specified reduction in turn allocate unused primes until their logarithmic sum reaches the target. The excess is at most $2/P$ per slot, hence $O(B^{-2})$ overall. The slack $C_0/B$ covers both losses. A selected prime can be made to divide exactly its intended argument by choosing the residue of $n_0/4$, since all $24M$ possible classes are distinct. Every unused prime in the range, including every excluded prime, can be made to miss all slots since $24M<P$ for large scales.

As in [the signed construction](paired-runs.md#5-constructing-signed-runs), this prescribes a progression for $n_0/4$ of odd modulus $\exp(O(m/B))=X^{o(1)}$. Allow the whole block to fit in the specified interval. Among the $V=X^{1-o(1)}$ candidates the mean remaining reciprocal sum per slot is $O(B/m+(\ln m)/V)$ by counting divisibility at primes above $m/B$. Thus the total remaining loss is below $B^{-3}$ for all but a vanishing fraction of candidates by Markov's inequality. Excluding all exceptional offsets costs a further proportion $O((J+N)(1/D+1/V))=o(1)$ with $D=2^{v_2(G)}\ge m^{1.08}$. The sum of errors in $Z$ from the overshoot and all remaining primes is $O(B^{-2})$ by the same Lipschitz bound. This proves the second assertion. The final assertion follows since [avoidance forces](paired-typical.md#1-definitions-and-results) $|R_i-T_i|\ll 2^{-2J}/X$.

## 3. An explicit test for any signed weights

Take real weights $w_i$ with $|w_i|\le1$. Compute
$$
 d_j=\sum_{0\le i\le\min(j,N-1)}q^{j-i}w_i,\qquad
 c_{jr}^-=2^{-r}f_{jr}^-d_j,\qquad
 c_{jr}^+=-2^{-r}f_{jr}^+d_j .
$$
These are the coefficients of the reductions $b$ in $w\cdot Z(b)$. List only positive coefficients $c$. For $H>0$ and a nonempty list solve the one-dimensional equation
$$
                  \sum_{c>\theta}\ln(c/\theta)=H
$$
for $\theta>0$. The left side is continuous and strictly decreasing from infinity to zero up to the largest $c$. Put
$$
             U_H(w)=w\cdot Z(0)+\sum_{c>\theta}(c-\theta).       \tag{2}
$$
For an empty list or $H=0$ use only the first term. The value is exactly the maximum of $w\cdot Z$ on $\mathcal K(H)$. Indeed each positive coefficient gives the concave objective $c(1-e^{-v})$ in its logarithmic reduction $v$. Choosing $v=\max(0,\ln(c/\theta))$ equalizes the derivative at active entries to $\theta$ and bounds all unused derivatives by $\theta$. The tangent line bound proves optimality.

Consequently on every avoiding block,
$$
                      w\cdot R\le U_{H_0}(w)+O(W/B).             \tag{3}
$$
Conversely for each choice of weights and small-prime record there is a block with $w\cdot T\ge U_{H_0}(w)-O(1/B)$, preserving that record. One can use weights depending on the record. In (3) even the choice of $w$ after inspecting $R$ is valid since the estimate is simultaneous. The maximum of $w\cdot R-U_{H_0}(w)$ over $|w_i|\le1$ equals the distance from $R$ to $\mathcal K(H_0)$ in the sum of absolute errors. The upper bound follows from the triangle inequality. For the reverse separate the compact convex set from the open ball about $R$ of radius that distance when it is positive, and scale the separating linear functional to have maximum absolute coefficient one.

The criterion is to find an excess in (3) larger than every constant times $W/B$ along a subsequence. Only the integer proper-divisor lists and divisibility tests through $P$ at the future slots enter $R$ and (2), apart from the universal prime sum $H_0$. The test retains the two positions of the odd pairing. The weights $w_i$ combine trials in this inequality and do not replace any of the five weights defining the forbidden readings.

The lower construction shows why improving a universal upper bound for the future sums is difficult. Almost all of the predicted range is attainable even after specifying all the small primes in advance. The missing step is to distinguish the actual integer residues from that range at arbitrarily large scales.

## 4. A finite test where two trials detect more than either alone

For a finite certificate use the exact linear factors, an elementary upper bound on the prime sum and an explicit tail. No asymptotic error term is used in this section. Use the [strict pair at $m=19$](paired-one.md#4-a-finite-example), $X=262144$, $G=18624$, $g=6208$, $D=64$. Choose **shorter** lists with $J=18$ to put some residues in range of the individual bounds. Use only blocks of two consecutive trials $n,n+4$ requiring no exceptional offset, with both padded through $J+2$. Write $r_i=R(n+4i)$ for the **unnormalized** centered integer residues and $A=3n+18$.

Avoidance on this block implies $|r_i-T(n+4i)|<1$ for $i=0,1$. Indeed the [finite local implication](paired-one.md#2-why-the-affine-terms-disappear) bounds the error modulo $2^{J+3}$ by $(14/1024)2^{J+3}8^{-J}<1$. The bound $|T(n+4i)|\le A+12i+G+2<2^{J+2}-1$ removes the modular ambiguity. This uses neither $12\mid J$ nor $J\ge2m$.

Cut both future lists at the same physical offset $A+36$ on the lower side and $A+G+36$ on the upper side. For a weight vector $w$ use the signed sum over $1\le h\le36$ with coefficient
$$
 \gamma_h=2^{-h}\big(w_0+4096w_1\mathbf1_{h>12}\big)
$$
on $\varphi(A+G+h)-\varphi(A+h)-c_{J+h}$. Add the following margin for the two tails and the errors of less than one,
$$
          \sum_{i=0}^1 |w_i|
                    \big(1+2^{-36+12i}(A+G+38)\big).
$$
Test the four directions $\pm(1,0),\pm(0,1)$ and the two directions $\pm(1,1)$. Use (2) with the actual products $t F_{37}(t)$ replacing the full totients in the initial sum. The positive coefficients on reductions are now $\gamma_h (A+h) F_{37}(A+h)$ for $\gamma_h>0$ and $-\gamma_h(A+G+h) F_{37}(A+G+h)$ for $\gamma_h<0$.

In each of the six tests only one side can help increase the objective. Form the product of the arguments on that side at all slots with $\gamma_h\ne0$, stripping out all powers of primes through 37. Each larger prime occurs in at most one slot since the interval has length 36. Take the longest initial list of primes above 37 whose product fits in the stripped product. Its product of $p/(p-1)$ bounds $\exp(H)$ needed for the contributing side, since we used the smallest possible primes for at least as many factors as there are distinct actual primes. In the joint test the two trials must share this single allowance. For the second trial on its own only slots 13 through 36 enter its allowance.

The [integer verifier](experiments/paired_profiles.py) clears the common denominator $2^{36}$. If there are $k$ active coefficients after sorting, then $\theta^k=e^{-H}\prod_{i=1}^k c_i$ is rational with the chosen allowance. Comparing integer powers finds $k$ and rounds the final bound upward without floating point.

Of 980 eligible blocks, 5 passed all four individual inequalities. Two of these failed the joint inequality for $w=(-1,-1)$.

| $n$ | $r_0$ | $r_1$ | Upper bound on $-r_0$ | Upper bound on $-r_1$ | Joint upper bound | Actual $-r_0-r_1$ | Output at $n$, weight $-8$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 223432 | −100200 | −15040 | 100363 | 61632 | 58129 | 115240 | 4 |
| 225348 | −119800 | −25012 | 153443 | 70889 | 130941 | 144812 | 5 |

Run `python3 -B experiments/paired_profiles.py` to reproduce this comparison. The script checks all 5,880 bounds against a separate calculation of the full totients through the chosen horizon, including the stated error margins. It verifies a forbidden reading independently for each of the 977 detected blocks. The gain is relative to these four individual inequalities at the stated cutoff and horizon. The examples establish a finite gain only.
