# A linear error bound on the experimental support

Write $a_n=\varphi(n)/2$ for $n\ge3$ and $T_m=\sum_{j\ge1}2^{-j}\varphi(m+j)$. At depth $K$ take **exactly the $3K$ columns** $K+3\le n\le4K+2$ used in [the rank experiments](experiments/README.md). Then
$$
 \boxed{\displaystyle
 \min_{v\in\mathbb R^K}
 \left(\sum_{n=K+3}^{4K+2}\left|T_{n+K}-\sum_{j=1}^K v_j a_{n+j}\right|^2\right)^{1/2}
 \ll K .}
 \tag{1}
$$
More generally one choice of $v$ with $\|v\|_2\ll1$ works simultaneously on $3\le n\le N$ for every $N\ge K$, with right side $O(N^{3/2}/\sqrt K)$. This extends the upper estimate of [the long-interval theorem](carry-distance.md) down to linear lengths. The [improved lower bound](quadratic-distance.md) uses $N\ge C K^2\log^2(2K)$ and does not establish sharpness in (1).

The main ingredient is a finite mean-square estimate for the Ramanujan expansion of $\varphi(n)/n$. Keeping whole reduced frequencies instead of just the first few divisors makes the error of the required size without a logarithmic loss.

## 1. Finite mean-square approximation

Write $e(x)=\exp(2\pi i x)$, $f(n)=\varphi(n)/n$, and put
$$
 c_q(n)=\sum_{a\bmod q}^{*}e(an/q),\qquad
 \beta_q=\sum_{q\mid d}\frac{\mu(d)}{d^2},\qquad
 f_D(n)=\sum_{q\le D}\beta_q c_q(n),
$$
where the star denotes reduced residues, including zero for $q=1$. For integers $D\ge1$, $Y\ge D^2$, we claim
$$
 \sum_{n\le Y}|f(n)-f_D(n)|^2\ll Y/D^2.
 \tag{2}
$$

**Divisor coefficients.** We have $\sum_{q\mid d}c_q(n)=d\mathbf1_{d\mid n}$ by summing all $d$th roots of unity to the $n$th power. Möbius inversion gives
$$
 f(n)-f_D(n)=\sum_{d\mid n}b_d,\qquad
 b_d=\frac{\mu(d)}d-d\sum_{\substack{q\le D\\d\mid q}}\mu(q/d)\beta_q.
$$
Since $|\beta_q|\le\zeta(2)/q^2$, the infinite sum $\sum_{d\mid q}\mu(q/d)\beta_q$ over **multiples** $q$ of $d$ equals $\mu(d)/d^2$ by absolutely convergent inversion. In detail, the coefficient of $\mu(l)/l^2$ for $d\mid l$ is $\sum_{d\mid q\mid l}\mu(q/d)=\mathbf1_{l=d}$. It follows that
$$
 |b_d|\ll 1/\max(d,D),\qquad
 \sum_{q\mid d}\frac{b_d}d=\mathbf1_{q>D}\beta_q
 \tag{3}
$$
where the second sum is over multiples $d$ of $q$. The first bound uses the omitted tail when $d\le D$ and the original expression when $d>D$. The second identity follows by the same finite inversion of the subtracted sum.

**Main term.** On expanding the square on the left of (2), the pair $d,l$ occurs $\lfloor Y/[d,l]\rfloor$ times, with $[d,l]$ the least common multiple. Replacing the floor by its argument gives
$$
 Y\sum_{d,l\ge1}\frac{b_db_l}{[d,l]}
 =Y\sum_{q\ge1}\varphi(q)\left(\sum_{q\mid d} b_d/d\right)^2
 =Y\sum_{q>D}\varphi(q)\beta_q^2\ll Y/D^2 .
$$
We used $(d,l)=\sum_{q\mid d,\,q\mid l}\varphi(q)$, and all the sums converge absolutely since $\sum_{q\mid d}|b_d|/d\ll1/q^2$.

**Rounding errors.** Each absolute error is at most $\min(1,Y/[d,l])$. Write $d=ha,l=hb$ with $h=(d,l)$, then drop the coprimality restriction on $a,b$. Put $U=\max(1,D/h)$ and $A=Y/(hU^2)\le (Y/D^2)h$. The error at a fixed $h$ is bounded up to a constant by
$$
 h^{-2}\sum_{a,b\ge1}
 \frac{\min(1,AU^2/(ab))}{\max(a,U)\max(b,U)}
 \ll h^{-2}\big(1+\log^2(2+A)\big).
$$
For the inequality, group $a$ in $2^i U\le a<2^{i+1}U$ for all integers $i$, and likewise $b$ at index $j$. The sum of $1/\max(a,U)$ on a group is $O(\min(1,2^i))$. Thus two nonnegative indices contribute at most
$\sum_{l\ge0}(l+1)\min(1,A2^{-l})\ll 1+\log^2(2+A)$.
For $i<0\le j$ sum over $j$ first to get $O(2^i(1+\log(2+A)+|i|))$, summable over $i$. The other mixed case is identical, and two negative indices give a convergent geometric sum. Finally the total over all $h$ is $O(1+\log^2(2+Y/D^2))=O(Y/D^2)$. This proves (2).

## 2. A polynomial controlling both values and derivatives

Use Section 5 of [the long-interval proof](carry-distance.md) at degree $\lfloor K/2\rfloor$. It gives a real polynomial $P$ of at most that degree with $P(1/2)=2$,
$$
 \max_{|z|=1}|P(z)|\ll1,\qquad
 \sum_{q\ge1}q^{-4}\sum_{a\bmod q}^{*}|P(e(a/q))|^2\ll1/K .
$$
Define
$$
 W(x)=\tfrac12 x^{K+1}P(1/x)^2,\qquad
 V(x)=\frac{2x^{K+1}-W(x)}{2-x}.
$$
Then $W(0)=0$, $W(2)=2^{K+2}$, and $V$ is a polynomial of degree at most $K$ with zero constant term. Both are bounded on the unit circle. Write $V=\sum_{j=1}^K v_j x^j$, so $\|v\|_2\ll1$ by Parseval. We also have
$$
 \sum_{q\ge1}q^{-4}\sum_{a\bmod q}^{*}
 \left(|W(e(a/q))|^2+K^{-2}|W'(e(a/q))|^2\right)\ll 1/K .
 \tag{4}
$$
Indeed $|P'|\ll K$ on the circle by Cauchy's estimate on disks of radius $1/K$. The required bound on the larger disk follows by applying the maximum principle to the reversed polynomial, giving growth at most $(1+1/K)^K$. Differentiating the square in $W$ leaves at least one factor $P(1/x)$ in every term.

## 3. Applying the polynomial on a short interval

Let $E$ denote the forward shift, $D=\lfloor\sqrt K\rfloor$ and $N\ge K$. We prove
$$
 \sum_{n=3}^{N+K}|(W(E)a)_n|^2\ll N^3/K .
 \tag{5}
$$
First replace $2a_n$ by $n(f(n)-f_D(n))$, setting this sequence to zero outside $1\le n\le N+2K+1$. By (2) its squared Euclidean norm is $O(N^3/K)$. The convolution by $W(E)$ has operator norm at most $\max_{|z|=1}|W(z)|$ by Parseval, so this part satisfies (5).

For the remaining sequence $n f_D(n)$ we have
$$
 (W(E)(n f_D(n)))_n
 =\sum_{\substack{q\le D\\a\bmod q}}^{*}\beta_q
   e(an/q)\left(nW(\xi)+\xi W'(\xi)\right),\qquad \xi=e(a/q).
$$
The distinct frequencies are separated on the circle by at least $D^{-2}\ge1/K$. For arbitrary complex numbers $u_\alpha$ on these frequencies,
$$
 \sum_{n=3}^{N+K}\left|\sum_\alpha u_\alpha e(n\alpha)\right|^2
 \ll N\sum_\alpha |u_\alpha|^2 .
$$
For a direct proof, enlarge the sum to all integers with weights $2(1-|n|/(4N))_+$, which dominate one on the required interval. The weight's Fourier sum is a multiple of the Fejér kernel, bounded by $O(N/(1+N^2\|x\|_{\mathbb R/\mathbb Z}^2))$ at $x$. Thus in the expanded quadratic form each row has absolute sum $O(N)$ by the separation and $N\ge K$. This gives the displayed bound by $2|u_\alpha u_\beta|\le |u_\alpha|^2+|u_\beta|^2$.

Apply this estimate separately to the two sums, bounding the outside factor $n$ in the first by $2N$. Equation (4) and $|\beta_q|\ll q^{-2}$ give (5).

Finally set $G_n=T_{n+K}-(V(E)a)_n$. The identity $2T_m-T_{m+1}=2a_{m+1}$ gives $(2-E)G=W(E)a$. Hence
$$
 G_n=\sum_{i=0}^{K-1}2^{-i-1}(W(E)a)_{n+i}+2^{-K}G_{n+K}.
$$
The first sum on $3\le n\le N$ has norm $O(N^{3/2}/\sqrt K)$ by (5) and the triangle inequality. The boundary term is $O(2^{-K}N\sqrt K)$ pointwise by $T_m\le m+2$ and $\|V\|_1\ll\sqrt K$. This proves the general upper bound, and taking $N=4K+2$ gives (1).

## 4. Consequence for odd pairings

Suppose $S=\sum\varphi(n)2^{-n}$ is rational and $q$ is its odd denominator part. On these $3K$ columns at sufficiently large $K$, a vector $y$ of integers annihilating the first $K$ shifted rows with odd current pairing would have
$$
 2\le q\left|\sum_n y_n T_n\right|
 =q2^{-K}\left|\sum_n y_n G_n\right|
 \ll q 2^{-K} K\|y\|_2 .
$$
The first inequality is the [carry congruence](interpolation.md). Thus rationality forces $\|y\|_2\gg 2^K/(qK)$, and in particular
$$
 \max_n |y_n|\gg 2^K/(q K^{3/2}).
$$
This is a gain of $\sqrt K$ over estimating each tail separately. A peak $o(2^K/K^{3/2})$ along an unbounded sequence on these intervals would suffice for irrationality. The bound on the real projection supplies no such integer vectors by itself.
