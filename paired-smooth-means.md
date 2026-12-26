# Residue-class sums on the disjoint progression

The omitted part of each [disjoint-list comparison](paired-disjoint.md) has a strong cancellation property. Even after taking an exponential, its **unnormalized** sums on two residue classes of the same smooth modulus differ by at most $X^{o(1)}$. In fact both sums agree to this accuracy with one independent-prime model. The estimate is unconditional for the omitted part. For the actual short lists it holds under rationality, or locally up to a cost for the number of hits.

## 1. Bounds

Use $X,m,B,P,H,N,L,n,j,G,V,D_k$ of [the disjoint test](paired-disjoint.md#1-the-statistic). Keep its strict pair, two signs and original odd pairing throughout. Write
$$
 e(t)=\exp(2\pi i t),\qquad
 T(r)=D_\infty(2r)-D_L(2r),\qquad U(r)=e(-T(r)),\qquad A(r)=e(D_L(2r)).
$$
Take any interval $I=[a,b)\subset [N,2N)$ with integer endpoints and any $1\le q\le |I|$ all of whose prime factors divide $6H$. In particular $q$ may be any $P$-smooth integer in this range, including prime powers. Write $M=|I|/q$ and $\Sigma_c f=\sum_{r\in I,\ r\equiv c\bmod q} f(r)$.

**Unconditional estimate.** Uniformly in these choices, all classes $c,c'$ and integers $|v|\le m^{o(1)}$,
$$
                  |\Sigma_c U^v-\Sigma_{c'} U^v|\le X^{o(1)}.      \tag{1}
$$
This error is for sums of up to $\lceil M\rceil$ terms on each side.

**Actual proper-divisor lists.** If $S$ is rational, at all sufficiently large scales
$$
                  |\Sigma_c A^v-\Sigma_{c'} A^v|\le X^{o(1)}.      \tag{2}
$$
In particular for $I=[N,2N)$ and $q\le X^{.7}$, the class means differ by at most $X^{-.1+o(1)}$, including when the two counts differ by one. The same holds for the cosines against either reference in the disjoint test.

Unconditionally let $F$ count the $r$ in the union of the two classes in $I$ with a [forbidden reading](five-weights.md#1-test-on-the-same-two-positions) between $x_\ell$ and $x_\ell+m+2$ inclusive at either $\ell=2r,2r+1$. Then
$$
                  |\Sigma_c A^v-\Sigma_{c'} A^v|\le 2F+X^{o(1)}.   \tag{3}
$$
In particular a lower bound $X^\delta$ on one such unnormalized difference for fixed $\delta>0$ would supply $\gg X^\delta$ distinct hits. We have no such lower bound at unbounded scales.

To deduce (2) and (3) from (1), use the [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$$
 A(r)=e(\beta)U(r)e\big(-2^j(t_{x_{2r+1}}-t_{x_{2r}})\big)
$$
with $\beta$ independent of $r$. Under rationality the last factor is eventually one. Under avoidance through $m+2$ further steps its $v$th power differs from one by $O(|v|2^{11}8^{-m})$ by the [local bound](paired-one.md#2-why-the-affine-terms-disappear). The total cost on avoiding pairs is $o(1)$ and the remaining terms cost at most two each for distinct classes. All required times fit the scan and different pairs use disjoint time intervals since $H\gg m$.

## 2. The independent-prime model

Truncate $T$ after $3m$ slots beyond $L$. Since $0\le V(t)\le t$, the resulting error in the sums in (1), even with the allowed powers, is $O(N |v| X 2^{-L-3m})=o(1)$. Index the remaining slots by $s=(l,u,h)$ with $l,u\in\{0,1\}$ and $1\le h\le3m$. Their arguments are
$$
         t_s(r)=3n-3+j+3lH+uG+L+h+6Hr<4X .
$$
At primes dividing $6H$ the entire divisibility record needed for $\varphi(t_s)/t_s$ is fixed as $r$ varies through integers. Let $f_s$ be the product of $1-1/p$ over these fixed prime divisors of $t_s$. Put
$$
 \mathcal P=\{p\le4X:p\text{ prime},\ p\nmid 6H\},\qquad
 \rho_p=-\ln(1-1/p)\le 2/p,\qquad
 z_s(r)=\sum_{p\in\mathcal P,\ p\mid t_s(r)}\rho_p .
$$
Then $\varphi(t_s(r))=t_s(r) f_s \exp(-z_s(r))$. By the identity $V(t)=tF_P(t)-\chi(t)-\varphi(t)$, the truncated $U(r)^v$ is
$$
    W(r,z(r)),\qquad
    W(r,z)=\exp\left(i c_0(r)+i\sum_s c_s(r) \exp(-z_s)\right).   \tag{4}
$$
All $c$ are real affine functions of $r$. Explicitly, with $\sigma_s=(-1)^{l+u}$, put
$$
 c_s(r)=2\pi v\sigma_s 2^{-L-h}t_s(r) f_s,\qquad
 c_0(r)=-2\pi v\sum_s \sigma_s 2^{-L-h}
          \big(t_s(r)F_P(t_s(0))-\chi(t_s(0))\big).
$$
With $Y=X2^{-L}$ choose bounds $y_s=8\pi |v|Y2^{-h}$ on $|c_s|$. The supremum of $|c_0|$ and the sum of the $y_s$ are $O(|v|Y)$ on $[N,2N]$, so also
$$
                N\left(|c'_0|+\sum_s |c'_s|\right)\ll |v|Y.      \tag{5}
$$

For $p\in\mathcal P$ and a residue $a_p\bmod p$, let $b_{p,a_p}$ be the vector with entry $\rho_p$ at every $s$ with $t_s(a_p)\equiv0\bmod p$, and zero elsewhere. Take independent uniform residues $R_p\bmod p$, and put $Z=\sum_{p\in\mathcal P} b_{p,R_p}$. We prove the stronger estimate
$$
             \Sigma_c U^v=\frac1q\int_I \mathbb E W(r,Z)\,dr
                                     +O(X^{o(1)}).                \tag{6}
$$
The integral retains the affine drift in (4). This model samples one residue for each prime, so all coincidences across slots at that prime are retained.

## 3. A finite expansion with a stopping rule

Let $E_{p,a_p}$ translate the variable $z$ by $b_{p,a_p}$ and $\Delta_{p,a_p}=E_{p,a_p}-1$ as an operator. Thus $W(r,z(r))$ is obtained by applying the product of $E_{p,r\bmod p}$ to $W$ and evaluating at $z=0$. In increasing prime order expand each factor as
$$
         1+\sum_{a_p\bmod p}\mathbf1_{r\equiv a_p\bmod p}\Delta_{p,a_p}.
$$
For the independent model replace the congruence by $R_p=a_p$. Along a branch stop expanding once $d$, the product of the primes selected for differences, first exceeds $M$. Leave all subsequent translations on this branch intact.

Each term on the actual progression is supported on one class modulo $d$, with $(d,q)=1$. If $d>M$ it occurs at most once on the test class inside $I$, because $qd>|I|$. Its model counterpart has probability $1/d$ of meeting the selected congruences and $|I|/(qd)<1$. For a completed term with $d\le M$ the count on the test class differs from the model mass $|J|/(qd)$ by at most one on every subinterval $J\subset I$ by CRT. Its coefficient is a differentiable function of $r$ obtained by applying the selected differences to (4) at zero. By summation by parts it suffices to bound the sum of the suprema plus total variations of all completed coefficients, together with the sum of uniform absolute bounds for stopped coefficients.

## 4. The total cost of the expansion

Use the polynomials
$$
 T_k(y)=\sum_{l=0}^k {k\brace l} y^l,\qquad
                 \sum_{k\ge0}T_k(y)\frac{w^k}{k!}=\exp(y(\exp w-1)),
$$
where the braces denote Stirling numbers of the second kind. These count partitions of $k$ elements with a factor $y$ per block. Grouping by blocks gives the displayed exponential generating function. In a derivative of order $k$ of $\exp(i c \exp(-z))$, the product rule gives one term per such partition. Each block contributes a derivative of $i c \exp(-z)$, of absolute value at most $y$ for $z\ge0$ and $|c|\le y$. Thus $T_k(y)$ bounds that derivative in absolute value.

Write each selected difference as an integral of a directional derivative along its translation segment. Expanding these derivatives assigns each selected $p$ to a single slot $s$ with $p\mid t_s(a_p)$. For an assignment with $k_s$ primes at slot $s$, the uniform bound for that contribution is
$$
                  \prod_{p\mid d}\rho_p\prod_s T_{k_s}(y_s).       \tag{7}
$$
All remaining translations preserve nonnegative coordinates. Thus (7) applies also to stopped terms. A prime dividing several arguments gives several assignment choices, all counted here. Conversely for a fixed assignment the residue $a_p$ is uniquely determined since $p\nmid6H$.

For completed terms, differentiating in $r$ brings down $i(c'_0+\sum_s c'_s \exp(-z_s))$ before applying the differences. Derivatives on the extra factor $\exp(-z_s)$ replace $T_{k_s}(y_s)$ by
$$
                \widehat T_{k_s}(y_s)=
                      \sum_{a=0}^{k_s}\binom{k_s}a T_a(y_s)
$$
in the bound. Its generating function has just one extra factor $\exp w$. The interval length $N$ in the variation bound is covered by (5).

For fixed $\epsilon>0$ set
$$
             w=\sum_{p\in\mathcal P}\rho_p p^{-\epsilon}
                        \ll_\epsilon P^{-\epsilon}.
$$
For $d\le M$, insert the majorant $(M/d)^\epsilon$ into (7). With fixed $k_s$, the sum of the prime weights over assignments is at most $\prod_s w^{k_s}/k_s!$ by dropping the distinctness constraints after ordering the primes at each slot. Consequently the sum of the completed bounds including variations is at most
$$
  M^\epsilon (1+O(|v|Y\exp w))
                       \exp\left((\exp w-1)\sum_s y_s\right).      \tag{8}
$$

For a stopped term, omit the final selected prime from the product used in the majorant. This earlier product is at most $M$. Drop the ordering restriction on the final prime and sum its weight at cost $\sum_{p\le4X}\rho_p\ll\ln X$. At its assigned slot replace $T_k$ by $T_{k+1}$ in the bound for the earlier primes. This differentiates the generating function, multiplying it by $y_s\exp w$. Summing over the final slot costs at most $O(|v|Y\exp w)$. Hence the stopped bounds are at most (8) times $O(\ln X)$.

Since $|v|Y\le m^{1+o(1)}$, $P=m/10$ and $m\asymp\ln X$, the exponential in (8) is $\exp(O_\epsilon(m^{1-\epsilon+o(1)}))=X^{o(1)}$ for each fixed $\epsilon$. Taking arbitrarily small fixed $\epsilon$ and using $M\le X$ proves (6) and hence (1).

The power saving for class means comes from the small absolute error on each class sum. It uses the factor $2^{-L}$ on **all** omitted slots. Applying the same expansion to $A$ itself would replace $Y$ in (8) by $X$. The resulting majorant gives no useful estimate on the needed discrepancy.

## 5. Higher harmonics

For $0\le\alpha<1$ one can allow $|v|\le m^{\alpha+o(1)}$ by replacing the $X^{o(1)}$ errors in (1), (2), (3) and (6) by $M^\alpha X^{o(1)}$. Indeed take fixed $\epsilon>\alpha$ in (8), so that the last exponential is still $X^{o(1)}$, and let $\epsilon$ approach $\alpha$. Thus the power saving for means at $q\le X^{.7}$ on the full interval is $X^{-(1-\alpha)/10+o(1)}$. For the longer lists $D_m$ the same argument with $L$ replaced throughout by $m$ gives these errors even for $|v|\le m^{1+\alpha+o(1)}$, since $X2^{-m}\le1$.
