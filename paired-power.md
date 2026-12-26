# A power threshold for bias among large proper divisors

We reduce the [five-weight test](five-weights.md) on the same two positions to a sum over a smaller range of proper divisors. The bias now only has to exceed a **fixed negative power of the scale**. This strengthens the precision of the [earlier test](paired-deletion.md) on a different sample. We still need a lower bound for that bias at unbounded scales.

There are three ingredients.

* Four prime factors at the deleted site give a power saving for its exponential sum. The fourth lets us count exceptional coefficients by varying just one integer.
* Small divisors can be dropped jointly using an expansion of their exponential. For example, at offsets proportional to $m$, we can drop every divisor through $2^{(1-\epsilon)i}$ for any fixed $\epsilon>0$.
* The primes in the high slots are controlled to polynomial precision in $m$. Expanding the small error in their **phase** lets us retain exponential precision in $m$ in the test.

## 1. The remaining sum

Fix $0<\epsilon<1/4$ and a positive degree bound $D$. There are constants $\lambda,\eta,\kappa>0$ such that the following holds for all sufficiently large $m$. Set
$$
 X=2^{m-1},\quad h=\lceil 8\log_2 m\rceil,\quad k=8h,\quad
 j=\lfloor\sqrt m\rfloor,\quad r=h,\quad
 K=\lceil\lambda\sqrt m\rceil+h+4,\quad Y=\eta m.
$$
Use the [paired construction](paired-band.md#1-result-for-the-actual-two-positions) with these parameters and target $1/2$. Let $\mathcal S$ be all starts in the selected interval and progression satisfying the prime exclusions for its chosen word. These starts have $4\mid n$ and $n+m+2\in I_X$. The reading with the three retained bands is four. We use the **full** series below.

In particular one can take a strict pair with $G=3g=i_0-j_0$ as in [the scan](five-weights.md#1-test-on-the-same-two-positions). The positions remain $+(i_0-1-K_0)$ and $-(j_0-1-K_0)$ with odd pairing at the original depth $K_0$. Only the reading depth changes. Use
$$
 .1m\le\ell\le .9m,\qquad \ell-G\le-3\quad\text{or}\quad\ell-G\ge .1m,
 \qquad z=3n+\ell .
$$
There are $\gg m$ choices for every gap. From the two lists of arguments $a=3n+i$ and $a=3n+G+i$, delete $z$ wherever it occurs. Write $a=d_a r_a$ where $d_a$ contains the full powers of primes $\le Y$ in $a$. Set
$$
 B_i=2^{i/(2-\log_m i+\epsilon)},\qquad
 L_i(a)=\sum_{\substack{f\mid r_a,\ 1<f<r_a\\ d_a f>B_i}}\varphi(d_a f),
 \qquad L_i(z)=0 .
$$
Here $\log_m i=(\ln i)/(\ln m)$. Our observation is
$$
 V(n)=\sum_{i=K-2}^{m-6h} 2^{-i-3}
                 \big(L_i(3n+G+i)-L_i(3n+i)\big).                \tag{1}
$$
Every queried argument of $\varphi$ is a proper divisor of $a$, between $B_i$ and $4X/Y$. Prime cofactors contribute zero. Different occurrences of a shared argument use their own cutoffs. For $i\asymp m$ we have $B_i>2^{(1-\epsilon)i}$ eventually, since $1/(1+\epsilon)>1-\epsilon$.

Put $b=\ell$ if $\ell-G\le-3$ and $b=\ell-G$ otherwise. Use the following four intervals of primes, specified by the value of $(\log_2 p)/m$.
$$
 \begin{array}{c|c}
   p & (.005,.010]\\
   q & (.010,.015]\\
   u & (.015,.020]\\
   w & (1-b/m+.010,1-b/m+.020]
 \end{array}
$$
Let $\mathcal T\subset\mathcal S$ require that $z$ have a prime in each interval with the largest prime in each occurring to the first power. Use these four largest primes to write $z=s_0wpqu$, and put $s=s_0w$.

**Bias test.** We have $|\mathcal T|\gg|\mathcal S|\ge X^{.99}$. Let $E$ be the fraction of $\mathcal T$ with at least one forbidden output ($3,4,5$) at a [full reading](five-weights.md#1-test-on-the-same-two-positions) during $n,\ldots,n+m+2$. Write $e(x)=\exp(2\pi i x)$. For every integer $1\le |v|\le 2^{h/2}$,
$$
 \left|\frac1{|\mathcal T|}\sum_{n\in\mathcal T}
                        W(n)e(vV(n))\right|
                              \le 2E+X^{-\kappa}.                \tag{2}
$$
One can take $W=1$, or use
$$
                  W=A(p,u,s)B(q,u,s)e(P(n)),
$$
where $A,B$ have modulus at most one and $P$ is any real polynomial of degree at most $D$. All three can be chosen separately on each record of the valuations through $Y$ at the undeleted arguments of (1). There is no lower bound on the size of an individual record. Thus even the **sum of absolute values** of the separate sums on records can be tested after division by $|\mathcal T|$.

A bias $\rho>X^{-\kappa}$ gives at least $(\rho-X^{-\kappa})|\mathcal T|/(2(m+3))$ distinct times with a forbidden output on the original pair. It would suffice to get a bias $X^{-o(1)}$ along an unbounded sequence of scales, for instance an inverse power of $m$. This is a sufficient criterion. The proof does not give such a bias.

## 2. Power saving at the deleted argument

Its coefficient modulo one is
$$
 \beta=\begin{cases}
       -2^{-\ell-3},&\ell-G\le-3,\\
       2^{-b-3}(1-2^{-G}),&\ell-G\ge .1m.
       \end{cases}
 \qquad 2^{-b-4}\le|\beta|\le2^{-b-3}.
$$

We first work without the restrictions defining $\mathcal S$. On $X<z<4X$ with the four prime conditions, the sum of
$$
              A(p,u,s)B(q,u,s)e\big(v\beta\varphi(z)+P_*(z)\big)
$$
over any interval of $z$, with any further single congruence on $z$, is $O(X2^{-\nu m})$ for some $\nu>0$ depending only on $D$. Here $P_*$ has degree at most $D$ and the weights are fixed functions as above without a valuation record. We can decrease $\nu$ at will. The congruence indicator is an average of linear characters and the interval costs $O(m)$ in absolute Fourier coefficient sum as in the [box reduction](paired-deletion.md#3-reduction-to-a-polynomial-sum).

To prove this, split $s_0,w,p,q,u$ into dyadic boxes with lower endpoints $S_0,W_0,P_0,Q_0,U_0$ of product $\asymp X$. Use only boxes intersecting the indicated ranges. For fixed $s_0,w$ with $w$ prime and $w\nmid s_0$, the largest-prime rules on $p,q,u$ are separate restrictions. Multiplicativity gives the phase
$$
 v\beta\varphi(s_0)(w-1)(p-1)(q-1)(u-1)+P_*(s_0wpqu).
$$
Fix a small $\xi>0$. If the absolute sum in $p,q,u$ exceeds $2^{-\xi m}P_0Q_0U_0$, the [three-variable inverse estimate](paired-deletion.md#4-three-variables-and-the-constant-term) gives
$$
  \left\|a'\beta\varphi(s_0)(w-1)\right\|
           \le\frac{\Delta}{P_0Q_0},\qquad
              1\le a'\le\Delta,\qquad \Delta=2^{O_D(\xi m)}.      \tag{3}
$$
Indeed the three side lengths exceed all the powers of $2^{\xi m}$ required there on choosing $\xi$ small enough. The factor $|v|\le 2^{h/2}$ is absorbed in $\Delta$. Take $\xi$ sufficiently small that $\Delta\le2^{.001m}$, including the losses in that proof.

Now fix $s_0$ and $a'$. Put $t=a'|\beta|\varphi(s_0)$ and $\rho=\Delta/(P_0Q_0)$. The choice of the fourth interval gives
$$
 S_0\ll 2^{b-.040m},\qquad S_0W_0\gg 2^{.955m},\qquad
 t\ll 2^{-.039m},\qquad W_0t\gg 2^{.055m}/m.
$$
For the last bound use $\varphi(s_0)/s_0\ge1/(1+\log_2 s_0)$ by ordering the distinct prime factors. Thus the number of **integers** $w$ in this box satisfying (3) is
$$
       O((1+W_0t)(1+\rho/t))\ll W_0(t+\rho).
$$
This counts integers in a union of intervals around consecutive levels of the linear function $t(w-1)$. Since $\rho\ll 2^{-.014m}$, even summing over $a'$ gives $O(W_0 2^{-.012m})$ exceptions. Use the trivial bound on those slices. On the other slices use the inverse estimate by contraposition. The polynomially many boxes and the interval expansion leave the asserted saving for some $\nu>0$.


## 3. Retaining the saving on the forced starts

Let $Z$ count candidates in the interval and progression of $\mathcal S$ before the exclusions. The [paired construction](paired-band.md#2-the-two-sets-of-congruences) gives a progression of modulus at most $2^{O(\lambda^2 m)+o(m)}$ and prime factors $\le2^{O(\sqrt m)}$, and an interval of length $X2^{-O(h)}$. In particular
$$
                      Z\ge X2^{-O(\lambda^2m)-o(m)} .
$$
Choose $\lambda$ small enough to meet the paired theorem and make the loss in the exponent less than $\min(\nu/10,.001)m$. Write $R(n)$ for the number of primes witnessing an exclusion. At each such prime at most $2H$ residues are excluded, with $H=k+h+6$. The prime lies between $40H$ and $y=2^{8(H+\lceil\log_2 m\rceil)}=m^{O(1)}$. The independent sum of the excluded probabilities is $\sigma=O(h\ln m)$, even using the harmonic sum over all integers. The independent survival product $P_0$ is at least $\exp(-2\sigma)$.

Use the Bonferroni polynomial $\sum_{j=0}^{J}(-1)^j\binom{R(n)}j$ with $J=\lfloor c m/\log_2 m\rfloor$, for a small fixed $c>0$. The absolute pointwise error is at most $\binom{R(n)}{J+1}$. Expansion including this error bound involves at most
$$
     (1+2Hy)^{J+2}\le 2^{C c m}
$$
progression prescriptions, for an absolute $C$. On the base progression the summed error is at most
$$
 Z\frac{\sigma^{J+1}}{(J+1)!}+2^{Ccm}\le Z2^{-cm/2}+2^{Ccm}
$$
for large $m$, by counting each prescription using the Chinese remainder theorem. Take $Cc<\min(\nu/10,.001)$. This proves $|\mathcal S|\sim ZP_0$. The same comparison when requiring a fixed product $pquw$ to divide $z$ gives a count $(1+o(1))ZP_0/(pquw)$ uniformly. Indeed the primes are fresh and $pquw\le 2^{.965m}$.

Summing over the four primes gives $\gg|\mathcal S|$ by Mertens' estimate, since each reciprocal sum is bounded below by a positive constant uniformly in $b$. Each $z$ has only boundedly many such representations. Repeated primes in the four intervals occur on $O(X2^{-.005m})$ integers, by summing $4X/p^2$ over $p>2^{.005m}$. This proves the asserted size of $\mathcal T$.

For any one additional progression on $n$, the estimate in Section 2 now gives
$$
 \frac1{|\mathcal T|}\left|\sum_{\substack{n\in\mathcal T\\ n\text{ in the progression}}}
              A(p,u,s)B(q,u,s)e\big(v\beta\varphi(z)+P(n)\big)\right|
                                  \le 2^{-\nu_1m}               \tag{4}
$$
for some $\nu_1>0$. In fact apply Section 2 to each expanded prescription after substituting $n=(z-\ell)/3$. The normalized error of the sieve is $O(2^{-cm/2}/P_0+2^{Ccm}/|\mathcal T|)$, since the original summand has modulus at most one. Both costs leave a power saving. All polynomial twists in this estimate can include arbitrary linear characters.

Use the [maximal valuation argument](paired-deletion.md#6-removing-the-contribution-from-small-primes-and-all-prime-cofactors) at each prime through $Y$. It refines the complete record into at most $\prod_{p\le Y}O(m^2p)=2^{O(\eta m)}$ progressions, since there are $O(m)$ arguments. Take $\eta$ sufficiently small that this is at most $2^{\nu_1m/4}$. Arguments with $r_a=1$ occur at only $O(m)(2m+1)^{\pi(Y)}=2^{O(\eta m)}$ starts, by enumerating all possible exponents and using injectivity at each slot. Decrease $\eta$ if necessary so that their proportion in $\mathcal T$ is $\le 2^{-m/2}$.

## 4. Accounting for the deleted ranges

Work on one refined record. Use the sum of absolute coefficients in a representation by real additive characters $e(\alpha n)$ as a cost, denoted by $\|\cdot\|_A$ with any displayed upper bound understood to use a specific representation. Costs add under addition and multiply under multiplication as upper bounds. Progression indicators cost one by the finite character identity. We will approximate certain exponentials on $\mathcal T$ by sums of characters with controlled cost. The approximations only need to work on the record in question.

Write $t_n=8^{n-1}(8^g-1)S$. Off the exceptional $r_a=1$ starts, we have
$$
 t_n\equiv \beta\varphi(z)+C(n)-V(n)
               +R_\infty(n)+\sum_{i=K-2}^{m-6h}R_i(n)
               +O(2^{-m})\pmod1,                               \tag{5}
$$
where $C$ is affine on the record. Indeed prior terms through $i=K-3$ are integral by the paired divisibilities at offsets $i+3$ and integrality for $i\le-3$. Truncate the full sum after $i=2m$, with the displayed tail error. In the range of (1) use
$$
        \varphi(a)=\varphi(d_a)(a/d_a-1)-
                       \sum_{f\mid r_a,\ 1<f<r_a}\varphi(d_a f).
$$
The first term is affine. The parts with $d_a f\le B_i$, including the minus sign and both window weights, form $R_i$. The treatment of the later terms defining $R_\infty$ is given below.

### Small proper divisors

For all the indicated $i$, write $\sigma_i=1-\log_m i+\epsilon/2$. This stays between $\epsilon/2$ and $3/4$ for all large $m$. For $a\le4X$, ordering its distinct prime factors gives
$$
 \sum_{d\mid a}d^{-\sigma_i}
 \le\prod_{p\mid a}(1-p^{-\sigma_i})^{-1}
 \le \exp\big(O_\epsilon(m^{1-\sigma_i})\big)
 = \exp\big(O_\epsilon(i m^{-\epsilon/2})\big).
$$
Consequently
$$
 \sum_{d\mid a,\ d\le B_i}\varphi(d)
       \le B_i^{1+\sigma_i}\sum_{d\mid a}d^{-\sigma_i}
       \le 2^{(1-\epsilon/5)i}
$$
for sufficiently large $m$. The exponent in $B_i^{1+\sigma_i}$ is $i(1-\epsilon/(2(2-\log_m i+\epsilon)))$. Since $i\gg\sqrt m$ and $|v|$ is polynomial in $m$, we obtain
$$
           |vR_i|\le 2^{-\epsilon i/6},\qquad
           \|v R_i\|_A\le 2^{O(i)} .                            \tag{6}
$$
For the cost, on this record each candidate $d=d_a f\le B_i$ with $f>1$ contributes a fixed coefficient times the indicator $d\mid a$. This is sufficient since $d<a$ and the small part is fixed. Sum $|v|2^{-i-3}\varphi(d)$ over all candidates in the two slots. Any further fixed subset of these small divisors could be treated in the same way.

### The late slots

For $m-6h<i\le m+h$ both arguments are among the [high slots](paired-band.md#3-the-shared-high-slots). The primes through $y$ dividing them are fixed on $\mathcal S$, so with $c_a$ the corresponding fixed product of $(1-1/p)$ we have
$$
                  |\varphi(a)-a c_a|\ll Xm/y.
$$
Include the weighted $a c_a$ in $C$. Use the remaining differences and the full terms $m+h<i\le 2m$ in $R_\infty$. The pointwise bound is
$$
        |v R_\infty|\ll 2^{h/2}\big(2^{6h}m/y+2^{-h}\big)
                               \le m^{-3}.                     \tag{7}
$$
Also $\|v R_\infty\|_A\le m^{O(1)}$. Indeed $a/X$ on the scan interval has cost $O(m)$ by finite Fourier expansion, extending by zero elsewhere in a cyclic group of length $2^{2m}$. Its total variation including the two ends is bounded, so summation by parts bounds the normalized coefficient at $j\ne0$ by $O(1/\min(j,2^{2m}-j))$. The other factor
$$
                     \frac{\varphi(a)}a=
                  \sum_{d\le4X}\frac{\mu(d)}d\mathbf1_{d\mid a}
$$
costs $O(m)$ by the harmonic sum. Summing with the slot weights proves the cost claim since $2^{6h}=m^{O(1)}$.


## 5. Expanding the errors and testing for a hit

Use weights $w_i=i$ and $w_\infty=\log_2 m$. By (6) and (7), for some $a_0>0$ and $C_0>0$ we have
$$
       \sum_j 2^{a_0 w_j}|2\pi v R_j|=o(1),\qquad
       \sum_j 2^{-C_0w_j}\|2\pi v R_j\|_A=o(1)
$$
where $j$ includes $\infty$. The pointwise assertion holds on the current record in $\mathcal T$. In the product of the exponential series for $e(v R_j)$ retain the monomials with $\sum_j w_j k_j\le \tau m$, where $k_j$ are the nonnegative degrees. Call the resulting finite character sum $F$. Then
$$
        \left|F-e\left(v\sum_j R_j\right)\right|
                     \le 2\cdot2^{-a_0\tau m},\qquad
        \|F\|_A\le 2\cdot 2^{C_0\tau m}.
$$
For the first bound multiply the absolute Taylor terms by $2^{a_0\sum w_j k_j}$ and sum over all degrees. For the second multiply costs by $2^{-C_0\sum w_j k_j}$ and do the same. Each resulting product is $\exp(o(1))$. Choose $\tau>0$ so that $C_0\tau<\nu_1/4$.

If the full readings have no hit through $n+m+2$, the [three-step lemma](five-weights.md#2-the-local-implication) gives $\|2t_{n+j}\|\le28/1024$ for $0\le j\le m$. The nearest integers multiply by eight, and the half-integer possibility at $n$ would give four because $4\mid n,g$. Thus $\|t_n\|\le(14/1024)8^{-m}$. By (5), away from hits and exceptional starts,
$$
        e(vV(n))=e\big(v\beta\varphi(z)+v C(n)\big)F(n)
                             +O(2^{-a_0\tau m}+|v|2^{-m}).
$$
On hitting starts compare first with the exact unit exponential, losing at most two, and only then approximate it by $F$. The same comparison works at the exceptional starts using the affine expression and the small-divisor indicator formulas to define the comparison phase there. In particular the Taylor error bound holds also there, since $B_i<a$.

Finally apply (4) to each character of $F$, absorbing $vC$ into the polynomial twist. Even after summing over all records the normalized cost is at most $2\cdot2^{-\nu_1m/2}$. The errors above and the exceptional proportion are absorbed by $X^{-\kappa}$ for some sufficiently small $\kappa>0$. This proves (2).

The unsolved step is to bound the bias of (1) **from below**. All the estimates on an individual deleted site and the expansions of discarded terms are compatible with complete cancellation in the remaining sum.

## 6. Finite check of the split

The [integer verifier](experiments/paired_power.py) uses the [1,726 starts on seven strict pairs](paired-band.md#4-checking-the-omitted-bits-on-seven-strict-gaps) selected with illustrative masks. It checks the two signs, the odd pairing at the initial depth and the decomposition of both windows through offset 64, including the edge and smooth terms exactly. It uses $\ell=\lfloor m/2\rfloor$, $Y=7$, $2\le i\le m-4$ and $\epsilon=1/8$. The table gives the modulus of the empirical mean of $e(V)$ at frequency one. The three columns use all proper divisors in this range of offsets, just $d_a f>B_i$, and just $d_a f\le B_i$, respectively.

| $m$ | $g$ | Starts | All | Large | Small |
|---:|---:|---:|---:|---:|---:|
|17|120|21|.11693|.10978|.99407|
|18|2420|29|.01721|.01513|.99561|
|19|6208|69|.10232|.10607|.99361|
|20|4140|110|.12787|.13124|.99335|
|21|4020|202|.08403|.08236|.99366|
|22|5336|460|.05494|.05598|.99449|
|23|1228|835|.03546|.03730|.99346|

These small examples illustrate the split. The small terms have little effect on the empirical modulus here. The examples do not impose the asymptotic sieve or the four prime conditions. The observed biases of the large terms alone give no lower bound at unbounded scales.
