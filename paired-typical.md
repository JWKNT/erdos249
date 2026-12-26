# The typical residue and the transition in its binary digits

A few very large residues can account for almost all the [mean square](paired-mean.md). We identify the scale at a typical start. The answer is a distribution, even after taking a logarithm. The prime giving the first substantial change in a boundary totient determines both the size and the sign. At smaller binary moduli there is a transition from a point mass to uniform distribution.

The boundary law below is unconditional. It transfers to the **actual integer residues** on their bounded part, without assuming anything about the binary digits of the totient series. Avoidance would put every start in this part. The estimates are local, valid even inside every block of $\lfloor(\ln m)^{\ln\ln\ln m}\rfloor$ consecutive trials for large $m$.

## 1. Definitions and results

Use [the same strict pair and scan](paired-frequency.md), including the [gap lemma with the larger prescribed divisor](paired-gap-primes.md#4-bringing-the-cutoff-closer-to-the-prescribed-primes). Write
$$
 B=\ln m,\qquad W=\ln B,\qquad b=\ln2,\qquad A=3n+J,\qquad
          G=3g,\qquad B_J=2^{J+3}.
$$
In particular $p\mid G$ for all primes $p\le .005B$, $G/X\ll m^{-1/24}$, $12\mid J$ and $2m\le J\le m^{1.04}$. The two positions and their original odd pairing are unchanged.

Use all multiples of four $n$ with $n,\ldots,n+J+2$ in the scan. Write $R$ for the signed representative modulo $B_J$ of the [odd proper-divisor numerator](paired-one.md#1-the-test), using the [one extra offset](paired-one.md#5-including-all-starts-with-at-most-one-extra-offset) where necessary. On any interval avoiding that offset the unmodified definition works. With $c_i=G$ for odd $i$ and $G/2$ otherwise, let
$$
             T=\sum_{h\ge1}2^{-h}
                \big(\varphi(A+G+h)-\varphi(A+h)-c_{J+h}\big).
$$
Since the same affine difference is used at the possible extra offset, [the exact congruence](paired-boundary.md#1-the-constant-and-a-computable-upper-bound) holds at all these starts. We have
$$
       R-T\equiv -B_J t_n\pmod{B_J},\qquad
               t_n=8^{n-1}(8^g-1)S.                            \tag{1}
$$
We have $|T|<3X$ for large $m$. A nonhitting start obeys $|R-T|\le (14/1024)B_J8^{-J}$.

Take a uniform trial in any interval $I$ of $N$ consecutive such multiples of four, where
$$
                       \ln N/\ln B\longrightarrow\infty.
$$
All $o(1)$ errors in the distribution statements are uniform over the location of $I$. Put
$$
        \mathcal L=\{|R|\le4X\},\qquad \lambda_I=\Pr_I(\mathcal L).
$$

**Size law.** For each fixed $s\ge0$,
$$
 \Pr_I\left\{|R|\le \frac X{B\exp(s\sqrt W)}\right\}
             =\lambda_I e^{-s^2/b}+o(1).                        \tag{2}
$$
Requiring either particular sign on the left divides the main term by two. For $T$ in place of $R$ these statements hold with $\lambda_I=1$ always. Under avoidance $\lambda_I=1$ for $R$ as well. In that case the median of the absolute value is
$$
                   \frac X B\exp\big(-(b+o(1))\sqrt W\big),
$$
since $e^{-b}=1/2$. Unconditionally at least $1-e^{-s^2/b}-o(1)$ of the residues exceed the threshold in absolute value.

**Binary moduli.** Let
$$
      M(s)=2^{\left\lfloor\log_2(X/B)-s\sqrt W/b\right\rfloor}
$$
for fixed $s\ge0$. For fixed distinct $s_1,\ldots,s_k\ge0$ and any fixed integers $v_1,\ldots,v_k$ not all zero put $s_*=\max_{v_j\ne0}s_j$. Then
$$
 \mathbb E_I\left[\mathbf1_{\mathcal L}
      e\left(\sum_{j=1}^k v_j R/M(s_j)\right)\right]
          =\lambda_I e^{-s_*^2/b}+o(1),\qquad e(x)=\exp(2\pi i x).
                                                                    \tag{3}
$$
Again $T$ satisfies the law unconditionally without the indicator and with coefficient one. Under avoidance one can drop the indicator in (3). The phases can then be computed from **just the last $\log_2 M(s_j)$ slots** of each integer list, as all earlier weights vanish modulo $M(s_j)$.

Equivalently, with avoidance, take a random variable $Z$ with $\Pr(Z>s)=\exp(-s^2/b)$ for $s\ge0$. At scales $s_j<Z$ put zero on the circle. At scales $s_j>Z$ use independent uniform points. This is the joint limiting law of the fractions $R/M(s_j)$ modulo one, by their Fourier coefficients. For example at $s=b$ a single fraction has limiting law half mass at zero and half uniform. This mixture describes weak convergence, without a claim that half the finite residues are exactly divisible by $M(b)$.

## 2. The prime that supplies the first change

At a prime $p\nmid G$ put a point of sign $+$ for $p\mid A+h$ and of sign $-$ for $p\mid A+G+h$, at each $h\ge1$ where it occurs. Place this point at
$$
             \left(\frac{bh}{\sqrt W},
                        \frac{\ln(p/B)}{\sqrt W}\right).
$$
Use the sum of its coordinates as its cost. Thus its basic contribution $2^{-h}/p$ equals $B^{-1}$ times $\exp(-\sqrt W\cdot\text{cost})$. On every fixed bounded portion of the positive quadrant the two sets of points tend to independent Poisson processes, each with intensity $1/b$ per unit area. Points with a negative second coordinate have probability $o(1)$ of appearing in the relevant range of $h$. The triangle of cost at most $s$ has area $s^2/2$, giving the survival probability $e^{-s^2/b}$ for the smallest cost.

More explicitly, for any fixed $L>0$ look at costs through $L$ and the first $O_L(\sqrt W)$ slots. With probability $1-o(1)$, when there is a first point of cost at most $L$, its slot $h$ and prime $p$ give
$$
       T=(1+o(1))\,\sigma\, A\,2^{-h}
                \prod_{\substack{q\le .005B\\q\mid A+h}}(1-1/q)\,/p,
                    \qquad \sigma\in\{1,-1\}.                  \tag{4}
$$
Here and below relative convergence in probability means that for any fixed positive tolerance the proportion failing the stated approximation tends to zero. Thus the sign is positive when the first point is in the lower window. The same statement holds with $R$ on $\mathcal L$, with errors in absolute probability on the full interval. This furnishes an individual prediction on almost all these trials.

## 3. A model valid in short intervals

It suffices throughout to prove the laws on intervals with $N\le m^{1/2}$. Longer intervals can be partitioned into pieces of comparable lengths between $m^{1/2}/3$ and $m^{1/2}$, ignoring rounding. Fix $L>0$ at least as large as all scales being tested. Use
$$
   K=\lceil(L+2)\sqrt W/b\rceil,\qquad
   Y=B\exp((L+3)\sqrt W),\qquad
   z=\exp((L+3)\sqrt W),\qquad P_0=BW^4 .
$$
For large $m$ we have $z<.005B<P_0<Y$. Use only primes in
$$
   \mathcal P=\{P_0<p\le Y:p\nmid G+e\ \text{for }|e|\le K\}.
$$
At each such prime the $2K$ possible slots occupy distinct residues in the variable $n/4$. In the independent model take each of the $2K$ hits with probability $1/p$ and otherwise no hit, independently over these primes. For primes $q\le z$ use independent uniform residues of $n/4$ modulo $q$, separately from the other model variables. The corresponding classes at two and three in $A+h$ are fixed by $12\mid A$.

Here are error details to justify both the short intervals and the precision needed for (3). Write $f(a)=\varphi(a)/a$. For $3\le u\le m$ and $1\le h\le 3m$, either list $a=A+h,A+G+h$ satisfies
$$
            \mathbb E_I\sum_{p\mid a,\ p>u}\frac1p
                            \ll 1/u+ (W+1)/N                     \tag{5}
$$
by counting divisibility in the interval. Indeed each such prime costs at most $1/p+1/N$ in probability. For the $1/N$ terms sum only over primes dividing the product of the $N$ slots of this type, whose logarithm is $O(mN)$. Primes through $mN$ have reciprocal sum $O(W+1)$ by Mertens' estimate, and the rest sum to $O(1)$. For $h>K$ the difference of ratios is bounded by the two reciprocal sums over primes not dividing $G$, which all exceed $.005B$. Thus after dividing $T$ by $X$ the expected absolute cost of these slots is
$$
       O\left(2^{-K}(1/B+(W+1)/N)+(G+1)/X+2^{-3m}\right)
                           =o(B^{-1}e^{-L\sqrt W}).
$$
We replaced each linear prefactor by $A$ and bounded the tail after $3m$ geometrically. Similarly primes above $Y$ in the first $K$ slots have negligible cost by (5).

The probability of a hit from $(.005B,P_0]$ on any of those $2K$ slots is
$$
        O\big(K(\ln W/W+P_0/N)\big)=o(1)
$$
by the prime number theorem or a dyadic upper bound for primes. Likewise the exclusions $p\mid G+e$ from $(P_0,Y]$ cost $O(K^2 W^{-4}+K Y/N)=o(1)$ by [the gap estimate (4)](paired-gap-primes.md#4-bringing-the-cutoff-closer-to-the-prescribed-primes). The expected number of remaining hits is bounded since $\sum_{P_0<p\le Y}1/p=O_L(1/\sqrt W)$. The probability of two such primes hitting one slot is $O(K/W+K Y^2/N)=o(1)$ by the Chinese remainder theorem. In fact the same estimate rules out hits on opposite sides at the same $h$.

Discard these exceptional events. The common factors of the two ratios from $q\in(z,.005B]$ can be dropped. When one side has a prime hit $p\in\mathcal P$ at a slot, the error in the difference of ratios from this omission is bounded by $P_0^{-1}\sum_{q\mid A+h,\ q>z}1/q$. Otherwise both truncated ratios agree. Apply (5) again. In particular writing $F_z(a)=\prod_{q\le z,\ q\mid a}(1-1/q)$ over primes, we have in probability
$$
 \frac{T}{X}=
     \frac{A_*}{X}\sum_{(h,p,\sigma)\ {\rm hit}}
          \sigma\,2^{-h} F_z(A+h)/p
                     +o_{\Pr}(B^{-1}e^{-L\sqrt W}),              \tag{6}
$$
where $A_*$ is any one value of $A$ in the interval. Freezing $A$ costs $O(N/X)$. All hits in (6) use $\mathcal P$ and $h\le K$.

### Comparing the records

The actual record of large hits together with the small-prime divisibility data at the hit slots differs from the independent model by $o(1)$ in total variation. Recording small primes **only at the slots hit** is useful for the very short intervals here.

To check the claim, truncate inclusion-exclusion on the large hits after a fixed level $r$. For clarity, a bounded test function of the record can be evaluated by first choosing the exact set of hits and then excluding all further hits. For a prescribed set of $j\le r$ hits truncate the latter exclusion after $r-j$ terms, and ignore exact sets larger than $r$. If there are $D$ actual hits, the total absolute error is at most
$$
                        2^{r+1}\binom D{r+1}.
$$
Indeed sum $\binom Dj\binom{D-j}{r+1-j}$ over $j\le r$, adding $\binom D{r+1}$ for the ignored case. This applies to tests bounded by one and includes their dependence on small primes at the prescribed slots. The independent expected error is at most $(2C_L)^{r+1}/(r+1)!$ since the mean hit count is bounded by $C_L$. For the actual count add $O((1+2K Y)^{r+1}/N)$ from rounding by the Chinese remainder theorem, which tends to zero for fixed $r$.

In each expanded term the prescribed large hits use a modulus $d\le Y^r$. Discard inconsistent prescriptions. On this progression count hits of small primes at the selected slots, treating a prime hitting several slots as one hit labelled by its residue. There are at most $r$ labels per prime. The independent mean is $O_r(1+\ln W)$ since $\ln\ln z=O_L(1+\ln W)$. For $2,3$ one may simply insert the known divisibility data. Use the same inclusion-exclusion proof with cutoff $r'=\lceil(1+\ln W)^2\rceil$. The independent error is $o(1)$ for fixed $r$. Unconditionally on $I$ the cost for this term is
$$
      o(1)/d+O\big((2+2rz)^{r'+2}/N\big).
$$
The main error sums to $o(1)$ since the sum of $1/d$ with multiplicities from this fixed truncation is $O_{r,L}(1)$. There are $B^{O_{r,L}(1)}$ terms, and $(2+2rz)^{r'+2}=B^{o(1)}$. All rounding costs therefore vanish. Taking $r$ arbitrarily large proves the claim.

### The smallest cost

In the independent model, for fixed $0\le s<t\le L+2$ the prime band with second coordinate in $(s,t]$ has reciprocal sum
$$
                (t-s)/\sqrt W+o(1/\sqrt W).
$$
This follows by partial summation of the prime number theorem with its [classical error bound](https://teorth.github.io/expdb/blueprint/chap-prime_counting_function.html), subtracting the omitted intervals and primes as above. The number of $h$ with first coordinate in an interval of length $d$ inside $(0,L+2]$ is $d\sqrt W/b+O(1)$. Thus each type of sign has limiting mean area divided by $b$ on rectangles. The counts on finitely many disjoint rectangles, with signs distinguished, tend jointly to independent Poisson variables. Indeed at a prime the hit possibilities are exclusive, the largest total probability is $\le 2K/P_0=o(1)$, and the sum of their squares is $o(1)$ by the bounded total mean. Multiplying the joint probability generating functions gives the assertion. Rectangular approximation gives the same result for triangles and strips with boundary of area zero.

It follows that the least cost has the survival probability in Section 2 and an independent fair sign. To check (4), restrict first to a bounded number of hits with the first and second costs separated by a fixed $\epsilon>0$. The product at each slot is at least $\gg1/\ln z$ by Mertens' theorem. Hence on the event of a first cost at most $L$, all the other terms together in (6) are negligible compared with the first as $m$ grows. Use (6) with scale bound $L+1$ so the additive error is negligible also. The discarded common product over $z<q\le .005B$ tends to one in probability at all the sampled slots by (5) and the union bound. Let the bound on the count tend to infinity and $\epsilon$ to zero. Poisson convergence makes the exceptions arbitrarily small. This proves (4) and the asserted size and sign law for $T$, by using fixed cost margins around $s$ and then shrinking those margins. If there is no point through $s+\epsilon$, the terms of (6) are all negligible at the scale being tested. For the signed law, after the fixed margins send the cost cutoff to infinity. The limiting probability of no point through $L$ is $e^{-L^2/b}$, which tends to zero.

## 4. Uniform phases beyond the first cost

Take $L>s_*+1$ for (6). By total variation we can work in the independent model, with the frozen value of $A_*$. If there is no cost through $s_*+\epsilon$, the exponential in (3) with $T$ in place of $R$ tends to one in probability on this event. The strip $[s_*-\epsilon,s_*+\epsilon]$ has limiting probability of containing a point tending to zero with $\epsilon$. It remains to bound the contribution when a point has cost below $s_*-\epsilon$.

We give the cancellation argument to avoid inferring a statement about fractional parts from a relative error in (4). Use (6) itself, which is accurate to $o_{\Pr}(M(s_*)/X)$. Let
$$
         \xi=A_*\sum_j v_j/M(s_j).
$$
The largest active scale dominates this sum since the $s_j$ are distinct. Thus $|\xi|\asymp_{v} B\exp(s_*\sqrt W)$ for large $m$. Condition on the independent small-prime factors in (6) and take the expectation of its exponential over the large primes. Subtract the expectation restricted to no point of cost below $s_*-\epsilon$. In the product over $p$, the factor for the latter expectation is
$$
          D_p=1-2K/p+
          \frac1p\sum_{h,\sigma\ {\rm outside}}
                    e(\sigma\,\xi\,2^{-h}F_z(A+h)/p),
$$
where outside means cost at least $s_*-\epsilon$. The unrestricted factor adds the corresponding inside sum divided by $p$. Both are $1+O(K/p)$ and $\sum_{p>P_0}K^2/p^2=o(1)$. Taking logarithms near one, it suffices to show that the sum of all inside contributions is $o(1)$, uniformly in the small-prime data.

For each $h$ the primes in the inside range form an interval in $(P_0,Y]$ up to the gap exclusions. Restoring these excluded primes costs $o(1)$ in total as above. Write $q_h=|\xi|2^{-h}F_z(A+h)$. Throughout this interval
$$
        e^{\epsilon\sqrt W}/O_v(\ln z)\le q_h/p
                              \ll_v e^{s_*\sqrt W}.
$$
Use the [Vinogradov–Korobov prime number theorem](https://teorth.github.io/expdb/blueprint/chap-prime_counting_function.html) in the weaker form $\pi(u)=\operatorname{li}(u)+O(u\exp(-(\ln u)^{.55}))$. By partial summation the sum of $e(\pm q_h/p)/p$ differs from the integral of $e(\pm q_h/u)/(u\ln u)$ by at most
$$
       O_{v,L}\big((1+\ln Y)(1+e^{s_*\sqrt W})e^{-W^{.55}}\big).
$$
Indeed the weight derivative is bounded by $O((1+q_h/u)/u^2)$. In the integral change variables to $t=q_h/u$. Integration by parts against $e(\pm t)$ costs $O_v((\ln z)e^{-\epsilon\sqrt W}/W)$ since $1/(t\ln(q_h/t))$ is decreasing there and $\ln P_0\ge W$. Both errors still vanish after summing over $2K$ choices. This proves the cancellation. Letting $\epsilon$ decrease to zero now gives (3) for $T$.

## 5. Transferring the law without an avoidance hypothesis

The following deterministic argument handles the possibility that the unknown phase drifts far from zero. First take $N\le m^{1/2}$. In one interval, let $n_0$ be the first start with $|R|\le4X$, if any. There $|R-T|\le7X$. By (1), modulo $B_J$ this error multiplies by $2^{12}$ on increasing $n$ by four. Even over the entire remaining interval,
$$
                   7X\,2^{12N}=o(B_J).
$$
Since $R$ is the centered representative and $|T|<3X$, there is no wrap and we have exact equality
$$
         R(n_0+4j)-T(n_0+4j)=2^{12j}\big(R(n_0)-T(n_0)\big).
$$
All starts from $n_0$ until the absolute error exceeds $X/m^2$ are bounded and $R$ is within $X/m^2$ of $T$ there. From that crossing until the error exceeds $7X$ there are $O(\ln m)$ starts, after which none can be bounded. The same conclusion holds if the error is zero or a crossing is outside the interval. Thus $\mathcal L$ differs from a single subinterval with this precision by $O(\ln m)=o(N)$ starts.

If the subinterval has fewer than $\sqrt N$ starts its mass is negligible. Otherwise the uniform boundary laws apply to it since $\ln\sqrt N/\ln B\to\infty$. The error $X/m^2$ is negligible at every fixed scale used in (2) and (3). For (2) use the size law with thresholds $s\pm\epsilon$ to control possible boundary errors. At $s=0$ use only the positive margin and the trivial upper bound. This proves (2), (3) and (4) on the bounded part with absolute errors measured on $I$. Partitioning longer intervals completes the proof.

Consequently a persistent excess above $1-e^{-s^2/b}$ in the fraction exceeding the threshold in (2), on even one such interval at each of unbounded scales, forces hits. A discrepancy in any fixed harmonic of (3) without its indicator would suffice as well. The argument does not show that $\lambda_I$ is ever bounded away from one on late scans.

## 6. A local dichotomy for the median

There is a useful converse when $X$ ranges over **all integer scales** and $m=\lfloor\log_2 X\rfloor+1$. The proofs above apply verbatim. Use all the starts as in Section 1 and any allowed choice of $J$. Put
$$
 N_*=\big\lfloor B^{\ln W}\big\rfloor,\qquad
          L_*=\frac{X}{B\exp(b\sqrt W)}.
$$
Thus $\ln N_*/\ln B\to\infty$ and $N_*=m^{o(1)}$. The following two alternatives hold for the original series.

* If $S$ is rational, for every sufficiently large scale and every strict gap as above, every block of $N_*$ consecutive trials has $(1/2+o(1))N_*$ residues in $[-L_*,L_*]$, uniformly.
* If $S$ is irrational, at unbounded integer scales **every** such gap has a block of $N_*$ consecutive trials with **no** residue in that interval. In fact every absolute residue in this block exceeds $4X$.

For the first assertion, eventual integrality of $t_n$ follows since $Q_X\mid g$ and the order of eight at any fixed odd denominator eventually divides $Q_X$. Hence all starts are bounded by (1), and (2) at $s=b$ gives the assertion.

To prove the second, first consider a central scan with $n\in[.852X,.878X]$. At unbounded scales every such gap must have a time $k$ in this central scan with $\|t_k\|\ge1/16$. Otherwise at each sufficiently large integer scale choose a gap with all these norms below $1/16$. On this interval nearest integers multiply by eight since $9/16<1$. With $a$ and $d$ the first and last integer times we get
$$
 \left|S-\frac{p}{8^{a-1}(8^g-1)}\right|
                \le\frac{1}{8^{d-1}(8^g-1)}
$$
for some integer $p$. The [adjacent-scale comparison](paired-one.md#5-including-all-starts-with-at-most-one-extra-offset) applies since $.878-.852=.026>.025$, so the approximants eventually agree and $S$ would be rational.

At such a $k$ take the last $N_*$ multiples of four no later than $k$. They are eligible with their required padding. Each satisfies
$$
     \|t_n\|\ge 8^{-(k-n)}/16\ge 8^{-4N_*}/16.
$$
By (1), $|R(n)|\ge B_J 8^{-4N_*}/16-3X>4X$ since $J\ge2m$. This proves the dichotomy. In particular one can look for a missing central half of the empirical distribution on a block with length smaller than any fixed power of $m$. This still leaves the existence of the indicated blocks unproved.

## 7. Exact finite checks

Run `python3 -B experiments/paired_typical.py` for the [integer verifier](experiments/paired_typical.py). It uses the seven [finite strict pairs](experiments/paired_power.py) with $X=2^{m-1}$ and $J=12\lceil 2m/12\rceil$. It checks the original pairing, the depth inequalities, the cancellation at every slot against a separate totient sieve and the shift of the signed residue modulo $B_J$. In these small examples $D$ can be smaller than $J+3$, so we include the divisor one at **every** exceptional offset, with the sum empty when the odd part is one. An adjusted trial has at least one such offset.

| $m$ | $g$ | $J$ | Trials | Adjusted | $\lvert R\rvert>4X$ (count) | Largest delay |
|---:|---:|---:|---:|---:|---:|---:|
| 17 | 120 | 36 | 482 | 482 | 482 | 2 |
| 18 | 2420 | 36 | 974 | 974 | 974 | 3 |
| 19 | 6208 | 48 | 1954 | 1587 | 1954 | 3 |
| 20 | 4140 | 48 | 3919 | 3919 | 3919 | 4 |
| 21 | 4020 | 48 | 7852 | 7852 | 7852 | 4 |
| 22 | 5336 | 48 | 15716 | 15716 | 15716 | 3 |
| 23 | 1228 | 48 | 31445 | 31445 | 31445 | 5 |

All 62,342 trials exceed $4X$, including 367 requiring no adjustment. The delay is the number of integer time steps to the first [forbidden output](five-weights.md#1-test-on-the-same-two-positions), allowing zero. This check recomputes the five readings from the totients and Möbius values, independently of the divisor sums. For the latter, if $C(r)$ sums totients over all proper divisors of an odd $r$ including one when $r>1$, then for a new prime power
$$
 C(rp^e)=p^e C(r)+p^{e-1}\varphi(r)\qquad(p\nmid r).
$$
The first term uses all powers through $p^e$ on the old proper divisors, the second all powers through $p^{e-1}$ on the old endpoint. These finite checks verify the arithmetic and do not estimate a limiting frequency for the gaps in Section 1.
