# The bit immediately before a prime, conditional on forward information

Put $a_i=\varphi(i)/2$, $P_i=\sum_{j=3}^i2^{i-j}a_j$,
$A_m(i)=P_i\bmod 2^m$ and
$$
 V_i=1+v_2(P_i),\qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j}.
$$
Thus $A_{V_i}(i)=2^{V_i-1}$. Use
$$
 L=\ln X,\quad B=\ln L,\quad
 b=\sqrt{6B/\ln B},\quad
 a=2B-b\left(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\right).
$$

We prove a conditional distribution statement for $V_{p-1}$.
It allows the complete forward divisibility data specified below,
including the prime's residue modulo a prescribed power-sized
integer. As an application, [matching across these bits](prime-run-matching.md)
gives the same two positions for a run of consecutive midpoints.

## 1. What can be conditioned on?

Sample $p$ uniformly among primes of $I=[2.41X,2.69X]$.
All claims are uniform in a prescribed integer $1\le M\le X^{1/500}$.
Use a sufficiently small absolute $c>0$ and set
$$
 \begin{aligned}
   N&=\lfloor3B\rfloor,\qquad J=\lceil 10c\sqrt L\rceil,
       &Y&=\exp(4c\sqrt L),\\
   U&=X^{1/B^6},\qquad Z=L^{40},
       &D&=M2^{\lceil4B\rceil+4}.
 \end{aligned}
$$
Let the forward record $\mathcal F$ consist of

* $\lfloor p/X^{99/100}\rfloor$ and $p\bmod D$,
* all divisibilities $\ell\mid p+j$ for primes $\ell\le Y$
  and $1\le j\le J$,
* all divisibilities $\ell\mid p+j$ for $1\le j\le N$ at primes
  in $\mathcal R=\{Z<\ell\le U:\ell\nmid D\}$.

The first two items alone guarantee
$$
 M\mid p-p',\quad |p-p'|<X^{99/100},\qquad
 |s_{p-1+j}-s_{p'-1+j}|\le X\exp(-c\sqrt L)
                       \quad (0\le j\le N)                   \tag{1}
$$
when two primes share their record. Indeed, $a_p=(p-1)/2$
and the truncated Euler products for $a_{p+j}$ agree after
division by $p+j$. The missing factors cost $O(L/Y)$ in each
product. The contribution beyond $p+J$ to each tail is
$O(X2^{N-J})$.

**Conditional law.** Write $F(x)=1-\exp(-e^x)$. We have
$$
  \mathbb E_{\mathcal F}\sup_{x\in\mathbb R}
   \left|\Pr\left((V_{p-1}-a)/b\le x\mid\mathcal F\right)
                      - F(x)\right|=o(1).                      \tag{2}
$$
The expectation weights each record by its number of primes.
No distribution assertion about an arbitrarily chosen individual
record is needed. In particular the backward level cannot be
predicted to within $o(b)$ on a positive proportion of primes
using this entire record.

For $2\le j\le N$ put
$$
 Y_j^+=v_2(\varphi(p-1+j)),\qquad
 R_j^+=\sum_{\ell\in\mathcal R,\ \ell\mid p-1+j} v_2(\ell-1).
$$
The $R_j^+$ can be calculated from the record. For $1\le h\le N$
with $h/b\to t$ finite, put
$$
   W=\min_{2\le j\le h}(Y_j^+-j-1),\qquad
   W_*=\min_{2\le j\le h}(R_j^+-j-1),
$$
using $+\infty$ for an empty minimum. Then, for every fixed real $x$,
$$
 \begin{aligned}
   W_*&\le W\le W_*+O(\ln B)\quad\text{with probability }1-o(1),\\
   \Pr(W_*>a+bx)&\longrightarrow
                       \exp(-(e^t-1)e^x).                    \tag{3}
 \end{aligned}
$$

## 2. Making the backward divisibilities independent

For $0\le i\le N$ record the divisibilities $\ell\mid p-1-i$
at $\ell\in\mathcal R$. Call this vector $\mathcal B$. Its
comparison law $\mathcal B_0$ uses independent uniform **unit**
residues at these primes, independently of the actual
$\mathcal F$. We claim
$$
        d_{\rm TV}((\mathcal F,\mathcal B),
                        (\mathcal F,\mathcal B_0))=o(1).        \tag{4}
$$
An analogous claim holds for the vector of forward hits in
$\mathcal R$ at $1\le j\le N$ taken **by itself**, without
conditioning on anything that discloses these hits.

### A bound for interval weights

Take $Q=X^{1/100}$. Use a smooth approximation to the indicator
of each of the $O(X^{1/100})$ location intervals cut out of $I$,
in the variable $p/X$. Take disjointly supported smooth functions
$w_j$ between zero and one, equal to one except within
$X^{-1/50}$ of the respective endpoints, with derivatives of
order $l$ bounded by $O_l(X^{l/50})$. Replacing the sharp intervals
costs $o(X/L)$ integers in total.

With $\mathcal P_w f=X^{-1}\sum_p(\ln p)w(p/X)f(p)$ we have
$$
   \sum_{q\le Q}\sum_{\chi\bmod q}^{*}
       \sum_j |\mathcal P_{w_j}\chi|\ll1 ,                    \tag{5}
$$
where the star indicates primitive characters. Choose complex unit
coefficients separately for each $\chi$ to make the inner sum
the modulus of a single twist with a weight $w_\chi$ satisfying
the same support, size and derivative bounds. Use the
[smoothed explicit formula](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
with these weights. Their Mellin transforms on
$-1/2\le\Re s\le 1$ are bounded by
$$
               O_l\big((1+|\Im s|X^{-1/50})^{-l}\big).
$$
The prime-power correction is $O(Q^2X^{-1/2}L^2)$ in total.
The residue at zero and the integral on $\Re s=-1/2$ cost
$O(Q^2(X^{-1}L+X^{-3/2+1/50}L))$ by the functional equation.
The total contribution from zeros to the left of $1/2$ is
$O(Q^2X^{-1/2+1/50}L)$ by the local zero count. Above height
$T=X^{1/20}$ the same count and $l=10$ give
$O(Q^2TL(TX^{-1/50})^{-10})=o(1)$. For the rest with
$j\le (1-\Re\rho)L<j+1$ use the
[log-free density bound of Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
with exponent $5/2$. The count is
$\ll(Q^2T)^{(5/2)(j+1)/L}=\exp(0.175(j+1))$,
and each costs $O(e^{-j})$. This proves (5), including the
principal main term. The estimate includes any exceptional
character.

### Testing the two records together

For each location interval take an arbitrary test $f$ of the
remaining records bounded by one in modulus. Subtract from it
the result of averaging its backward argument against
$\mathcal B_0$, and call the difference $G$. Consider first
the uniform unit group at the lcm of $D$ and all primes being
tested. It has independent local coordinates for different
primes. Every multiplicative Fourier coefficient of $G$ on
this group is $o(1)$ uniformly.

Indeed, if the character is nontrivial at any
$\ell\in\mathcal R$, fix all other residues. At this prime
there are at most $J+N+1$ hits, otherwise $G$ is constant.
Subtracting that constant costs $O((J+N)/Z)$ in the bound
for the coefficient, by orthogonality. If the character is trivial
at every prime in $\mathcal R$, fix the outside coordinates.
At such a prime $\ell$ the backward hits and forward hits are
mutually exclusive since $\ell>J+N+1$. Changing their joint law
to the product of their marginals costs
$O(J(N+1)/(\ell-1)^2)$ in total variation, by summing the
probabilities of a hit on both sides in the product law and the
corresponding changes on the axes. The sum is $O(J(N+1)/Z)=o(1)$.
After this change the conditional average of $G$ vanishes.

To transfer the coefficient bound to primes, use the
[record approximation](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
on two disjoint ranges. Keep $D$ in full and remove its prime
divisors from the two ranges. Through $Y$ allow up to $J+N+1$
hits per prime, retaining full small residues, and on $(Y,U]$
allow $2N+1$ hits. On the latter range simply stop the dyadic
blocks in the proof at $Y$, intersecting the last block with
$(Y,U]$. Its prime reciprocal sum only decreases.
This gives polynomials $P_G$ with $|G-P_G|\le E$, $E\ge0$,
$\mathbb E E=o(1)$ in the unit model, with log conductors for
both polynomials bounded by
$$
         \ln D+O((J+N+1)\ln Y+(2N+1)\ln U)\le\ln Q .
$$
The last inequality uses sufficiently small $c$, since
$B\ln U=o(L)$. For clarity the two approximations can be
combined by expanding $G$ over pairs of exact records, using
the product of their nonnegative approximations. In either
range let $E_i$ be the sum of bounds for the absolute errors
on all individual record indicators. The linked construction
gives $\mathbb E E_i=o(1)$, counting unretained records by
the single hit-count majorant. The sum of approximations is
at most $1+E_i$. Thus $2(E_1+E_2+E_1E_2)$ suffices for $E$
by independence. These estimates apply for each fixed residue
at $D$ and one can use the same error majorant throughout.

Every coefficient of $P_G$ and $E$ is therefore $o(1)$.
Although the polynomials may vary with the location interval,
(5) bounds the sum of their weighted prime averages by $o(1)$.
In this step distinct characters of the full group induce
distinct primitive characters and all sampled primes exceed
the primes in the group modulus. The sharp endpoints cost
$o(1)$ on the original bounded tests, and replacing $\ln p$
by $L$ costs $O(1/L)$ after normalization. The prime number
theorem now gives (4) by testing all bounded functions.
The same proof for the forward hits alone centers the test
by its model expectation and uses no other data besides location.

## 3. From the records to the first bit

Write $w_\ell=v_2(\ell-1)$ for odd primes. By the
[weighted prime estimates](prime-poisson.md#1-weighted-prime-sums),
for $z=2^{1/4}$ and
$\lambda_l=\sum_{\ell\in\mathcal R,\ w_\ell=l}1/(\ell-1)$ we have
$$
 \sum_{l\ge1} z^l |\lambda_l-B2^{-l}|\ll\ln B,\qquad
 \sum_{2<\ell\le 4X,\ \ell\notin\mathcal R}
                       \frac{z^{w_\ell}}{\ell-1}\ll\ln B .      \tag{6}
$$
Indeed $\ln\ln Z=O(\ln B)$ and $\ln\ln U=B-6\ln B$.
Discarding prime divisors of $D$ larger than $Z$ costs
$O(LZ^{-3/4})$ since $z^{w_\ell}\le \ell^{1/4}$.

As in the [Poisson coupling](prime-poisson.md#3-passing-to-independent-poisson-marks),
replace the categorical hits at $\ell$ by independent Poisson
counts of mean $1/(\ell-1)$ per shift in the unit model.
The total variation cost is $O(B^2\sum_{\ell>Z}(\ell-1)^{-2})=o(1)$.
Group by mark $l$ and couple counts of means $\lambda_l$ to
counts of means $B2^{-l}$ by sharing the smaller mean. At
each shift the total weight of unmatched marks has $z$-moment
at most $B^{O(1)}$ by (6). Thus with probability $1-o(1)$ all
changes are $O(\ln B)$ by Markov's inequality and a union bound.
Write $Z_i'$ for the resulting independent compound Poisson
sums, with independent counts at each shift $i$ and mark $l$
of means $B2^{-l}$. For the backward list this entire model can
be taken independent of $\mathcal F$, using (4) and then these
couplings. For the forward list only its marginal approximation
is asserted.

The [omitted-factor estimates (7)–(9)](prime-poisson.md#4-omitted-factors-at-the-actual-primes)
at actual primes apply to each of these shifts individually,
using (6) in place of the omitted-prime estimate there.
They give $O(\ln B)$ total omitted weight at each shift with
failure $O(B^{-5})$ per shift by taking the implied constant large.
For clarity the Brun–Titchmarsh estimate for
$\Pr(d\mid p+j)\ll 1/\varphi(d)$ at $d\le\sqrt X$ works with
either sign of $j$, since a nonunit class is impossible.
The bound for prime divisors in $(X^{1/4},X]$ is unchanged
since $p>X$. Above $X$ write $p+j=s\ell$ with $s\le4$.
Then $\ell\equiv1\bmod 2^l$ forces $p\equiv s-j\bmod s2^l$,
also for negative $j$. Use $l=\lceil8\log_2 B\rceil$ there.

Consequently the vector $v_2(\varphi(p-1-i))$, $0\le i\le N$,
differs from $Z_i'$ by at most $R=C\ln B$ in every coordinate
outside probability $o(1)$, with the $Z_i'$ independent of
$\mathcal F$. The
[positional minimum calculation](midpoint-law.md#3-locating-the-minimum-and-isolating-a-bad-past)
gives
$$
       M_0=\min_{0\le i\le N}(Z_i'+i),\qquad
       \Pr(M_0\le a+bx)\to F(x).
$$
With probability $1-o(1)$ it is below $N-R$ and the second
smallest score exceeds it by more than $2R$, by (8) there.
Thus the actual minimum is unique and determines $V_{p-1}$.
Indeed the valuation of $2^i a_{p-1-i}$ plus one is precisely
$v_2(\varphi(p-1-i))+i$, and later terms cannot attain the
minimum. This gives $|V_{p-1}-M_0|\le R$ off a set of probability
$o(1)$. Condition on $\mathcal F$ and sandwich the distribution
between the two model distribution functions at $x\pm R/b$
with additive error the conditional failure probability.
Since $R=o(b)$ and $F$ is continuous, the model convergence
is uniform. Averaging the failure probability proves (2).

For (3) use the same approximation marginally on the forward
shifts. For bounded $y$ the [single-tilt estimate](midpoint-law.md#3-locating-the-minimum-and-isolating-a-bad-past)
gives $\Pr(Z_i'\le a+by)=(1+o(1))e^y/b$ uniformly.
In taking the minimum after subtracting $j+1$ for $2\le j\le h$,
these probabilities sum to
$$
       (1+o(1))\,\frac{e^x}{b}\sum_{2\le j\le h}e^{(j+1)/b}
                        \longrightarrow e^x(e^t-1).
$$
Their maximum tends to zero, so multiplying the independent
survival probabilities gives (3), unchanged by $O(R)$ errors.
The one-sided comparison there follows from the nonnegative
omitted contributions.
