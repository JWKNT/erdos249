# A smooth limiting density for normalized totient tails

Write
$$
 T_n=\sum_{j\ge1}2^{-j}\varphi(n+j),\qquad e(x)=\exp(2\pi i x).
$$
Two results below concern the actual totient, using all its prime factors.

1. The limiting distribution of $T_n/n$ has a compactly supported $C^\infty$ density.
2. On $X\le n<2X$ we get cancellation at frequencies up to $\exp(c\sqrt{\log X})$, including on certain growing arithmetic progressions.

The argument marks large primes dividing different shifts $n+j$. Once all other divisors in a truncated model are fixed, each marked prime $p$ contributes a phase of the form $e(u/p)$. We prove the exponential sum estimate used here and quantify the transfer from the model to actual integers. The estimates do not reach the frequency of order $X$ needed for an immediate contradiction in Erdős #249. These are working proofs, with no claim of priority.

## 1. Precise statements

Let $U_p$ be independent uniform residues modulo the primes $p$, and define
$$
 Z=\sum_{j\ge1}2^{-j}
   \prod_{p:\,U_p=-j\bmod p}(1-1/p).
$$
The products exist by monotonicity and are positive almost surely, since the expected sum of the selected $1/p$ at each shift is $\sum_p1/p^2<\infty$. Logarithms are natural unless a base is indicated.

**Theorem.** As $X\to\infty$, $T_n/n$ for uniformly sampled integers $X\le n<2X$ converges in distribution to $Z$. For each fixed $A\ge1$,
$$
 |\mathbb E\, e(tZ)|\ll_A (1+|t|)^{-A}.
 \tag{1}
$$
In particular $Z$ has a $C^\infty$ density supported on $[0,1]$.

There are constants $\kappa_A>0$ and $\alpha_A>0$ such that for
$$
 2\le t\le\exp(\kappa_A\sqrt{\log X}),\quad
 1\le q\le X^{1/2},\quad p\le t^{\alpha_A}\text{ for every prime }p\mid q,
 \tag{2}
$$
one has, uniformly in the residue $a\bmod q$,
$$
 \left|\mathbb E_{n}\,e(t T_n/n)\right|
 +\left|\mathbb E_{n}\,e(t T_n/X)\right|\ll_A t^{-A}.
 \tag{3}
$$
Here the averages are uniform on $X\le n<2X$, $n\equiv a\bmod q$. This includes $q=1$ and, once $t$ is large, every power of two up to $X^{1/2}$. Constants in the proof can be very small or large as functions of $A$.

## 2. An exponential sum over primes

We give the needed estimate by differencing and a decomposition of the von Mangoldt function. It suffices to have some positive power saving for each fixed range of polynomial frequencies.

**Lemma 1.** For fixed $0<\eta<B$, some $\delta=\delta(\eta,B)>0$ satisfies
$$
 \sum_{p\in I} e(u/p)\ll_{\eta,B} P^{1-\delta}
 \quad\text{if}\quad
 I\subset[P,2P]\text{ is an interval},\quad
 P^\eta\le |u|/P\le P^B .
 \tag{4}
$$

**Integer sums.** First the same assertion holds with all integers in place of primes. We give details, also for short subintervals. We use the following elementary second derivative estimate on a subinterval of $[M,2M]$. If $f$ is real, twice continuously differentiable, and
$\lambda\le |f''|\le C\lambda$ for $0<\lambda<1/16$, then
$$
 \left|\sum_n e(f(n))\right|\ll_C M\sqrt\lambda+\lambda^{-1/2}.
$$
In fact $f'$ is monotone. Discard the intervals on which $f'$ is within $\rho=\sqrt\lambda$ of an integer. There are $O_C(M\lambda+1)$ such intervals of length $O(\rho/\lambda)$ each. On each complementary interval the sum is $O(1/\rho)$. To see this, the increments $f(n+1)-f(n)$ for consecutive indices there are monotone and stay in some $[k+\rho,k+1-\rho]$. Write $e(f(n))$ as the first difference $e(f(n+1))-e(f(n))$ divided by $e(f(n+1)-f(n))-1$. Summation by parts gives the bound, since $1/(e(x)-1)$ has size and total variation $O(1/\rho)$ on that interval, by integration of its derivative. Including endpoints gives the asserted estimate.

For $f(x)=u/x$ put $F=|u|/M$ and suppose $M^\eta\le F\le M^B$. Choose an integer $k\ge2$ bounded in terms of $B$ with
$$
 M^{-2+\gamma}\le F/M^k\le M^{-\gamma},
 \qquad \gamma=\min(\eta/2,1/4).
$$
For example take $k=\max(2,1+\lfloor\log F/\log M+1/2\rfloor)$. Apply $k-2$ forward differences, each with a positive integer step at most $H=\lfloor M^{\gamma/(2k)}\rfloor$. The second derivative of every resulting phase, on the interval where all shifts lie in the original interval, has magnitude comparable to
$$
 (F/M^k)\prod_i h_i
$$
by integrating $f^{(k)}$ over the box of the steps $h_i$. This derivative has constant sign and size between constant multiples of $M^{-2+\gamma}$ and $M^{-\gamma/2}$. The second derivative estimate saves a fixed power of $M$.

This saving propagates back through all the differences. For a sequence $z_n$ bounded by one on an interval of length at most $M+1$, extended by zero, Cauchy–Schwarz applied to $\sum_n\sum_{h=1}^H z_{n+h}=H\sum_n z_n$ gives
$$
 \left|M^{-1}\sum_n z_n\right|^2
 \ll H^{-1}+\max_{1\le h<H}\left|M^{-1}\sum_n z_{n+h}\bar z_n\right|.
$$
The number of steps is bounded independently of $M$. This proves the integer version uniformly in subintervals, with a possibly small positive saving. Fixed multiplicative constants in the frequency bounds can be absorbed by decreasing $\eta$ and increasing $B$.

**Passing to primes.** Let $*$ denote Dirichlet convolution, $\mathbf 1$ the constant function one, $\mu$ the Möbius function and $\Lambda$ the von Mangoldt function. The identities $\Lambda*\mathbf1=\log$ and $\mu*\mathbf1=\mathbf1_{\{1\}}$ follow by divisor summation. Splitting at $V=P^{1/4}$ gives Vaughan's identity in the form
$$
 \Lambda=\Lambda_{\le V}
  +\mu_{\le V}*\log
  -\mu_{\le V}*\Lambda_{\le V}*\mathbf1
  +\mu_{> V}*\Lambda_{> V}*\mathbf1 .
$$
Here subscripts restrict the arguments of the functions. This follows by expanding the last term. The first term vanishes on $I$ for $P$ large.

For the second and third terms sum first over a variable $n$ with $mn\in I$, where $m\le P^{1/2}$. The inner phase is $e((u/m)/n)$ and its frequency parameter at scale $P/m$ is $|u|/P$. This is in the integer estimate's range, with upper exponent at most $2B$. A weight $\log n$ costs $O(\log P)$ by partial summation. The outside coefficients have size at most $1+\log(2P)$ by $\sum_{d\mid m}\Lambda(d)=\log m$. Summing over $m$ gives a power saving, since $P/m\ge P^{1/2}$ and $\sum_{m\le P}1/m\ll\log P$.

In the last term group the last two factors as a single variable. Split dyadically into sums
$$
 \sum_{m\asymp M}\sum_{\substack{n\asymp L\\mn\in I}}
      a_m b_n e(u/(mn)),
$$
where the dyadic ranges are intervals $[M,2M)$ and $[L,2L)$, both $M,L\gg P^{1/4}$, $ML\asymp P$, and $|a_m|,|b_n|\le 1+\log(2P)$. Cauchy–Schwarz in $n$ followed by expansion bounds the square of the sum by
$$
 O\left(L(1+\log P)^4\sum_{m,m'\asymp M}
 \left|\sum_{n} e\left(u(1/m-1/m')/n\right)\right|\right).
$$
The inner range is the intersection of the two allowed intervals. With $\xi=\min(\eta/2,1/8)$, there are $O(M^2P^{-\xi}+M)$ pairs with $|m-m'|\le MP^{-\xi}$, which can be treated trivially. For all other pairs the integer estimate applies because
$$
 P^{\eta-\xi}\ll |u(1/m-1/m')|/L\ll P^B,\qquad L\gg P^{1/4}.
$$
Thus the sum saves a fixed power of $P$ even after summing the $O((\log P)^2)$ dyadic ranges. This proves the required cancellation with weight $\Lambda$. Prime powers of exponent at least two contribute $O(P^{1/2}(\log P)^2)$ by counting all possible bases and exponents. Partial summation removes the prime logarithm and proves (4).

We also need
$$
 \sum_{p\le y}\frac1p=\log\log y+O(1),\qquad
 \prod_{p\le y}(1-1/p)\gg 1/\log y
 \quad(y\ge3).
 \tag{5}
$$
For completeness the reciprocal product is at least $\sum_{n\le y}1/n\ge\log y$. Compare its logarithm to that of $\prod_{p\le y}(1-p^{-1-1/\log y})^{-1}$, whose product is at most $\sum_{n\ge1}n^{-1-1/\log y}\le1+\log y$. The difference is at most $2\sum_{p\le y}(\log p)/(p\log y)=O(1)$ by the mean value theorem and $1-e^{-x}\le x$. The last sum is bounded since $\sum_{p\le y}\lfloor y/p\rfloor\log p\le\log(\lfloor y\rfloor!)$ and $\lfloor y/p\rfloor\ge y/(2p)$. Expanding the logarithm of the reciprocal product proves (5).

## 3. Rapid decay in the independent residue model

Fix $A\ge1$. We will work for $t$ sufficiently large in terms of $A$, with
$$
 J=\lceil(A+4)\log_2 t\rceil,\quad y=t^{A+4},\qquad
 Z_{J,y}=\sum_{j=1}^J2^{-j}\prod_{\substack{p\le y\\U_p=-j\bmod p}}(1-1/p).
$$
We prove uniformly for $t\le u\le 2t$ that
$$
 \left|\mathbb E\,e(uZ_{J,y})\right|\ll_A t^{-A}.
 \tag{6}
$$
In fact we may fix the residues of all primes outside a band
$$
 \mathcal B=\{p:t^\alpha<p\le t^{1/2}\},
$$
where $0<\alpha<1/2$ depends only on $A$. Only the residues at primes in the band need be independent and uniform.

For $p\in\mathcal B$ we have $p>2J$ once $t$ is large. Such a prime either hits exactly one shift $j$ (the event $U_p=-j\bmod p$), with probability $1/p$ for each $j$, or hits none. Hence the probability of an assignment of hits is
$$
 \prod_{p\in\mathcal B}(1-J/p)\prod_{p\ {\rm hitting}} w_p,\qquad w_p=\frac1{p-J}.
 \tag{7}
$$
Here an assignment records only the shift for a hitting prime and the no-hit event otherwise.

Put $J_1=\lfloor(\log_2 t)/4\rfloor$. We first fix $\alpha$ small enough for the following estimate. For **any fixed** positive integer $l$, the probability of fewer than $l$ distinct hit shifts among $1,\ldots,J_1$ is $O_{A,l}(t^{-A-2})$. Indeed, take a union over at most $O_l(J_1^l)$ choices of allowed early shifts. In each case every prime must avoid at least $J_1-l$ shifts, costing in total at most
$$
 \exp\left(-(J_1-l)\sum_{p\in\mathcal B}1/p\right).
$$
By (5), the sum is $\log(1/(2\alpha))+O(1)$ with an absolute error. Choose $\alpha$ so that this lower bound exceeds $4(A+4)\log 2$. This choice is independent of $l$.

The total number of hitting primes has mean $J\sum_{\mathcal B}1/p=O_A(\log t)$. Except for probability $O_A(t^{-A-2})$ it is at most $C_A\log t$ for a sufficiently large constant. Indeed for a sum $Y$ of independent indicators with mean $\mu$ we have
$$
 \Pr(Y\ge b)\le\mathbb E\binom Yb\le\mu^b/b!\le(e\mu/b)^b .
 \tag{8}
$$

We now prove a power saving for a single marked prime. Uniformly for
$$
 t^{3/4}/(C_A'\log t)\le v\le 2t,\qquad
 S\subseteq\mathcal B,\quad |S|\le C_A\log t,
$$
where $C_A'$ is any fixed constant depending only on $A$, there is a $\delta>0$ depending on $A$ such that
$$
 \left|\sum_{p\in\mathcal B\setminus S} w_p e(-v/p)\right|\ll_A t^{-\delta}.
 \tag{9}
$$
On each dyadic interval with $P\asymp p$ in the band, $v/P\gg_A t^{1/4}/\log t$ and $v/P\ll P^{O_\alpha(1)}$. Apply (4) and partial summation with the monotone weights $1/(p-J)\ll 1/P$, and sum $O(\log t)$ intervals. Removing $S$ costs $O_A(t^{-\alpha}\log t)$. We can decrease $\delta$ so that $\delta\le\alpha/2$.

Take $l$ fixed with $\delta l>A+2$. For assignments with at least $l$ distinct early hit shifts mark one prime from each of the first $l$ such shifts, uniformly among the choices at that shift. Averaging over these marks does not change the desired expectation. We describe the summation after forgetting the marked primes. We can also discard assignments having more than $C_A\log t$ hits, as above.

Fix the list of $l$ marked shifts $j_1,\ldots,j_l$ and the unmarked assignment, with $S$ its set of hitting primes. Temporarily regard each forgotten prime as a no-hit prime. In order to reconstruct a marked assignment choose distinct $p_1,\ldots,p_l\in\mathcal B\setminus S$ for the specified shifts. The restriction to the first $l$ active shifts just requires that the unmarked assignment have no hits at earlier unlisted shifts. The total hit count is $|S|+l$. Both restrictions are independent of the chosen prime labels. If $k_i$ unmarked primes already hit $j_i$, the uniform mark contributes the factor $\prod_i(k_i+1)^{-1}\le1$, also independent of the labels.

By (7) the reconstructed weight is the probability of the unmarked assignment times $\prod_i w_{p_i}$, before the uniform mark factor. If $h_i$ is the full product at $j_i$ in the unmarked assignment, the phase changes by the factor
$$
 \prod_{i=1}^l e(-v_i/p_i),\qquad v_i=u\,2^{-j_i}h_i .
$$
All $h_i\ge\prod_{p\le y}(1-1/p)\gg_A1/\log t$ by (5). In particular each $v_i$ lies in the range of (9), and its value does not depend on any of the prime labels still to be assigned.

The remaining sum over distinct labels is bounded by $O_{A,l}(t^{-\delta l})$. To see this, expand the distinctness indicator as $\prod_{i<j}(1-\mathbf1_{p_i=p_j})$. Each term factors over connected components of the chosen equality graph. A singleton contributes $O_A(t^{-\delta})$ by (9). A component of size $s\ge2$ costs at most
$$
 \sum_{p\in\mathcal B} w_p^s\ll_{A,s}t^{-\alpha(s-1)}
 \le t^{-\delta s}
$$
up to a constant, by (5) and $\delta\le\alpha/2$. The number of graphs depends only on $l$.

For any fixed list of marked shifts, the probabilities of the admissible unmarked assignments sum to at most one. There are at most $J_1^l$ lists. Adding the discarded probabilities therefore proves (6). Although $l$ can be extremely large, it is fixed before $t$ goes to infinity.

For the full model we have
$$
 \mathbb E|Z-Z_{J,y}|\le2^{-J}+\sum_{p>y}p^{-2}
 \ll 2^{-J}+1/y .
$$
Indeed $1-\prod(1-u_i)\le\sum u_i$ for $0\le u_i\le1$ and the hit probability at any one shift is $1/p$. Since $|e(v)-e(w)|\le2\pi|v-w|$, (6) proves (1), using conjugation for negative frequencies.

## 4. Transferring the truncated model to consecutive integers

We give a finite version of the Chinese remainder comparison. The main point is to avoid multiplying every prime up to $y$ into one modulus.

Fix $q$ as in (2) with $\alpha_A=\alpha$ from Section 3. Work in any interval of consecutive integers contained in $[X,2X)$, restricting to the class $a\bmod q$. Let $M$ be the number of sampled integers there, assumed positive. Compare the following two probability spaces.

* In the first choose one of these $M$ integers $n$ uniformly and use its residues $n\bmod p$.
* In the second, for $p\mid q$ set $U_p=a\bmod p$. Use independent uniform $U_p$ at the other primes.

At every prime $p\le 2J$ record its whole residue. For $2J<p\le y$ record just the shift it hits among $1,\ldots,J$, or zero if none. Primes dividing $q$ are deterministic and omitted from the lists. For every complex function of the records bounded by one, the two means differ by at most
$$
 O_A(t^{-A-1})+\frac{\exp(C_A''(\log t)^2)}M
 \tag{10}
$$
for a constant depending on $A$.

**Proof.** A simultaneous prescription of one residue at each member of any finite subset of the primes not dividing $q$ has probability differing from that in the second model by at most $1/M$. This follows by writing $n=a+qm$ and counting $m$ on an interval using the Chinese remainder theorem. In particular any product of specified hit indicators at distinct large primes can be transferred at this cost, including extra prescribed residues at small primes. A requirement to hit some unspecified shift can be expanded into a sum over $J$ disjoint alternatives.

Group primes greater than $2J$ up to $y$ and not dividing $q$ into blocks
$$
 \mathcal B_i=(y^{2^{-i-1}},y^{2^{-i}}]\cap(2J,y],\quad i=0,1,\ldots
$$
retaining only permitted primes. There are $O_A(\log\log t)$ nonempty blocks for large $t$. The expected number of hits in each block in the second model is at most $C_A\log t$ by (5). If $p>2J$ the probability of any hit at $p$ is $J/p<1/2$.

Take $b$ the least even integer at least $C\log t$, with $C$ sufficiently large depending on $A$. In the independent model the probability of more than $b$ hits in any block is $O_A(t^{-A-2})$ by (8) and a union bound. For the integer model use the same factorial moment upper bound $\mathbb E\binom{Y_i}{b+1}$, where $Y_i$ is the count of hits in that block. Its expansion into products of hit indicators can be transferred with the error estimated below. These arguments allow both expectations to be restricted to patterns with at most $b$ hits per block, subject to (10).

For a fixed such pattern let $A_0$ denote the indicator of all specified small residues and of every required positive hit. For each block let $Y_i'$ count hits at its remaining primes and $I_i=\mathbf1_{Y_i'=0}$. The indicator of the pattern is $A_0\prod_i I_i$. Use
$$
 U_i=\sum_{k=0}^b(-1)^k\binom{Y_i'}k,\qquad
 V_i=\binom{Y_i'}{b+1}.
$$
The alternating binomial identity gives $0\le I_i\le U_i$ and $U_i-I_i\le V_i$ since $b$ is even. Thus
$$
 0\le A_0\prod_i U_i-A_0\prod_i I_i
 \le A_0\sum_i V_i\prod_{j\ne i}U_j .
 \tag{11}
$$
Both outer expressions used to approximate and bound the pattern probability, namely $A_0\prod U_i$ and the right side of (11), expand into products subject to the Chinese remainder estimate.

We bound the right side first in the independent model. Put $\pi_i=\mathbb E I_i$. Since every $J/p<1/2$ and the block mean is at most $C_A\log t$, we have
$$
 \pi_i=\prod_{p\ {\rm remaining\ in\ block}\ i}(1-J/p)\ge t^{-2C_A}.
$$
Using (8) for the factorial moment itself makes $\mathbb E V_i\le \pi_i t^{-A-4}$ by taking $C$ sufficiently large. Thus $\mathbb E U_i\le\pi_i(1+t^{-A-4})$. All blocks of remaining primes are independent of each other and of $A_0$ in this model. Consequently the expectation on the right of (11) is at most $O_A(t^{-A-2})$ times the independent pattern probability. Summing over all retained patterns preserves the bound $O_A(t^{-A-2})$.

It remains to total the Chinese remainder errors, including those for excluded patterns' factorial moments. The number of possible prescriptions at the small primes is at most $(2J)^{2J}$. Within block $i$ an expanded term uses at most $b$ prescribed hits and at most $b+1$ extra hits. For each such prime there are at most $y^{2^{-i}}$ choices and at most $J$ choices for its specified shift. Counting separately the lists of prescribed and extra hits gives an upper bound
$$
 (2J)^{2J}(1+\#\{\text{blocks}\})^{O(1)}
 \prod_{i\ {\rm used}}
 (b+2)^2( J y^{2^{-i}})^{2b+1}
 \le\exp(C_A''(\log t)^2)
$$
after adjusting the constant, since $\sum_i2^{-i}\le2$. This counts terms with their multiplicities in the expansions, including the choice of the exceptional block in (11). Each has coefficient of absolute value at most one before gathering like terms. The total error is bounded by this count divided by $M$. Applying the estimate to the two outer expressions in (11), then summing over the retained patterns and accounting for the discarded mass, proves (10).

## 5. Finite frequencies and the limiting law

In the integer model write $Z_{J,y}(n)$ for the truncated expression with $U_p=n\bmod p$. Uniformly over the progressions and intervals of Section 4, for large $X$ under (2) we have
$$
 \mathbb E_n|T_n/n-Z_{J,y}(n)|
 \ll 2^{-J}+1/X+1/y+\frac{\log(3X)}M .
 \tag{12}
$$
Indeed the ratio $(n+j)/n$ in the true tail changes the sum by at most $\sum_{j\ge1}2^{-j}j/X=2/X$. The sum of omitted weights is $2^{-J}$. For $j\le J$ the missing factors cost at most
$\sum_{y<p\le3X,\,p\mid n+j}1/p$. Such primes are coprime to $q$ since all its prime factors are at most $t^\alpha<y$. Each event has probability at most $1/p+1/M$ on the progression. Sum over primes and then shifts to obtain (12).

For a constant frequency $u\in[t,2t]$, (10) applies to $e(uZ_{J,y}(n))$. The second model satisfies (6) since no prime in the designated band divides $q$. By (12) this proves
$$
 \left|\mathbb E_n e(uT_n/n)\right|
 \ll_A t^{-A}+\frac{\exp(C_A''(\log t)^2)}M
                  +\frac{t\log(3X)}M+\frac{t}X .
 \tag{13}
$$
Choose $\kappa_A$ sufficiently small that $\exp(C_A''(\log t)^2)\le X^{1/8}$ in (2). All fixed powers of $t$ are $X^{o(1)}$ in this range. On the whole dyadic interval, $M\gg X^{1/2}$, so the first claim in (3) follows.

For the other claim partition $[X,2X)$ into $\lceil t^{A+2}\rceil$ equal intervals. In each, fix $u=t n_0/X$ with $n_0$ its real left endpoint. Replacing $tn/X$ by $u$ in $e((tn/X)T_n/n)$ costs $O(t^{-A-1})$ since $T_n/n\le1+2/n$. Each subinterval has $M\gg X^{1/2}/t^{A+2}\ge X^{1/3}$ for large $X$. Thus (13) gives the other bound in (3) upon averaging. Bounded $t$ can be covered throughout by increasing the implicit constant.

For the limiting distribution, first keep $J,y$ fixed and $q=1$. The finite residue model is the limiting joint law by the Chinese remainder theorem. The errors in approximating $T_n/n$ and $Z$ tend to zero in mean by letting first $X$, then $J,y$ tend to infinity in (12) and the tail bound of Section 3. This proves weak convergence, for instance by testing bounded Lipschitz functions. The same distribution is obtained for uniform $n\le X$ by splitting into dyadic intervals and discarding a vanishing initial portion.

For clarity, the smooth density assertion follows directly from (1). Write $\Phi(t)=\mathbb E\,e(t Z)$. The integral
$$
 f(x)=\int_{\mathbb R}\Phi(t)e(-tx)\,dt
$$
has continuous derivatives of every order by absolute convergence after multiplication by any power of $t$. Inserting $e^{-\pi s^2t^2}$ in the integral gives the density of $Z$ plus an independent Gaussian of density $s^{-1}e^{-\pi x^2/s^2}$ by the Gaussian Fourier integral and Fubini. As $s\downarrow0$ these densities converge uniformly to $f$ by dominated convergence, and the convolved laws converge weakly to the law of $Z$. Testing compactly supported continuous functions identifies $f$ as the density, which must vanish outside $[0,1]$.

## 6. Distance from the irrationality question

For example, take $t=t(X)\to\infty$ with $t\le\exp(\kappa_1\sqrt{\log X}/2)$. The fractional parts of $T_n/(X/t)$ on the dyadic interval tend to the uniform distribution, also on any progressions in (2) with $A=1$ at frequency $t$. Indeed each fixed positive multiple of $t$ eventually satisfies the frequency bound and allows the same progressions, so (3) kills every nonconstant Fourier mode. Approximation by trigonometric polynomials gives the conclusion for continuous periodic tests.

If $S=\sum_{m\ge1}\varphi(m)2^{-m}$ is rational, then for the odd part $b$ of its denominator we have $bT_n\in\mathbb Z$ for all large $n$, since $T_n=2^n S-\sum_{m\le n}2^{n-m}\varphi(m)$. The phase $e(bT_n)$ corresponds to $t=bX$ in the second average of (3). Even a bound strictly below one there, for arbitrarily large $X$ at each fixed odd $b$, would contradict rationality. The range in (2) stops at $X^{o(1)}$, and equidistribution after division by a growing modulus is compatible with integrality of $bT_n$.

In this proof a quantitative obstacle is that the combined count in (10) grows as $\exp(O_A((\log t)^2))$. The number of shifts at frequency $t$ is of order $\log t$, and comparing their joint small-prime patterns by direct residue counting produces the extra logarithm. Neither the limiting density nor this comparison controls individual binary carries to unit accuracy.

**The scale of the joint-record comparison is intrinsic.** Consider just $q=1$ and the same $J,y,\alpha$ as above, allowing $t$ to increase beyond (2). Let $\mathcal S_X$ be the set of full record patterns from Section 4 realized by at least one integer in $[X,2X)$. It has cardinality at most $X+1$. In the independent model the number of primes in $(t^\alpha,t^{1/2}]$ hitting any of the $J$ shifts has mean $J\sum_{\mathcal B}1/p\ge 2J$ for large $t$, by the choice of $\alpha$. Its variance is at most its mean by independence. Thus with probability $1-O_A(1/J)$ there are at least $J$ such hits, by Chebyshev's inequality. Each fixed pattern with this many hits has probability at most $t^{-\alpha J}$ because it specifies the individual shifts hit. Consequently
$$
 \Pr_{\rm independent}(\mathcal S_X)\le O_A(1/J)+(X+1)t^{-\alpha J}.
$$
For $t\ge\exp(C_A\sqrt{\log X})$ with a sufficiently large fixed $C_A$, this tends to zero. The integer sample gives $\mathcal S_X$ probability one, so the total variation distance tends to one. Any argument reaching much higher frequencies must avoid transferring the entire joint record in total variation. This does not preclude cancellation for the one particular phase in (3).

## 7. Joint density for distinct dilations

Fix distinct positive integers $m_1,\ldots,m_s$ and fixed integer offsets $c_1,\ldots,c_s$. Use the **same** residues $U_p$ in every coordinate and put
$$
 Z_i=m_i\sum_{j\ge1}2^{-j}
       \prod_{p:\,m_i U_p+c_i+j\equiv0\bmod p}(1-1/p).
$$
The finitely many primes dividing $m_i$ cause no convergence issue. For every other prime the probability of that congruence is $1/p$.

**Joint theorem.** For $n$ uniform on the integers in $[X,2X)$, the vector $(T_{m_i n+c_i}/n)_{i=1}^s$ converges in law to $(Z_i)_{i=1}^s$. This joint law has a compactly supported $C^\infty$ density on $\mathbb R^s$. For every $A\ge1$ and real vector $\xi$ with $t=\|\xi\|_\infty\ge2$,
$$
 \left|\mathbb E\, e\left(\sum_i\xi_i Z_i\right)\right|
 \ll t^{-A}.
 \tag{14}
$$
Under the frequency and progression conditions (2) with constants now allowed to depend on $A$ and the fixed dilations and offsets, both averages
$$
 \mathbb E_n\, e\left(\sum_i\xi_i T_{m_i n+c_i}/n\right),
 \qquad
 \mathbb E_n\, e\left(\sum_i\xi_i T_{m_i n+c_i}/X\right)
 \tag{15}
$$
are $O(t^{-A})$ in absolute value, uniformly in the direction of $\xi$ and the residue $a\bmod q$. All constants in this section may depend on the fixed data. The restriction to distinct slopes matters. For adjacent offsets at one slope the two tails have an exact relation involving a single totient.

**Proof.** Use the same $J,y$ as in Section 3 and truncate each coordinate accordingly. In the finite model we may allow a frequency vector $\theta$ with $t\le\|\theta\|_\infty\le2t$, as needed for the subdivision in Section 5. Index the truncated terms by pairs $(i,j)$ and group them by the rational numbers
$$
 x=\frac{c_i+j}{m_i},\qquad 1\le j\le J .
$$
Let $\mathcal X$ be the set of distinct such numbers and $D=|\mathcal X|\le sJ$. Choose a fixed constant $C_0$ such that primes $p>C_0J$ satisfy all three requirements

* $p>2sJ$,
* $p>\max_i m_i$,
* $p>|m_k(c_i+j)-m_i(c_k+l)|$ for all $i,k$ and $1\le j,l\le J$.

For instance $C_0=4(s+1)(1+\max_i m_i)(1+\max_i|c_i|)$ suffices. Thus distinct rational numbers in $\mathcal X$ give distinct roots $-x\bmod p$. Coincident rational numbers always give the same root. At these large primes a hit is a hit of one entire group, with probability $1/p$ per group and probability $1-D/p$ of no hit. All primes at most $C_0J$ are treated by recording full residues.

Take the band $t^\alpha<p\le t^{1/2}$ as before. It is above $C_0J$ once $t$ is sufficiently large. Choose $i$ with $|\theta_i|=\|\theta\|_\infty$ and use as candidate groups only those from this $i$ with
$$
 (\log_2 t)/8\le j\le(\log_2 t)/4,\qquad
 \gcd(c_i+j,m_i)=1.
$$
There are at least $c_0\log t$ distinct candidates for some fixed $c_0>0$ and all sufficiently large $t$, by periodicity and positivity of $\varphi(m_i)/m_i$. Their denominators in lowest terms equal $m_i$. For any other term $(k,l)$ in the same group we therefore have $m_k=b m_i$ with an integer $b\ge2$, and
$$
 l=b(c_i+j)-c_k\ge2j-O(1).
$$

In the unmarked assignment of Section 3 let $h_{kl}$ denote the product of factors up to $y$ for $(k,l)$. Each is between a constant times $1/\log t$ and 1, uniformly in all assignments. Assigning a marked prime $p$ to a candidate $x$ changes the phase by $e(-v_x/p)$ where
$$
 v_x=\sum_{(k,l):\,(c_k+l)/m_k=x}\theta_k\,m_k\,2^{-l}h_{kl}.
$$
The term $(i,j)$ has magnitude at least a constant times $t2^{-j}/\log t$. The sum of the others has magnitude $O(t2^{-2j})$, because each other slope contributes at most one term. Thus cancellation within a group leaves
$$
 |v_x|\gg t^{3/4}/\log t,\qquad |v_x|\ll t.
$$
A marked prime affects no other group. These facts give the uniform single-prime estimate (9) for the weights $1/(p-D)$, by conjugation for negative arguments and the same partial summation for a fixed constant in the upper bound.

Choose $\alpha>0$ small enough that the reciprocal sum in the band exceeds $(A+4)/c_0$ for large $t$, by (5). Avoiding all but a fixed number of candidate groups then has probability $O(t^{-A-2})$ by the union bound of Section 3. The total hit count has mean $D\sum_{\mathcal B}1/p=O(\log t)$. Use the candidates in increasing order of $j$ as the possible marked groups. Formula (7) holds with $D$ in place of $J$. Given the list of first marked groups and the unmarked assignment, the allowed distinct prime labels again range over all unused primes of the band, since each prime hits at most one group. The uniform mark factor is still the reciprocal of the product of the corresponding hit counts. The argument with equality graphs following (9) now gives $O(t^{-A})$ for the truncated joint model. The missing-prime and omitted-shift bounds of Section 3 change only by fixed factors, proving (14).

For the integer comparison, the small-prime record count in Section 4 becomes at most $(C_0J)^{C_0J}$. For primes above $C_0J$ each block has mean $D\sum_{p\ {\rm in\ block}}1/p=O(\log t)$, and the no-hit factors $1-D/p$ exceed $1/2$. Each specified positive hit prescribes one residue modulo its prime. Expand unspecified hits over the $D$ possible groups. Thus (11) applies verbatim to the group records, with at most $sJ$ choices per prescribed shift group, and the total expansion count remains $\exp(O((\log t)^2))$. This proves (10) with changed constants. In particular no independence is assumed for shifts of different slopes at a small prime or for coinciding rational roots.

In (12) replace $(n+j)/n$ by $(m_i n+c_i+j)/n$ in the original tail and by $m_i$ in the model. The weighted cost of the difference is $O(1/X)$ per coordinate. All missing primes $p>y$ are coprime to $q m_i$ for large $t$, and only primes up to $O(X)$ need be considered for the first $J$ terms. The same estimate (12) therefore holds in each coordinate. The proof of (13) and the subdivision into $\lceil t^{A+2}\rceil$ intervals apply to the vector, using $\theta=(n_0/X)\xi$ on each subinterval for the second average of (15). This proves (15).

Finally, fixing $J,y$ and using the Chinese remainder theorem before removing the cutoffs gives joint weak convergence as in Section 5. Applying the same Gaussian inversion argument in $\mathbb R^s$ proves the smooth density assertion, since (14) makes the Fourier transform integrable after multiplication by every polynomial. Its support is contained in $\prod_i[0,m_i]$.

In particular for $t\to\infty$ within the smaller range of Section 6, now using the constants of this section, the fractional parts of the $s$ dilated tails divided by $X/t$ approach the joint uniform law on the $s$-torus. Apply (15) to each fixed nonzero integral frequency vector multiplied by $t$.
