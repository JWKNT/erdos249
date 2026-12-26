# The longest run compatible with avoidance

We can force many consecutive large proper-divisor residues while keeping the [same odd pairing](paired-one.md#1-the-test). At the threshold $X/\ln m$ there is a sharp limit on how much of a run the future totients alone can explain. The upper and lower bounds agree through the second term.

## 1. The test

Take the strict pairs, gap conditions, trials $4\mid n$, padding and centered integer residues $R(n)$ of [the local law](paired-typical.md#1-definitions-and-results). In particular $m=\lfloor\log_2 X\rfloor+1$, $12\mid J$, $2m\le J\le m^{1.04}$, and
$$
 B=\ln m,\qquad W=\ln B,\qquad q=2^{-12},\qquad a=2.64.
$$
The trials run through the multiples of four in $[.85X,.88X-J-2]$. Measure lengths in **trials**. Let $L_R$ be the longest run satisfying
$$
                          |R(n)|>X/B.
$$
Let $L_T$ use the same test on the future sum $T$ in [equation (1)](paired-typical.md#1-definitions-and-results). There is a constant
$$
       1.188808570951905669394346<C<1.188808570951905669394347
$$
such that, uniformly for these pairs and lengths,
$$
 \begin{aligned}
     L_T &= C B(W-\ln W)+O(B),\\
     L_R &\ge C B(W-\ln W)-O(B),\\
     L_R &\le C B(W-\ln W)+O(B) \qquad\text{under avoidance}.
 \end{aligned}                                                    \tag{1}
$$
The lower bounds hold even inside the starts using only odd proper divisors greater than one, with no exceptional offset. The upper bounds allow the [unit correction](paired-one.md#5-including-all-starts-with-at-most-one-extra-offset) at an exceptional offset.

Thus an excess of $\omega(B)$ over the two terms at unbounded scales would force forbidden readings $3,4,5$ at unbounded scales. Here avoidance only needs to hold over the integer times from the first trial of a run through $J+2$ past its last trial. The two positions, the signs on those positions and the odd pairing at the original depth are unchanged. The signs below refer to the values of the *resulting sums* at different trials.

The asymptotic lower bound itself does not force a hit. We will show that even positive runs of the future sum can achieve it. In particular there is no fixed fractional saving available in the upper bound by exploiting cancellation between the two lists.

## 2. Pricing a run

Write $n_i=n_0+4i$, $A_i=3n_i+J$, $G=3g$, and $f(t)=\varphi(t)/t$. Since $G/X\ll m^{-1/24}$,
$$
 \frac{T(n_i)}X=\frac{A_i}X Z_i+o(B^{-2}),\qquad
 Z_i=\sum_{h\ge1}2^{-h}\big(f(A_i+G+h)-f(A_i+h)\big).             \tag{2}
$$
Indeed replacing the linear factors by $A_i$ and dropping the alternating correction costs $O((G+1)/X)$. Also $A_i/X\le a$. Put
$$
 x_j=\sum_{r=1}^{12}2^{-r}\big(f(A_j+G+r)-f(A_j+r)\big),
 \qquad Z_i=\sum_{j\ge i}q^{j-i} x_j .
$$
This exact reuse of later slots matters even in the leading constant.

Here is a finite optimization. Take prices $c_j\ge2$ and target signs $\sigma_i=\pm1$ for $0\le i<N$. Write $\delta_i=\sigma_i\sigma_{i+1}$ except $\delta_{N-1}=0$. Set
$$
 D_i=\min_{\substack{i\le j<N\\\sigma_i=\cdots=\sigma_j}}
                  q^{i-j}c_j,\qquad
 P(c,\sigma)=\sum_{i=0}^{N-1}(1-q\delta_i)D_i.
$$
Among real $x_j$ with $\sigma_i\sum_{j=i}^{N-1}q^{j-i}x_j\ge1$ for every $i$, the minimum of $\sum_j c_j|x_j|$ is exactly $P(c,\sigma)$.

For the lower bound on cost multiply each constraint by
$$
 \alpha_0=D_0,\qquad \alpha_i=D_i-q\delta_{i-1}D_{i-1}\quad(i>0).
$$
These are nonnegative by the minimum formula. The coefficient of $x_j$ telescopes to $\sigma_j D_j$, and the sum of the multipliers is $P$. To attain the bound, for each $i$ choose a minimizing $j$ and add
$$
                       \sigma_i(1-q\delta_i)q^{i-j}
$$
to $x_j$, starting from zero. The additions from $k\ge i$ give exactly $\sigma_i$ after summation at $i$ by telescoping. Any additions from $k<i$ still present at $i$ have the required sign. The total cost is $P$. In particular constant signs minimize the cost over all words. Alternating signs maximize it, since then $D_i=c_i$ and all coefficients except the last are $1+q$.

## 3. Average prices

In the rest of the proof $N\asymp BW$. Put $u=.005B$ and
$$
 F_v(t)=\prod_{\substack{p\le v\\p\mid t}}(1-1/p),\qquad
 c_i=\left(\max_{1\le r\le12}2^{-r}F_u(A_i+r)\right)^{-1}.
$$
The products through $u$ agree on the two sides since every such prime divides $G$. All prices are $O(W)$ by Mertens' theorem. It follows that an optimizing $j$ in Section 2 always has $j-i=O(\ln W)$.

For each prime $p\ge5$ choose $A\bmod p$ uniformly and independently, with $A=0\bmod12$. Define the infinite products $F_\infty(A+h)$ by limits. The expected sum of $1/p$ over the dividing primes is finite for each $h$, so all these products are positive almost surely. Let
$$
 d=\mathbb E\left[\left(\max_{h\ge1}2^{-h}F_\infty(A+h)\right)^{-1}\right],
 \qquad C=\frac{a}{(1-q)d}.                                     \tag{3}
$$
For constant signs one has, uniformly in the starting point,
$$
                      P(c,+)=(1-q)d N+O(N/W).                   \tag{4}
$$
The same proof for alternating signs gives $(1+q)d_{12}N+O(N/W)$, using only $1\le h\le12$ to define $d_{12}$ in (3).

Here are details of the uniformity. For constant signs, we can extend the minimum defining $D_i$ indefinitely at a total cost $O(W\ln W)$ near the right end. This gives the reciprocal of the maximum over all $h\ge1$ with $F_u$ in (3), at $A_i$. Replacing $F_u$ by $F_z$, $z=W/4$, decreases that reciprocal by at most
$$
 4F_u(A_i+1)^{-2}
       \sum_{h\ge1}2^{-h}
          \sum_{\substack{z<p\le u\\p\mid A_i+h}}\frac1p .       \tag{5}
$$
Indeed the change of the maximum is at most the weighted sum, and both maxima are at least $F_u(A_i+1)/2$. For every $z<p\le u$ and every $h$, averaging over the interval of $N$ trials,
$$
 \mathbb E_i F_u(A_i+1)^{-2}\mathbf1_{p\mid A_i+h}
                          \ll 1/p+W^2/N.
$$
To see this expand the inverse square in divisors $l$ of the product of the primes from $5$ through $u$. The nonnegative multiplicative coefficients have prime values $(1-1/r)^{-2}-1=O(1/r)$. Their sum is $O(W^2)$, and their sum weighted by $1/l$ is bounded. Each pair of congruences costs at most $1/\operatorname{lcm}(l,p)+1/N$. Separating the factor at $p$ gives the displayed estimate. Hence (5) has mean $O(1/z+W^3/N)=O(1/W)$. The independent model obeys the same estimate without the rounding term, also for the limit $u\to\infty$ by monotone convergence in the bound.

The $F_z$ approximation is periodic in the trial index with period dividing $\prod_{5\le p\le z}p=B^{1/4+o(1)}$, by the prime number theorem. Its full-period average is the model average by the Chinese remainder theorem. The incomplete period costs $o(1/W)$ in the mean. This proves (4), including the negligible endpoint term $qD_{N-1}$, and works with the maximum restricted to twelve slots as well.

## 4. Upper bound on a run

Suppose every trial in the block satisfies $\sigma_i T(n_i)/X\ge 1/B-o(B^{-2})$ with a uniform error. By (2) the corresponding lower bound for $\sigma_i Z_i$ is $(1-o(1/B))/(aB)$. Collapse the entire last tail into $x_{N-1}=Z_{N-1}$ and reduce the last price to two. This changes the optimum by $O(W\ln W)$ since only the last $O(\ln W)$ minima can change. With $c'$ the new prices the optimization gives
$$
 \frac{1-o(1/B)}{aB}\big(P(c,\sigma)-O(W\ln W)\big)
                      \le \sum_{j<N}c'_j|x_j| .                  \tag{6}
$$
The last term on the right is at most two. For the others, factor out the common $F_u$ at each slot. The difference of the remaining products in absolute value is bounded by the sum of $1/p$ over primes above $u$ dividing either argument. Since $c_j2^{-r}F_u(A_j+r)\le1$, it suffices to bound this total reciprocal sum with multiplicities in the two intervals of length $12N$.

* For $u<p\le B^4$ the bound is
$$
      O\left(N\sum_{p>u}p^{-2}+\sum_{u<p\le B^4}1/p\right)
                  =O(N/(B W)+1)=O(1)
$$
by the prime counting upper bound and Mertens' theorem.
* A prime $p>B^4$ hits at most once on each side. If it hits both, $p\mid G+e$ for $|e|\le12N$. By [the gap estimate (1)](paired-gap-primes.md) the total cost of duplicate hits is $O(N/B^3)=o(1)$. Counting distinct primes between $B^4$ and $m^2$ costs
$$
             \ln\ln(m^2)-\ln\ln(B^4)+o(1)=W-\ln W+O(1).
$$
* Above $m^2$ the sum is $O(N/m)=o(1)$ since the product of all arguments has logarithm $O(mN)$.

Consequently any such run requires
$$
              \frac{P(c,\sigma)}{aB}\le W-\ln W+O(1).           \tag{7}
$$
Using constant signs for the minimum and (4) gives the upper bound in (1) for $T$. It suffices to test runs of length $\asymp BW$ since a longer run contains one of any smaller length. Under avoidance the [one-start estimate](paired-typical.md#1-definitions-and-results) gives $|R-T|\ll 2^{-2J}$ throughout, proving the upper bound for $R$ as well.

## 5. Constructing signed runs

Conversely, fix any word $\sigma$ of length $N\asymp BW$ and any residues of $n_0/4$ at primes $5\le p\le B^4$. In particular the prices $c$ are now known. If
$$
                  \frac{P(c,\sigma)}{aB}\le W-\ln W-C_1         \tag{8}
$$
for a sufficiently large absolute constant $C_1$, we can achieve $\sigma_i T(n_i)> (1+1/W)X/B$ throughout the run. The constants here can be taken uniform, for example for $.1BW\le N\le 3BW$.

Keep $M=N+\lceil W\rceil$ blocks of twelve slots. The omitted tail in every $Z_i$ is $O(q^{\lceil W\rceil})=o(B^{-2})$. For each slot in these blocks put
$$
      l=F_{B^4}(A_j+r),\qquad v=F_{B^4}(A_j+G+r),\qquad
      t=\min(l,v).
$$
We first plan to reduce the larger ratio to $t$ by imposing new prime factors. Measure the reduction by minus the logarithm of the multiplicative factor. The total required is $\sum|\ln l-\ln v|=O(1)$ by the first prime range in Section 4 applied to all $M$ blocks. Also $t\gg1/W$ by Mertens' theorem.

For $j<N$ let $\widetilde c_j$ be the reciprocal of the maximum of $2^{-r}t$ over that block. We have
$$
 \widetilde c_j\ll W,\qquad
 \sum_{j<N}(\widetilde c_j-c_j)=O(W).
$$
Indeed the total of the logarithmic losses from the common $F_u$ to $t$ over the slots is $O(1)$ by that same prime count. The relative decrease of each block maximum is at most the sum of its logarithmic losses, and we can multiply by $\widetilde c_j$ to bound the change in price.

Use an optimal allocation $x_j$ for $c,\sigma$ from Section 2. Each $|x_j|\ll W$, since each $q^{i-j}$ used there is $O(W)$ and the factors for a fixed $j$ form a subset of a geometric progression. Set
$$
                  \eta=\frac{1+3/W}{aB}.
$$
At a maximizing slot for $\widetilde c_j$ decrease the lower ratio for $x_j>0$, or the upper ratio for $x_j<0$, by the fraction $b_j=\eta\widetilde c_j|x_j|$ of $t$. The resulting signed block contribution is exactly $\eta x_j$. The extra blocks beyond $N$ receive only the equalization. We have $\max b_j\ll W^2/B$ and
$$
 \sum_{j<N}-\ln(1-b_j)
   =\eta P(c,\sigma)+o(1)
   \le \frac{P(c,\sigma)}{aB}+O(1).
$$
Here $\sum b_j=\eta P(c,\sigma)+O(W^2/B)$, and (8) bounds this sum by $O(W)$. This proves the required estimate including the quadratic losses.

### Realizing the planned reductions

Use primes $B^4<p\le\sqrt m$ excluding all $p\mid G+e$ with $|e|\le12M$. Their available sum of $-\ln(1-1/p)$ is
$$
                          W-\ln W-\ln 8+o(1)
$$
by Mertens' theorem and the same duplicate estimate as before. Each can be assigned to any one slot on either side by prescribing $n_0/4$ modulo $p$. All $24M$ slot classes are distinct for such a prime. For every reduction take successive unused primes until reaching the required logarithmic sum. The excess per slot is $O(B^{-4})$ and the total overshoot is $o(1)$. Thus (8) pays for all reductions if $C_1$ is sufficiently large. At all other primes of this range avoid every slot, possible even for the excluded primes since $p>24M$.

These conditions leave a progression of $n_0/4$ of odd modulus $\exp(O(\sqrt m))=X^{o(1)}$. Take $n_0$ in
$$
                 [.88X-2X/W^2,\ .88X-X/W^2].
$$
There are $V=X^{1-o(1)}$ candidates. At each slot the mean reciprocal sum over dividing primes above $\sqrt m$ is $O(m^{-1/2}+(\ln m)/V)$ by counting each prime through $4X$ with probability at most $1/p+1/V$. Summing over $24M$ slots gives $o(B^{-2})$. Thus on all but a vanishing fraction of candidates the total remaining loss is at most $B^{-2}$.

We may also require **no exceptional offset** for $3N$ trials beginning at $n_0$. The power $D=2^{v_2(G)}\ge m^{1.08}$ is coprime to the progression modulus. For an offending slot one needs $D\mid 3n_0+h$ with $-2\le h\le J+36N$. As $3n_0$ advances by twelve times an odd number, the excluded proportion is $O((J+N)(1/D+1/V))=o(1)$. This leaves candidates satisfying both requirements.

For such a candidate every $\sigma_i Z_i\ge\eta-O(B^{-2})$. As $A_i/X=a+O(W^{-2})$, (2) proves the claim. With constant positive signs, (4) ensures (8) for $N=\lfloor CB(W-\ln W)-C_2 B\rfloor$ and $C_2$ sufficiently large. This gives the lower bound for $L_T$. It also shows that the signed cost in (7) is sharp up to a bounded additive error.

## 6. Transferring the lower bound and detecting a hit

Apply Section 5 to the positive word. If all $|R(n_i)|>X/B$ we already have the desired run. Otherwise take a trial in it with $|R|\le X/B$. At this trial
$$
                  X/(BW)<|R-T|\le 4X .
$$
The [shift identity](paired-typical.md#5-transferring-the-law-without-an-avoidance-hypothesis) multiplies the error by $4096$ per trial, modulo $2^{J+3}$. For the next $2N$ trials there can be no wrap since $4X\,4096^{2N}=o(2^{J+3})$ and $|T|<3X$. After $O(W)$ trials the error exceeds $7X$ and stays above it through this interval. This supplies $N$ consecutive trials with $|R|>4X$, still with no exceptional offset. This proves (1).

A useful consequence is the following equivalence over **integer** scales, allowing the unit correction for this statement. Choose any of the specified gaps and lengths at each sufficiently large scale. Then
$$
 S\text{ is irrational}
 \quad\Longleftrightarrow\quad
 \limsup_{X\to\infty}
     \left(\frac{L_R}{B}-C(W-\ln W)\right)=+\infty .
$$
For rational $S$, avoidance eventually holds and the upper bound applies. For irrational $S$ the [central scan argument](paired-typical.md#6-a-local-dichotomy-for-the-median) supplies runs with all $|R|>4X$ of length $\lfloor B^{\ln W}\rfloor$ at unbounded scales for every allowed gap. This greatly exceeds $BW$. The forward implication uses irrationality as a hypothesis. We have no unconditional proof of the excess on the right.

## 7. Enclosing the constant

Let $Y=1/F_\infty(A+1)$ in the model. The first slot has weight $1/(2Y)$. The second slot is even, hence its weight is at most $1/8$, and no later weight can exceed $1/8$. Consequently both $d$ and $d_{12}$ lie between $2\mathbb E Y-2\mathbb E(Y-4)_+$ and $2\mathbb E Y$. Independence gives
$$
 \mathbb E Y=\prod_{p\ge5}\left(1+\frac1{p(p-1)}\right)
      =\frac47\frac{\zeta(2)\zeta(3)}{\zeta(6)},\qquad
 \mathbb E(Y-4)_+\le \frac{\mathbb E Y^{100}}{4^{99}}<10^{-34}.
$$
For the moment of order $k=100$ take the factors $1+((1-1/p)^{-k}-1)/p$ through $z=200$, starting at five. The logarithm of the omitted product is at most $k(1-1/z)^{-k-1}/z<1$ by the mean value theorem and $\sum_{n>z}n^{-2}\le1/z$. A factor three therefore suffices for the tail.

The [rational arithmetic check](experiments/paired_runs.py) uses the Euler transformation
$$
  (1-2^{1-s})\zeta(s)=
       \sum_{k\ge0}2^{-k-1}\sum_{n=0}^k
                  \frac{(-1)^n\binom kn}{(n+1)^s}.
$$
For positive integral $s>1$ the inner sum is the integral of $(1-x)^k$ against the probability density $(-\ln x)^{s-1}/(s-1)!$ on $(0,1)$. This follows by integrating the binomial expansion. Summing the geometric series gives the integral of $1/(1+x)$, proving the formula by its alternating series. The inner sum lies in $[0,1]$, so the discarded tail from $k=96$ costs at most $2^{-96}$. Substitution in (3) gives the displayed interval for $C$.

Run `python3 -B experiments/paired_runs.py` to reproduce the enclosure. The same program checks feasibility on both sides of the optimization, equality of their costs and the extreme choices of signs on 3,125 price vectors of length five with all 32 sign words each.
