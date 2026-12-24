# A prime beyond both blocks that a rational sum would have to recover

The [two sets of tuned tails](tuned-clusters.md) give a test with
an integer answer. We insert **one prime divisor** at a position
beyond the last term of both comparisons. Rationality would recover
that prime by rounding a fixed function of a few leading bits of
the earlier weighted sum. The same function must work on many primes
in one short interval of centers. The recovery rule does not take the
individual center as input.

## 1. Result

Use $L=\ln X$, $T=c\sqrt L$, $G=\ln L$ and
$M_0=\lfloor(2-\epsilon)G\rfloor$, with the notation and small
constant from [the construction](tuned-clusters.md#2-the-candidates-and-their-intended-first-levels).
Take $r=2$. Change the delay and write
$$
 A=U\left\lfloor\frac{\log_2 X-M_0-T/(2\ln2)}{U}\right\rfloor,
 \qquad B=\frac{X}{2^{A+M_0}}=\exp(T/2+O(G)).
$$
In particular $U\mid A$ and $L\le A\le2L$ eventually.

For every sufficiently large $X$ we can fix two original candidate
indices $2\le i<j\le k$, one interval of length $X^{1/4}$ in
$[2.4X,2.7X]$ for $N_k$, one gap $d=N_j-N_i\asymp G$ and one
list of levels as in (2) of the construction. For
$\gg B/\ln B$ distinct primes $p\in[B,2B]$ there are
$X^{1/4-o(1)}$ pairs $N_i,N_j$ per prime with those data,
the equal incoming totients and the initial real bound (4).
For each such pair
$$
              p\mid N_k+A+1,\qquad
     p\nmid n\quad(N_i\le n\le N_j+A).                        \tag{1}
$$
Across this sample the two blocks have exactly the same
divisibility data through $L^{.56}$ at each corresponding
position. At $\gg X/L$ common depths we may retain
$\gg B/(L\ln B)$ distinct primes and $X^{1/4-o(1)}$ pairs per
retained prime with odd current pairing and the exact doubling.
Pairs from different primes use different centers.

For each pair take $e=N_i-1$, $f=N_j-1$ and
$$
 V_A=\sum_{l=1}^{A+1}2^{-l}(a_{e+l}-a_{f+l}),\quad
 u=\{-V_A/2^{M_0}\},\quad
 u_b=2^{-b}\lfloor 2^b u\rfloor,\quad b=\lceil 2T\rceil .
$$
Braces mean fractional part. There is an explicit positive constant
$C_X$ given in (4) below, common to the whole sample and determined
by the construction. **If the series is rational**, we must
eventually have $u_b>0$ and
$$
                    \left|\frac{C_X}{u_b}-p\right|<1/4.        \tag{2}
$$
Thus $b$ bits of one fractional part would give the exact prime.
One failure on each of an unbounded sequence of scales suffices
for irrationality. The counting and construction below are
unconditional. The recovery assertion is a necessary condition
under rationality.

## 2. Insert one prime

Run [Sections 2–5 of the construction](tuned-clusters.md#2-the-candidates-and-their-intended-first-levels)
with the new $A$, a common target at the original sites, and
another common target at the delayed sites. Keep all the
progression data $W,t_0$ fixed. Let $F_*$ be the planned product
of $1-1/q$ through $Y=e^{8T}$ at $N_k+A+1$.
This is determined by the small primes and the prescribed tuning
primes. By construction the first factor before tuning was one
and its weighted decrease was at most $5\delta+O(e^{-3T})$.
Thus $1/2<F_*\le1$ for sufficiently small fixed $\delta$.

Exclude primes dividing $W$ or any member of $\mathcal D$.
This costs only $L^{O_k(1)}$ primes. For each remaining prime
$p\in[B,2B]$ add $p$ to the modulus and choose the one class
of $t$ modulo $p$ for which $p\mid N_k+A+1$, keeping the class
modulo $W$ unchanged. This is possible since $p>UQ$. All other
distinct arguments in the two sets of forward terms, as well as
the candidates, differ from this one by nonzero integers
$O_k(L)<p$. It is the first forward term at the last site
and occurs at shift $1+g_l$ in the other delayed tails, where
$$
                    g_l=N_k-N_l=U(h_k-h_l)=O_k(G).
$$
All these shifts are within $J=\lceil6T\rceil$ eventually.
Equation (1) follows directly.

The [avoidance lemma](avoidance-transfer.md) applies with $pW$
and the new class. Indeed $\ln(pW)=O_k(L^{.64})$ since $G=\ln L$,
the new prime divides no listed conductor, and every $f_l$ is a unit
there. In the model remove the prime $p$ from the original sieve
and keep every other exclusion on the same arguments. Outside
$pW$ these exclusions have the same local counts as before by
an invertible affine change of variable. In particular no other
prime in $[B,2B]$ outside $W$ can divide the same $N_k+A+1$.
The samples for different inserted primes are disjoint.

The original tails and their error bounds are unaffected within
the precision of (8) of the construction. The planned Euler
product at the special term becomes $F_*(1-1/p)$. No other
distinct forward argument changes its planned product. Therefore
for every delayed site $l$ we have
$$
 s_{N_l+A}=\frac{N_l+A}{2}\tau
       -\frac{F_*(N_k+A+1)}{4p}2^{-g_l}
       + O_k(Xe^{-2T}),                                       \tag{3}
$$
where $\tau$ is the common delayed target before adding the prime.
This follows from the same truncated sums as in Sections 3–5,
keeping the numerator of the changed term exactly. The
$O(1)$ error from replacing the other numerators by $N_l+A$
is absorbed. Only indices $i,j$ must be prime hits for the
equal-totient comparison. Formula (3) holds for every index.

## 3. One common interval and one common pair of indices

For each prime the count before selecting indices is at least
$c_1\mathcal N_p$, with $\mathcal N_p$ the quantity in the
avoidance lemma for $pW$, $x_p=\lceil2.45X/(UQpW)\rceil$.
Uniformly $\mathcal N_p=X^{1-o(1)}$. All candidates of this
sample lie in the asserted broad range.

Partition the range of $N_k$ into $O(X^{3/4})$ intervals of
length at most $X^{1/4}$. In each interval at most
$C_1\mathcal N_p X^{-3/4}$ parameters survive, with constants
uniform in $p$. Indeed the progression parameter now ranges
over an interval of length at most
$X^{1/4}/(UQpW)+1\ll x_p X^{-3/4}$. Use
[the upper sieve in Section 5](avoidance-transfer.md#5-bounded-valuations)
with progression step one on this subinterval. The constant
Fourier coefficient contributes in proportion to the length,
and the rounding bound $O(X^{.034})$ remains valid by complete
periods on any subinterval. This is negligible against
$\mathcal N_p X^{-3/4}=X^{1/4-o(1)}$.

It follows that $\gg X^{3/4}$ bins per prime contain
$\gg\mathcal N_p X^{-3/4}$ parameters. Count incidences to find
one bin good for $\gg B/\ln B$ primes. Within each good prime
select two prime indices other than 1 and pigeonhole on them and
the two levels as in the original proof. There are only boundedly
many choices since $U$ is fixed at this scale and the predecessor
valuations have bounded variation. Pigeonhole over primes as well.
This proves the common data assertion. Distinct parameters give
disjoint candidate groups. For each prime separately the usual
[prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
and incidence count give $\gg X/L$ depths with
$X^{1/4-o(1)}$ pairs having the left current position prime
$3\bmod4$ and the right half-totient even. One more incidence
count over primes gives the common depths in Section 1.

## 4. Recovering the prime under rationality

Let $Z_0$ be the left endpoint of the selected interval for $N_k$.
The constant in (2) is
$$
              C_X=\frac{F_*(Z_0+A+1)(2^{-g_j}-2^{-g_i})}
                              {8\cdot 2^{A+M_0}}.                \tag{4}
$$
The gaps are multiples of every fixed positive integer eventually.
Under rationality the argument of
[the shorter comparison](tuned-clusters.md#6-a-shorter-comparison-at-the-first-split)
gives $(s_e-s_f)/2^{M_0}\in\mathbb Z$, since both prefix levels
exceed $M_0$. The exact remainder beyond $V_A$ is
$2^{-A-1}(s_{N_i+A}-s_{N_j+A})$. Inserting (3) now gives
$$
          u\equiv \frac{C_X}p+
          O_k\big(B e^{-2T}+G2^{-A-M_0}+X^{-3/4}\big)\pmod1 .
$$
The last error replaces $N_k$ by $Z_0$, using $B/p\le1$.
Here $0<2^{-g_j}-2^{-g_i}\le1$ and the difference is at least
$2^{-g_j-1}$ since $g_i>g_j$. Thus
$$
             \exp(-O_k(G))\ll C_X/p<0.35.
$$
The congruence is an ordinary approximation for the fractional
part. Truncating it costs at most $2^{-b}$. Since $G=o(T)$,
$$
 \left|\frac{C_X}{u_b}-p\right|
  \ll_k B\exp(O_k(G))\big(B e^{-2T}+G2^{-A-M_0}
                                  +X^{-3/4}+2^{-b}\big)=o(1).
$$
This proves (2). The conclusion uses the weighted sum of the
**actual** half-totients. Knowing only their common small prime
divisors does not fix that sum. The open step is to show that the
remaining factors cannot enforce (2) on every such progression.

A [finite example at gap 14](experiments/adjacent/prime_from_block.md)
checks the same rounding logic with the later tail measured directly.
There the compatible-denominator hypothesis would require recovery
of 31, while the earlier fractional part gives a ratio near 21.19.
