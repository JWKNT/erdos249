# A shorter two-column precision by selecting a rare valuation pattern

Use
$$
  S=\sum_{n\ge1}2^{-n}\varphi(n),\quad
  a_n=\varphi(n)/2\ (n\ge3),\qquad
  A_i(d)=\sum_{j=0}^{d-1}2^j a_{i-j}\bmod 2^d .
$$
Let $X$ be a large integer, $L=\ln\ln X$, and
$\Phi$ the standard normal distribution function. Define
$$
 \kappa=-\sqrt6\int_0^\infty\ln\Phi(t)\,dt
           \simeq1.16972,\qquad
      k=\lfloor2L\rfloor,\qquad r=\lceil\log_2(XL)\rceil,
$$
$$
 H=\left\lceil X2^{-2L}\exp(\kappa\sqrt L)L^{20}\right\rceil,
 \qquad D=r+H,\qquad b=2X+3+D .
$$

**Theorem.** At every sufficiently large $X$ there are distinct
$i,j\in[b,b+H)$ with $A_i(r)=A_j(r)$. The series $S$ is irrational
if and only if at unbounded $X$ there is such a pair with
$A_i(D)\ne A_j(D)$. Under irrationality there are unbounded
scales where **every** pair of distinct endpoints in this interval
has different labels at $D$. Each split gives a difference of two
columns at its first differing bit with an odd current pairing
at $\gg X/\ln X$ depths in $[0.95X,X]$.

The upper precision is
$$
      D=\frac{X}{(\ln X)^{2\ln 2}}\,
                   \exp(\kappa\sqrt{\ln\ln X}+O(\ln\ln\ln X)).
$$
This improves the $\exp(O(\sqrt{L\ln L}))$ loss from taking
the common valuation on a density-one set in
[the singleton construction](near-masks.md#3-the-two-power-saving-for-singletons).
Here we require less divisibility at each successive step
backward. The density of the sufficient pattern decays, but
the extra powers of two outweigh that cost. We make no claim
of optimality among all tests.

## 1. Selecting endpoints

For any interval of $Y$ consecutive integers in $[X,5X]$ with
$X^{1/2}\le Y\le X$, at least
$$
                 Y\exp(-\kappa\sqrt L)L^{-15}              \tag{1}
$$
of its endpoints $i$ satisfy
$$
   v_2(\varphi(i-j))\ge k+1-j\qquad(0\le j<k).              \tag{2}
$$
In particular $A_i(d)$ is a multiple of $2^k$ for all $d\ge k$
in range. This is only a lower bound for the count.

Use primes $Z<p\le W$ with
$$
   Z=\exp(L^2),\qquad W=X^{1/L^4},\qquad
   w_p=\min(v_2(p-1),\lfloor\log_2 L\rfloor).
$$
Let $T_j(i)$ be the sum of $w_p$ over these primes dividing
$i-j$. By the totient formula $v_2(\varphi(i-j))\ge T_j(i)$.
We give a comparison of the entire list of $k$ sums at once.

### 1.1. Comparing all the small-prime records

For each prime in the chosen range record the unique $j$ it
hits, or a blank. In the independent model the primes act
independently, with each index hit with probability $1/p$ and
blank probability $1-k/p$. The total variation distance from
the actual records for $i$ uniform on the interval is
$O(e^{-L^2})$.

Here are details. Regard the event $i=j\bmod p$ as an elementary
hit and let $N$ be the total number of hits. Write $B=\lceil
100L^2\rceil$. In the independent model the sum over
prescriptions of $B$ hits of the probability they occur is
$$
          \mathbb E_*\binom NB
          \le \frac{(\sum_{Z<p\le W} k/p)^B}{B!}
          \le (3e L^2/B)^B .
$$
For each prescription the actual probability differs from the
model by $O(1/Y)$ by the Chinese remainder theorem, with
incompatible prescriptions impossible in both. Summing errors
over all prescriptions of up to $B$ hits, even with factor $2^B$,
costs $O(2^B(B+1)(kW)^B/Y)=O(X^{-1/3})$ for large $X$.
This controls the tail $N\ge B$ in both models. For each
specified exact hit set $F$ of size $<B$ use inclusion-exclusion
over the remaining hits through total order $B-1$. The error
is bounded by the sum over all supersets of $F$ of size $B$
of their occurrence probabilities. In summing over $F$, each
term at all orders is counted at most $2^B$ times. Thus the
errors are bounded in total by
$O(2^B(3e L^2/B)^B+X^{-1/3})=O(e^{-L^2})$.

We can further replace the record of each $p$ by $k$
independent Poisson variables of mean $1/p$, one per index.
Indeed, the total is Poisson of mean $k/p$ and conditional on
it being one the index is uniform. The distance to the one-hit
model is $O(k^2/p^2)$, summing to $O(k^2/Z)$. Consequently
$(T_j)$ differs in total variation by $O(e^{-L^2/2})$ from
$k$ independent copies of
$$
                     T=\sum_{Z<p\le W} w_p N_p,
       \qquad N_p\sim\operatorname{Poisson}(1/p)
$$
with independent $N_p$.

### 1.2. The product of the tail probabilities

Let $\mu=\mathbb E T$, $\sigma^2=\operatorname{Var}T$.
By [the progression estimate (4)](prime-collisions.md#1-a-common-divisor-on-a-short-block),
uniformly for $1\le u\le\lfloor\log_2 L\rfloor$,
$$
          \sum_{\substack{Z<p\le W\\2^u\mid p-1}}\frac1p
               =2^{1-u}(L-6\ln L)+O(L^{-6}).
$$
Indeed the same partial summation applies with the indicated
cutoffs, since only $2^u\le L$ is needed. Summing this formula
with weights $1,2u-1,3u^2-3u+1$, respectively, gives
$$
     \mu=2L-12\ln L+O(1),\qquad
     \sigma^2=6L+O(\ln L),\qquad
     \sum_p w_p^3/p=O(L).                                  \tag{3}
$$
For example, truncating the second moment costs
$O(L\sum_{u>\lfloor\log_2 L\rfloor} u2^{-u})=O(\ln L)$.

Uniformly in $x$, the distribution function of $(T-\mu)/\sigma$
differs from $\Phi(x)$ at $x$ by $O(L^{-1/2})$.
This is the [Berry–Esseen inequality](https://courses.grainger.illinois.edu/ece534/fa2026/Notes2026/ECE534L11%2C12.pdf#page=8), applied after
writing $T$ as the sum of $\lfloor L\rfloor$ independent
identically distributed variables by dividing every Poisson
intensity by $\lfloor L\rfloor$. Each summand has bounded first
three raw moments by (3) and the moment-cumulant formula, hence
bounded third absolute centered moment, and variance bounded
below. Also
$$
           \Pr(T\le\mu-t)\le\exp(-t^2/(2\sigma^2))
                                \qquad(t\ge0)
$$
by the exponential Markov bound, since
$e^{-u}-1+u\le u^2/2$ for $u\ge0$ in the Poisson transform.

Put $d_0=k-\mu=12\ln L+O(1)$ and
$J_0=\lceil20\sqrt{L\ln L}\rceil$. For $j\le J_0$ we have
$$
      \Pr(T\ge k+1-j)
        =\Phi((j-d_0)/\sigma)+O(L^{-1/2}).
$$
All the normal probabilities here exceed $0.49$ eventually,
so summing their logarithms costs $O(\sqrt{\ln L})$ in error.
For $j>J_0$ the exponential bound for $T$ and the Gaussian
tail bound allow both logarithmic sums to be continued to
infinity at cost $o(1)$. In particular
$$
 \begin{aligned}
    \sum_{0\le j<k}\ln\Pr(T\ge k+1-j)
      &=\sigma\int_{-d_0/\sigma}^{\infty}\ln\Phi(t)\,dt
                                  +O(\sqrt{\ln L})\\
      &=-\kappa\sqrt L -12(\ln 2)\ln L+O(\sqrt{\ln L}).
                                                               \tag{4}
 \end{aligned}
$$
For the first line use monotonicity, with an $O(1)$ Riemann
sum error. For the second use (3) and
$\ln\Phi(t)=-\ln2+O(|t|)$ near zero.
The error in the whole-record comparison is negligible relative
to the exponential of (4). This proves (1).

## 2. Lifting the selected matches

In $[b,b+H)$ take the endpoints from (2). Their number divided
by $2^{r-k}$ tends to infinity, since (1) gives a ratio
$\gg L^4$. Thus two have equal labels at $r$. One can actually
form disjoint pairs covering all but $2^{r-k}$ of these
endpoints.

The real number $H$ before rounding is eventually increasing,
with derivative $O(H/X)=o(1)$, so successive integer values
differ by at most one. Apply
[the moving-denominator argument](eight-split.md#1-a-short-list-of-separated-labels)
with this $H$ for its $h$. At unbounded scales under irrationality
$$
                \|u2^{2X+2}S\|\ge1/(20\cdot2^H)
                                      \qquad(1\le u<2^H).
$$
Indeed a violation at all large scales would give successive
fractions $p/(2^{2X+2}u)$ whose determinant vanishes by
$|4pu'-p'u|<(4\cdot 2+1)/20$, forcing rationality.
Since $b-D-1=2X+2$, the difference of any two labels at $D$
has circular distance from zero at least $2^r/20-O(X)>0$
there, by the tail formula
$$
        A_i(D)\equiv2^D 2^{i-D-1}S-s_i\pmod{2^D},\qquad
        s_i=\sum_{j\ge1}2^{-j} a_{i+j}\le(i+2)/2 .
$$
Under rationality with odd denominator part $q$, all large
$q s_i$ are integers and $qA_i(d)\equiv-q s_i\bmod 2^d$
at both precisions. Equality at $r$ forces $s_i=s_j$ since
$2^r/X\to\infty$, so the match persists at $D$.

The first differing bit $m$ gives a signed difference equal
to $2^{m-1}$ modulo $2^m$. For every $0.95X\le K\le X$
the two columns $i-K,j-K$ are in $[K+3,2K+2]$ for large $X$,
since $H,D=o(X)$ and $b=2X+3+D$. Their labels at $m$ agree
with their respective length-$K$ weighted sums there. The
[fixed-support sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives the asserted odd pairing.
