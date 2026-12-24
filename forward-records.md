# Matching almost every odd current entry at every depth

Write
$$
 S=\sum_{n\ge1}\varphi(n)2^{-n},\quad a_n=\varphi(n)/2\ (n\ge3),
 \quad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\quad
 P_i=\sum_{n=3}^i 2^{i-n}a_n,\quad A_m(i)=P_i\bmod 2^m .
$$
We compare an endpoint $e$ to an ordinary endpoint $f$ with zero
label. The new ingredient is a lower bound for zero labels
**after fixing the prime factors used to approximate the forward
tail**, even for an individual rare pattern. This also lets us
insist on the current odd pairing at any prescribed depth.

## 1. Result and size of the gap

Take $I=[2.4X,2.7X]\cap\mathbb Z$, $L=\ln X$, $B=\ln L$,
$r=\lfloor2B\rfloor$. There are small absolute constants
$\delta,c>0$. Choose any integer $H$ with
$$
     \exp(L e^{-\delta B^{2/3}})\le H\le X,\qquad
     Y=\exp(c\sqrt{\ln H}).
$$
At **every** integer depth $X\le K\le1.05X$ we can match
all but $o(X/L)$ of the $\asymp X/L$ endpoints $e\in I$
having $a_{e-K}$ odd, simultaneously and disjointly.
Each has a different partner $f\in I$ with
$$
 \begin{gathered}
  0<|e-f|\le H,\quad |s_e-s_f|<X/\sqrt Y,\quad
  A_r(f)=0,\quad a_{f-K}\text{ even},\\
  m=1+v_2(P_e)\le r,\qquad
  A_m(e)-A_m(f)\equiv2^{m-1}\pmod {2^m}.                       \tag{1}
 \end{gathered}
$$
The gap can be required to be divisible by **any one given**
integer $1\le q\le H^{1/40}$. The matching may depend on
$K,H,q$. The bounds are uniform. At each matched position
there are at least $H^{4/5}$ choices even after excluding
the partners used for other matches.

In fact we lose only $O(X/Y)$ odd endpoints if we restrict
attention at the outset to those with $A_r(e)\ne0$. This
applies to every subset, including $e=p+k$ in the
[single-bin prime test](prime-bin.md) with $p\equiv3\bmod4$,
restricted to $a_{p+k-K}$ odd at that depth. The prime
screen gives $m=k+1$. For any $e$ outside a common exceptional
set of size $O(X/Y)$ with $A_r(e)\ne0$, the conclusion also
works individually at **every** depth with $a_{e-K}$ odd.

At $u=e-K,v=f-K$ the coefficients $+1,-1$ give odd current
pairing and the midpoint in the weighted columns since $m<K$
and $u,v\in[K+3,2K+2]$. The real bound remains much too
large. Taking $H$ comparable with $X$ gives
$X\exp(-\Omega(\sqrt{\ln X}))$. We would need
$o(2^m)$, which here is at most a power of $\ln X$.
For rational $S$ with odd denominator part $Q$ one would
eventually have $Qs_i\equiv-QA_m(i)\bmod2^m$ on these
endpoints, so (1) would imply $|s_e-s_f|\ge 2^{m-1}/Q$.

## 2. A conditional count for one forward record

Set $J=\lceil\log_2Y\rceil$. For an index $i$, record

* its residue at every prime $p\le 2J$,
* for each $2J<p\le Y$, the unique $1\le t\le J$ with
  $p\mid i+t$, if any, or a blank otherwise.

In this section take any interval of length at least $H^{4/5}$
in $[2X,3X]$, and optionally impose one congruence on $i$.
Write $D$ for the least common multiple of its modulus, all
primes through $2J$ and all primes with a positive record.
Assume $D\le H^{1/10}$ and that the specifications are
compatible. This includes checking the blanks at primes already
dividing $D$. The specified residues define one progression
modulo $D$, with further exclusions at the remaining blank primes.

**Conditional count.** The cell of indices so specified contains
at least
$$
            \frac{\text{interval length}}{D}
                        \exp(-O(JB))                           \tag{2}
$$
members. At least a proportion $L^{-1/8}$ of them satisfy
$$
       v_2(\varphi(i-s))\ge r+1-s \qquad (0\le s<r),            \tag{3}
$$
which implies $A_r(i)=0$. When $H=X$ the proportion is at least
$e^{-\kappa\sqrt B} B^{-15}$ with
$\kappa=-\sqrt6\int_0^\infty\ln\Phi(v)\,dv$ as in
[the rare endpoint estimate](rare-pairs.md).
For every $K$ in Section 1 the proportion with $a_{i-K}$
odd is $O(B^4/\sqrt{\ln H})=o(L^{-1/8})$.

### Counting the blanks

We give the relative estimate used throughout. Set
$W=H^{1/B^4}$. We may impose up to $U=\lceil 200B^2\rceil$
extra prime congruences on distinct primes at most $W$
not dividing $D$. At a blank prime the extra residue must avoid
the forbidden classes. Let $D'$ be the enlarged modulus,
$D'\le D W^U\le H^{1/8}$ eventually. If the interval has
length $N$, the count is
$$
 \frac{N}{D'}\prod_{\substack{2J<p\le Y\\ p\nmid D'}}
        (1-J/p)\left(1+O(e^{-J})\right).                       \tag{4}
$$
The product is at least $\exp(-O(JB))$ by the prime reciprocal
sum. This already proves (2).

For details adapt the [block comparison](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
to this single progression. Partition the primes in the product
into blocks $(Y^{2^{-h-1}},Y^{2^{-h}}]$, $h\ge0$. There are
$O(B)$ nonempty blocks. Each has $\sum J/p\ll J$. On the
progression let $N_h$ count forbidden hits in that block and let
$b$ be the least even integer above $C J$ for a large absolute
$C$. Put
$$
 I_h=\mathbf1_{N_h=0},\qquad
 U_h=\sum_{t=0}^b(-1)^t\binom{N_h}t,\qquad
 V_h=\binom{N_h}{b+1}.
$$
Then $0\le I_h\le U_h$ and $U_h-I_h\le V_h$. The error in
replacing $\prod I_h$ by $\prod U_h$ is bounded by
$\sum_h V_h\prod_{j\ne h}U_j$.

In the independent residue model, $\mathbb E I_h\ge e^{-O(J)}$
and $\mathbb E V_h\le(O(J))^{b+1}/(b+1)!$. Choosing $C$ large
makes the latter at most $e^{-3J}\mathbb E I_h$. Independence
between blocks gives relative error $O(e^{-2J})$. On expanding
the bounds above, each term costs $O(1)$ in the count relative
to its model probability times $N/D'$ by the Chinese remainder
theorem. The number of terms is bounded by
$$
 O(1+B)\prod_{h\ {\rm used}}(b+2)(JY^{2^{-h}})^{b+1}
                  \le\exp(O(J\ln Y)).
$$
Here $B\ln J=o(\ln Y)$. Taking $c$ sufficiently small makes
this $\le H^{1/4}$. Since $N/D'\ge H^{4/5-1/8}$, this
error is negligible even relative to the main term in (4).

### The backward primes after conditioning

Put $Z=\exp(B^2)$. For $Z<p\le W$ with $p\nmid D$ record
any hit $p\mid i-s$, $0\le s<r$. These classes are distinct
and avoid all forbidden forward classes since $p>J+r$.
By (4), conditional on the cell, every prescription of at most
$U$ such positive hits at distinct primes has probability
$$
    (1+O(e^{-J}))\prod_{p\ \rm prescribed}\lambda_p,\qquad
    \lambda_p=\frac1{p-J\mathbf1_{p\le Y}} .                   \tag{5}
$$
In particular the error is relative to the probability of
the prescribed hits. No division of an absolute error by a
small cell probability is needed.

In a comparison model take the records independently across
primes, with probability $\lambda_p$ at each possible past
shift and the rest at blank. The mean number of hits is at
most $3B^2$. As in [the whole-record comparison](rare-pairs.md#11-comparing-all-the-small-prime-records),
the total variation error is $O(e^{-B^2})$. Indeed, for each
exact hit set of size below $U$ use inclusion-exclusion up to
total order $U-1$. Each term at order $h$ occurs at most
$2^h$ times over these sets. The total transfer error from
(5) is $O(e^{-J+6B^2})$. The remainders and the probability
of at least $U$ hits cost
$O(2^U(3B^2)^U/U!)$ using order $U$ in both laws.

Replace each prime's marks by independent Poisson counts of
mean $1/p$ at every shift, now including primes dividing $D$
in $(Z,W]$. The total variation cost is
$$
 O\left(\sum_{p>Z}\frac{r^2+rJ}{p^2}
       +r\sum_{p\mid D,\ p>Z}\frac1p\right)
                         \ll e^{-B^2/2}.                       \tag{6}
$$
Here the first term accounts for double hits and the change
of intensity. The second uses at most $O(L)$ prime divisors.
Thus the marks with weights
$w_p=\min(v_2(p-1),\lfloor\log_2 B\rfloor)$ give a sufficient
test for (3) with probability at least
$$
        \prod_{s=0}^{r-1}\Pr(T\ge r+1-s)-O(e^{-B^2/2}),\qquad
        T=\sum_{Z<p\le W}w_p N_p,\quad N_p\sim{\rm Pois}(1/p)
                                                                  \tag{7}
$$
where the $N_p$ are independent. The actual test counts only
prime divisors outside $D$ and uses the totient product formula.

### Allowing shorter intervals

For $H=X$ the product in (7) is exactly the one in
[the rare endpoint estimate, equation (4)](rare-pairs.md#12-the-product-of-the-tail-probabilities).
This gives the claimed sharper bound. For the full range of
$H$ we give details because its lower end is smaller than
every fixed positive power of $X$.

Let $\mu=\mathbb ET$, $\sigma^2=\operatorname{Var}T$.
The same prime sums as in that estimate give
$$
 \mu=2\ln\ln H-O(\ln B),\qquad
 \sigma^2=(6+o(1))B,\qquad
 \sum w_p^3/p=O(B).
$$
Indeed the harmonic sum for marks at least $j$ has main term
$2^{1-j}(\ln\ln H-6\ln B)$, with the same uniform errors.
In particular $d=(r+1-\mu)_+\le 2\delta B^{2/3}+O(\ln B)$.

For $\lambda=(d+8\sqrt B)/B$ and $0\le z\le\lambda$ the
cumulant generating function $F(z)=\sum_p(e^{z w_p}-1)/p$
over these primes satisfies $5B\le F''(z)\le7B$ eventually
since $\lambda\max w_p=o(1)$. Weighting by
$\exp(\lambda T-F(\lambda))$ raises the mean by between
$5B\lambda$ and $7B\lambda$ with variance at most $7B$.
By Chebyshev a fixed positive mass is within $6\sqrt B$ of
the new mean, hence above $r+1$. Undo the weighting on
this event, using $F(\lambda)\ge\lambda\mu$, to get
$$
           \Pr(T\ge r+1)\ge \exp(-C(1+d^2/B)).
$$
Use this bound for $s\le d+20\sqrt{B\ln B}$ in (7).
For the remaining indices the omitted lower tails sum to
$o(1)$ by $\Pr(T\le\mu-v)\le\exp(-v^2/(2\sigma^2))$,
from the negative exponential moment. The negative logarithm
of the product is therefore at most
$$
      C'(d+\sqrt{B\ln B})(1+d^2/B)+o(1)
                      \le C''\delta^3 B+o(B).
$$
Take $\delta$ sufficiently small to obtain the lower bound
$L^{-1/8}$ after the errors in (7).

### The odd current entries in a cell

Use (4) again, this time for hits $p\mid i-K$ at
$Y<p\le W$ with $p\nmid D$. The argument for (5) gives
independent hit probabilities $1/p$ up to total variation
$O(e^{-B^2})$. Hence the fraction avoiding all these primes is
$$
 \ll\frac{\ln Y}{\ln W}+e^{-B^2}\ll B^4/\sqrt{\ln H}
$$
by the prime product bound. The omitted primes dividing $D$
cost a bounded factor since $\sum_{p\mid D,\ p>Y}1/p\ll L/Y$.

For odd $a_{i-K}$, the argument $i-K$ must be an odd prime
power or twice one, with prime $3\bmod4$. Apart from higher
powers it avoids every indicated prime since $i-K\asymp X$.
In any interval of length $N$ the higher powers and their
doubles contribute $O(\sqrt N L)$, by bounding the number
of possible bases for each exponent $h\ge2$ by $1+N^{1/h}$.
This is negligible compared with (2) times $L^{-1}$. This
proves all the conditional estimates.

## 3. How often is the forward record usable?

For $i\in I$ let $R_i$ be the product of the primes from
$(2J,Y]$ with positive forward record. At most $O(X/Y)$
indices have $R_i>H^{1/20}$. Indeed in that case a divisor
$d$ of $R_i$ lies between $H^{1/20}$ and $Y H^{1/20}<H^{1/10}$
by taking successive factors. For $z=1/\ln Y$ this gives
$$
  \sum_{\substack{t\mid R_i\\ t\le H^{1/10}}}
                      \prod_{p\mid t}(p^z-1)\ge H^{z/20}.
$$
The sum includes all divisors of $d$. For an integer $i$
sampled uniformly from $I$, the chance of $t\mid R_i$ for
such a squarefree $t$ is $O(J^{\omega(t)}/t)$ by counting
progressions. Thus the expectation of the sum is at most
$$
   O(1)\prod_{2J<p\le Y}(1+J(p^z-1)/p)=\exp(O(J)),
$$
using $p^z-1\ll z\ln p$ and the prime reciprocal estimate
with logarithmic weight. Markov gives the claim for small
enough $c$ since $z\ln H=c^{-2}\ln Y$.
This argument is independent of the current depth and the
prescribed modulus $q$.

Partition $I$ into intervals of lengths between $H/(2Y)$ and
$2H/Y$. Group the remaining indices within each interval by
their exact forward record and residue modulo $q$. For every
resulting cell,
$$
            D\le q R_i\prod_{p\le2J}p\le H^{1/10}
$$
by the product bound and $q\le H^{1/40}$. The cell contains
all indices of its pattern, since the discard depends only
on the pattern. By Section 2 its size is at least
$H^{9/10-o(1)}$. The number of even current entries with
zero label at $r$ exceeds the number of odd current entries
by more than $H^{4/5}$. Thus we can make all the claimed
disjoint choices in each cell.

For cell mates $e,f$ every argument $e+j,f+j$ at
$1\le j\le J$ has the same set of prime divisors through
$Y$. Truncating the Euler products there changes each
totient ratio by $O(L/Y)$ by counting prime divisors.
Since $2^{-J}\le1/Y$ this gives
$$
              |s_e-s_f|\ll |e-f|+XL/Y < X/\sqrt Y .
$$
If $A_r(e)\ne0$ then $m=1+v_2(P_e)\le r$ and the
congruence in (1) follows from $A_r(f)=0$.

## 4. The first differing level at a prescribed depth

For completeness we verify that $A_r(e)=0$ costs only $o(X/L)$
of the odd current entries, uniformly in $K$. In fact, for
a uniform odd current entry the bit $m=1+v_2(P_e)$ satisfies
$$
 \Pr(m>a+bx)\longrightarrow e^{-e^x},\qquad
 b=\sqrt{6B/\ln B},\qquad
 a=2B-b(\ln B-\ln\ln B+\tfrac12\ln(3/\pi))                     \tag{8}
$$
for every fixed $x$. Thus the same law holds in the matching.
Here $(r-a)/b\to\infty$, giving the claimed negligible loss.

The higher prime powers and their doubles cost $O(\sqrt X L)$.
For each $d=1,2$ write $e=K+dP$ with $P$ a prime
$3\bmod4$ and $e\in I$. The interval for $P$ has length
$0.3X/d+O(1)$ and lies in $[0.65X,1.8X]$, so each list
has $\asymp X/L$ terms by the prime number theorem in fixed
progressions. Apply the [minimum argument at prime starts](first-odd.md#3-rare-low-valuations-at-prime-starts)
to
$$
 \min_{0\le s\le\lfloor3B\rfloor}
                   (s+v_2(\varphi(dP+K-s))).
$$
The only changes to its [fixed-tuple coupling](prime-poisson.md)
are as follows.

* In counting a fixed list of distinct shifts $i=K-s$ at odd
  primes $p$, the prescribed classes are $-i/d\bmod p$.
  Exclude primes dividing the shifts or their differences
  as there. The remaining classes are distinct and nonzero.
  The Bombieri–Vinogradov bound (6) there applies uniformly
  by subtraction at the two endpoints, both comparable to $X$.
* The bound (7) there on omitted odd divisors is unchanged by
  invertibility of $d$. For a power of two the congruence for
  $d=2$ either is impossible or loses just one power of two.
  In the large-prime estimate (9), use the dyadic summation
  only up to $X/2$ so $P>p$. For $p>X/2$ let
  $h=(dP+i)/p=O(1)$. The required class for $p\equiv1\bmod 2^j$
  becomes $dP\equiv h-i\bmod h2^j$. Cancelling the gcd with
  $d$ costs at most two and the same elementary progression
  bound applies.

Thus every fixed tuple has the same independent compound Poisson
approximation as in the cited argument, uniformly in $K$.
Its factorial moment and tie estimates give (8) for the minimum,
with a unique minimizer with probability tending to one.
Terms beyond $\lfloor3B\rfloor$ cannot tie the minimum when
it is below $3B$, which occurs with probability tending to one.
The expansion of $2P_e$ then identifies the minimum with $m$.
This proves (8) and completes the matching result.

## 5. A prescribed bit with almost the maximum number of pairs

For this section take $H=X^\eta$ (rounded) with fixed
$0<\eta\le1$. Write $a,b$ as in (8), and prescribe any
$m$ with $x=(m-a)/b$ in a fixed compact range. We may match
**all but $O_A(X/B^A)$** of the indices with
$A_m(e)=2^{m-1}$, for each fixed $A>0$, to distinct indices
with $A_m(f)=0$, with the same real, gap and progression
bounds of Section 1. All pairs are disjoint. This time
the depth is free. Each pair admits $\gg X/L$ depths with
odd current pairing by the [pairing sieve](pair-split.md#4-obtaining-the-odd-pairing).
In particular the [exact level law](midpoint-law.md) gives
$$
              (e^{x-e^x}+o(1))\,|I|/b
$$
pairs. The matching for one prescribed bit does not need to
work for other bits.

To prove this, stay in a cell of Section 3. In the conditional
comparison (5)–(6) use $0\le s\le\lfloor3B\rfloor$ rather
than $s<r$, and retain the full weights $v_2(p-1)$ on the
same primes. The sum of the independent hit means is still
at most $4B^2$ so the same truncation works. Write $W_s(i)$
for the actual total weight at $i-s$ from $Z<p\le W$ outside
$D$. We may couple all these sums to the independent
compound Poisson variables $Z_s$ of the
[minimum estimate](poisson-extremes.md) with
$$
           \max_s |W_s(i)-Z_s|\le C\ln B
$$
except with conditional probability $O(B^{-4})$. Indeed (6)
controls full prime records. After grouping the Poisson
counts by mark $l$, the difference from the desired intensities
$B2^{-l}$ costs $O_\eta(\ln B)$ in the weighted sum with weights
$2^{l/4}$, exactly as in the
[interval coupling](midpoint-law.md#2-a-simultaneous-approximation-on-intervals).
Here $\ln\ln W=B-4\ln B+O_\eta(1)$ and $\ln\ln Z=2\ln B$.
Exponential Markov on unmatched marks proves the coupling.

We handle the difference from the full totient valuations
**globally**. No prime above $Z$ fixing a forward hit can
also hit $i-s$, since $J+3B<Z$. Thus every omitted odd prime
lies outside $(Z,W]$ or divides the single prescribed $q$.
For these primes through $4X$ the sum of
$2^{v_2(p-1)/4}/p$ is $O_\eta(\ln B)$ by the same harmonic
estimates, with the extra divisors of $q$ above $Z$ costing
$O(L Z^{-3/4})$. For a uniform integer on $I$,
$\Pr(d\mid i-s)\ll 1/d$ for all $d$ by counting multiples
and using $i-s\le 4X$. Expand the product for the exponential
moment of the omitted sum, as in the cited coupling. The moment
at base $2^{1/4}$ is $B^{O_\eta(1)}$. Also
$\Pr(2^t\mid i-s)\ll2^{-t}$. A union bound shows that outside
$O_{A,\eta}(X/B^A)$ indices all omitted contributions are
at most $C_{A,\eta}\ln B$. Discard these exceptional indices
as targets only.

Write $T_s=Z_s+s$ and choose $R=C'_{A,\eta}\ln B$ covering
both errors. Outside conditional coupling failure, a remaining
target requires either a score $T_s$ within $R$ of $m$, or
two scores at most $m+R$ within $2R$ of each other. Indeed
a unique least valuation in the sum for $2P_i$ gives its
valuation exactly, and a tied minimum giving level $m$ must
be at most $m$. Terms beyond the list have valuation above
$m$. The [minimum estimates](poisson-extremes.md#2-the-minimum-and-the-next-values)
give probability $O(R/b)$ for the union. For the pair bound,
sum the chance of a first score at most $m+R$, which totals
$O(1)$, then sum the probabilities for a second score in a
window of $O(R)$ levels near that first score, totaling
$O(R/b)$ by independence and the geometric upper bound.

On the other hand, if every $T_s>m+R$ then $A_m(i)=0$
outside the conditional coupling failure. This uses only
the retained prime divisors, since omitted weights cannot
decrease valuations. The model probability is
$e^{-e^x}+o(1)$, bounded away from zero. Thus in **each**
cell there are more than enough zero labels for all the
remaining targets. The discarded forward patterns in Section 3
cost only $O(X/Y)$ further indices. This proves the claim.

## 6. Finite comparison at a fixed depth

The [experiment](experiments/adjacent/ordinary_partner.py) takes
$X=2^j$, $14\le j\le21$, $K=X+3$ and $r=4$. These concrete
tests use much smaller real tolerances than the theorem can
guarantee. For a target $e$ require $a_{e-K}$ odd and
$A_4(e)\ne0$. For a partner $f$ require $a_{f-K}$ even and
$A_4(f)=0$. Always set $m=1+v_2(P_e)$. The restricted prime
targets use $e=p+3$, $p\equiv3\bmod4$ prime, with
$2^{j+1}\mid a_{p+j}$ for $1\le j\le3$, so $m=4$.
Prime partners have the same divisibility screen and
$p\equiv1\bmod4$ at their own center.

Here are totals of disjoint pairs over the eight scales at
each specified cap on $|s_e-s_f|/2^m$. The rows overlap.
The [full table](experiments/adjacent/ordinary_partner.tsv)
also gives the smallest certified upper bound per run,
rounded up in $10^{-12}$ units.

| Targets | Partner pool | Target count | $2^{-4}$ | $2^{-7}$ | $2^{-10}$ | $2^{-13}$ |
|---|---|---:|---:|---:|---:|---:|
| Prime | Prime | 1,008 | 17 | 3 | 0 | 0 |
| Prime | All eligible | 1,008 | 322 | 51 | 4 | 1 |
| All eligible | All eligible | 47,041 | 9,323 | 1,385 | 170 | 27 |

Use 128 forward terms and shrink each target's allowed interval
by $2^{-128}(\max I+130)$ at each end to cover the remainders.
Process intervals in order of right endpoint and use the least
available point in each. This gives maximum cardinality for
these conservative intervals. Indeed, if there is an available
point, an optimal matching can use the least one here. A later
interval using that point can take the present interval's
former point if there was one, since it lies farther right
but no farther than the current right endpoint. If no point
is available we must skip the interval.

For example $K=524291$, $e=1405762$, $f=1360626$ give
$A_4(e)=8$ and $A_4(f)=0$. At positions $881471,836335$
the current half-totients are $440735,334532$. The normalized
error is below $7.183637\cdot10^{-6}$. This prime target uses
an ordinary zero-label partner.

Run from `experiments/adjacent`.

```sh
python3 -B ordinary_partner.py > /tmp/ordinary_partner.tsv
cmp /tmp/ordinary_partner.tsv ordinary_partner.tsv
```
