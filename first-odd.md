# The first width permitting an odd pairing over the integers

Put $a_n=\varphi(n)/2$ for $n\ge3$. For $P$ prime, $P\equiv3\bmod4$,
and $d\ge1$, use the same columns as in [the modular test](modular-height.md),
$$
 V_i=\sum_{j=1}^d2^{d-j}a_{P+i+j}\qquad (i\ge0).
$$
Let $J=J(P,d)$ be the least positive offset $j$ for which there
are **arbitrary integers** $y_0,\ldots,y_j$ with
$$
 \sum_{i=0}^j y_i V_i=0,\qquad
 F_0(y)=\sum_{i=0}^j y_i a_{P+i}\text{ odd}.
 \tag{1}
$$
Use $J=+\infty$ if there is no such offset. The minimum width
is $J+1$. All logarithms are natural.

**Theorem.** Sample $P$ uniformly over the indicated primes in
$(X,2X]$. Let $d$ be fixed during sampling, with
$4\ln\ln X\le d\le X$. Set
$$
 L=\ln\ln X,\qquad b=\sqrt{6L/\ln L}.
$$
Then, uniformly over these depths, for each $t\ge0$,
$$
 \boxed{\displaystyle \Pr(J>tb)\longrightarrow\frac1{1+t}.}
 \tag{2}
$$
In fact the convergence is uniform in $t\ge0$ by monotonicity
and continuity, since the limit tends to zero. The median offset is asymptotic to $b$.
In [the joint sampling of primes and depths](modular-height.md),
with $d$ uniform in an interval of at least $\ln X$ consecutive
integers in $[1,X]$, the excluded range $d<4L$ has negligible
probability. Then $J+1$ is smaller by a factor tending to infinity
in probability than the first modular width with coefficients
of magnitude at most one. This comparison uses the different
height restrictions and requires the depth sampling. For example,
when $d=\lceil4L\rceil$, the [common divisor](prime-collisions.md#1-a-common-divisor-on-a-short-block)
divides every summand of $V_0$ with high probability, so the first
modular width is typically one.

Whenever $J$ is finite a vector at the first feasible width can
be supported on just two columns. The coefficients can be large.
For example, at $d=\lceil 2\log_2 X\rceil$, with probability
tending to one $J$ is finite and every solution on that first
feasible interval has peak coefficient at least
$\exp(c\sqrt{\ln X}/J)$ for an absolute $c>0$.
Section 4 proves the height bound for a whole range of widths.

## 1. A two-column test is exact

For each $i>0$ set $g_i=\gcd(V_i,V_0)$. The first feasible
offset is precisely the first $i$ such that
$$
 (V_i/g_i)a_P-(V_0/g_i)a_{P+i}\text{ is odd}.
 \tag{3}
$$
Indeed this gives a witness supported on $0,i$. Conversely
$a_P=(P-1)/2$ is odd. If $v_2(V_i)<v_2(V_0)$, the expression
in (3) is odd. So if all tests through $j$ fail, all $V_i$
through $j$ are divisible by $2^{v_2(V_0)}$. The failure of
each test then says
$$
 V_i/2^{v_2(V_0)}\equiv a_{P+i}\pmod 2.
$$
This holds at zero too. Consequently any vector satisfying the
equality in (1) must have even pairing.

By [the prime-center block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block),
with probability $1-o(1)$, every $a_{P+i}$ is even for
$1\le i\le L^2$. On this event, for offsets in this range,
(3) first succeeds when $v_2(V_i)\le v_2(V_0)$. If
$v_2(V_0)<d$, the recurrence
$$
 V_i=2V_{i-1}-2^d a_{P+i}+a_{P+d+i}
$$
shows that this first success occurs exactly at the first $i>0$
with
$$
 v_2(\varphi(P+d+i))\le 1+v_2(V_0).
 \tag{4}
$$
Until then, $2V_{i-1}$ has valuation strictly above $v_2(V_0)$,
including at $i=1$. Thus (4) is a test using a single incoming
totient once the initial valuation is known.

## 2. The two endpoint minima

Write $Z_i=v_2(\varphi(P+d+i))$. Let $N=\lfloor3L\rfloor$ and set
$$
 A=\min_{0\le s\le N}(Z_{-s}+s),\qquad
 B_t=\min_{1\le i\le\lfloor tb\rfloor} Z_i
$$
with an empty minimum infinite. Put
$$
 a=2L-b\left(\ln L-\ln\ln L+\tfrac12\ln(3/\pi)\right).
$$
We will prove that for fixed real $x,y$ and $t>0$,
$$
 \Pr(A>a+bx,\ B_t>a+by)\ \longrightarrow\
             \exp(-e^x-t e^y).
 \tag{5}
$$
The marginal limits hold too. Moreover the minimum defining
$A$ is attained exactly once with probability tending to one.

Assume these facts momentarily. In
$$
 2 V_0=\sum_{s=0}^{d-1}2^s\varphi(P+d-s)
$$
the valuations after position $N$ are at least $N+1$. By (5),
$A<3L$ with probability tending to one, since $a\sim2L$ and
$b=o(L)$. The unique smallest valuation in the entire sum then
gives $1+v_2(V_0)=A$. The probability of $J>tb$ therefore differs
from that of $B_t>A$ by $o(1)$, by Section 1. The limiting
variables for $(A-a)/b$ and $(B_t-a)/b$ are independent and
continuous. Exponentiating gives exponential variables of
respective rates $1$ and $t$, so the probability that the second
is larger tends to $\int_0^\infty e^{-(1+t)u}\,du=1/(1+t)$.
This proves (2) for $t>0$, and $t=0$ holds identically.

## 3. Rare low valuations at prime starts

For each fixed number of distinct indices from the two lists
of Section 2, the [prime-start comparison](prime-poisson.md)
couples their $Z_i$ to independent copies of a variable $Z$
within $(\ln L)^2$ up to a fixed constant, with failure
$O_{r,C}(L^{-C})$ for every fixed $C$, where $r$ is the
number of indices. The shifts from $P$ are positive and at most
$2X$ for large $X$. Here $Z$ is a sum of a Poisson($L$) number
of independent marks with $\Pr(w=j)=2^{-j}$ for $j\ge1$.

By the [exponential tilt estimate](poisson-extremes.md#1-a-single-exponential-tilt),
writing $F(u)=\Pr(Z\le u)$, we have
$$
 F(a+bv)\sim b^{-1}e^v
$$
uniformly on compact $v$-intervals, with an upper bound by a
constant times $b^{-1}e^v$ on the whole line. Integer rounding
has no effect here since $b\to\infty$. Thus, also after shifting
all thresholds up or down by $O_{r,C}((\ln L)^2)=o(b)$, the sum
of the probabilities for the independent comparisons is
$$
 \sum_{s=0}^N F(a+bx-s)+\lfloor tb\rfloor F(a+by)
       \longrightarrow e^x+t e^y=:\lambda .
$$
For the first sum use a Riemann sum for $e^{x-u}$ on
$0\le u\le R$ and the geometric majorant for $s>Rb$, then
let $R\to\infty$. The maximum individual probability is $O(1/b)$.

Let $K$ count actual entries at or below these thresholds.
For fixed $r$ expand $\mathbb E\binom Kr$ over sets of $r$
distinct entries. The coupling gives upper and lower bounds
by the corresponding independent probabilities at the shifted
thresholds, up to total error $O_{r,C}(L^r L^{-C})=o(1)$ for
$C>r$. In the independent calculation, repeated indices in the
$r$-th power of the probability sum cost $O_r(1/b)$ since the
sum is bounded. Hence
$$
 \mathbb E\binom Kr\longrightarrow \lambda^r/r!.
$$
The two Bonferroni bounds for $K=0$, followed by letting the
truncation order tend to infinity, give (5). Omitting either
list gives the respective marginal.

To exclude ties restrict $(A-a)/b$ first to $[-R,R]$, losing
arbitrarily little probability by the marginal limit. Partition
this range into intervals of length at most $\eta$ and comparable
to $\eta$. For each such interval the number of past entries
$(Z_{-s}+s-a)/b$ it contains has expected number of unordered
pairs $O_R(\eta^2)+o(1)$. Indeed enlarge the interval at each
end by $O((\ln L)^2/b)$ and use the same two-index comparison.
The sum of the independent probabilities tends to the difference
of the endpoint exponentials, which is $O_R(\eta)$. The union
bound over $O_R(1/\eta)$ intervals, followed by $\eta\downarrow0$
and $R\to\infty$, excludes ties. This argument requires only
fixed-dimensional comparisons, even though the list length grows.

## 4. Height at the first feasible width

There is an absolute $c_0>0$ such that, with probability $1-o(1)$
over $P$, simultaneously at **all** $100l\le d\le X$ and
$1\le h\le L^2$, where $l=\lfloor c_0\sqrt{\ln X}\rfloor$,
any solution of (1) on $0\le i<h$ satisfies
$$
 \|y\|_\infty>\exp(l/h).
 \tag{6}
$$
Here (1) uses the equality over the integers. We detail the
changes to [the real separation proof](local-injective.md#1-separation-in-the-real-tails).

On the prime-center event of Section 1, odd pairing implies
$y_0$ odd, so $U=\sum_{i<h}2^i y_i$ is nonzero.
Across all these $h$ there are at most
$\sum_{h\le L^2}(3e^{l/h})^h\le e^{2l}$ candidate vectors for a
failure of (6) for large $X$. Temporarily sample an **integer**
$r\in(X,2X]$ and consider this entire deterministic collection
with $U$ odd. Put $t_n=\sum_{j\ge1}2^{-j}a_{n+j}$.
As in the linked proof take the cutoff $J_*=\lceil100l/\ln2\rceil$
and retain prime factors up to $e^{100l}$. The approximation
to $2\sum_{i<h}y_i t_{r+i}/r$ uses coefficients
$$
 c_j=\sum_{0\le i<\min(j,h)} 2^{i-j} y_i.
$$
The approximation error is $O(e^l(h^2/X+2^{h-J_*}
+J_*\ln(3X)e^{-100l}))\le e^{-90l}$ by the same estimates,
allowing for the larger coefficients.

Apply the [record comparison](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
at parameter $e^{20l}$ and accuracy exponent one to the
single event that some model sum has size at most $3e^{-40l}$.
The error is $O(e^{-40l})+\exp(O(l^2))/X$. In the model, the
probability that no prime in $(e^{8l},e^{16l}]$ hits any shift
$l\le j<2l$ is at most $e^{-l/3}$ for large $X$. Otherwise,
remove a hitting prime at such a shift. For every vector
$|c_j|=2^{-j}|U|\ge 2^{-2l}$. Hence distinct primes for
reinsertion give values separated by
$\gg 2^{-2l}e^{-32l}/l>6e^{-40l}$, using the prime product
bound in the linked proof. Each possible reinsertion has relative
weight at most $2e^{-8l}$. At most one can work for each shift,
vector and residual assignment. The total probability is therefore
at most $e^{-l/3}+2l e^{2l-8l}$.

Taking $c_0$ small proves, except on $o(X/\ln X)$ integers,
that every candidate has $|\sum y_i t_{r+i}|>r e^{-40l}$.
Thus this holds for almost all the primes in our sample as well.
But the exact equality in (1) gives
$$
 \left|\sum y_i t_{P+i}\right|
 =2^{-d}\left|\sum y_i t_{P+d+i}\right|
 \ll 2^{-d}h e^{l/h} X < P e^{-40l}
$$
when $d\ge100l$. This contradiction proves (6).
Since (2) gives $J+1\le L^2$ with probability tending to one,
the stated lower bound at the first width follows from
$J+1\le2J$. The bound is still too small to distinguish
rationality from irrationality.

## 5. Finite checks

The [experiment](experiments/first_odd.py) takes $X=2^m$, $d=2m$,
divides $[X,2X)$ into equal bins and takes the first prime congruent
to three modulo four in each bin. It searches through offset 40
using (3) and independently records the first offset passing (4).
For each start it also recomputes the columns by direct summation
and checks the integer kernel using a unimodular Hermite transform
at the first success and the preceding width, or at the cutoff in
the absence of success. A single column always has trivial kernel.

| $m$ | Starts | Lower median $J$ | $J>40$ | Both offsets observed | Same offset |
|---:|---:|---:|---:|---:|---:|
| 16 | 128 | 2 | 0 | 127 | 118 |
| 20 | 2,048 | 2 | 0 | 2,026 | 1,797 |
| 24 | 2,048 | 2 | 6 | 2,010 | 1,794 |
| 32 | 2,048 | 2 | 4 | 2,026 | 1,878 |
| 40 | 2,048 | 2 | 13 | 2,009 | 1,924 |

At $m=40$ the endpoint rule agrees in about 95.8% of the cases
where both offsets are observed. The evenness hypothesis on the
neighboring $a_{P+i}$ can fail in these finite samples. The median
is still two at every tested scale, while $b$ is about 4.07 at
$m=40$. These deterministic checks illustrate the finite rule
and do not establish the asymptotic in (2).

Run `python3 -B experiments/first_odd.py` with python-flint installed
to reproduce the [output](experiments/first_odd.txt).
