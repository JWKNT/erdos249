# Simultaneous cosine bounds at short gaps and at one prescribed gap

Use the [original disjoint test](paired-disjoint.md#1-the-statistic)
with all $N$ rows at frequency one, both lengths $L,m$, and
the full scan $I$ of physical starts of length $.078X+O(1)$.
For $J=\lfloor c\sqrt m\rfloor$ use the
[band masks](paired-intact-nearby.md#1-conditional-haar-law).
A mask $S$ deletes the eligible divisors in any subset of
the bands $(2^{j-1},2^j]$, $J\le j\le2J$, and optionally
also $1<d\le2^{J-1}$. It uses the same deletions everywhere,
including the references. The empty mask keeps the uncut trial.

**Theorem.** For sufficiently small fixed $c>0$ there is
$a>0$ such that at all sufficiently large scales, apart from
at most **one mask common to both rows of the table**, every
indicated legal gap and **every** legal step have at least
$aX$ starts with
$$
                       \max_{i=0,1} C_{i,S}< b .               \tag{1}
$$

| Legal gap $F$ | Simultaneous bound $b$ |
| --- | --- |
| $F\le .00004X$ | $.586$ |
| $F\le .001X$ | $.600$ |

At **any one prescribed legal gap**, even outside the table,
one can use $.586$ for all its steps if the possible exception
may depend on the gap. Section 7 gives versions at prescribed
residue classes with an ordinary clock advance. The empty
mask could still be exceptional.

The means in (1) are the signed actual means. Each successful
start therefore beats the two respective omission means by
more than $.248$ in the first row and $.234$ in the second,
since the omission means tend uniformly to
$\rho=\exp(-1/(8\ln2))$ by [the omitted law](paired-poisson.md).
The common exception for the table can also be used for the
[individual $D_*/N$ bound](paired-intact-clusters.md) at
all gaps. Indeed a failure of that individual bound gives
$.58$ simultaneously on at least $.0007X$ starts for every
other mask at all gaps and steps. Otherwise the table's own
exception suffices.

We first bound the information in successive complete angles
of any trial failing (1). We then commute the gap and step
differences of two such trials. Their difference contains
independent uniform angles by the
[nearby-start estimate](paired-intact-nearby.md), which
require more information than the two bounds together allow.

## 1. The data on one path

Write $e(x)=\exp(2\pi\mathrm i x)$ and
$\Delta_v f(t)=f(t+v)-f(t)$. For the retained table $V_S$,
gap $F$ and physical step $h=2p\Pi$ put
$$
 \begin{aligned}
 Y_{S,k}(t)&=\sum_{j=1}^k2^{-j}V_S(t+j),\qquad
 Y_S=Y_{S,\infty},\qquad D=\Delta_h\Delta_F,\\
 A_k(t)&=e(DY_{S,k}(t)),\qquad
 M(t)=\mathbb E_{N\le r<2N} A_L(t+2rh),\\
 C_{i,S}(t)&=\Re\big(M(t)\overline{A_m(t+ih)}\big).
 \end{aligned}
$$
Suppose along a sequence that (1) holds on only $o(X)$
starts for this trial. We use a fixed finite number of
paths of consecutive step translates. All sizes in the
argument are fixed before taking the scale limit.

Take $y$ uniform in an interval of length $\asymp X$
and put
$$
 y'=y+Rk,\qquad R=4\Pi\prod_{p\in\mathcal P}p,
        \qquad 0\le k<\lfloor X^{.2}\rfloor,
$$
with $k$ uniform independently and $\mathcal P$ the one
or two distinct step primes of the tested trials. Take a
path of $l$ edges at $z_j=y'+w+jh$, $0\le j<l$, with
fixed displacement $w$ at the scale. Use only paths
whose tested bases lie inside the scan with a margin for
$o(X)$ translations. We have $R X^{.2}=o(X)$ and
$R X^{.2}/(2h)=o(N)$. Take a subsequential joint weak
limit of the unit variables used below, including any
required fixed number of ordinary advances.

Use radians for the path angles. At each edge let
$X_{j,t}$ and $Y_{j,t}$ be the limiting angles of
$A_\infty(z_j+t)$ and $A_L(z_j+t)$ for integer times
$t\ge0$. Write $W_j=Y_{j,0}-X_{j,0}$ modulo $2\pi$.
Then
$$
       X_{j,t}=2^t X_{j,0},\qquad
       Y_{j,t}=2^t(X_{j,0}+W_j)\pmod{2\pi}.
$$
The complete angle doubles by integrality. For the finite
angle use the mean entering-slot estimate as in
[the every-step proof §1](paired-intact-every.md). Equivalently
insert an independent row translation $2rh=o(X)$ in the
expectation of the entering chord, then use the
[uniform estimate over rows](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
Deleting bands changes a scaled entering term by
$O(2^{4J-L})=o(1)$. The reference angle at length $m$
differs from the complete one by $o(1)$ uniformly by
[the reference tail bound](paired-disjoint.md).

At the bases with $y$ in place of $y'$ record the current
coefficient $M$ and a preceding coefficient obtained by
moving the base back by $2rh$, using one independent
uniform row $r$ for the whole path. Include the required
ordinary advances. These coefficients have the same limits
with $y'$ as with $y$, by the exact sliding bound
$|M(z+2h)-M(z)|\le 2/N$. At any fixed time their limits are
constant on each parity $e=j\bmod2$. Write them as
$m_{e,t}e^{\mathrm i\sigma_{e,t}}$ and
$m'_{e,t}e^{\mathrm i\gamma_{e,t}}$ respectively.
Their marginal sequence laws agree by translation.
The assumed failure, at each of the finitely many tested
bases and times, gives almost surely
$$
 \begin{gathered}
 m_{e,t},m'_{e,t}\ge b,\qquad
 r_{e,t}=\arccos(b/m_{e,t}),\\
 \min\{d(X_{j,t},\sigma_{e,t}),d(X_{j+1,t},\sigma_{e,t})\}
                      \le r_{e,t},\qquad 0\le j<l-1,
 \end{gathered}                                             \tag{2}
$$
where $d$ is circular angular distance. For any continuous
function $a$ of the preceding coefficient sequence alone,
$$
     \mathbb E[a e^{\mathrm i Y_{j,t}}]
        =\mathbb E[a m'_{e,t} e^{\mathrm i\gamma_{e,t}}].    \tag{3}
$$
Indeed before passage to the limit replace $y$ by $y'$
in that sequence, then change variables to the preceding
base $z_j-2rh$ and average in $r$. The boundary cost is
$o(1)$ and the row average is exactly $M$ at the preceding
base. This identity is used in the unconditioned law.

## 2. An entropy bound for the complete angles

All entropies use natural logarithms. Let $\mathcal R$
include all path omissions $W_j$ and the current and
preceding coefficient data for the paths of both trials.
Let $H_T$ be the joint entropy given $\mathcal R$ of the
first $T$ binary digits of the complete angles $X_{j,0}/(2\pi)$
in turns. Use terminating expansions at dyadic rationals.
We claim for large fixed terminal precision $k_0$ that
$$
 \frac{H_T}{lT}\le H_b+
       O\left(\frac1l+\frac{k_0+1}T+2^{-k_0}\right),\qquad
 H_b=\ln2+f-(s-g)b-\lambda_b,                                 \tag{4}
$$
where
$$
 s=.31,\qquad f=.023854,\qquad g=.023555,\qquad p_0=.34984 .
$$

| $b$ | $\lambda_b$ | $H_b$ |
| --- | --- | --- |
| $.600$ | $.20308$ | $.34205418056\ldots$ |
| $.586$ | $.20275$ | $.34639441056\ldots$ |

Both costs are strictly below $(\ln2)/2$. There is no
hypothesis of independence of the complete angles in this
upper bound.

Given the next complete angle, assign the following weights
to its two inverse branches. For each proposed current
angle set $x=Y_{j,t}-\gamma_{e,t}$ using the recorded omission
at that time, and take
$$
                Q(x)=\tfrac12\exp(s\cos x-f-g\cos 2x).
$$
The two weights sum to at most one and each is at most
$1-p_0$. For the sum use the tangent of the concave function
$\ln\cosh(s\sqrt y)$ at $y=a^2$ with $a=.79$. Concavity
follows from the decrease of $\tanh(v)/v$. This tangent
has the form $f_0+g_0(2y-1)$ for
$$
      g_0=\frac{s\tanh(sa)}{4a},\qquad
      f_0=\ln\cosh(sa)-(2a^2-1)g_0 .
$$
We have $f_0+|g_0-g|\le f$, which suffices at
$y=\cos^2 x$. Also $4g<s$ so the largest weight is at
$\cos x=1$. These numerical bounds are verified in §4.

By (3) the expected negative log weight for the actual
branch is at most
$$
           \ln2+f-s\mathbb E m_{e,t}+g\mathbb E m_{e,t+1}.
$$
Indeed the term in $\cos 2x$ uses (3) one time later
with the preceding direction at time $t$ doubled. The
resulting projection is bounded by the next modulus.
Summing in $t$ costs at most $g$ per edge at the endpoints.
Since $m_{e,t}=b\sec r_{e,t}$, the average cost per
edge-time is at most
$$
        \ln2+f-(s-g)b-(s-g)b\,\mathbb E(\sec r-1)+O(1/T),      \tag{5}
$$
where the expectation also averages over edges and times.

Give $k_0$ additional digits per edge at time $T$, costing
at most $lk_0\ln 2$. Round the terminal angle down to that
precision and reconstruct the path using the inverse bits.
All actual words then satisfy (2) with radii enlarged by
$2\pi 2^{-k_0}$. Their total negative log weight changes by
$O(l2^{-k_0})$ since the errors contract geometrically
backwards. Let $Z$ be the total product weight of the words
satisfying the enlarged tests. Given $\mathcal R$ and the
terminal digits, compare the actual word distribution
with these weights normalized by $Z$. Nonnegativity of
relative entropy gives
$$
 H_T\le lk_0\ln2+\mathbb E\sum_{j,t}-\ln Q(x_{j,t})
                           +\mathbb E\ln Z+O(l2^{-k_0}).
$$
The next section bounds the weight of the admissible words by
$$
 \frac{-\mathbb E\ln Z}{lT}
   \ge\lambda_b-(s-g)b\,\mathbb E(\sec r-1)
                         -O(1/l+1/T+2^{-k_0}).                \tag{6}
$$
Together with (5) this proves (4).

## 3. Six successive inverse bits

For each enlarged test radius $r'$ choose the least $u$
in the following set satisfying $r'<\pi u/64$.
$$
                 U=\{3,4,5,6,7,8,9,10,11,12,14,16,18,20\}.
$$
Such a choice exists for large $k_0$ since
$\arccos(.586)<20\pi/64$. Retain times $0\le t\le T-6$.

At either endpoint of a test, a passing angle gives a
six-bit integer strictly below $u$. To see this, start
with the prescribed target and use normalized distance
$x=d(X,\text{target})/\pi$. Of the two inverse roots at
this time mark the closer one 0 and the farther one 1,
breaking ties arbitrarily. For the next comparison square
the target when the current threshold bit in the six-digit
expansion of $u$ is 0. When it is 1, square and negate the
target. Thus all six target directions are prescribed
before drawing any roots. While the observed prefix equals
the threshold prefix the distance updates exactly by
$x\mapsto 2x-\text{bit}$, including at a tie. An initial
$x<u/64$ therefore gives a lexicographically smaller word.
At least one of the two words at each adjacency must pass
this integer test.

As in [the inverse draw comparison §2](paired-intact-inverse.md),
replace all marks at the same edge-time by **one common
independent Bernoulli bit**, with probability $p_0$ of a 1.
This gives an upper bound on passing product weight. Process
inverse draws from time zero forward, fixing later values,
the other draws at the same time and earlier independent
replacements. Each integer test involves the current position
at most once. With the other marks fixed, the test fails
identically, is unrestricted, or forces that mark to be
zero, since the integer comparison is decreasing in each
bit. If there is a forced zero, at most one root works and
has weight at most $1-p_0$. Otherwise the total weight is
at most one. The common replacement gives these upper
bounds even though the different marks of the same root
may use different targets.

Let $\nu$ be the product Bernoulli law on length-$T$ strings.
For each spatial adjacency let $K_j$ be the symmetric
kernel on $L^2(\nu)$ indicating that two strings pass
its sequence of tests. The probability of success on
the path is the inner product of the product of these
operators between constant unit functions. It is at most
$$
          \prod_j\|K_j\|\le\prod_j\operatorname{tr}(K_j^6)^{1/6}.
$$
This uses the sixth powers of the real eigenvalues.
The trace is the probability that six independent strings
pass the same sequence of tests on every adjacency of a cycle.

On this cycle keep only the following consequences. A
current one forces both neighbors to have a current zero
with their **next five bits** forming an integer below
$u$, since $u\le 32$. Track six caps $a_i$ on the next five
bits at each vertex, initially all 32. In processing a bit
vector $d$ forbid adjacent ones and any one with $a_i\le16$.
Update the caps by
$$
 a_i'=\min\left(2a_i-32d_i,
       \begin{cases}
           u&\text{if either neighbor has a 1},\\
           32&\text{otherwise}.
       \end{cases}\right)
$$
Indeed, after the leading bit has been read, the remaining
four bits can be extended by a free fifth bit. Impose the
new neighbor requirement too. Caps need not belong to $U$.
Discard the last five times, which only enlarges the event.
Write $T_u$ for this transition on functions of the caps,
summing over the allowed bit vectors with their product
Bernoulli probabilities.

For $v$ the preceding member of $U$ or zero if $u$ is first,
the certificate in §4 gives a common strictly positive vector
$z$ for each $b$ with
$$
    \exp\big(-6(s-g)b(\sec(\pi v/64)-1)\big) T_u z
                           \le e^{-6\lambda_b} z.              \tag{7}
$$
Bound the terminal constant function by a multiple of $z$
and iterate (7). Since $r'\ge\pi v/64$, taking sixth roots
saves at least $\lambda_b-(s-g)b(\sec r'-1)$ in negative
log per adjacency-time, with $O(1)$ endpoint cost per
adjacency. The secants of the enlarged and original radii
differ by $O(2^{-k_0})$ since the radii are bounded away
from $\pi/2$. Replacing the adjacency average by the edge
average loses $O(1/l)$ for the last edge. This proves (6).

## 4. Exact certificate

Run [the verifier](experiments/paired_intact_shortgap.py)
from the repository root.

    python3 -B experiments/paired_intact_shortgap.py

It generates all transitions from the initial state up to
rotations and reflections, giving 11,370 states. This
quotient suffices because the restrictions, bit probabilities
and updates commute with those permutations. For each $b$,
twenty normalized iterations merely propose an integer
vector. A separate check verifies its positivity and (7)
at **every** state and threshold, clearing denominators.
All arithmetic is rational or integral.

The exponent multiplier on the left of (7) is rounded up.
Use $3.14159<\pi$ and the upper cosine polynomial through
degree eight at $3.14159v/64$. This gives a lower bound
for the secant. For the resulting negative exponential,
take the reciprocal of the positive exponential series
through degree 18, then round up on a $10^{-12}$ mesh.
The target on the right uses the lower exponential
polynomial through degree 15. The bound on $\pi$ is
checked by Machin's identity and alternating arctangent
sums.

For §2 the checker bounds the exponential tail after
degree 15 by $2x^{16}/16!$ for $0\le x<1$, uses the
even upper truncation for $e^{-x}$ and the alternating
upper sum through degree seven for $\ln(1+z)$, $0<z<1$.
It checks $f_0+|g_0-g|\le f$ and $e^{s-f-g}/2\le1-p_0$.
It also verifies the final margins in §6 using the series
$\ln2=2\sum_{j\ge0}3^{-2j-1}/(2j+1)$ with a geometric
remainder.

## 5. Choosing offsets for two different gaps

Suppose two distinct masks have failures of (1), each on
a sequence with only $o(X)$ successful starts. Write
$F_i,h_i,D_i,Y_i$ for their gaps, steps, difference
operators and complete raw columns, for $i=1,2$. Use
$$
           f_i=F_i/X,\qquad A=.078-\max(f_1,f_2)\ge.003 .
$$
We will exclude such a pair whenever
$$
          H_{b_1}(1+f_2/A)+H_{b_2}(1+f_1/A)<\ln 2             \tag{8}
$$
with a fixed positive margin. We count the translates
needed to commute the two difference operators. Overlapping
sets of positions let us describe each distinct column
only once within its field.

For any sufficiently small fixed $\eta>0$ there is a
nonempty set $V$ of boundedly many integer offsets with
minimum zero and span at most $(A-\delta)X$ for some
fixed $\delta>0$, such that for each $i$
$$
 \begin{split}
 |V\cup(V+h_i)|&\le(1+\eta)|V|,\\
 |V+\{0,h_i,F_i,h_i+F_i\}|&\le(1+f_i/A+O(\eta))|V|.
 \end{split}                                               \tag{9}
$$
All offsets are multiples of
$Q=\prod_{p\le\lfloor\sqrt{\ln\ln X}\rfloor}p$ over primes.
The legal steps and gaps are divisible by $Q$, and
$Q=X^{o(1)}$ exceeds $(\ln m)^4$ eventually by the prime
number theorem. Thus **distinct** offsets generated in
this construction suffice for the
[nearby-start theorem](paired-intact-nearby.md), even with
overlapping early lists.

Here are details of (9). Choose a large integer $R_0$
with $(1+\eta)^{R_0}>(R_0+1)^4$. For any four integer
generators the images $B_l$ of $\{0,\ldots,l\}^4$ under
their linear combination satisfy
$|B_{l+1}|\le(1+\eta)|B_l|$ for some $0\le l<R_0$,
by multiplying the ratios. Choose an integer $M_0$
sufficiently large in terms of $\eta$ and the lower bound
$.003$ for $A$. Simultaneous pigeonholing gives
$1\le q\le(100R_0)^2$ and integers $a_i\ge0$ with
$$
               |qM_0 f_i-a_i|\le1/(100R_0)\qquad (i=1,2).
$$
Indeed compare the fractional parts of multiples of
$(M_0 f_1,M_0 f_2)$ in a square grid. Round $X/(qM_0)$
to a multiple $P_0$ of $Q$ and use the four generators
$$
               h_1,\quad h_2,\quad F_1-a_1P_0,\quad F_2-a_2P_0 .
$$
Each has absolute value at most $P_0/(50R_0)$ eventually.
Thus $B=B_l$ has span below $P_0/10$. Translate $B$
to minimum zero and apply the same translation to
$B_{l+1}$. The latter contains $B$ and its shifts by
each generator, so the union of these shifts adds at
most $\eta|B|$ elements outside $B$.

Take
$$
          r_0=\lfloor AX/P_0\rfloor-2,\qquad
          V=\bigcup_{0\le j<r_0}(jP_0+B).
$$
The blocks are disjoint, $r_0\gg M_0 A$ and their total
span is less than $AX-P_0$. Since $P_0/X$ has a fixed
positive lower bound, this gives the required margin.
The first inequality of (9) follows by shifting each
block by one generator. For the second, there are
at most $r_0+a_i$ block locations, each contained in a
translate of
$B+\{0,h_i\}+\{0,F_i-a_iP_0\}$. This last set has size
at most $(1+3\eta)|B|$. Indeed each single shift adds
at most $\eta|B|$ elements, and the double shift adds at
most $|(B+h_i)\setminus B|$ more.
Since $a_i/r_0=f_i/A+O(\eta)$ for sufficiently large
$M_0$, this proves (9). All sizes are bounded in terms
of $\eta$ alone.

## 6. Comparing the two entropies

Choose $y$ in §1 on an interval of length $\gg_\eta X$
so the tested bases with offsets in (9) lie inside $I$
with a fixed positive relative margin. This is possible
by the span bound and $h_i=o(X)$. Use the same $y'$ for
all paths. At $w\in V$ take the turns
$$
                 D_1D_2(Y_1-Y_2)(y'+w).                       \tag{10}
$$
They have independent Haar limits conditional on
$\mathcal R$. Indeed at each of the distinct raw columns
use the translated version of
[the nearby-start theorem §§1 and 6](paired-intact-nearby.md).
Its prescribed stride is exactly the $R$ of §1. It
allows the raw omitted units needed to obtain every
$W_j$, and bounded tests of the untranslated $y$ and
independent row draws, hence all the stated coefficient
data. Each fixed nonzero Fourier test of (10) has a
nonzero coefficient at its first active center because
all four increments are positive. Repetitions of later
columns are merged. Passing to a subsequence fixes the
cardinalities, orders and coincidences in this bounded
family. This proves the asserted conditional law in the
joint weak limit.

For the first field, take the $T$-bit words of $D_1Y_1$
at offsets
$V_1=V+\{0,h_2,F_2,h_2+F_2\}$, and interchange indices
for $V_2$. Decompose $V_i$ into paths of consecutive
$h_i$ translates. Their number is $O(\eta |V|)$ because
each of the four translates of $V$ has at most $\eta |V|$
last points in this direction, by (9). Regard each
position as an edge start, allowing a final physical
endpoint for the last edge of each path. Estimate (4)
applies on every path. The preceding coefficient identity
uses translations by $o(X)$ even on paths in the displaced
portions of the scan.

The two collections of words determine the first $T$
bits of (10) up to a bounded number of choices per
center, by adding and subtracting eight angles given to
precision $2^{-T}$. Their joint entropy conditional on
$\mathcal R$ must therefore be at least
$T|V|\ln2-O(|V|)$. By subadditivity, (4) and (9),
$$
     \ln2\le H_{b_1}(1+f_2/A)+H_{b_2}(1+f_1/A)
             +O\left(\eta+(k_0+1)/T+2^{-k_0}\right).
$$
This contradicts (8) on choosing $\eta$ sufficiently
small and then $k_0,T$ sufficiently large. The cutoff
constant $c$ can be taken small enough for the resulting
fixed family of columns before the scale limit.

For two $.600$ tests with $f_1+f_2\le.002$ or two $.586$
tests with $f_1+f_2\le.00008$, respectively, the left
side of (8) is at most
$$
       H_{.600}(2+.002/.076),\qquad
       H_{.586}(2+.00008/.07792).
$$
For one test from each row of the theorem the bound is
$$
            H_{.600}(1+.00004/.077)
                    +H_{.586}(1+.001/.077).
$$
All three are less than $\ln2$ with fixed slack by §4.
This includes every possible pair of failures in the
table at distinct masks. If no uniform positive count
constant existed we could take proportions tending to
zero along such pairs, just excluded. This proves the
common exception for the table.

## 7. A prescribed gap and ordinary advances in one residue class

At a single gap $F$ there is no need to translate by
the other gap. Use the same construction of §6 with
$V=\{u h_1+v h_2:0\le u,v<n\}$ for a large fixed integer
$n$, identifying repeated offsets. Its span is $o(X)$.
Each component under either step has at least $n$ points,
by varying that coordinate in any representation. In
place of (10) use
$$
                \Delta_{h_1}\Delta_{h_2}\Delta_F
                            (Y_1-Y_2)(y'+w),\qquad w\in V .
$$
Thus $V_1=V\cup(V+h_2)$ and $V_2=V\cup(V+h_1)$.
The analogue of (9) costs only a factor $1+1/n$ for
each field, with $O(|V|/n)$ paths. The conditional Haar
argument is unchanged. Since $2H_{.586}<\ln2$, choosing
$n$ sufficiently large proves the prescribed-gap claim.

The same $.586$ statement at a prescribed gap has a
residue-class version. Put $H_0=2\Pi$. A class $a_0$
modulo $H_0$ is called good here if at most $.005J$
of the indices $1\le j\le2J$ satisfy
$$
                         (H_0,a_0+j)>2^{.005J}.
$$
There exist constants $K,C$ so that in either of the
following samples the successful proportion is bounded
below by a positive constant at every step outside one
possible mask depending on the gap and the sample.

* Choose a start uniformly on the scan in any prescribed
  good class, then add an independent uniform integer
  $0\le u<K$.
* Choose a start uniformly on the scan in any prescribed
  class, then add an independent uniform integer
  $0\le u<C\sqrt m$.

Discard a right margin for the advances. These assertions
use the resulting starts after the advance. They do not
assert a crossing at clock zero of every residue class.

Here are the changes to the proof. For the first sample,
if no fixed $K$ and proportion work, take $K\to\infty$
and proportions $o(1/K)$ in a contrary sequence. Then
the two trials fail at every fixed nonnegative advance
with probability tending to one for the base class. For
the second sample, at least $.99$ of the advances enter
good classes for sufficiently large $C$. Indeed among
$W$ consecutive integers the sum of logarithms of the
gcds with $H_0$ is $O(W\ln m+m)$ by counting prime
powers dividing $H_0$. Apply this with
$W=\lceil C\sqrt m\rceil+2J$, counting each integer
at most $2J$ times in the sliding slot windows. The
fraction of starts violating the good-class test is
$O((W\ln m+m)/(JC\sqrt m))$, which suffices on taking
$C$ large in terms of $c$. Condition on entering a good
class. Failures outside a vanishing proportion persist
at each fixed further advance, since shifting the
unconditioned clock by a fixed amount changes its law
by $o(1)$.

Use the resulting base as $y$ in §1. Its law is invariant
up to $o(1)$ in total variation under shifts by multiples
of $H_0$ of size $o(X)$. Every use of translation in
the preceding coefficient identity and the entering
term estimate is of this form. The entropy proof averages
the time costs by telescoping (5), so it needs no
stationarity under ordinary advances.

Finally the translated coupling in [the nearby-start proof
§2](paired-intact-nearby.md) works here at each good base.
The least active column in the prescribed-gap Fourier
test has offset a multiple of $H_0$. Thus its deterministic
small parts through $P=m/10$, from the gcd with $H_0$,
pass the displayed bound outside $.005J$ slots. The extra
factor two in the stride costs at most a factor two in
each part, and each additional step prime removes at most
one slot. The remaining higher prime powers obey the
independent-digit estimate of [the progression proof
§2](paired-intact-gram.md). In particular the expected
extra log part at any slot is $O(\ln m)$ by the geometric
valuation tails after the fixed digits. Markov leaves
at least $.05j$ slots of compulsory part $\le2^{.01j}$
in $[.25j,.4j]$ with probability tending to one, at the
highest active index $j\in[J-1,2J]$. This replaces the
ordinary average over $y$ in that proof. All subsequent
bounds are uniform in the exposed small parts. The
conditional Haar law and hence the same entropy
contradiction follow in both samples.
