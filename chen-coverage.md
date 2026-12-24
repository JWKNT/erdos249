# Covering an interval with signed gaps of strict returns

Use the [gap-walk notation](chen-gap-walk.md#1-result),
in particular $L=\ln X$, $B=\ln L$, and write $d_e=n-v$
for the positive gap of $e=[n]-[v]$. Write
$S=\sum_{i\ge1}\varphi(i)2^{-i}$. The coverage here concerns
distances between indices. We do not claim small absolute
real errors.

## 1. Result

Fix an integer $F\ge1$. There are positive integers $D_F,k_F$
such that for every sufficiently large $X$ **every positive
multiple of $D_F$ through $X$** is a sum
$$
                    \sum_{i=1}^l\sigma_i d_{e_i},
      \qquad 2\le l\le k_F,\qquad \sigma_i\in\{-1,1\}.
$$
The edges use disjoint centers in $[2.4X,2.7X]$ and have
all of (2) of the gap walk with the changes
$$
           d_e\asymp_F X,\qquad |T(e)-J_e|\le1/F,
           \qquad J_e\in2\mathbb Z\setminus\{0\}.
$$
In particular each has $W_n=W_v$ and the three visible levels
$m,r,m+2$ with a strict drop. A single positive position
$u_0$ with odd half-totient can be fixed **before** choosing
the target. Each negative position $u_0-d_e$ has even
half-totient. The original depths can differ.

If instead $Z=Z(X)\to\infty$ arbitrarily slowly with $Z\le B$,
all positive multiples through $X/Z$ can be prescribed with
$d_e\asymp_F X/Z=o(X)$. One can use the same $D_F,k_F$ in
both statements. In either, **any list** of at most
$X\exp(-C_F B^2)$ targets, including repetitions, can be
realized simultaneously, with all the original centers in the
list disjoint and the same $u_0$. Here $C_F$ is fixed.

In place of $D_F$ one can take a modulus that may depend on
the scale and satisfies
$$
                     12\mid d_X,\qquad
               d_X\ll F(\ln(2F))^{C}                          \tag{1}
$$
with absolute constants. For the interval through $X/Z$ the
number of edges per target is also $O(F(\ln(2F))^C)$.
The scale-independent choice can be the least common multiple
of all possible moduli in (1).

## 2. The sampling input with a flexible extra prime

Use the [nearly linear proof](chen-linear-walk.md), keeping
its absolute constants $K,C_1$ and $Q=\lceil(C_1F)^K\rceil$.
We can use the extra prime $\ell\equiv3\bmod4$ in $(Y,2Y)$
for any
$$
                         Y_0(F)\le Y\le B                      \tag{2}
$$
once $X$ is sufficiently large in terms of $F$. Take $Y_0(F)$
sufficiently large with $Y_0(F)>Q$ and $Y_0(F)\ge(2F)^{20}$.
We verify this change since the original choice was a large
power of $B$.

* In the [multiplier construction](chen-sums.md#3-two-supplies-with-coprime-odd-factors),
  $s=\lfloor B/8\rfloor$ and the allocation primes are in
  $[s^2/8,s^2/2]$. Thus $\ell$ is now **below** all of them.
  Neither the ordinary slot primes nor their rough residuals
  have any prime divisor through $2Y$. This leaves the
  coprimalities and unique recovery of the factors unchanged.
  The reciprocal mass of the eligible $\ell$ is
  $\asymp1/\ln Y$ uniformly, by the fixed-progression prime
  number theorem for all $Y$ above a sufficiently large
  constant. Deleting the possible exceptional prime costs
  at most $1/Y$, even if $Y$ is fixed. The other conductor
  exclusions on large factors remain unchanged. Excluding
  $z_i=1\bmod\ell$ at auxiliary slots costs $O(1/Y)$
  in reciprocal mass at each, by Brun–Titchmarsh. This is
  smaller than half the available mass for large $Y_0(F)$.
  The extra singular factor in the Chen estimate and the
  upper sieve is bounded. The logarithmic size margins on
  the multipliers are unchanged.
* The [ordinary predecessor calculation](two-unit-return.md#3-keeping-the-entering-prefixes-divisible)
  imposes the independent tests only at primes above $L^{20}$.
  As in [the short-gap supply](chen-short.md#2-large-primes-in-the-chen-multipliers),
  ordinary slot primes and all auxiliary primes are beyond
  the upper cutoff $X^{1/B^4}$. Our $\ell$ is below the lower
  cutoff. If $\ell$ divides a predecessor this adds a factor
  to its totient and cannot reduce the lower bound on its
  two-adic valuation from the recorded primes.
* In the [line and window arguments](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope)
  the changed multiplier still has $(u,b_*)=2$ and
  $v_2(b_*)=1+3j$. Omitting $\ell$ and all prime divisors
  of $\ell-1$ from the regularity tests costs
  $O(\ln(2Y))=O(B)$ exceptions. The extra multiplier is
  still $L^{o(1)}$. Use the
  [averaged estimates](chen-fixed-walk.md#2-averaging-the-fixed-determinant-and-the-step-coefficient)
  for deleting nearby choices of $\ell,\ell'$. In particular,
  do not use the older bound containing $B^{C_1}/Y$.
  The estimates there involving $Y$ hold with absolute
  constants for all sufficiently large $Y$. The condition
  $\ln(\delta_2Y/F^2)\gg\ln Y$ for the short interval
  around $\ell$ follows by increasing $Y_0(F)$.
* For the [joint congruence bound](chen-linear-walk.md#2-the-joint-congruence)
  we have $\ell>Q$, and the auxiliary and ordinary slots
  have the same lower size margins as before. The divisor
  bound (9) there uses only the split at $Y^{1/3}$ and
  $\ln Y\le3\ln d$ for $d>Y^{1/3}$. The deletion estimates
  and (10)–(15) there use $Q<Y$, the preceding short-interval
  bound, and the power margins $Y=X^{o(1)}$.
  For fixed $F$ all constants in these estimates can be
  kept uniform by increasing the large-$X$ threshold.

We make two additional selections. Write $\mathfrak P$
for the reciprocal multiplier mass and
$$
               M_0=X\mathfrak P/L^2,\qquad
               E_0=XG\mathfrak P^2/L^4.
$$
Both are $X^{1-o(1)}$, $M_0\ge X\exp(-O(B^2))$ and
$E_0/M_0$ exceeds every fixed power of $B$. On the initial
$\gg M_0$ centers of the more numerous type with
$2^{R_0}\mid P_{n-1}$, count all unordered distinct pairs
with equal $W$. Their number is $O(E_0)$. Indeed the
exceptional lines cost $X^{1-\Omega(1)}$ by the
[fixed determinant deletion](chen-short.md#3-the-length-and-determinant-estimates).
For the others use the [line estimate (6)](chen-fixed-walk.md#4-the-measure-on-gaps)
at zero frequency and the averaged estimate (5) there
with divisor one. These estimates precede all tail tests
and the deletion of close $\ell,\ell'$.

Delete all centers incident to more than $C_2E_0/M_0$ of
these pairs. There are $O(M_0/C_2)$ such centers by the
degree sum. A sufficiently large absolute $C_2$ therefore
leaves $\gg M_0$ centers. The original lower bound by grouping
$W$ and the rounded tail bins still gives $\gg E_0/F$
off-diagonal edges. All upper bounds for the deletions
remain valid, choosing the small deletion constants after
this fixed loss.

The visibility deletion is independent of any $o(X)$
gap assumption. Indeed put $b=\lceil2.4X\rceil$,
$D=\lfloor.9X\rfloor$ and $q_e=2^{n-b}-2^{v-b}>0$.
For every remaining edge with $m>D$,
$$
  2^D\mid P(e),\qquad
  P(e)+T(e)=q_e2^{b-2}(S-3/4),\qquad X/(4L)<|T(e)|\le 2X .
$$
For two such edges $e,f$, the integer
$q_eP(f)-q_fP(e)$ is divisible by $2^D$ and has magnitude
$O(X2^{.3X})$, so vanishes. Thus $T(e)/q_e=T(f)/q_f$,
and $2^{n-b-1}\le q_e<2^{n-b}$ puts all their larger
centers in an interval of length $O(B+1)$. The degree
bound makes the total loss $O((B+1)E_0/M_0)=o(E_0/F)$.

As in [Section 1 of the nearly linear proof](chen-linear-walk.md#1-restricting-the-lines)
keep a band $|\ell-\ell'|\asymp U$ with
$\gg E_0/(F\ln(2F))$ edges and put $N=XU/Y^2$. Then
$$
      X/(YF^2)\ll N\ll X/Y,\qquad d_e\asymp N.
$$
Increase $Y_0(F)$ so all these gaps are below $.05X$.
Average over primes $u_0\equiv3\bmod4$ in
$[1.46X,1.48X]$. For each gap the
[translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $a_{u_0-d_e}$ odd on only $o(X/L)$ choices,
uniformly. Hence one $u_0$ leaves a proportion $1-o(1)$
of edges with its other position even. Retain these.
At depth $K_e=n-1-u_0$ the two positions are
$+u_0,-(u_0-d_e)$, both legal through $K_e+2$ since
$.92X-O(1)\le K_e\le1.24X$, the smaller position exceeds
$1.41X$, and the larger is below $1.48X+1$.
In particular $m+2$ is visible.

Let $\mu$ be the law of $d_e$ of a uniform remaining edge.
Its incidence probability at any center is
$O(F\ln(2F)/M_0)$. By the
[high moment (15)](chen-linear-walk.md#5-paying-for-the-rounding-just-once),
for a fixed integer $h\ge1$,
$$
                 \int_0^1|\widehat\mu|^{2h}\ll R/N,
       \qquad R=F(\ln(2F))^{C_3},                               \tag{3}
$$
with absolute $C_3$. We may increase $R$ by an absolute
factor so $R\ge1$. In fact retaining a fixed proportion of
edges preserves this bound by positivity of the collision
count, at cost a constant to the power $2h$.
Every gap is divisible by four since $2\Vert n+1,v+1$.
Also neither $n$ nor $n+1$ has a factor three, so $n=1\bmod 3$
and likewise for $v$. Thus every gap is divisible by 12.

## 3. A dense set whose elements can be used repeatedly

Take $k=2h+2$. By Fourier inversion and (3) the largest
atom of $\mu^{*j}$ for every $j\ge 2h$ is $O(R/N)$.
The support of $\mu^{*k}$ is contained in $[0,C_4 N]$
for an absolute $C_4$. Consequently
$$
  \mathcal A=\{a:\mu^{*k}(a)\ge c_0/N\},\qquad
                  |\mathcal A|\gg N/R                         \tag{4}
$$
for a sufficiently small absolute $c_0>0$. Indeed the
discarded atoms have total mass at most $1/2$.

Every $a\in\mathcal A$ can be written as a sum of $k$
gaps on disjoint centers avoiding any prescribed set
$\mathcal B$ of at most $c_FM_0$ forbidden centers,
for small fixed $c_F>0$. To see this draw $k$ edges
independently. For each slot the chance to hit $\mathcal B$
is $O_F(|\mathcal B|/M_0)$. For each pair of slots the
chance to share a center is $O_F(1/M_0)$ by conditioning
on the first edge. In either case condition on the edges
in the offending slots, leaving at least $2h$ independent
draws. The additional condition that the sum equal $a$
has conditional probability $O(R/N)$. Thus the total
probability of a bad representation with this sum is
$$
                O_F((|\mathcal B|+1)R/(M_0N))<c_0/N
$$
for the indicated choice of $c_F$ and large $X$. This
proves the assertion. No independence after conditioning
on the sum is assumed.

One can also forbid any bounded number of gap values, and
prevent two of the $k$ gaps from being equal. Indeed the
largest gap mass is $O((R/N)^{1/(2h)})=o(1)$ by the event
that $2h$ samples all have that gap in (3). Condition on the
offending one or two slots as before. This adds $o_F(1/N)$
to the probability of bad representations. Thus all negative
positions within any one target may be taken distinct.

## 4. Covering the subgroup

Let $H=\max\mathcal A-\min\mathcal A$ and
$d_X=\gcd(\mathcal A-\mathcal A)$. By (4),
$$
       H\gg N/R,\qquad 12\mid d_X,\qquad
       d_X\le H/(|\mathcal A|-1)\ll R .
$$
Modulo $H$ the translates of $\mathcal A$ have
$|\mathcal A|-1$ elements. The subgroup generated by
$\mathcal A-\mathcal A$ consists of the multiples of $d_X$.
Every member of the subgroup is a sum of
$O(H/|\mathcal A|)$ generators. Indeed take a shortest
path from zero using these generators. If two vertices
separated by at least two steps have intersecting translates
of $\mathcal A$, their difference is one generator and gives
a shortcut. Thus the translates at every other vertex are
disjoint and counting them proves the bound.

For a positive multiple $d$ of $d_X$, lift
this representation modulo $H$ to the integers, choosing
one integer difference in $[-H,H]$ for each generator.
The error is an integer multiple of $H$ of magnitude
$O(d+H^2/|\mathcal A|)$. Since $H\in\mathcal A-\mathcal A$,
this gives an exact sum of
$$
              O\left(\frac{H}{|\mathcal A|}+\frac dH\right)
                        \ll R(1+d/N)                           \tag{5}
$$
differences. For $Z\to\infty$ as in Section 1 take
$Y=Z/F^2$, allowed by (2) eventually since $F$ is fixed.
Then $N\gg X/Z$ with an absolute constant and $N\ll_F X/Z$.
Thus (5) is $O(R)$ throughout the interval through $X/Z$.
For fixed $Y=Y_0(F)$ and $d\le X$ the same proof costs
$O_F(1)$ differences.

Realize the two elements of $\mathcal A$ in each difference
successively by Section 3, forbidding all centers used so far.
Even repetitions of $H$ cause no repeated sites. The total
number of forbidden centers stays below $c_FM_0$ for any
list of at most $X\exp(-C_F B^2)$ targets if $C_F$ is
chosen sufficiently large. This gives the simultaneous
assertions, with at least two edges used for every positive
target. Taking the least common multiple of all positive
integers through an absolute constant times $R$ gives
the promised $D_F$.

The argument controls the index of the subgroup, without
identifying it. Every gap in this construction is a multiple
of 12. Another potential restriction comes from rationality
itself. If $S$ is rational with odd denominator part $q$, then
for fixed $F>q$ and large $X$ all the selected $T(e)$ are
integers. Thus $\operatorname{ord}_q(2)$ divides every
$d_e$ and hence $d_X$ (take the order to be one for $q=1$).
Even in the abstract density argument, restricting gaps to
multiples of an integer of size comparable to $F$ can reduce
the density by a factor of order $F$. We obtain neither the
numerical modulus 12 nor a modulus uniform for unbounded $F$.
