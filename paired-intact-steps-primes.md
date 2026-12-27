# Both strict orders at a prescribed start by varying the auxiliary prime

Use the [original comparison](paired-intact-point.md) at
remote length $L$ with $m$-slot reference. Keep the entire gap
and pairing fixed. Write $g=2\Pi$, so the legal step is
$l=g p_*$, $p_*$ prime in $[m^3,2m^3]$ with
$p_*\nmid G+e$ for $|e|\le3m$. Write $W_l(t)$ for the
**last-row remote omission** at $R=2N-1$,
$$
 W_l(t)=D_L^t(2R)-D_\infty^t(2R)
$$
with step $l$. The first theorem is unconditional, with no
hypotheses on the observed means.

**Theorem.** Fix $A>0$. Use $1\le c<d\le2$ with
$d-c\ge (\ln m)^{-A}/8$ and sample the legal primes
$p_*\in[c m^3,d m^3]$. At **every individual** $t$ in the scan,
uniformly in the gap, in any real $s$ and in either sign $\sigma$,
$$
   \mathbb P_{p_*}\{\sigma\sin(2\pi(s+W_l(t)))>.02\}>.016
                                                               \tag{1}
$$
for all sufficiently large scales. The same bound holds for
the simultaneous event with both true omitted last rows
$U_{R,0},U_{R,1}$ in place of $W_l$, since their reference
contributions are $o(1)$ uniformly and the proof has fixed slack.
The proportions are separate for the two signs.

**Consequence.** Suppose at least two steps have a retained
reference at a common left endpoint $a$, in the
[block theorem](paired-intact-block.md), and their common
period is $q=1$ with nonzero lift. Use $H$ for the largest
retained step and $w=\min J_H$,
where $J_H$ is $J_*$ of the [common model](paired-intact-steps.md)
using that largest step as one of the two. For $(\ln m)^{-A}\le\delta<1$,
take **any prescribed** start
$$
                    w\le t\le a+(1-\delta)NH .
$$
Then at more than $.016$ of the legal primes
$[m^3,(1+\delta/8)m^3]$ the original short comparison satisfies
$$
             N(C_i^o(t)-C_i(t))>.1\,|x_{R,i}(t)|             \tag{2}
$$
for reference zero. The **opposite** inequality with $(C_i-C_i^o)$
in place of $(C_i^o-C_i)$ also holds at more than $.016$ of
those primes. Each sign holds jointly for the two references
if the common period in single steps is $k=1$. This includes whenever
one of the retained references is reference one. The chosen
primes may depend on $t$ and the requested sign. If
$H\ge(1+\delta)m^3g$, the interval of primes
$[m^3,(1+\delta/2)m^3]$ works at **every** $t\in J_H$.

To see this use [the common real scalar](paired-intact-steps.md).
For the references in the assertion the main rational model cancels,
and the absolute lift error on these steps is at most
$$
   2^{-5NH+O(DH)}\,2^{t-w+(2R+1)l}\le 2^{-\delta NH/3},
$$
since $l\le (1+\delta/8)H$, $D=\lceil\log_2(8\ln m)\rceil$.
This also proves the formula for these allowed $l>H$ directly
from the common denominator, even though the block at such $l$
need not be retained. All lifts have one common nonzero sign.
For the last assertion with $l$ strictly smaller than $H$ use
the same argument with the saving in $l$ alone.
Now the [last-row expansion](paired-intact-point.md#3-comparison-of-the-means)
and (1) give (2). The notation $x_{R,i}$ is the last real lift from (1) of
the common model at the chosen step. The remote and reference means here
have exactly their original lengths. In particular if **all**
steps are retained, (2) holds throughout $J_H$ for a positive
fraction of all step choices, for each sign separately.

## 1. The variable prime and its active divisors

Write $B=\ln m$, $b=\sqrt B$, $P=m/10$, $Y=X2^{-L}$,
$\alpha=1/4$. We may first sample all primes of the prescribed
interval because the number removed by legality is $O(m^2/B)$
by the log-product bound, compared with $\sim(d-c)m^3/(3B)$ primes by the
prime number theorem with arbitrary logarithmic saving.
The sites of $W_l$ are
$$
    n_{v,z,j}=C_{z,j}+(2R+v)g p_*,
      \quad C_{z,j}=t+zG+L+1+j,\qquad v,z\in\{0,1\},\ j\ge0 .
$$
Use sites through $j\le3m$ with the usual geometric error.
At each site absorb into $F_P$ every prime $p>P$ dividing
**both** $C_{z,j}$ and the slope $(2R+v)g$. This gives
a factor $F'_{v,z,j}$ independent of $p_*$ with
$1/B\ll F'_{v,z,j}\le1$, by the bound on the number of
prime divisors and Mertens. The correction
$n(F_P-F')-\chi(n)$ in the proper-divisor identity contributes
a real number independent of $p_*$ up to $o(1)$, by freezing
$n/X$ at $(t+zG)/X$ with error $O(Y(Nl+m)/X)=o(1)$ after weighting.
The same freezing works for the remaining terms. Thus the
fixed-prime correction can be included in the arbitrary rotation
$s$. A prime dividing the slope alone does not hit this site.

A variable hit at a site is called active for
$$
      P<p\le Z_j=P e^{\alpha b}2^{-j}.
$$
Primes dividing just $C_{z,j}$ can be ignored here since
$p<p_*$. Each other active label, meaning a site and a prime,
is one **reduced** residue of $p_*$ modulo $p$. Its signed
linear contribution is
$$
       \theta_{v,z,j,p}=
    -(-1)^{v+z}\,Y\,2^{-1-j}\frac{t+zG}{X}\frac{F'_{v,z,j}}p .
$$
On rows with at most two active hits the product linearization
error is $O(Y/P^2)=o(1)$, even if the two hits are at the
same site. All higher costs together have unsigned expectation
$o(1)$. Indeed for $p\le m^2$ the hit probability at a variable
site is $O(1/p)$ by the
[interval Brun–Titchmarsh bound, Theorem 1.4.4](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44).
For $p>m^2$ count integers in the progression and divide by
the number of primes to obtain $O_A(B/p+B^{A+1}/m^3)$. Thus the total
weighted cost, using the prime reciprocal sums as in the
[omission calculation](paired-poisson.md#2-reduction-to-individual-large-primes),
is
$$
 \ll \sum_{j\ge0}\frac{Y 2^{-j}}{B\max(P,Z_j)}
         +Y(B/m^2+B^{A+2}/m^3+2^{-3m})=o(1).
$$
All fixed divisor corrections have already been included in
the rotation, including at the higher costs.

## 2. Resolving collisions and first moments

The total model weight of active labels, each given mass
$1/(p-1)$, tends to
$$
                         \Lambda=2\alpha^2/\ln2.
$$
Temporarily include every active site and prime in this count.
Remove primes up to $mB^5$ above $P$. Among larger primes
remove all divisors of slopes or intercepts at any of these
sites, and all divisors of nonzero determinants
$$
 C_{z,j}(2R+v')-C_{z',j'}(2R+v).
$$
The total model weight lost is $o(1)$. Indeed the small primes
cost $O(b\ln B/B)$ by the prime reciprocal estimate. The
nonzero products have log $O(Bm)$ after removing the factor
$g$ of slopes, so the remaining cost is
$O(b Bm/(mB^5\ln m))$. Fixed hits have already been absorbed
in the rotation.

A zero determinant at distinct sites requires $v\ne v'$
since $G$ exceeds the slot range. Then $2R+v$ divides
$C_{z,j}$ by coprimality with $2R+v'$, which permits at most
one $j$ at each corner. Remove those $O(1)$ sites, losing
$O(1/b)$ more model weight. All active variable hits removed
in this paragraph and the preceding one cost $o(1)$ actual
probability by Brun–Titchmarsh. The remaining different labels
at a single prime occupy distinct residues of $p_*$.

The measure with atoms at the indicated $\theta$ and masses
$1/(p-1)$ converges on the circle to $\Lambda$ times Haar measure.
Indeed this is the prime sum in
[the omitted exponent proof](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
at each fixed nonzero Fourier frequency. The upper cutoff
differs by a bounded factor from that used there for each
such frequency, which costs $O(1/b)$ in total weight. The
signed coefficients before $Y2^{-j}/p$ remain between $\gg1/B$
and $O(1)$ in magnitude and are independent of $p$ for each
site. Deleting the exceptional labels and replacing $1/p$
by $1/(p-1)$ also cost $o(1)$.

For any bounded test on a single label, the sum over labels
of the actual expected weighted hits agrees with this model
up to $o(1)$, uniformly. This follows by
[Bombieri–Vinogradov at both endpoints, Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
as in [(9) in the affine count](affine-correction.md). The largest modulus is $m^{1+o(1)}$, below
$(m^3)^{.4}$. There are $O(b)$ labels at any one modulus, and
the sum of the maximal progression errors is $O_F(m^3/B^F)$
for each fixed $F$, so we can take $F>A+3$. For any pair of different primes the hit
probability is at most
$$
                       \frac{6+o(1)}{(p-1)(p'-1)}              \tag{3}
$$
by interval Brun–Titchmarsh at the CRT residue. In fact the
prime interval has length $(d-c)m^3$, the modulus is
$m^{2+o(1)}$ and the ratio of the two logarithms
$\ln(m^3)/\ln((d-c)m^3/(pp'))$ tends uniformly to three.
Labels on the same prime cannot hit together.

## 3. A two-hit inequality for a fixed arc

Keep the fixed correction in the rotation $s$. Take an arc
$I$ of length $a_0=.49$ centered at $\sigma/4$. For each
realized active hit $j$ put
$$
 b_j=\mathbf1_{s+\theta_j\in I},\qquad
 b_{jk}=\mathbf1_{s+\theta_j+\theta_k\in I}.
$$
The indicator of having exactly one or two active hits and
$s+\sum\theta_j\in I$ is at least
$$
       \sum_j b_j-\sum_{j<k}(b_j+b_k)(1-b_{jk}/2).               \tag{4}
$$
Indeed for one hit this is equality and for two hits the
right side is $(b_1+b_2)b_{12}/2$. For three or more hits
each $b_j$ is deducted at least once.

Take expectations. Each factor in the pair sum is nonnegative,
so (3) bounds its cost by the product-model value times $6+o(1)$.
The product measure for the two phases tends to $\Lambda^2$
times product Haar measure. In that measure $b_j$ and $b_{jk}$
are independent, giving pair integral $2a_0-a_0^2$ before the
mass factor. All arc estimates are uniform in the rotation
by compactness and the Haar-null boundaries. Extending the
pair cost to the whole product only increases the upper bound.
Thus the probability in (4) is at least
$$
    a_0\Lambda-3\Lambda^2(2a_0-a_0^2)-o(1)
                       =.01617734\ldots-o(1).
$$
On the chosen arc the signed sine is at least
$\sin(\pi/100)>.0314$. Section 1 and Markov give (1) since
the discarded probability is $o(1)$ and the phase errors
are $o(1)$ in probability on the one- or two-hit event.
This proves the claim for every prescribed start.

## 4. Every prescribed adjacent pair, both orientations

The same proof supplies **each of the four sign patterns** at
two prescribed times $t,t+k$ with any fixed separation $k\ge1$ (independent of the model period), on more than
$.002$ of the step choices for each pattern separately. In (1)
use the sine threshold $.01$ and allow independent rotations at
the two times. In (2) use the margin $.05|x_{R,i}|$ at each
time, provided both lie in the specified interval. In particular
both directions of an **actual strict reversal at a fixed adjacent
pair** occur on positive proportions of the auxiliary primes,
with all original rows and the same step in both tests.

Indeed write the fixed offset and active labels from Section 1 at
$t$ as $s_0$ and $\theta_j$. Up to errors tending to zero in
probability on the one- or two-hit event, the two arguments are
$$
                  s_0+\sum\theta_j,\qquad
                  s_1+2^k\sum\theta_j
$$
for fixed offsets $s_0,s_1$. To see this directly, advance the
omission $k$ times. Each step drops the next slot after doubling.
At each of the first $k$ slots the chance of an active variable
hit is $O_k(1/\sqrt B)$ by Brun–Titchmarsh. The variable higher
costs are negligible as before. All fixed terms can be included
in $s_1$. This argument also absorbs the arbitrary rotations,
and the very small reference errors are uniform.

For a prescribed sign at each time, take $I$ to be the set of
$z$ for which $s_0+z,s_1+2^kz$ lie in arcs of length $.495$
centered at the two requested quarter-turns. Before shrinking
the arcs from half circles their intersection in $z$ has measure
$1/4$, since the first arc contains exactly $2^{k-1}$ periods
of the second condition. Thus $a_0=|I|\ge .24$. The new set
has boundedly many intervals uniformly in the rotations. Use
(4) with no additional rotation, testing the sum of the active
labels for membership in $I$. The same integral gives lower
bound
$$
   a_0\Lambda-3\Lambda^2(2a_0-a_0^2)-o(1)
     \ge .24\Lambda-3\Lambda^2(2\cdot.24-.24^2)-o(1)
     =.002069745\ldots-o(1).
$$
The signed sines before errors are at least
$\sin(\pi/200)>.0157$. This proves the assertion.
