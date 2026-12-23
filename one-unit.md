# A one-unit rounding bound at linear widths

Let $S=\sum_{n\ge1}2^{-n}\varphi(n)$, $K$ be the depth,
$B=K+3$, and $h$ the width. Write
$$
 a_n=\varphi(n)/2,\qquad s_n=\sum_{j\ge1}2^{-j}a_{n+j},
 \qquad t_i=(s_{B+i},s_{B+i+K}) .
$$
For $y=(y_0,\ldots,y_{h-1})$ put
$$
 U(y)=\sum_{i<h}2^iy_i,\quad
 F_j(y)=\sum_{i<h}a_{B+i+j}y_i,\quad
 W(y)=\sum_{j=1}^K 2^{K-j}F_j(y).
$$
Indices start at zero. Denote by $H$ the minimum $\|y\|_\infty$
among integer vectors with $W(y)=0$ and $F_0(y)$ odd.

For $U\in\mathbb Z$ and odd $p\in\mathbb Z$ write
$\tau=2^{K+2}US-p$. Define $R(U,p)$ by the **real** linear program
$$
 \min\|y\|_\infty,\qquad U(y)=U,\qquad
 \sum_{i<h} y_i t_i=(\tau,2^K\tau).
 \tag{1}
$$
Set $R_*=\min_{U,p}R(U,p)$. The optimization in the integer variables
is only two-dimensional. We allow $U=0$.

**Theorem.** Fix $0<c<C$. Uniformly for $cK\le h\le CK$ and
sufficiently large $K$,
$$
 \boxed{\qquad \lceil R_*\rceil\ \le\ H\ \le\ \lceil R_*\rceil+1 .\qquad}
 \tag{2}
$$
In fact at each individual $(U,p)$, if (1) has a real solution of
norm at most an integer $D\ge1$, then it has an integer solution
of norm at most $D+1$. No bound on the size of $D$ is imposed.
All quantities in (1) can equivalently be computed with finite
rational data, by truncating the series for $S$ and both tails
at the common final totient index $B+h-1+K$.

To verify the lower bound, use
$$
 a_n+s_n\equiv 2^{n-1} S\pmod 2,\qquad
 W(y)=2^K\sum_{i<h}y_i s_{B+i}-\sum_{i<h}y_i s_{B+i+K}.
$$
Every integer witness therefore satisfies (1) for some $U,p$,
and every integral solution of (1) is a witness. Truncation
changes both sides of the last constraint in (1) equally because
$U(y)=U$. The minima exist for large $K$. Indeed on the subspace
$U(y)=0$ the two endpoint sums have full real rank by the
vectors used in Section 2 below. This gives a finite real minimum,
and any finite height cap bounds $|U|$ and $|p|$. Also $R_*>0$
since the zero vector does not have an odd $p$.

The theorem decides the height to within one, including for
exponential coefficient sizes. It does not decide whether the
last unit can be dropped. In particular the result at $R_*\le1$
alone gives height two. A [finite example at depth 96](experiments/steps.md#a-real-optimum-that-rounds-one-short)
has $\lceil R_*\rceil=433$ and $H=434$.

## 1. Two alternatives for a direction

The next argument uses the actual totient factors. The feature
we need is a large number of adjacent pairs at which the second
scalar projection has magnitude more than twice that of the first.
There is an alternative when almost all projections have one sign.

**Lemma.** Suppose $\|y^*\|_\infty\le D$ for some $D\ge1$ and
$W(y^*)=0$. Given a unit vector $\theta\in\mathbb R^2$ write
$g_i=\theta\cdot t_i$. For all sufficiently large $K$ at least
one of the following holds.

* At least $K^{0.99}$ indices $i<h$ satisfy
  $|g_i|\ge K/\ln^2 K$ and
  $\operatorname{sgn}(g_i)y_i^*\le D-1/\ln K$.
* At least $K^{0.99}$ indices $0\le i<h-1$ satisfy
  $|g_{i+1}|\ge2|g_i|+K/\ln^2 K$.

All bounds are uniform under the width hypotheses of (2).

### 1.1. Limiting residue profiles

Suppose both alternatives fail along a sequence $K\to\infty$.
Pass to a subsequence such that $h/K\to w\in[c,C]$,
$\theta\to\theta^\circ$, and $K\bmod q$ eventually equals a
fixed $\kappa_q$ for each prime $q$. This last step is diagonal
selection over the countably many primes.

For any finite cutoff $N$ and choices of residues $r_q\bmod q$
at $q\le N$, put
$$
 f_j=\prod_{\substack{q\le N\\r_q+j\equiv0\bmod q}}(1-1/q),
 \qquad f'_j=\prod_{\substack{q\le N\\r_q+\kappa_q+j\equiv0\bmod q}}
                    (1-1/q),
 \quad
 A=\sum_{j\ge1}2^{-j} f_j,\qquad
 A'=\sum_{j\ge1}2^{-j} f'_j .
$$
Products here and in this section are over primes.
We describe an interval $\mathcal R$ of allowed ratios $A'/A$.
For $d\in\mathbb Z$ write
$$
 D_d=\prod_{q:\ \kappa_q+d\not\equiv0\bmod q}(1-1/q).
$$
At most one $D_d$ can be positive. Indeed for distinct $d,d'$
the two prime sets together contain every prime except possibly
divisors of $d-d'$, and the prime reciprocal sum diverges.
Define $\mathcal R$ as follows.

| Case | $\mathcal R$ |
|---|---|
| All $D_d=0$ | $(0,\infty)$ |
| $D_0>0$ | $[D_0,1/D_0]$ |
| $D_d>0$ for $d>0$ | $[2^{-d}D_d,\infty)$ |
| $D_d>0$ for $d<0$ | $(0,2^{-d}/D_d]$ |

Every finite profile has ratio in this interval. For $d\ge0$
with $D_d>0$, the ratio $f'_{j+d}/f_j$ lies between $D_d$
and $D_d^{-1}$ since all other primes act identically on
both factors. Sum with weights $2^{-j}$, allowing a positive
unmatched prefix in $A'$ if $d>0$. For $d<0$ interchange the
lists.

We need the converse in the following form. Given any interior
point of $\mathcal R$ and any positive tolerance, there exist
$J,N$ and a residue choice through $N$ for which the ratio
is within that tolerance, even under arbitrary further factors
which leave the first $J$ terms in both lists unchanged. We
may take $J\ge2$, $N>4J$. For a singleton interval the same
holds at its single point, since we may agree on the first $J$
terms and make the tail negligible.

Here are details of the construction. At a divergent set of
available primes one can reduce a selected positive factor by
any desired multiplier in $[0,1]$ to arbitrary accuracy. Use
successive factors $1-1/q$ at sufficiently large primes,
stopping on first reaching the target for a positive multiplier.
For multiplier zero stop below the required tolerance. Each step
uses only finitely many primes, leaving divergence available for
the next step. A prime greater than $4J$ not used for reductions
can always be assigned to avoid both lists through $J$.

* If all $D_d=0$, fix the first term of each list as pivots.
  Assign residues arbitrarily at primes through $4J$.
  Reduce any other term among the first $J$ in either list
  without touching the pivots. For instance a prime assigned
  to hit $f_j$, $2\le j\le J$, automatically misses $f_1$
  if $q>4J$, and misses $f'_1$ provided
  $\kappa_q+1-j\not\equiv0\bmod q$. These primes have divergent
  reciprocal sum since $D_{1-j}=0$. For $f'_j$ use $D_{j-1}=0$.
  Other nonpivot terms may decrease. Now the two pivots can
  individually be reduced without touching the other, using
  $D_0=0$. This realizes any positive ratio to arbitrary
  precision. For clarity, the initial pivot factors are at
  least $1/(4J)$ even by the product over all integers.
  Thus the two target weighted pivot terms can be chosen of
  order $1/J$ with constants depending on the ratio, and
  $2^{-J}$ is negligible by first choosing $J$ large.
* If $D_0>0$ and the interval is nondegenerate, take a finite
  set of primes with $\kappa_q\ne0$ whose product of $1-1/q$
  is sufficiently close to $D_0$. Require $r_q=-1$ there.
  Take a fixed integer $j_2>1$ with $j_2\equiv1-\kappa_q\bmod q$
  for all these primes. This makes the ratios $f'_1/f_1$
  and $f'_{j_2}/f_{j_2}$ bracket the requested interior point,
  even after all other primes act. Indeed the other unaligned
  primes can change a ratio by factors between the remaining
  product and its reciprocal, and this product tends to one
  as the finite set increases. Take $J>j_2$ large and assign
  the other primes up to $4J$ arbitrarily. The primes with
  $\kappa_q=0$ have divergent reciprocal sum. Using these
  above $4J$, suppress all other terms in pairs and scale
  the two pivot pairs independently. The resulting ratio of
  sums can approximate every value between the two ratios by
  taking a weighted average. The two pivot denominators before
  scaling are at least $2^{-j_2}/(4J)$, so $J$ can be chosen
  large enough to control the tail, with $j_2$ already fixed.
* If $D_d>0$ for $d>0$, take a finite set of unaligned primes
  whose product is sufficiently close to $D_d$. Assign
  $r_q=-\kappa_q-1-d$ there. As above this makes
  $2^{-d}f'_{1+d}/f_1$ strictly below the desired ratio
  even after all other primes act. Keep this pair and the
  unmatched numerator term $f'_1$ as pivots. For $J$ large
  relative to $d$ and the chosen primes, assign the remaining
  primes through $4J$ arbitrarily. At aligned primes $q>4J$
  all terms in both lists through $J$ group according to
  their first-list index, with a second-list index $j$ using
  the first-list index $j-d$. These groups are distinct
  modulo $q$. Thus we can suppress every nonpivot group
  and scale independently the pivot pair and the unmatched
  term. Their combined ratio ranges from arbitrarily near
  the ratio of the pair alone to arbitrarily large. Again
  the two initial pivot weights are bounded below by a fixed
  multiple of $1/J$ and the tail can be neglected. For
  $d<0$ interchange the lists, replacing $\kappa_q$ by
  $-\kappa_q$ and $r_q$ by $r_q+\kappa_q$.

In each case fill in all unused primes through a sufficiently
large cutoff by avoiding the first $J$ terms. The requested
approximation is stable under subsequent changes to later terms
because their total weight in either list is at most $2^{-J}$.

### 1.2. The one-sign case

Write $x=n/K$ for $n=B+i$. At any fixed cutoff $N$ use
$r_q=n\bmod q$ and the true $K\bmod q$, which equal $\kappa_q$
for all large members of the subsequence. The finite projection is
$$
 G(x)=\theta^\circ_1 x A+\theta^\circ_2(x+1)A'.
 \tag{3}
$$
The average over $i<h$ of the absolute error between $2g_i/K$
and (3) is $O_{c,C}(1/N)+o(1)$ as $K\to\infty$ with $N$ fixed.
Indeed replacing $(n+j)/K,(n+K+j)/K$ by $x,x+1$ costs $O(1/K)$,
and the change in each totient product upon omitting primes
above $N$ is at most their reciprocal sum over the divisors.
For $j\le K$ each such prime divides the argument with frequency
at most $1/q+1/h$, giving the bound by summation. Larger $j$
cost exponentially little.

Unless $\theta^\circ_1,\theta^\circ_2$ have opposite signs and
$$
 -\frac{\theta^\circ_1 x}{\theta^\circ_2(x+1)}\in\mathcal R
       \quad\text{for some }1<x<1+w ,
 \tag{4}
$$
the projections (3) have a single sign $\sigma$ throughout this
open interval. On any compact subinterval their magnitude is
at least a constant times $\min(A,A')$, uniformly in the residue
choices and $N$. Indeed the positive ratio threshold in (4)
then stays separated from $\mathcal R$ on the compact interval.
Also the proportion for which $A$ or $A'$ is below $\eta$ is
$O_{c,C}(\eta)$ uniformly. To see this, use the first term and
bound the mean reciprocal of $\varphi(m)/m$ over each translated
interval by a constant. Expanding
$m/\varphi(m)=\sum_{a\mid m}\mu^2(a)/\varphi(a)$ gives the claim
by $\sum_a1/(a\varphi(a))<\infty$ and $m=O_C(K)$.

It follows that outside any prescribed small positive fraction
of indices, $\sigma g_i\gg K$. First take the compact interval
large enough, then choose $\eta$ small, then $N$ large and
use the error bound above. On the other hand
$$
 \sum_{i<h} (D-\sigma y_i^*)s_{B+i}
 =D\sum_{i<h}s_{B+i}+O_C(D K^2 2^{-K})\gg_{c,C}D K^2 .
$$
This uses $W(y^*)=0$, and the same reciprocal estimate gives
the lower bound for the sum of tails. Since $s_{B+i}\ll_C K$
and $0\le D-\sigma y_i^*\le2D$, a fixed positive proportion
of the indices have $D-\sigma y_i^*\gg_{c,C}D$. This proves
the first alternative, a contradiction.

### 1.3. A crossing at an interior point

If (4) holds, choose $x$ there so the ratio belongs to the
interior of $\mathcal R$ unless it is a singleton. This is
possible by strict monotonicity in $x$. The profile construction
gives a fixed finite template for which the zero of (3)
is a positive distance inside $(1,1+w)$, even after any
extension keeping its first $J$ terms. Indeed the root depends
continuously on $A'/A$ at the requested value. This remains
true with the actual $\theta$ for all large members of the
subsequence.

Put $W_0=10^{-3}\ln K$ and extend the template to primes up
to $W_0$, now using the true $K\bmod q$ and avoiding all
first $J$ terms at each newly assigned prime. Write
$f_j,f'_j,A,A'$ for the profile at this stage.
In particular $f_1$ and $f'_2$ are bounded below by fixed
positive constants. Take a large fixed $J_0\ge2$, to be
chosen in terms of these lower bounds. Choose a prime
$q\asymp\ln K$ above $W_0$ dividing none of
$K+\Delta$ for $|\Delta|\le J_0$. This is possible in
$[C_1\ln K,2C_1\ln K]$ with a sufficiently large fixed
$C_1$ by the [prime number theorem](https://dlmf.nist.gov/27.12),
since the logarithm of the product to be avoided is at most
$(2J_0+1)\ln(2K)$.

Compare the residue choices modulo $q$ which respectively
avoid both lists through $J_0$, or hit $f_1$ only through
$J_0$. At the resulting two profiles the quantity
$f_1 A'-f'_1 A$ differs by
$$
 -\frac{f_1}{q}(A'-f'_1/2)+O(2^{-J_0}/q)
$$
in the order hit minus avoid, with the right hand side using
the preexisting profile. Since $A'-f'_1/2\ge f'_2/4$, one of
the new profiles has $|f_1 A'-f'_1 A|\gg1/q$ by choosing
$J_0$ sufficiently large. This small perturbation preserves
the interior root. Fix this choice, now writing the updated
profile with the same letters. Use $x_0$ for the root with
the actual $\theta$. For the projection one step later the
profile at $x_0$ is
$$
 \theta_1 x_0(2A-f_1)+\theta_2(x_0+1)(2A'-f'_1).
$$
Its magnitude is $\gg1/q$, since the root identity reduces it
to $|\theta_1 x_0|\,|f_1 A'-f'_1 A|/A'$.

Take all $n$ satisfying the chosen residues at primes through
$W_0$ and at $q$, with $|n/K-x_0|\le c_0/q$ for a sufficiently
small fixed $c_0>0$. There are $\gg K^{0.995}$ such integers
for large $K$. Indeed the common modulus is
$q\prod_{\ell\le W_0}\ell=K^{0.001+o(1)}$. Both projections
vary with bounded slope, so on this set the second profile
magnitude exceeds twice the first by $\gg 1/q$. The mean
absolute error in approximating each actual normalized
projection by its profile here is
$$
 \ll_C K^{-1}+\sum_{\ell>W_0,\ \ell\ \mathrm{prime}}\ell^{-2}
      +K^{-0.995}\sum_{\ell\le (4+C)K,\ \ell\ \mathrm{prime}}\ell^{-1}
 =o(1/\ln K).
$$
For an unassigned prime this follows by counting divisibility
along the progression, as in Section 1.2. The bound for the
prime square tail is $O(1/(W_0\ln W_0))$ by the prime number
theorem. Therefore almost all these indices give the second
alternative, also a contradiction. This proves the lemma.

## 2. Sparse exact corrections

For $0\le i<h-1$ set
$$
 v_i=2t_i-t_{i+1}=(a_{B+i+1},a_{B+i+K+1}).
$$
There is a set $\mathcal M$ of at most $O_C(K^{0.95})$ indices
away from the first and last ten positions, with mutual distances
at least nine, such that subset sums of $v_i$ over $\mathcal M$
attain every integer vector within $K^{3/2}$ of their half sum.
We give the details of this thinning of the
[cube estimate](cube.md#1-a-subset-sum-result-for-arbitrary-shifts).

First take the two parity bands of that estimate inside
$[(1+c/4)K,(1+c/2)K]$ with shifts $0,K$.
Identify their indices $m=B+i+1$ with $i$. For the resulting
set $\mathcal N$, put
$$
 G=\sum_{i\in\mathcal N}v_iv_i^{\mathsf T},\quad
 E(\xi)=\sum_{i\in\mathcal N}\|\xi\cdot v_i\|_{\mathbb R/\mathbb Z}^2 .
$$
The properties needed are
$$
 G\ge K^{3-o(1)}I,\qquad
 E(\xi)\le K^{1/5}\Longrightarrow |\xi|\le K^{-7/5+o(1)}
 \quad(\xi\in[-1/2,1/2]^2).
 \tag{5}
$$
The first inequality is the real estimate of
[Section 3 of that proof](cube.md#3-removing-rational-frequencies).
For the higher energy cutoff in the second, use its coordinate
isolation (3), writing $\zeta$ for a coordinate of $\xi$ times
its integer factor $B_i\le(\ln K)^{O_c(1)}$. For
$K/(\ln K)^{O_c(1)}$ or more distinct positive integers
$u=O_c(K)$ we have $\|\zeta u\|\le\eta$ with
$\eta=K^{-2/5}(\ln K)^{C_2}$ and $C_2$ sufficiently large,
by the assumed energy bound. Two differ by some
$l\le(\ln K)^{O_c(1)}$, so $\zeta=b/l+\Delta$ with
$|l\Delta|\le 2\eta$. If $\Delta\ne0$, counting integers
with $\|l\Delta u\|\le l\eta$ gives
$$
 K/(\ln K)^{O_c(1)}\ll K l\eta+1+\eta/|\Delta|.
$$
This yields $|\Delta|\le K^{-7/5+o(1)}$. Thus both coordinates
are within that distance of rationals with common denominator
$(\ln K)^{O_c(1)}$. The same isolated-prime progressions in
Section 3 of the cube proof exclude a nonintegral coordinate,
since it would cost $K^{1-o(1)}$ energy and the error in each
scalar product is $K^{-2/5+o(1)}$. This proves (5).

Select each $i\in\mathcal N$ independently with probability
$\pi=K^{-1/20}$. Retain it only when no other selected index
is within distance eight. Write $G',E'$ for the retained versions.
Each index is retained with probability at least $\pi/2$.
Within each residue class modulo $17$ the retention indicators
are independent. For any fixed weights $0\le w_i\le1$ with
total $W$, the retained sum is $\gg\pi W$ except with probability
at most $\exp(-c_3\pi W)$ for an absolute $c_3>0$. Indeed use
the residue class carrying the most weight and apply Markov's
inequality to the exponential of minus the sum there, using
$1-e^{-w}\ge w/2$ for $0\le w\le1$.

Use the last bound for the energy weights and the normalized
Gram weights $(\xi\cdot v_i)^2/(C_3 K)^2$ for unit vectors
in the second case, taking $C_3$ sufficiently large. Nets of
mesh $K^{-6}$ suffice on the frequency square and unit circle.
The sums are Lipschitz with constants $O_C(K^2)$, and both
nets have polynomial size. Apply the probability bound at net
points where $W\ge K^{1/5}/2$. For the Gram weights every net
point qualifies by (5). Consequently there exists a realization
$\mathcal M$ of the required cardinality for which
$$
 G'\ge K^{2.95-o(1)}I,\qquad
 E'(\xi)\gg K^{3/20}\quad\text{whenever }E(\xi)>K^{1/5}.
$$
The cardinality condition follows simultaneously by Markov's
inequality and the expectation $O_C(K^{0.95})$.

For any integer target $z$ at the specified distance from the
half sum take independent Bernoulli variables of probabilities
$$
 \frac12+v_i^{\mathsf T}(G')^{-1}
       \left(z-\tfrac12\sum_{l\in\mathcal M}v_l\right).
$$
These differ from $1/2$ by $O(K^{-0.45+o(1)})$ and give mean
vector $z$. As in [the Fourier inversion proof](cube.md#4-exact-subset-sums),
the integrand for the probability of hitting $z$ is bounded by
$\exp(-c_4 E'(\xi))$ in modulus for some $c_4>0$. On
$E(\xi)\le K^{1/5}$ all scalar products are $O(K^{-2/5+o(1)})$
by (5). Their absolute cubes sum to $O(K^{-1/5+o(1)})$, so the
centered integrand has positive real part there by Taylor
expansion and has real part at least $1/2$ on the square of
radius $K^{-2}$ about zero. Elsewhere outside the small energy
region the exponentially small bound above is negligible.
This proves the required exact subset sums.

## 3. Rounding inside a fixed binary moment

Fix $U,p$ and a feasible $y^*$ for (1) with $|y_i^*|\le D$,
$D\ge1$ integral. Fix any integer vector $y^0$ with moment $U$,
for example $(U,0,\ldots,0)$. Write
$$
 y_i^*=y_i^0+2c_i^*-c_{i-1}^*,\qquad
 c_{-1}^*=c_{h-1}^*=0 .
$$
These real carries exist by forward recursion, since the last
boundary equation follows from the equal moments. Replace $c_i^*$
by any integers $c_i$ with $c_{-1}=c_{h-1}=0$. For
$u_i=c_i-c_i^*$ the new digits are
$$
 y_i=y_i^0+2c_i-c_{i-1},\qquad
 e_i=y_i-y_i^*=2u_i-u_{i-1}.
 \tag{6}
$$
Their moment is unchanged. When the previous carry is fixed,
the possible digits form one parity class of integers, and
$u_i=(u_{i-1}+e_i)/2$. The correction vector
$$
 \sum_{i<h}e_i t_i=\sum_{i<h-1}u_i v_i
 \tag{7}
$$
always belongs to $\mathbb Z^2$. Indeed $\sum y_i s_{B+i}-\tau$
is integral by the congruence preceding Section 1. The second
component in (7) is $2^K$ times the first minus $W(y)$.
We seek to make (7) zero while keeping $|y_i|\le D+1$.

### 3.1. Blocks and reserved choices

Partition the positions into blocks. At the end index $b$ of
each block lock $c_b$ to the nearest integer to $c_b^*$,
breaking ties in a fixed way. Thus each block has fixed incoming
and outgoing states and $|u|\le1/2$ there. For each
$i\in\mathcal M$ reserve the block $i,i+1,i+2$. Their separation
ensures disjointness. Divide the remaining consecutive stretches
into free blocks of length at most $\ell=\lceil K^{1/10}\rceil$,
using at most $O_C(K^{0.95})$ blocks overall by taking full
length $\ell$ wherever possible.

Each reserved block has two available paths with correction
vectors differing by exactly $v_i$. At $i$ choose two digits
in the required parity class, spaced by two, bracketing $y_i^*$
and of distance at most two from it. If $y_i^*$ belongs to that
class, take it and a neighbor toward the middle of $[-D-1,D+1]$,
using either direction at zero. These choices stay in the
allowed digit range by integrality and $D\ge1$. The two
displacements $u_i$ differ by one and have magnitude at most
$5/4$. Pick the same $u_{i+1}\in\mathbb Z-c_{i+1}^*$ for
both paths, nearest to half the midpoint of these two values
of $u_i$. Then $|e_{i+1}|\le3/2$ and $|u_{i+1}|\le7/8$
because the midpoint has magnitude at most $3/4$.
The locked endpoint gives $|e_{i+2}|\le1+7/8<2$.
Thus all digits are legal and (7) gives the stated difference.
For now use the midpoint between the two correction vectors.

### 3.2. A path for any direction on the free blocks

On each free block allow all paths with $|e_i|\le3$ and
$|y_i|\le D+1$ satisfying the locks. The correction vectors have
norm $O_C(K\ell)$. For a given unit vector $\theta$ consider
their projection onto $\theta$, namely $\sum e_i g_i$ on the
block. We claim that one can choose paths so that the **total**
projection, including the reserved midpoints, is positive.

Leave the last three digits of each free block for termination,
or the whole block if shorter. At every other position we can
take the nearest digit of the required parity on the favorable
side of $y_i^*$, meaning $e_i g_i\ge0$. Its distance is strictly
less than two, hence $|y_i|\le D+1$. There are two ways to
obtain a positive gain.

* At a position from the first alternative of Section 1 take
  the least integer of the required parity in the direction
  $\sigma=\operatorname{sgn}(g_i)$ with
  $\sigma y_i\ge\sigma y_i^*+1/\ln K$. Since
  $\sigma y_i<\sigma y_i^*+1/\ln K+2\le D+2$ and all digits
  are integers, this is legal. It gains at least $K/\ln^3 K$.
* At a pair from the second alternative take two possible digits
  at $i$ as in the reserved-block argument, with errors of size
  at most two. They induce opposite parities at $i+1$. With
  $\sigma=\operatorname{sgn}(g_{i+1})$, choose the first digit
  so that $\sigma y_{i+1}=\lceil\sigma y_{i+1}^*+1\rceil$
  is possible. The second digit is legal and gains at least
  $|g_{i+1}|$, for a net gain of at least $K/\ln^2 K$ on the pair.

Use whichever alternative the lemma supplies. Discard candidate
indices touching reserved blocks, termination regions or block
boundaries, losing only $O_C(K^{0.95})$ candidates. Choose
disjoint pairs if necessary, losing at most a constant factor.
All choices are made in increasing order, and the gains hold
for either incoming parity. During this procedure $|u_i|\le3$
by the recursion.

To terminate a block, use two successive digits of error
strictly less than two in magnitude with sign opposite the
incoming displacement, allowing zero. Such digits exist from
either parity as before. The new displacement has magnitude
at most $\max(1,|u_{i-1}|/2)$ and is strictly below one after
the two steps, since one step makes it at most $3/2$.
Now use the locked endpoint, whose error is strictly below two.
On a block of length at most three use nearest-integer carries
throughout. Termination and reserved blocks together cost
$O_C(K^{1.95})$ in projection. This is dominated by the gains
$\gg K^{1.99}/\ln^3 K$, proving the claim.

### 3.3. Matching the two exact coordinates

The sum of the convex hulls of the free-block correction vectors
and the fixed reserved midpoints contains zero. Otherwise
separation would give a unit direction in which every total
projection was negative. Choose a convex representation of zero
using as few positive weights as possible. There are at most two
more positive weights than free blocks, by linear dependence
among the columns consisting of the two correction coordinates
and the indicator of the corresponding block. Indeed a dependence
allows movement until some weight reaches zero, preserving the
two totals and each block sum of weights. Thus at most two blocks
are mixed. Round them to arbitrary paths in their mixtures,
at cost $O_C(K\ell)$ in norm.

Choosing the lower of the two paths at every reserved block,
where lower refers to $c_i$, now gives a total vector $z\in\mathbb Z^2$
by (7). The preceding construction means
$$
 \left|z+\tfrac12\sum_{i\in\mathcal M}v_i\right|
       \ll_C K\ell<K^{3/2}.
$$
By Section 2 a subset of the $v_i$ sums to $-z$. Switch exactly
those reserved blocks. The new digit vector satisfies (1), is
integral and has height at most $D+1$. This proves (2).

## 4. A two-dimensional rectangle for all height scales

Put
$$
 D_{K,h}=\min_{\lambda\in\mathbb R}
     \sum_{i<h}|s_{B+i+K}-\lambda s_{B+i}|,\quad
 \epsilon=2^{-K}D_{K,h},\quad N=2^h-1,\quad
 \alpha=2^{K+1}S .
$$
Define two plane minima
$$
 R=\min_{\substack{U,p\in\mathbb Z\\p\ {\rm odd}}}
      \max\left(\frac{|U|}{N},\frac{|2\alpha U-p|}{\epsilon}\right),
 \qquad
 \gamma=\min_{\substack{q\ge1\\q\ {\rm odd}}}
      \left(2N\|q\alpha\|_{\mathbb R/\mathbb Z}+\epsilon q\right).
$$
Uniformly under the hypotheses of (2),
$$
 D_{K,h}\asymp_{c,C}K^2,\qquad
 R_*=(1+O_{c,C}((\ln K)/K))R .
 \tag{8}
$$
Moreover, writing $\eta=(N\epsilon R^2)^{-1}$, one has
$$
 \boxed{\quad 1\le\gamma R\le1+\min(\eta,1/\eta).\quad}
 \tag{9}
$$
The factor two when $\eta=1$ is sharp for general plane
parameters, for example $N=\epsilon=1$, $\alpha=1/2$.
In particular
$$
 0\le R-1/\gamma\le (N\epsilon)^{-1/2}.
 \tag{10}
$$
Thus for any fixed $\delta>0$, uniformly from
$h\ge K-(2-\delta)\log_2 K$ within the given range of widths,
$$
 R_*=(1+O_{c,C}((\ln K)/K))\gamma^{-1}
          +O_{c,C}(K^{-\delta/2}).
 \tag{11}
$$
This gives the real threshold in (2) with a vanishing absolute
error at bounded heights and a vanishing relative error at
diverging heights. For example, if $H\to\infty$ in this
range then $H\sim1/\gamma$. If $\gamma\ge1+\delta$ there,
height at most two suffices eventually. If $\gamma\le1-\delta$
height one is impossible eventually.

### 4.1. Approximating the real program

We use the two disjoint intervals of indices
$I_1=[0,cK/4)$ and $I_2=[cK/2,3cK/4)$, retaining integers only.
The two column sums $\sum_{i\in I_l}t_i$ have determinant of
magnitude $\gg_{c,C} K^4$. To see this, for either interval
$I_l=K[a,b)$ one has
$$
 \sum_{i\in I_l}t_i=
 \frac{K^2}{2\zeta(2)}\int_a^b(1+x,2+x)\,dx
 +O_{c,C}(K\ln K).
$$
Indeed $\sum_{n\le x}\varphi(n)=x^2/(2\zeta(2))+O(x\ln(2x))$
by expanding $\varphi(n)=n\sum_{d\mid n}\mu(d)/d$ and summing
multiples. Replacing an interval of $a_n$ by the corresponding
interval of $s_n$ costs $O_C(K)$ by translating the sum $j$
steps at cost $O_C(j(K+j))$ with weights $2^{-j}$.
The limiting column ratios are distinct. Consequently for
any two-vector $z$ one can attain $\sum y_i t_i=z$ using
constants on these two intervals of sizes $O_{c,C}(|z|/K^2)$.

In particular a box of height one attains $(0,c_5 K^2)$
for some $c_5>0$. This gives $D_{K,h}\gg K^2$ and the reverse
bound is immediate at $\lambda=0$. A minimizing $\lambda$
is bounded since $\sum s_{B+i}\gg K^2$. There is a real vector
$u$ with $\|u\|_\infty\le1$ attaining $(0,D_{K,h})$. Indeed
take the signs of $s_{B+i+K}-\lambda s_{B+i}$, choosing values
in $[-1,1]$ on the zero terms so that $\sum u_i s_{B+i}=0$,
as permitted by the one-sided derivatives at a minimum.

For a given $(U,p)$ let $R_0$ be the maximum in the definition
of $R$. Equation (1) requires
$$
 |U|\le N\|y\|_\infty,\qquad
 |2^K-\lambda|\,|\tau|\le D_{K,h}\|y\|_\infty .
$$
This gives the lower estimate in (8). Conversely use
$y=(2^K\tau/D_{K,h})u$, of norm at most $R_0$, and overwrite
the last $m=\lceil\log_2 K\rceil$ digits by a common real
constant so as to enforce $U(y)=U$. That constant has magnitude
at most
$$
 R_0\frac{N+2^{h-m}}{2^h-2^{h-m}}
 \le (1+O(1/K))R_0.
$$
The two tail coordinates miss their target by
$O_C(R_0 K m+|\tau|)=O_C(R_0 K m)$. Correct this using constants
on the two early intervals as above, compensating each interval's
binary moment by a constant on the last $m$ digits. For a unit
change on either interval the compensating constant is
$O_c(2^{-cK/4})$, so the determinant bound still holds.
This correction costs $O_{c,C}(R_0 m/K)$ in norm and preserves
the moment. We have proved (8), even before minimizing over
the two integer parameters.

### 4.2. Parity duality in the plane

Consider the lattice
$$
 \Lambda=\{(U/N,(2\alpha U-p)/\epsilon): U,p\in\mathbb Z\}
$$
marked by the parity of $p$. Its determinant is $1/(N\epsilon)$.
The minimum $\gamma$ is exactly the least $\ell^1$ norm of a
real linear functional that is integer-valued on the lattice
and gives the marked parity at every point. Such functionals
have values $qp-2nU$ for $q$ odd and $n\in\mathbb Z$, hence
coefficient vectors $(2N(q\alpha-n),-\epsilon q)$. Pairing
with a shortest odd point proves $\gamma R\ge1$.

Divide the lattice by $R$, so the functional minimum becomes
$\gamma R$ and the determinant becomes $\eta$. A shortest
odd point is primitive, since any proper divisor on the
lattice would have to be odd and yield a shorter odd point.
By permuting and reflecting coordinates write it as $x=(1,t)$,
$0\le t\le1$. Complete $x$ to a basis with an even point $y$,
adding $x$ to the second basis vector if necessary. Adding
even multiples of $x$ and possibly negating $y$, we can write
$$
 y=(u,tu+z),\qquad 0\le u\le1,\qquad |z|=\eta .
$$
If $u=0$, the first coordinate is a functional as required.
Otherwise $x-y$ is odd, so $|t(1-u)-z|\ge1$ by minimality.

If $z<0$, we have $\eta\ge1-t(1-u)\ge\max(1-t,u)$.
The functional taking values $1,0$ at $x,y$ has norm
$1+(1-t)u/\eta\le1+\min(\eta,1/\eta)$.
If $z>0$, we have $\eta\ge1+t(1-u)\ge1$. Use whichever of
the functionals with values $1,0$ or $1,2$ at $x,y$ has
smaller norm. The result is
$$
 1+\eta^{-1}\min((1+t)u,(1-t)(2-u))\le1+\eta^{-1},
$$
since the two expressions in the minimum intersect at $u=1-t$
and take the value $1-t^2$ there. This proves (9).
In particular $R-1/\gamma\le R\min(1,\eta)$, giving (10)
and then (11).

### 4.3. The rational case

If $S$ is rational and $q_0$ is the odd part of its reduced
denominator, then for large $K$ the denominator of $\alpha$
in lowest terms is $q_0$. Hence $|2\alpha U-p|\ge1/q_0$
for odd $p$, and equality is possible with $|U|\le q_0$
by solving a congruence since $q_0$ is odd. Consequently,
uniformly throughout $cK\le h\le CK$, rationality forces
$$
 H=(1+O_{c,C}((\ln K)/K))
       \frac{2^K}{q_0 D_{K,h}} .
$$
The leading factor here uses the two actual totient tail
profiles and the denominator of $S$. None of these bounds
rules out this alternative for the given series.

## 5. The sharp universal constant on the exponential scale

Combining (2), (8) and (10) gives the uniform formula
$$
 \frac{K^2 H}{2^K}
 =\frac{1}{
 \displaystyle\min_{\substack{q\ge1\\q\ {\rm odd}}}
 \left(q\frac{D_{K,h}}{K^2}
       +\frac{2^{K+1}N}{K^2}\|q\alpha\|_{\mathbb R/\mathbb Z}\right)}
 +O_{c,C}\left(\frac{\ln K}{K}\right).
 \tag{12}
$$
Indeed $R\le1/\epsilon$ by taking $U=0$, and the additive
error in (10) on this scale is $O_{c,C}(K2^{-(K+h)/2})$.
In particular a positive lower bound on the left along any
sequence requires odd multipliers of bounded size with
$\|q\alpha\|\ll K^2 2^{-(K+h)}$ there.

There is an explicit sharp lower bound on the scale factor.
If $h/K\to w>0$, let
$$
 x_*=\sqrt{\frac{1+(1+w)^2}{2}},\qquad
 d_*(w)=\frac{2x_*-2-w}{2\zeta(2)}>0.
$$
Then
$$
 \liminf_{K\to\infty}D_{K,h}/K^2=d_*(w)
 \tag{13}
$$
when all depths are used. Along a subsequence the normalized
scale tends to $d_*(w)$ exactly when every fixed prime divides
every sufficiently late depth on the subsequence. Consequently
$\limsup K^2 H/2^K\le 1/d_*(w)$ unconditionally. If $S$ is
rational, Section 4.3 gives the exact upper limit
$1/(q_0d_*(w))$.

To prove (13), take any subsequence on which each $K\bmod q$
stabilizes, with values $\kappa_q$ as in Section 1. Take independent
uniform residues $r_q$ and form $A,A'$ by the same profiles,
now over all primes. The products converge by monotonicity,
and the sums converge by domination. Then
$$
 \lim D_{K,h}/K^2
 =\frac12\min_{\lambda\in\mathbb R}
 \int_1^{1+w}\mathbb E\left|(x+1)A'-\lambda x A\right|\,dx .
 \tag{14}
$$
Indeed at any fixed prime cutoff the profiles are periodic in
$n=B+i$ by the Chinese remainder theorem. Each residue class
has the same limiting Riemann integral in $n/K$, after averaging
over classes. The mean error estimate of Section 1.2 permits
sending the cutoff to infinity. This holds uniformly on bounded
$\lambda$ intervals, by uniform Lipschitz bounds and finite nets.
The minima may be restricted to such an interval by the bounds
on the sums of tails in Section 4 and the corresponding positive
means in the limiting model.

In fact $\mathbb E A=\mathbb E A'=1/\zeta(2)$ by the prime
product formula. Thus (14) is bounded below by
$$
 \frac1{2\zeta(2)}\min_\lambda
 \int_1^{1+w}|1+(1-\lambda)x|\,dx=d_*(w)
$$
by convexity. The unique minimizer is $1+1/x_*$ since $x_*$
divides the integral of $x$ over $[1,1+w]$ in half. Direct
integration gives the displayed value. Equality holds if all
$\kappa_q=0$, for then $A=A'$.

Conversely, if some $\kappa_q\ne0$, the conditional means of
$A$ and $A'$ given $r_q$ differ. For $A$ the mean at $r_q=r$
is
$$
 \prod_{\ell\ne q}(1-\ell^{-2})
 \left(1-\frac1q\sum_{\substack{j\ge1\\j\equiv-r\bmod q}}2^{-j}\right),
$$
where $\ell$ runs over primes. The formula for $A'$ translates
$r$ by $\kappa_q$. The geometric sums at distinct residues are
different. Thus $\mathbb E|A'-A|>0$, giving a strict inequality
in the convexity bound at $\lambda=1+1/x_*$ and $x=x_*$.
It is strict on a neighborhood by continuity, so (14) is
strictly larger than $d_*(w)$ by uniqueness of the minimizing
$\lambda$ in the lower bound. Every sequence admits a subsequence
of stabilized residues. For the converse implication about a
nondividing prime first restrict to depths with a fixed nonzero
residue. Finally factorial depths realize the all-zero residues.
This proves (13) and the asserted characterization.

## 6. The height at unbounded depths for an irrational value

There is an unconditional finite description using the shortest
vector **without** a parity restriction. Define
$$
 A=(N\epsilon)^{-1/2}\asymp_{c,C}\frac{2^{(K-h)/2}}K,\qquad
 Q=\sqrt{N/\epsilon}\asymp_{c,C}\frac{2^{(K+h)/2}}K,
$$
$$
 \sigma=\min_{\substack{q,p\in\mathbb Z\\q\ge1}}
       \max\{q/Q,\ Q|q\alpha-p|\}.
$$
Take any minimizing pair $(q,p)$ with $q$ positive integral.
It is primitive, and $\sigma\le2$ by pigeonhole with
$\lfloor Q\rfloor$ for large $K$. The height obeys the
pointwise estimates
$$
 \boxed{
 H\asymp_{c,C}
 \begin{cases}
    1+A\sigma,&q\ \mathrm{even},\\
    1+A/\sigma,&q\ \mathrm{odd}.
 \end{cases}}
 \tag{15}
$$
In particular the two extremes can both be recognized from
one shortest vector.

Indeed the definitions and (9) imply
$$
 A\sigma/2\le R\le2A/\sigma.
 \tag{16}
$$
For the lower bound use $q'=2|U|$ in $\sigma$ when $U\ne0$,
changing the sign of the numerator if necessary. If $U=0$
the cost is at least $1/\epsilon=AQ$. For the upper bound use
$$
 \gamma A=\min_{q'\ge1\ {\rm odd}}
  \left(2Q\|q'\alpha\|_{\mathbb R/\mathbb Z}+q'/Q\right)\ge\sigma .
$$
For even $q$, taking $U=q/2$ and the odd $p$ gives $R\le A\sigma$.
For odd $q$, $\gamma A\le3\sigma$ implies $R\ge A/(3\sigma)$.
Use (2), (8) and $H\ge1$ to conclude (15).

When $\sigma\le1/3$ the even case in fact has
$R=A\max(q/(2Q),Q|q\alpha-p|)$. Any competing pair of no
larger cost has denominator $q'=2U$ with $|q'|\le2\sigma Q$
and residual at most $\sigma/Q$, so its determinant with
$(q,p)$ has absolute value at most $3\sigma^2<1$. It is thus
an integral multiple of the primitive pair. In the odd case
$\gamma A=q/Q+2Q|q\alpha-p|$ by the same argument with
bounds $3\sigma Q$ and $3\sigma/(2Q)$ for a competitor.
Here $R=(1+O(\sigma^2))/\gamma$ by (9) since
$\eta=(A/R)^2\le9\sigma^2$.

**The same depths for both bounds.** Fix any increasing
unbounded sequence of depths with bounded gaps. At each depth
choose a width $cK\le h(K)\le CK$ with bounded jumps between
successive chosen depths, for example $h(K)=\lfloor rK\rfloor$
for fixed $r>0$, choosing $c<r<C$. Then $S$ is irrational
if and only if at unbounded depths of this sequence,
$$
 \boxed{\displaystyle
 H\asymp 1+\frac{2^{(K-h(K))/2}}K .}
 \tag{17}
$$
The comparison constants may depend on $c,C$ and the gap and
jump bounds. For the proof suppose $\sigma<\delta$ eventually
for a sufficiently small fixed $\delta>0$. For successive
depths $K'=K+l$ the corresponding $Q'/Q$ and $Q/Q'$ are
bounded by the hypotheses and (8). The shortest pairs obey
$$
 |2^l p q'-p'q|
 \le\delta^2(2^l Q'/Q+Q/Q')<1 .
$$
Thus $p/(2^{K+1}q)$ is eventually constant, with limit $S$.
If $S$ is irrational, $\sigma\ge\delta$ at unbounded depths.
Now (16) gives both sides of (17) there. Conversely the
rational asymptotic of Section 4.3 excludes (17).

**Algebraic irrationals.** If $S$ is algebraic irrational,
uniformly for all the linear widths,
$$
 \frac{\log_2 H}{K}=\frac{(1-h/K)_+}{2}+o(1).
 \tag{18}
$$
In fact $\sigma\ge 2^{-o(K)}$. Otherwise $\sigma<2^{-\delta K}$
for some fixed $\delta>0$ along a sequence. Put $m=2^{K+1}q$.
For the corresponding numerator $p$,
$$
 |m|_2\,|S-p/m|
 \le\frac{2^{-K-1}\sigma}{Qm}
 \le\frac{\sigma^2}{m^2}.
$$
Here $|m|_2=2^{-v_2(m)}$ and $q/Q\le\sigma$.
Since $\log_2 m=O_C(K)$ this is at most $m^{-2-\delta'}$
for a fixed $\delta'>0$. Reduction by a common divisor $g$
increases the left side by at most $g$ and the right by
$g^{2+\delta'}$. The reduced fractions converge to $S$, so
infinitely many are distinct. This contradicts
[Ridout's theorem, Adamczewski and Bell, Theorem 4.7](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=14)
with prime set $\{2\}$, since the additional numerator factor
is at most one. Equation (18) now follows from (16), (8) and (2).

For example, at $h=K-2\log_2 K+O(1)$ with bounded jumps, (17)
gives bounded height along an unbounded subsequence assuming
irrationality. The exact ternary question at these widths is
more delicate, as discussed in [the moment hull test](ternary-hull.md).
