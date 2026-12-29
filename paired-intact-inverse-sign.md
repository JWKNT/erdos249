# One inverse sign for a whole chain of starts

For any mixture of the two actual cosines with a lower
bound above **$.20816$** on almost all starts, the complete
directions have zero correlation with the continuous part
of the omitted units in limiting local blocks. This covers
the threshold $p/4$, where $p=\rho=\exp(-1/(8\ln 2))$.
The conclusion does not assume countable support of the
complete directions. The row set, both references, odd
pairing and frequency one are unchanged.

This strengthens the simultaneous signed estimate of
[Fourier Union §8](paired-intact-fourier-union.md#8-stronger-simultaneous-coefficient-using-the-inverse-sign)
to $.82649$ times its Fourier loss. There is no proof
here that this loss is positive.

## 1. Local laws and the assertion

Use [Fourier Union §§1–3](paired-intact-fourier-union.md)
only through its (5), with the notation
$$
 \begin{gathered}
   e(u)=\exp(2\pi\mathrm i u),\qquad
   z(t)=e(D_\infty(t)),\qquad f(t)=e(D_L(t)),\qquad
   W(t)=f(t)\overline{z(t)},\\
   C_i(t)=\Re\mathbb E_{N\le r<2N}
         e(D_L(t+2rh)-D_m(t+ih))\qquad (i=0,1).
 \end{gathered}
$$
Suppose for some $s\in[1/2,1]$ and either $i$ that
$$
          s C_i(t)+(1-s) C_{1-i}(t)\ge a>.20816
$$
except on a set of vanishing normalized taper mass.
The argument also works for convergent mixtures by
retaining fixed slack.

Take $J$ fixed sufficiently large that $a-2/J>.20816$.
Use the limiting empirical law over $0\le k<\lfloor N/J\rfloor$
of the units $z,W$ at all $t+2kh+lh$, $l\in\mathbb Z$,
as in Fourier Union. Include one ordinary predecessor
in the limit by the same diagonal compactness. Orient
the chain from the dominant reference to the weaker,
by $h$ or $-h$ according to $i$, relabeling sites accordingly.
The law of the empirical law is stationary under squaring
by ordinary translation of the taper. We claim that in almost
every such block, at either parity, the inner expectation
satisfies
$$
            E[1_{W_l\ne1}z_l W_l]=0 .
$$
Here $z_l,W_l$ denote the limiting site units.

In a local block, the pair of complete directions $(x,y)$ on any
directed edge has, almost surely, the following property throughout
its support. The remote empirical law $\lambda$ of the actual
prefix units on this parity satisfies
$$
 \int \Re\big(\bar v^{2^j}(s x^{2^j}+(1-s)y^{2^j})\big)
                  \,d\lambda(v)\ge .20816\qquad (j\ge0).          \tag{1}
$$
This uses the sliding cost $2/J$, the exact squaring of complete
directions, and squaring of the remote units in mean. The same
$\lambda$ works on the entire edge support. The two parity laws
may differ. All sites of one parity have identical joint marginals
of the complete and omitted units $z_i,W_i$ within the block by
reindexing. The $W_i$ on that parity are mutually independent there
with law $p\delta_1+(1-p)\,d\theta$ for unit Haar $d\theta$.

## 2. A four-time certificate

Angles are in turns. Put $s_0=301/512$. The
[verifier](experiments/paired_inverse_sign.py) and
[83 rectangles](experiments/paired_inverse_sign.csv) give these exclusions
for (1), using only $0\le j<4$. Two edges in an exclusion mean
both use the same $\lambda$.

* If $s\le s_0$, a single edge cannot have turn distance
  $\ge466/1024$.
* Ordered pairs $(1,e(d)),(-1,e(d))$, $0\le d\le1/4$, are
  impossible for $s\ge s_0$, and for $s\le s_0$ are impossible
  if $d\ge184/1024$.
* If $s\le s_0$, ordered pairs
  $(1,-e(d')),(\pm i,\pm e(d'))$ with either sign independently
  are impossible for $0\le d'\le92/1024$.

Here is the check. For a mode with offsets $(r_i,b_i)$, use
the pairs $(e(r_i),e(b_i+d))$. In units of $1/1024$ the modes
are
$$
 (0,0),\qquad [(0,0),(512,0)],\qquad
 [(0,512),(r,b)]\quad (r=256,768;\ b=0,512).
$$
At $v=e(u)$ the integrand is
$s\cos(2\pi 2^j(u-r_i))+(1-s)\cos(2\pi 2^j(u-d-b_i))$.
The table gives each mode number starting at zero, endpoints
of $s$ in units of $1/512$, endpoints of $d$ in units of
$1/1024$, then nonnegative weights $h_{ij}$ summing to one
in units of $10^{-5}$. The order within a mode is edge first,
then $0\le j<4$. The checker bounds the weighted
sum on the rectangle by checking both endpoints of $s$ and
the full mesh $1/1024$ in $u,d$. The interpolation error by
separate second derivatives is bounded by
$$
     \frac{5(2-s)}{1024^2}\sum_{i,j}4^j h_{ij}.
$$
All cosine upper estimates use rational Taylor bounds through
degree 24 with a lower bound for $\pi$ after folding to $[0,\pi]$. The
resulting bound is below $.208156$, proving the exclusions by
integration. The checker also verifies the covers.

## 3. Uniqueness of the inverse dominant sign

For $s\le s_0$, in the support of the local edge laws the
turn distance $D$ cannot belong to $(0,92/1024)$. Indeed
the first exclusion says $D<466/1024$ always. A distance in
$(0,92/1024)$ must therefore have had exactly half that value
one ordinary step earlier. Stationarity of the outer law gives
$\Pr(0<D<92/1024)\le\Pr(0<D<46/1024)$ and then the same at
all smaller thresholds. Thus the open interval has probability
zero, which also excludes it from the conditional supports
almost surely.

We claim no edge support contains both $(x,y)$ and $(-x,y)$.
Rotate the dominant direction of the closer edge to one and
reflect if necessary, so the two pairs are
$(1,e(d)),(-1,e(d))$ with $0\le d\le1/4$. By the second
exclusion $s<s_0$ and $d<184/1024$. Also $d>0$ by the first
exclusion on the second pair.

In the preceding ordinary step both pairs must have preimages
in the same preceding support. Indeed the support of a continuous
pushforward of a probability on a compact space is the image of
its support. Normalize the two preimages by the same rotation
and possible reflection, with the closer edge's dominant
preimage one. Its weaker endpoint is $-e(d/2)$ since the
alternative would have distance $d/2\in(0,92/1024)$. The other
preimage is $(\pm i,\pm e(d/2))$, impossible by the last
exclusion.

Moreover there is a uniform $\delta>0$ such that two edges
in the same support with respective squared endpoints within
$\delta$ in turn distance and weaker endpoints within
$\delta$ have dominant endpoints within $\delta$ too.
Otherwise take counterexamples as $\delta\to0$. The squared
closeness means the dominant endpoints differ by either at
most $\delta/2$ or at least $1/2-\delta/2$. The latter case
would yield an excluded opposite pair by compactness,
retaining the two predecessor pairs and their four-time
remote laws along a subsequence. For $s\le s_0$ the closed
condition of avoiding $(0,92/1024)$ persists in the limit.
For $s\ge s_0$ the second exclusion suffices. Henceforth
take $\delta<1/10$.

## 4. Vanishing with no countability assumption

Fix a limiting local law and a chain of $2M$ consecutive sites.
For any $K$, its trajectories of complete directions through
$K$ squarings are covered by at most
$$
                      C_\delta^{2M}2^K                         \tag{2}
$$
templates, with approximation error in turns at time $j$
at most $\delta 2^{j-K}$ for $0\le j\le K$. Indeed first
partition the terminal directions into arcs of length
$\delta$ in every coordinate. Going back one step, split each
class according to which of the two lifts of the last site's
arc applies. The previous paragraph propagates closeness
back through all sites of the chain, starting from the last.
As each distance is now small, it must be exactly half the
distance at the next time. This argument repeats, since all
sites of a given class at a fixed time lie in individual arcs
of length at most $\delta$. Take a template from each
nonempty class.

Write $E$ for expectation within the local law, and take $I$
to be the $M$ sites of either one parity. For $i\in I$ put
$$
 D_j=E[1_{W_i\ne1}(z_iW_i)^{2^j}].
$$
This is independent of the choice of $i$. Choose fixed unit
$a_j$ with $a_jD_j=|D_j|$. For a deterministic template
$z^*$ the variable
$$
 \sum_{j=0}^{K-1}\sum_{i\in I}
    1_{W_i\ne1}\Re\big(a_j(z_i^* W_i)^{2^j}\big)
$$
has exponential moment at real $b$ at most
$\exp(b^2 KM/2)$. Indeed condition on which sites are Haar,
then successively integrate the independent two inverse
signs at the active sites given their squares. Each real
term is bounded by one and changes sign, so its conditional
moment costs at most $\cosh b\le\exp(b^2/2)$. This starts
with $j=0$ and leaves independent Haar squares for the
remaining terms.

The expectation of the maximum over (2) is at most
$\sqrt{2 KM(2M\ln C_\delta+K\ln2)}$ by the exponential
moment bound. Replacing the actual trajectory by a template
costs $O(M)$ in the sum by the geometric errors. Thus
$$
       \frac1K\sum_{j<K}|D_j|
             \ll K^{-1}+\sqrt{\frac{\ln C_\delta}K+\frac1M}.
$$
Averaging over the outer law, all $|D_j|$ have identical
expectation by stationarity, since squaring does not create
any additional mass at one. Let $K,M\to\infty$. Hence
$D_0=0$ almost surely on either parity. Translation gives
the same assertion for the remote blocks, so the remote
means at all times divided by $p$ are moments of one
probability as in Fourier Union §3.

## 5. A version without stationarity in ordinary time

Here we take the slightly higher threshold $a_1>p/4$ and
require that every remote mean is supplied by blocks which
satisfy the same tests. The conclusion holds at **all late
times**, even along sparse sequences of advances.

Consider any collection of probability laws on chains of
$(z_l,W_l)$, invariant under translation by two sites, with
the same independent $W_l$ marginal on each parity as in §1.
Require (1) with $.20816$ replaced by $a_1$ at every edge
in each law. At a fixed parity the remote probability
$\lambda$ is common to all edges of that parity within that
law. Assume each $\lambda$ is a mixture of at most $J$
marginals of $z_l W_l$ from laws in the collection, with
arbitrary parities. No assumption is made about the
distribution of the chain law under squaring.

For any $\epsilon>0$ there is a finite bound depending
only on $a_1,J,\epsilon$ on the number of times $j\ge0$
for which
$$
       |D_j|=\left|E[1_{W_l\ne1}(z_l W_l)^{2^j}]\right|
                                                    >\epsilon   \tag{3}
$$
at either prescribed parity in any one of these laws.
In particular $D_j\to0$ for each law.

### Times with positive dominant projection

We can assume $\epsilon<a_1-p/4$. Let $R(K)$ be the largest
count in (3) over $0\le j<K$, taking the maximum over
laws and parities. In a given law mark time zero and all
times $0\le j<K$ at which (3) holds at $j$ or $j+1$ in
any of the supplying marginals of the two remote laws.
The number of marked times is at most
$$
                   L=1+4J(R(K)+1).
$$
At every unmarked time $j$ the two successive remote
moments in (1) at either parity agree to within $\epsilon$
with $p$ times the two corresponding moments of a single
probability. Indeed condition each supplying marginal on
its atom $W_l=1$ and take their mixture. Thus each edge
at this time passes the first two tests with that probability
at the common threshold $(a_1-\epsilon)/p>1/4$.

These two tests force the individual dominant direction
to have positive projection onto the first moment, with
a uniform positive margin. To recall the argument of
[Charge §2](paired-intact-charge.md), rotate the dominant
direction to one. If the rotated first moment has nonpositive
real part, the calculation under “Two times” there at
threshold $1/4$ gives
$$
            P_1\le (1-\tfrac12\sqrt{s/(1-s)})_+^2
                           -\frac{2s-1}{8(1-s)}\le1/4 .
$$
The calculation before substituting numerical parameters
uses only $s\ge1/2$, and $s=1$ is immediate. This contradiction
and compactness prove the margin. Hence on an unmarked
inverse step, all dominant signs are determined up to
the closeness rule in §3 by their own squares, as all
directions at one parity lie in a common arc of length
strictly less than $1/2$ by a uniform amount.

### Extra information at marked times

For $s\ge s_0$ the rule of §3 already applies at every
time by the second exclusion of §2. For $s<s_0$ the
single-edge bound $D<466/1024$ of §2 still applies to
all turn distances at every time. Along the trajectory
of an edge its indicator of $D<92/1024$ is nonincreasing.
Indeed entry at a positive time would require the preceding
distance to be half as large.

At each marked time $j\ge1$ record on every edge whether
its distance at $j-1$ was below $92/1024$. Subject to equal
records, the inverse rule of §3 applies at time $j$ even
without stationarity. To see this, take opposite dominant
directions with the same weaker endpoint, rotating and
reflecting as in §3. The nearer angle $d$ is positive and
less than $184/1024$. Its preceding distance must equal
$d/2<92/1024$, since the alternative is excluded by the last
test of §2. But the farther angle $1/2-d$ must have had
preceding distance at least $(1/2-d)/2>92/1024$. The
records differ. These strict inequalities persist in the
compactness argument of §3, giving one uniform closeness
parameter for all marked times. Use the smaller parameter
from this argument and the unmarked times, denoted by
$\delta$ again.

The records at the marked times have at most $L+1$ possible
strings per edge by monotonicity. Time zero can be paid for
by allowing both lifts on each site. Thus (2) is replaced by
$$
              (2 C_\delta(L+1))^{2M}2^K .                      \tag{4}
$$

### Bounding the exceptional count

Apply the exponential moment proof of §4 to a law and parity
attaining $R(K)$, summing only over the $R(K)$ indicated
times. The same proof works with arbitrary omitted times
by setting their coefficients to zero. Using (4) gives
$$
 \epsilon M R(K)
 \le O(M)+\sqrt{2M R(K)
              (2M\ln(2C_\delta(L+1))+K\ln2)} .
$$
Divide by $M$ and let $M$ tend to infinity at fixed $K$.
Since $L=1+4J(R(K)+1)$, the right side after division is
$O(1+\sqrt{R(K)\ln(R(K)+2)})$, with constants independent
of $K$. Therefore $R(K)$ is bounded. This proves the asserted
finite bound on the count in (3).

## 6. Producing the collection from full rows

The hypotheses of §5 also arise from the local neighborhoods
of [Charge §4](paired-intact-charge.md#4-from-the-full-rows-to-late-remote-moments)
with a recursive form of goodness. Here is the precise
reduction. Fix $a>p/4$ and then $J$ with $a_1=a-2/J>p/4$.
For each integer $K$ let depth zero at a center $t$ require
that at all physical starts
$$
              t+lh+j,\qquad |l|\le K,\quad 0\le j\le K,
$$
the mixture of §1 is at least $a$ and the tests are in
range. Depth $d+1$ requires depth zero there and depth $d$
at all but a fraction $1/K$ of the $N$ remote centers
$t+2rh$. Take sequences with $K,X\to\infty$ and depth
$K$ at the initial center. Convergent mixtures are allowed.

Split the row interval of the center into $J$ successive
blocks of length $\lfloor N/J\rfloor$, dropping the
leftover rows. Keep on each block the empirical law of
the complete and omitted units at its remote centers
and their translates by any fixed multiples of $h$.
Inside each block choose one center passing the recursive
test to depth $K-1$, possible for large $K$. Repeat using
its row interval. This gives a tree in which each fixed
finite part is available eventually. Take a joint
subsequential limit over all fixed depths and all fixed
translates by compactness. At a block of any fixed depth,
all but a vanishing fraction of sites pass the required
translated tests. The limit is invariant by two-site shifts
by reindexing, and the independent omission law at either
parity holds on every block by
[Weighted §2](paired-intact-weighted.md).

Use the selected center inside a block to supply the
two remote means for all its sites. Sliding the row by
at most $N/J+O(1)$ costs at most $2/J+o(1)$ for each
fixed translate of either parity. In detail one uses the
selected center plus $0$ or $h$ according to the parity of
the physical start, then orients the edge as in §1. The
remote probability on that parity is the average of the
$J$ corresponding site marginals of $z_l W_l$ in the
child blocks. Ordinary advance in these means acts by
squaring up to vanishing error by the entering-slot bound
of Fourier Union §2. Thus (1) holds throughout the edge
support at every fixed advance with threshold $a_1$.
This is exactly the collection required in §5.

In particular the limiting remote means at the initial
center, also with either fixed parity translate, satisfy
$$
          b_j=p\int u^{2^j}\,d\nu(u)+o_{j\to\infty}(1)
$$
for a probability $\nu$ obtained by conditioning the
first generation of blocks on $W_l=1$ and averaging.
For each fixed $K$ the extra depth condition costs only
a fixed factor in the exceptional mass bound of Charge §5.
Indeed failure at depth $d+1$ costs the depth-zero failures
plus $K$ times the row average of translated failures
at depth $d$. Each translate is $O(Nh)$ and therefore
changes the taper by at most a fixed factor, with the same
boundary cost up to constants. Iterate at fixed depth.
This last reduction does not itself improve the
two-chain angular threshold used in Charge §3.
