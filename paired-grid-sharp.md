# The sharp two-coordinate bound for simultaneous doubling

Put
$$
  p=\exp\!\left(-\frac1{8\ln 2}\right),\qquad
  J_*=\frac{1+p^2}{2},\qquad
             .848603208<J_*<.848603209 .
$$
The exact maximum in the two-coordinate model, averaged over a
long interval of powers of two, is **$J_*$**. It is attained when
one of the two phases is constant. Every maximizing invariant
distribution of laws is supported on these two families. We give
a quantitative bound on the distance from them for any finite
weighted average.

This yields the threshold $J_*+\varepsilon$ in all three cases of
the [joint grid estimate](paired-grid-joint.md#1-statements) and in
the two-node case of the [path estimate](paired-grid-paths.md#1-statements).
For each strict gap this leaves only $O_\varepsilon(m/\ln m)$
exceptional triples of auxiliary prime, row and reference. Section 6
also treats weighted packets and the simultaneous dyadic depths.
These arithmetic conclusions are upper bounds. The model permits
the ratio of the two phases to have arbitrary dependence on each
phase separately. The rationality prediction $p$ is still allowed.

## 1. Weighted theorem

Write $d\theta$ for Haar probability on the unit circle. Let
$0<\rho\le p$, let $a\ge2$ be **real**, and set
$$
 q=\rho^{2/a},\qquad P=a q^{a-1}(1-q),\qquad J(\rho)=\frac{1+\rho^2}2 .
$$
Let $x,y$ be arbitrary random unit complex numbers with
$y/x\sim q\delta_1+(1-q)d\theta$. Write $x_j=x^{2^j}$,
$y_j=y^{2^j}$ and
$$
 R_j=\frac{|\mathbb E x_j|^a+|\mathbb E y_j|^a}{2}.
$$
For any finitely supported probability weights $w_j$ on $j\ge0$,
extended by zero on the rest of $\mathbb Z$, put
$V_w=\sum_{j\in\mathbb Z}|w_j-w_{j-1}|$. Then
$$
          \boxed{\displaystyle
             \sum_j w_j R_j\le J(\rho)+\frac{3P}{2}V_w .}       \tag{1}
$$
For equal weights on $T$ consecutive times the error is $3P/T$.
At $x=1$, $y$ of the specified ratio law, $R_j=J(\rho)$ at every
time. Thus for any sequence of weights with $V_w\to0$ the supremum
tends to $J(\rho)$, even if the law varies with the weights.

We use the [integer certificate](experiments/paired_grid_sharp.py)
in Section 4. All terminating decimals in the proof denote exact
rationals. Two constants used throughout are
$$
                  \lambda=\frac{247}{2500},\qquad
                  \kappa=\frac1{500000}.
$$

### Reduction to a uniform ratio

First suppose $x=y=1$ on the atom. At a fixed time, on the uniform
component write $U=x_j$, $V=y_j=UZ$ and
$$
 A=\mathbb E U,\quad C=\mathbb E V,\quad
 \gamma=\Re(A+C)-1,\quad d=1-|A|^2-|C|^2.
$$
Here $U,V,Z$ and their expectations refer to the uniform component.
Since $Z$ is Haar, $1,\overline Z$ are orthonormal and
$$
                 d=\mathbb E|U-A-C\overline Z|^2\ge0.           \tag{2}
$$
For any $|v|\le1$,
$$
 |q+(1-q)v|^a\le q^a+P\Re v+(1-q^a-P)|v|^2 .
$$
Indeed the second derivative of $|q+tv|^a$ on $[0,1-q]$ is at most
$a(a-1)(q+t)^{a-2}|v|^2$. Integrate the Taylor remainder, using the
exact remainder at $v=1$. Applying this to $A,C$ gives
$$
           2(R_j-J(\rho))\le P\gamma-(1-\rho^2-P)d
                              \le P(\gamma-\lambda d).          \tag{3}
$$
In fact $P=\rho^2 a(\exp((-2\ln\rho)/a)-1)$ decreases as $a$
increases by convexity of the exponential. Thus
$$
       \frac{1-\rho^2-P}{P}\ge\frac{1-\rho}{2\rho}
            \ge\frac{1-p}{2p}>\lambda ,
$$
using the verified $p<1250/1497$.

For a general atom, take a draw $\xi$ from its conditional law of
$x=y$. Replace the atom by the deterministic pair $(\xi,\xi)$,
leaving the continuous component unchanged. The original law is
the mixture of these replacements. Each $R_j$ is convex in the
law, and dividing both coordinates of a replacement by $\xi$
preserves every $R_j$ and the ratio. Hence the upper estimate for
the normalized atom suffices. Section 5 controls the original atom
using the same replacements.

## 2. A potential on laws

Write $e(u)=\exp(2\pi\mathrm i u)$ and $c(u)=\cos(2\pi u)$.
On the continuous component lift $U=e(u)$, $Z=e(z)$ to
$$
       (u,z)\in(\mathbb R/\mathbb Z)\times(\mathbb R/16\mathbb Z).
$$
At the initial time take the fractional part of $z$ from $Z$
and the integer part uniformly in $\{0,\ldots,15\}$, independently.
Define the doubling map $T$ and interchange $S$ by
$$
                 T(u,z)=(2u,2z),\qquad S(u,z)=(u+z,-z).
$$
Both preserve the uniform marginal of $z$. The map $S$ exchanges
$U,V$ and commutes with $T$. Independence of the four extra bits
is used only initially.

Let $\mu$ be any law with this uniform marginal. For the real
function $B$ constructed below with $|B|\le3$, set
$$
       \mathcal B(\mu)=\max\left(\int B\,d\mu,\int B\circ S\,d\mu\right).
$$
The maximum is taken after integration. It allows either coordinate
to be preferred, and this choice can change at every time. We prove
$$
 \gamma-\lambda d+\mathcal B(\mu)
   +\kappa\min\{\mathbb E|U-1|^2,\mathbb E|V-1|^2\}
                                      \le \mathcal B(T_*\mu).   \tag{4}
$$
Ignoring its nonnegative last term on the left and summing (4)
along the orbit bounds $\sum_jw_j(\gamma_j-\lambda d_j)$ by
$3V_w$ by summation by parts. Together with (3) this proves (1).

Put
$$
 \begin{aligned}
 G(u,z)&=c(u)+c(u+z)-1-c(z),\\
 D&=G+B-B\circ T,\qquad E=B\circ T-B\circ S\circ T .
 \end{aligned}
$$
We have $\mathbb E G=\gamma$. It suffices for each law to find
$t\in[0,1]$ with
$$
                \mathbb E(D+tE)+\kappa\mathbb E|U-1|^2
                                                    \le\lambda d. \tag{5}
$$
Indeed apply (5) in the orientation attaining the initial maximum
in (4). The terminal maximum dominates the convex combination of
terminal expectations with weights $1-t,t$.

## 3. The two inequalities for the table

Use $M=64$ and $N=2M$ locally. The table for $B$ has $M$ cyclic
columns $u=i/M$ and $16M$ cyclic rows $z=r/M$. Interpolate linearly
on triangles with diagonal of constant $u+z$. On each triangle of
the finer mesh of spacing $1/N$, $B$, $B\circ T$ and $B\circ S\circ T$
are affine. Doubling sends that triangle to a coarse triangle, and
$S$ permutes the families of grid lines at constant $u,z,u+z$.

### Near the equality line

For $|A-1|+|C|\le .28$ use $t=0$. Define
$$
               \psi(u)=.098\big(|e(u)-1|-.28\big)_+^2.
$$
The first finite check at all fine vertices with $u\ne0$ is
$$
 D(u,z)+\frac{m_i}{M^2}\le\psi(u),\qquad
 m_i=\begin{cases}
      20.5 & i=1,N-1,\\
       4.1 & \text{otherwise}.
     \end{cases}                                                \tag{6}
$$
For $u=0$ the table is zero everywhere on that line, so $D=0$.

At a point in a fine triangle take random vertices $(u',z')$
with the barycentric probabilities, using a local lift.
Each of $u',z',u'+z'$ has variance at most $1/(4N^2)$.
The derivative of $\psi$ is Lipschitz with constant at most
$.196\cdot4\pi^2$, by differentiating twice where
$2\sin(\pi u)>.28$ on $[0,1]$. On triangles away from $u=0$
the interpolation error for $G-\psi$ is therefore at most
$3.196\cdot2\pi^2/(4N^2)<4/M^2$. This leaves $.1/M^2$,
more than $4\kappa$.

On a triangle touching $u=0$, $\psi=0$ throughout. Put
$\eta=\Pr(u'\ne0)$ in a lift with $|u'|\le1/N$. Replacing $z'$
by $z$ in $c(u'+z')-c(z')$ costs at most $4\pi^2\eta/N^2$ in
expectation by the mixed derivative bound. Interpolation in $u'$
for the two remaining cosines costs at most another
$4\pi^2\eta/N^2$. The total is below $20\eta/M^2$ for $\eta>0$.
The margin in (6) is $20.5\eta/M^2$, and
$|e(u)-1|^2\le4\eta$ since $|u|\le\eta/N$.

It follows that $D(u,z)+\kappa|e(u)-1|^2\le\psi(u)$ everywhere.
Since $|U-A-C\overline Z|\ge (|U-1|-.28)_+$, (2) proves (5).

### Away from equality

For $|A-1|+|C|>.28$ round $Nu,N(u+z)$ by adding the same independent
uniform number in $[0,1)$ and taking floors $i,i+r$. Use the fine
vertex $(i/N,r/N)$ with both indices taken cyclically. Put hats on
rounded variables and moments. This rounding selects the vertices
of a fine triangle with their barycentric probabilities. Indeed
the marginal rounding of each of $Nu,Nz,N(u+z)$ is unbiased to the
adjacent integers, which keeps all three coordinates in their
respective grid intervals. Conditional on $u,z$ the distribution
of $r$ depends only on $z$, so $r$ is uniform modulo $16N$.

Thus the potential expectations are preserved, and both $Z,\widehat Z$
have zero mean. Taylor's inequality and the rounding variance at most
$1/4$ in grid units give
$$
 |\widehat A-A|,\ |\widehat C-C|\le\frac{\pi^2}{2N^2}.
$$
The error in $\gamma-\lambda d$ is at most
$(1+2\lambda)\pi^2/(4M^2)<.000730-4\kappa$.
By orthogonality the pair $w=(\widehat A,\widehat C)$ lies in the
unit ball in $\mathbb C^2$, and
$\|w-(1,0)\|_2\ge(.28-\pi^2/N^2)/\sqrt2>.196$.

For $w=(\alpha,\beta)$ set
$$
 \begin{aligned}
 H(w,t)&=\frac1{16N}\sum_{r=0}^{16N-1}\max_{0\le i<N}
  \left[D(i/N,r/N)+t E(i/N,r/N)\right.\\
 &\hspace{35mm}\left. {}+2\lambda\Re\big(\overline\alpha e(i/N)
                    +\overline\beta e((i+r)/N)\big)\right],\\
 K(w)&=\min_{0\le t\le1}H(w,t)-\lambda(1+\|w\|_2^2).
 \end{aligned}
$$
The second finite check proves
$$
        K(w)\le-.000730\qquad
        (\|w\|_2\le1,\ \|w-(1,0)\|_2>.196).                    \tag{7}
$$
With the rounded moments as $w$, take a minimizing $t$. Evaluating
each maximum at the actual rounded column and averaging gives
$$
        \mathbb E(\widehat D+t\widehat E)-\lambda\widehat d
                                                       \le K(w).
$$
The rounding bound and $|U-1|^2\le4$ prove (5).

To verify (7), $H$ is jointly convex in $(w,t)$, being an average
of maxima of affine functions. Its minimum in $t$ is convex in $w$,
as seen by interpolating the minimizing $t$'s. On any real
four-dimensional cube of side $\ell$, write $w$ as a mean of
corners. Each coordinate has variance at most $\ell^2/4$, so
$$
                  K(w)\le\max_{v\text{ corner}} K(v)
                                             +\lambda\ell^2 .   \tag{8}
$$
At a corner any $t$ gives a valid upper bound. The verifier
subdivides only where the bounds on the corners are insufficient.

## 4. Rational certificate

Run `python3 experiments/paired_grid_sharp.py` from the repository
root with NumPy installed. The [script](experiments/paired_grid_sharp.py)
takes no input files. It constructs an integer table, then verifies
it independently. The construction starts with backward maximization
of $G-.07(1-c(u))$, adds four bits of history, and adjusts entries
using selected trial directions in (7). Only the verified conditions
on the resulting table enter the proof. All calculations, including
the construction, use integers or rational numbers.

The unit is $1/Q$ with $Q=10^6$. The check on $\pi$ uses Machin's
identity and alternating series. For $\ln2$ use the first 18 terms
of $2\operatorname{atanh}(1/3)$ with a geometric upper bound for
the tail. Alternating exponential bounds then give the inequalities
for $p,J_*$, and all interpolation margins are checked rationally.

The potential is stored on $16M$ rows and $M$ columns. We check
$|B|\le3$, $B(0,z)=0$ and $B(-u,-z)=B(u,z)$. At a fine vertex
$(i/N,r/N)$ its interpolated value is the mean of the coarse entries
at the following column-row pairs, taken cyclically,
$$
  (\lfloor i/2\rfloor,\lceil r/2\rceil),\qquad
  (\lceil i/2\rceil,\lfloor r/2\rfloor).
$$
The terminal values use $(i,r)$ and $(i+r,-r)$ on the coarse mesh.

The degree-20 Taylor polynomial for cosine on the half circle,
evaluated with $3.1415926536$ in place of $\pi$, followed by
flooring in table units, has error below two units. Indeed the
argument error is below $10^{-10}$ and the Taylor error is at
most $3.1415926536^{22}/22!$. Reflection supplies the other half.
Six units cover the three cosine errors in $D$, and the interpolated
initial value is rounded upwards. At column zero $D=0$ exactly.
The integer square root of the lower bound for $Q^2(2-2c(u))$
gives the lower bound used for $\psi$ in (6).

For (7), the central symmetry permits $\Im\alpha\ge0$ because
simultaneous conjugation of both coefficients preserves $K$.
The eight initial unit cubes cover this half of the unit ball.
Each lies in an orthant, so its squared minimum distance from zero
is the sum of the squared nearest endpoints. The verifier skips a
cube only if this distance exceeds one or every corner is within
$.196$ of $(1,0)$. The other cubes must pass (8) or be subdivided.
All corners have coordinates in units of $1/64$.

At a corner the verifier tries $t$ in units of $1/128$. For each
trial it maximizes over all columns in each row. The two linear
contributions to $H$ have a combined error below four units,
including the floors, since the four real coefficients have
absolute value at most one and $2\lambda=247/1250$. The code
adds ten units. The signed multiple of $E$ and the row average
are rounded upwards, and the subtracted quadratic term downwards.
Every stored score is therefore an upper bound. The required
score includes the full correction $\lambda\ell^2$ from (8).

In the verification, $|E|\le6Q$ and $|D|\le11Q$ in table units.
Even $128|E|+127$ fits a signed 32-bit integer. The trigonometric
products in the linear contributions and all row sums fit signed
64-bit integers with absolute value below $10^{12}$. The series
calculations use unbounded Python integers. The run reports
`Near check passed` and `Far check passed 3284 cubes and 7047 corners`.

## 5. Equality and stability

For the original law, including a possibly random value on the
atom, define
$$
 \Delta=J(\rho)+\frac{3P}{2}V_w-\sum_jw_j R_j .
$$
Then
$$
 \boxed{\displaystyle
  \sum_jw_j\min\{1-|\mathbb E x_j|,1-|\mathbb E y_j|\}
   \le \frac{1+3q}{\kappa P}\Delta .}                        \tag{9}
$$
For a unit variable $X$, $2(1-|\mathbb E X|)$ is its least mean
squared distance to a constant of modulus one.

At a given time let $\xi$ have the powered atom law.
Draw $X,Y$ from the powered continuous component independently
of $\xi$, and let $A,C$ be their means. Define
$$
 m_j=\mathbb E_\xi\min\{\mathbb E_X|X-\xi|^2,
                         \mathbb E_Y|Y-\xi|^2\}.
$$
Applying (3)–(4) after normalizing each deterministic atom
replacement as in Section 1 and retaining the nonnegative term
in (4) gives
$$
             \sum_jw_j m_j\le 2\Delta/(\kappa P).
$$
To see how this controls the original atom, let $E$ be the event
$\Re(\overline\xi A)\ge\Re(\overline\xi C)$ and put
$u=\mathbb E[\xi\mathbf1_E]$, $v=\mathbb E[\xi\mathbf1_{E^c}]$.
Since $|u-v|\le1$ and $|A|^2+|C|^2\le1$ by (2),
$$
 1-m_j/2=\Re(\bar u A+\bar v C)
    \le\sqrt{|u|^2+|v|^2}
    \le\sqrt{(1+|\mathbb E\xi|^2)/2}
    \le1-(1-|\mathbb E\xi|^2)/4 .
$$
In the full law test the constant $\xi$ and the coordinate
favored by that draw. The atom cost uses an independent draw
from the same atom law. Thus the smaller modulus deficit is at
most
$$
 q(1-|\mathbb E\xi|^2)+(1-q)m_j/2\le(1+3q)m_j/2 .
$$
This proves (9). The coefficient is bounded uniformly in $a$
at fixed $\rho$, since $P\ge-2\rho^2\ln\rho$.

Consider the space of admissible laws with squaring acting by
pushforward on both coordinates. For any invariant probability
distribution on this space, the expectation of $R_0$ is at most
$J(\rho)$ by (1) on long intervals. Equality holds exactly for
invariant distributions supported on the laws with $x$ constant
or $y$ constant. Indeed, in the equality case integrate (9).
For equal weights on $T$ times the average $\Delta$ is $3P/T$.
Invariance makes the integrated left side independent of $T$,
so it vanishes. Conversely each such law attains $J(\rho)$ at
every time. In particular a single invariant maximizing law has
$x=1$ or $y=1$ almost surely, because a constant unit value fixed
by squaring equals one.

More generally, if $V_w\to0$ and the weighted objective tends
to $J(\rho)$ at fixed $\rho,a$, (9) forces the weighted fraction
of iterates outside any fixed open neighborhood of those two
families to tend to zero. This uses compactness of the admissible
laws in the weak topology and continuity of the minimum in (9).

## 6. Arithmetic consequences and finite packets

Use the original [disjoint lists](paired-disjoint.md#1-the-statistic)
with their strict gap $G$, step $h=3H$ determined by the auxiliary
prime, row $N\le r<2N$ and reference $i=0,1$. Here $N$ again
denotes the row parameter. Put $b=(2r-i)h$ and
$$
  D_l(t)=\sum_{v=1}^l 2^{-v}
         \sum_{e_1,e_2=0,1}(-1)^{e_1+e_2}
                          V(t+v+e_1h+e_2G).
$$
At a fixed nonzero integer harmonic $k$ consider
$$
   \sup_f\left|\mathbb E_{t\in I}
        e\!\left(k(D_L(t+2rh)-D_m(t+ih))+f(t)\right)\right| .   \tag{10}
$$
Keep the interval and twist hypotheses of each cited result,
including its condition on varying gaps on a shorter interval.
All conclusions below allow any fixed $\varepsilon>0$. Bounds
on exceptional lists may depend on $\varepsilon$ in addition to
the dependencies in those results.

### Joint estimates

In the [joint statements](paired-grid-joint.md#1-statements)
one can take
$$
                          C_2=C_4=C_8=J_* .
$$
Thus the following hold at the common threshold $J_*+\varepsilon$,
with independent polynomials of fixed bounded degree on each
residue modulo $h$ in (10).

* For fixed $G,h$, there are boundedly many exceptional rows.
* With one of $G,h$ fixed, write $z$ for the other parameter.
  The exceptional pairs lie on boundedly many lines of the forms
  $b=c$, $b+z=c$, $b-z=c$.
* With all parameters varying, the exceptions lie on boundedly
  many planes $uG+vh+wb=c$ with $u,v,w\in\{-1,0,1\}$, not all zero.

Indeed in [the joint reduction](paired-grid-joint.md#5-bounding-the-conditional-means)
the number $a$ of vertices after grouping is $2,4$ or $8$. The
restored conditional ratio at one site has atom $p^{2/a}$. The
conditional moduli at time $j$ are $|\mathbb E x_j|,|\mathbb E y_j|$
for one common law, so (1) replaces its inequality (11) with
$J_*+3PV_w/2$ for **any fixed finite weights**. This applies also
to its [low rank projections](paired-grid-joint.md#6-the-associated-bound-for-low-rank-projections).
The fixed-coordinate lines $z=c$ can be removed by applying
the fixed-$G,h$ result on each such line and adding the resulting
bounded list of $b$ values. At fixed $G$, each nonzero $c$ for
$b,b+h,b-h$ has magnitude $O(Nh)$ and is divisible by the
auxiliary prime. It has $O(m/\ln m)$ such divisors, each specifying
at most one row per reference per line. This gives the count
in the introduction.

### Two-node paths and simultaneous depths

For the [path statements](paired-grid-paths.md#1-statements) use
all their polynomial twists on the chosen interval and residue
classes, including the optimization of the modulus. The threshold
$.849472$ there can be replaced by $J_*+\varepsilon$. More
precisely this holds whenever the three columns $b,b-h,b+h$
avoid the bounded list $\mathcal B$ and the six columns
$G+u h+v b$ for $u\in\{-1,0,1\}$, $v\in\{-1,1\}$ avoid the
bounded list $\mathcal C$, enlarging the lists if needed.

In the [path inequality](paired-grid-paths.md#4-an-inequality-for-a-path),
a path with two nodes and $e$ arrows contributes with weight $e/4$.
At a common site its restored node fields $O_1,O_2$ have product law
with atom $\rho^{e/4}$. Take $x=\overline{O_1}$, $y=O_2$,
$a=8/e$ in (1), so the ratio is precisely this product and
$q=\rho^{2/a}$. This explains the use of real exponents. Each path
contributes at most $J(\rho)+3PV_w/2$ before its weight. Under the
specified exclusions all paths in the thinned family have two nodes
by [the list extraction](paired-grid-paths.md#5-extracting-a-common-set-of-exceptions).
Their weights sum to one. Longer paths retain the separate bounds
of that proof, using their original weights in the separate
extractions and taking unions of the lists.

At harmonic $2^u k$ for $0\le u\le A_0\sqrt{\ln m}$, $A_0$ fixed,
the first threshold in the [depth table](paired-grid-paths.md#6-simultaneous-dyadic-depths)
becomes
$$
 J(p_u)+\varepsilon,\qquad
 p_u=\exp\!\left[-\frac2{\ln2}
              \left(\frac14+\frac{u\ln2}{\sqrt{\ln m}}\right)^2\right].
$$
Indeed use $\rho=p_u\le p$. The error in (1) is uniform since
$P\le 2\rho(1-\rho)\le 1/2$. The same lists work throughout the
band by the mesh argument there, since $J(p_u)$ has bounded
derivative in $u/\sqrt{\ln m}$ on that fixed range. The same
thresholds apply to remote length $L-u$ with reference length $m$,
absorbing the vanishing translation and endpoint errors into
$\varepsilon$.

### Choice of weights and order of limits

For either transfer use any fixed finite packet of translations
with nonnegative weights summing to one. The entering-slot error
tends to zero for every translation in the packet. The record
needs one set of twist coefficients for each translation, and the
finite rounding mesh must preserve the largest power used. Both
changes cost only constants for a fixed packet. This leaves the
[conditional factorization](paired-grid-joint.md#4-low-entropy-factorization-on-a-translated-grid)
and its [path version](paired-grid-paths.md#3-reduction-by-entropy-including-arbitrary-moduli)
valid in their stated order of limits. In particular the same
conditional law supplies every power before taking the weighted
average.

For the thresholds above one can take $T$ equal weights, choosing
$T$ large and fixed before the mesh, entropy and family sizes.
Equivalently, for any given finite packet $v$ of probability weights,
average its translates over $T$ consecutive shifts. The resulting
weights $w$ are the convolution of $v$ and the uniform interval
weights, so $V_w\le2/T$. Translations of (10) preserve the tested
mean up to endpoint errors, with each witness evaluated at the
translated start. No limit involving $T$ is needed during the
arithmetic estimates.

The uniform conclusions also give a row packet version. At a
fixed gap let $\pi$ be any probability weights on legal pairs
$(r,i)$, common to the auxiliary primes. Then all but
$O_\varepsilon(1)$ primes have $\pi$-weighted mean of (10) at most
$J_*+\varepsilon$. This count is uniform in the packet, whose
support size may vary. In fact, apply the joint lines above at
tolerance $\varepsilon/2$. For any fixed $(r,i)$ and each line,
$(2r-i+u)h=c$, $u=0,\pm1$, determines at most one auxiliary
prime. Thus the sum over primes of the exceptional packet mass
is bounded. Only $O_\varepsilon(1)$ primes can have mass above
$\varepsilon/2$, and each term of (10) is at most one. For the
path bounds, any probability weights on tests outside the stated
common exclusions preserve the corresponding upper bounds by
averaging, including across depths with the respective $J(p_u)$.
