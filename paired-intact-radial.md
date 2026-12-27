# An average below .847849 on the original progression

For the [disjoint trial](paired-disjoint.md) use every row,
the original lengths and coefficients, the original odd pairing,
and frequency one. We take the signed average over a consecutive
interval of starts. For reference zero it is **below $.847849$**,
uniformly in the gap and step. The same bound holds for many
mixtures of the two reference means.

The [sharp bound for simultaneous doubling](paired-grid-sharp.md)
is $(1+\rho^2)/2=.848603208\ldots$ in a model with two
coordinates. We use the loss from shifting by the actual
even row displacements. The proof first removes a common
phase by doubling, then uses the complex Fourier multiplier of these shifts on the
two centered means. The resulting bound still exceeds
the true omitted mean $\rho=.83498887288\ldots$.

## 1. The averages

Use the notation $m,B,h,G,L,N,D_k,f$ of
[the row comparison](paired-intact-row-signs.md#1-statement).
In particular $h=2p_*\Pi$, $N=\lfloor X^{.8}\rfloor$,
$D_k=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(\cdot+j)$ and
$f=D_\infty$. Take $t$ uniform on an interval $I$ of
consecutive physical starts inside the scan, with
$Nh=o(|I|)$. Independently use all $N\le r<2N$ uniformly.
Write $e(u)=\exp(2\pi i u)$, and use
$$
 C_i(t)=\Re\mathbb E_r e(D_L(t+2rh)-D_m(t+ih)),\quad i=0,1 .
$$

**Theorem.** For all sufficiently large scales
$$
   \boxed{\displaystyle
    \mathbb E_t[(1-\xi) C_0(t)+\xi C_1(t)]<.847849
                        \qquad(0\le\xi\le .935).}               \tag{1}
$$
For either individual reference the average is at most
$(1+\rho^2)/2+o(1)$. All assertions are uniform along
sequences with the indicated interval length. We do not
place an absolute value on the real part, and (1) by itself
does not give the same upper bound on both means at a common
start.

## 2. Smoothing the two ends

Let $q=\lfloor\sqrt N\rfloor$. For each integer $s$ let
$\mu_s$ be the law of the two units
$$
   (X_1,X_2)=(e(D_L(s+2kh)),e(f(s+2kh))),\qquad
                     k\text{ uniform on }[0,q)\cap\mathbb Z .
$$
Write $\alpha(s),\beta(s)$ for their means. With $i$ a fresh
independent index of law $\Pr(i=1)=\xi$, the left side of
(1) equals
$$
             \Re\mathbb E_{t,r,i}\alpha(t+2rh)
                              \overline{\beta(t+ih)}+o(1).
$$
Indeed $D_m-f=O(1/B)$ uniformly on the reference inputs by
[the disjoint tail estimate](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Inserting smoothing indices $k,l$ in the two factors amounts
to shifting $t$ by $2lh$ and $r$ by $k-l$. The cost is
$O(qh/|I|+q/N)$. The same uniform tail bound applies in
the slightly extended range, since the arguments remain
of order $X$.

Treat $I$ cyclically for translates of size $O(Nh)$ at cost
$o(1)$ in bounded averages. Put $a=|\alpha|$, $b=|\beta|$,
and
$$
 Q=\mathbb E_{t,r,i}|\alpha(t+(2r-i)h)-\beta(t)|^2 .
$$
Shifting the base by $-ih$ shows that the average in (1) is
$$
              \tfrac12\mathbb E_t(a^2+b^2)-\tfrac12 Q+o(1).    \tag{2}
$$

## 3. The two components of the local law

Write $p=\rho$, $d=1-p$, $J=(1+p^2)/2$ and
$t'=t+(2r-i)h$, using the cyclic convention. Pass to any
weak subsequential limit of the joint distribution of
$(\mu_t,\mu_{t'})$ as random probability measures on the
compact two-torus. Both marginals have the same distribution.

* In almost every local law the ratio $X_2/X_1$ has distribution
  $p\delta_1+d\,d\theta$, where $d\theta$ is Haar probability.
  Indeed use the [short row estimate](paired-poisson.md#1-statements)
  with base $s-2Nh$ and rows $N,\ldots,N+q-1$ to obtain the
  limiting Fourier coefficients at every fixed integer. The
  bases outside the scan cost $O(Nh/|I|)$ in probability.
* The joint distribution is invariant under the map pushing
  both laws forward by $T(x,y)=(x^2,y^2)$. Translate $t$ by
  one. The second coordinate squares exactly by integrality.
  The first has an additional entering term
  $2^{-L}\Delta_h\Delta_G V(s+2kh+L+1)$ in turns.
  Its mean chord error is $o(1)$ on the same short progression
  by the [one-position estimate](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
  The two possible cyclic wraparounds have probability $o(1)$.

Thus (2) and the [sharp bound at exponent two](paired-grid-sharp.md#1-weighted-theorem)
already give $J+o(1)$ for either reference. Apply that bound
to each limiting law for arbitrarily many consecutive powers
of two and use the invariance.

For the stronger estimate, we can work on the finite cycle
with local laws having the exact limiting ratio distribution,
up to $o(1)$ in bounded averages of continuous functions.
Indeed the set of such laws is closed and nonempty. Replace
each law by a nearest one in a fixed metric for weak convergence.
The mean distance goes to zero by compactness and the first
property above. This does not change the joint limit. On
this closed set restriction to the atom $X_1=X_2$, or to its
complement, is continuous in the weak topology. A continuous
cutoff near the atom has error controlled by the Haar mass
in that neighborhood.

At each site sample $\zeta_s$ from the common coordinate on
the atom of the adjusted law, independently over sites. On the
complement take the conditional law of
$(U,V)=(X_1/\zeta_s,X_2/\zeta_s)$ and let its two means be
$A_s,C_s'$. We use $C_s'$ for a complex conditional mean,
distinct from the two original real averages $C_i(t)$.
For brevity write $A,C'$ for the two means at $t$. Define
$$
  D=1-\mathbb E(|A|^2+|C'|^2),\qquad
  g=\Re\mathbb E(A+C')-1,\qquad
  R=\Re\mathbb E A\overline{C'} .
$$
These expectations include the atom draws. We have $D\ge0$,
since $1,\overline{V/U}$ are orthonormal and the projections
of $U$ on them have coefficients $A,C'$.

The two sites of each edge are distinct since $Nh=o(|I|)$.
Consequently the mean in (1) equals
$$
     \Re\mathbb E\, Z (p+d A_{t'})(p+d\overline{C'})
                       +o(1),\qquad Z=\zeta_{t'}\bar\zeta_t .   \tag{3}
$$
Averaging the independent draws recovers the two means of
the adjusted laws. In the limit the distribution of $Z$ is
invariant under squaring. Likewise the distribution of the
normalized conditional law of $(U,V)$ is invariant under
pushforward by $T$. This follows from the joint invariance
and continuity above. The two components are preserved
separately since the extra preimage of the atom has ratio
$-1$, a Haar null set.

## 4. The common rotation and the directed shifts

Put $H=\mathbb E(1-\Re Z)$. With $c=|Z-1|$,
$$
              |Z^2-1|=2c\sqrt{1-c^2/4}\ge 2c-c^2 .
$$
Invariance gives $\mathbb E c\le 2H+o(1)$. In (3) the
terms multiplying $Z$ other than $p^2$ have total modulus
at most $1-p^2$. Replacing $Z$ by one in them costs
at most $2(1-p^2)H+o(1)$. Hence the mean in (1) is at most
$$
   p^2+pd(1+g)+d^2 V_0-(3p^2-2)H+o(1),\qquad
   V_0=\Re\mathbb E A_{t'}\overline{C'} .                       \tag{4}
$$
Here $3p^2-2>.0916$. We next bound $V_0$.

**Shift estimate.** Let $\mathcal U$ average over $t'$ from
$t$ on the cyclic interval. For $0\le z\le .13$ and
$0\le\xi\le.935$,
$$
             \|\mathcal U-z\,\mathrm{Id}\|_{2\to2}\le 1+o(1).
                                                                    \tag{5}
$$
At a Fourier frequency where translation by $h$ has angle
$\theta$ in radians, the multiplier of $\mathcal U$ is
$\mathbb E_{r,i}\exp(\mathrm i(2r-i)\theta)$.
By the geometric sum formula the only nonzero limits come
from $\theta=j\pi+x/(2N)+o(1/N)$ modulo $2\pi$ along a
subsequence, $j=0,1$. They are
$$
           \lambda W(x),\qquad
           W(x)=\int_1^2\exp(\mathrm i xu)\,du ,
$$
with $\lambda=1$ or $\lambda=1-2\lim\xi$ respectively.
By convexity it suffices to check $|\lambda W(x)-z|\le1$
for $\lambda=-.87,1$ and $z=0,.13$. Only $\lambda=1$,
$z=.13$ needs work. This treats the full complex multiplier.

When $x^2\ge6$ use $|W(x)|\le 2/|x|$. Otherwise set $v=x^2$.
By the alternating cosine bounds in the integrals for
$\Re W$ and $|W|^2=2\int_0^1(1-u)\cos(xu)\,du$,
$1-|W-z|^2$ is at least
$$
   1-z^2-\sum_{j=0}^6\frac{2(-v)^j}{(2j+2)!}
      +2z\sum_{j=0}^5\frac{(2^{2j+1}-1)(-v)^j}{(2j+1)!}.
$$
On each of $[0,3]$ and $[3,6]$ its degree-six Bernstein
coefficients exceed $.00098$ by the
[rational checker](experiments/paired_intact_radial.py).
Indeed on $v=a+3w$ replace $w^j$ by the Bernstein coefficients
$\binom{k}{j}/\binom6j$ at indices $0\le k\le6$. The basis
functions are nonnegative and sum to one. This proves (5)
by Parseval.

Apply (5) to the centered sequences $A_s-1/2,C_s'-1/2$,
first for each realization of the draws. Bound the product
of the norms by half the sum of squares, average and expand.
The diagonal term is $z\Re\mathbb E (A-1/2)(\overline{C'}-1/2)$,
so
$$
            V_0\le (1-D)/2+z(R-1/4-g/2)+o(1).                 \tag{6}
$$

## 5. Adding a mixed term to the doubling estimate

The estimate required for (6) is
$$
                    g-.1D+.026R\le .000954+o(1).              \tag{7}
$$
We prove it using the [potential on laws](paired-grid-sharp.md#2-a-potential-on-laws)
with a different table. In this section work with a single
normalized law from §3, write $A,C'$ for its means and put
$$
 F(a,b)=.1(|a|^2+|b|^2)+.026\Re(a\bar b).
$$
Its eigenvalues are $.087,.113$. In terms of $F$ the local
quantity averaged on the left of (7) is
$\Re(A+C')-1+F(A,C')-.1$.

Use angles $U=e(u)$, $V=e(u+v)$ and lift $v$ to a uniform
point of $\mathbb R/16\mathbb Z$ by adjoining an independent
uniform integer part initially. Let $T$ double both angles and
let $S(u,v)=(u+v,-v)$. These maps commute and preserve uniformity
of the second marginal. Write $B_0$ for the bounded piecewise
linear potential below. For a lifted law $\nu$ set
$$
 \mathcal B(\nu)=\max\left(\int B_0\,d\nu,\int B_0\circ S\,d\nu\right).
$$
We claim
$$
 \Re(A+C')-1+F(A,C')-.1+
 \mathcal B(\nu)-\mathcal B(T_*\nu)\le .000954.               \tag{8}
$$
Apply (8) in the limiting distribution from §3, iterating
the lifted law without resampling its extra bits. At each
time the unlifted distribution is the original invariant
one. Averaging over arbitrarily many times removes the two
potential terms by telescoping. This proves (7).

### The grid check for (8)

Use a coarse mesh of spacing $1/64$, interpolating $B_0$
on triangles with diagonals of constant $u+v$. Put $n=128$
and use the fine vertices $(u,v)=(i/n,r/n)$ with $0\le i<n$
and $0\le r<16n$. On this grid define
$$
 \begin{aligned}
 D_0 &=\Re(e(u)+e(u+v)-1-e(v))+ B_0-B_0\circ T,\\
 E_0 &= B_0\circ T-B_0\circ S\circ T,\\
 L_{a,b}&=\Re((.2\bar a+.026\bar b)e(u)
                     +(.2\bar b+.026\bar a)e(u+v)),\\
 H_F(a,b,t)&=\frac1{16n}\sum_r \max_i(D_0+tE_0+L_{a,b})(i/n,r/n).
 \end{aligned}
$$
The finite inequality used here, for $|a|^2+|b|^2\le1$, is
$$
          \min_{0\le t\le1} H_F(a,b,t)-.1-F(a,b)\le .000215.   \tag{9}
$$

Orient the law by $S$ if needed so the first term in the
maximum defining $\mathcal B(\nu)$ is largest. This preserves
the symmetric objective. Round $nu,n(u+v)$ by adding the same
independent uniform point of $[0,1)$ and taking floors, giving
$i,i+r$ before cyclic reduction. This is the
[triangular rounding](paired-grid-sharp.md#away-from-equality)
with uniform row and preserved potential expectations.
Indeed the three coordinates $u,v,u+v$ round without bias
to adjacent mesh values in local lifts, and the rounding
law of $v$ depends only on $v$. The three potential functions
are affine on each of the fine triangles.

Take $(a,b)$ to be the rounded means. The rounded ratio
still has mean zero, so the means lie in the unit ball.
Use a minimizing $t$ in (9). The grid average dominates
the expectation at the rounded points. The expected linear
term is $2F(a,b)$ and the subtracted cosine of $v$ has
zero mean. The terminal maximum dominates the mixture
with weights $1-t,t$. Thus (8) holds for the rounded means
with $.000215$ on the right, keeping the original potential
terms. The rounding variance in grid units is at most $1/4$
for either angle. Taylor's inequality bounds the movement
of each mean by $\pi^2/(2n^2)$. Each complex component of
the gradient of $F$ has modulus at most $.226$ along the
segment, so the total cost for the objective is at most
$$
                 1.226\pi^2/n^2<.000739 .
$$
This proves (8).

### Reproducing (9)

Run `python3 -B experiments/paired_intact_radial.py` with NumPy.
The [checker](experiments/paired_intact_radial.py) uses
the [shared grid code](experiments/paired_grid_sharp.py)
in its directed mode. It constructs a candidate table of
integers in units of $10^{-6}$, then checks it independently.
The check covers the **entire** coefficient ball. The run
passes 7,541 cubes and 13,809 distinct corners.

For detail, the [rational grid rules](paired-grid-sharp.md#4-rational-certificate)
for the cosine enclosures, interpolation of the initial
potential, the terminal tables, conjugation symmetry and
signed rounding are unchanged. For the linear term the
new real coefficients have absolute sum at most $.904$ at
each tested corner, so two floors and cosine errors of
less than two units still cost less than four units in total.
The code adds ten units and rounds the subtracted quadratic
down. In the new linear term the product numerators are
bounded by $2\cdot113\cdot64\cdot10^6$, within signed
64-bit range. The search for an upper bound uses trial $t$
in multiples of $1/128$, each giving a valid bound.

The minimum in (9) before subtracting the quadratic and
constant is convex in the four real coordinates, by joint
convexity in the coefficients and $t$. For interpolation
from corners of a cube of side $\ell$, round each real
coordinate independently to the endpoints with its original
mean. The mixed term in $F$ is then preserved in expectation.
The four variances cost at most $.1\ell^2$ in all. The
code requires the bound $.000215$ less that correction at
every corner, subdividing as necessary. Only cubes outside
the ball are skipped, using simultaneous conjugation to
restrict to $\Im a\ge0$. This verifies (9).

## 6. Conclusion

Take
$$
                 K=\frac{p}{1.013d}<5,\qquad z=.026K<.13 .
$$
Write $\mathcal C$ for the left side of (1).
Combining (4) and (6) gives
$$
    J-\mathcal C \ge
      d^2\left(\tfrac12D+K(.0065-g-.026R)\right)
                     +(3p^2-2)H+o(1).
$$
By (7) the bracket is at least
$K(.0065-.000954)+(.5-.1K)D+o(1)$. Both $D$ and $H$ are
nonnegative. The checker verifies
$$
                J-d^2K(.0065-.000954)<.847849 ,
$$
giving (1) with strict slack. All estimates apply on
arbitrary subsequences, giving the stated uniformity.

There is a limitation even with the local ratio law fixed
exactly. In a model for the laws in §3, alternate the two
choices $(X_1,X_2)=(1,Z),(\bar Z,1)$ for
$Z\sim p\delta_1+d\,d\theta$ on consecutive blocks of
length $\sqrt{5/2}$ in units of $2Nh$. Both choices are
invariant under squaring. The fraction of opposite choices
at distance $x\in[1,2]$ in these units is
$1-|x-\sqrt{5/2}|/\sqrt{5/2}$. Both orientations occur
equally often and the average of this fraction is
$4-\sqrt{10}$. The modeled mean in (3) before removing
the common phase is therefore
$$
                    p+\tfrac12 d^2(4-\sqrt{10})>.84639 .
$$
For reference one alone, blocks of length $h$ in physical
starts always exchange choices, giving $J$. These examples
describe local laws and their translations. Realizing such
laws by the actual proper-divisor sums is a separate issue.
