# Two step primes at either reference

For any two distinct legal step primes at the same gap, the mean of
their cosines over a long interval of starts is **below $.847641$**.
Each prime can use either reference and carry up to $91\%$ of the
weight. With up to $95\%$ on either prime the bound is **$.847737$**.
This uses the original lists, all rows with equal weights, the
original odd pairing and frequency one.

The [directed shift bound](paired-intact-radial.md) treats the first
reference and mixtures containing at least $6.5\%$ of that reference.
For the second reference alone, all the relative displacements are odd
multiples of the step. Alternation between two local laws can then
attain the [two-coordinate bound](paired-grid-sharp.md)
$.848603208\ldots$ in a one-step model. We control this alternation
using a rectangle of six vertices shared by the two steps. A second
constraint comes from comparing three sites in the same direction
at a spacing chosen for the lag multiplier. The bounds still exceed
the [omitted mean](paired-poisson.md)
$.83498887288\ldots$.

## 1. Statement

Use the gap $G$ and the consecutive physical starts
$t=3n-3+j$ of [the disjoint test](paired-disjoint.md#1-the-statistic).
Thus $4\mid n$, $.852X\le n\le.878X$, $0\le j\le11$.
Only $m^{1.08}\le G\le.075X$ is needed below. Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,
 \quad \Pi=\prod_{q\le P}q,\quad h_0=2\Pi,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
The product is over primes. A legal prime $p_i\in[m^3,2m^3]$
divides none of $G+j$ for $|j|\le3m$. Its step is $h_i=p_i h_0$.
Write $e(u)=\exp(2\pi\mathrm i u)$, $\Delta_h F(t)=F(t+h)-F(t)$,
and
$$
 V(n)=\sum_{\substack{d\mid n,\ 1<d<n\\ (n/d,\Pi)=1}}\varphi(d),
 \qquad B_K(t)=\sum_{j=1}^K 2^{-j}V(t+j),\qquad
 D_K^h=\Delta_h\Delta_G B_K .
$$
Use the uniform average over integers $N\le r<2N$. The two
statistics for prime $p_i$ are
$$
           C_j^{p_i}(t)=\Re\mathbb E_r
             e\big(D_L^{h_i}(t+2rh_i)-D_m^{h_i}(t+jh_i)\big),
                   \qquad j=0,1.
$$

**Theorem.** Let $p_1,p_2$ be distinct legal primes at the same gap.
Fix any $j_1,j_2\in\{0,1\}$ and $.05\le\beta\le.95$.
For every interval $I$ in the scan with $N\max(h_1,h_2)=o(|I|)$,
at all sufficiently large scales,
$$
 \boxed{\displaystyle
   \mathbb E_{t\in I}
        \big(\beta C_{j_1}^{p_1}(t)+(1-\beta)C_{j_2}^{p_2}(t)\big)
    <\begin{cases}
       .847641 & .09\le\beta\le.91,\\
       .847737 & \text{otherwise}.
     \end{cases}}                                               \tag{1}
$$
This holds uniformly along sequences of such choices, including
gaps close to sums or differences of the steps. In particular at
most one legal prime per gap and interval can have **either**
reference mean at least $.847641$. The reference may be chosen
separately for each prime, once for the whole interval.

**Single-prime consequence.** At any one legal prime, let $a$
be the weight on reference zero. Section 6 gives
$$
 \mathbb E_{t\in I}(a C_0(t)+(1-a)C_1(t))<
 \begin{cases}
 .847641 & .0991\le a\le1,\\
 .847737 & .0826\le a<.0991,\\
 .847785 & .0743\le a<.0826 .
 \end{cases}
$$

## 2. A common progression and its local laws

At each vertex write
$$
 o(t)=e(B_L(t)-B_\infty(t)),\qquad
 U(t)=o(t+G)\overline{o(t)},\qquad v(t)=e(\Delta_G B_\infty(t)).
$$
For an oriented edge $e$ from $s$ to $s+h$ take the complete
phase $B_e=v(s+h)/v(s)$ and the finite phase
$A_e=B_e U(s+h)/U(s)$. Their ratio is $Z_e=A_e/B_e$.
Reversing an edge conjugates each phase. The product of the complete
phases around any cycle equals one.

At each base $t$ take the joint law of this whole array of vertices
and edges under the common translation
$$
       t\mapsto t+2j p_1p_2 h_0,\qquad
       0\le j<M=\lfloor\sqrt N\rfloor ,
$$
with $j$ uniform. Denote the two means on the edge from $t$ to
$t+h$ by $\alpha_h(t),\beta_h(t)$, for $A_e,B_e$ respectively.
Average over $t\in I$ and the two directions $h=h_i$ with the
weights in (1). Write $l=(2r-j_i)h$ for the relative displacement.
The left side of (1) is
$$
         \Re\mathbb E_{t,h,r}\alpha_h(t+l)\overline{\beta_h(t)}
                  +o(1).                                      \tag{2}
$$
Indeed the [reference tail](paired-disjoint.md#2-disjointness-and-exact-cancellation)
costs $O(1/B)$ uniformly. Translate the start by $-j_i h$ to
move the reference to $t$. Inserting independent translations
$j,j'$ in the two means then shifts $t$ by $2j'p_{3-i}h$ and
$r$ by $(j-j')p_{3-i}$. The cost of averaging is
$O(m^3 M(h/|I|+1/N))=o(1)$. All subsequent shifts of size
$O(N\max h_i)$ can be treated cyclically on $I$ at cost $o(1)$
in bounded averages.

Pass to a subsequence along which the left side of (1) converges
to $J$ and $\beta$ converges. Take a joint weak limit of the
random local laws based at $t$ and at $t\pm l$ in each direction
with $t,r$ uniform. More explicitly, index vertices by $(i,j)\in\mathbb Z^2$ for
$t+i h_1+j h_2$, with both single-site factors $o$ at each vertex
and its $+G$ translate. Use the compact countable product of circles,
filling unused coordinates outside the working range arbitrarily.
Every fixed finite patch lies in the working range $[X,4X]$
eventually. The space of probability measures on the product is
compact in the weak topology. The resulting distribution of laws
is invariant under lattice translations, by the length hypothesis.
In each direction the local laws at $t,t+l,t-l$ have the same
distribution. Products around cycles remain exact within almost every
limiting law.

Write
$$
 p=\exp(-1/(8\ln 2)),\qquad d=1-p,\qquad s=p^{1/4},
 \qquad J_*=(1+p^2)/2 .
$$
The local laws have the following properties. Haar measure below
is uniform probability on the unit circle.

1. On each edge the ratio $Z_e$ has law $p\delta_1+d\,d\theta$
   almost surely in the choice of local law.
2. In any fixed patch, a single site more than $3m$ from every
   other selected single site has limiting law
   $s\delta_1+(1-s)d\theta$ independently of the others. For
   any $j$ selected sites the probability that all their $o$'s
   equal one is at least $s^j$, even when some sites are close.
3. The distribution of local laws is invariant under pushforward
   by squaring all coordinates simultaneously.

Here and below we can pass to a further subsequence to keep fixed
any choices between finitely many patches.

### The omission estimates on this progression

We give the details extending [the Poisson proof](paired-poisson.md#2-reduction-to-individual-large-primes)
to the common progression and possibly coincident sites. Test any
fixed joint integer harmonic. Use $K=\lceil2\sqrt B/\ln2\rceil$
slots after $L$ and primes through $Y=m\exp(2\sqrt B)$.
Both exceptional stride primes exceed $Y$. Their combined term in
the reciprocal estimate (4) there is $O(m^{-3})$, and all other
primes above $P$ have hit probability at most $1/q+1/M$.
The estimates through (5) there therefore apply to each single
site separately. The uncanceled divisor-one term costs $O(2^{-L})$.
The multiplicative factor from primes through $P$ is constant on
the progression, and freezing the argument divided by $X$ costs
$O(X2^{-L} B N\max h_i/X)=o(1)$.

In the resulting linear sums merge identical physical slot arguments,
adding their coefficients. There are $O(K)$ distinct labels and
$O(K)$ distinct nonzero differences, since the number of sites is
fixed and slot differences are in $[-K,K]$. As in
[Poisson §3](paired-poisson.md#3-which-primes-can-have-two-labels),
discard primes through $m B^2$ above $P$ and larger primes dividing
any nonzero difference. Their total hit probability is
$O(K\ln B/B+K^2/B^3+KY/M)=o(1)$. At each remaining prime the
distinct labels use disjoint residues. The stopped expansion and
Chinese remainder estimate (7) there, with $O(K)$ labels and
$M=\lfloor\sqrt N\rfloor$, give independent choices across primes
up to $o(1)$ in the tested expectation. Replacing the mutually
exclusive choices at one prime by independent Bernoulli hits of
probability $1/q$ per distinct label costs $O(K^2/q^2)$, summable
to $o(1)$. Restore the discarded primes in this model at the same
vanishing probability cost.

An isolated site's slots are now independent of all other slots.
For any fixed nonzero harmonic, the single-site version of
[Poisson §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
has one quarter of the exponent there, giving the coefficient $s$.
In particular the four sites of a single edge are mutually separated
by more than $3m$ by legality, so their product with the indicated
signs has coefficient $s^4=p$. This proves the independence and
marginal assertions by Fourier approximation.

For the joint atom bound exclude hits at slot $a$ and
$P<q\le X2^{-L-a}$ at each selected site. In the independent
model the probability of no such hit is at least $s^j-o(1)$ by
the single-site version of (9) there. Merged labels can only
remove repeated constraints. The remaining reciprocal sums tend
to zero in mean absolute value by the tail bound in the same proof.
Hence every weak limit gives probability at least $s^j$ to the
all-ones point, by first taking closed neighborhoods and then
shrinking them. These estimates are uniform in the base. Thus
they hold almost surely for the limiting random laws, by compactness
and the fact that every subsequential limit of individual local
laws satisfies the estimates.

Finally $v$ squares exactly on advancing by one. The incoming slot
of $o$ costs $o(1)$ in mean chord on the same progression, by the
[one-position estimate](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists)
with the two exceptional stride primes. Translation of the base
by one gives the asserted invariance under simultaneous squaring.

## 3. Splitting the Haar part by the active vertex

Within each limiting law write $m_e$ for the common mean of
$A_e,B_e$ on $Z_e=1$, and $T_e=(a_e,b_e)$ for their respective
means on $Z_e\ne1$. The two full means are $pm_e+da_e$ and
$pm_e+db_e$. Put
$$
 x_e=|a_e|,\quad y_e=|b_e|,\quad f_e=x_e-y_e,\quad
 D=\mathbb E(1-x_e^2-y_e^2),\quad W=\mathbb E(1-|m_e|^2).
$$
Expectations here include the base law and the choice of edge
direction with the limiting weights. We use $W_*$ for the same
atom variance with equal direction weights, so $W\ge.1 W_*$.

Fix one direction $h$ and denote the other by $h'$. The bottom
vertices of a rectangle are $t-h,t,t+h$. The top row is their
translate by $\sigma h'$ for $\sigma=\pm1$. Orient the six-edge
cycle along the two bottom edges $e,e'$ in increasing order and
back along the four remaining edges, called the detour.

For the single site $t$ choose a sign $\sigma$ such that $t$ is
more than $3m$ from the other eleven single sites of the rectangle,
including the $+G$ translates. The bottom row has the required
separation by legality, and the unshifted top sites are separated
by multiples of $h_0\gg m$. If both signs failed on the $+G$
side of the top row, subtraction would give $|2h'+jh|\le6m$
for some $|j|\le2$, impossible for the two distinct prime steps.
Reflection gives the opposite choice of sign for the site $t+G$.

For each of these choices require the isolated factor $o$ to differ
from one and the other eleven factors to equal one. The probability
is at least $(1-s)s^{11}$ by §2, with the isolated factor Haar
conditionally. Thin each event by independent randomness within
each law to have probability $m_*/2$, where
$$
                       m_*=2(1-s)s^{11}>.05369 .
$$
Use one thinning variable per center, direction and sign across
the grid. We call a vertex active if $U\ne1$. On the resulting event
$E_\sigma(t)$ the middle vertex
has $U(t)$ Haar and all five other vertices have $U=1$.
The bottom ratios are reciprocal and Haar. All four detour ratios
equal one. The other eleven sites need no mutual separation.

Each edge has two signs at each of its two endpoints. These
four events are disjoint. At a fixed endpoint the designated
single sites are different and each event requires the other
site inactive. Across endpoints the opposite vertex must have
$U=1$. All four events lie in $Z_e\ne1$ up to null sets. Add
the rest of $Z_e\ne1$ as a fifth part. Each part has Haar
ratio, the last by subtraction. These restrictions commute with
squaring, since the single-site factors and the edge ratios have
no mass at $-1$. Thus the thinning probabilities are preserved
as well.

Write $w_j$ for the masses of the five parts divided by $d$ and
$T_{e,j}$ for the two means on part $j$. Define
$$
             F=\mathbb E\sum_j w_j\|T_{e,j}-T_e\|_2^2 .
$$
On any law of two units with Haar ratio the squared norm of
the mean vector is at most one by Bessel against the constant
and the ratio. Thus
$$
      D-F=\mathbb E\sum_j w_j(1-\|T_{e,j}\|_2^2)\ge0 .         \tag{3}
$$

### The mixed terms in the signed mean

Use subscripts $0,+,-$ for the edges in the chosen direction
at the base and its translates by $+l,-l$. Put
$$
 g=\Re\mathbb E(a_0\overline{m_-}+b_0\overline{m_+})-1 .
$$
Expand (2), translating the first mixed term by $-l$. The two
atom factors contribute at most $p^2(1-W)$ by Cauchy. Thus
$$
 J\le p^2(1-W)+pd(1+g)+d^2\mathbb E x_+ y_0 .
$$
The joint laws justify the translation even for the conditional
means, since the pair at $t,t+l$ has the same distribution as at
$t-l,t$ on the finite cycle and hence in the limit. By polarization,
$$
 \frac{2(J_*-J)}{d^2}\ge D+2(p/d)^2W-(2p/d)g
                                +\mathbb E(x_+-y_0)^2 .         \tag{4}
$$

We use two estimates for the linear score,
$$
                    g\le\min\{.00375,.0988(D-F)\}.            \tag{5}
$$
Given the limiting laws, sample a central part with probabilities
$w_j$. Rotate its two coordinates by the conjugates of independent
unit draws from the neighboring atoms at $-,+$ respectively.
The ratio is still Haar in each rotated law. The distribution of
these laws is invariant under simultaneous squaring by §§2–3.
The expected real sum of their means minus one is $g$ by conditional
averaging. The first bound follows from §7 applied to their mixture.
For the second, apply
[the potential inequality (4)](paired-grid-sharp.md#2-a-potential-on-laws)
to each rotated law. Lift the ratio by four independent bits
initially and iterate without resampling. Over arbitrarily many
times the bounded potential telescopes, while the distribution of
the unlifted laws is stationary. Dropping the nonnegative stability
term and using (3) gives the second bound.

## 4. Variation between consecutive edges

Let $V_f=\mathbb E(f_e-f_{e'})^2$ on the consecutive bottom
edges of §3 with the same direction weights. Our bound is
$$
           (k/4)V_f\le .458 F+4.75 W_*,
                       \qquad k=.0743 .                        \tag{6}
$$
Choose the sign uniformly, and take the part shared by the two
edges at the middle vertex. Write $f_{e,j}$ for the difference
of the moduli on that part. Define
$$
 R=|f_e-f_{e,j}|+|f_{e'}-f_{e',j'}|,\qquad
 H=|f_{e,j}-f_{e',j'}|.
$$
Here $j,j'$ index the shared event within the respective edges.
By the $\sqrt2$-Lipschitz property of the difference of moduli,
$$
                     \mathbb E R^2\le (4d/m_*)F .             \tag{7}
$$
Indeed the squared sum costs at most four times the sum of the
two squared vector errors. Translate the edges to the same base.
The two terms use opposite endpoints of one edge, and each sign
has weight $1/2$ here and $m_*/(2d)$ in $F$.

On the shared event the exact cycle identity gives
$$
 (\overline{A_{e'}},\overline{B_{e'}})
                      =(A_e,B_e)\prod_{i\text{ detour}} B_i .
$$
For any fixed auxiliary units $\xi_i$, replacing the product
by $\prod_i\xi_i$ preserves both moduli of the means of
$(A_e,B_e)$. Consequently within the law
$$
          H\le2\sum_{i\text{ detour}}
             \mathbb E[|B_i-\xi_i|\mid E_\sigma(t)] .          \tag{8}
$$

### Pairing the uses of a detour edge

At fixed horizontal direction there are eight occurrences over
the two signs. Translate each detour edge to a fixed positive
edge of its direction, conjugating the auxiliary unit too if
the edge was reversed. These occurrences form four pairs with
disjoint events in each pair.

* For a horizontal edge from $x$ to $x+h$, pair the two top
  edges at fixed sign. The centers become $x-\sigma h'$ and
  $x+h-\sigma h'$. Each event requires the other's center inactive.
* For a vertical edge between $x$ and $x+h'$, fix its side of the
  rectangle, so its bottom endpoint is $t+\delta h$ with
  $\delta=\pm1$ fixed. Pair the two signs. The centers become
  $x-\delta h$ and $x+h'-\delta h$. Each is the other's top
  middle vertex, again giving disjoint events.

All translations use the same joint law on a finite patch, with
the distribution over bases invariant by §2. Each pair therefore
gives a union $S$ of mass $m_*$ inside the detour atom $Z_i=1$.
In (8) average the auxiliary unit for this pair over a fresh draw
from that atom **outside** $S$. This is permitted because the
bound holds for every fixed choice of units.

Use two independent draws within the whole detour atom. The integral
of their chord on $S\times S^c$ is at most half the full integral
by symmetry. In atom probability the mass of $S$ is $m_*/p<.065$.
Thus summing the two events with unnormalized probabilities, and
conditioning the second draw outside $S$, costs at most
$$
                  \frac{p}{2(1-m_*/p)}<.535p
$$
times the expected chord of the two unrestricted atom draws.

After averaging the base law the ratio $Z$ of these draws is
invariant under squaring. Its chord $x=|1-Z|$ satisfies
$\mathbb E x\le .8\mathbb E x^2$. Indeed put
$y=|1-Z^2|=x\sqrt{4-x^2}$ and $P_0(x)=x-.2x^2$.
Then $x+P_0(x)-P_0(y)\le.8x^2$ follows from
$$
       \frac{x}{2+\sqrt{4-x^2}}\le .2(1+x^2) .
$$
Use $\sqrt{4-x^2}\ge2-x$ and
$(4-x)(1+x^2)-5x=(2-x)(x^2-2x+2)\ge0$. Average to cancel
the potential. The mean squared chord of the atom draws within
each law equals $2(1-|m_i|^2)$.

In (8) the sign weight divided by the event probability is
$1/m_*$. The four pairs use each direction twice, irrespective
of the horizontal direction. We obtain
$$
              \mathbb E H\le
               \frac{2}{m_*}\cdot4\cdot.535p\cdot1.6 W_* .
$$
Finally $a=|f_e-f_{e'}|\le2$ and $a\le R+H$ imply
$a^2\le2R^2+2.4H$, since $2(1-t)_+^2+1.2t\ge1$ at $t=H/a$
for $a>0$. Combining with (7) proves (6), using
$$
         2kd/m_*<.458,\qquad
         .6k\cdot8\cdot.535p\cdot1.6/m_*<4.75 .
$$

For the stronger bounds we will adjust the two coefficients.
Suppose $\lambda\ge1$ and
$\mu\ge4(\lambda-\sqrt{\lambda(\lambda-1)})$. Then
$a^2\le\lambda R^2+\mu H$. In fact for $a>0$ it suffices to have
$\lambda(1-t)_+^2+\mu t/2\ge1$ for $t\ge0$. At the smallest
allowed $\mu$ this quadratic on $[0,1]$ has minimum
$\mu/2-\mu^2/(16\lambda)=1$, and the function increases
beyond one. Thus for any $k'>0$ we have
$$
    \frac{k'}4 V_f
       \le \frac{\lambda k'd}{m_*} F+
       \frac{\mu k'}4\cdot\frac{8\cdot.535p\cdot1.6}{m_*}W_* .
                                                               \tag{6a}
$$

## 5. Directed shifts and four successive doublings

Set
$$
 L_0=.1825,\qquad z=1.021,\qquad
 u=\min(x_0,y_0),\qquad v=\max(x_0,y_0).
$$
The directed shifts give
$$
 \mathbb E(x_+-y_0)^2+(k/4)V_f
           \ge k\mathbb E(v-u)^2-L_0\mathbb E(v+u-z)^2 .       \tag{9}
$$
To see this, first work on the finite cyclic intervals. The
conditional coordinates $x,y$ can be approximated by continuous
functions of the local laws. In their defining integrals multiply
the two edge phases by a continuous cutoff vanishing at ratio one
and equal to one outside a small neighborhood of one, then divide
by $d$, take moduli and clip to $[0,1]$. The approximation error in the limiting
laws tends uniformly to zero with the Haar mass of the neighborhood.
Thus inequalities for bounded continuous approximants pass to the
joint limit for all the translations in (9).

On a Fourier mode with angle $\theta$ per step $h_i$ the multiplier
is $K=\mathbb E_r\exp(\mathrm i(2r-j_i)\theta)$.
The squared mismatch has diagonal entries
$(1-\Re K)/2,(1+\Re K)/2$ on $x+y-z,x-y$ and off-diagonal
modulus $|\Im K|/2$. The variation in (9) adds
$(k/4)|\exp(\mathrm i\theta)-1|^2$ to the second diagonal.
For any limiting angle other than $0,\pi$ the geometric sum
tends to zero. At $\pi$ the variation alone covers the subtraction
of $k$. At zero every limiting multiplier is zero or
$K=\exp(3\mathrm i t)\sin(t)/t$ for a finite limit $t$ of
$N\theta$, using representatives near zero and the continuous
value at zero.

For this family the determinant condition is
$$
        (1-2k)(1+2L_0)+2(k+L_0)\Re K-|K|^2\ge0 .             \tag{10}
$$
At $|t|\ge2$ use $|K|\le1/2$. On $[0,2]$ the rational check
in §8 gives a lower bound $.0001$ at spacing $.01$.
The second derivative is bounded in absolute value by
$2(k+L_0)28/3+2/3<6$, since $K$ and $|K|^2$ are the
characteristic functions of a uniform variable on $[2,4]$ and
the difference of two independent copies. Linear interpolation
costs at most $6/(8\cdot10^4)$. The first diagonal after adding
$L_0$ is positive, so every limiting form is positive semidefinite.
Compactness and Parseval prove (9).

### Three sites in one direction

We can double both coefficients on the right of (9) at an
additive cost $\delta=2k/3$ and an increase in the variation
coefficient from $k/4$ to $k/3$. More precisely,
$$
 \mathbb E(x_+-y_0)^2+\frac{k}{3}V_f
   \ge 2k\mathbb E f^2-2L_0\mathbb E(x+y-z)^2-\delta .         \tag{10a}
$$
For reference zero the variation term can be omitted. We use
a spacing chosen so that the three sites have phase increments
close to $2\pi/3$ near the minimum of the relevant determinant.

Take $\tau=.94$, $\omega=2\pi/(3\tau)$ and
$j=\lfloor\omega N/2\rfloor$. In the finite cyclic argument use
the field $f=x-y$, which takes values in $[-1,1]$ by clipping.
For any $a_1,a_2,a_3$ in this interval one has
$$
             a_1a_2+a_2a_3+a_3a_1\ge-1
$$
by checking the vertices of the cube. Apply this at three sites
$s,s+n_1 h,s+(n_1+n_2)h$. For reference zero take
$n_1=n_2=2j$. For reference one take $n_1=2j+1$ and
$n_2=2j+\epsilon$ with $\epsilon$ a fair bit.
By averaging over the base and the bit and applying Parseval,
$$
 \begin{aligned}
   \sum_{\rm modes}T(\theta)|\widehat f|^2&\ge-1,\\
   T(\theta)&=\mathbb E\{\cos(n_1\theta)+\cos(n_2\theta)
                              +\cos((n_1+n_2)\theta)\}.
 \end{aligned}
$$
Thus it suffices on each mode to bound
$(2k+\delta T(\theta))|\widehat f|^2$ by the sum of the
mismatch form, $2L_0|\widehat{x+y-z}|^2$ and the variation
term of (10a), up to vanishing operator error. The three-site
test is used only for the finite approximants, so we do not
need additional joint laws at these displacements.

If $N\,\mathrm{dist}(\theta,\pi\mathbb Z)\to\infty$ the
lag multiplier tends to zero and $2k+\delta T\le4k<1/2$.
Otherwise pass to a subsequence with
$\theta=a\pi+(t+o(1))/N$ for a fixed integer $a$, taking
$t\ge0$ by symmetry. Write
$$
 K(t)=\exp(3\mathrm i t)\frac{\sin t}{t},\qquad
 R(t)=\Re K(t),\qquad b=2L_0=.365 .
$$
For a limiting lag multiplier $K'$ with real part $R'$,
completing the square in $\widehat{x+y-z}$ in the mismatch
form plus $b|\widehat{x+y-z}|^2$ gives the coefficient
$$
        \frac{1-|K'|^2+2b(1+R')}{2(1+2b-R')}                  \tag{10b}
$$
on $|\widehat f|^2$.

For $a$ even, and also for either parity at reference zero,
$K'=K(t)$ and $T$ tends to
$2\cos(\omega t)+\cos(2\omega t)$. The required coefficient
is then
$$
       k+2\delta(\cos(\omega t)+1/2)^2.
$$
We omit the variation on this branch. By (10b) the claim is
equivalent to
$$
 \begin{aligned}
 \mathcal G(t)&=(1-2k)(1+2b)+2(k+b)R(t)-|K(t)|^2\\
     &\ge4\delta(1+2b-R(t))(\cos(\omega t)+1/2)^2 .            \tag{10c}
 \end{aligned}
$$
We verify this below.

For $a$ odd at reference one, $K'=-K(t)$ and $T$ tends to
$-\cos(\omega t)$ because the fair bit cancels the other
two terms. The variation supplies $4k/3$, leaving
$\delta(1-\cos(\omega t))$ for (10b). For $0\le t\le.6$
one has $1-R(t)\ge2t^2$. Indeed when $\cos(3t)\ge0$ use
$1-\cos(3t)\ge4.5t^2-3.375t^4$, and otherwise $1-R(t)\ge1$.
Thus (10b) is at least $(1.46/5.46)t^2$, sufficient since
$\delta\omega^2/2<.124$. For $.6\le t\le\pi/2$ use $R(t)\le0$,
giving at least $.73/3.46>2\delta$. Beyond this the mismatch
alone supplies $(1-|K(t)|)/2\ge(1-2/\pi)/2>2\delta$.
These mode estimates give (10a) by compactness and Parseval
once we check (10c).

### Checking the three-site determinant

Put $w=t-\tau$. We use three elementary estimates.
$$
 \mathcal G(\tau)>.018,\qquad |\mathcal G'(\tau)|<.016,\qquad
 \mathcal G''(t)\ge 7.24-.14|w|-44.2w^2 .
$$
For the first two substitute
$$
 \begin{array}{ll}
 .807558<\sin(.94)<.807559,& .589788<\cos(.94)<.589789,\\
 .316077<\sin(2.82)<.316079,& -.948734<\cos(2.82)<-.948733 .
 \end{array}
$$
These follow from Taylor polynomials through degree 18 with
remainder at most $2.82^{19}/19!<4\cdot10^{-9}$. For the
derivative use $(\sin t/t)'=(\cos t-\sin t/t)/t$.

For the second derivative take independent uniform variables
$P_1,P_2$ on $[2,4]$. Then
$$
 \mathcal G''(t)=-2(k+b)\mathbb E[P_1^2\cos(tP_1)]
          +\mathbb E[(P_1-P_2)^2\cos(t(P_1-P_2))].
$$
The bounds $\cos x\le-1+(x-\pi)^2/2$ and $\cos x\ge1-x^2/2$
give
$$
 \mathcal G''(t)\ge
 2(k+b)\left(\frac{28}3-49.6t^2+30\pi t-\frac{14}3\pi^2\right)
              +\frac23-\frac8{15}t^2 .
$$
At $\tau$ this quadratic exceeds $7.26$ and its derivative
has absolute value below $.125$. Its quadratic coefficient
exceeds $-44.2$. This proves the stated bound.

For $|w|\le.49$ integrate twice to get
$$
 \mathcal G(t)\ge .018-.016|w|+
       (3.62-.024|w|-3.684w^2)w^2\ge2.72w^2 .
$$
The right side of (10c) is at most
$4\delta\cdot2.73\cdot2.23^2w^2\le2.70w^2$ since
$\omega\tau=2\pi/3$ and $2.22<\omega<2.23$.

For $0\le t\le.35$ use $R(t)\ge.48$, and for
$.35\le t\le.45$ use $R(t)\ge.21$ and $\cos(\omega t)\le.72$.
The bounds on $R(t)$ follow by evaluating
$(1-t^2/6)\cos(3t)$ at the right endpoints, using the
cosine lower Taylor bound through degree ten. In each case
substitution with $|K(t)|\le1$ proves (10c).

For $t\ge1.43$ the mismatch form alone supplies
$(1-1/t)/2$ on $|\widehat f|^2$. On $[1.43,2.1]$ one has
$-1\le\cos(\omega t)\le0$. On $[2.1,2.5]$ one has
$\cos(\omega t)\le.77$ since $2.5\omega<5.575$ and
$\cos(5.575)<.77$. Thus $k+2\delta(\cos(\omega t)+1/2)^2$
is below $.100$ and $.235$ in the two intervals, while the
available coefficient exceeds $.15$ and $.26$ respectively.
Beyond $2.5$ use $4k<.3$. This proves (10c).

### Eight orthogonal modes at a common time

Now use the whole Haar component on the central edge, before
partitioning it. Orient the two unit variables as $U,UZ$, with
means of moduli $v,u$ respectively, taking a fixed convention
on ties. Rotate them by constants so their means are nonnegative
real. Write $U=\exp(\mathrm i\theta)$, $Z=\exp(\mathrm i\phi)$
where $\phi$ is uniform modulo $2\pi$. Denote expectation within
this component by $\mathbb E_*$. Define
$$
 R_j=|\mathbb E_* U^{2^j}Z|^2+
                  |\mathbb E_* U^{2^j}\bar Z|^2,\qquad 1\le j\le4.
$$
Then
$$
                       \mathbb E\sum_{j=1}^4 R_j\le D .       \tag{11}
$$

Indeed start with the unrotated pair $P_1,P_1 W_1$, with $W_1$
Haar. After four squarings its two means are the coefficients at
frequencies $0,16$ in the convention $\mathbb E_* P_1^{16}W_1^n$.
The contribution $R_j$ from time $4-j$ uses the frequencies
$\pm2^{4-j}$ or $16\pm2^{4-j}$ according to the ordering chosen
then. Rotations do not affect the squared moduli. Each pair has
two-adic valuation exactly $4-j$, so these eight frequencies
are distinct and avoid $0,16$. Apply Bessel and then invariance
to move each of the expected contributions to time zero. This
proves (11) with the ordering free to change at each time.

The six rows of the verifier in §8 specify constants $M,c$ and
real vectors $a,b$ of length four obeying
$$
  \sum_{j=1}^4 2^j a_j=1,\qquad c\sum_{j=1}^4(a_j^2+b_j^2)\le2,
$$
and the pointwise bound
$$
 \begin{aligned}
 &\left(\cos\theta-1-\sum_j b_j(\cos(2^j\theta)-1)\right)^2\\
 &\qquad +\left(\sin\theta-\sum_j a_j\sin(2^j\theta)\right)^2
                          \le M^2(1-\cos\theta)^2 .             \tag{12}
 \end{aligned}
$$
Project the two residuals onto $(\cos\phi,-\sin\phi)$ and average
within the law. The error is at most $M(1-v)$. The constants drop
out by uniformity of $\phi$, and the other terms use the real parts
of $\mathbb E_* U^{2^j} Z$ and $\mathbb E_* U^{2^j}\bar Z$ with
coefficients $(b_j+a_j)/2,(b_j-a_j)/2$. Cauchy therefore gives
$$
        u\le M(1-v)+\sqrt{\frac1c\sum_{j=1}^4 R_j} .
$$
With the maximum taken pointwise over the six rows, (11) implies
$$
         H(u,v)=\max_{M,c} c\big(u-M(1-v)\big)_+^2,
                  \qquad \mathbb E H(u,v)\le D .             \tag{13}
$$

## 6. Conclusion

We have $u+v\le\mathbb E_*|1+Z|=4/\pi<1.274$. For
$0\le u\le v\le1$, $u+v\le1.274$, the rational check in §8 gives
$$
  .264(1-u^2-v^2)+.078H(u,v)
       +k(v-u)^2-L_0(v+u-z)^2\ge.0731 .                      \tag{14}
$$
The first two terms cost at most $.342 D$ in expectation by (13).

### Two primes

Take $0\le a\le1$ and interpolate (10a) with (9), putting
weight $a$ on (10a). Then
$$
 \mathbb E(x_+-y_0)^2+\frac{k'}4 V_f
 \ \ge\ (1+a)\{k\mathbb E f^2-L_0\mathbb E(x+y-z)^2\}-a\delta,
 \qquad k'=k(1+a/3).
$$
For (4) take weight $w=.342(1+a)$ on the constant in (5)
and $1-w$ on the linear bound. Since $2p\cdot .0988<d$
and $D\ge F$, we get
$$
 \begin{aligned}
 \frac{2(J_*-J)}{d^2}
 &\ge wD+(1-w)F+2(p/d)^2W+\mathbb E(x_+-y_0)^2
                      -w(2p/d)\cdot.00375\\
 &\ge (1+a)\cdot.0731-a\delta-w(2p/d)\cdot.00375\\
 &\qquad +(1-w)F+2(p/d)^2W-\frac{k'}4 V_f .
 \end{aligned}
$$
The second line uses (14) multiplied by $1+a$ and the bound
on $\mathbb E H$ in (13).

Use (6a) with the following choices. The last two columns
give strict upper bounds on the coefficients of $F,W_*$ in
(6a), respectively.

| $a$ | Minimum of $\beta,1-\beta$ at least | $\lambda$ | $\mu$ | $F$ | $W_*$ |
|---:|---:|---:|---:|---:|---:|
| $1$ | $.09$ | $1.03$ | $3.42$ | $.314$ | $9.021$ |
| $1/3$ | $.05$ | $2.10$ | $2.322$ | $.533$ | $5.104$ |

For example use $m_*>.05369$, $.83498887<p<.83498888$
in $\lambda k'd/m_*$ and $2\mu k'\cdot.535p\cdot1.6/m_*$.
In each row the condition on $\mu$ follows by squaring
$\lambda-\mu/4\le\sqrt{\lambda(\lambda-1)}$.
Both coefficients are covered since $1-w$ is $.316$ and
$.544$, respectively, and
$$
 2(p/d)^2W\ge4\min(\beta,1-\beta)(p/d)^2W_*
$$
with coefficients exceeding $9.218$ and $5.121$.
Consequently
$$
    J\le J_*-\frac{d^2}2\left((1+a)\cdot.0731-a\delta\right)
                      +wpd\cdot.00375 .                       \tag{14a}
$$
Using $J_*<.848603209$ and the same bounds for $p$ gives
upper bounds below $.84764057$ and $.84773667$, respectively.
This proves (1) on every subsequence.

### One prime with a mixture of references

Choose the reference at random with first-reference probability
$\alpha$, independently of $t,r$. Use the same smoothing,
taking a second legal prime if desired, and keep the full Haar
component as a single part in (3)–(5), so $F=0$.
For the lag estimates only the odd resonance changes. Its
multiplier now tends to $(2\alpha-1)K(t)$.

At $\alpha=k$ we can omit the variation term in (9).
Indeed the modulus at the odd resonance is at most $1-2k$,
so the mismatch alone dominates $k|\widehat f|^2$ there.
This gives (14a) with $a=0$, hence an upper bound below
$.847785$.

At $\alpha=4k/3$ we can omit the variation in (10a) as well.
Use the reference-one spacing for the three-site test and set
$\lambda=1-8k/3$. For $K'=-\lambda K(t)$, (10b) satisfies
$$
 \frac{1-\lambda^2|K(t)|^2+2b(1-\lambda R(t))}
      {2(1+2b+\lambda R(t))}
 \ \ge\ \frac{4k}{3}+
  \frac{\lambda(2b+1-\lambda)(1-R(t))}{2(1+2b+\lambda)} .
$$
Indeed subtract $(1-\lambda)/2=4k/3$, use $|K(t)|\le1$
and bound the remaining denominator from above. The
coefficient of $1-R(t)$ exceeds $.14$. For $0\le t\le.6$
use $1-R(t)\ge2t^2$, and for $.6\le t\le\pi/2$ use
$1-R(t)\ge1$. Either pays $\delta(1-\cos(\omega t))$ on
top of $4k/3$. For $t\ge\pi/2$ the mismatch alone supplies
$(1-2\lambda/\pi)/2>4k/3+2\delta$. This proves (10a) without
variation and gives (14a) with $a=1$.

At reference zero alone (10a) already holds without variation.
The upper bounds for $\alpha=k,4k/3,1$ thus extend by linear
interpolation, since the signed mean is affine in $\alpha$.
In particular $\alpha=10k/9$ uses weight $1/3$ on $4k/3$ and
$2/3$ on $k$, giving (14a) with $a=1/3$. These thresholds
imply the three intervals of §1.

## 7. The linear bound for Haar ratios

In the mixture of the rotated laws used for (5), write the two
phases as $e(x-w),e(x)$. The joint law of $(w,x)$ is invariant
under doubling and $w$ is Haar. Put
$$
 D_0(x)=1-\cos(2\pi x),\qquad
 C(w,x)=D_0(x)+D_0(w-x)-D_0(w).
$$
Then $g=-\mathbb E C(w,x)$. Take $u=w,v=128x$ on this initial
law. For any bounded periodic potential $H_0$, invariance gives
$$
 -g=\mathbb E\big[C(128u,v)+H_0(u,v)-H_0(2u,2v)\big] .       \tag{15}
$$

Use $R=256$, $M_0=128R$, $S_0=2^{30}$. On the torus in
$(u,v)$ interpolate an integer table of $M_0$ rows and $R$
columns divided by $S_0$. Use triangles with diagonal of constant
$128u-v$. On the refined grid with both sizes doubled, the two
potential terms are affine on every triangle. At each fine row
take the minimum over the columns of the expression in (15).
The linear interpolant of these minima bounds the triangular
interpolant from below, and integrates to the mean of the minima
because $u$ is uniform.

Only the first two $D_0$ terms in $C$ need interpolation error.
The last term and its interpolant both integrate to one by
uniformity. Each of $v,128u-v$ rounds to adjacent grid values
with spacing $1/(2R)$ under barycentric interpolation. The
rounding variance is at most $1/(16R^2)$, so Taylor's inequality
bounds the total error by $\pi^2/(4R^2)$.

The function `verify_haar` in §8 constructs the table by thirty
rounds of taking minima over the two preimages in each coordinate,
subtracting a row constant after the first minimization, and
interpolating back to the original mesh. Only the final table
enters the verification. In table units the sum of the $2M_0$
fine row minima is $-261001668060$. Each $D_0$ value costs less
than two units by the degree-24 cosine polynomial on the half
circle, the enclosure $3.1415926535<\pi<3.1415926536$ and
rounding toward zero. The potential midpoint averages are
floored with error less than one unit. The checked bound
$|H_0|<100$ keeps the array operations and row sums within
signed 64-bit range. Thus
$$
     g\le\frac{261001668060}{2M_0 S_0}+\frac8{S_0}
                      +\frac{\pi^2}{4R^2}<.00375 .
$$

## 8. Reproducing the certificates

Run both commands from the repository root with Python 3 and NumPy.
The [first script](experiments/paired_grid_sharp.py) verifies the
[potential inequality](paired-grid-sharp.md#4-rational-certificate)
used in (5). The [second](experiments/paired_intact_two_primes.py)
checks the additional estimates in this proof.

```sh
python3 -B experiments/paired_grid_sharp.py
python3 -B experiments/paired_intact_two_primes.py
```

The scalar checks start with the rational enclosures for $J_*$
in the shared code. These imply $.83498887<p<.83498888$ and
$.95591696<s<.95591698$. The second script checks the bounds
in §§3–4 through (6), the case $a=0$ of (14a), the grid of §7
and the three checks below. The three-site estimate (10a)
and the two rows in §6 use only the algebra there and these
enclosures. For (10), the mesh test uses
the degree-40 Taylor polynomials for cosine and sinc. Both errors
are below $6^{42}/42!<10^{-14}$ and six times this error suffices
for the determinant expression.

The six tuples in `ROWS` give $M,c,a,b$ in units of
$.001,.01,.00005,.00005$ respectively. For (12) take
$x=\cos\theta$, $T=\cos(2^j\theta)$ and
$U=\sin(2^j\theta)/\sin\theta$, the latter extended by continuity.
Generate the two polynomials starting at $x,1$ by the recursion
$(T,U)\mapsto(2T^2-1,2TU)$. After factoring $\sin\theta$ out
of the second residual, both residual polynomials are divisible
by $1-x$. Divide it out and use $\sin^2\theta=1-x^2$ after
squaring. The verifier checks that the upper bound minus the
left side after this division has nonnegative Bernstein
coefficients on every interval $[i/128,(i+1)/128]$ in $[-1,1]$.
Indeed after affine substitution to $[0,1]$ the degree-$n$
Bernstein coefficient of $x^j$ at index $k$ is
$\binom{k}{j}/\binom nj$ for $k\ge j$ and zero otherwise.
The basis functions are nonnegative and sum to one.

For (14) put $r=u+1-v\in[0,1]$, $t=(1-v)/r$ for $r>0$, so
$u=(1-t)r$, $v=1-tr$. The value at $r=0$ is the common
constant term. On each interval $t\in[t_0,b]$ of length
$1/5000$, the constraint on $u+v$ implies
$$
                r\le R=\frac{.274}{\max(1-2b,.274)} .
$$
For the coefficient of $r^2$ in $H$ take the lower bound
$\max_{M,c} c(1-b(1+M))_+^2$. The remaining coefficients of
the quadratic in $r$ are bounded term by term using the endpoints
of the $t$ interval. The verifier checks both endpoints $0,R$
and any interior minimum of the resulting lower quadratic.
The two runs pass the original near and far checks, the scalar
and Haar estimates, the lag mesh, all six residual polynomials
and all 5,000 intervals for (14).
