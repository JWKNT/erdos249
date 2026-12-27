# Intact row means on fresh scan windows across a prime cutoff

For every large prime $p$, consider the two short windows of
integer scales immediately below and above $2^{10p-1}$.
For each strict pair legal throughout, one window gives an
endpoint average below **$.84330$** at every scale in it.
There is also a single window giving **$.84318$** for all but
boundedly many distinct gaps of a large family of strict pairs.
The original positions, odd pairing, strict return and legality
of the columns hold throughout both windows.

These bounds apply to the larger of the two reference scores.
They allow taking a complex modulus on **each row** after
averaging over starts. The corresponding bounds with a new
choice of reference on every row are $.84344$ and $.84332$.
The [single-scale cycle bound](paired-intact-step-cycles.md)
has a different range of scales. Here the change in the prime
cutoff is used to obtain a stronger estimate.

The two scans share a complete phase after affine cancellation.
Their true omitted phases also agree in mean distance up to
$o(1)$. The stride acquires a factor $p$. Near a
resonance of the larger stride, the frequency at the smaller
one can lie near a nonzero fraction $j/p$. Equidistribution
of the actual step primes then gives a loss from the two
endpoints at distance one step. This argument works even
when the gaps selected on opposite sides are disjoint.

## 1. Trials and bounds

Use the [disjoint lists](paired-disjoint.md#1-the-statistic).
Put $m=10p$, $X_0=2^{m-1}$ and $\xi=10^{-10}$. The two
windows, indexed by $s=-,+$, consist of all integers in
$$
 \mathcal X_-=[(1-\xi)X_0,X_0),\qquad
 \mathcal X_+=[X_0,(1+\xi)X_0].
$$
Write $m_-=m-1$, $m_+=m$. For $X\in\mathcal X_s$ use
$$
 \begin{gathered}
 P_s=m_s/10,\qquad \Pi_s=\prod_{q\le P_s,\ q\ {\rm prime}}q,\qquad
 H_s=2\Pi_s,\qquad M_s=m_s^3,\qquad H_+=pH_-,\\
 N_X=\lfloor X^{.8}\rfloor,\qquad
 L_X=\left\lfloor\log_2\frac{X}{m_s\exp(\sqrt{\ln m_s}/4)}
                                                        \right\rfloor .
 \end{gathered}
$$
The consecutive interval $I_X$ consists of $3n-3+j$ for
$4\mid n$, $.852X\le n\le .878X$ and $0\le j\le11$.
A common strict pair is a [strict return](paired-one.md#1-the-test)
legal throughout the windows, with gap $G=3g$, $4\mid g$,
$\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)\mid g$
and $m_s^{1.08}\le G\le .075X$ at every scale in them.
A step prime $\ell$ is legal on side $s$ if
$M_s\le\ell\le2M_s$ and $\ell\nmid G+j$ for $|j|\le3m_s$.
Write $h=\ell H_s$ for the physical step.

With $e(z)=\exp(2\pi\mathrm i z)$, $\Delta_b f(t)=f(t+b)-f(t)$,
write, suppressing $s$,
$$
 \begin{gathered}
 V(x)=\sum_{\substack{1<d<x,\ d\mid x\\(x/d,\Pi_s)=1}}\varphi(d),
 \qquad B_k(t)=\sum_{j=1}^k2^{-j}V(t+j),\\
 D_k=\Delta_h\Delta_G B_k,\qquad
 A_i(t,r)=D_{L_X}(t+2rh)-D_{m_s}(t+ih),
 \end{gathered}
$$
where $i=0,1$, $N_X\le r<2N_X$. The averages in $t,r$ are
uniform on $I_X$ and this row interval. The basic row score is
$$
                         C_i(r)=|\mathbb E_t e(A_i(t,r))|.
$$
For each prime and gap form either
$$
 \begin{aligned}
 B_s(G,\ell)&=\max_{X\in\mathcal X_s}\max_i\mathbb E_r C_i(r),
                         &&\text{fixed reference},\\
 R_s(G,\ell)&=\max_{X\in\mathcal X_s}\mathbb E_r\max_i C_i(r),
                         &&\text{row choice}.
 \end{aligned}
$$
The maximum over scales is taken **before** the average over
primes. Both scores bound the corresponding moduli taken
after the row average, by the triangle inequality.

At each endpoint use the legal primes in
$$
   [M_s,(1+\epsilon)M_s],\qquad [(2-\epsilon)M_s,2M_s],
   \qquad 1/\ln M_s\le\epsilon\le10^{-5}.
$$
Any fixed positive widths at most $10^{-5}$ are therefore
allowed eventually. The widths may be prescribed separately
on the two sides and at the two ends. Write $\mathcal E_s(G)$
for $2/3$ of the mean score at the lower end plus $1/3$ of
the mean score at the upper end.

**Theorem.** At all sufficiently large $p$, with fixed reference,
$$
 \boxed{\displaystyle
    .374\mathcal E_-(G)+.626\mathcal E_+(G)<.84330}
                                                               \tag{1}
$$
for each common gap. In any family of common strict gaps with
$G=o(X_0)$ uniformly, there is one side $s$ for which
$$
 \boxed{\displaystyle \mathcal E_s(G)<.84318}
                                                               \tag{2}
$$
outside boundedly many numerical gaps. With row choice the
weights in (1) become $.416,.584$ and the two bounds become
$.84344,.84332$. The side in (2) may depend on $p$, the family
and the score. In particular the bounds apply on a whole
window, including all its integer scales. A bound on an
endpoint average gives the same bound at one endpoint.

Both (1) and (2) still allow the rational prediction
$\rho=\exp(-1/(8\ln 2))=.83498887288\ldots$ of
[Poisson §1](paired-poisson.md#1-statements). Indeed for
rational $\sum_{n\ge1}2^{-n}\varphi(n)$ the complete product
in §2 is eventually one, since the order of $8$ modulo the
odd denominator divides $g$ for all large $p$. The four
remote omitted units then give $\rho+o(1)$ in each row by
the joint law in §3.

### Additional scores and order statistics

The theorem holds separately for either of these replacements
of the row score.

* At any common fixed integer $k\ne0$, take
  $\sup_F|\mathbb E_t e(k A_i(t,r)+F(t))|$. For a fixed degree
  bound, $F$ may be an arbitrary real polynomial separately on
  each residue class modulo $h$, with choices allowed to depend
  on the row, reference, scale, prime and gap.
* At the original first harmonic use the signed score
  $$
   \mathbb E_t\big[\cos(2\pi A_i)+
       .0916\,\rho^{-2}1_{E_i}(1-\cos(2\pi Y_i))\big],           \tag{3}
  $$
  where $Y_i=D_\infty(t+2rh)-D_\infty(t+ih)$.
  The event $E_i$ requires
  $\|(B_{L_X}-B_\infty)(v)\|\le10^{-7}$ at every
  $v\in t+\{ih,2rh\}+\{0,h\}+\{0,G\}$, with $\|\cdot\|$
  distance to the nearest integer.

Here is the stronger form we prove. A rank means the $K$th
largest value, for a sufficiently large fixed $K$ independent
of $p$ and $G$, with $k$ and the degree bound fixed when
using twists. Endpoint ranks retain the weights $2/3,1/3$
on the two ranks. Full means and full ranks use the entire
legal prime range. The last row on the lower side maximizes
the mean over all subintervals of length at least $M_-/\ln M_-$.
Use the indicated statistic on each side, denoted by $T_s(G)$.

| Lower side | Upper side | Reference | $\alpha$ | Every gap | Common side |
|---|---|---|---:|---:|---:|
| Endpoint means | Endpoint ranks | Fixed | .374 | .84330 | .84318 |
| Endpoint means | Endpoint ranks | Row | .416 | .84344 | .84332 |
| Endpoint ranks | Endpoint ranks | Fixed | .500 | .84372 | .84360 |
| Endpoint ranks | Endpoint ranks | Row | .564 | .84396 | .84384 |
| Full mean | Full mean | Fixed | .404 | .84410 | .84397 |
| Full mean | Full mean | Row | .438 | .84426 | .84414 |
| Largest interval mean | Full rank | Fixed | .416 | .84452 | .84440 |

For each common gap, $\alpha T_-(G)+(1-\alpha)T_+(G)$ lies
strictly below the every-gap bound. For the common-side
column take the $K$th largest $T_s(G)$ over distinct gaps
on each side of a family as in (2), when it has at least $K$
members. Their weighted mean lies strictly below the stated
bound. Thus on one side fewer than $K$ gaps can reach that
bound. The proof allows replacing ranks by means as well.
In particular the first two rows imply (1)–(2).

### Supply of common fresh positions

Use the construction of [Fixed linear §§2–6](paired-intact-fixed-linear.md#2-the-constrained-count-in-the-fixed-walk-construction)
at the first cell of the upper bit length. Its supply of
$X_0^{1+o(1)}$ strict pairs is unconditional. The centers
$n_0>v_0$ are in $[2.45X_0,2.65X_0]$. The modulus
$$
   12\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln((m+1)\ln2)}\rfloor)
$$
divides the gaps and suffices in both windows. The gaps have
size $\asymp X_0/(\ln\ln X_0)^a$ there for a fixed $a>0$,
so they satisfy the size conditions.

The depth $K_0\in[1.01X_0,1.02X_0]$ gives odd pairing at
the positions $+(n_0-1-K_0)$ and $-(v_0-1-K_0)$, and the
strict drop and recovery refer to the three original depths.
The positions have magnitudes between $1.43X_0-1$ and
$1.64X_0-1$. For a trial at scan index $n$, including the
progression translates, the depth is $D=K_0+3n+2-v_0$.
Since $N_X h=o(X_0)$, we have $.91X_0\le D\le1.211X_0$
for all large $p$, including on the lower window. The two
positions therefore remain in $[D+3,2D+2]$ throughout.
The original depths and visibility bounds also have fixed
slack on the two windows. These are the same physical columns
at all the scales in use.

By [Fixed linear (2)](paired-intact-fixed-linear.md#a-sumset-of-normalized-gaps)
a fixed positive fraction of these pairs cannot be supported
on boundedly many gaps, since the bounded-fold sumset of their
normalized gaps has size tending to infinity. Thus the
exceptions in (2) have vanishing proportion even counting
pairs with multiplicities. The estimates below only use the
stated gap conditions.

## 2. A common phase at the two cutoffs

In proving the stronger form suppose there are counterexamples
along a sequence $p\to\infty$. If no fixed $K$ works we may
take $K\to\infty$, choosing the primes uniformly among the
largest $K$ whenever a rank occurs. For the common-side
assertion choose uniformly among the largest $K$ distinct
gaps **on each side separately**. Each such choice only
increases the mean being bounded. Use the prescribed side
weights $\alpha,1-\alpha$ and any indicated interval means.
For fixed $G$ the product of the $G+j$ shows that at most
$O(m^2)$ primes are excluded by legality. The prime number theorem
with the [remainder used in Poisson §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
gives $\gg M_s/\ln^2 M_s$ primes even in the shortest prescribed
interval. In particular conditional on the side and gap, the
maximum probability of a prime tends uniformly to zero. For
the common-side assertion the maximum gap mass on each side
also tends to zero.

Fix near-maximizing choices in the scores, with errors $o(1)$.
On either side we may average temporarily on $I=I_{X_0}$ and
$N\le r<2N$, $N=\lfloor X_0^{.8}\rfloor$. Indeed the ends of
$I_X$ are $2.556X+O(1)$ and $2.634X+O(1)$. The symmetric
difference divided by $|I|$ is at most $67\xi+o(1)$, and
the row ranges cost at most $4\xi+o(1)$ on the same relative
basis. Extend the choices arbitrarily to new rows and retain
the same polynomials on the changed start interval. Then
the total cost is below $2\cdot10^{-8}+o(1)$ by boundedness
of each score by $1.27$.

Put $S_\varphi=\sum_{n\ge1}2^{-n}\varphi(n)$. Use the fields
$$
 f(t)=e(-2^t S_\varphi),\qquad
 w(t)=e(B_{L_{X_0}}(t)-B_\infty(t))
$$
with the **upper** cutoff in $w$. The complete products on
both sides use $f$ exactly. In fact the identity
$V(x)=xF_{P_s}(x)-\mathbf1_{(x,\Pi_s)=1}-\varphi(x)$ from
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
has its first two terms affine along the progression of step
$h$ at each slot, where $F_{P_s}$ is the small-prime product.
Their first differences cancel between the two arms of
the comparison. Dropping the integral prefix in the totient
series gives $f$. The error at the reference from replacing
$m_s$ by $\infty$ is $O(1/\ln m)$ by that same section.

The omitted units on both sides can use $w$ with $o(1)$ mean
error, uniformly on all translated scan intervals in use.

1. There are boundedly many possible short lengths, within
   $O(1)$ of $L_{X_0}$. At each individual entering slot
   the scaled contribution tends to zero in probability by
   [Poisson §§2,5](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists).
   Indeed, putting $B=\ln m$, the argument times its weight
   is $O(m\exp(\sqrt B/4))$. The chance of any divisor prime
   between $P_s$ and $m\exp(\sqrt B)$ is $O(B^{-1/2})$ by
   summing reciprocals and interval rounding errors. Larger
   primes cost $o(1)$ in mean by summing reciprocal squares.
2. The two divisor tables differ only at multiples of $p$.
   Among the first $\lceil4\ln m\rceil$ omitted positions
   the probability of any such multiple is $O(\ln m/p)$.
   The rest costs $o(1)$ uniformly by the geometric weights.

In particular for fixed $j\ge0$ we have
$w(t+j)=w(t)^{2^j}+o(1)$ in mean distance by the same entering
estimate, while $f$ doubles exactly. The quiet indicators in
(3) are also unaffected in mean by these replacements, since
the limiting law in §3 has no boundary mass at the cutoff.

## 3. Projection onto common conditional means

We describe the argument in detail because the maximizing
scales, primes, references and twists can depend on the
gap. The gaps themselves may have quite different distributions
on the two sides.

### Joint law at separated sites

Put $q_0=\rho^{1/4}$ and let
$\nu=q_0\delta_1+(1-q_0)d\theta$, where $d\theta$ is Haar
probability on the circle. For any fixed number of translates
$t+v$ separated by at least $10\ln m$ and with all arguments
between $X_0$ and $4X_0$, the joint law of the $w(t+v)$
for $t\in I$ tends to the product of copies of $\nu$. The
same holds on **each residue class** modulo
$$
                 D_*=H_+\prod_{\ell\in\mathcal L}\ell,
$$
where $\mathcal L$ consists of a bounded number of distinct
step primes from either side. All statements are uniform for
fixed counts and fixed tests.

Here are the details of the reduction to
[Poisson §§2–4](paired-poisson.md#2-reduction-to-individual-large-primes).
Test a fixed joint character, omitting coordinates with zero
exponent. Each remaining site is one arm in that proof, with
its own fixed nonzero integer exponent. There are
$|I|/D_*+O(1)$ progression indices and
$D_*=X_0^{.1/\ln 2+o(1)}$. Split into intervals of
$\lfloor X_0^{.2}\rfloor$ indices, losing a negligible
remainder. On each such interval the small-prime factors
$F_{P_+}$ are constant at each slot. Freeze the physical
argument divided by $X_0$ at the first index, with variation
$O(D_* X_0^{-.8})$. As in Poisson (5), even after multiplying
by $O(m\exp(\sqrt{\ln m}/4)\ln m)$ this tends to zero.
The subtracted indicator in the divisor identity costs
$O(2^{-L_{X_0}})$ per site. The extra stride primes are
$\asymp m^3$, above the retained range, with reciprocal
cost $O(m^{-3})$ in Poisson (4).

For $B=\ln m$ one needs only $O(\sqrt B)$ slots per site
and primes up to $m\exp(2\sqrt B)$ for fixed characters.
There are $O(\sqrt B)$ distinct differences of arguments
between labels, all nonzero by the separation. Their product
in absolute value has logarithm $O(m\sqrt B)$. Thus the
discard of primes dividing differences and the Chinese
remainder estimate in Poisson §3 still apply with constants
depending on the fixed number of sites. The computation
in §4 gives one quarter of the exponent in Poisson (9)
for each site, tending to $1/(32\ln 2)$, since each frozen
coefficient is between a positive constant times $1/B$ and
a constant. This yields a factor $q_0$ per nonzero exponent.
The product law follows by Fourier approximation.

We also need a cancellation statement. Multiply bounded
continuous functions of the individual coordinates, with
at least one factor of $\nu$-mean zero. The mean of the
product against any polynomial phase in the progression
index, of bounded degree, tends uniformly to zero. Prove
this by induction on the degree, starting with the product
law. Apply van der Corput with any fixed large number $L_0$
of consecutive shifts of the progression. Each ordered pair
of old translates forbids at most one shift difference for
separation of the doubled list, since $D_*>20\ln m$.
At all other differences there is still a centered factor
and the polynomial degree has dropped. This bounds the
squared mean by $O(1/L_0)+o(1)$ with the constant depending
only on the fixed test. Let $L_0$ grow. In particular this
works with a different polynomial on every residue.

### Four or eight sites

Translate the start by $ih$, so the reference is at $t$ and
the remote comparison begins at $t+b$, $b=(2r-i)h$. For the
every-gap assertion take $a=2$ and use the fields
$$
    F(t)=f(t+G)/f(t),\qquad W(t)=w(t+G)/w(t),\qquad
    \mathbf w(t)=(w(t),w(t+G)).
$$
Form them **before** taking cyclic extensions from $I$, so
no smallness of $G/X_0$ is needed. For the common-side
assertion take $a=4$ and use $F=f$, $W=w$, $\mathbf w=(w)$.
The $2a$ sites are
$$
 t+\mathcal D,\quad t+b+\mathcal D,\qquad
 \mathcal D=
 \begin{cases}
 \{0,h\},&a=2,\\
 \{0,h\}+\{0,G\},&a=4 .
 \end{cases}                                                   \tag{4}
$$
All offsets used in (4) are $o(X_0)$, and the sites are
distinct, by legality. We may work on the cyclic interval
$I$ at cost $o(1)$, discarding the ends whenever we return to
ordinary translates. Use $F$ on the reference sites and
$FW$ on the remote sites, with the conjugations specified
by the differences. This gives the product for $e(A_i)$
up to the errors in §2. For $e(Y_i)$ use $F$ throughout.

Fix $J$. Translating the original start by $j$ before
averaging, for $0\le j<J$, replaces the product for
$e(kA_i)$ by its $2^j$th power up to $o(1)$ in mean, by §2.
Advance the twist argument by $j$ as well, retaining the
same polynomial condition after recentering. In (3) test
each raw coordinate of $\mathbf w^{2^j}$ for the cutoff
and use the $2^j$th powers of the complete units. The joint
law above justifies the changes at all boundaries.

### A finite partition

Call $\tau$ a trial, consisting of the side, gap, prime,
row and all chosen data. The row is uniform on the fixed
row interval conditional on the side, gap and prime. In
particular the reference may depend on this row but does
not depend on $t$. Write $d_v(\tau)$ for the $2a$ offsets
in (4), in fixed roles. We have a fixed finite list of
products of the form
$$
   c_\tau(t)\prod_{v=1}^{2a} F_v(t+d_v(\tau)),                  \tag{5}
$$
where the $F_v$ are bounded by one and are common functions
of $F,\mathbf w$. They include powers, conjugates, cutoff
indicators and products with those indicators as needed.
The multiplier $c_\tau$ is a phase polynomial on each
residue modulo $h$, or one. As a function on $I$ it is
extended cyclically too.

Given $\delta>0$ there is a single partition of $I$ into
boundedly many cells such that replacing each $F_v$ by
its conditional mean on the partition changes each product
mean by at most $\delta$ in average absolute value over
$\tau$. The bound on the number of cells depends only on
the list size and $\delta$. To see this, start with one
cell and sum the squared $L^2$ norms of the projections of
all listed functions. If a test fails, telescope its product
and choose scalar phases per trial to remove the modulus.
Translating a distinguished factor to the origin gives a
residual (the factor minus its conditional mean) with
correlation at least $\delta/(2a)$ in modulus against
$$
 Q(t)=\mathbb E_\tau c'_\tau(t)
             \prod_{v\ne v_0} F'_v(t+d_v(\tau)-d_{v_0}(\tau)).
                                                                    \tag{6}
$$
Here each neighbor is one of the old factors or projections,
possibly conjugated. The new multiplier includes the scalar
phase and the translated polynomial. Refine by a square mesh
on $Q$ of diameter at most $\delta/(4a)$. The new projections
raise the energy by at least $(\delta/(4a))^2$, by
Cauchy–Schwarz against the mesh approximation. This iteration
stops in boundedly many steps. For each mesh choose its
translation so the proportion within distance $\epsilon$
of its lines is $O_\delta(\sqrt\epsilon)$ for every
$\epsilon>0$. Indeed averaging over translations bounds the
mean inverse square root of the distance by a constant
depending only on the mesh size.

### The raw law inside cells

We claim that the conditional law of $\mathbf w$ on the
cell of a uniform $t$ converges weakly in probability to
$\nu^{\otimes(4/a)}$. This concerns the raw coordinates even
when $a=2$. For each fixed character of $\mathbf w$ let
$Z(t)$ be that character minus its mean in the stated law.
It suffices to show that $Z$ has $o(1)$ correlation with
every product of any fixed number $s_1$ of factors (6) and
their conjugates. Indeed the mesh indicators can first be
smoothed at fixed distance from their boundaries, then
approximated by polynomials in the real and imaginary parts.
The uniform boundary bound makes the error arbitrarily small.
The polynomial approximation can be uniform over translations
of the meshes by compactness. There are boundedly many cells,
so summing the absolute character errors with cell-mass
weights proves the claim by Fourier approximation. With no
factors the assertion follows from the joint law above.

For the product of $s_1\ge1$ factors sample $L$ independent
trials in each of $s_1$ independent blocks, using the role
$v_0$ of the corresponding factor. Put $b_0=2a-1$. A label
chooses one zero position in each block and at every other
position one of the $b_0$ neighbor displacements
$d_v-d_{v_0}$. Let $u_\lambda$ be their sum for label
$\lambda$. Translate the whole expression by $u_\lambda$,
using the trial at the zero of each block for the corresponding
factor (6). Those trials are independent of the translation.
Thus the desired correlation equals the expectation of the
average of these expressions over all labels. There are
$$
              E=(L b_0^{L-1})^{s_1}
$$
labels. For a fixed block and neighbor role, filling its zero
by that role shows that the neighbor is evaluated at no more
than
$$
              R=b_0 E/L
$$
different translates of $t$.

For fixed $L,s_1$ the distinct labels give distinct sums
with probability $1-o(1)$. Condition on all trials except
one at a position where the two labels differ. The difference
from that position is a nonzero formal linear combination
of $b,h$ and, when $a=4$, $G$. A nonzero coefficient of
$b$ gives probability $O(1/N)$ for any prescribed value,
even with the row choice, by considering each $i$.
Otherwise a nonzero coefficient of $h$ is handled by prime
diffuseness conditional on the gap, and a term involving
$G$ alone by gap diffuseness. For $a=2$ the same argument
gives distinctness even after appending either $0$ or the
single fixed $G$ to each sum. These sums are all multiples
of the prime product through
$\lfloor\sqrt{\ln\ln((1-\xi)X_0)}\rfloor$, which by the prime
number theorem exceeds $10\ln m$ for all sufficiently large
$m$. We have the separation needed for the raw coordinates.
The number of translates is fixed at this stage, so all
cyclic wraps in the test can be discarded at cost $o(1)$.

Fix such a good sample. Each label contributes
$Z(t+u_\lambda)$ times the polynomial multipliers and
$s_1 b_0$ neighbor values. The latter can be arbitrary bounded
functions, including projections determined by earlier
refinements. Expand them into real and imaginary parts at
cost $2^{s_1 b_0}$. For each resulting sum bound its modulus
pointwise by the maximum obtained by replacing neighbor
components by signs, one sign for each role and translated
argument. This follows by convexity in each entry, as each
term uses one entry per role. There are at most
$2^{s_1 b_0 R}$ choices.

For fixed signs take the $2R$th moment in $t$ of the
unnormalized sum. Every term with a singleton label is
$o(1)$ by the polynomial cancellation above, taking for
$\mathcal L$ all distinct step primes in the sample.
Indeed all periods $h$ divide $D_*$ and expansion at other
labels gives bounded continuous functions of their raw
coordinates. At the singleton, the centered character is
a sum of products each having a centered coordinate, by
expanding around the individual coordinate means.
All remaining terms use at most $R$ labels and contribute
at most
$$
                   2^{2R}\binom ER R^{2R}
$$
in total for $L\ge b_0$. Sum the moment bound over the sign
choices, take the $2R$th root and divide by $E$. Including
the real and imaginary expansion this is
$O_{s_1}(\sqrt{R/E})+o(1)$ by $\binom ER\le(eE/R)^R$.
Let $L$ grow after the scale limit. This proves the claimed
correlations.

Consequently we can replace the joint conditional laws of
$(F,\mathbf w)$ by laws with the **exact** prescribed raw
marginal at negligible cost. For instance, couple the raw
marginal on each cell to the prescribed one with minimum
mean distance, retaining the old conditional $F$ given the
old raw coordinates. The average coupling distance tends to
zero by compactness and the preceding convergence. The finite
list of powers and cutoff tests is unchanged in mean up to
$o(1)$ since the target marginal has no mass at their
boundaries. Cyclic translations preserve the uniform measure,
so telescoping gives the same error on the projected products.

## 4. The atom and the remaining fields

In the adjusted law at a site the ratio $W^k$ has distribution
$u\delta_1+(1-u)d\theta$ with $u=\rho^{1/a}$. Its atom
corresponds exactly to having all underlying raw coordinates
at their atoms up to null sets. At each site draw independently
$\zeta$ from the conditional law of $F^k$ on this atom.
Replace $F^k$ there by the deterministic $\zeta$ and keep
the complementary law. Reuse these draws across powers.
The projected products are recovered by averaging over the
draws because the sites in each trial are distinct.

On the complementary law write $A,C$ for the means of
$(F^k/\zeta)^{2^j},((FW)^k/\zeta)^{2^j}$ at time $j$.
Their underlying units have Haar ratio. Form the real fields
$$
          U=|u+(1-u)A|^a,\qquad V=|u+(1-u)C|^a ,
$$
using $V$ from now on for the second field. Both are in
$[(2u-1)^a,1]\subset[.684,1]$. Taking absolute values after
the independent replacements removes the twists. For the
modulus scores we have thus reduced to bounding the average
over times, draws, trials and $t$ of
$$
     \left(\prod_{d'\in\mathcal D}U(t+d')\right)^{1/a}
     \left(\prod_{d'\in\mathcal D}V(t+b+d')\right)^{1/a}.        \tag{7}
$$
The two fields, for each time and each set of draws, are
common to **all** trials.

For (3) set $k=1$. Let $Z$ now denote the product of the
$2a$ draws with the trial conjugations, and put $Z_j=Z^{2^j}$.
The projected product for the observed phase is $Z_j P_j$
with $|P_j|$ given by (7). The all-atom term in $P_j$ is
$u^{2a}=\rho^2$, with all other terms summing to modulus at
most $1-\rho^2$. Hence
$$
 |P_j|-\Re(Z_jP_j)
 \ \ge\ \rho^2(1-\Re Z_j)-(1-\rho^2)|1-Z_j|.
$$
Using $|1-z^2|\ge2|1-z|-|1-z|^2$ on the circle and summing
over $j$ bounds the average of $|1-Z_j|$ by twice the
average of $1-\Re Z_j$ plus $O(1/J)$. The saving is therefore
at least $(3\rho^2-2)\mathbb E_j(1-\Re Z_j)-O(1/J)$, where
$3\rho^2-2>.0916$. This pays for (3) on the all-atom event,
since the complete product there is $Z_j$ with mass $\rho^2$.
The additional cost from the actual cutoff in the adjusted
laws is bounded by
$$
  .1832\,\rho^{-2}
      \left[(q_0+2\cdot10^{-7}(1-q_0))^8-\rho^2\right]
                                                       <5\cdot10^{-8}.
$$
There are eight raw coordinates in either case. Thus (7)
suffices for the signed score as well, up to the displayed
error, $O(1/J)$ and the projection and interval errors.

## 5. The two stride multipliers

### Variance loss

For values $x$ in $[.684,1]$ let $\bar x=1-\eta$ be their
arithmetic mean, $g_x$ their geometric mean and $\sigma^2$
their variance. We have
$$
                     \bar x-g_x\ge\sigma^2/2.
$$
Indeed for $\eta>0$ the Taylor remainder in $-\ln x$ around
$\bar x$, divided by $(x-\bar x)^2$, decreases with $x$ by
the integral remainder. Thus $\ln(\bar x/g_x)\ge L\sigma^2$
with
$$
  L=\frac{1/\bar x-1+\ln\bar x}{\eta^2}
    =\sum_{j\ge0}\frac{j+1}{j+2}\eta^j .
$$
We have $\bar x L\ge 1/2+\eta/6$ and
$L\sigma^2\le\eta(.316-\eta)/(1-\eta)\le.316\eta$ by
the variance bound from the two endpoints. This yields
$\bar x-g_x\ge \bar x L\sigma^2/(1+L\sigma^2)\ge\sigma^2/2$.
The constant case is immediate. Applying this to both
factors in (7) bounds their product by the product of the
arithmetic means minus $.684/2$ times the sum of the two
variances, since each geometric mean is at least $.684$.

At frequency $\theta$ on the cyclic interval write
$$
 y=2\pi\ell H_s\theta,\quad z=|\sin(y/2)|,\qquad
 Q_G=\begin{cases}1&a=2,\\ \cos^2(\pi G\theta)&a=4.\end{cases}
$$
The averaging operator over $\mathcal D$ has squared
multiplier $Q_G(1-z^2)$. By Parseval the arithmetic product
has cross multiplier $\Phi$ and the subtraction has coefficient
$D_\theta/4$ on $|\widehat U|^2+|\widehat V|^2$, where
$$
 \begin{aligned}
   \Phi &=\mathbb E_{s,G,\ell} Q_G(1-z^2)
                                   \mathbb E_r e^{\mathrm i(2r-i)y},\\
   D_\theta&=2\cdot.684\,
          \mathbb E_{s,G,\ell}(1-Q_G(1-z^2)).
 \end{aligned}
$$
We prove uniformly in the cyclic frequency
$$
                |1-2\Phi|\le1+D_\theta+d+o(1).                 \tag{8}
$$
Here are the parameters in the order of the table in §1.
The gain $g$ is the lower-side contribution available in the nonzero
residue case below.

| Kernel | $\alpha$ | $g$ | $d$ |
|---|---:|---:|---:|
| $E$ | .374 | .684 | .343 |
| $E$ | .416 | .413 | .384 |
| $E$ | .500 | 0 | .468 |
| $E$ | .564 | $-.230$ | .534 |
| $W$ | .404 | .684 | .573 |
| $W$ | .438 | .413 | .621 |
| $K$ | .416 | .684 | .698 |

### Low and high frequencies

Denote the kernels by
$$
 K(x)=\int_1^2\exp(\mathrm i x t)\,dt,\quad
 E(x)=\frac{2K(x)+K(2x)}3,\quad
 W(x)=\int_1^2 K(xv)\,dv.
$$
Define $x_s=4\pi N M_s\operatorname{ctr}(H_s\theta)$
with the representative nearest zero. Along a subsequence we
may take the limits of the absolute values in $[0,\infty]$.
At bounded $x_s$ the row multiplier is
$K(x_s\ell/M_s)+o(1)$, uniformly even for the row selector.
After averaging the conditional prime law and $G$, its
contribution before the side weight is $q_s Z_s+o(1)$,
$q_s=\mathbb E[Q_G\mid s]\in[0,1]$. The kernel $Z_s$ is $W(x_s)$
for the full means, by the prime number theorem and the
negligible legality exclusions. For endpoints it is
within $.00006$ of $E(x_s)$ at $|x_s|\le4$ and has modulus
at most $.417$ beyond, by $|K'|\le3/2$ and $|K(x)|\le2/|x|$.
Here the same endpoint weights apply at every gap. In the last
row it is any convex combination of $K(x)$ values with real
$x$, using the conditional weights times $Q_G$. When $q_s=0$
take any such kernel. The contribution to $D_\theta$ is at least
$2\cdot.684(1-q_s)$ before the side weight.

At $|x_s|\to\infty$ the even row sum times $1-z^2$ is $o(1)$
in mean absolute value. Here the even row sum means
$\mathbb E_r\exp(2\mathrm i r y)$. Indeed for any fixed large $C_0$ use
geometric summation except at primes with
$\|2\ell H_s\theta\|\le C_0/N$. Two such primes give identical
rational approximations to $2H_s\theta$ with their respective
denominators, by $M_s/N=o(1)$, so these approximations are
integral. An even integer contradicts $|x_s|\to\infty$,
and an odd integer forces $1-z^2=o(1)$. One exceptional prime
has negligible mass. This proves the same assertion for a fixed
reference per trial.

For the row selector split
$$
 e^{-\mathrm i i y}=\tfrac12(1+e^{-\mathrm i y})
             +\tfrac12\sigma_r(1-e^{-\mathrm i y}),\quad
 \sigma_r\in\{-1,1\},\qquad
 b_\ell=|\mathbb E_r \sigma_r e^{2\mathrm i r y}|.
$$
The second term in the multiplier costs at most
$Q_G z(1-z^2)b_\ell$. In a high-frequency side the adverse
contribution to $2|\Phi|$ after the variance loss is at most
the average of
$$
                  2[z(1-z^2)b_\ell-.684 z^2].                 \tag{9}
$$
This follows by replacing $Q_G$ by 1 throughout the upper
bound. Uniformly (9) is at most $.268+o(1)$. To see this,
pass to a limit of $y$ modulo $2\pi$. Away from
multiples of $\pi/2$, projection on the real direction of the
mean and Cauchy give $b_\ell\le 1/\sqrt2+o(1)$ by summing at
$4y$. Use the tangent to the concave cubic with $b_\ell=.708$
at $z=.339$. At a multiple of $\pi/2$, $z$ tends to $0,1$ or
$1/\sqrt2$, where $b_\ell\le1$ suffices.

### The nonzero residues at the smaller stride

Suppose $x_+$ stays bounded and
$$
       H_-\theta=\frac jp+O(1/(pNM_+))\pmod1,\qquad
                          1\le j\le p-1 .
$$
The lower side is then high. At every lower prime,
$y=2\pi j\ell/p+O(1/(pN))$ modulo $2\pi$. Project onto the
direction of the mean in $b_\ell$ and take absolute cosines.
The row phases in this average differ by $o(1)$ from repeated
uniform $p$-point grids since $p\nmid 2j\ell$ and $p=o(N)$.
Hence $b_\ell\le2/\pi+o(1)$. For arbitrary lower ranks the
fixed-reference case costs nothing, and for the row selector
(9) is below $.230+o(1)$ by the tangent at $.3214$ using $.637$.

If the lower primes instead have the interval law, $j\ell/p$
is asymptotically uniform modulo one, uniformly in $j$ and
the stipulated intervals. Indeed for every fixed nonzero
Fourier index the denominator remains $p\asymp M_-^{1/3}$.
The [Vaughan bound for a rational phase](https://encyclopediaofmath.org/wiki/Vaughan_identity)
is
$$
 \left|\sum_{n\le L}\Lambda(n)e(un/p)\right|
   \ll (L/\sqrt p+L^{4/5}+\sqrt{Lp})\ln^4(2L),\qquad p\nmid u.
$$
It bounds the von Mangoldt sum on each prefix through $2M_-$ by
$O(M_-^{5/6}\ln^4 M_-)$, so partial summation and removal of
prime powers and illegal primes suffice even on the shortest
interval. This applies conditionally on each $G$. Thus
$\mathbb E z^2=1/2+o(1)$ and
$\mathbb E z(1-z^2)=2/(3\pi)+o(1)$. In the fixed-reference
case the variance gain is at least $.684+o(1)$, and in the
adaptive case the net gain is at least
$$
                  .684-\frac8{3\pi^2}+o(1)>.413.
$$
This proves the four stated values of $g$.

### Completion of the frequency estimate

Put $\beta=1-\alpha$. The integer checks in §7 verify for
each kernel of the corresponding row
$$
 \begin{aligned}
 |1-2\alpha Z|&\le1+d,\\
 |1-2\beta Z|&\le1+d+\alpha g,\\
 |1-2\alpha-2\beta Z|&\le1+d .
 \end{aligned}                                                \tag{10}
$$
All three bounds allow the stated endpoint approximation.
Convex mixtures preserve them.

* If both sides are high, (9) suffices.
* At bounded $x_-$ and unbounded $|x_+|$, the upper
  step angles have size $O(p/N)=o(1)$ modulo $2\pi$, so
  the selector also costs $o(1)$ there. Use the first
  line of (10), allowing $q_-\in[0,1]$ by convexity.
* At bounded $x_+$ and unbounded $|x_-|$ we are in the
  nonzero residue case. Use the second line of (10) and
  the gain just proved. The bound $1+d+\alpha g>1$
  also covers $q_+=0$.
* If both stay bounded, $x_-=o(1)$ because $H_+=pH_-$.
  For $\Phi=\alpha q_-+\beta q_+ Z_++o(1)$ check the
  four corners of $[0,1]^2$ by convexity, retaining
  $2\cdot.684\alpha(1-q_-)$ from the variance. At $(1,1)$
  use the third line of (10). At $(0,1)$ the second line
  suffices since $g\le2\cdot.684$. The remaining corners
  are immediate.

This proves (8) uniformly. At zero frequency it holds with
$d=0$.

### Other endpoint weights and variance coefficients

The same Fourier implication is useful when the estimate
of (7) is changed. Suppose the spectral input consists of
$\Phi,D_\theta$ as above, either with the stated $Q_G$ or
with $Q_G\equiv1$, and coefficient $c_*\ge.684$ in
$D_\theta$ in place of $.684$. Take a common lower endpoint
weight $w_*\in[0,2/3]$. In (10) use the endpoint kernel
$w_*K(x)+(1-w_*)K(2x)$, with the same $.00006$ on $|x|\le4$
and the same tail $.417$. The derivative and tail bounds
used above hold over this range of weights. Take any
$0<\alpha<1$, $d\ge.268$, $1+d+\alpha g\ge1$ and
$g\le2c_*$. A valid choice of gain is any lower bound on
the following quantity for the appropriate lower statistic.

| Lower statistic | Fixed reference | Row choice |
|---|---:|---:|
| Endpoint means | $c_*$ | $c_*-8/(3\pi^2)$ |
| Endpoint ranks | $0$ | $-\max_{0\le z\le1}2[(2/\pi)z(1-z^2)-c_*z^2]$ |

Under these conditions (10) still implies (8). Indeed (9)
only decreases upon increasing the coefficient, and the two
nonzero-residue calculations give the displayed gains. The
corner argument needs only $g\le 2c_*$. A separate estimate
of (7) must of course justify any change to its variance
subtraction.

## 6. From spatial frequencies to powers at one site

Put $S=1+\rho$, $s_0=1-\rho$. By Parseval, (8) bounds the
trial and site average of (7), for each fixed power and
draws, by
$$
 \mathbb E_t\left[
    \frac{(U+V)^2}{4}
    +\frac d4\left((U-S/2)^2+(V-S/2)^2\right)\right]+o(1).
                                                               \tag{11}
$$
Indeed compare the cross multiplier to $1/2$, using
$2|\widehat U\widehat V|\le|\widehat U|^2+|\widehat V|^2$.
The resulting coefficient $D_\theta/4$ cancels against
the subtraction in §5. The exact zero mode permits the
centering. The field norms are bounded, so the uniform
$o(1)$ remains $o(1)$ after summation.

Write $v=U+V-S$. Since $|U-V|\le2-U-V$, the expression
inside the mean in (11) is at most
$$
       \frac{S^2}4+\frac{d s_0^2}8+
                  \frac{2S-ds_0}4v+\frac{1+d}4v^2.             \tag{12}
$$
The polynomial is increasing throughout $v\ge-.5$, which
includes the actual range. Set
$$
 \begin{gathered}
 c=a u^{a-1}(1-u),\quad \lambda=(s_0-c)/c,\quad
 T=c(2S-ds_0)/4,\\
 D=1-|A|^2-|C|^2,\qquad \gamma=\Re(A+C)-1,\qquad
 w_1=\gamma-\lambda D .
 \end{gathered}
$$
Bessel's inequality gives $0\le D\le1$, since the active
units have Haar ratio. For $|x|\le1$,
$$
 |u+(1-u)x|^a\le \rho+c\Re x+(1-\rho-c)|x|^2
$$
by the Taylor bound of [Sharp Grid §1](paired-grid-sharp.md#reduction-to-a-uniform-ratio)
using $u^a=\rho$. Only its elementary expansion is used
here, which holds for all $0<u<1$ by bounding the second
derivative of $|u+tx|^a$ by $a(a-1)(u+t)^{a-2}|x|^2$.
Applying this at $A,C$ gives $v\le c w_1$.
Thus the two variable terms in (12) are at most
$$
          T(w_1+t_* w_1^2),\qquad t_*\ge c(1+d)/(2S-ds_0).
$$
The following are the parameters for a bound at a single
site and draw, over the $J$ powers of the same active law.
Use the first applicable row for the given $a,d$.

| $a$ | Upper bound on $d$ | $t_*$ | $\beta_*$ | $\lambda_-$ | $B_*$ |
|---:|---:|---:|---:|---:|---:|
| 2 | .468 | .0645 | .440 | .047179 | .002292 |
| 4 | .468 | .0631 | .660 | .071325 | .001491 |
| 2 | .698 | .0759 | .420 | .047179 | .002398 |
| 4 | .698 | .0743 | .640 | .071325 | .001602 |

We claim
$$
            \mathbb E_j(w_1+t_* w_1^2)
                 \le B_*+\frac{6\beta_*+200}{J}.               \tag{13}
$$
All the variables formed from $A,C$ refer to the current
power $2^j$. The [sharp potential (4)](paired-grid-sharp.md#2-a-potential-on-laws)
applied to the underlying active units gives
$\sum_{j<J}(\gamma-.0988D)\le6$. It is essential here that
the same draw $\zeta$ at the site was used at all times.

### A secant chosen from the conditional mean

Put $z=-w_1$. Then $-.5\le z\le2.5$ by
$|\gamma+1|\le\sqrt2$, $D\le1$ and $0<\lambda<.072$.
Let $[l,r]$ be an interval of the verifier's mesh containing
$z$. Write $m_*=1-t_*(l+r)$ and form the affine function
$$
 K_*(y)=(m_*-\beta_*)y+t_*lr
                  -(.0988\beta_*-m_*\lambda_-)_{+}.
$$
Here $m_*>\beta_*>0$, $\lambda\ge\lambda_-$.
Using $z^2\le(l+r)z-lr$ gives
$$
 w_1+t_*w_1^2-\beta_*(\gamma-.0988D)
 \ \le\ -(m_*-\beta_*)(-\gamma)-t_*lr+
                     (.0988\beta_*-m_*\lambda)D
 \ \le\ -K_*(-\gamma).                                         \tag{14}
$$
Write the active units at the current power as $e(x),e(x-w')$
and put
$$
 C_*(w',x)=1-\cos(2\pi x)-\cos(2\pi(x-w'))+\cos(2\pi w').
$$
The uniform marginal of $w'$ gives $\mathbb E C_*=-\gamma$,
so $K_*(-\gamma)=\mathbb E K_*(C_*)$. The interval was
chosen using the conditional means and is fixed for this
entire expectation.

At time zero lift $w'$ to the circle of circumference $128$
using an independent uniform integer part. Under
$\mathcal T(w',x)=(2w',2x)$ the enlarged $w'$ marginal
stays Haar and the units evolve by squaring. For each row
of the parameter table, §7 verifies a single real potential
$P_*$ with $|P_*|<100$ such that every secant satisfies
$$
   \mathbb E[K_*(C_*)+P_*-P_*\circ\mathcal T]\ge -B_*           \tag{15}
$$
for any law with this uniform marginal. By (14) this proves
(13), since the potential differences telescope even when
the secant changes with time.

## 7. Integer certificates and conclusion

Run the [verifier](experiments/paired_intact_fresh.py) with
Python 3. It uses unbounded integers and rational arithmetic,
sharing the grid and lower-envelope routines with
[Step cycles](experiments/paired_intact_step_cycles.py).
Only the standard library is needed.

~~~sh
python3 experiments/paired_intact_fresh.py
~~~

All terminating decimals in the checks are exact rationals.
The verifier bounds $\ln2$ by 18 terms of
$2\operatorname{atanh}(1/3)$ and a geometric tail, then
uses the alternating exponential series to obtain
$$
                 .83498887288<\rho<.83498887289 .
$$
Rational powers checked by raising to $a$ bound the two
$u$'s. These checks include $c<.157576766$ for $a=2$ and
$c<.154025255$ for $a=4$, the bounds on $\lambda$, the
choice of $t_*$, monotonicity in (12), the field minima,
the quiet-event estimate and the two cubic tangent tests.

### Spatial kernels

For (10), by conjugation take $x\ge0$. Beyond $4$ use
$|K|,|W|\le1/2$ and the bound $.417$ for the endpoint
mixture. On $[0,4]$ take a grid of spacing $1/4000$.
The order-$j$ moment entering the Taylor series of $K$ is
$(2^{j+1}-1)/(j+1)$. For $W$ take its square, and for
$E$ multiply it by $(2+2^j)/3$. Use degree $60$ with
integral remainder at most $16^{61}/61!<10^{-9}$.
All derivatives of order one are bounded in modulus by $3$.
The verifier evaluates each real and imaginary part with
a common integer denominator and checks the three squared
modulus inequalities after allowing
$3/8000+10^{-9}+.00006$ in the kernel. This includes
the distance to the nearest grid point and the error at
either endpoint. The check for the last row of §1 applies
to $K$ on the full real line, hence to every mixture needed
there.

### Potential on the lifted torus

For (15) use the triangular interpolation of
[Step cycles §6](paired-intact-step-cycles.md#6-the-estimate-on-laws-and-its-integer-certificate).
The table for $P_*$ has $128R$ cyclic rows in $w'$ and $R$
cyclic columns in $x$, with $R=256$, in integer units of
$1/S_*$, $S_*=2^{24}$. The 26 backward iterations in the
verifier simply construct the table. The check uses only the
resulting entries. Interpolate on triangles with diagonal of
constant $x-w'$. On the grid of spacing $1/(2R)$, both
$P_*$ and $P_*\circ\mathcal T$ are affine on each fine
triangle. At a fine vertex round the initial midpoint down
in table units for a lower bound. The terminal entry is
always a coarse table value.

For each exact slope $m_*-\beta_*$ in (14) and each fine
row, minimize over all fine columns the vertex expression
in (15). The verifier uses that $10^8(m_*-\beta_*)$ is
integral. Each column gives a line in this integer parameter
after clearing denominators and putting the common intercept
of $K_*$ aside. The lower envelope is computed in order of
decreasing slope, keeping only the smaller intercept at a tie.
A new line can win only on a final interval beginning at the
ceiling of its crossing with the previous last line. Pop
the last line if its whole retained interval is lost. This
gives exactly the row minima. Their linear interpolation
is a lower bound for the triangulated expression, since
the barycentric weights on a given row have fixed sum at
a fixed $w'$. Its integral for the uniform $w'$ marginal
is the arithmetic mean of the minima.

The fine cosine samples use degree $44$ on $[0,\pi]$ with
a rational bracket on $\pi$ from Machin's formula. The
error in each $1-\cos$ is below $2/S_*$ including truncation
to an integer sample, by the bound $\pi^{46}/46!$ and the
argument error. Barycentric interpolation to the fine
vertices has variance at most $1/(16R^2)$ in each of
$x,w',x-w'$ in local coordinates. The second derivative
bound $4\pi^2$ for a cosine therefore gives a total error
in $C_*$ of at most
$$
                   3\pi^2/(8R^2)+6/S_* .
$$
The slopes are in $(0,1)$, so adding this full allowance to
the largest negative of the mean minima, with the secant
intercepts included, suffices. In table order the four
negated grid minima before this allowance are
$$
 \begin{gathered}
 \frac{24503641276297}{10995116277760000},\qquad
 \frac{6133561312161}{4294967296000000},\\
 \frac{320896239012463}{137438953472000000},\qquad
 \frac{13219768484451}{8589934592000000}.
 \end{gathered}
$$
All four resulting values are below the stated $B_*$.
This proves (15).

### Final inequalities

For each line of §1 and both values of $a$, the verifier checks
$$
          \frac{S^2}4+\frac{d s_0^2}8+T B_*+3\cdot10^{-7}
                <\text{the corresponding threshold}.
$$
The allowance exceeds the combined interval and quiet-cutoff
errors of §§2,4. Take the scale limit at fixed $J$ and
projection tolerance $\delta$, then let $\delta$ tend to zero
and $J$ tend to infinity. Equations (7), (11)–(13) now
contradict the chosen sequence of trial laws in §2. Since
the ranks and the number of exceptional gaps only required
vanishing maximum mass on that sequence, sufficiently large
fixed ranks and a bounded exceptional set suffice as claimed.
