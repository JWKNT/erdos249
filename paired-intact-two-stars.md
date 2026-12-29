# A smaller additive loss from two comparisons at a shared site

Use [Charge §1](paired-intact-charge.md#1-statement), with every
original row, the original odd pairing and frequency one.
There are absolute constants $C_*,\eta>0$ such that for
$C_{\rm tap}\ge C_*$ and $\mathcal B\le\eta$, at all
sufficiently large scales, every legal strict gap and step give
$$
             \boxed{\bar g_i\ge5.13\bar H_i-.6425
                                  \qquad(i=0,1).}               \tag{1}
$$
This includes the central plateau and improves the additive
term $.6573$ of [Adaptive (4)](paired-intact-adaptive-weight.md).
No hypothesis on the measured cosines is needed. The inequality
allows the signed gain and the discrepancy to vanish together.

We compare two rows sharing a target, then two sharing an
origin. The spread of the complete phases within a short
block enters the two bounds with opposite signs.

## 1. Sampling short blocks

It suffices to prove (1) with strict slack along every
subsequential limit with $X,C_{\rm tap}\to\infty$ and
$\mathcal B\to0$. Otherwise one could choose counterexamples
with these three properties. In such a limit translating the
normalized taper by $O(Nh)$ costs $o(1)$ in total variation.
The interior weight ratios are $1+o(1)$ and the end strips
cost $O(\mathcal B)$.

Fix $i$, choose $t$ from the taper and $r$ independently
uniform on $N\le r<2N$. Write, in turns,
$$
     Z(x)=D_\infty(x),\quad W(x)=D_L(x)-D_\infty(x),\quad
     x=t+ih,\qquad a_r=(2r-i)h .
$$
The original comparison has
$$
      y=Y_i=Z(x+a_r)-Z(x),\qquad
      u=U_i=W(x+a_r)+O(1/B)
$$
by [Disjoint (5)](paired-disjoint.md). Call the limiting law
of $(y,u)$ the edge law.

For a fixed integer $J$ take the empirical laws $M,M'$ of
$(Z,W)$ at
$$
             x+2kh,\qquad x+a_r+2kh,
                   \qquad 0\le k<\lfloor N/J\rfloor ,
$$
respectively. Take subsequential weak limits of the joint
distribution of these random probabilities for fixed $J$,
retaining the edge law, then a subsequential limit as
$J\to\infty$. This uses compactness of probabilities on a
compact metric space. Write $M,M'$ also for the resulting
random measures.

* They have identical distributions by the taper estimate
  applied at each $r$. Almost surely their $W$ marginals are
  $\rho\delta_0+\beta\,du$, with $\rho=\exp(-1/(8\ln2))$
  and $\beta=1-\rho$. This is [Poisson](paired-poisson.md)
  on fixed fractions of a row interval as in Charge §4.
  Each short block is the first part of a full row interval
  at a translated start. Translations outside the scan cost
  $o(1)$.
* Their joint distribution is invariant under simultaneous
  pushforward by doubling. One ordinary advance doubles $Z$
  exactly and doubles $W$ with mean error $o(1)$ on both
  blocks at fixed $J$ by the entering-slot estimate in
  Adaptive §2. Restriction to the short block costs at most
  $O(J)$ times the full-row error. The outer taper changes
  by $o(1)$ under this advance.
* Take conditionally independent samples from $M,M'$.
  The forward $Z$ difference and the final $W$ have the
  edge law after averaging. Indeed for fixed short indices
  $k,k'$ the displacement is $a_{r+k'-k}$. Shifting the
  uniform row interval costs $O(1/J)$ and replacing the
  initial site $x+2kh$ by $x$ in distribution costs $o(1)$
  by translation of the taper. Pass to the limits using
  continuity of integration of continuous functions against
  product measures.

Use superscripts $0,1$ for normalized restrictions to
$W=0,W\ne0$ respectively on the limiting blocks. Both
normalizing masses are deterministic. These restrictions
commute almost surely with doubling since $W=1/2$ has zero
mass. In particular the joint laws of the samples below
are doubling invariant. Define
$$
                   D_* = \mathbb E\|Z_1-Z_0\|
$$
using independent samples conditionally from $M^1,M^0$
and averaging over the blocks. Using $M'$ gives the same
number.

## 2. Two ways to use the continuous part

Write $d(x)=1-\cos(2\pi x)$, $N_*=104$ and
$\epsilon=3\cdot10^{-6}$. Take $C$ and $\Phi$ from
[Adaptive (5)](paired-intact-adaptive-weight.md), where
$\Phi$ is denoted by $W$. Use its nonnegative margin
$$
 R(y,u)=d(y+u)-5.13\|y\|+\Phi(y,u)-\Phi(2y,2u)
                               +C(u)+10/N_*^2+\epsilon .
$$
Let $B_1$ denote the mean of $R$ in the edge law conditioned
on $u\ne0$. Since the gain is the mean of $d(y+u)-d(u)$,
integrating Adaptive (5) as there, keeping this margin and
discarding the nonnegative atom margin, yields
$$
         \lim(\bar g_i-5.13\bar H_i)>-.6573+\beta B_1.         \tag{2}
$$

All the following draws are independent given $M,M'$.

* Draw two origins from $M^1,M^0$ respectively and a common
  target from $(M')^1$. Write $y,y'$ for the two forward
  differences and $u$ for the target omission. Then $u$ is
  Haar independent of $y'-y$, since the target has Haar
  omission for every realization of the blocks. Moreover
  $\mathbb E\|y'-y\|=D_*$. Splitting the origin law $M$ in
  §1 gives
  $$
             B_1\ge\beta\,\mathbb E[R(y,u)+5R(y',u)]
  $$
  since $\rho>5\beta$ and $R\ge0$.
* Draw one origin from $M$ and two targets from
  $(M')^1,(M')^0$ respectively. Write $y,z$ for the two
  differences and $u$ for the first omission. Now
  $\mathbb E R(y,u)=B_1$, $u$ is Haar independent of $z$,
  and $\mathbb E\|z-y\|=D_*$.

We prove below that the two tests give respectively
$$
          B_1\ge .165(.0477+3.093D_*),\qquad
          B_1+1.2D_*\ge.2831 .                                \tag{3}
$$
Eliminating $D_*$ gives $B_1>.08999$. Since $\beta>.165$,
(2) gives loss below $.6573-.165\cdot.08999<.64246$.
This proves (1).

## 3. Finite verification

The [integer verifier](experiments/paired_two_stars.py)
uses the [Adaptive table](experiments/paired_adaptive.csv)
and [two further rows](experiments/paired_two_stars.csv).
On the periodic mesh of side $1/N_*$ take the values of $R$
without $10/N_*^2$, rounding the cosine upwards as in Adaptive
at scale $10^8$. Their bilinear interpolant $G$ is a lower
bound on $R$ by the separate second derivative bounds of
Adaptive §2. Denote the rounded cosine at $j/N_*$ in actual
units by $c_j$.

Each row specifies four nonnegative weights $x_l$ of sum one,
then 63 transfer coefficients indexed in lexicographic order by
$$
     (l,a,b)\in\{0,1,2\}\times\{1,2,3\}\times\{-3,\ldots,3\},
$$
then four coefficients $q_l$. All entries have units $10^{-5}$.
Start with $G_l=x_l G$ for $0\le l\le3$. For each transfer
coefficient add to $G_l$ and subtract from $G_{l+1}$ that
multiple of the bilinear interpolant with values $c_{ai+bj}$
at $(i,j)/N_*$. Round each resulting mesh value down at scale
$10^8 N_*$ and interpolate bilinearly again. Put
$$
      U(y,u)=\sum_{l=0}^3 G_l(2^l y,2^l u),\qquad
      V(x)=\sum_{l=0}^3 q_l\|2^l x\| .
$$
For every doubling-invariant law the mean of $U$ is at most
that of $R$, since before rounding the transfers cancel in
expectation. The functions $U,V$ are respectively bilinear
and linear between points of the finer mesh $1/n$, $n=832$.

Use superscripts for the two rows, and subscripts for values
on the finer mesh. For every residue $d\bmod n$ the verifier
gives
$$
 \begin{aligned}
  n^{-1}\sum_{j=0}^{n-1}\min_{0\le i<n}
     (U^{(1)}_{ij}+5U^{(1)}_{i+d,j})&>.0477+V^{(1)}(d/n),\\
  n^{-1}\sum_{j=0}^{n-1}\min_{0\le i<n}
     (U^{(2)}_{ij}-V^{(2)}((d-i)/n))&>.2831 .
 \end{aligned}                                                \tag{4}
$$
The sums of the $q_l$ are $3.093,-1.2$ respectively.
The fine grid uses integer scale $64\cdot10^8 N_*$.
The verifier checks symmetry under simultaneous negation
and bounds all intermediate integers in the arrays within
signed 64-bit range.

For the first test round $ny,ny'$ by adding the **same**
independent uniform number on $[0,1)$ and taking floors.
Both round to adjacent integers with the correct means, and
so does their difference. The law of the rounded difference
depends only on $y'-y$. Round $nu$ independently by the same
rule. Its residue is uniform and independent of the rounded
difference. Thus the left side of the first test with $U^{(1)}$
in place of $R$ is evaluated by interpolation and bounded below
by minimizing over the rounded $ny$ in (4). The right side
uses linear interpolation of $V^{(1)}$ and doubling invariance
of $y'-y$, giving $.0477+3.093D_*$ before multiplication by
$\beta$. For the second test round $ny,nz$ with one common
uniform number and $nu$ independently. Now the rounded $nu$
is uniform independent of the rounded $nz$ and the difference
rounds $n(z-y)$ with the correct mean. The same argument
with the second row gives the second inequality of (3).
