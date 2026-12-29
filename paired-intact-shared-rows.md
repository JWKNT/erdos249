# A positive proportion of common rows at every gap and step

A large change of the complete phase gives two signed gains at
frequency one for the original odd pairing. Either the two means
use the **same start**, or they use **the same physical reference**.
In both cases a fixed positive proportion of the original row
indices give both individual bounds. The means use all rows with
equal weights, including all negative gains.

This supplements [Shared Reference](paired-intact-shared-reference.md).
The constants here are unspecified. At a shared start the
individual gains are bounded below by a fixed multiple of the
corresponding complete discrepancies. At a shared reference the
individual bounds are absolute. We allow exact agreement on the
whole scan and do not decide irrationality.

Suppose both alternatives fail. Two small sets of angles, one
per spatial parity, then constrain the complete turns on each
short block. This gives enough regularity to average the
omissions on subintervals of rows and recover independence of
the complete and omitted turns in the limit. Comparing the true omissions
on the same rows two ordinary steps apart rules out a remaining
distribution supported on two different reference turns.

## 1. Trial and conclusions

Use the [disjoint trial](paired-disjoint.md#1-the-statistic).
At integer scale $X$ let $I$ be the consecutive scan of
$t=3n-3+j_0$ with $.852X\le n\le.878X$, $4\mid n$ and
$0\le j_0\le11$. Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad
 P=m/10,\qquad \Pi=\prod_{q\le P}q,\\
 h=2p\Pi,\qquad N=\lfloor X^{.8}\rfloor,\qquad T=Nh,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
The product is over primes. Take any legal strict gap $G=3g$,
with $4\mid g$, $\operatorname{lcm}(1,\ldots,\lfloor
\sqrt{\ln\ln X}\rfloor)\mid g$ and $m^{1.08}\le G\le .075X$.
The step prime $p\in[m^3,2m^3]$ must satisfy
$p\nmid G+j$ for all $|j|\le3m$.

Write $e(z)=\exp(2\pi\mathrm i z)$, $\|z\|$ for distance to the
integers, $\operatorname{ctr}(z)\in[-1/2,1/2)$ for the centered
representative and $\Delta_a F(z)=F(z+a)-F(z)$. Define
$$
 \begin{aligned}
 V(z)&=\sum_{\substack{d\mid z,\ 1<d<z\\(z/d,\Pi)=1}}\varphi(d),
 &D_k(t)&=\sum_{j=1}^k 2^{-j}\Delta_h\Delta_G V(t+j)
                                     &&(k=L,m,\infty),\\
 f(t)&=D_\infty(t),& W(t)&=D_L(t)-f(t).
 \end{aligned}
$$
For $i=0,1$ and $N\le r<2N$ use
$$
 \begin{aligned}
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_{r,i}(t)&=f(t+2rh)-f(t+ih),\qquad U_{r,i}(t)=A_{r,i}(t)-Y_{r,i}(t),\\
 g_i(t,r)&=\cos(2\pi U_{r,i}(t))-\cos(2\pi A_{r,i}(t)),\\
 g_i(t)&=\mathbb E_r g_i(t,r),\qquad H_i(t)=\mathbb E_r\|Y_{r,i}(t)\|.
 \end{aligned}
$$
All means are uniform on the original $N$ rows. Thus positive
gain means the actual cosine is smaller than the omitted cosine.

For $c>0$ define the following two sets of starts.

* $t\in\mathcal A$ if $t\in I$ and
  $$
    g_i(t)>c\quad(i=0,1),\qquad
    \#\{r:g_i(t,r)\ge c\|Y_{r,i}(t)\|
                           \text{ for both }i\}>cN .              \tag{1}
  $$
* $t\in\mathcal B$ if $t,t-h\in I$ and
  $$
    g_0(t)>c,\quad g_1(t-h)>c,\qquad
    \#\{r:g_0(t,r)>c,\ g_1(t-h,r)>c\}>cN .                  \tag{2}
  $$
  These two tests use the reference $t$ and remote positions
  $t+2rh,t-h+2rh$ for the same index $r$.

**Local theorem.** There are absolute constants $c>0$ and
$J\in\mathbb N$ such that at every sufficiently large scale,
for every legal gap and step, the following holds. Suppose
$s,k$ are integers with
$$
 1\le k\le2N,\qquad \|f(s+2kh)-f(s)\|\ge1/4,\qquad
                 [s-2h-2,s+14T]\subset I .                    \tag{3}
$$
Then a member of $\mathcal A\cup\mathcal B$ occurs among the starts
$$
               s+nh+j,\qquad 0\le n\le13N,\quad -2\le j\le J.
                                                                    \tag{4}
$$

**Whole cells.** Divide each bit range $[2^{m-1},2^m)$ into
$10^5$ consecutive cells with numbers of integer scales differing
by at most one. On arbitrarily late whole cells, simultaneously at
every scale and for every legal gap and step there, either all the
$Y_{r,i}$ vanish modulo one throughout the scan or
$\mathcal A\cup\mathcal B$ is nonempty. For each gap and step
one can use a bounded list of witnesses and common row sets
throughout such a cell, as specified in §7.

The [affine identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives
$$
 Y_{r,i}(t)\equiv
   -2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})S\pmod1,\qquad
                    S=\sum_{a\ge1}2^{-a}\varphi(a).
$$
In particular if $S$ is irrational then every counted row of
(1) has both gains strictly positive. The local estimate gives
no absolute lower bound on these individual gains in (1).

## 2. Omissions and the assumption of failure

We use the following facts uniformly over the legal trials.

* $f(t+1)\equiv 2f(t)\pmod1$ by integrality of $V$. The
  [reference tail estimate](paired-disjoint.md#2-disjointness-and-exact-cancellation)
  gives $U_{r,i}(t)=W(t+2rh)+O(1/B)$.
* On any interval of at least $N^{1/4}$ consecutive original
  rows the law modulo one of $W(t+2rh)$ converges weakly to
  $$
       \nu=\rho\delta_0+(1-\rho)\,du,\qquad
           \rho=\exp(-1/(8\ln2))=.83498\ldots,               \tag{5}
  $$
  where $du$ denotes Haar probability. This is
  [Poisson §1](paired-poisson.md#1-statements), using
  $N^{1/4}\ge\exp(2B^2)$ for large scales.
  On the full row list, the omissions two ordinary times later
  satisfy $W(t+2rh+2)=4W(t+2rh)+o(1)$ modulo one in probability.
  This follows by applying the
  [entering-slot estimate](paired-intact-threshold.md#2-detecting-a-large-chord-at-a-fixed-prime)
  twice.
* On the two lists of (2) the joint limiting omission law has
  mass $\rho^{3/2}$ at $(0,0)$ by
  [Positive Rows (4)](paired-intact-positive-rows.md#3-two-spatially-adjacent-remote-omissions)
  at the base $t-h$. The three vertex variables there have
  independent atoms of mass $\sqrt\rho$.

Suppose the local theorem fails. Take a sequence with bit length
tending to infinity, $c\to0$, $J\to\infty$, satisfying (3) and
with no successes of either kind in (4). We may take $J=o(h)$.
Put
$$
                         x_n(j)=f(s+nh+j)\pmod1.
$$
We call $n$ the spatial index and $j$ the ordinary time. All
fixed times $j\ge-2$ are available eventually. We shall use
the elementary gain identity
$$
       \mathcal G(y,v)=\cos(2\pi v)-\cos(2\pi(y+v))
              =2\sin(\pi y)\sin(\pi(y+2v)).                   \tag{6}
$$
Here the arguments in the trial are $y=Y_{r,i}$ and $v=U_{r,i}$.
In particular at $v=0$ the gain is positive whenever $y$ is
nonzero modulo one.

## 3. Two small sets of angles on a short spatial block

Consider any sequence of blocks of $\lfloor\sqrt N\rfloor$
consecutive indices in $[1,13N-1]$. At a fixed $j$, for sites of
one parity $b\in\{0,1\}$ in a block, the distributions on their
forward row lists of
$$
        (u,v)=\big(f(s+(n+2r)h+j),W(s+(n+2r)h+j)\big)\pmod1
$$
differ by $o(1)$ in total variation. Indeed changing $n$ by
$2l$ moves the row interval by $l$ places. Include the list of
the site just before the block as well.

By compactness take subsequential weak limits $\nu_b$ for both
parities, simultaneously for every fixed $j\ge-2$, suppressing
$j$ in the notation. A limiting site value or edge means any
subsequential limit, along this sequence of blocks, of $x_n(j)$
or of $(x_n(j),x_{n+1}(j))$ inside the block. We keep the starting
parity fixed when taking an edge limit. Define
$$
  p_b(y)=\Re\left(e(-y)\int e(u+v)\,d\nu_b(u,v)\right),\qquad
  P_b=\{y:p_b(y)\ge\rho\},\qquad
  \mu_b(E)=\nu_b\{u\in E,\ v=0\}.
$$
By (5), $\mu_b$ has total mass $\rho$. The limiting signed mean
at a reference value $y$ and a list of parity $b$ is
$\rho-p_b(y)$.

Two restrictions follow from failure.

1. For a limiting edge $(a,d)$ of starting parity $b$, either
   an endpoint belongs to $P_b$ or $\mu_b$ is supported on
   $\{a,d\}$. Indeed if both endpoints are outside $P_b$ both
   limiting means are positive. At $v=0$ any $u$ away from
   both references makes both gains positive by (6). If the
   stated support condition fails, an open neighborhood where
   both gains have a fixed positive lower bound has positive
   limiting measure. By weak convergence and the uniform
   reference error this gives (1) for large scales.
2. If a limiting site value $y$ lies outside $P_0\cup P_1$,
   then
   $$
                 \mu_0(\{y\})+\mu_1(\{y\})\ge\rho^{3/2}.        \tag{7}
   $$
   Pass to a joint weak limit on the two lists in (2) at
   that site. Their marginals are the two laws already fixed,
   and both limiting means are positive. On the event that
   both omissions are zero, one of the remote complete turns
   must equal $y$ almost surely. Otherwise the same open-set
   argument gives (2). The joint mass at zero from §2 gives
   (7).

We can enlarge each $P_b$ to a closed set $C_b$ of diameter
less than $.19$ in circle distance, so that **every limiting site
value belongs to their union and every limiting edge of starting
parity $b$ has an endpoint in $C_b$**.

Indeed there are at most two site values outside $P_0\cup P_1$,
since $3\rho^{3/2}>2\rho$. Assign them to distinct parities with
$\mu_b(\{y\})\ge.30$ and adjoin each to its assigned set.
Each value has an eligible parity. Two values cannot have just
one eligible parity between them, since $2\rho^{3/2}>\rho+.60$.
On any parity without an assigned point, if $\mu_b$ has support
of size at most two, adjoin a heaviest atom. Thus whenever the
support alternative of restriction 1 is needed, the added point
lies in the edge. Finally $P_b$ has diameter at most
$\arccos(\rho)/\pi<.19$. For any added point $z$ and $y\in P_b$,
$$
         .30(1-\cos(2\pi(z-y)))\le1-p_b(y)\le1-\rho
$$
gives $\|z-y\|<.18$. There is at most one addition per parity.

## 4. Regularity in space and independence of the omission

At time $-2$ no three ordered sites $n_1<n_2<n_3$ of one parity
in these blocks can have
$$
          x_{n_1}(-2),x_{n_3}(-2)\to a,\qquad
                          x_{n_2}(-2)\to d,\qquad a\ne d.       \tag{8}
$$
Suppose they do and make the extractions of §3. Advance a fixed
number of ordinary times until the two limiting values are
separated by at least $.30$. Such an advance exists by doubling,
since a distance below $.25$ doubles and a distance in
$[.25,.30)$ advances to more than $.40$. At the chosen time
the two values must belong to different sets $C_0,C_1$ and each
belongs to just one.

Some limiting site value at this time must lie in the
intersection. Otherwise the compact set of limiting site values
is the union of two disjoint compact portions, in $C_0$ and
$C_1$, at positive distance from each other. All actual sites
approach this union uniformly, since a contrary sequence would
give another limiting site value. Give the sites the labels of
the portions they approach. For large scales every edge of
starting parity $b$ has an endpoint labeled $b$, by passing to
a limiting edge if necessary. Thus once a site has a label
different from its parity the next one must as well. On a given
parity the label can change at most once, contradicting (8)
at the advanced time.

An intersection value is at distances between $.11$ and $.19$
from the two limiting values, whose mutual distance is between
$.30$ and $.38$. At the next ordinary time all three double.
The doubled intersection value is now at distances at least
$.22$ from the others, and those two are at distance at least
$.24$. This contradicts coverage by two sets of diameter
less than $.19$ at the next time, proving the exclusion of (8).

Consequently, for each fixed $\epsilon>0$ all the blocks of
length $\lfloor\sqrt N\rfloor$ admit partitions into a bounded
number of consecutive intervals, with the values $x_n(-2)$
on each parity separately of diameter at most $\epsilon$ on
each interval. The bound is uniform along the failure sequence.
Otherwise on one parity take a first site, then repeatedly
the first subsequent site at distance greater than $\epsilon/2$
from the last selected value. These lists must have unbounded
length, since the pieces before each new selection have diameter
at most $\epsilon$ and the two parity partitions can be refined
together. Along a subsequence choose two selected sites with
distance tending to zero, by pigeonholing in finer and finer
circle nets. The selected site immediately after the first of the two
is strictly between them and separated from the first value
by at least $\epsilon/2$. Compactness gives (8).
The same partition conclusion holds at time zero by doubling.

Now take a start $s+nh+j$ with $0\le n\le8N$ and $j=-2,0$.
The two lists from this start and the preceding spatial site
have all remote indices in $[1,13N-1]$. For **any** sequence
of these starts, every weak limit of the law of $(u,v)$ on
either list is the product of its marginals. This is true also
for the pair of remote complete turns against either one of
their omissions, using the same row index on both lists.

To see this, partition the remote spatial range into the
square-root blocks, ignoring partial end blocks at cost $o(1)$.
Use the bounded partitions just proved, refining by a shift of
one spatial position for the two lists. The number of pieces is
$O_\epsilon(\sqrt N)$, so pieces shorter than $N^{1/4}$ rows
cost $o_\epsilon(1)$ in total. On each remaining row interval
freeze the one or two complete turns to accuracy $\epsilon$.
Apply (5) on that interval to the omission. For fixed continuous
test functions let $\epsilon$ tend to zero to obtain the product
assertion. We have deduced this independence along the failure
sequence only.

## 5. Two ordinary times force a point mass

At the starts in the last paragraph of §4, take limits of the
references and of the laws on the same rows whenever needed.
For a list with limiting complete turn $u$, the limiting mean
at reference $a$ is now
$$
                   \rho\,\mathbb E(1-\cos(2\pi(u-a))).         \tag{9}
$$
The following two consequences hold at either ordinary time.

* On the list starting at spatial site $n$, the law of $u$ is
  supported on the two limiting reference values. If a mean
  vanishes this follows from (9). Otherwise positive mass
  outside those values gives positive mass there with omission
  zero by §4, contradicting absence of (1) as in §3.
* On the two lists starting at $n,n-1$, almost surely at least
  one of the two limiting complete turns equals the shared
  reference. If there is positive mass where both avoid it,
  then both limiting means are positive by (9). Conditional
  on that event each omission is zero in the limit with
  probability $\rho$ by §4. Thus both are zero with probability
  at least $2\rho-1>0$ there, contradicting absence of (2).

We claim that at time zero the complete remote law from site $n$
is a **point mass at one of its references**. Suppose instead
that it gives positive mass to both distinct references. Pass
to limits also at time $-2$ on the same rows, writing $a,d$ for
the earlier limiting references. Those at zero are $4a,4d$
with $4a\ne4d$ modulo one. By exact doubling and the first
support condition the earlier law gives positive mass to
both $a,d$. Both means at both times have positive limits.

Use the sign choice of
[Positive Rows §2](paired-intact-positive-rows.md#2-choosing-the-omitted-turns).
Let
$$
 D=\|4(a-d)\|>0,\qquad y=\operatorname{ctr}(a-d),\qquad
 \sigma=\operatorname{sgn} y,\qquad
        0<\eta<D/20,\qquad v_* =\sigma(1-\eta)/4 .
$$
Here $0<|y|<1/2$. Use the product law at time $-2$ to select
a fixed positive proportion of rows with complete remote turn
close to $a$ and omission close to $v_*$. The Haar component in
(5) gives positive probability for every fixed neighborhood
used here. On these same rows, apart from $o(N)$ exceptions,
the omission at zero is close to $4v_*\equiv-\sigma\eta$
by §2. Both actual omitted arguments $U_{r,i}$ at each time
satisfy the same approximations.

For the reference tending to $d$ the individual gain is bounded
below by a fixed positive constant at both times. Indeed
$\mathcal G(y,v_*)>0$ by (6) since $y,v_*$ have the same sign and
$|y+2v_*|<1$. Also $\mathcal G(4y,-\sigma\eta)>0$ since $2\eta<D$.
These bounds persist in sufficiently small fixed neighborhoods
by continuity on the circle.

For the reference tending to $a$ write $z$ for the actual centered
complete discrepancy $\operatorname{ctr}Y_{r,i}$ at the earlier
time. It is as small as desired on taking the neighborhoods
sufficiently small. The later centered discrepancy is exactly
$4z$. If $\sigma z\ge0$ the gain at time $-2$ is
$\gg_\eta |z|$, including equality at $z=0$. If $\sigma z<0$
the gain at zero is $\gg_\eta |4z|$, since now the discrepancy
and the omitted argument have sign $-\sigma$. In either case
the second sine in (6) has absolute value bounded below and
the first has absolute value at least twice the centered distance.

Consequently at one of the two times at least half the selected
rows, after the vanishing loss above, pass both individual tests
with a fixed positive coefficient. Both means there are bounded
below. This contradicts $c\to0$ in (1) and proves the point-mass
claim. The argument compares the true omitted phases at the
same row indices, preserving the original odd pairing.

## 6. Propagation on the spatial interval

Let $M_n$ denote the complete remote law at $s+nh$ and write
$x_n=x_n(0)$. After passing to a subsequence $M_0,M_1$ tend
to point masses at some $z_0,z_1$. In fact
$$
              M_n\longrightarrow\delta_{z_{n\bmod2}}
                  \qquad\text{uniformly for }0\le n\le8N      \tag{10}
$$
in the weak topology. Two indices of the same parity differing
by at most $N$ share at least half their lists. Any point-mass
limits from §5 for these indices must coincide, since disjoint
neighborhoods of two different limits would have to cover nearly
all the shared positions simultaneously. Connect each index to
$0$ or $1$ in a bounded number of such steps and extract along
any proposed violating sequence to prove (10). The law $M_{-1}$
has the same limit as $M_1$ by sliding.

The two support conditions of §5 now give uniformly on this range
$$
 \begin{aligned}
    \min_{i=0,1}\|x_{n+i}-z_{n\bmod2}\|&=o(1),\\
    \min_{b=0,1}\|x_n-z_b\|&=o(1).
 \end{aligned}                                                \tag{11}
$$
Indeed any failure of uniformity would persist on a convergent
subsequence of the relevant references and laws.
The two even sites $0,2k$ have separated values by (3), so the
second line gives $\|z_0-z_1\|\ge1/4$. One of these sites,
call it $n_*$, must be close to $z_1$. The first line forces
$x_{n_*+1}$ close to $z_0$, and so on. More explicitly, if the
two errors in (11) are at most $\epsilon<1/10$, a site within
$\epsilon$ of the opposite-parity value is farther than $\epsilon$
from its own parity value, forcing the next site within the same
$\epsilon$ of its opposite-parity value. The error does not
accumulate.

Since $n_*\le4N$, every site $n_*+2r$ on its forward row list
lies in the range of (11). All these complete turns are close
to $z_1$, contradicting (10) at the even site $n_*$. This proves
the local theorem.

## 7. Counts and whole cells

For any nonempty subinterval $I_0$ of $I$, use the taper of
[Shared Reference §6](paired-intact-shared-reference.md#6-weighted-count-at-every-scale).
Take $R=\operatorname{dist}(I_0,\mathbb Z\setminus I)$,
fix a sufficiently large absolute $C$ and put
$$
 \lambda(t)=\exp(-\operatorname{dist}(t,I_0)/(CT)),\qquad
 [F]=\sum_{t\in I}\lambda(t)F(t),\qquad E=T e^{-R/(CT)} .
$$
The local result gives at every sufficiently large scale
$$
 [H_0]\le\max_{N\le r<2N}[\|Y_{r,0}\|]
       \ll N\big([\mathbf1_{\mathcal A}]+[\mathbf1_{\mathcal B}]\big)+E.
                                                               \tag{12}
$$
For each fixed $r$, write $d(t)=\|Y_{r,0}(t)\|$ and use
$2d(t)-d(t+1)\le\mathbf1_{d(t)\ge1/4}$ by doubling. Summing
with the taper bounds $[d]$ by a constant times the weighted
count of these crossings plus $O(E)$, since the translated
weight ratio is at most $e^{1/(CT)}$. Discard the outer
$15T$ strips at cost $O(E)$. At each remaining crossing (3)
holds with $k=r$. For each possible $n,j$ in (4), translation
of a witness back to a crossing costs a bounded ratio of
weights. There are $O(N)$ translations. This proves (12).

For the whole-cell assertion use the
[overlap argument of Shared Reference §7](paired-intact-shared-reference.md#7-simultaneity-through-whole-cells).
If $S$ is irrational that argument supplies arbitrarily late
cells where, for every gap and step legal at some scale of the
cell, one can take $k=1$ and a common $s$ at distance at least
$1/3$ in the first test of (3). With $X_0$ the first scale of
the cell the crossing site is in
$[2.5572X_0,2.6328X_0]$. It has the required padding even
inside $I_0=[2.557X,2.633X]\cap\mathbb Z$ at all scales $X$
in the cell, since $X/X_0\le1.00002$ and $T=o(X)$ uniformly.
Thus the local theorem applies, and $E=o(1)$ in (12) can
be absorbed by a witness in this plateau.
If $S$ is rational the growing divisibility of $G$ makes
$2^t(2^G-1)S$ integral throughout the scan eventually, by
clearing the odd part of the denominator using the order of
two and the even part by $2^t$. The affine identity gives
exact agreement, so (12) also holds without $E$ in this case.

### A bounded list of witnesses

In the positive case a bounded number of starts, alternatives
and common row sets per gap and step suffice across all their
legal scales in the cell, on decreasing $c$ by a factor two.
Take $c<.1$ and partition the cell into $O(1/c)$ consecutive
pieces with row length ratios at most $1+c/1000$. In each
piece containing a legal scale for this gap and step choose
the witness at the first such scale, with row length $N_*$
and cutoff $L_*$. The padding above places its starts inside
the scan at every scale of the piece.

At every legal scale of the piece $m,G,h$ are fixed and
$L$ is $L_*$ or
$L_*+1$. Thus the complete turns and references are unchanged.
The moving row interval costs at most $2(N-N_*)/N$ in total
variation, changing either gain mean by at most $.008c$.
By the [single-slot estimate in Shared Reference §7](paired-intact-shared-reference.md#retaining-one-witness)
the cutoff change costs $o(1)$ in probability on the original
rows, hence $o(1)$ in each mean. For the individual comparisons
the change at fixed complete discrepancy $Y$ when the omitted
argument changes by $\Delta U$ is at most
$$
        |1-e(Y)|\,|1-e(\Delta U)|
             \le 4\pi^2\|Y\|\,\|\Delta U\|.
$$
Discard the $o(N_*)$ rows where either possible change of
omitted argument exceeds $c/(100\pi^2)$ in circle distance.
Also discard rows below the largest row lower endpoint in
the piece, at most $cN_*/1000$ more. The remaining common
set has more than $(c/2)N$ indices at every legal scale of
the piece and preserves either (1) or (2) with $c/2$.
This also covers arbitrarily tiny discrepancies in (1).

## 8. Limitation of the absolute row bound

Here is an obstruction to demanding an absolute gain on
every counted row in (1) by arguments that hold for arbitrary
common scalars. Keep the true omitted arguments fixed and
replace the complete turns by $f_*(t)=2^t\beta$ modulo one,
using differences of $f_*$ for the complete discrepancies
and adding the fixed omissions to form the modified actual
arguments. This is the [common-scalar model](paired-intact-joint-rate.md#scope-of-sharpness)
since the common integer multiplier of the scalar can be
absorbed into $\beta$.

At a fixed trial choose the digits of $\beta$ at the positions
$jh$, $j\ge1$, to be
$$
                 b_j=(j+\lfloor(j-1)/(2N)\rfloor)\bmod2,
$$
zero elsewhere. If $jh$ is the next digit position after $t$
and $l=jh-t\in[1,h]$, then
$$
            f_*(t+nh)\equiv 2^{-l}b_{j+n}+O(2^{-h})\pmod1
$$
for all the spatial shifts used here. When $2N\nmid j$
the two reference digits are opposite and cover both options
for the remote digit. When $2N\mid j$ the two references
coincide to this precision and every row except possibly
$r=N$ has the same digit on its remote list. For the two
lists in (2) the remote digits are opposite unless
$j+2r-1\equiv0\pmod{2N}$, which occurs on at most one row.
In each case a discrepancy of size $O(2^{-h})$ gives an
absolute gain of size $O(2^{-h})$ by (6), for any omissions.

Yet for $2N\mid j$ and $l=1$ the crossing to $t+2h$ has
distance $1/2+O(2^{-h})$. There are such sites with the
padding of (3) since their spacing is $2T=o(X)$. Thus in
this model even a large crossing need not give either
alternative with two absolute individual gains on a fixed
fraction of rows. The example leaves open what might be
possible using additional properties of the actual totient
series.
