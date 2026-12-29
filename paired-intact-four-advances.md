# Four advances and a simultaneous factor 2.57

For every legal strict trial, one bounded weight gives at
least **$2.57$ times the discrepancy at each reference**,
up to boundary costs. The weight uses only the two measured
cosine lists and the prescribed taper. Every original row,
the original odd pairing and frequency one are unchanged.

Testing three successive preimages of a pair of directions
lowers the threshold for the
[inverse sign argument](paired-intact-inverse-sign.md)
to $.2033$ in the stationary case. At still lower thresholds
we retain more of the margin in the
[adaptive bound](paired-intact-adaptive-weight.md)
using four consecutive advances in ordinary time.
The comparison allows zero discrepancy and does not prove
irrationality.

## 1. Setup

Use [Charge §1](paired-intact-charge.md#1-statement) with its
notation $A_i,Y_i,U_i,C_i,g_i,H_i,\widehat g_i$, taper and
boundary ratio $\mathcal B$ at sufficiently large scale.
Here $i=0,1$, $\rho=\exp(-1/(8\ln2))$, and
$\widehat g_i=\rho-C_i$. Take the fixed taper constant
sufficiently large. We prove that for an absolute $K_*$
one weight $1\le\omega\le K_*$ gives
$$
          \boxed{[g_i]_\omega\ge2.57\,\bar H_i-O(\mathcal B)
                              \qquad(i=0,1).}
$$
As in [Two Edges](paired-intact-two-edges.md), this holds
with denominator one as well. The central plateau permits
dropping the boundary cost at unbounded scales simultaneously
for all trials. The same proof as there gives coefficient
$.5611$ for the absolute matched differences since
$4.58\cdot.5611<2.57$.

For $j=0,1,2$ put
$$
     (c_0,c_1,c_2)=(.63165,.6414,.6508),\qquad
     Q_j=\min_{0\le\theta\le1}\overline{\mathbf1_{
            t<\max I,\ \widehat g_{(\theta)}(t)>c_j}},
$$
where $\widehat g_{(\theta)}=\theta\widehat g_0+
(1-\theta)\widehat g_1$. Only finitely many events occur.
We claim that for some fixed $\eta>0$, if
$Q_j+\mathcal B<\eta$, then both references satisfy
$$
        \bar g_i\ge5.13\bar H_i-b_j,
        \qquad (b_0,b_1,b_2)=(.5598,.6287,.6383).               \tag{1}
$$
All three statements are for sufficiently large scales.
We prove these by contradiction as in Two Edges §5,
taking a failing sequence with $Q_j+\mathcal B\to0$ and
convergent mixtures attaining the minimum. The mixed
measured cosine is at least $\rho-c_j$ outside vanishing
normalized mass.

Take the same limiting remote empirical laws as in Two
Edges §5, including three ordinary predecessors. Each
block has a fixed small fraction of the row interval.
The weight $s$ is the larger of the limiting mixture weights,
and edges run from the heavier endpoint to the other.
Use the same parity laws and angular projections as in
[Inverse Sign §1](paired-intact-inverse-sign.md).
The three projection thresholds to use are respectively
$$
                      .2033,\qquad .1935,\qquad .184 .
$$
Each is strictly below $\rho-c_j$, so fixed sufficiently
small blocks pay the sliding cost with slack.

## 2. A stronger inverse sign test

The stationary result of Inverse Sign §§1–4 holds with
$.20816$ replaced by $.2033$. We take three consecutive
ordinary predecessors in its limiting law. As there, for
each parity and at each time, all directed edges in the
block share the same remote law on that parity.
Write $s\ge1/2$ for the dominant weight and orient each
edge from the dominant endpoint.

The [verifier](experiments/paired_four_advances.py) checks the following
[213 rectangles](experiments/paired_four_advances_lifts.csv) by Inverse Sign §2.
For $s\le306/512$ one edge cannot have distance
$\ge500/1024$. For $(1,e(d)),(-1,e(d))$ and
$0\le d\le1/4$ the two-edge test excludes every such pair
for $s\ge306/512$, and excludes $d\ge184/1024$ otherwise.
The additional exclusions for $s\le306/512$ use the pairs
$$
          (1,-e(d')), \qquad (e(r), e(b+d'))
$$
with
$$
  0\le d'\le\frac{184}{1024\cdot2^u},\qquad
  r\in\frac{1+2\mathbb Z}{2^{u+1}},\quad
  b\in\frac{\mathbb Z}{2^u},\qquad 1\le u\le3.
$$
After the initial two modes (single edge and opposite pair)
the modes are indexed by $u,r,b$ in lexicographic order
with $r,b$ reduced to $[0,1)$. The trailing extra weight
of Two Edges §6 is zero. The maximum upper bound with
interpolation is below $.20328$.

If an opposite pair occurs, normalize to the above orientation
by rotation and reflection. Then $s<306/512$ and
$0<d<184/1024$, the lower bound by the single-edge exclusion.
By stationarity the interval $(0,24/1024)$ is excluded from
adjacent distances as in Inverse Sign §3. Lift the two
edges in common successive predecessor laws, choosing at
each lift the rotation sending the nearer edge's dominant
preimage to one, consistently under squaring. Its weaker
endpoint at depth $u=1,2,3$ must in turn equal $e(d/2^u)$.
In fact, inductively, its other option $-e(d/2^u)$ gives
exactly one of the additional exclusions since the second
edge lifts $(-1,e(d))$. This is impossible at $u=3$ since
$0<d/8<24/1024$. The compactness argument of Inverse
Sign §3 uses the same predecessor tests and closed exclusions.
Its §4 applies unchanged.

Specifically, write $z=e(D_\infty)$ and $W=e(D_L-D_\infty)$.
We have $E[\mathbf1_{W\ne1}zW]=0$ in each limiting block,
where $E$ is the empirical expectation. Thus for $j=0$
the mean gain conditioned off the atom vanishes after
outer averaging, as in Two Edges §7. The off-atom loss is
at most $1.71$ by doubling invariance, and the atom loss
is below $.331$ by Adaptive (5). Their weighted sum is
below $.835\cdot.331+.1651\cdot1.71<.5598$, proving (1)
in this case.

## 3. The other two thresholds

For each threshold use the argument of Two Edges §6. In
the following table $s_0$ is the division point for $s$.

| $j$ | Threshold | $512s_0$ | $D$ | $d$ | $d'$ | Projection lower bound | Arc length $\sigma$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | .1935 | 296 | 464 | 192 | 96 | −.145 | .571 |
| 2 | .184 | 290 | 459 | 212 | 106 | −.26 | .611 |

The verifier checks the [73 rectangles](experiments/paired_four_advances_high.csv)
and [62 rectangles](experiments/paired_four_advances_low.csv)
respectively, with upper bounds below $.193496$ and
$.18372$. The format is that of Two Edges §6, with
the projection lower bound replacing $-.13$.
When $s\le s_0$, the exclusions apply in order to single
edges at distance at least $D/1024$, opposite pairs with
nearer distance at least $d/1024$, and the four possible
predecessor tests from that section up to $d'/1024$.
Since $1024-2D=d'=d/2$, the same one-predecessor argument
gives off-atom cancellation. This suffices as in §2.

When $s\ge s_0$, the individual dominant projections exceed
the respective lower bounds. By the relative cosine
calculation of Two Edges §6, all first endpoints of one
parity lie in an arc of length $\sigma$. For either fixed
reference, write $y=Y_i$, $u=U_i$. In particular on each
limiting block the turn $2^l y$ belongs modulo one to
an arc of length $\sigma$ for each $l=0,1,2,3$, since we
may rotate by the corresponding complete reference at
each time. By the omission law, conditioned off the atom
the $u$ marginal is Haar within each block.

## 4. Interpolated corrections

Use the same $R_0$ and $R$ as in Two Edges §7. View $R_0$
as bilinearly interpolated on the mesh of side $1/104$,
so $R\ge R_0$. For $1\le a\le3$ and $-3\le b\le3$ define
$F_{ab}$ on the same mesh by giving $(i,j)/104$ the
rounded cosine upper value of
$\cos(2\pi(ai+bj)/104)$ used in the verifier.
Interpolate these values periodically and bilinearly.
For $v=(y,u)$ put
$$
 Z(v)=\sum_{l<4}p_l R_0(2^lv)
       +\sum_{a,b}\sum_{l<3} d_{abl}
             \left(F_{ab}(2^lv)-F_{ab}(2^{l+1}v)\right).
$$
The [two coefficient rows](experiments/paired_four_advances.csv), in the
order of §3, give $p_0,\ldots,p_3$ then $d_{abl}$
in lexicographic order, in units of $10^{-5}$ throughout.
The $p_l$ are nonnegative with sum one. Thus the off-atom
mean of $R$ is at least the off-atom mean of $Z$, since
the off-atom law is invariant after outer averaging. No
cosine accuracy is needed for $F_{ab}$, since each
correction has zero mean by this same invariance.

The function $Z$ is bilinear on the mesh of side $1/n$
for $n=832$. For advance $l$ enlarge its arc by $2^l/n$
on each side and round its left endpoint down on the
$1/m_0$ mesh with $m_0=26$. Extend each resulting arc to
length $\sigma+2^{l+1}/n+1/m_0$ from that left endpoint.
Thus both grid neighbors $i/n$ of $y$ have $2^li/n$ in
the enlarged arc for every $l$. For any four such arcs
let $I'$ be the set of all allowed indices $i$. The
verifier shows for every choice with $I'\ne\varnothing$
$$
    \frac1n\sum_{j'=0}^{n-1}\min_{i\in I'}Z((i,j')/n)
             >\begin{cases}.1735& j=1,\\ .1155& j=2.\end{cases}
$$
This bounds the mean of $Z$ conditioned off the atom by
the argument of Two Edges §7. Indeed linearly interpolate
the column minima in $u$ and use its uniform marginal.
The respective losses in the limit are bounded by
$.6573-.165\cdot.1735$ and $.6573-.165\cdot.1155$,
proving (1) in both remaining cases.

For efficiency the verifier starts with $m_0=13$.
Each successful tuple covers sixteen finer tuples obtained
by replacing each coarse left endpoint $j'/13$ by either
$2j'/26$ or $(2j'+1)/26$. Each finer arc is then contained
in its coarse arc. For the $355$ and $39$ remaining tuples
respectively the verifier checks all finer choices.
To minimize over a run of $I'$ use the two largest
power-of-two subintervals anchored at either end. Their
union covers the run.

The integer scale for $Z$ is $64\cdot10^5\cdot104\cdot10^8$,
clearing the bilinear interpolation denominator $64$ and
the three table scales. The unscaled subtotals have absolute
value below $11$, since $0\le R_0\le6$, $|F_{ab}|\le1+10^{-8}$
and $|d_{abl}|\le.0375$. The verifier rounds the scaled array
down after dividing by $2^{32}$ and reverses the scaling in
the final rational bound.

## 5. Choosing a common weight

Take $\eta$ small enough that the unconditional additive
bound $.6425$ from [Two Stars (1)](paired-intact-two-stars.md)
applies whenever $\mathcal B<\eta/2$. If
$\mathcal B\ge\eta/2$, weight one works after increasing
the boundary constant. Otherwise use Two Edges §8, with
$\gamma=2.5701$, $a_*=5.13$ and the choices below.

| Condition | $b_*$ | $p_*$ | $c_*$ |
| --- | --- | --- | --- |
| $Q_0<\eta/2$ | .56 | .231164 | .6262 |
| $Q_0\ge\eta/2$, $Q_1<\eta/2$ | .6289 | .245682 | .63165 |
| $Q_1\ge\eta/2$, $Q_2<\eta/2$ | .6385 | .249454 | .6414 |
| $Q_2\ge\eta/2$ | .6477 | .25308 | .6508 |

For the first row use the discrepancy estimate of Two
Edges §3. On each later row the event of threshold $c_*$
has normalized mass at least $Q_j\ge\eta/2$ for every
mixture, with $j=0,1,2$ respectively. Thus replace the
two small-discrepancy entries in each $D_i$ of Charge §6
by $-CQ_j$ for a sufficiently large fixed $C$. For the
larger discrepancies (1) supplies the required additive
bounds $b_*-.0002$ in the first three rows. Use Two Stars
in the last, weakening $.6425$ to $.6475$. We still have $3.39\rho>\gamma$ and the
verifier checks
$$
         (a_*-\gamma)p_*>b_*,
               \qquad c_*-\gamma p_*-.0001>.0001.
$$
The convex separation proof in Two Edges §8 therefore
applies in every case, with the same normalization and
endpoint options.

## 6. A consequence for sparse Fourier tests

The simultaneous coefficient in
[Fourier Union §8](paired-intact-fourier-union.md#8-stronger-simultaneous-coefficient-using-the-inverse-sign)
may be raised to $.82675$. Indeed replace $.20816$ by
$.2033$ there, taking three predecessors instead of one
and using §2 above. This gives exactly the vanishing
needed for Fourier Union (7). The two ratios in the
large-loss case now have lower bounds
$$
      \frac{\rho-.2033}{1-.2033/.86165}>.826755,\qquad
      \frac{\rho-.83784\cdot.60}{.40}>.8307 .
$$
Both have strict slack. The small-loss and minimax
arguments there are unchanged.
