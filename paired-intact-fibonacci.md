# Simultaneously negative cosine means from a Fibonacci count

At all sufficiently large scales, apart from at most **32 masks in
the entire cube**, every legal gap and step has $\gg X$ starts where
**both** actual cosine means are $\le -d/N$ for some absolute $d>0$.
For a single prescribed gap the bound is **four masks**, uniformly
over all its steps. The empty mask could be exceptional.

In [the individual sign theorem](paired-intact-negative.md) the two
negative values can occur at different starts. To force them at the
same start we count binary choices on a path. When neither
projection vanishes, one of the four choices for two adjacent
bits makes both projections negative. This gives a
Fibonacci bound on the number of words. We use a weighted version
to get many simultaneous successes even after two independent
rotations of the references.

## 1. The path theorem

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) with
the full interval $I$ of consecutive physical starts $t=3n-3+j$,
of length $.078X+O(1)$. Use all the legal gaps $G$ and steps
$h=2p_*\Pi$, both original lengths $L,m$ and all $N$ rows.
For sufficiently small fixed $c>0$ let $J=\lfloor c\sqrt m\rfloor$.
Use the masks $S$ of [the crossing theorem](paired-intact-cross.md),
including the initial band option. Thus one may delete any collection
of the proper-divisor bands $(2^{j-1},2^j]$ for $J\le j\le 2J$,
and independently the initial band $1<d\le 2^{J-1}$. Use the same
mask at both lengths and write $V_S$ for the retained table.

Write $e(x)=\exp(2\pi\mathrm i x)$ and $\Delta_u f(t)=f(t+u)-f(t)$.
For the trial in question put
$$
 \begin{aligned}
 Y_{S,k}(t)&=\sum_{a=1}^k 2^{-a}V_S(t+a),\qquad Y_S=Y_{S,\infty},\\
 A_k(t)&=e(\Delta_h\Delta_G Y_{S,k}(t)),\\
 M(t)&=\frac1N\sum_{r=N}^{2N-1} A_L(t+2rh),\qquad
 R_i(t)=A_m(t+ih),\\
 C_i(t)&=\Re(M(t)\overline{R_i(t)}),\qquad
 P_i(t)=\frac{M(t)\overline{R_i(t)}}{N^{-1}+|M(t)|},\quad i=0,1 .
 \end{aligned}
$$

**Theorem.** There are constants $a,d>0$ and a fixed positive
integer $b$ for which each row of the table holds at all sufficiently
large scales. Outside the exceptional masks, for every indicated
gap and every legal step, at least $aX$ starts $t$ have the following
property. The path $t+vh$, $0\le v<b$, lies in $I$, and for every
pair of unit complex numbers $\kappa_0,\kappa_1$ there are **more
than $\delta b$** indices $v$ with
$$
               \Re(\kappa_i P_i(t+vh))\le-d
                             \qquad(i=0,1).                     \tag{1}
$$

| Legal gaps | $\delta$ | Maximum number of exceptional masks | Maximum affine dimension of exceptions |
|---|---:|---:|---:|
| All | $.0035$ | $32$ | $5$ |
| All with $G\le .016X$ | $.0004$ | $4$ | $2$ |
| Any single prescribed $G$ | $.01$ | $4$ | $2$ |

The exceptional set is common to all trials in each row at that
scale. In the last row it may depend on the prescribed gap.
Affine dimension refers to the real indicator vectors of the masks.

In particular take $\kappa_0=\kappa_1=1$. Each site belongs to at
most $b$ paths, so at least $\delta aX$ distinct starts $z$ satisfy
$$
              \max_{i=0,1} C_i(z)\le-d(N^{-1}+|M(z)|).
$$
This uses the original frequency one and the actual finite means.

## 2. A finite set of translates inside the scan

Fix one row of the table. Use $r=7$ for the first row and $r=4$
for the others. It suffices to exclude $r$ affinely independent
failing masks. Suppose on a sequence with $a,d\to0$ that each such
mask $S_s$ has a legal gap $G_s$ and step $h_s$ with only $o(X)$
successful paths. In the last row all $G_s=G$. We will fix $b$
large, then $\epsilon>0$ small, then $c$ sufficiently small for
the resulting bounds on the number of translates. All are fixed
before the scale limit.

Set $H_s=2Nh_s$. We use $H_s=o(X)$ and $G_s\le .075X$.
For the first two rows take the generators $h_s,H_s,G_s$ and
put $G_*=\max_s G_s$. For the last row take only $h_s,H_s$
and put $G_*=0$. In this case we shall take the common gap
difference before counting vertices.

Let $D_k$ consist of the distinct sums of these generators with
integer coefficients in $[0,k)$. A positive $k$ bounded solely in
terms of $r,\epsilon$ satisfies
$$
                        |D_{k+2}|\le (1+\epsilon^2)|D_k|.
$$
Otherwise iteration from $k=1$ would contradict $|D_k|\le k^{3r}$.
For each of the $3r$ shifts $h_s,H_s,2H_s$, at most
$\epsilon^2|D_k|$ members of $D_k$ leave $D_k$ under the shift,
by injectivity into $D_{k+2}$.

Use the integer interval $I'=[2.55605X,2.63395X]$, of length
$.0779X+O(1)$. For each integer $y$ form the bases
$E_y=\{x\in D_k:y+x\in I'\}$. The vertex set $V_y$ is the union
over $x\in E_y$ and all $s$ of
$$
 \begin{cases}
  \{x,x+h_s,x+G_s,x+h_s+G_s\} &\text{in the first two rows},\\
  \{x,x+h_s\} &\text{in the last row}.
 \end{cases}
$$
Every such vertex $v$ belongs to $D_{k+2}$ and $y+v$ belongs
to $I'$ extended to the right by $G_*+\max_s h_s$. Hence
$$
 \sum_y |E_y|=|I'|\,|D_k|,\qquad
 \sum_y |V_y|\le (|I'|+G_*+\max_s h_s)|D_{k+2}|.
$$
Let $F_y$ consist of those $x\in E_y$ for which at least one of
$x+h_s,x+H_s,x+2H_s$ lies outside $E_y$ for some $s$. Then
$$
                 \sum_y |F_y|\le (3r\epsilon^2+o(1))\sum_y |E_y|.
$$
Indeed the exits from $D_k$ have already been counted. For each
remaining shift and base, exits from $I'$ cost $o(X)$ choices of $y$.

Choose $y$ by averaging so that $n=|E_y|>0$ and, writing
$E=E_y$, $V=V_y$, $F=F_y$,
$$
        \frac{|V|+\epsilon^{-1}|F|}{n}
            \le 1+\frac{G_*}{.0779 X}+O_r(\epsilon).            \tag{2}
$$
This does not require fitting the entire set $D_k$ in the scan.

For each $s$ decompose $E\setminus F$ into maximal runs with
spacing $h_s$. The successor of the last base of each run lies
in $F$, so there are at most $|F|$ runs. Divide each run into
paths of $b$ sites, ignoring the final incomplete piece.
Including $F$, the number $L_s$ of ignored bases is at most
$b|F|=O_r(b\epsilon n)$. At every chosen path site $x$ the
three successors $x+h_s,x+H_s,x+2H_s$ belong to $E$.

## 3. The conditional law on this set

Take the base $t=y+u$ for a uniform integer $0\le u\le .00001X$.
For every $x\in E$ we have
$$
                   2.55605X\le t+x\le 2.63396X .
$$
The endpoints of $I$ are $2.556X+O(1)$ and $2.634X+O(1)$.
Thus the selected paths are in the scan with fixed positive
slack, including after any fixed ordinary time translation.
Only the bases need to be in $I$. All raw columns used below
are at physical positions $\asymp X$.

For each trial $s$ at each $x\in E$, take
$$
 U_{s,x}=A_\infty(t+x),\quad A_{s,x}=A_L(t+x),\quad
 W_{s,x}=A_{s,x}/U_{s,x},\quad B_{s,x}=N M(t+x)
$$
with $A_k,M$ for that trial. Compactify $B$ by $B/(1+|B|)$,
using points on the unit circle to represent infinity with a
direction. Let $\mathcal V=V$ for the first two rows and
$\mathcal V=V\cup(V+G)$ for the last. Include the raw units
$$
 Q_{s,x}=e(Y_{S_s}(t+x)),\qquad
 O_x=e((Y_{\varnothing,L}-Y_\varnothing)(t+x)),
                           \qquad x\in\mathcal V.
$$
For $x\in V$ put
$$
 T_{s,x}=
 \begin{cases}
 Q_{s,x} &\text{in the first two rows},\\
 Q_{s,x+G}/Q_{s,x} &\text{in the last row}.
 \end{cases}
$$
Thus $U_{s,x}$ is the multiplicative mixed difference of $T_s$
in the first two rows, and $T_{s,x+h_s}/T_{s,x}$ in the last.

Pass to a subsequential joint weak limit with all integral
ordinary translates of $t$, fixing the finite order and incidence
patterns. We may also fix the limit of $G_*/X$. As in
[the individual proof §§1–2](paired-intact-negative.md), the
law is stationary under ordinary advance and each unit variable
squares at the next time. This is exact for the complete columns.
For finite edges and raw omissions it follows from the vanishing
mean circular cost of an entering slot. In this limit $W_{s,x}$
is the multiplicative mixed difference of $O$ at the original
four corners for that trial. The deleted part of an omitted turn
is uniformly $O(2^{4J-L})=o(1)$.

Two time-zero laws will be used.

* The distinct $O_x$ are independent with common law
  $\rho^{1/4}\delta_1+(1-\rho^{1/4})\mathrm{Haar}$,
  where $\rho=\exp(-1/(8\ln 2))$. This is the raw vertex
  calculation in [the nearby-offset proof §6](paired-intact-nearby.md#6-extra-omissions).
* The ratios $Q_{s,x}/Q_{1,x}$ for $2\le s\le r$ and
  $x\in\mathcal V$ are independent Haar units, jointly
  independent of $O$, by [the nearby-offset estimate](paired-intact-nearby.md#1-conditional-haar-law)
  with complete lengths and the opposite sign.

For both facts all offsets are multiples of the primorial
through $\sqrt{\ln\ln X}$ by the legal gap and step conditions.
This product eventually exceeds $(\ln m)^4$ by the prime
number theorem, giving the required spacing. The number of
offsets is bounded before $c$ is chosen. One can subtract
the least offset from every offset and add it to $t$, preserving
the averaging interval length. In a nonzero Fourier test at
least one vertex has a nonzero band coefficient vector, since
the differences of the mask indicator vectors are linearly
independent. The nearby-offset estimate allows distinct
combinations involving gaps to be less than $20J$ apart.

In the limit condition on every $O_x\ne1$. This event has
positive probability and is invariant modulo null sets under
ordinary advance, so the conditioned law is stationary. The
coordinates of $O$ are now independent Haar units. The vector
$$
                 (T_{s,x}/T_{1,x}:2\le s\le r,\ x\in V)        \tag{3}
$$
still has independent Haar entries independent of $O$.
For the last row this follows by taking a common gap difference
of the raw ratios. In each nonzero Fourier test the least active
vertex for any active mask contributes a nonzero coefficient,
since the gap is positive. Similarly in **each single trial**
the $n$ entries of $W_s$ are independent Haar by the least
active corner of a mixed difference. We need no independence
between the different $W_s$.

For one prescribed gap there is also a direct proof of (3).
The bases in $V$ are then spaced by at least $2\Pi$, since
$G$ was omitted from the generators. In a nonzero Fourier test
of (3), the least active base has a nonzero signed band vector
by affine independence. Its early slots are separated from
all the other active columns by the bounds $2\Pi>20J$ and
$G>20J$. The isolated least column argument of
[the individual proof §2](paired-intact-negative.md#2-conditioning-the-limit)
therefore applies directly, even if other columns overlap. Use
the [signed band estimate](paired-intact-bands.md), or for the
initial band alone use the [single-cutoff estimate (4)](paired-intact-gram.md#2-a-bound-for-all-separations-between-cutoffs)
with lower cutoff one and $j=J-1$, as in
[the crossing proof §4](paired-intact-cross.md#4-cancellation-after-differencing).

## 4. What a failing path permits

Fix one trial, omitting $s$ from the notation, and let $p\le n/b$
be its number of chosen paths. In the conditioned law, at every
ordinary time on each such path, there exist unit rotations
$\kappa_0,\kappa_1$ for which
$$
              \max_{i=0,1}\Re(\kappa_i B_x\overline{U_{x+ih}})
                               \ge 0                            \tag{4}
$$
at all sites $x$ of the path with at most $\lfloor\delta b\rfloor$ exceptions.
At infinity use the direction of $B_x$.

Indeed the starting site of each path is uniform on an interval
of length $\asymp X$ inside $I$. Only $o(X)$ starts satisfy
the path conclusion, so with probability tending to one the
conclusion fails on every one of these finitely many paths.
In (1) we have exactly $P_i=B\overline{R_i}/(1+|B|)$.
Replacing $R_i$ by the complete reference costs $o(1)$ uniformly
after this normalization, by the length-$m$ tail estimate in
[the crossing proof §2](paired-intact-cross.md#2-a-common-consequence-of-either-failure).
Compactness of the rotations and the finite choice of exceptional
sites give (4) in the limit, before conditioning and hence also
afterward. The rotations can depend on the path and time.

Within each of the two parity lines of a path, sliding gives
$$
                     B_{x+2h}-B_x=A_{x+2H}-A_{x+H}.             \tag{5}
$$
Here $H=2Nh$. This is exact at finite scale whenever the two
sites are on the path, with the two right-hand bases in $E$
by construction. In the limit the entire parity line is finite
and satisfies (5), or is infinite with a common direction.

Use entropy rates in bits per ordinary advance, denoted by
$\mathsf h$. We use the chain rule and the algebraic counting
rule in [the individual proof §4](paired-intact-negative.md#4-entropy-facts).
In particular conditioning on an array means conditioning on
its entire trajectory. The present binary symbols given the
future of a doubling array specify the choice between two
antipodal roots at each entry. For the conditional rate it
suffices to count symbols on a maximal algebraically independent
subset over the field generated by the conditioning trajectories.
Its lexicographically first choice is invariant and costs zero
rate. The remaining coordinates are algebraic over that subset
and the field, so their time-zero values have only countably
many choices given the trajectories of the subset and the
conditioning arrays.

Let $Z$ count the zero $B_x$ on the chosen paths at time zero.
First,
$$
                      \mathsf h(A)\le n-\mathbb E Z+2p.         \tag{6}
$$
Each consecutive pair of zeros in a parity line gives a linear
relation on $A$ by summing (5) over the intervening half-open
interval. The sets of bases of those intervals, in steps of
$2h$, are disjoint over all pairs, lines and paths. In any
nonzero linear combination of the relations, the least interval
start $x$ used contributes a unique least term at $x+H$.
Thus we have at least $Z-2p$ independent relations. They bound
the size of an algebraically independent subset of $A$ pointwise,
which gives (6) without a cost for describing the zero set.

Next apply the counting rule to $W$ over the field generated
by the trajectory of $A$. Let $D\subset E$ denote the indices
of the independent subset. Given that trajectory, $D$ and the
future of $W$ on $D$, each $U_x=A_x/W_x$ for $x\in D$ has
two antipodal possibilities, and the actual $U_x$ on $D$ are
algebraically independent over the field.

On one finite parity line, for a fixed $i$, write the rotated
vectors in (4) as $z+\kappa_i c_x$, where $z$ is the rotated
initial vector and the offsets $c_x$ are known from (5).
For each tested $x+ih\in D$ the signs of its two options are
specified by one real linear form in the four real coordinates
of $z,\kappa_i$. Include forms giving the real and imaginary
parts of each vector to distinguish zero vectors. As in
[the individual proof §7](paired-intact-negative.md#7-both-reference-directions-on-one-short-path),
this arrangement has $O((b+1)^4)$ faces of all dimensions.
On an infinite line only the rotated direction is needed.
Specifying all the realized faces costs $O(p\log_2(b+2))$ bits.

There are at most three independent tested coordinates perpendicular
to nonzero vectors per line and reference. Indeed for such a
coordinate
$$
             U_{x+ih}^2=-\frac{z+\kappa_i c_x}
                                   {\overline z+\kappa_i^{-1}\overline{c_x}} .
$$
The field is closed under conjugation, and adjoining
$z,\overline z,\kappa_i$ adds at most three to its transcendence
degree. At infinity one generator suffices.

## 5. The weighted Fibonacci bound

Use the adjacent pairs $x,x+h$ internal to each path. Cut a path
at a pair if $B_x=0$ or if a tested coordinate in $D$ at the
pair is perpendicular to a nonzero projecting vector. All cuts
are determined by the faces just given. There are at most
$Z+O(p)$ resulting pieces over all paths. Within each piece
discard the coordinates outside $D$, keeping the runs of
consecutive coordinates in $D$.

For each remaining adjacent pair exactly one of the four choices
of its two bits makes both projections strictly negative.
By (4) the actual word uses this choice at most $\delta b$
times per path. With no violations allowed a run of $k$ sites
would give at most $F_{k+2}$ words, where $F_1=F_2=1$ are the
initial Fibonacci numbers. Indeed each previous word has at most
one extension plus a possible second extension for one specified
old last bit. The words ending in that bit number at most the
count for the run shortened by two sites.

For $0<q<1$ weight the violating pair by $q$ and the other three
pairs by $1$. Give a word the product of its pair weights.
The total weight on one run of $k\ge1$ sites is at most
$2\mu^{k-1}$, where
$$
               \mu=\frac{1+q+\sqrt{(1-q)^2+4}}{2}.
$$
Indeed each successive transition matrix is obtained by row
and column permutations of the matrix with rows $(1,1),(1,q)$.
Its Euclidean operator norm is $\mu$, and the two boundary
vectors of ones have norm $\sqrt2$.

In a piece of length $l$ containing $j$ sites outside $D$
there are at most $j+1$ runs. The product of their total
weights is at most
$$
                 \mu^{l-j}(2/\mu)^{j+1}\le\mu^{l+1},
$$
since $\sqrt2<\mu<2$. This counts choices only on $D$ and
requires no description of the discarded symbols. Over all
pieces every admissible word has weight at least $q^{\delta n}$.
Thus, given the faces, the number of possible words on $D$ is
at most
$$
              2^{L_s}q^{-\delta n}\mu^{n+Z+O(p)} ,
$$
where the power of two allows for the ignored bases. In
particular one need not specify which sites violate (4).
Taking conditional entropy gives
$$
 \begin{aligned}
 \mathsf h(W\mid A)&\le \lambda n+(\log_2\mu)\mathbb E Z
                                   +O(L_s+p\log_2(b+2)),\\
 \lambda&=\log_2\mu-\delta\log_2 q .
 \end{aligned}
$$

Since $\mathsf h(W)=n$, $U=A/W$ and $W$ is determined by $O$,
the chain rule and (6) yield
$$
 \begin{aligned}
 \mathsf h(U\mid O)
    &\le \mathsf h(A\mid W)
      =\mathsf h(A)+\mathsf h(W\mid A)-n\\
    &\le \big(\lambda+O_r(b\epsilon+\log_2(b+2)/b)\big)n .
 \end{aligned}                                               \tag{7}
$$
Here the coefficient $\log_2\mu-1$ of $\mathbb E Z$ is negative.
The relations from zero sums thus cover the lost sign tests.

## 6. Recovering the vertex ratios

Give the $r$ complete edge arrays on $E$ and, for each trial,
the $T_s$ entries on $V\setminus E$. These determine $T_s$ on
$E$ in descending order of the physical offsets. In the first
two rows use
$$
          T_{s,x}=U_{s,x}
                \frac{T_{s,x+h_s}T_{s,x+G_s}}{T_{s,x+h_s+G_s}} .
$$
In the last row use $T_{s,x}=T_{s,x+h_s}/U_{s,x}$. All
required vertices on the right are strictly larger than $x$.

Consequently we recover (3), whose conditional rate given $O$
is $(r-1)|V|$. The time-zero independence in §3 suffices for
independence of the trajectories, by stationarity and squaring
from the earliest queried time. Products and quotients here are
fixed integer combinations of angles. Given the input angles
to $k$ binary places, each output has uncertainty $O(2^{-k})$,
so passing to such combinations costs zero additional rate.
Thus
$$
          (r-1)|V|\le\sum_{s=1}^r\mathsf h(U_s\mid O)+r(|V|-n).
$$
By (2) and (7), writing $\gamma=\lim G_*/X$, we obtain
$$
      r(1-\lambda)\le 1+\gamma/.0779
                      +O_r(b\epsilon+\log_2(b+2)/b).           \tag{8}
$$

The following choices give a strict contradiction in each row.
Here $\widehat\mu$ and $\widehat\lambda$ are strict upper bounds.

| Gaps | $r$ | $\delta$ | $q$ | $\widehat\mu$ | $\widehat\lambda$ | Upper bound on $\gamma$ |
|---|---:|---:|---:|---:|---:|---:|
| All | $7$ | $.0035$ | $.02$ | $1.6236$ | $.7190$ | $.075$ |
| Short | $4$ | $.0004$ | $.0024$ | $1.6187$ | $.6984$ | $.016$ |
| One prescribed | $4$ | $.01$ | $.057$ | $1.6341$ | $.7499$ | $0$ |

For exact checks, $\widehat\mu>1$ and
$(\widehat\mu-1)(\widehat\mu-q)>1$ in each row.
The two remaining inequalities can be checked by clearing
denominators.
$$
 \widehat\mu^{10000}< 2^{10000\widehat\lambda} q^{10000\delta},
 \qquad r(1-\widehat\lambda)>1+\gamma/.0779 .
$$
Choose $b$ sufficiently large and then $\epsilon$ sufficiently
small to preserve these strict margins in (8). After fixing
the resulting finite grid bounds choose $c$ sufficiently small
for §3. The contradiction excludes the posited sequences,
giving positive constants $a,d$ by taking common minima over
the three rows.

Finally the failing mask vectors have affine dimension at most
$r-2$. On any affine space of dimension $k$ there are $k$
coordinate projections making an injective map to $\mathbb R^k$,
by choosing independent rows of a basis matrix for its direction
space. Thus at most $2^{r-2}$ binary mask vectors can fail.
