# A quarter threshold and simultaneous factor 2.525 at both references

Keep [Charge §1](paired-intact-charge.md#1-statement) at
every legal strict gap and step, with frequency one, every
original row and the original odd pairing. One weight
$1\le\omega\le K$ with $K$ an absolute constant satisfies
$$
             \boxed{[g_i]_\omega\ge2.525\bar H_i-O(\mathcal B)
                         \qquad (i=0,1).}
$$
As there, the weight uses only the two finite measured cosines
on the scan and the prescribed taper. With this same weight,
the lower bound in terms of the absolute matched differences of
[Adaptive Pair §7](paired-intact-adaptive-pair.md) has coefficient $.5513$,
since $4.58\cdot.5513<2.5252$ and the proof has that much
slack. The positive-weight dichotomy of Charge §7 applies.
Separate weights give the split marked-trial coefficient
$2.205$ and cosine-loss coefficient $.6395$ in that section.
All intact comparisons retain the denominator-one and
unbounded-scale endpoint options by the same proofs.

Sections 1–4 use a test on two directed edges against
one remote law and [Inverse Sign](paired-intact-inverse-sign.md)
to reach coefficient $2.502$. Sections 5–8 keep the margin
in the [Adaptive](paired-intact-adaptive-weight.md) potential
on restricted arcs to give the further improvement.
The complete discrepancies may still vanish. These estimates
do not establish irrationality.

## 1. Two edges at once

Use $s\ge1/2$, $q=1-s$, $B_j=\mathbb E Z^{2^j}$ as in
Charge §2. Suppose the inequalities
$$
       \Re\big(\overline{B_j}(sx^{2^j}+qy^{2^j})\big)>1/4
                     \qquad(0\le j<4)
$$
hold for each specified oriented edge $(x,y)$. Then

* For $s\le9/16$, one edge has
  $\operatorname{dist}(x,y)<.4$.
* For $s\ge9/16$, two edges $(x,y),(x',y')$ against the **same**
  remote law have $\operatorname{dist}(x,x')<.4$.

The [integer verifier](experiments/paired_two_edges.py) with
[1104 boxes](experiments/paired_two_edges.csv) checks the assertions.
For one edge rotate and reflect so $x=1,y=e(d)$ with
$.4\le d\le.5$ in a counterexample. The three weights
$.861,.062,.077$ give an upper bound below $.247$ for
the corresponding weighted projection, contrary to the
hypothesis.

For two edges rotate and reflect so
$$
             x=1,\qquad x'=e(d),\qquad y=e(b),\qquad y'=e(c)
$$
for $.4\le d\le.5$ and $0\le b,c\le1$. With $Z=e(u)$
the weighted sum of the eight tests is the expectation of
$$
        s(L(u)+R(u-d))+q(L(u-b)+R(u-c)),
$$
where
$$
      L(u)=\sum_{j=0}^3 l_j\cos(2\pi2^ju),\quad
      R(u)=\sum_{j=0}^3 r_j\cos(2\pi2^ju).
$$
Weights are nonnegative with total one. Each row gives
interval endpoints for $s$ in units $1/160$, then for
$d,b,c$ in units $1/320$, then $l_j$ and $r_j$ in units
$10^{-5}$. The verifier checks disjoint interiors and full
total volume, hence coverage by closed boxes. It checks both
endpoints in $s$ and mesh $1/320$ in the four angular
variables, maximizing independently over $d,b,c$ for each
$u$. The separate interpolation costs sum to at most
$$
      \frac5{320^2}\sum_{j=0}^3 4^j((2-s)l_j+2r_j).
$$
Indeed $u$ pays each weight once, $d$ pays $s r_j$, and
$b,c$ pay $q l_j,q r_j$. This uses the same folded Taylor
estimates and interpolation as Charge §2. The one-edge
case takes $R=0$ and uses just $u,b$. In both cases the
expression is affine in $s$ and the scaled vertex sums are
below $8\cdot160\cdot10^5(10^8+1)<2^{62}$ in absolute value.
The maximum upper bound in the two-edge test, including
interpolation, is below $.249962$.

## 2. The two-chain lemma above a quarter

The conclusion of Charge §3 holds for every fixed $A>1/4$.
At each site the dominant individual projection is positive
at every advance by the two-time argument of Inverse Sign §5.
Therefore the distinguished distance can never merge to zero
from a positive initial value. Suppose it starts at least
$1/4$. It then reaches $1/4$ or above at arbitrarily late times.

For $s\ge9/16$ the second test of §1 immediately puts every
same-parity distance below $.4$ at every advance. For
$s\le9/16$ the first test puts each adjacent distance below
$.4$ at every advance. In this latter case each adjacent
distance eventually belongs to $\{0,1/3\}$ by Charge §2.
Pass to a subsequential limit along advances when the
distinguished distance is at least $1/4$, keeping both chains
and the pushforwards of the two remote probabilities. All
adjacent distances are now zero or $1/3$.

In this latter limit every dominant individual projection is
above $.171$. This is immediate for equal endpoints. Otherwise
rotate and reflect so $x=1$, $y=e(1/3)$. Put
$$
   t=2s-1\in[0,1/8],\qquad
   K=s-q/2=(1+3t)/4,\qquad g=q\sqrt3/2,\qquad
   H=\sqrt{K^2+g^2}=\sqrt{1+3t^2}/2.
$$
If the rotated mean $\mu=u+iv$ has $u\le.171$, then
$K u+g v>1/4$. The next mixed projection is at most
$$
    H(1-|\mu|^2)+\Re((K+ig)\mu^2)
       = H-(\sqrt{H+K}\,v+\sqrt{H-K}\,u)^2 .
$$
But
$$
 \begin{aligned}
 g v+(H-K)u
   &>1/4+(H-2K)u\ge 1/4-1.5\cdot.171 t\\
   &\ge H-\tfrac14-\tfrac38t
     \ge\sqrt{(H-K)(H-1/4)} ,
 \end{aligned}
$$
since $1/2\le H\le1/2+3t^2/4$, $-1.5t\le H-2K\le0$.
As $g=\sqrt{(H-K)(H+K)}$, the next projection is below
$1/4$, impossible. This proves the claimed $.171$.
Averaging two dominant projections on the same parity
and using Charge (3) therefore puts their distance below
$.4$ at every advance.

In both ranges the proof of Charge §3 now applies unchanged.
Indeed each same-parity distance eventually belongs to
$\{0,1/3\}$ and the distinguished one stays $1/3$. Take
one more limiting advance. At most two directions occur on
each parity by positivity. Both the two-against-two matching
and the two-against-one calculation of Charge §3 use only
$A>1/4$, giving the contradiction.

## 3. The discrepancy estimate

In Charge (2) use threshold $.6262$ for $E_\theta$ and
replace the division at $s=.543$ by $s=.6$. Keep
$\delta=10^{-6}$, so
$$
         a=\rho-.6262-2\delta>\rho/4>.208 .
$$
Use depth $K$ at both distinguished starts as in Inverse
Sign §6, with depth zero requiring avoidance of $E_\theta$
before the final start and thus mixed actual cosine at least
$\rho-.6262$. The same argument of Charge §4 gives its (7)
with the new $a$. Inverse Sign §6 gives (8) there because
$a>\rho/4$. Passing to a limit along any subsequence of
arbitrarily late large distinguished distances would contradict
§2 above, since $a/\rho>1/4$. Thus the distinguished distance
eventually vanishes.

If $s\ge.6$ the two-time argument of Charge §2 at level
$.208$ gives dominant positivity since
$$
   (1-.416\sqrt{.6/.4})^2-2(.2)(.208)^2/.4<.208 .
$$
This excludes merging. For $s\le.6$ each adjacent distance
avoids $1/2$ since there the mixed direction has modulus at
most $2s-1\le.2$. Hence a positive adjacent distance never
merges. At least one distinguished adjacency starts positive
as in Charge §4 and has infinite sum over the ordinary
advances. The interval charging in Charge §5 applies verbatim,
since the extra depth costs only a $K$-dependent constant for
fixed $K$ by Inverse Sign §6. This proves the strengthened
form of Charge (2).

## 4. Constants for common weights

Use Charge §§6–7 with the new threshold $.6262$ and the
following replacements.

| Comparison | $\gamma$ | $p_*$ | $c_*$ |
| --- | --- | --- | --- |
| Original | 2.5021 | .25021 | .6262 |
| Split | 2.2051 | .22486 | .4961 |
| Cosine loss | .63955 | .97873 | .6262 |

Keep $Q$ defined using $.6255$ as before. In the central
range the smaller weight is at least $.4$, still enough
for $-.1\theta+(1-\theta)\ge0$. Keep the same $a_*,b_*$
and replace $.0005$ in the payoff by $.00004$, $4000C$
by $50000C$. The [verifier](experiments/paired_two_edges.py) checks these
comparisons, including
the negative discriminant for the split choice from Charge §7. The same weight as the original row also gives
$.5463$ times each absolute matched difference by
$4.58\cdot.5463<2.5021$. The marked dichotomy and the
endpoint options persist.

## 5. A better additive bound when one mixture is small

Let $Q_\theta$ be the normalized taper mass on starts
before the last with $\widehat g_{(\theta)}>.6378$.
There exists a fixed $\eta>0$ such that whenever
$\min_\theta Q_\theta+\mathcal B<\eta$, at all sufficiently
large scales one has **both**
$$
                    \bar g_i\ge5.13\,\bar H_i-.6453 .
                                                                  \tag{1}
$$
We prove this by compactness. If not, take a sequence with
$\mathcal B\to0$ and $Q_\theta\to0$, keeping the dominant
index and taking limits of $s\ge1/2$. On all but vanishing
taper mass the mixed measured cosine is at least
$\rho-.6378>.197$. Work in one of the two closed ranges
separated at $s_0=296/512$.

Fix $J$ with $\rho-.6378-2/J>.197$. For a taper-distributed
reference start $t$ keep the $J$ equal empirical blocks
of its remote rows, dropping $O(J)$ rows. Use the limiting
joint laws of [Inverse Sign §§1–4](paired-intact-inverse-sign.md)
inside each block, with all fixed translates by multiples
of $h$. Keep also the two complete reference directions at
$t,t+h$. The entering-slot estimate and the ordinary unit
translation of the taper give outer stationarity under
squaring, also with the references. One ordinary predecessor
can be included. All fixed translates of the lower cosine
hypothesis hold outside vanishing mean exceptional mass
since translating by $O(T)$ costs at most a fixed factor
plus $O(\mathcal B)=o(1)$. Thus within each remote block
every supported oriented edge satisfies (1) of Inverse Sign
at level $.197$ after sliding within the block, with one
remote probability for each parity as there. This uses no
invariance of the taper under shifts of size $T$.

## 6. Two angular conclusions

For $s\le s_0$ the off-atom means vanish exactly as in
Inverse Sign §§2–4. In its certificate replace $301,466,184,92$
by $296,464,192,96$ respectively and keep only the
$s\le s_0$ case. The first exclusion gives $D<464/1024$
so stationarity excludes $(0,96/1024)$ from the adjacent
distance supports. The second exclusion for a common weaker
endpoint forces nearer angle $d<192/1024$. At a predecessor
the closer edge cannot have distance $d/2$, while the
other lift is excluded by the last test. The compactness
and exponential moment proof there applies unchanged.

For $s\ge s_0$ the dominant projection at every edge
exceeds $-.13$. Indeed the [certificate](experiments/paired_arc_margin.csv)
and [verifier](experiments/paired_arc_margin.py) check the three preceding
exclusions by Inverse Sign's six modes. A seventh mode
is the ordinary single edge at signed distance $d$
reflected to $[0,1/2]$. With $x$ denoting the remote
angle relative to the dominant endpoint, it gives four
weights $h_j\ge0$ summing to one and $v\ge0$ such that
$$
   \sum_{j<4}h_j\big(s c(2^jx)+(1-s)c(2^j(x-d))\big)
                   +v(-.13-c(x))<.197 .
$$
The last table entry on each line is $v$ in units $10^{-5}$,
zero on the first six modes. All other conventions and
interpolation costs are those of Inverse Sign §2, adding
$5v/1024^2$ and a half-turn translation for $-c(x)$.
The upper bound over 62 rectangles is below $.1964$.

Consequently all first directions at either parity in
the block belong to an arc of length below $.565$ at
each advance. Indeed if the remote mean has modulus $B$
and a direction makes angle $x$ with the mean, then
$$
   Bc(x)\ge \max\{- .13, (.197-(1-s)B)/s\},\qquad
       c(x)\ge\frac{-.13(1-s)}{.197+.13s}>\cos(.565\pi).
$$
The last inequality uses $s\ge s_0$. Every site is a first
endpoint, using the orientation of Inverse Sign. In particular
for each fixed reference separately, the complete difference
$y=Y_i$ satisfies
$$
             2^l y\bmod1\in I_l\qquad(l=0,1,2)
$$
on the limiting block, with three arcs of length at most
$.565$. Rotate by the complete reference and its powers.

## 7. Keeping the potential margin

Use [Adaptive §2](paired-intact-adaptive-weight.md)
at either fixed reference, with its same potential table,
$t_*=104$, $\epsilon_*=3\cdot10^{-6}$ and $u=U_i$. In
the limiting laws $e(u)=W$ since the reference tail vanishes.
The atom $W=1$ has mass $\rho$, and conditioned off it
the $u$ marginal is Haar on each block. Both pieces after
outer averaging are invariant under simultaneous doubling
of $(y,u)$.

For $s\le s_0$ the mean gain on the off-atom piece is
zero. Indeed the mixed moment of $zW$ on that piece vanishes
in each remote block by §6, and multiplying by the fixed
complete reference preserves zero. On this piece the mean
of $\|y\|$ is at most $1/3$ by invariance and the pointwise
bound $2\|y\|+\|2y\|\le1$. Thus the loss from $5.13\|y\|$
there is at most $1.71$. On the atom the first potential
of Adaptive has loss below $.331$. Their weighted average
is strictly below $.6453$.

For $s\ge s_0$ let $R$ denote the continuous margin of
the second inequality of Adaptive (5). Thus for the potential
$\Phi$ (called $W$ there),
$$
 R(y,u)=1-c(y+u)-5.13\|y\|+\Phi(y,u)-\Phi(2y,2u)
                       +C(u)+10/t_*^2+\epsilon_* .
$$
Let $R_0$ be its values on the mesh of side $1/t_*$ after
removing the term $10/t_*^2$ and rounding the cosine upwards
as in the verifier. Its bilinear interpolation is everywhere
a lower bound for $R$ by the same derivative calculation
as Adaptive. Consequently the three-time average
$$
            \frac13\sum_{l=0}^2 R(2^l y,2^l u)
$$
is bounded below by the bilinear interpolation, on mesh of
side $1/n$ with $n=4t_*=416$, of the array $S$ of three-time
averages using the interpolated $R_0$.

For interpolation both grid neighbors $i/n$ of $y$ obey
$$
  2^l i/n \pmod 1\in J_l,\qquad l=0,1,2
$$
where the $J_l$ are three fixed arcs of length $5/8$
with left endpoints on the $1/26$ mesh. Indeed enlarge
each $I_l$ by $4/n$ at both ends and round its left endpoint
down on this mesh, using $.565+8/n+1/26<5/8$.
Let $I'$ be the set of allowed indices. The verifier
checks all $26^3$ choices with nonempty $I'$, obtaining
$$
          \frac1n\sum_{j=0}^{n-1}\min_{i\in I'}S_{i,j}
                       >.075 .
$$
The minimum computed is above $.07519$. All tests use
integers with the cosine scale $10^8$, clearing $104$ for
the linear term and $16\cdot3$ for the interpolation and
three-time average. Since $u$ is uniform on the off-atom
piece, even with $y$ depending on $u$ this lower bounds
the conditional mean of the three-time margin. Indeed
interpolate the column minima linearly in $u$ and integrate
by the trapezoidal rule.

By stationarity the off-atom average margin is therefore
at least $.075$. Adaptive (4) improves in this limit by
$(1-\rho)\cdot.075$. The resulting loss is strictly below
$.6453$ since $.6573-(1-\rho)\cdot.075<.6453$. This proves
(1) by compactness.

## 8. The two finite cases

If $\mathcal B\ge\eta/2$ take weight one since the boundary
cost with a larger constant suffices. Otherwise use Charge
§6 as strengthened in §§3–4 above, with $F_i=H_i$, $a_*=5.13$,
$\gamma=2.5252$ and the following choices.

| Condition | $b_*$ | $p_*$ | $c_*$ |
| --- | --- | --- | --- |
| $\min Q_\theta<\eta/2$ | .6455 | .24788 | .6262 |
| $\min Q_\theta\ge\eta/2$ | .6575 | .25248 | .6378 |

In the first case use the same threshold events as §3.
Equation (1) supplies the improved $b_*$ and
$3.39\rho>\gamma$ still holds. In the second case use the
events defining $Q_\theta$ and replace both small-discrepancy
entries in the maximum defining each $D_i$ by $-C\min Q_\theta$.
For large fixed $C$ this lower bound is immediate by boundedness.
Use the original Adaptive (4) at each reference individually
for the larger discrepancies. In both cases
$$
           (a_*-\gamma)p_*>b_*,
          \qquad c_*-\gamma p_*-.0001>.0001.
$$
The same convex separation proof with $50000C$ now proves
the asserted coefficient at both references, with slack
for the usual endpoint argument.
