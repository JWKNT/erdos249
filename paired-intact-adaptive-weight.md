# Adaptive weights for the two intact signed gains

At every legal strict gap and step, one bounded weight gives
**$5/2$ times the discrepancy for the sum of the two gains**.
A different bounded weight works for **both references separately**,
with coefficient **$1.85$** at each. These weights favor starts
where the measured cosines are low. They use the two observed
means at frequency one, with every original row and the original
odd pairing. Neither weight needs the infinite series or the
true omitted phases.

The bounds allow zero discrepancy. In particular they do not
establish irrationality.

## 1. Results and the combined threshold

Use the [intact trial](paired-intact-routes.md#1-result-at-the-original-cutoffs)
at sufficiently large integer scale $X$. Keep its consecutive scan
$I$, strict gap $G$, legal step $h$, row range $N\le r<2N$ and
cutoffs $L,m$. Write $e(x)=\exp(2\pi\mathrm i x)$, let $\|x\|$
denote circular distance to zero in turns, and put
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
 C_i^{\rm act}(t)&=\mathbb E_r\cos(2\pi A_i),\qquad
 g_i(t)=\mathbb E_r\cos(2\pi U_i)-C_i^{\rm act}(t),\\
 H_i(t)&=\mathbb E_r\|Y_i\|,\qquad
 G_*(t)=(g_0(t)+g_1(t))/2,\qquad P(t)=(H_0(t)+H_1(t))/2 .
 \end{aligned}
$$
All row means are uniform. Take any nonempty subinterval $I_0$
of $I$, let $R_0$ be its distance to the complement of $I$
and use
$$
 T=Nh,\qquad \lambda(t)=\exp(-\operatorname{dist}(t,I_0)/(C_0 T)),
 \qquad \bar f=\frac{\sum_I\lambda f}{\sum_I\lambda},
 \qquad \mathcal B=\frac{T e^{-R_0/(C_0T)}}{\sum_I\lambda}
$$
with a sufficiently large fixed absolute $C_0$.

**Theorem.** Put $\rho=\exp(-1/(8\ln2))$ and
$$
 E=\left\{t:\rho-\frac{C_0^{\rm act}(t)+C_1^{\rm act}(t)}2>.6255\right\}.
$$
For a sufficiently large absolute constant $L_*$, the weight
$\omega(t)=1+L_*\mathbf1_E(t)$ satisfies
$$
 \boxed{\displaystyle
   \frac{\overline{\omega G_*}}{\bar\omega}
                   \ \ge\ \frac52\,\bar P-O(\mathcal B) .}         \tag{1}
$$
The second weight, defined in §4, gives
$\overline{\omega g_i}/\bar\omega\ge1.85\,\bar H_i-O(\mathcal B)$
for $i=0,1$ simultaneously. Both weights lie between one and
an absolute constant, possibly large. Both statements also
hold with denominator one on the left. For the central plateau
$I_0=[2.557X,2.633X]\cap\mathbb Z$, the errors may be dropped at
unbounded scales simultaneously for every legal gap and step.

The [omission law](paired-poisson.md) gives
$G_*(t)>.6254$ on $E$ eventually. The main estimate needed for
small discrepancy is
$$
 \sum_I\lambda P\ll\sum_I\lambda\mathbf1_E
                   +T e^{-R_0/(C_0T)} .                         \tag{2}
$$
It is essential here to control the number of starts where the
**average** gain is large. Separate counts for the two references
could come from different starts.

Write $B_\partial=T e^{-R_0/(C_0T)}$ and extend $\lambda$ by
zero off $I$. A bounded function supported within $O(T)$ of either end costs $O(B_\partial)$
in a tapered sum. Translating the base by $O(T)$ elsewhere
changes the weight by at most a fixed factor.

Take $f(t)=D_\infty(t)\bmod1$, so $f(t+1)=2f(t)$, and write
$$
       \ell(t)=\|f(t+h)-f(t)\|,\qquad
       M(t)=\mathbb E_r e(D_L(t+2rh)).
$$
As in [Threshold §2](paired-intact-threshold.md),
$C_i^{\rm act}(t)=\Re[M(t)e(-f(t+ih))]+o(1)$ uniformly.
For any fixed number of ordinary advances $j$ one may replace
$M(t+j)$ by the mean of the $2^j$ powers at $t$ at cost $o(1)$.
This last statement uses only the original omitted-slot estimate
on the full row interval.

Choose a number $a$ strictly between $\rho/4$ and $\rho-.6255$.
Take a sufficiently large fixed integer $J$, and call a start
regular if it avoids $E$ through the next $4J+8$ ordinary
advances including itself. Work away from $O(T)$ boundary
strips as needed. At every one of these times a regular
start has
$$
     \Re\left[M(t+j)\,\frac{e(-f(t+j))+e(-f(t+j+h))}{2}\right]\ge a.       \tag{3}
$$
First, $\ell(t+j)<.4$ except possibly at the final advance.
In fact if $d=\ell(t+j)\ge.4$, rotate a remote sample unit
at that time so the shorter bisector of the two reference
directions is one. The case $d=1/2$ is already impossible by
(3). With $R$ the real part of the rotated sample,
the left sides of (3) at this time and the next are
$\cos(\pi d)\mathbb E R$ and
$\cos(2\pi d)(2\mathbb E R^2-1)+o(1)$. This is impossible
since the first forces $\mathbb E R>.67$, and then Cauchy
bounds the second by $.11+o(1)$.

Consequently the signed difference $f(t+h)-f(t)$ at any
regular start lies within $O(2^{-4J})$ of one of $O(J)$
values
$$
          0,\quad \pm2^{-k}/3\qquad(0\le k\le4J+6).
$$
Indeed before the first distance at least $1/4$ the distance
doubles, and afterwards it stays above $1/4$ through the
penultimate available time and maps by $d\mapsto1-2d$.
A drop into $(.2,.25]$ would give a distance at least $.4$
at the next step. Solve backwards from the end. In particular
if $\ell(t)\ge1/4$ then the approximating difference is
$\pm1/3$ itself.

### A small cover of the regular remote directions

On any consecutive row interval of diameter at most $\delta N$,
with $\delta$ sufficiently small depending on $a$, consider
regular starts $s=t+2rh$. The values $f(s)$ for these starts
can be covered by $O_a(J)$ arcs of length $O(2^{-2J})$.

Indeed group them by the signed difference approximation above.
For each group at any $0\le j\le2J$, the average of the two
reference units in (3) is $e(-2^j f(s))$ times a common
factor of modulus at most one, up to $O(2^{-2J})$.
Also $M(s+j)$ varies by at most $2\delta$ by sliding the rows.
Thus at each such $j$ the $2^j f(s)$ in this group all lie
in an arc of length $1/2-\sigma$ for a fixed $\sigma>0$.
At the last advance divide the circle into $O_\sigma(1)$
arcs of length below $\sigma$. Any two points ending in
one arc have distances halving at every backward step,
since at the preceding time their distance was at most
$1/2-\sigma$, ruling out the other inverse branch. This
proves the covering assertion.

Suppose now $t$ is regular, $\ell(t)\ge1/4$, and at most a
small fixed proportion $\zeta$ of the starts $t+2rh$ are
nonregular. Then the two directions at $t$ are within
$O(2^{-4J})$ of $z\pm1/3$ for some $z$. Put
$$
 w_r(t)=D_L(t+2rh)-f(t+2rh)\bmod1,\quad
 V_J(x)=-J^{-1}\sum_{j<J}\cos(2\pi2^jx).
$$
Average (3) over $0\le j<J$, replacing the remote samples
by their powers. The two reference phases average to
$-e(-2^jz)/2+O(2^{-3J})$. Split the rows into a fixed
number of intervals as in the cover, each of length
$\gg_a N$. On each piece let $\mathcal A$ be the set of
cover centers, adding zero if empty. We obtain
$$
 a\le \tfrac12\mathbb E_r\max_{v\in\mathcal A}
                 V_J(w_r(t)+v-z)+O(\zeta+2^{-J})+o(1).
$$
The maximum here uses the set of its piece. The $O(2^{-J})$
accounts for replacing each regular direction by its center.

As in Threshold §2, $V_J\le1/2+O(1/J)$ everywhere by averaging
$X_{j+1}=1-2X_j^2$ with $X_j=-\cos(2\pi 2^jx)$ and applying
Cauchy. Also $\int |V_J|^4\ll J^{-2}$ by counting the equalities
$2^a+2^b=2^c+2^d$ in the fourth moment of the complex sum. The Haar
mean of each maximum is at most $O_a(J^{-1/4})$ by the cover
size. The true omission law on each piece thus gives
$$
             a\le\rho/4+O_a(\zeta+J^{-1/4})+o(1),
$$
a contradiction for large fixed $J$ and sufficiently small
$\zeta$. This use of the law is uniform in the centers
by compactness for fixed $J$.

### Charging the discrepancy

The tapered mass of nonregular starts is
$O(\sum\lambda\mathbf1_E+B_\partial)$ by the union bound.
The same controls starts with more than a $\zeta$ fraction
of nonregular remote starts by averaging translates.
Thus this bound applies to $\{\ell\ge1/4\}$. Since below
$1/4$ the distance doubles at the next start, the inequality
$$
          \ell(t)\le\tfrac12\ell(t+1)
                        +\tfrac12\mathbf1_{\ell(t)\ge1/4}
$$
and the taper ratio under one shift give the same bound
on $\sum_I\lambda\ell$.

For $c'=.626<3\rho/4$, every start with $g_0>c'$ is in
$E$ or has $\ell$ bounded below by a positive constant.
Indeed the two actual means differ by at most
$2\pi\ell+o(1)$ and the two omitted means are $\rho+o(1)$.
Consequently the tapered mass of $\{g_0>c'\}$ obeys
the same bound. Threshold §2 now gives
$$
           \sum_I\lambda H_0\ll\sum_I\lambda\mathbf1_E+B_\partial .
$$
Indeed its implication (6) at reference zero bounds
$\|f(t+2kh)-f(t)\|$ by $1/4$ strictly, for every fixed
integer $|k|\le\delta' N$ with a sufficiently small constant
$\delta'>0$, except at starts covered by a bounded number
of translates of $\{g_0>c'\}$ or a fixed positive fraction
of bad remote rows. Both types have the asserted tapered
mass bound, exactly as above. Charge the smaller distances
by ordinary doubling and express each $r$ as a bounded sum
of such $k$, translating the base for each term. This proves
the display uniformly in the row. The inequality
$H_1(t)\le H_0(t)+\ell(t)$ proves (2).

## 2. Larger discrepancy and the two-angle law

We prove, uniformly for all sufficiently large scales,
$$
                 \bar G_*\ge5.13\,\bar P-.6573 .               \tag{4}
$$
Choose $t$ with probability proportional to $\lambda(t)$ on
$I$. Choose $i\in\{0,1\}$ and $r$ uniformly, independently
of each other and of $t$. Take a subsequential weak limit $\nu$ of
the law on the two-torus of $(y,u)=(Y_i,U_i)$ in turns.
The $u$ marginal is $\rho\delta_0+(1-\rho)\,du$.
The measure $\nu$ is invariant under simultaneous doubling.
Indeed $Y_i$ doubles exactly and the full-row mean of
$\|U_i(t+1,r)-2U_i(t,r)\|$ is $o(1)$ uniformly in $t$ by the
entering-slot estimate and the uniform small reference tails,
as in §1. The normalized taper changes in total
variation by $o(1)$ under a unit shift since its unnormalized
variation is at most two. Test against continuous functions
and use uniform continuity.

Both the restriction to $u=0$ and the remaining measure
are separately invariant because the extra preimage $u=1/2$
has zero mass. Their normalized versions are denoted by
$\nu_0,\nu_1$. Under $\nu_1$ the $u$ marginal is Haar. We need
no independence of $y$ and $u$.

### Two potentials

Put $d(x)=1-\cos(2\pi x)$, $a=5.13$, $M_*=52$, $N_*=104$,
$\epsilon=3\cdot10^{-6}$. The [table](experiments/paired_adaptive.csv)
specifies continuous functions with
$$
 \begin{aligned}
 d(y)&\ge a\|y\|+V(2y)-V(y)-\alpha-5/N_*^2-\epsilon,\\
 d(y+u)&\ge a\|y\|+W(2y,2u)-W(y,u)-C(u)-10/N_*^2-\epsilon .
 \end{aligned}                                                     \tag{5}
$$
All table entries are in units $10^{-6}$. The first line gives
$V(i/M_*)$ for $0\le i\le26$, then $\alpha$. The second gives
$C(j/N_*)$ for $0\le j\le52$. Both functions extend by
evenness and linear interpolation. The remaining rows give
$W(i/M_*,j/M_*)$ for $0\le i\le26$ and $0\le j<M_*$. At indices
$26<i<M_*$ use the value at $(-i,-j)$ with indices reduced
modulo $M_*$. Extend by periodic bilinear interpolation.

The [rational verifier](experiments/paired_adaptive.py) checks (5) at
every vertex of the fine mesh of side $1/N_*$ without the
terms $5/N_*^2$ and $10/N_*^2$. It uses the lower bound
$\pi>3.14159265$ in the increasing range of
$1-\cos x$ in radians and the degree-24 Taylor upper bound on cosine.
All terms apart from $d$ are bilinear on each fine
cell, including the doubled potentials. The separate second
derivatives of $d(y+u)$ are bounded by $4\pi^2$, so interpolation
costs at most $4\pi^2/(8N_*^2)<5/N_*^2$ per coordinate.
This proves (5).

Integrate against $\nu_0$ and $\nu_1$, respectively. For the
gain $d(y+u)-d(u)$ the mean of $d(u)$ is zero in the first
case and one in the second case. The potential differences
vanish. Thus the additive losses from $a\|y\|$ are bounded by
$$
  b_0=\alpha+5/N_*^2+\epsilon,\qquad
  b_1=1+N_*^{-1}\sum_{j=0}^{N_*-1}C(j/N_*)+10/N_*^2+\epsilon .
$$
The last sum gives the integral of the piecewise linear
function by the trapezoidal rule. The verifier gives
$\rho b_0+(1-\rho)b_1<.6573$. This strict inequality at
every subsequential limit proves (4).

## 3. Combining the bounds

Put $q=\overline{\mathbf1_E}$. On $E$ the value of $G_*$
is at least the value on its complement minus $o(1)$,
uniformly by the true omitted law. Thus any fixed
$L_*>0$ gives $\overline{\omega G_*}/\bar\omega\ge
\bar G_*-o(1)$. For $\bar P\ge1/4$ this and (4) suffice,
since $5.13-4\cdot.6573=2.5008$.

If $\bar P<1/4$, let $C$ be a fixed constant in (2).
Use $G_*\ge-2\pi P$ everywhere by the chord bound, and
$G_*>.6254$ on $E$. For $\gamma=2.5001$,
$$
 \begin{aligned}
 \overline{\omega G_*}-\gamma\bar P\,\bar\omega
   &\ge -(2\pi+\gamma)\bar P+
          L_*q(.6254-\gamma\bar P)\\
   &\ge -(2\pi+\gamma)\bar P+.0003 L_*q .
 \end{aligned}
$$
Take $.0003 L_*>(2\pi+\gamma)C$. Applying (2) proves
the result with only the stated boundary cost. In both
regimes $\bar\omega$ lies between one and a fixed constant.
For the endpoint assertion, under irrationality
[Weighted §6](paired-intact-weighted.md#6-absorbing-the-endpoints-on-an-unbounded-sequence-of-scales)
gives $\sum_I\lambda H_i\ge(1-1/N)/3$ for both references
on the central plateau at unbounded scales, simultaneously
for all trials. The fixed slack absorbs $B_\partial=o(1)$
there. Under rationality both sides of the comparison
eventually vanish.

## 4. One finite adaptive weight for both references separately

The next conclusion uses a different common weight. There is
an absolute $K<\infty$ and a rule using only the original finite
lists on the scan, giving $1\le\omega\le K$ such that
$$
 \boxed{\quad
         \frac{\overline{\omega g_i}}{\bar\omega}
          \ge 1.85\,\bar H_i-O(\mathcal B)
                         \qquad(i=0,1),\quad
  \mathcal B=\frac{B_\partial}{\sum_I\lambda}.\quad}              \tag{6}
$$
Only the two measured actual means are used at each start.
Both normalizations and the unbounded-scale endpoint conclusion
again hold. The weight is chosen separately for each trial and taper.

### Three events

Write
$$
 \widehat g_i=\rho-C_i^{\rm act},\qquad
 E_i=\{\widehat g_i>.6255\},\qquad E_*=E,\qquad
 q_j=\overline{\mathbf1_{E_j}}\quad(j=0,1,*).
$$
We use
$$
 \bar H_0\ll q_0+\mathcal B,\qquad
 \bar H_0+\bar H_1\ll \min(q_1,q_*)+\mathcal B .                 \tag{7}
$$
The $q_*$ bound is (2). The last argument of §1 with threshold
$.626$ applies at either individual reference, since $g_i>.626$
implies $E_i$. At reference one it controls the same even
distances after translating the base by $h$. Thus $\bar H_0$
is bounded using either $q_i$. For the odd distances we have
$$
 \left|g_1(t)-\rho d(\ell(t))\right|
           \le 2\pi H_0(t)+o(1)\ell(t),\qquad
 H_1(t)\le H_0(t)+\ell(t).                                     \tag{8}
$$
Indeed $Y_1(t,r)=Y_0(t,r)+f(t)-f(t+h)$ in turns. Use the
chord bound to discard $Y_0$ and the uniform omitted complex
mean $\rho+o(1)$ multiplying the remaining chord.
If $\ell\ge1/4$ then $d(\ell)\ge1$. Hence either $E_1$
holds or $H_0$ is bounded below by an absolute positive
constant. As in §1 charge the smaller distances by ordinary
doubling. This proves (7).

Put $\gamma=1.856$. Another consequence is
$$
        \bar g_i-\gamma\bar H_i\ge -C \min(q_0,q_1,q_*)-O(\mathcal B)
                                           \qquad(i=0,1).       \tag{9}
$$
The terms involving $q_1,q_*$ follow by the chord bound and (7).
The $q_0$ term for reference zero uses the same argument.
For reference one use (8) and
the ordinary doubling estimate of
[Weighted §3](paired-intact-weighted.md) on the angle
$f(t)-f(t+h)$, which doubles exactly. With constant test
weight and the taper it gives
$\overline{d(\ell)}\ge3.39\,\bar\ell-O(\mathcal B)$.
The potential cost is relative since the potential vanishes
linearly with the distance, and the two endpoints cost
$O(\mathcal B)$. Now $3.39\rho>\gamma$ gives (9).

### An additional estimate from the measured turns

We claim that for all sufficiently large scales
$$
                   \bar g_i\ge 3.8\,\bar H_i-.3768.             \tag{10}
$$
The [verifier](experiments/paired_adaptive.py) also checks the
single-angle inequality
$$
           d(x)\ge3.8\|x\|-.055+V_2(2x)-V_2(x).
$$
Use the values at $j/64$, $0\le j\le32$, in the verifier's
second table, multiplied by $10^{-5}$, with linear
interpolation and extension by circular distance. The check
is at $j/128$ with margin greater than $5/128^2$.

Apply this directly to $A_i$, the **actual** turns. The
mean over original rows of their ordinary doubling error
is $o(1)$ uniformly in the start, by the entering-slot
estimate used in Threshold (4), with the reference tail
bounded separately. As $V_2$ is Lipschitz, the averaged
potential cost is $o(1)$ by telescoping. Now
$\|A_i\|\ge\|Y_i\|-\|U_i\|$ and
$g_i=\mathbb E_r[d(A_i)-d(U_i)]$. The two row moments
$\mathbb E_r\|U_i\|$ and $\mathbb E_r d(U_i)$ tend uniformly
to $(1-\rho)/4$ and $1-\rho$. Thus the cost is
$.055+1.95(1-\rho)+o(1)<.3768$, proving (10).

### Choosing the common weight from the finite lists

Since $|\widehat g_i(t)-g_i(t)|<10^{-5}$ eventually by the
omitted law, (10) gives the finite upper bound
$$
             \bar H_i\le\widehat P_i=
                 (\overline{\widehat g_i}+.3769)/3.8 .
$$
Use the two-dimensional vector $D$ and the three columns of
$R$ given by
$$
 \begin{aligned}
  D_i&=\max\{-C\min(q_0,q_1,q_*),\ 1.944\widehat P_i-.377\},\\
  R_{ij}&=\overline{\mathbf1_{E_j}
           (\widehat g_i-\gamma\widehat P_i-.0001)}\qquad(j=0,1,*).
 \end{aligned}
$$
Here $C$ is any sufficiently large fixed constant in (9).
Since $\bar g_i\ge3.8\widehat P_i-.37691$, (9) gives
$D_i\le\bar g_i-\gamma\bar H_i+O(\mathcal B)$.
Also $R_{ij}\le\overline{\mathbf1_{E_j}(g_i-\gamma\bar H_i)}$.
The subtraction in $R_{ij}$ is paid only on the boosted
event. This keeps the approximation valid even at arbitrarily
small discrepancy.

For $L_1=1001C$ take a convex combination of the four
two-dimensional vectors
$$
      D,\quad D+L_1 R_{\cdot0},\quad D+L_1 R_{\cdot1},
            \quad D+L_1 R_{\cdot *}
$$
maximizing the smaller coordinate. With $b_0,b_1,b_*$
the coefficients of the last three vectors, take
$$
          \omega=1+L_1\sum_{j=0,1,*} b_j \mathbf1_{E_j}.
$$
The maximum is nonnegative. Indeed, by convex separation it
suffices to show that every probability mixture of the two
coordinates is nonnegative on at least one vector. Write
$\theta,1-\theta$ for its coefficients and use subscript
$\theta$ for the mixture of two quantities. If
$\widehat P_\theta\ge.19425$ the first vector suffices since
$1.944\cdot.19425>.377$.

Otherwise choose event $E_0$ for $\theta\ge2/3$, $E_1$
for $\theta\le1/3$, and $E_*$ in between. On the chosen
event $E_j$,
$$
       \widehat g_\theta\ge(2\cdot.6255+\rho-1)/3>.3619.
$$
For a dominant coordinate this uses the universal lower bound
$\rho-1$ on the other. In the middle range take two thirds
of the equal mixture and use the universal lower bound on
the remaining third. Thus
$$
 R_{\theta j}\ge(.3619-1.856\cdot.19426-.0001)q_j>.001 q_j
$$
if $q_j>0$, with a non-strict inequality if $q_j=0$.
Since $D_\theta\ge-Cq_j$, this proves the claim.

The lower bounds used to define the four vectors now show
$\overline{\omega g_i}-\gamma\bar H_i\bar\omega
\ge-O(\mathcal B)$ for both references with this one weight.
As $1\le\omega\le1+L_1$, division gives (6) with fixed slack,
and the endpoint argument in §3 applies unchanged.
