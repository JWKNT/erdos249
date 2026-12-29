# A joint signed gain of .48455 against cosine loss

Keep the original odd pairing, cutoffs, strict gap, legal step,
scan $I$ and taper $\lambda$ of
[Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs).
Use both references at $t,t+h$ and all rows $N\le r<2N$ with
their uniform weights. At frequency one put
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
 g_i(t)&=\mathbb E_r[\cos(2\pi U_i)-\cos(2\pi A_i)],\\
 V_i(t)&=\mathbb E_r[1-\cos(2\pi Y_i)] .
 \end{aligned}
$$
Thus $g_i$ is the signed gain of the omitted cosine over the
actual one and $V_i$ measures half the mean squared chord
between their units. For $b_i(t)=\mathbb E_r e(Y_i(t,r))$,
$$
                   2 V_i(t)=1-|b_i(t)|^2+|1-b_i(t)|^2 .
$$

**Theorem.** At every sufficiently large scale and for every
legal gap and step there is a common weight $.58<\omega<4.42$
computed from finite lists such that
$$
 \boxed{\displaystyle
 \sum_{t\in I}\lambda(t)\omega(t)(g_0(t)+g_1(t))
   \ \ge\ .48455\sum_{t\in I}\lambda(t)(V_0(t)+V_1(t))
              -O(T e^{-R_0/(C_0 T)}).}                         \tag{1}
$$
This also holds with the two main sums divided by
$\sum_I\lambda\omega$ and $\sum_I\lambda$, respectively,
and the error divided by $\sum_I\lambda$. When
$I_0=[2.557X,2.633X]\cap\mathbb Z$ the error may be dropped
at unbounded scales simultaneously for all legal gaps and steps.
A weight using only the nearby column tests gives $.48355$
in the same statements. The discrepancy on the right may
still vanish.

The proof keeps the squared chord through every path estimate.
Along any path we can charge one chosen edge at unit cost and
the remaining edges at cost $1.066$. The choice of edge is free
because the successive phase ratios commute.

## 1. Weights and labeled losses

Use [Centered Grades §§1–2](paired-intact-centered-grades.md#1-centered-grades)
with the following tables and constants.
$$
 \begin{array}{c|ccc}
      &k_0&\delta_0& k=k_0+1.462\delta_0\\ \hline
 \text{direct}&1.066&0&1.066\\
 \text{angular}&1.0432&.00276&1.04723512
 \end{array}
$$
In the [direct table](experiments/paired_cosine_loss_direct.csv)
and the [angular table](experiments/paired_cosine_loss_angular.csv)
divide the first seven lines by $10^{14}$. The first gives
$w_0,\ldots,w_4$. Each of the next six lines gives $x_{ABp}$ for
one label $A\in\mathcal D$, ordered by $B\in\mathcal Q$
with $p=0,1$ inside each $B$. Throughout the proof $p$
in a label or edge denotes a reference parity. The label
order from zero is
$$
 \begin{array}{c|l}
 \mathcal Q &(1,1),(1,2),(2,1),(2,2),(2,3),(3,2),(3,3)\\
 \mathcal D &(0,0),(0,1),(0,4),(1,0),(4,0),(4,4).
 \end{array}
$$
Use $L_A(s)$ for the label probabilities, $\mu_A$ for their
limiting masses, $a_p(A)$ for the coordinates and $u_j,\Lambda_A$
for the normalized weights and insertion factors of Centered
Grades (3). Use $\omega=\omega_0$ there in the direct case,
and $\omega=\omega_0+\Theta$ of Centered Grades §6 in the
angular case.

With $z(s)=e(D_\infty(s))$, set
$$
 \begin{aligned}
 n(s,u)&=\|D_\infty(u)-D_\infty(s)\|,\qquad
 d(s,u)=1-\Re(\overline{z(s)}z(u)),\\
 \ell_p(r)&=(2r-p)h,\qquad
 \lambda_p(s)=\mathbf1_{s-ph\in I}\lambda(s-ph),\\
 E^d_{ABp}&=\frac1{\mu_A\mu_B}\sum_s\lambda_p(s)
      \mathbb E_r L_A(s)L_B(s+\ell_p(r))d(s,s+\ell_p(r)).
 \end{aligned}
$$
In particular
$$
 \mathsf V=\tfrac12\sum_I\lambda(V_0+V_1)
      =\tfrac12\sum_{A,B,p}\mu_A\mu_B E^d_{ABp}.
$$
Write $\mathsf M=\frac12\sum_I\lambda\omega(g_0+g_1)$, and
let $\mathsf P$ denote $\mathsf V$ with $d$ replaced by $n$.
As in Centered Grades the symbol $\mathcal E$ denotes errors
bounded by an arbitrarily small fixed multiple of $\mathsf P$
plus $O(T e^{-R_0/(C_0T)})$.

We use the following intermediate bound.
$$
 \begin{aligned}
 \mathsf M&\ge \tfrac12\sum_{A,B,p}\mu_A\mu_B v_{ABp} E^d_{ABp}
                 +\mathcal E,\\
 v_{ABp}&=
 \begin{cases}
 0 & B\in\mathcal D,\\
 u_{a_p(A)} & A,B\in\mathcal Q,\\
 u_{a_p(A)}-x_{ABp}/\Lambda_A & A\in\mathcal D,\ B\in\mathcal Q .
 \end{cases}
 \end{aligned}                                                   \tag{2}
$$
For the direct case this is the estimate immediately before
the conversion from $d$ to $n$ in
[Redirection §2](paired-intact-redirect.md). In the angular case
use [Centered Grades §§4–7](paired-intact-centered-grades.md)
through the same point at the end of §7. The angular profile
and potential are unchanged. The mass bounds needed for
Centered Grades (8) are now
$$
 \sum_{A\in\mathcal D,p}\mu_A m_{A,p}<.635,\qquad
                         .036m_{A,p}<.13 ,
$$
verified in §3 below. Thus the main term in that estimate is at
most $.00432\cdot .635<.00276$. This leaves room for the block,
test and taper errors, so the additional mean is at most
$\delta_0$. The second bound gives $\Theta<.26$ eventually.

## 2. Paths with one edge at unit cost

Put $\kappa=1.066$. Take an edge $e=ABp$. For labels $J,K$
and parities with $p=a\oplus b\oplus c$ modulo two, let
$f,g,h'$ be **any permutation** of a triple in the following list.
$$
 (AJa,JKb,BKc),\qquad (JAa,JKb,KBc),\qquad (AJa,KJb,KBc).
$$
We claim
$$
             E^d_e\le E^d_f+\kappa(E^d_g+E^d_{h'})
                              +\mathcal E .                    \tag{3}
$$
The longer paths give
$$
 \begin{aligned}
 E^d_{ABp}&\le12.21(1+.066\cdot10/11) E^d_{BAp}+\mathcal E,\\
 E^d_{AA0},E^d_{BB0}&\le6.01(1+.066\cdot5/6) E^d_{ABp}+\mathcal E .
 \end{aligned}                                                  \tag{4}
$$

Choose the physical path with its displacements and labels as
in [Centered Grades §3](paired-intact-centered-grades.md#3-paths-on-the-full-row-interval).
Form the ratios of successive units $z$ in the direction of
traversal, inverting for reversed edges. For a path with
$\nu$ legs, order these ratios as $\xi_1,\ldots,\xi_{\nu}$ with the
desired edge first. With $\zeta_j=\prod_{a=1}^j\xi_a$ the
endpoint loss is exactly
$$
  1-\Re\zeta_{\nu}=1-\Re\xi_1+
             \sum_{j=2}^{\nu}\Re[\zeta_{j-1}(1-\xi_j)] .
$$
Apply [Weighted (10)–(11)](paired-intact-weighted.md#controlling-the-direction)
to each summand, using
$$
 \begin{aligned}
 \Re[\zeta(1-\xi)]&\le \kappa(1-\Re\xi)
                +\mathcal V(\xi^2,\zeta^2)-\mathcal V(\xi,\zeta),\\
 |\mathcal V(\xi,\zeta)|&\ll |1-\xi|.
 \end{aligned}
$$

All ratios and their partial products square exactly when
every site advances by one, by integrality of the complete
coefficients. At fixed displacements the path weights apart
from the taper and normalized label probabilities are invariant
under that advance. The product of normalized probabilities
is bounded and varies by $O(1/J_{\rm test})$, with
$J_{\rm test}$ the smoothing length. Each potential is bounded
by a constant times the turn distance $n$ on the corresponding
leg. Even with the labels removed the tapered sum of this
distance is $O(\mathsf P)$ plus boundary error. Indeed the
seven-edge bound of
[Redirection §3](paired-intact-redirect.md#3-three-edges-of-arbitrary-parities)
applies at every fixed legal displacement, including a row
one beyond an endpoint. Translate the taper by $O(T)$ to
the lower endpoint of the leg and use the bounded total
coupling mass. Consequently translating the squared term
by one in the sum costs only $\mathcal E$ as in Weighted §8.
This leaves coefficient one on the chosen edge and $\kappa$
on the others.

It remains to average the unused vertex factors. For the
first two triples of (3) use the discrete paths of Redirection
§3. Their middle row is translated by at most one index,
so the endpoint change costs $O(\mathsf P/N)$ plus boundary
error by the same fixed-displacement bound. For the third
triple and the longer paths use the continuous couplings
and lattice averaging of Centered Grades §3. These averages
leave the indicated endpoint labels and parities on each leg.
All the relative errors are valid since $d\le 2\pi n$.
This proves (3). For the eleven-edge reversal and six-edge
paths average uniformly over the edge receiving coefficient
one. The common factor for $\nu$ edges is
$(1+(\nu-1)\kappa)/\nu$, so the aggregate density bounds $12.21$
and $6.01$ give (4).

## 3. Finite allocations

Run the [verifier](experiments/paired_cosine_loss.py) from
the repository root. The first command checks the direct
table with the standard library. The full check also verifies
the two-angle transfer and angular profile using NumPy.

~~~sh
python3 -B experiments/paired_cosine_loss.py --direct
python3 -B experiments/paired_cosine_loss.py
~~~

The verifier uses the rational enclosures for the quiet
probability $\beta=\exp(-1/(16\ln 2))$ in the
[Centered Grades checker](experiments/paired_centered.py).
Enumeration of all 64 bit patterns gives bounds for the
$\mu_A$, each above $.00005$. It checks the normalizers
and positivity conditions of Centered Grades §8, the mass
bounds in §1, and $.58<\omega<4.42$ for both tables.

Take $c=.483555$ in the direct version and $c=.4859$ in
the angular version. Start from
$$
      \tfrac12\sum_{A,B,p}\mu_A\mu_B(v_{ABp}-c) E^d_{ABp}.
$$
Number the variables by $2(13A+B)+p$. Each
table line $e,f,g,h',w$ after the first seven adds
$10^{-14}w$ times an expression bounded above by
$\mathcal E$, with $w>0$.

* For $f\ge0$ add the multiple of
  $E^d_e-E^d_f-\kappa(E^d_g+E^d_{h'})$. The verifier checks
  (3) by trying all permutations of the three leg indices.
* For $f=-1221$ or $-601$ require $g=h'$ and use $\nu=11$
  or $6$ respectively. Add the multiple of
  $E^d_e+(f/100)(1+(\nu-1)\kappa)E^d_g/\nu$, checking (4).

After 300 direct or 303 angular additions every coefficient
has a rational lower bound above $2\cdot10^{-10}$. All the
variables are nonnegative, so (2) gives
$\mathsf M\ge c\mathsf V+\mathcal E$.

By [Weighted (5)](paired-intact-weighted.md#using-the-comparison-under-weights)
with constant weight one, $\mathsf P\le k_n\mathsf V+\mathcal E$.
Absorb the small multiple of $\mathsf P$ here. Thus the
relative error in the gain estimate can be made arbitrarily
small against $\mathsf V$ up to the same boundary term.
The tapered mean of $\omega$ is at most $1+\delta_0$ up
to arbitrarily small errors. For the angular table
$$
                   .4859/(1+.00276)>.4845626 .
$$
Choosing the parameters as in Centered Grades §8 leaves strict
slack in both versions even after normalization. This proves
(1) and the direct variant.

Finally under irrationality [Routes §5](paired-intact-routes.md#5-paying-for-every-type-of-edge)
gives $\mathsf P\ge(1-1/N)/3$ for the central plateau at
unbounded scales uniformly in the trials. The comparison
above bounds $\mathsf V$ away from zero there, so the slack
absorbs the boundary error. Under rationality both sides
vanish eventually. Thus the endpoint assertion is unconditional.
