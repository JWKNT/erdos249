# Centering the column tests gives a joint gain above five thirds

Under [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs)
keep the odd pairing, both references, frequency one and all the
original rows with their uniform weights. The gain $g_i$ is the
omitted cosine minus the actual cosine averaged over rows, and
$H_i$ is the corresponding mean circular distance in turns.

**Theorem.** For every legal gap and step there is a common
physical weight $.58<\omega<4.42$ such that
$$
 \boxed{\displaystyle
 \sum_{t\in I}\lambda(t)\omega(t)(g_0(t)+g_1(t))\ \ge\
    1.6708\sum_{t\in I}\lambda(t)(H_0(t)+H_1(t))
           -O(T e^{-R_0/(C_0T)}).}                               \tag{1}
$$
This holds at all sufficiently large scales with the parameter
choices below. It holds also with the two sums divided by
$\sum_I\lambda\omega$ and $\sum_I\lambda$, respectively, and
the error divided by $\sum_I\lambda$. For the central plateau
$[2.557X,2.633X]\cap\mathbb Z$ the error may be dropped at
unbounded scales simultaneously for all legal gaps and steps.
The right-hand discrepancy can still vanish.

The references at $t,t+h$ test ratios involving three raw columns.
Giving the largest weight to failure of the **shared** column,
with a separate weight when all three fail, gives
$1.6672>5/3$ using just nearby column tests. To reach $1.6708$
we use an additional weight computed from the finite lists
within distance $O(T)$ of the scan. This pays an angular cost
on a narrow arc. The two references have the same outgoing
row endpoint, so we measure that cost against the sum of
their distances.

## 1. Centered grades

Use [Redirection §§1–2](paired-intact-redirect.md).
In particular $P(s)$ is the smoothed quiet test of one column,
$Q(s)=P(s)P(s+h)$, $D(s)=1-Q(s)$ and $S_0(s)$ tests approximate
squaring of the finite omission unit. Write
$$
 z(s)=e(D_\infty(s)),\quad z^0(s)=e(D_m(s)),\quad
 W(s)=e(D_L(s))\overline{z(s)},\quad W_0(s)=e(D_L(s))\overline{z^0(s)} .
$$
The units $z^0,W_0$ approximate $z,W$ within $O(1/B)$,
where $B=\ln m$ as in Routes, by
[Weighted §2](paired-intact-weighted.md#2-the-omission-on-a-moving-progression).
Write $d(s,v)=|z(s)-z(v)|^2/2$ and
$n(s,v)=\|D_\infty(s)-D_\infty(v)\|$. Put $\ell_p(r)=(2r-p)h$
for $p=0,1$. All row averages use $N\le r<2N$.

As in Redirection use six independent bits $x_j$ of success
probabilities $P(s+jh)$ for $-2\le j\le3$ to specify polynomials
in the tests. Put $q_j=x_j x_{j+1}$. For $j=0,-1$ take
$$
 G_j=
 \begin{cases}
 4 & x_j=x_{j+1}=x_{j+2}=0,\\
 x_{j+1}+q_j q_{j+1}+q_{j-1}q_j q_{j+1}q_{j+2}
      & \text{otherwise}.
 \end{cases}
$$
Apart from the special label $4$, the grade is the distance
from $j+1$ to the nearest failure, capped at three. It gives
grade one to a quiet central column between two failures.
Number the vertex labels $A=(G_0,G_{-1})$ from zero in this order.
$$
\begin{array}{c|l}
\mathcal Q\ (q_0=1)&(1,1),(1,2),(2,1),(2,2),(2,3),(3,2),(3,3)\\
\mathcal D\ (q_0=0)&(0,0),(0,1),(0,4),(1,0),(4,0),(4,4).
\end{array}
$$
For $q_0=1$ both distances are positive and differ by at most one.
If exactly one of $x_0,x_1$ fails, the grades are zero and one in
some order. If both fail, each grade is zero or four.

Write $a_p(A)$ for coordinate $p$ of the ordered pair,
$L_A(s)$ for the probability of label $A$, and $\mu_A$ for the
same probability with all six success probabilities equal to
$\beta=\sqrt\rho$, where $\rho=\exp(-1/(8\ln2))$.
Thus $\sum_{A\in\mathcal Q}L_A=Q$ and
$\sum_{A\in\mathcal D}L_A=D$ exactly. All progression estimates
of Redirection §1 hold for these labels by the same independent
atom calculation. In particular on any fixed positive fraction
of a length-$N$ progression of step $2h$ in the working range,
$\mathbb E L_A=\mu_A+O(\eta)+o(1)$. Also for $A\in\mathcal D$
and any fixed continuous function $\Phi$ on the circle,
$$
 \mathbb E_s L_A(s)\Phi(W_0(s)\alpha)
      =\mu_A\int_0^1\Phi(e(y))\,dy+O_\Phi(\eta)+o(1)             \tag{2}
$$
uniformly in unit $\alpha$. On the corresponding limiting
patterns at least one of the two columns of $W$ supplies an
independent Haar factor. The discrepancy between column tests
and atom indicators has limiting mean $O(\eta)$ as in Redirection.
Uniformity in $\alpha$ follows by continuity and compactness.

## 2. Weights and the distance estimate

Use one of the following parameter sets.
$$
 \begin{array}{c|ccc}
      &k_0&\delta_0& k=k_0+1.462\delta_0\\ \hline
 \text{direct}&1.066&0&1.066\\
 \text{angular}&1.0432&.00273&1.04719126
 \end{array}
$$
Use the corresponding [direct table](experiments/paired_centered_direct.csv)
or [angular table](experiments/paired_centered_angular.csv),
dividing all numerical weights by $10^{14}$. The first line gives
$w_0,\ldots,w_4$. The next six lines give $x_{ABp}$ in order of
$A\in\mathcal D$, with $p=0,1$ inside each $B\in\mathcal Q$.
Put
$$
 \begin{aligned}
 u_j&=\frac{w_j}{\sum_A\mu_A w_{a_0(A)}},
 &c_e&=\frac{1.462-k_0}{\rho},\\
 \omega_0(t)&=\sum_A u_{a_0(A)}L_A(t)
       + c_e\max_{s=t,t+h}D(s)(1-S_0(s)),\\
 \Lambda_A&=\frac1{2k}\sum_{B\in\mathcal Q,p}\mu_B x_{ABp},
 &F_{A,p}&=\sum_{B\in\mathcal Q}\frac{x_{ABp}L_B}{k\Lambda_A},\\
 F'_{A,p}&=\frac{k_0 F_{A,p}+c_e Q}{1.462}
                  &&(A\in\mathcal D).
 \end{aligned}                                                  \tag{3}
$$
The base sum in $\omega_0(t)$ is exactly
$\sum_A u_{a_p(A)} L_A(t+ph)$ for either $p$.
Each expression evaluates the grade at the same physical start.
The progression mean of $\omega_0$ is $1+O(\eta)+o(1)$.
For fixed $u,A$, both insertions $F_{A,p},F'_{A,p}$ at
$v=u+\ell_p(r')$ have this mean over independent uniform
$p,r'$. These weights vary by $O(1/J)$ on an ordinary advance.

Write $\mathsf M=\sum_I\lambda\omega(g_0+g_1)/2$ and
$\mathsf P=\sum_I\lambda(H_0+H_1)/2$. Throughout,
$\mathcal E$ denotes an error bounded by an arbitrarily small
fixed multiple of $\mathsf P$ plus $O(T e^{-R_0/(C_0T)})$,
as in Redirection. With
$\lambda_p(s)=\mathbf1_{s-ph\in I}\lambda(s-ph)$ use
$$
 E_{ABp}=\frac1{\mu_A\mu_B}\sum_s\lambda_p(s)
  \mathbb E_r L_A(s)L_B(s+\ell_p(r)) n(s,s+\ell_p(r)).
$$
Then $\mathsf P=\frac12\sum_{A,B,p}\mu_A\mu_B E_{ABp}$.
Our intermediate bound is
$$
 \begin{aligned}
 \mathsf M &\ge \frac{3.39464}{2}
     \sum_{A,B,p}\mu_A\mu_B v_{ABp}E_{ABp}+\mathcal E,\\
 v_{ABp}&=
 \begin{cases}
 0 & B\in\mathcal D,\\
 u_{a_p(A)} & A,B\in\mathcal Q,\\
 u_{a_p(A)}-x_{ABp}/\Lambda_A & A\in\mathcal D,\ B\in\mathcal Q .
 \end{cases}
 \end{aligned}                                                   \tag{4}
$$
All coefficients are nonnegative by §8. In the direct version
take $\omega=\omega_0$. Then (4) is precisely Redirection (1)
with the new labels and constants. The direct proof continues
in §§3 and 8. In the angular version take
$\omega=\omega_0+\Theta$ with the correction in §6.
We prove (4) for that version in §§4–7.

## 3. Paths on the full row interval

For any labels $A,B,J,K$ and $p=a\oplus b\oplus c$, with
$\oplus$ addition modulo two, Redirection (2) gives
$$
 \begin{aligned}
 E_{ABp}&\le E_{AJa}+E_{JKb}+E_{BKc}+\mathcal E,\\
 E_{ABp}&\le E_{JAa}+E_{JKb}+E_{KBc}+\mathcal E .
 \end{aligned}
$$
These inequalities apply to the new labels by §1. We also use
$$
 \begin{aligned}
 E_{ABp}&\le E_{AJa}+E_{KJb}+E_{KBc}+\mathcal E,
                 &&p=a\oplus b\oplus c,\\
 E_{ABp}&\le 12.21 E_{BAp}+\mathcal E,\\
 E_{AA0},E_{BB0}&\le 6.01 E_{ABp}+\mathcal E .
 \end{aligned}                                                     \tag{5}
$$
All three use [Routes §4](paired-intact-routes.md) with vertex
labels divided by their masses. Here are the continuous couplings
in units $2Nh$.

* First take signs $+,-,+$ and centers all $1.5$. Give each
  length a uniform marginal on a centered interval of width
  $1-\nu$ for arbitrarily small fixed $\nu>0$. The signed sum
  must be uniform on $[1,2]$. Use the sphere construction of
  Routes with three vectors of norm $(1-\nu)/2$ and signed sum
  $(1/2,0)$. After perturbing the two internal vertices by
  independent continuous densities of radius $\nu/8$, each
  length is strictly interior and each marginal density is at
  most $1/(1-\nu)$. This extra factor can be included in the
  relative error because $E_{ABp}\le 2\mathsf P/(\mu_A\mu_B)$.
* For the second use exactly the eleven-edge path of Routes,
  alternating labels $A,B$ starting down, with all edge
  parities $p$.
* For the last take six alternating directions with downward
  centers $1.25$ and upward centers $1.75$. The signed sum
  of centers is $1.5$. Start upward for $AA$, downward for
  $BB$, always alternating labels so that every edge in
  increasing order is $AB$. All edge parities are $p$, hence
  the total parity is zero. Use the same sphere construction
  with all six half-widths $3/(2\cdot6.01)$, whose sum exceeds
  $1/2$. The two groups of intervals are disjoint with
  positive margins, hence remain disjoint and interior after
  sufficiently small fixed independent perturbations of the
  five internal positions. The sum of all six marginal
  densities is at most $6.01$.

In each construction the required vectors exist by the polygon
inequality. At an internal vertex use the step-$2h$ lattice
with residue modulo $2h$ given by the initial residue plus $h$
times the sum modulo two of the preceding edge parities.
This gives exactly the required final lattice. The $O(1/N)$
offset of the true endpoint in normalized coordinates is
absorbed by the positive margins. The mesh argument of Routes
then applies unchanged. All free positions have the individual
progression means of Redirection §1, including after translating
to an edge's lower endpoint, and the same hyperplane boundary
bound controls the original target interval.

## 4. A cost concentrated on a short arc

In the angular version put
$$
 H(e(y))=.036\max(0,1-((\|y\|-.45)/.045)^2),
 \qquad \bar H=\int_0^1 H(e(y))\,dy
         =\frac83(.036)(.045)=.00432 .
$$
For units $\xi=e(x),\zeta$, put $\psi=\zeta\xi=e(y)$.
There is a potential $\mathcal V$ satisfying
$$
 \Re[\zeta(1-\xi)]\le (k_0+H(\psi))(1-\Re\xi)
       +\mathcal V(\xi^2,\psi^2)-\mathcal V(\xi,\psi) .            \tag{6}
$$
It obeys the two bounds of
[Weighted (11)](paired-intact-weighted.md#8-a-larger-coefficient-from-the-signed-transfer)
in the variables $\xi,\psi$.

Here are the changes to the integer verification in Weighted §8.
The [verifier](experiments/paired_centered.py) uses $M=512$,
scale $10^9$ and fine side $h_*=1/(2M)$. The residual is
$$
 \cos(2\pi(y-x))-\cos(2\pi y)-(k_0+H(e(y)))(1-\cos(2\pi x)).
$$
At each fine vertex replace $|\|y\|-.45|$ in $H$ by that
distance plus $h_*$, and round $H$ down to units of $10^{-9}$.
This lower bound holds throughout every incident cell.
Consequently the checked inequalities at the four vertices
of one cell also hold with $H$ frozen at its minimum on that
cell. Its coefficient together with $k_0$ is at most $1.0792$.
For this constant coefficient the same bilinear interpolation
proof as in Weighted §8 applies, then increasing to the actual
$H$ gives (6).

In detail the separate second derivatives of the frozen residual
are bounded by $(2\pi)^2(1+1.0792)$ in $x$ and $2(2\pi)^2$
in $y$, and its mixed derivative by $(2\pi)^2$.
Thus the margin $30/M^2$ at fine vertices off $x=0$ suffices
both away from and along the seam, where the interpolation
error bound is $30|x|/(M^2h_*)$ in signed coordinates.
Seven rounding units suffice since $2(2+1.0792)<7$ and the
subtracted products round down. The product of the scaled
profile and the scaled cosine loss is below $10^{17}$, well
within signed 64-bit range. The 70 iterations merely construct
the array. The final check verifies the inequality at every
fine vertex by upward rounding of the interpolant and the
margin. The array has minimum zero, maximum $866751414$
and vanishes along $x=0$. Thus its scaled bilinear extension
has both bounds in Weighted (11) exactly as there.

## 5. Measuring the cost against two distances

In this section we use $d,n$ also on units. Consider two
units $x_0,x_1$ and a finite probability distribution
$\nu$ with units $z_v$ and proxies $z^0_v=z_v+O(1/B)$. Write
$m=\mathbb E_\nu z_v$, $V=\mathbb E_\nu|z_v-m|^2$, and use
$d(x,z)=|x-z|^2/2$ and $n(x,z)=\|\arg(x/z)/(2\pi)\|$.
Let $0\le f_i(v)\le b_i$ be any available weights for $i=0,1$.
For any fixed nonnegative continuous profile $H$ there are
measures $\sigma_i$ on the circle, constructed only from the
available data, with masses at most
$$
       \mathbb E_\nu f_i+b_i/2+o(1)
$$
such that for every unit $w$ and either index $i$,
$$
 \mathbb E_\nu f_i(v) H(wz_v)d(x_i,z_v)
 \le
   \int H(wz)\,d\sigma_i(z)\cdot
   \mathbb E_\nu\big[d(x_0,z_v)+d(x_1,z_v)\big]
       +o(1)\,\mathbb E_\nu\big[n(x_0,z_v)+n(x_1,z_v)\big].       \tag{7}
$$
The errors are uniform for bounded $b_i$. Indeed for $V>0$
$$
 \frac{|x_i-z_v|^2}{\sum_{j=0}^1|x_j-m|^2+2V}
   \le 1+\frac{|z_v-m|^2}{2V}
$$
by the Cauchy–Schwarz inequality. The denominator is twice the summed mean
distance $d$. For $V^0\ge B^{-2/3}$ use the weights
$\nu(v) f_i(v)(1+|z_v^0-m^0|^2/(2V^0))$ at $z_v^0$.
Here $m^0,V^0$ denote the mean and variance computed from the
proxies. Each squared deviation and the variance change by
$O(1/B)$. Thus the change of masses in total variation on
indices is $O(1/(BV^0))=o(1)$, by first changing the numerator
at fixed denominator $V^0$, then summing the true squared
deviations to change the denominator. The change in profile is
uniformly $o(1)$. Use $d\ll n$.

Otherwise set $F_* = \{v:|z_v^0-m^0|>B^{-1/6}\}$.
On $F_*$ use masses
$$
 \nu(v)f_i(v)\left(1+
  \frac{|z_v^0-m^0|^2}{2\sum_{j\in F_*}\nu(j)|z_j^0-m^0|^2}\right)
$$
at $z_v^0$, omitting this part when $\nu(F_*)=0$.
If $\nu(F_*)>0$ then $V>0$, since a constant true unit on the
support would force all proxy deviations there to be $O(1/B)$.
Squared deviations on the set are accurate to relative $o(1)$,
and the partial sum in the denominator is at most $(1+o(1))V$,
so this covers the far set. For the rest use mass
$\mathbb E_\nu f_i\mathbf1_{v\notin F_*}$ at $m^0/|m^0|$.
This point exists since $1-|m^0|^2=V^0$. The masses from the
near and far sets sum to at most $\mathbb E_\nu f_i+b_i/2$.
When $|x_i-m|\ge B^{-1/10}$, on the near set we have
$|x_i-z_v|^2\le (1+o(1))|x_i-m|^2$, and the profile is uniformly
close to its value at the indicated point. When
$|x_i-m|<B^{-1/10}$, the near contribution can simply be included
in the error in (7), since $d(x_i,z_v)\ll B^{-1/10}n(x_i,z_v)$
there. This proves (7) even when $V=0$.

## 6. A correction using the shared row endpoint

For fixed physical $t$, outgoing reference $p$ and incoming
reference $i$, write
$$
 u_p=t+ph,\qquad y=u_p-2rh,\qquad s=y+ih,\qquad
 v=t+2r'h .
$$
Thus the reference before the middle vertex is $s$, using the
physical weight $\omega_0(y)$. The final endpoint $v$ is shared.
Fix a small constant $\theta>0$. Partition each step-$2h$
lattice of physical $t$ into blocks $I_\ell$ of
$\lfloor\theta N\rfloor$ consecutive vertices. Use all blocks
meeting the scan and its fixed $O(T)$ enlargement needed for
translations. All sites remain in the working range since
$T=o(X)$. Form
$$
 S_{\ell,p}=\bigcap_{t\in I_\ell}\{t+ph-2rh\},\qquad
 V_\ell=\bigcap_{t\in I_\ell}\{t+2r'h\}.
$$
Here both intersections use the full allowed row intervals
and have size $N-|I_\ell|+1$. On $V_\ell$ use probability
weights proportional to $Q(v)$ and apply (7) to $x_p=z(u_p)$,
$z_v=z(v)$ and $z_v^0=z^0(v)$. Take the available function
$f_{A,p}=F_{A,p}/Q$, zero where $Q=0$, separately for
each $A\in\mathcal D$ and $p$. Obtain a measure
$\sigma_{A,p}$ of mass at most $m_{A,p}+O(\eta)+o(1)$ where
$$
 m_{A,p}=\frac{\sum_{B\in\mathcal Q}\mu_B x_{ABp}}
                      {\rho k\Lambda_A}
          +\frac{\max_{B\in\mathcal Q} x_{ABp}}{2 k\Lambda_A}.
$$
Indeed these are the weighted mean and half the supremum upper
bound in that lemma, using Redirection §1 for the mean.

Define
$$
 \begin{aligned}
 T_{A,p}(t)&=\frac1{2N}\sum_{i=0}^1\sum_{y\in S_{\ell,p}}
 \omega_0(y)\int H(W_0(u_p)\overline{z^0(y+ih)}z)
                                     \,d\sigma_{A,p}(z),\\
 \Theta(t)&=\sum_{p=0}^1\sum_{A\in\mathcal D}L_A(u_p)T_{A,p}(t),
           \qquad \omega=\omega_0+\Theta .
 \end{aligned}
$$
The measures $\sigma_{A,p}$ and all rotations except $W_0(u_p)$
are fixed throughout the block. By (2) the mean is
$\mu_A\bar H+O(\eta)+o(1)$ for $L_A H(W_0\alpha)$ on any
full block, uniformly in unit $\alpha$. Also
$N^{-1}\sum_{y\in S_{\ell,p}}\omega_0(y)\le1+O(\eta)+o(1)$
by §2. Thus on any interval of $N$ consecutive step-$2h$ sites,
allowing two incomplete blocks,
$$
 \mathbb E\Theta\le
     \bar H\sum_{A\in\mathcal D,p}\mu_A m_{A,p}
                +O(\eta+\theta)+o(1)<\delta_0,                   \tag{8}
$$
using the table bound below. The same holds in tapered mean
by splitting each lattice into $N$-site blocks and taking
$C_0$ sufficiently large, as in Weighted §2.

## 7. Paying the angular cost

First use $\omega_0$ alone. Follow Redirection §2 with incoming
reference $i$ at $s=y+ih$, $u=s+\ell_i(r)$, outgoing reference
$p$ and $v=u+\ell_p(r')$. On each label $A\in\mathcal D$
insert
$$
 S_0(u)F_{A,p}(v)+(1-S_0(u))F'_{A,p}(v).
$$
The term involving $1-\overline{z(s)}z(v)$ costs $\mathcal E$
by conditioning on $s,i,p,r+r'$ and using (2) as in Redirection.
For the remaining term put
$$
 \xi=\overline{z(u)}z(v),\qquad
 \zeta=W(u)\overline{z(s)}z(u),\qquad
 \psi=W(u)\overline{z(s)}z(v).
$$
The subtracted quantity on this edge is $\Re[\zeta(1-\xi)]$.
On the $S_0$ part apply (6). On an ordinary advance $\xi$
squares exactly and, when $S_0(u)>0$, $\psi$ squares within
$\eta+O(1/B)$. The potential difference therefore costs
$\mathcal E$ as in Weighted §8. The error in its terminal
value is bounded by $O(\eta+1/B)|1-\xi|$ by Weighted (11),
and the remaining factors vary by $O(1/J)$. On the complement
use the chord bound Weighted (5) as in Redirection. Any bounded
weight in that estimate can first be divided by a fixed
constant.

The constant part of the resulting cost against $d(u,v)$ is
$$
 \omega_0(y)L_A(u)
  [k_0 F_{A,p}(v)+c_e(1-S_0(u))Q(v)].
$$
Translate the taper to the physical start $t=u-ph$ of the
outgoing edge. Averaging the predecessor weight over $r$ gives
$1+O(\eta)+o(1)$ by §2. The exceptional allowance in (3) pays
the whole $c_e$ term after summing $A$. This leaves the
coefficient $k_0$ on $F_{A,p}$ plus a nonnegative profile cost.

In the coordinates of §6 the latter cost, dropping $S_0\le1$,
is at most
$$
 \frac12\sum_t\lambda_0(t)\sum_{p=0}^1\sum_{A\in\mathcal D}
 L_A(u_p)\mathbb E_{i,r,r'}\omega_0(y) F_{A,p}(v)
     H(W(u_p)\overline{z(s)}z(v))d(u_p,v)+\mathcal E .           \tag{9}
$$
Here $i,p$ are independently uniform, so the factor $1/2$
outside remains after averaging over $i$. Restrict $y,v$ to
the sets $S_{\ell,p},V_\ell$. The discarded first rows cost
$O(\theta+1/N)$ times $\mathsf P$ plus the boundary term,
because $d(u_p,v)$ is independent of $r$ and $d\ll n$.
The discarded second rows lie within $\theta N+1$ of a row end.
For each fixed $r'$ the unmarked tapered sum of $n(u_p,v)$
is $O(\mathsf P)$ plus boundary error by Redirection §3.
This also bounds the discarded second rows by the allowed error.

For each retained $y,i$ apply (7) with $w=W(u_p)\overline{z(s)}$.
Multiply by $N^{-1}\sum_{v\in V_\ell} Q(v)$ and extend the
nonnegative distance sums to all $r'$. The error in (7) is
relative since the mean of $n$ on these rows occurs in
$\mathsf P$. Replacing $w$ in the resulting integral by
$W_0(u_p)\overline{z^0(s)}$ costs uniformly $o(1)$ times
the summed mean of $d$. Thus (9) is bounded above by
$$
 \frac12\sum_t\lambda_0(t)\Theta(t)\mathbb E_{r'}Q(v)
            [d(u_0,v)+d(u_1,v)]+\mathcal E .                    \tag{10}
$$

Now take the contribution of $\Theta$ to the gain.
The good terms at the two references give exactly (10) up to
$\mathcal E$. For the nonquiet terms insert $F_{A,p}$ alone.
The conditioning on $s,i,p,r+r'$ works unchanged because the
incoming weight $\Theta(y)$ is bounded and fixed at fixed $s,i$.
For the other term use the absolute chord length $|z(u)-z(v)|$.
After translating the taper to $t$, **first average over $r$**
at fixed $u,p,r'$. The only remaining factor depending on $r$
is $\Theta(u-2rh)$, so (8) bounds its average by $\delta_0$.
The remaining weight $L_A(u)F_{A,p}(v)$ varies by $O(1/J)$
on ordinary advances. Weighted (5) thus charges at most
$1.462\delta_0$ against $L_A(u)F_{A,p}(v)d(u,v)$ up to
$\mathcal E$. This uses no ordinary variation of $\Theta$.

The total coefficient on $F_{A,p}$ is now
$k_0+1.462\delta_0=k$. Relabeling the outgoing edge as the
original edge gives exactly the $v_{ABp}$ of (4) against
$L_A(s)L_B(s+\ell_p(r))d(s,s+\ell_p(r))$. Nonnegativity and
Weighted (5) with $1/k_n>3.39464$ give (4).

## 8. Finite checks and conclusion

Run the [verifier](experiments/paired_centered.py) from the repository root
with assertions enabled. The first command uses only the standard
library. The second adds the angular calculation using NumPy.

~~~sh
python3 -B experiments/paired_centered.py --direct
python3 -B experiments/paired_centered.py
~~~

The code encloses $\ln 2$ by the first 25 terms of
$2\operatorname{arctanh}(1/3)$ with tail less than $3^{-50}$ and
bounds $\beta$ by alternating Taylor sums. It enumerates all
64 bit patterns, checks the two label lists, verifies that each
$\mu_A>.00005$ and computes interval bounds for the normalizing
factors in (3). The weights $w_j$ and normalizers $\Lambda_A$
are positive and the insertion coefficients are nonnegative.
The checker verifies positivity of $v_{ABp}$ for $B\in\mathcal Q$.

In the angular case it also verifies
$$
 \sum_{A\in\mathcal D,p}\mu_A m_{A,p}<.6311,\qquad
                   .036 m_{A,p}<.13 .
$$
The first bound gives $.00432\cdot .6311<\delta_0$ in (8).
The second gives $\Theta<.26$ eventually by §6, since at
each of two references the label weights sum to at most one.
With these bounds the checker gives $.58<\omega<4.42$ in
both versions.

For $c=1.66728$ in the direct version or $c=1.6754$ in the
angular version, start from
$$
   \frac12\sum_{A,B,p}\mu_A\mu_B(v_{ABp}-c/3.39464) E_{ABp}.
$$
Number the variables by $2(13A+B)+p$. Each table line
$e,f,g,h,w$ after the first seven gives a positive multiplier
$10^{-14}w$ on an expression bounded above by $\mathcal E$
by §3.

* For $f\ge0$ add this multiple of $E_e-E_f-E_g-E_h$.
  The checker verifies the path orientation and parity sum.
* For $f=-1221$ or $-601$ require $g=h$ and add the
  multiple of $E_e+(f/100)E_g$, checking the corresponding
  reversal or six-edge path.

After the 299 direct or 305 angular additions the verifier
checks a strictly positive rational lower bound for every
coefficient. Since all the variables are nonnegative, (4)
now gives $\mathsf M\ge c\mathsf P+\mathcal E$.

The tapered mean of $\omega$ is at most $1+\delta_0$ up to
arbitrarily small errors by §2 and (8). In the angular case
$$
                      \frac{1.6754}{1+.00273}>1.67083 .
$$
Choose the path margins and block proportion sufficiently
small, then the taper constant and test length sufficiently
large and the tolerances sufficiently small, as in Routes.
Taking the scale large leaves strictly positive slack above
$1.6672$ and $1.6708$ respectively, including after normalization.
The endpoint argument of Routes §5 absorbs the boundary term
on the central plateau at unbounded scales. This proves (1)
and the direct variant.
