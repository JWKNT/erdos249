# A signed gain of 1.508 times the discrepancy on the intact rows

At every legal gap and step the **original** signed gains at both
references satisfy a stronger weighted estimate. On the full row
interval the coefficient in [Weighted §8](paired-intact-weighted.md#8-a-larger-coefficient-from-the-signed-transfer)
increases from $1.424$ to $1.508$. The same weight on physical
starts works for both references. Each test keeps every term, every
row with its original weight, the odd pairing and frequency one.

The proof keeps track of which of the two neighboring references
has a small omission. The main geometric estimate compares distances
on the original directed shifts with distances in the opposite order.
An eleven-edge path achieves this with every individual edge in the
allowed displacement interval.

The lower bound is proportional to a discrepancy that can still
vanish. In particular it does not imply irrationality.

## 1. Result at the original cutoffs

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) at
integer scale $X$, with consecutive physical scan $I$ of
$t=3n-3+j_0$ for $4\mid n$, $.852X\le n\le .878X$ and
$0\le j_0\le11$. Use any original strict gap $G$ and legal step
$h=2p\Pi$ of [Weighted §1](paired-intact-weighted.md#1-statement).
Thus
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad m^3\le p\le2m^3,\\
 N=\lfloor X^{.8}\rfloor,\quad T=Nh,\quad
 L=\left\lfloor\log_2\frac X{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Here $p,q$ denote primes. With $\Delta_h f(x)=f(x+h)-f(x)$ put
$$
 \begin{aligned}
 V(x)&=\sum_{1<d<x,\ d\mid x,\ (x/d,\Pi)=1}\varphi(d),\\
 D_j(x)&=\sum_{k=1}^j 2^{-k}\Delta_h\Delta_G V(x+k)
                                  &&(j=L,m,\infty),\\
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i .
 \end{aligned}
$$
Average uniformly over $N\le r<2N$. For $i=0,1$ write
$$
  g_i(t)=\mathbb E_r[\cos(2\pi U_i)-\cos(2\pi A_i)],\qquad
  H_i(t)=\mathbb E_r\|Y_i\|,
$$
using distance to the nearest integer. Take any nonempty
subinterval $I_0$ of $I$, let $R_0$ be its distance from the
complement of $I$, and put
$\lambda(t)=\exp(-\operatorname{dist}(t,I_0)/(C_0 T))$.

**Theorem.** With the weight $\omega$ in §2 and suitable absolute
constants, at all sufficiently large scales
$$
 \boxed{\displaystyle
 \sum_{t\in I}\lambda(t)\omega(t)g_i(t)
   \ \ge\ 1.508\sum_{t\in I}\lambda(t)H_i(t)
       -O\big(T e^{-R_0/(C_0 T)}\big) \qquad(i=0,1).}           \tag{1}
$$
The weight satisfies $.58<\omega<2.82$ and uses only finite lists
near the two references. The bound also holds with the two main
sums separately normalized by $\sum_I\lambda\omega$ and
$\sum_I\lambda$, respectively, and error divided by $\sum_I\lambda$.
For $I_0=[2.557X,2.633X]\cap\mathbb Z$ one may drop the error
at unbounded scales simultaneously for all legal gaps and steps.
The theorem here is for the full row interval. The reversal in §4
uses the lattice of all rows.

## 2. Three weights at a vertex

Write $e(x)=\exp(2\pi\mathrm i x)$,
$W(s)=e(D_L(s)-D_\infty(s))$ and $W_0(s)=e(D_L(s)-D_m(s))$.
Use the following tests from Weighted, with $J$ large and $\eta>0$
small and fixed. All shifts in the maxima are integers.
$$
 \begin{aligned}
 Q(s)&=\frac1J\sum_{j=1}^J
  \mathbf1_{\max_{|v|\le j}\|D_L(s+v)-D_m(s+v)\|\le\eta},
             \qquad D(s)=1-Q(s),\\
 S_0(s)&=\frac1J\sum_{j=1}^J
  \mathbf1_{\max_{|v|\le j}|W_0(s+v+1)-W_0(s+v)^2|\le\eta}.
 \end{aligned}
$$
Define
$$
 \begin{gathered}
 \rho=e^{-1/(8\ln2)},\qquad
 \pi_C=\rho^{3/2},\quad \pi_R=\rho-\rho^{3/2},\quad \pi_D=1-\rho,\\
 k_*=1.066,\qquad c_e=.396/\rho,\quad c=1.75801863,\quad
 a=1-(1-\pi_C)c,\quad b=a+c,\\
 \omega(t)=a+c(1-Q(t)Q(t+h))
       + c_e\max_{s\in\{t,t+h\}}D(s)(1-S_0(s)).
 \end{gathered}                                                 \tag{2}
$$

Fix $i$, write $s=t+ih$ and use the three vertex weights
$$
 C(s)=Q(s)Q(s+(1-2i)h),\qquad R(s)=Q(s)-C(s),\qquad D(s).
$$
Their sum is one. Each varies by $O(1/J)$ per ordinary advance.
With $\Omega(s)=\omega(s-ih)$,
$$
 \Omega(s)\ge aC(s)+bR(s)+bD(s)+c_eD(s)(1-S_0(s)).
$$
Take independent uniform $\delta,\delta'$ of the form $(2r-i)h$.
For any $A,B'\in\{C,R,D\}$ the progression estimates are
$$
 \mathbb E_s A(s)=\pi_A+O(\eta)+o(1),\qquad
 \mathbb E_s A(s)B'(s+\delta)=\pi_A\pi_{B'}+O(\eta)+o(1).       \tag{3}
$$
They hold on any interval of at least $\epsilon N$ consecutive
sites of a progression of step $2h$ in $[2.5X,2.7X]$ for fixed
$\epsilon>0$, also in reverse. Longer intervals can be split.
Indeed [Weighted §2](paired-intact-weighted.md#2-the-omission-on-a-moving-progression)
gives the independent limiting omission units at any fixed
number of distinct translates used here. For a specified
reference $Q$ tests two underlying atoms and $C$ tests three,
up to $O(\eta)$ in limiting mean. The groups for $s,s+\delta$
are disjoint since $|\delta|\ge (2N-1)h$.
Also $\mathbb E_s D(s)W(s)=O(\eta)+o(1)$ and
$\mathbb E_s(1-S_0(s))=o(1)$ by the same estimates and
Weighted §8. Thus $\Omega$ has mean $1+O(\eta)+o(1)$.
The normalization argument at the end of Weighted §2 applies.

Use the brackets and distances
$$
 \begin{aligned}
 \lambda_i(s)&=\mathbf1_{s-ih\in I}\lambda(s-ih),&
 \langle f\rangle&=\sum_s\lambda_i(s)\mathbb E_{\delta,\delta'} f,\\
 u&=s+\delta,&
 n(x,y)&=\|D_\infty(x)-D_\infty(y)\|,\\
 d(x,y)&=1-\cos(2\pi n(x,y)),&
 P_1&=\langle n(s,u)\rangle=\sum_I\lambda H_i,\\
 E_{AB'}&=\frac{\langle A(s)B'(u)n(s,u)\rangle}{\pi_A\pi_{B'}},&
 M_i&=\sum_I\lambda\omega g_i .
 \end{aligned}
$$
Then $P_1=\sum_{A,B'}\pi_A\pi_{B'}E_{AB'}$ exactly. Throughout,
$\mathcal E$ denotes an error bounded by an arbitrarily small
fixed multiple of $P_1$ plus $O(T e^{-R_0/(C_0 T)})$.
We choose $C_0,J$ large, $\eta,\epsilon$ small, then $X$ large,
as in [Weighted §3](paired-intact-weighted.md#3-ordinary-advances-and-the-two-distances).
In particular translating any edge sum by $O(T)$ costs this error
when the absolute sum with its taper is $O(P_1)$ up to the boundary
term. Relative errors matter even on very small discrepancies.

## 3. Changing the endpoint used in the signed estimate

Put
$$
 \beta_R=.82369647,\quad \beta_C=(1-\pi_R\beta_R)/\pi_C,\quad
 F=\beta_C C+\beta_R R,\qquad F_1=(k_* F+c_e Q)/1.462.
$$
Both $F$ and $F_1$ are nonnegative, bounded by $1.24$, and
have mean $1+O(\eta)+o(1)$ on the progressions in (3).
We claim
$$
 M_i\ge 3.394
   \sum_{A\in\{C,R,D\},\,B'\in\{C,R\}}
       v_{AB'}\pi_A\pi_{B'} E_{AB'}+\mathcal E,\qquad
 \begin{cases}
 v_{CB'}=a,\\
 v_{RB'}=b,\\
 v_{DB'}=b-k_*\beta_{B'} .
 \end{cases}                                                     \tag{4}
$$

Here are the modifications to [Weighted §§4,8](paired-intact-weighted.md#4-conditioning-on-the-sum-of-two-displacements).
Let $z(s)=e(D_\infty(s))$ and $v=u+\delta'$. The reference
tail costs $O(1/B)$ times the chord distance, giving
$$
 M_i=\Re\langle\Omega(s) W(u)(1-\overline{z(s)}z(u))\rangle
            +\mathcal E .
$$
Split by $Q(u)+D(u)$. The first part is
$\langle\Omega(s)Q(u)d(s,u)\rangle+\mathcal E$ by
$|W(u)-1|\le 2\pi\eta+o(1)$ on $Q(u)>0$.
In the second part insert
$$
                  S_0(u) F(v)+(1-S_0(u)) F_1(v)
$$
at cost $\mathcal E$ by averaging over $\delta'$. Split the
difference as
$1-\overline{z(s)}z(v)+\overline{z(s)}(z(v)-z(u))$.
The first term contributes $\mathcal E$. Indeed given $s$ and
$\delta+\delta'$ the endpoints and their factors are fixed.
The averages of both $D(u)W(u)S_0(u)$ and
$D(u)W(u)(1-S_0(u))$ are $O(\eta)+o(1)$ on the resulting
progressions of length at least $\epsilon N$, by §2.
For shorter pieces both rows are within $\epsilon N+1$ of
the same end. Bound the chord by the sum of the two successive
chords. For the first use the restriction on $\delta'$,
and for the second translate to $u$ and use the restriction on
$\delta$. This costs $O(\epsilon+1/N)P_1$ plus boundary error.

The second term uses the real part of $-\zeta(1-\xi)$ with
$\xi=\overline{z(u)}z(v)$, $\zeta=W(u)\overline{z(s)}z(u)$.
Apply Weighted (10)–(11) on the $S_0$ part and the chord
bound Weighted (5) on its complement. The factors depending
on $s,u,v$ vary by $O(1/J)$ on a simultaneous ordinary advance,
and the potential errors are bounded by the chord on $(u,v)$
times $O(1/J+\eta+1/B)$ up to the taper errors, exactly as
in Weighted §8. Any weight exceeding three in (5) may first be
divided by a fixed constant. The cost against $d(u,v)$ is thus
$$
 \Omega(s)D(u)\big[S_0(u)k_*F(v)+(1-S_0(u))1.462F_1(v)\big].
$$
Translate the base to $u$, average $\Omega(u-\delta)$ by (3)
and relabel. The total cost is
$$
 \langle D(s)[k_* F(u)+c_e(1-S_0(s))Q(u)]d(s,u)\rangle
       +\mathcal E .
$$
The allowance in (2) pays the term with $c_e$.
All remaining coefficients in (4) are strictly positive.
Apply Weighted (5) with $n$ for each product of vertex weights
and use $1/k_n>3.394$. This proves (4).

## 4. Reversing two weights on the actual displacement interval

We prove
$$
                         E_{CR}\le 12.21 E_{RC}+\mathcal E .     \tag{5}
$$
The order matters because the row displacements are positive.
The construction uses an odd number of steps so that it also
works on the odd displacement lattice of reference one.

### A path of eleven edges

Set $K=12.21$, $\tau=(2.5-61/(2K))/11>0$.
Measure displacements in units of $2Nh$. First take a uniform
real $y\in[1,2]$. From 0 to $y$ use six downward and five
upward edges in alternation, starting downward. Require the
length of each downward edge to be uniform on
$[1+\tau,1+\tau+6/K]$, and that of each upward edge to be
uniform on $[2-\tau-5/K,2-\tau]$. These intervals are disjoint.
The sum of the five upward means minus the six downward means
is $4-11\tau-61/(2K)=1.5$.

Such a coupling exists. Take eleven plane vectors with lengths
equal to the respective half-widths. Choose them so their sum
with signs given by the edge directions is $(1/2,0)$. This is
possible by the polygon inequality, adjoining a twelfth side of
length $1/2$. Indeed the attainable lengths of the resultant
vary continuously between the sum and the excess of the longest
length over the others or zero, as follows by adding one vector
at a time. Add to each edge's mean the scalar product of its
vector with the first two coordinates of a uniform point on
the unit sphere in three dimensions. A coordinate in any unit
direction is uniform on $[-1,1]$, by the area formula for a
spherical zone. The signed sum is $1.5$ plus half the first
coordinate. This also defines the path for every fixed $y$ by
fixing that coordinate and using uniform longitude.

Perturb each of the ten internal positions independently with
the same continuous probability density supported in
$[-\tau/4,\tau/4]$, independently of the sphere point. Then
all lengths remain strictly between one and two. The conditional
density $f(y,x_1,\ldots,x_{10})$ of the internal positions
is bounded and continuous on the closed target interval times
a fixed compact box, vanishing outside that box. Indeed it is
an average of products of ten translated continuous densities,
and the latitude parametrization is continuous even at the
poles. Before perturbation the sum of the eleven marginal length
densities was at most $K$, since the two intervals are disjoint.
After perturbation each density is convolved with a probability
law. The two groups still have disjoint supports, so the sum
is still bounded by $K$.

### Passing to the row lattice with relative errors

Use the actual endpoint $u=s+(2r-i)h$. Put $y=r/N$ and
$v_0=s,v_{11}=u$. For $1\le j\le10$ sum over positions
$v_j\equiv s+ijh\bmod 2h$, with
$x_j=(v_j-s)/(2Nh)$. Give these paths mass $N^{-10}f(y,x)$.
The actual final coordinate differs from $y$ by $-i/(2N)$.
The length margins ensure every increasing edge has displacement
$(2r'-i)h$ for an original row $N\le r'<2N$. Attach the
factor $C/\pi_C$ to the even vertices and $R/\pi_R$ to the
odd vertices, evaluated at their positions. In particular
every edge in increasing order goes from $R$ to $C$.

For fixed $s,r$ the sum of the path masses times the ten
internal factors is one up to an arbitrarily small uniform
error. To see this, use a fine fixed rectangular mesh on the
box. On each rectangle the sums of the factors separate into
ordinary progression sums, so (3) applies in each coordinate.
The uniform continuity of $f$ controls the oscillations on the
mesh, and its integral at fixed $y$ is one. Take the mesh
first, then $\epsilon,\eta$ sufficiently small and $X$ large.
Inserting the paths and all their factors into the unmarked
sum of $n(s,u)$ therefore gives $E_{CR}+\mathcal E$.

Bound $n(s,u)$ by the sum of the eleven edge distances.
In each summand fix the lower spatial endpoint $l$ of the
edge and its displacement $(2r'-i)h$. Replace the taper at
$s$ by the taper at $l$. The translation is $O(T)$.
For fixed $l,r'$ the total mass over the other ten positions
is bounded by a constant since there are $O(N^{10})$ choices
and each has mass $O(N^{-10})$, besides the common row factor
$1/N$. This proves the stated relative and boundary error
bounds for this change of taper.

The other ten positions are now free on their respective
lattices of step $2h$ relative to $l$, subject to the density
and the original target range. At least one original endpoint
is free. The constraint $1\le r/N<2$ cuts the box by two
planes, and boxes of mesh width $\zeta$ meeting the planes
have total normalized volume $O(\zeta+1/N)$ uniformly in
$r'$. On the remaining boxes apply the same product of
progression means as before. In the continuous coordinates,
changing the origin from $s$ to $l$ and keeping the new
edge length as one coordinate has absolute determinant one.
Indeed the linear position differences in either system are
integer linear combinations of those in the other. Offsets
in the normalized row coordinates are $O(1/N)$ and disappear
by continuity and the boundary-box bound. Consequently for
each fixed $l,r'$ the remaining sum apart from the two endpoint
factors equals the continuous marginal length density of this
edge at $r'/N$ up to an arbitrarily small uniform error. The
section integral defines a continuous density here, by the
same plane bound. All progressions used stay in the range of
(3) since $T=o(X)$.

The endpoint factors are $(R(l)/\pi_R)(C(l+(2r'-i)h)/\pi_C)$.
Summing the densities gives at most $K$, proving (5).
Uniformity in the fixed row above is what allows all mesh
errors to be charged to $P_1$, however small it is.

## 5. Paying for every type of edge

For $A,B',J_1,J_2$ chosen from the three vertex weights,
$$
 \begin{aligned}
 E_{AB'}&\le E_{AJ_1}+E_{J_1J_2}+E_{B'J_2}+\mathcal E,\\
 E_{AB'}&\le E_{J_1 A}+E_{J_1 J_2}+E_{J_2 B'}+\mathcal E .
 \end{aligned}                                                   \tag{6}
$$
For the first inequality take $w=s+\delta'$ and $v=u+\delta'$.
Apply the triangle inequality along $s,w,v,u$ with factor
$A(s)J_1(w)J_2(v)B'(u)$, dividing by the product of the four
masses. On the left average in $\delta'$ by (3).
For the first edge average in $\delta$. For the middle edge
translate to base $w$ and average in $\delta'$, and for the
last translate to $u$ and average in $\delta$. In each case the
other two factors have the specified product mean up to the
error of (3), so this costs $\mathcal E$. For the second
inequality take $w=s-\delta'$, $v=u-\delta'$ and use the same
averages. The first and last edge orientations are reversed.

Write $(U,V_0,D_0)=(\pi_C,\pi_R,\pi_D)$ for this calculation.
In $P_1$ replace all the distances whose second index is $D$
by the following upper bounds from (6), suppressing $\mathcal E$.
$$
 \begin{array}{ll}
 E_{CD}\le 2E_{CC}+E_{DC} &\text{on coefficient }UD_0-x,\\
 E_{CD}\le E_{CR}+E_{RC}+E_{DC}&\text{on coefficient }x,\\
 E_{RD}\le E_{RR}+E_{RC}+E_{DC},\\
 E_{DD}\le E_{DR}+E_{RC}+E_{DC}.
 \end{array}
$$
On coefficient $y$ of $E_{CR}$ use the second inequality of
(6) with $J_1=J_2=R$, costing $E_{RC}+2E_{RR}$. On a further
coefficient $z$ use (5). Take
$$
          x=.03498740,\qquad y=.00511946,\qquad z=.01271070 .
$$
This bounds $P_1$ by the sum over $CC,CR,RC,RR,DC,DR$ with
respective coefficients
$$
 \begin{gathered}
 U^2+2(UD_0-x),\qquad UV_0+x-y-z,\qquad
 V_0U+x+V_0D_0+D_0^2+y+12.21z,\\
 V_0^2+V_0D_0+2y,\qquad D_0U+D_0,\qquad D_0V_0+D_0^2,
 \end{gathered}
$$
plus $\mathcal E$. Each coefficient in (4) exceeds $1.5085$
times the corresponding coefficient here, by the
[rational check](experiments/paired_intact_routes.py).
The check also verifies positivity of the allocations, the
weight bounds and the path margins.

Thus $M_i\ge 1.5085P_1+\mathcal E$. Choose all relative errors
small enough to leave the coefficient $1.5082$ even after
normalization. This proves (1). For the error-free assertion,
[Weighted §6](paired-intact-weighted.md#6-absorbing-the-endpoints-on-an-unbounded-sequence-of-scales)
applies directly with the full interval. Under irrationality it
gives $P_1\ge(1-1/N)/3$ on the central plateau for both
references at unbounded scales, uniformly in the trials. The
extra $.0002$ then absorbs the boundary term. Under rationality
the actual and omitted phases eventually coincide modulo one
and both sides vanish. Neither the path nor the signed estimate
excludes this last possibility.
