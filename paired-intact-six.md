# Six possible exceptions for simultaneous negative cosines

At the path proportions of [the Fibonacci count](paired-intact-fibonacci.md),
the exceptional set has size at most **six** over all gaps and
steps, and at most **three** for a prescribed gap. The argument
uses a split on one mask bit at a time. Every dependence shared
by the two sides of a split gives a product of complete phases
whose conditional law is known. Subtracting its entropy when
combining the two sides lets us count all the masks, including
affinely dependent ones.

## 1. Statement

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) with
the original odd pairing, all legal gaps $G$ and steps $h=2p_*\Pi$,
both lengths $L,m$, all $N$ rows and the full interval $I$ of
consecutive physical starts $t=3n-3+j$. Use the [band masks and
notation of Eight §1](paired-intact-eight.md#1-the-trial-and-the-conclusion).
Thus for $J=\lfloor c\sqrt m\rfloor$ a mask $S$ deletes any
selection of the proper-divisor bands $(2^{j-1},2^j]$,
$J\le j\le 2J$, and optionally also $(1,2^{J-1}]$, at both
lengths. Write $V_S$ for the retained table. With
$e(x)=\exp(2\pi\mathrm i x)$ and $\Delta_u f(t)=f(t+u)-f(t)$ put
$$
 \begin{aligned}
 Y_{S,k}(t)&=\sum_{j=1}^k2^{-j}V_S(t+j),&
 A_k(t)&=e(\Delta_h\Delta_G Y_{S,k}(t)),\\
 M(t)&=\frac1N\sum_{r=N}^{2N-1} A_L(t+2rh),&
 R_i(t)&=A_m(t+ih),\\
 C_i(t)&=\Re(M(t)\overline{R_i(t)}),&
 P_i(t)&=\frac{M(t)\overline{R_i(t)}}{N^{-1}+|M(t)|},\qquad i=0,1 .
 \end{aligned}
$$

**Theorem.** For every sufficiently small fixed $c>0$ there
are $a,d>0$ and a positive integer $b$ for which the following
holds at every sufficiently large scale. In each row of the
table, outside the stated number of exceptional masks, for
**every** indicated gap and every legal step there are at least
$aX$ starts $t$ such that the path $t+vh$, $0\le v<b$, lies
in $I$ and has this property. For every pair of unit complex
numbers $\kappa_0,\kappa_1$ there are **more than $\delta b$**
indices $v$ satisfying
$$
                \Re(\kappa_i P_i(t+vh))\le-d
                                \qquad (i=0,1).                \tag{1}
$$

| Legal gaps | $\delta$ | Maximum number of exceptional masks |
|---|---:|---:|
| All | $.0035$ | $6$ |
| All with $G\le .016X$ | $.0004$ | $3$ |
| Any single prescribed $G$ | $.01$ | $3$ |

The exceptional set is common across the trials of a row
at the given scale. It may depend on the row and, in the last
row, on the prescribed gap. It may contain the empty mask.
Taking both rotations equal to one and using the path
multiplicity bound $b$, at least $\delta aX$ distinct starts
$z$ satisfy
$$
                 \max_{i=0,1}C_i(z)\le-d(N^{-1}+|M(z)|)
$$
in each successful trial. These are the actual finite cosine
means at frequency one.

## 2. Entropy on a finite set of translates

Fix one row and suppose $r$ distinct masks fail along a sequence
with $a,d\to0$, where $r=7$ in the first row and $r=4$ in
the others. For each mask $S_s$ choose a failing gap $G_s$
and step $h_s$, so only $o(X)$ starts succeed in (1) for that
trial. In the last row the gap is common. We use the construction
of [Fibonacci §§2–5](paired-intact-fibonacci.md#2-a-finite-set-of-translates-inside-the-scan)
with these $r$ masks. We record precisely which parts of its
joint law are needed.

With a small grid error $\epsilon>0$, take the base set $E$
and vertex set $V$ there. Write $n=|E|>0$ and $v=|V|$.
These are bounded before the scale limit. Passing to a
subsequence, fix the incidence patterns and the limit
$\gamma$ of $G_*/X$. By Fibonacci (2),
$$
      v/n\le 1+\gamma/.0779+O_r(\epsilon),                     \tag{2}
$$
where $G_*=\max_s G_s$ in the first two rows and $G_*=0$
in the last. In the stationary limit under ordinary advance,
condition on all the sampled raw omissions being active as
in Fibonacci §3. This event has positive probability. Write
$O$ for their trajectories. Use the complete units
$$
 T_{s,x}=\begin{cases}
     e(Y_{S_s,\infty}(t+x)) &\text{in the first two rows},\\
     e(\Delta_G Y_{S_s,\infty}(t+x)) &\text{in the last row}
 \end{cases}
 \qquad (x\in V).
$$
In the last row the raw vertices used for the law include
$V+G$ as well as $V$.

Write $\mathsf h$ for entropy in bits per ordinary advance,
conditioning on entire trajectories. For every individual mask,
$$
       \mathsf h(T_s\mid O)\le
          v-n+\big(\lambda+O_r(b\epsilon+\log_2(b+2)/b)\big)n,
       \qquad
       \lambda=\log_2\frac{1+q+\sqrt{(1-q)^2+4}}2
                            -\delta\log_2 q.                  \tag{3}
$$
Indeed Fibonacci (7) bounds the complete edges $A_\infty$
on $E$. Giving the $v-n$ remaining vertices of that mask
recovers all of $T_s$ in descending order as in Fibonacci §6.
The path construction and this bound use only the single
trial and the omission law. We invoke the ratio law of
Fibonacci §3 only for affinely independent sublists.

## 3. Splitting on one bit

Let $w_s=(1,\mathbf1_{S_s})$ be the augmented vector of the
band indicators. For a set $B$ of trial indices write
$$
       L_B=\operatorname{span}_{\mathbb Q}\{w_s:s\in B\},
       \qquad r_B=\dim L_B,\qquad
       h_B=\mathsf h((T_s)_{s\in B}\mid O).
$$
Pass to a subsequence fixing the patterns of the mask columns
across the $r$ trials, ignoring repetitions. This fixes all
linear relations since there are at most $2^r$ distinct
column types. We can work with one representative of each
type, so all bases and multipliers below can be fixed before
taking the limit. At every vertex the complete units obey
every integer relation of the augmented vectors as a product
identity, by linearity in the deleted bands.

Suppose a subspace of $L_B$ of dimension $l$ has zero first
coordinate. A rational basis, after clearing denominators,
gives products of the $T_s$ at the $v$ vertices with conditional
entropy $lv$ given $O$. To see this choose a basis of $L_B$
from the masks. Every vector with zero first coordinate is a
combination of the differences of those basis vectors from
the first one. Clear denominators in these combinations too.
By the [nearby-offset law](paired-intact-nearby.md) as applied
in Fibonacci §3, the ratios for the basis masks relative to
the first are independent Haar over all distinct vertices,
independently of $O$. In the last row taking the common gap
difference preserves this property, by the least active term
in a Fourier test. Every nonzero Fourier test on the $lv$
products uses a nonzero coefficient array on the ratios by
linear independence. This proves the time-zero product law.
Stationarity and squaring give the trajectory law by starting
at the earliest time in any finite test. In particular
$$
                           h_B\ge (r_B-1)v                    \tag{4}
$$
for nonempty $B$, using the kernel of the first coordinate.

We claim
$$
             r_B v-h_B\ge\sum_{s\in B}(v-h_{\{s\}}).          \tag{5}
$$
For one mask this is equality. Otherwise choose a band bit
taking both values on $B$ and split $B=B_0\sqcup B_1$
according to that bit. The intersection $L_{B_0}\cap L_{B_1}$
has zero first coordinate. Indeed the chosen bit coordinate
vanishes throughout $L_{B_0}$ and equals the first coordinate
throughout $L_{B_1}$.

Choose products from a basis of the intersection, clearing
denominators on both sides by the same multiples. They form
one array $P$ obtainable from **either** side. By the preceding
calculation,
$$
               \mathsf h(P\mid O)=(r_{B_0}+r_{B_1}-r_B)v .
$$
With $T_{B_j}=(T_s)_{s\in B_j}$ the chain rule gives
$$
 \begin{aligned}
 h_B&=\mathsf h(P\mid O)+\mathsf h(T_{B_0},T_{B_1}\mid P,O)\\
    &\le\mathsf h(P\mid O)+\sum_{j=0}^1\mathsf h(T_{B_j}\mid P,O)\\
    &= h_{B_0}+h_{B_1}-\mathsf h(P\mid O).
 \end{aligned}
$$
Rearrange and apply induction to the two children to prove
(5). Each split can use its own bit. No independence between
the products at different splits is needed.

## 4. The counts

Apply (4) and (5) to the full list. Then
$\sum_s(v-h_{\{s\}})\le v$. Substituting (3) and (2) yields
$$
       r(1-\lambda)\le 1+\gamma/.0779
                   +O_r(b\epsilon+\log_2(b+2)/b).
$$
The [numerical checks in Fibonacci §6](paired-intact-fibonacci.md#6-recovering-the-vertex-ratios)
give the following strict bounds.

| Gaps | $q$ | Upper bound on $\lambda$ | Strict comparison |
|---|---:|---:|---|
| All | $.02$ | $.7190$ | $7(.281)>1+.075/.0779$ |
| Short | $.0024$ | $.6984$ | $4(.3016)>1+.016/.0779$ |
| One prescribed | $.057$ | $.7499$ | $4(.2501)>1$ |

Choose $b$ large, then $\epsilon$ small, preserving the strict
margins in all rows. With the resulting finite bounds on the
grid sizes take $c$ sufficiently small for the joint laws.
The contradiction rules out the posited sequences, giving
common positive $a,d$ by taking minima over the three rows.
