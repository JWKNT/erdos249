# One unweighted selection of starts for all the row progressions

A deterministic union of ordinary blocks of consecutive starts gives
a signed gain at least **1.5354 times the mean discrepancy** on the
full row interval, up to an exponentially small boundary error.
Its density is $.352$. The same selection works with coefficient
**1.454** on every row progression of [Weighted](paired-intact-weighted.md).
Both references use exactly the same starts. One can also choose
density $.36$ with coefficient **1.453** throughout.

Every selected trial keeps the original odd pairing, signs,
cutoffs, frequency one and uniform row weights. Only the set
of starts changes. The benchmark discrepancy is averaged over
nearly the entire scan, including unselected starts. The gains
can still vanish under rationality.

## 1. Statement

Use any legal strict gap $G$ and step $h$ of
[Disjoint §1](paired-disjoint.md#1-the-statistic) in the physical
coordinates of [Weighted](paired-intact-weighted.md). Thus the
scan $I$ consists of the consecutive $t=3n-3+j_0$ for
$4\mid n$, $.852X\le n\le.878X$, $0\le j_0\le11$. Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad h=2p\Pi,\quad m^3\le p\le2m^3,\\
 N=\lfloor X^{.8}\rfloor,\quad T=Nh,\quad Z=m e^{\sqrt B/4},
 \qquad L=\lfloor\log_2(X/Z)\rfloor .
 \end{gathered}
$$
Here $p,q$ are primes. With $\Delta_a f(t)=f(t+a)-f(t)$ let
$$
 \begin{aligned}
 V(x)&=\sum_{1<d<x,\ d\mid x,\ (x/d,\Pi)=1}\varphi(d),&
 D_j(t)&=\sum_{k=1}^j2^{-k}\Delta_h\Delta_G V(t+k),\\
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),&
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i .
 \end{aligned}
$$
For an arithmetic progression $R$ in $[N,2N)$ with positive
integral stride $q_R$ and size $K_R$ require
$$
 K_R\ge\exp(2B^2),\qquad
 Z\sum_{\substack{p'\mid q_R,\ p'>P\\p'\ {\rm prime}}}1/p'
       \le B^{-1/2}.
$$
This includes the full interval. With uniform row means let
$$
 g_{i,R}(t)=\mathbb E_{r\in R}[\cos(2\pi U_i)-\cos(2\pi A_i)],
 \qquad H_{i,R}(t)=\mathbb E_{r\in R}\|Y_i\|,
$$
using distance to the nearest integer.

Write $n_I=|I|$ and trim $D_0=\lceil X^{.99}\rceil$ sites at
either end to get $I'$. Choose any one line of the table.

| Density $\alpha$ | Full row coefficient | Other progression coefficient |
| --- | ---: | ---: |
| Any fixed $0<\alpha<1/2.76$ | 1.424 | 1.424 |
| .36 | 1.453 | 1.453 |
| .357 | 1.480 | 1.480 |
| .355 | 1.508 | 1.468 |
| .352 | 1.5354 | 1.454 |

**Theorem.** For some $c_\alpha>0$, at every sufficiently large
integer scale and each trial take any integer
$1\le\ell\le c_\alpha\sqrt B$. Partition $I$ from the left into
blocks of $\ell$ consecutive starts, ignoring a final incomplete
block. One can select exactly $K=\lfloor\alpha n_I/\ell\rfloor$
whole blocks whose union $A$ satisfies, with the indicated $b_R$,
$$
 \boxed{\displaystyle
  \mathbb E_{t\in A}g_{i,R}(t)\ge
    b_R\,\mathbb E_{t\in I'} H_{i,R}(t)-\exp(-X^{.019})
       \qquad(i=0,1,\ \text{all }R).}                           \tag{1}
$$
The error may be deleted on unbounded scales simultaneously for
all the trials. In particular the actual mean cosine on $A$
is at most $\rho-b_R\mathbb E_{I'}H_{i,R}+o(1)$ with
$\rho=\exp(-1/(8\ln2))$ by [Poisson](paired-poisson.md)
and Weighted §2.

One can impose local counts. Group blocks from the left into
cells of $S=2h\ell M$ sites, $M=\lceil e^{3B^2}\rceil$. In each
cell split blocks by index modulo $2h$ into $2h$ groups of $M$
blocks each. In all cells meeting $I'$ the selected counts
per group are $(\alpha+o(1))M$ and differ by at most one.
These cells are complete since $S=X^{.1/\ln2+o(1)}$.

## 2. Input from weighted estimates

The rounding proof in §§3–5 works for any bounded positive
coefficients $b_R$ with the following common weight input.
For arbitrarily small fixed $\tau>0$ assume $0\le\omega\le W$
with $\alpha W<1$, mean $1+O(\tau)$ over all sites of each
group, and variation at most $\tau$ within each block.
Assume also that for some fixed $\sigma>0$ and sufficiently
large fixed $C$, for each plateau interval $J_0\subset I$ at
distance $D$ from the exterior of $I$, the taper
$\lambda(t)=\exp(-\operatorname{dist}(t,J_0)/(CT))$ satisfies
$$
   \sum_I\lambda\omega g_{i,R}
        \ge(b_R+\sigma)\sum_I\lambda H_{i,R}
                        -O(T e^{-D/(CT)}) .                     \tag{2}
$$
The same weight works for all $i,R$. We can take
$\sigma=.000005$ in the table.

For fixed block length the first line follows from
[Weighted §8](paired-intact-weighted.md#8-a-larger-coefficient-from-the-signed-transfer),
which proves the weighted estimate with $1.4242$ before endpoint
absorption. Its weight varies by $O(1/J)$ per site for arbitrarily
large fixed test length $J$. For the group means average each
ordinary block offset separately along step $2h\ell$, using
Weighted (2) with the smooth stride $\ell$ and length $M$.
Section 6 below treats growing block lengths.

### The four other lines

Use [Routes §§2–3](paired-intact-routes.md#2-three-weights-at-a-vertex),
with the following choices in its notation. Keep
$\beta_C=(1-\pi_R\beta_R)/\pi_C$ and use $z=0$ in Routes §5.

| Density | $c$ | $\beta_R$ | $x$ | $y$ |
| --- | ---: | ---: | ---: | ---: |
| .36 | 1.707 | .83736 | .020 | .001 |
| .357 | 1.732 | .83067 | .02385 | .00522 |
| .355 | 1.75801863 | .82369647 | .02457 | .00546 |
| .352 | 1.782514231846 | .82369 | .0247 | .00565 |

Routes (3) and its group mean assertion follow on each
progression by Weighted §2. The underlying translates for the
two endpoints are distinct, and reversing the progression is
allowed. In Routes §3 the conditional row indices at fixed
sum are a consecutive piece of $R$, with the same short-piece
cost $O(\epsilon+1/K_R)$ relative to the discrepancy.
The parallelograms in Routes (6) also use only these progression
averages. Thus Routes (4) and (6) hold throughout. With $z=0$
the lattice reversal of Routes §4 is unnecessary.

For the numerical check write $u=\rho^{3/2},\,v=\rho-u,\,d=1-\rho$,
$a=1-(1-u)c,\,b=1+uc,\,k=1.066$. We have
$\alpha(b+.396/\rho)<1$ and $0<\beta_C,\beta_R<1.24$.
In each line the six entries of
$$
 3.394\big(au^2,auv,bvu,bv^2,(b-k\beta_C)du,(b-k\beta_R)dv\big)
$$
exceed the **other progression coefficient plus $.0004$**
times their respective entries in
$$
 (u^2+2(ud-x),\ uv+x-y,\ vu+x+vd+d^2+y,\
             v^2+vd+2y,\ du+d,\ dv+d^2).
$$
Direct interval substitution suffices, taking
$.83498887<\rho<.83498888$, $.76299383<u<.76299386$
from the [Routes check](experiments/paired_intact_routes.py).
This is the allocation of Routes §5 with $0<x<ud$ and
$0<y<uv+x$. It proves (2) for those coefficients with room.
For the $.355$ full-row entry use Routes §5 itself including
its reversal. It proves $1.5082$ with the same weight. For
$.352$ on the full rows use [Bins §3](paired-intact-bins.md#3-rational-allocations).
Its bound before errors is $1.53541$. The transfer there
changes the endpoint factors used internally, retaining the
same weight on starts because $c$ is unchanged.

## 3. One plateau for all displacements

Let $P_0$ be the smallest union of consecutive full cells
covering $I'$. Expand $P_0$ by $jT'$ sites at each end,
where $T'=S\lceil T/S\rceil\sim T$, obtaining $P_j$ through
the largest index $j_*$ fitting in $I$. Thus $j_*\sim D_0/T$.
Take $E=n_I\exp(-X^{.02})$ and a small fixed $\gamma>0$ depending on $C,W,\sigma$.
Write $f=D_\infty$. For $1\le d\le4T$ integral and $i=0,1$ put
$$
    F_{i,j}(d)=\sum_{t\in P_j}\|f(t+ih+d)-f(t+ih)\|.
$$
There is some $0\le j\le j_*/4$ such that simultaneously
$$
  F_{i,j+u}(d)+E\le e^{\gamma u}(F_{i,j}(d)+E)
       \qquad (0\le u\le j_*-j,\ i=0,1,\ 1\le d\le4T).         \tag{3}
$$

Call an index $v$ bad if (3) fails there for $u=1$, and choose
one witnessing pair $i_v,d_v$. Restrict to $6\le v\le j_*-6$.
Group the bad indices by $i=i_v$, by residue modulo 12 and by
a dyadic interval
$$
           s\le F_{i,v}(d_v)+E<2s,\qquad s=2^k E,\quad k\ge0 .
$$
In a fixed group write
$$
   A_v=P_{v+1}\setminus P_v,\quad
   B_v=P_{v+6}\setminus P_{v-6},\quad
   b_v(d)=\sum_{t\in B_v}\|f(t+ih+d)-f(t+ih)\| .
$$
The sum with $A_v$ and $d_v$ exceeds $\gamma s$.
The $B_v$ are disjoint and every $B_v$ with $v<w$ in the
group lies in $P_w$. Thus $\sum_{v<w}b_v(d_w)<2s$ for each
$w$ in the group.

Select every index in this group independently with probability
$p_0=\gamma/8$. Discard any selected $v$ for which
$\sum_{w>v,\ w\ {\rm selected}}b_v(d_w)\ge\gamma s$.
If the group has size $a$, the expected number discarded is
at most $2p_0^2a/\gamma$ by the previous sum. Hence one may
retain at least $p_0a/2$ indices satisfying the strict opposite
inequality among themselves.

The retained displacements have distinct subset sums.
Otherwise take the least index $v$ involved in a signed
relation and write $d_v$ as a signed sum of later distinct
indexed displacements. Order these summands so all partial
sums are in $[-4T,4T]$. While both signs remain, add a
summand of sign opposite to the current partial sum, either
sign at zero. The last run is monotone to the final $d_v$.
Apply the triangle inequality along this path starting at
$t+ih$, for all $t\in A_v$. Every edge of length $d_w$,
oriented positively, uses a translate of $A_v$ by at most
$4T$ in absolute value, hence contained in $B_v$.
The sum for $A_v,d_v$ is consequently at most
$\sum_{w>v,\ w\ {\rm retained}} b_v(d_w)<\gamma s$,
a contradiction. As all subset sums are integers between
zero and $4Ta$, the retained size and therefore $a$ are
$O_\gamma(\ln X)$.

The number of dyadic intervals is $O(X^{.02})$, so there
are $O_\gamma(X^{.02}\ln X)$ bad indices. Among indices
through $j_*/4$ there is a run of
$\lceil 2 X^{.02}/\gamma\rceil$ consecutive good indices since
$j_* \asymp D_0/T=X^{.04573\ldots+o(1)}$. At its first
index $j$ iterate the single-step inequalities. For larger
$u$, $e^{\gamma u}E\ge n_I+E$ and (3) is automatic.

Fix $P_*=P_j$ from (3) and write
$L_{i,R}=\sum_{t\in P_*}H_{i,R}(t)$.
Averaging (3) on $d=(2r-i)h$ gives
$$
 \sum_{P_{j+u}} H_{i,R}+E\le e^{\gamma u}(L_{i,R}+E).
$$
Take $J_0=P_*$ in (2). The layers outside it cost
$$
 \sum_{I\setminus P_*}\lambda H_{i,R}
 \le (L_{i,R}+E)\sum_{u\ge1}e^{-(u-1)/C}(e^{\gamma u}-1)
                      +O(n_I e^{-D_0/(3CT)}).
$$
The last term covers sites outside $P_{j_*}$ and is $o(E)$.
The series is $O_C(\gamma)$ for $\gamma<1/(2C)$.
Since $|g_{i,R}|\le2\pi H_{i,R}$, taking $\gamma$ sufficiently
small leaves
$$
    \sum_{P_*}\omega g_{i,R}\ge (b_R+3\sigma/4)L_{i,R}-O(E).
                                                                    \tag{4}
$$

## 4. Exceptional starts for all row tests

At every $t\in P_*$ we claim
$$
  g_{i,R}(t)\ge-o(1)H_{i,R}(t)-O((L_{i,R}+E)/K_R).               \tag{5}
$$
Write $z(s)=e(f(s))$, $e(x)=\exp(2\pi\mathrm i x)$. Choose
$t_\pm=t\pm2hq_R a_\pm$ with $K_R/8\le a_\pm\le K_R/4$
and $H_{i,R}(t_\pm)\ll (L_{i,R}+E)/K_R$. This follows by
averaging since all candidates lie in $P_{j+1}$.
The lists of receivers $z(t_\pm+2rh)$ share at least half
their entries and together cover all receivers at $t$.
Averaging the triangle inequality on the overlap bounds the
distance between $z(t_\pm+ih)$ by $O((L_{i,R}+E)/K_R)$.
Thus $\mathbb E_{r\in R}|z(t+2rh)-z(t_++ih)|$ has the same
bound. For $v=\overline{z(t+ih)}z(t_++ih)$ we have
$|1-v|\le 2\pi H_{i,R}(t)+O((L_{i,R}+E)/K_R)$ and
$$
   g_{i,R}(t)=\Re[(\rho+o(1))(1-v)]+O((L_{i,R}+E)/K_R).
$$
Here we used the uniform complex omitted mean
$\mathbb E_{r\in R}e(U_i)=\rho+o(1)$ from Weighted §2 and
[Disjoint (5)](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Since $\rho(1-\Re v)\ge0$, this gives (5).

For each $i$ choose $R_0$ minimizing $L_{i,R}$. For $t\in P_*$
write $d_r=(2r-i)h$ and take the path of displacements
$d_a,d_r,-d_a$ from $t+ih$, with $a\in R_0$, $r\in R$.
Averaging the triangle inequality gives
$$
 \begin{aligned}
 H_{i,R}(t)
 &\le H_{i,R_0}(t)+\mathbb E_a H_{i,R}(t+d_a)
                     +\mathbb E_r H_{i,R_0}(t+d_r)\\
 &\le H_{i,R_0}(t)+O((L_{i,R}+E)e^{-2B^2}).
 \end{aligned}
$$
Indeed the sites in each shifted average are distinct in
$P_{j+4}$. Apply (3) and the minimizing property.
Protect every block containing a site in $P_*$ with
$H_{i,R_0}(t)>m^{-3}(L_{i,R_0}+E)$ for either $i$.
At most $2m^3$ blocks are protected. Every other block $U$
in $P_*$ satisfies simultaneously
$$
 |G_{i,R}(U)|\ll \ell m^{-3}(L_{i,R}+E),\qquad
       G_{i,R}(U)=\sum_{t\in U} g_{i,R}(t).                     \tag{6}
$$

## 5. Deterministic rounding

Assign quotas $k_F$ to the groups $F$ in $P_*$ summing to $K$,
differing by at most one, larger quotas first. Use only these
groups. Then $k_F/M=\ell K/|P_*|+O(1/M)=\alpha+o(1)$.
Start with fractions
$$
  x_U=k_F\frac{\sum_{t\in U}\omega(t)}
                     {\sum_{U'\in F}\sum_{t\in U'}\omega(t)}
                      \qquad(U\in F).
$$
They lie in $[0,1]$ for small enough $\tau$ by the group means
and $\alpha W<1$. At $t\in U$,
$$
 \frac{x_U}{\ell K}=\frac{\omega(t)+O_\alpha(\tau+1/M)}{|P_*|}.
$$
As $\sum_{P_*}|g_{i,R}|\le2\pi L_{i,R}$, (4) implies
$$
   \frac1{\ell K}\sum_U x_U G_{i,R}(U)
        \ge (b_R+\sigma/2)L_{i,R}/|P_*|-O(E/n_I)
$$
for sufficiently small $\tau$. Set all protected fractions to
one. By (5) the unnormalized loss is at most
$o(1)L_{i,R}+O(\ell m^3 e^{-2B^2}(L_{i,R}+E))$, summing
over distinct sites. Restore each quota by reducing the remaining
fractions proportionally. Each relative decrease is
$O_\alpha(m^3/M)=o(1)$, costing $o(1)L_{i,R}$.

Denote these adjusted fractions by $y_U$. For each $i,R$
take the positive and negative parts of
$G_{i,R}(U)/(L_{i,R}+E)$ as two nonnegative coefficient vectors
$a_U$, zeroing the protected coordinates. Each vector has sum
at most $2\pi$ and maximum at most $b_0=C_1\ell m^{-3}$ by (6).
Fix small $\epsilon'>0$, set $\theta=\epsilon'/(20b_0)$
and use both scores for each vector
$$
          \prod_U\frac{1\pm\theta a_U x_U}{1\pm\theta a_U y_U}.
$$
Start at $x=y$. In any group still containing fractional entries
there are at least two by integrality. Move two by opposite
amounts to the endpoint with smaller total score, breaking ties
lexicographically. The total never increases by concavity on
each such segment. Each move fixes at least one coordinate.

At the end $|\sum_U a_U(x_U-y_U)|\le\epsilon'$ for every vector.
Otherwise one score has logarithm at least
$\theta\epsilon'-2\pi\theta^2 b_0\gg_{\epsilon'}1/b_0$
by $\ln(1+z)\ge z-z^2$ for $|z|\le1/2$. This exceeds the
logarithm of the initial total $O(N^3)$ since $m^3/\ell\gg m^2$.
Thus rounding costs at most $2\epsilon'(L_{i,R}+E)$ per
unnormalized gain. Taking $\epsilon'$ small depending on
$\alpha,\sigma$ and using $|I'|/|P_*|\to1$ proves (1) with
$b_R+\sigma/4$ and error $O(E/n_I)$.

For a rule using finite data alone one may maximize the minimum
over $i,R$ of $\mathbb E_A g_{i,R}-(b_R+\sigma/8)\mathbb E_{I'}H_{i,R}$
among selections obeying the quotas on some $P_j$, $j\le j_*/4$,
using lexicographic tie breaking. Given the integer trial and
progression list, truncate $D_\infty$ at depth $X$ for this
rule and use rational cosine approximations within $2^{-X/2}$.
Since $V(u)\le u$, errors are $O(X2^{-X}+2^{-X/2})=o(E/n_I)$.

Under rationality all discrepancies vanish for large $X$.
Otherwise [Weighted §6](paired-intact-weighted.md#6-absorbing-the-endpoints-on-an-unbounded-sequence-of-scales)
gives unbounded scales with $\sum_{I'}H_{i,R}\ge .3$ for
every trial and progression, since the central interval there
lies in $I'$. The spare coefficient absorbs the boundary error.
Neither case is decided by this argument.

## 6. Growing blocks

Take the nested tests $Q,S_0$ of Weighted §8 and Routes §2
with $J=\lfloor\kappa\sqrt B\rfloor$ for small fixed $\kappa>0$.
Use any progression of step $2hq_R$ in those proofs, of size
$R_1$ at least a fixed positive multiple of $\exp(2B^2)$.
Write $p_*$ for the distinguished prime in $h$.
In bounding $V$ ignore primes above $P$ dividing $q_R$.
Their contribution to the bound for $D_\infty-D_L$ at
**each** shifted site, and to each scaled entering input,
is $O(B^{-1/2})$ by the stride condition and the geometric
weights. In the following estimates and events all prime
hits omit these primes.

First, $\mathbb E S_0=1-O(\kappa)-o(1)$. Indeed in the exact
advance of the turn $D_\infty-D_L$ the defect from doubling
is the entering signed sum of four values of $2^{-L}V$.
At the $2J+1$ relevant advances the probability of a prime factor
in $(P,m e^{\sqrt B}]$ in these arguments is $O(J/\sqrt B)+o(1)$
by the prime reciprocal sum and progression rounding. For the
remaining primes the sum over these advances of expected scaled
bounds is $o(1)$ by [Poisson (4)](paired-poisson.md) and
[Disjoint (4)](paired-disjoint.md).
Use $D_m-D_\infty=O(1/B)$ at the two neighboring sites
of each test. Thus the failure probability is $O(\kappa)+o(1)$
for fixed $\eta$.

Next, $\mathbb E Q\ge\rho-O(\kappa)-o(1)$. Start the four lists
at $s-J$, and use the increased height $Y=2^{2J}X2^{-L}$.
For positive depths $u$ beyond $L$, require that none of the
four arguments has a prime divisor in $(P,Y2^{-u}]$. The number
of relevant depths is $O(\sqrt B)$ for $\kappa\le.1$.
This event has probability at least
$$
   \exp\left(-\frac2{\ln2}
           \left(\frac14+\frac{2J\ln2}{\sqrt B}\right)^2\right)
          -o(1)\ \ge\ \rho-O(\kappa)-o(1).                     \tag{7}
$$
Indeed at a tested prime $p$ the forbidden residues in the index
number at most $d_p=4\#\{u\ge1:p\le Y2^{-u}\}$. The independent
no-hit product is at least $\prod_{p>P}(1-d_p/p)$, with
$\sum d_p^2/p^2=o(1)$ on this range. The first moment in its
logarithm is [Poisson (9)](paired-poisson.md) with harmonic
$2^{2J}$. Transfer of the product uses the same stopped expansion
as [Poisson (7)](paired-poisson.md), choosing only distinct
residues at each prime and degree $\lceil B\rceil$.
The rounding cost $\exp(B^2+O(B^{3/2}))/R_1$ is $o(1)$ and
the distinguished prime exceeds $Y$.

On this no-hit event, simultaneously for all $|d|\le J$ the
absolute turn $|(D_\infty-D_L)(s+d)|$ is bounded, up to
$O(B^{-1/2}+Y2^{-3m})$, by a constant times
$$
 \sum_{u\le3m} Y2^{-u}
        \sum_{a}\ \sum_{\substack{p\mid a\\p>\max(P,Y2^{-u})}}\frac1p .
$$
Here $a$ runs over the four arguments at $s-J+L+u$ and its
translates by $h,G,h+G$. Indeed each translate of the starting
point drops a prefix of length at most $2J$ and multiplies the
remaining weights by at most $2^{2J}$. By Poisson (4) the
unconditional mean of the display is
$$
 \ll \sum_{u\le3m}\frac{Y2^{-u}}{B\max(P,Y2^{-u})}
            +Y(B/R_1+1/p_*)=O(B^{-1/2}),
$$
where $p_*$ denotes the distinguished prime. This gives the
claimed lower bound for $\mathbb E Q$ by Markov's inequality,
(7) and the $O(1/B)$ uniform reference estimate.

Finally compare $Q$ to the same average with any sufficiently large
fixed test length $J_0$. Since the tests are nested, $Q\le Q_{J_0}$
for large $X$. Weighted (2) gives
$\mathbb E |Q-Q_{J_0}|\ll\eta+\kappa+o(1)$, also at each required
translated progression. Thus Weighted (2) and Routes (3) hold
with error $O(\eta+\kappa)+o(1)$ by boundedness and the estimate
for $1-S_0$. The pointwise implications at positive $Q,S_0$
and the variation bounds $O(1/J)$ hold unchanged. These are
all the inputs used in the weighted proofs, including the fixed
meshes in Routes §4 and Bins §2 where $\kappa$ is chosen
after the mesh.
This proves (2) and the group means for small enough $\kappa$.
Take $c_\alpha$ sufficiently small afterwards for the required
within-block variation.
