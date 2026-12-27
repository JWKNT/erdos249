# Signed gains at the best arithmetic rate over the strict gaps

At a fixed start, the [arithmetic coefficient](paired-intact-joint-rate.md#1-the-trial-and-the-bounds)
can vary with the gap. We obtain the order of its **maximum over all
legal strict gaps**, at the very start where both signed comparisons
hold. This applies to almost every pair in a large family of genuine
strict pairs. It uses one start, one gap and the original equal
weights on all rows.

The complete turns for different gaps are differences of a common
function. If many pairs fail, the gaps contain many additive
quadruples on one arithmetic progression. Three of their turns
can be used to control the fourth. The three auxiliary gaps can
change with the start. The gap being proved successful stays fixed.

## 1. Trial and result

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) at
integer scale $X$. Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad b=\ln B,\quad
 c_2=\ln2,\quad P=m/10,\quad \Pi=\prod_{q\le P}q,\quad h_0=2\Pi,\\
 M=m^3,\quad N=\lfloor X^{.8}\rfloor,\quad D=NM,\quad T=Dh_0,\quad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Products and sums indexed by $q$ use primes. The consecutive scan
consists of the starts $t=3n-3+j_0$ with $4\mid n$,
$.852X\le n\le.878X$ and $0\le j_0\le11$.

A legal strict gap has $G=3g$, $4\mid g$, $m^{1.08}\le G\le .075X$
and $\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)\mid g$.
A legal step is $h=ph_0$ with $p$ prime in $[M,2M]$ and
$p\nmid G+j$ for $|j|\le3m$. Write $e(v)=\exp(2\pi\mathrm i v)$,
$\|v\|$ for distance to the integers and
$\Delta_d f(t)=f(t+d)-f(t)$. Use
$$
 \begin{aligned}
  F_y(n)&=\prod_{q\le y,\ q\mid n}(1-1/q),&
  V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),\\
  Z_k^G(t)&=\sum_{j=1}^k2^{-j}\Delta_G V(t+j),&
  D_k^G(t)&=\Delta_h Z_k^G(t),\qquad k=L,m,\infty .
 \end{aligned}
$$
For a fixed $G,p,t$ suppress the superscript and average uniformly
over $N\le r<2N$. For each reference $i=0,1$ put
$$
 \begin{aligned}
 A_{r,i}&=D_L(t+2rh)-D_m(t+ih),\\
 Y_{r,i}&=D_\infty(t+2rh)-D_\infty(t+ih),&
 U_{r,i}&=A_{r,i}-Y_{r,i},\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}\|,&
 J_i(t)&=\mathbb E_r\|Y_{r,i}\|^2,\\
 g_{i,p}(t)&=\mathbb E_r
          \big(\cos(2\pi U_{r,i})-\cos(2\pi A_{r,i})\big).
 \end{aligned}
$$
In particular negative gains enter with their signs.

Use the pairs selected in
[Gap Correlation §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps),
one pair of centers with both smaller factors active or both inactive
from each of the controlled groups. Write $\mathscr C$ for this
family. Its size is at least $Xm^{-O(1)}$. A gap is counted once
per occurrence in $\mathscr C$. The exponent $0<\delta<.01$
is the fixed one in the
[center construction](two-unit-return.md#2-many-prime-and-almost-prime-blocks),
where an active smaller factor is at most $X^{1/2-\delta}$.
The strict return and the original odd pairing are retained.

Set
$$
 a=\frac B{mb},\qquad z=\frac{\sqrt B}{2},\qquad
 u=\left\lceil\sqrt{2b/c_2}\right\rceil,\qquad
 U_*(t)=\max_{1\le j\le u}2^{-j} F_z(t+m+j).
$$

**Theorem.** Fix $0<\eta<1$ and $A\ge1$. Let $C_0=200$ for $A>1$
and take $C_0\ge200$ sufficiently large in terms of the construction
for $A=1$. There is $c>0$ depending
only on these parameters and the fixed construction such that
for every sufficiently large scale and each interval $I$ in the
scan of length
$$
            |I|\ge X^{1-2\delta}\exp(C_0 B^A),               \tag{1}
$$
all but at most an $\exp(-B^A)$ proportion of $\mathscr C$ have
the following property. For all but at most an $\eta$ proportion
of their legal step primes there is $t\in I$ satisfying
$$
 \boxed{\displaystyle
          g_{i,p}(t)\ge c\big(H_0(t)+J_i(t)+a U_*(t) H_i(t)\big)
                           \qquad (i=0,1).}                   \tag{2}
$$
Thus (1) includes intervals of length $X^{1-\beta}$ for every
fixed $0<\beta<2\delta$. The exceptional pair set may depend
on $I$. For the longer range $|I|\ge X\exp(-B^A)$ one may use
a **single** exceptional set of the same relative size for all
these intervals. The step primes may depend on the pair and
interval, and the start may also depend on the prime.
The bounds allow all complete discrepancies to vanish. If
$\sum_{a\ge1}2^{-a}\varphi(a)$ is irrational, the
[complete phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
makes each $Y_{r,i}$ irrational, so both gains in (2) are positive.

In both versions the surviving pairs give at least
$X^{1/2+\delta-o(1)}$ distinct gaps by the
[multiplicity bound](paired-gap-correlation.md#number-of-distinct-gaps).
The exceptional proportion concerns pairs. It need not bound
the proportion among distinct gaps.

Section 3 proves that $aU_*(t)$ is comparable to the best
arithmetic coefficient over the legal strict gaps and gives
the uniform substitute
$$
                  a\exp(-\sqrt{2c_2\ln b}) .                  \tag{3}
$$
Section 7 gives a version with a short list of gaps fixed in
advance. The comparison at (2) does not combine readings at
different ordinary times. We do not obtain the larger uniform
coefficient $a$ there or a theorem at the rate (2) for each
individually prescribed gap.

## 2. The arithmetic progression containing many pairs

We give the details behind the use of the genuine pairs.
The [controlled construction](paired-gap-primes.md#1-lines-of-equal-weighted-sums)
and the [majorant](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
give a covering by integer progressions before imposing primality
on the remaining factors. Use the original integer gap, before
any cyclic reduction. In the notation of those proofs the
multipliers $c,d,c',d'$ and the positive gcd $g_0$ are $m^{O(1)}$.
The smaller factors $\ell,\ell'$ are both one or both primes
in $[X^{.09},X^{1/2-\delta}]$. At fixed multipliers and smaller
factors there is one parameter line, with gap
$$
       G_n=G_0+b_0 n,\qquad b_0=(cd\ell H'-c'd'\ell'H)/g_0,
          \qquad H=2d\ell+c\varphi(\ell)
$$
and $H'$ defined by the primed parameters. By the
[slope exclusions](paired-gap-primes.md#2-removing-large-sets-of-slope-divisors)
the step is a nonzero integer and only $O(B)$ primes in
$(B^4,P]$ divide it. We keep only lines with these properties.
The parameter with its multiplier and factor data determines both
centers. Hence the count of selected occurrences is covered
with multiplicity, with no duplication needed for a given
parameter on one line.

There are at most $X^{1-2\delta}m^{O(1)}$ lines. The sum of
their parameter lengths is $Xm^{O(1)}$. Indeed for fixed
multipliers and dyadic ranges $\ell\asymp R$, $\ell'\asymp R'$
there are $O(RR')$ lines, each of length
$O(Xm^{O(1)}/(RR'))$ by the interval bound in the controlled
construction. The inactive case uses $R=R'=1$.

Suppose that at least an $\exp(-3 B^A)$ proportion of
$\mathscr C$ have been marked. Cut each line by intersecting
the numerical gaps with consecutive intervals of length
$\lfloor |I|/1000\rfloor$ covering $[1,.075X]$.
Each intersection gives consecutive parameters since $b_0\ne0$.
The total number of pieces is at most
$$
           O(X/|I|) X^{1-2\delta}m^{O(1)}
                 \le X m^{O(1)}\exp(-C_0B^A).
$$
Discard pieces of fewer than $\exp(C_0B^A/2)$ parameters.
This costs $o(|\mathscr C|\exp(-3B^A))$ even if every
parameter discarded represented a marked pair. By the total
length bound there is a piece with $V_0$ parameters and a
subset $\mathcal S$ representing marked pairs such that
$$
 \begin{gathered}
 V_0\ge\exp(C_0 B^A/2),\qquad
 |\mathcal S|\ge V_0\exp(-C_0 B^A/50),\\
              |G_n-G_{n'}|\le |I|/1000
                  \quad(n,n'\in\mathcal S).
 \end{gathered}                                               \tag{4}
$$
For $A>1$ all polynomial losses in $m$ are $\exp(o(B^A))$.
For $A=1$ we choose $C_0$ to absorb those fixed losses here.

### The cost of many divisibilities on one piece

Write $f(q)=-\ln(1-1/q)$ and $Y=B^{2A+6}$. For any fixed
integer $w$ and $1\le|d'|\le3$, except on at most
$V_0\exp(-C_0 B^A/5)$ parameters on this piece we have
$$
       \sum_{Y<q\le P,\ q\mid w+d'G_n} f(q)
                        \ll B/Y+Y^{-1/4}.                    \tag{5}
$$
The estimate is uniform in $w$, even if chosen after the
piece. The $O(B)$ slope primes contribute $O(B/Y)$. Divide
the remaining primes into bands $[W,2W)$ with $W=2^jY$,
truncated to the required range. In each band take
$$
          r=\lceil W^{3/4}\rceil,\qquad
          s=\left\lfloor\frac{.4 C_0 B^A}{\ln(2W)}\right\rfloor .
$$
Here $s=o(r)$. Each prime prescribes just one parameter
class. The product of $s$ such primes is at most $V_0$,
so the proportion hitting them all is at most twice the
reciprocal of the product by the Chinese remainder theorem.
An input with at least $r$ hits supplies at least
$\binom rs$ such subsets. Its event has probability bounded by
$$
   \frac{2(C_1)^s}{s!\binom rs}
                 \le 2(2C_1/r)^s\le \exp(-C_0 B^A/4).
$$
Indeed $\sum_{W\le q<2W}1/q\le C_1$, and
$s\ln W\ge .37 C_0 B^A$ eventually because
$\ln W\le B$ and $C_0\ge200$. The union over $O(B)$ bands
fits the claimed exceptional proportion. Else their total
cost is $O(\sum_W W^{-1/4})=O(Y^{-1/4})$, proving (5).

For each fixed integer $w$ and either sign it follows that
$$
          F_P(w\pm G_n)\ge c_A F_z(w\pm G_n)                   \tag{6}
$$
on positive inputs outside this exceptional count. All
primes from $z$ to $Y$ cost only a bounded factor by Mertens,
since $\ln Y/\ln z=O_A(1)$. On selected parameters $F_z$ is
invariant under the gap shift since every legal $G$ is divisible
by all primes through $z$.

## 3. Size of the arithmetic coefficient

Let
$$
    \Phi_G(t)=\max_{v=0,1,\ 1\le j\le u}
                         2^{-j}F_P(t+vG+m+j).
$$
We use [Joint Rate §2](paired-intact-joint-rate.md#2-size-of-the-coefficient),
which gives $\Lambda_{\rm a}(t;G)\ll a\Phi_G(t)$ for every
legal gap and $\Lambda_{\rm a}(t;G)\asymp a\Phi_G(t)$ for
the controlled gaps. Here $\Lambda_{\rm a}$ is its finite
formula (2) based on signed sums in each prime residue class.
Thus
$$
       \max_{G\ {\rm legal\ strict}}\Lambda_{\rm a}(t;G)
                                  \asymp a U_*(t).             \tag{7}
$$
For the upper bound use $\Phi_G\le U_*$ by the common divisors
of the gaps. For the lower bound apply §2 with all pairs marked
and the full scan as interval. Take $j$ maximizing $U_*(t)$
and apply (6) with $w=t+m+j$. There is a selected parameter
outside the exceptional set, and its shifted column gives
the lower bound. This argument allows the successful gap to
depend on $t$. The work below proves (2) with the gap fixed
before the start is found.

Put $L_0=\ln b$. Then
$\sum_{q\le z} f(q)=L_0+O(1)$ by Mertens. Over $r$ consecutive
integers the prime $q$ occurs at most $1+r/q$ times. With
$r=\lceil\sqrt{2L_0/c_2}\rceil$ the geometric mean on the first
$r$ slots gives
$$
 U_*(t)\gg\exp(-c_2(r+1)/2-L_0/r)
                    \gg\exp(-\sqrt{2c_2 L_0}),
$$
using $\sum_q f(q)/q<\infty$. This proves (3). Section 7 checks
that its order is attained for the arithmetic coefficient.

## 4. What failure implies at a favorable position

We record the local implication needed in the proof. It applies
to any controlled gap. Allow in place of $U_*$ a nonnegative
function $U^\circ\le1$ of period dividing $h_0$. Suppose along
a sequence with proposed constants $c_X\to0$ more than an $\eta$
proportion of the legal primes have no start in $I$ satisfying
both inequalities (2) with $U^\circ$ in place of $U_*$. We
call this a failed gap. Throughout this step
$T\log^*_2 m=o(|I|)$, as follows from (1) and
$T=X^{.8+.1/\ln2+o(1)}$. We allow many failed gaps, choosing
the prime family separately for each. The estimates are
uniform by taking a worst sequence of failed gaps.

For any integer $1\le d\le2M$ use the complete factor
$$
        f_{G,d}(t)=e(\Delta_{dh_0}Z_\infty^G(t)).
$$
There is a model $F_{G,d}(t)$ and a quotient
$x_{G,d}=f_{G,d}/F_{G,d}$ with the following properties
throughout fixed strict interiors of $I$,
$$
 \begin{gathered}
  F_{G,d}(t+2h_0)=F_{G,d}(t),\qquad
  x_{G,d}(t+1)=x_{G,d}(t)^2,\\
  \mathbb E_{|j|\le D}|1-x_{G,d}(t+jh_0)|^2=o(1).
 \end{gathered}                                               \tag{8}
$$
Indeed the omitted cosine mean is uniformly $\rho+o(1)$,
$\rho=\exp(-1/(8\ln2))$, by the [omission law](paired-poisson.md)
and the reference tail bound. At each failed step and start a
finite cosine mean is therefore at least $\rho-o(1)$. This is
the hypothesis of the [periodic model](paired-intact-model.md).
With $Q=2^{h_0}$ the model has one integer $K_G$ and
$$
 Z_G^*(t)=e\left(\frac{2^t K_G}{(Q-1)(Q^2-1)}\right),\qquad
 F_{G,d}(t)=Z_G^*(t+dh_0)/Z_G^*(t).
$$
The last estimate in (8) is precisely
[(8) of the model](paired-intact-model.md#2-most-classes-modulo-each-step).
It holds for all $d$ in the range, including steps outside the
family that gave the model.

Fix any constant $c_0>0$. Call $y$ favorable at $G$ if
$$
          \Phi_G(y+s)\ge c_0 U^\circ(y+s)
                            \qquad(0\le s\le3m^2).             \tag{9}
$$
This is invariant under shifts by $h_0$. We claim that at
a failed gap, for $y$ in the middle half of $I$,
$$
            \max_{1\le d\le2M}|1-x_{G,d}(y)|=o(1)
                           \quad\text{if (9) holds}.           \tag{10}
$$

Here are the local estimates proving the claim.
Use the retained prime family $\mathcal P_G$ and the two tests
of [Local Gain §§1–4](paired-intact-local-gain.md#1-statement),
with a fixed auxiliary $\epsilon$, say $1/2$, and the
[controlled-gap choice in §6](paired-intact-local-gain.md#6-a-larger-coefficient-for-controlled-gaps).
It has $|\mathcal P_G|\gg_\eta M/\ln M$. At a root $v$ the
density estimated in that proof is
$$
   \mathcal D(v)=\frac1D\sum_{|j|\le\sigma D/2}
                  \mathbb E_{p\in\mathcal P_G}|1-x_{G,p}(v+jh_0)|,
      \qquad \sigma=\epsilon/100 .
$$
The first test only needs $aU^\circ\ll m^{-.98}$, by completing
the square at the witnessing reference. By (8) the supremum
$\Delta$ of $\mathcal D$ on a fixed interior is initially $o(1)$.
Each first-test iteration of Local Gain §4 removes $O_\eta(T)$
starts at the ends and gives
$$
       \Delta'\le C\big(m^{-1.96}+\exp(-c/\sqrt\Delta)\big).
$$
Thus $(\Delta')^{-1/4}\ge\min(m^{.47},\exp(\Delta^{-1/4}))$
with infinity allowed. In at most $\log^*_2m$ iterations we have
$\mathcal D\le m^{-1.88}$ on the middle three quarters of $I$,
starting, for example, with the middle seven eighths.

For the second test the signed reference tail of Local Gain §6
has size $\gg a\Phi_G$. At the source times covered by (9) this
absorbs the proposed linear term $O(c_X aU^\circ)$ with room
to spare. Thus the source inequality (2) of Local Gain holds with
$e_0=0$ there, and the reverse counts still have
$\kappa=m^{-.2+o(1)}$. We spell out the locality of its
[improvement step](paired-intact-local-gain.md#3-a-local-improvement-step)
since (9) concerns just a window of ordinary positions.
At a root $v$ with room for the shifts below, the step with parameter
$1\le A'\le3m$ uses only source times $v+jh_0+s$ for
$0\le s\le m^2$ and $|j|\le 40D$. Choose its receiving
interval centered at zero. Its bound (6) on removed rows uses
densities at roots of the form $v+kh_0+s+w$ with $|k|\le40D$,
$0\le w\le A'$. All other estimates in that step concern the
omissions, the model and the reverse counts. In particular
if the needed densities are at most $\Delta$ and
$(A')^2\Delta\le c_1\kappa$, it gives
$\mathcal D(v)\ll \kappa^{-1}2^{-A'}$ for the second test.

Apply this first at every $v=y+jh_0+s'$ with $|j|\le100D$
and $0\le s'\le m^2+3m$, using $A'=\lfloor m^{.6}\rfloor$.
These roots still have the required margins inside the middle
three quarters. Their source offsets $s'+s$ are covered by
(9), and $m^{1.2-1.88}=o(\kappa)$. Thus their densities are
$\ll\kappa^{-1}2^{-\lfloor m^{.6}\rfloor}$. Now use $A'=3m$
at $y$. All required densities were just bounded, so
$$
     D\mathcal D(y)\ll D\kappa^{-1}2^{-3m}=X^{-2.2+o(1)}.
$$
For either of two distinct primes $p,q\in\mathcal P_G$ this
bounds each individual summand with a further factor
$|\mathcal P_G|=m^{O(1)}$. Write
$V_j=e(Z_\infty^G(y+jh_0))/Z_G^*(y+jh_0)$.
The summands are $|V_{j+p}-V_j|$ and $|V_{j+q}-V_j|$.
A Bézout path from $0$ to $d$ has $O(M)$ steps of sizes
$\pm p,\pm q$ within $|j|=O(M^2)$. Indeed write $d=ip+kq$
by taking $0\le i<q$, then $|k|\le p+2M$.
This path fits inside the summation range. Telescoping proves
(10). No overlap of retained prime families is required.

### Consequence throughout an interval

For a failed gap it is impossible to have
$x_{G,d}(t)=1+o(1)$ for all $d$ throughout the middle third
of $I$. Here is the argument from
[Signed Mean §7](paired-intact-signed-mean.md#7-both-gains-at-one-start).
Fix one retained $p$. On this interval the centered argument
$v(t)$ in turns of $x_{G,p}(t)$ doubles as a real number by (8).
On its middle quarter use
$$
        \Xi(t)=e\left(\frac{2^tK_G}{Q+1}\right),\qquad
        e(Y_{r,i})=\overline{\Xi(t)}^{\,i} e(a_{r,i}),\qquad
        a_{r,i}=(2^{2rh}-2^{ih})v(t).
$$
This uses $F_{G,p}(t+h)=\Xi(t)F_{G,p}(t)$ and $2Nh=O(T)$.
The $a_{r,i}$ have one sign, taken as positive if zero, and
are exponentially small in $|I|$ since many more ordinary
doublings fit. The last row $R=2N-1$ dominates the sum of
absolute values, with earlier rows costing
$O(2^{-2h}|a_{R,i}|)$. On a positive fraction of any progression
of $N$ starts there of stride $2h$, the two omitted sines in the
last row have the desired sign and absolute value above $.1$,
by the omission law and the $O(1/B)$ reference tails.
Expansion at reference zero gives $g_{0,p}\gg H_0$ there.
For $\Xi\equiv1$ the same gives $g_{1,p}\gg H_0$ since
$|a_{R,1}|\asymp |a_{R,0}|$ unless all vanish.
Otherwise some class modulo $2h_0$ has argument of $\Xi$ of
norm at least $1/3$, since smaller norms would force exact
real doubling around a period. On a progression in this
class $g_{1,p}=\rho(1-\Re\Xi)+o(1)>1.25$. Such a progression
fits since $T=o(|I|)$. As $J_i\le H_i/2$, both cases contradict
failure with $c_X\to0$.

## 5. Three comparisons controlling a fourth

Suppose four failed gaps satisfy $G=G_1-G_2+G_3$ and put
$v=G_1-G_2$. The actual complete factors satisfy the identity
$$
       f_{G,d}(t)
          =f_{G_1,d}(t)\,
              \overline{f_{G_2,d}(t+v)}\,f_{G_3,d}(t+v).       \tag{11}
$$
Indeed $f_{G,d}(t)$ is the quotient at $t+G,t$ of the common
function
$$
      y\longmapsto e\left(\Delta_{dh_0}
                          \sum_{j\ge1}2^{-j}V(y+j)\right).
$$
The terms at $t+G_1=t+v+G_2$ and at $t+v$ cancel.
This is where sharing the underlying arithmetic table across
the gaps matters.

When $t,t+v$ are in the middle half of $I$, (11) holds for
the periodic factors up to $o(1)$ uniformly in these arguments
and the four gaps. To see this translate by $jh_0$ for even
$|j|\le D$. Each periodic factor is unchanged. For each of
the four actual factors the mean absolute error on replacing
it by the corresponding periodic factor is $o(1)$ by (8).
Average the exact identity (11) and apply the triangle inequality.

Consequently if $(t,G_1),(t+v,G_2),(t+v,G_3)$ are all favorable
in the sense of (9), then $x_{G,d}(t)=1+o(1)$ for every $d$
by (10). To contradict failure at a given gap $G$, it suffices
to find such a representation at **each** $t$ in the middle
third, using shifts that fit the middle half. Everything is
uniform under a choice of the three gaps depending on $t$.

## 6. Proof for the family of pairs

Take $U^\circ=U_*$. Suppose there is a sequence on which the
proportion of failed pairs exceeds $\exp(-3B^A)$ with proposed
constants $c_X\to0$. Mark these pairs and take the line piece
and subset $\mathcal S$ of (4). The number of representations
$$
                n=i-j+k,\qquad n,i,j,k\in\mathcal S
$$
is at least $|\mathcal S|^4/(2V_0)$ by Cauchy–Schwarz on
the sums $n+j=i+k$. Hence one **fixed** $n\in\mathcal S$
has at least
$$
             \frac{|\mathcal S|^3}{2V_0}
                    \ge \tfrac12 V_0^2 e^{-3 C_0 B^A/50}
$$
representations. Put $G=G_n$. The affine formula for the line
gives $G_n=G_i-G_j+G_k$ for each representation.

At an arbitrary $t$ in the middle third choose a representation
with both of the following bounds for $1\le l\le3m^2+u$,
$$
 \begin{aligned}
    F_P(t+G_i+m+l)&\ge c_A F_z(t+m+l),\\
    F_P(t+G_n-G_k+m+l)&\ge c_A F_z(t+m+l).
 \end{aligned}                                                 \tag{12}
$$
Indeed in the first inequality at most $O(m^2)V_0e^{-C_0 B^A/5}$
values of $i$ are lost by (6) and invariance of the small
primes on selected parameters. The same bound applies to $k$
for the second inequality with $G_n$ fixed. Each lost index
costs at most $V_0$ representations because $j$ is determined
by $i,k,n$. This leaves a representation at every $t$.

Now $v=G_n-G_k=G_i-G_j$ has $|v|\le |I|/1000$, so $t+v$
is in the middle half of $I$. In (12) the first line gives
(9) at $(t,G_i)$ by the shifted side. The second gives it
at both $(t+v,G_j)$ and $(t+v,G_k)$ by the unshifted side,
since $U_*(t+v+s)=U_*(t+s)$. Use $c_0=c_A$ in (9).
Section 5 now contradicts failure at $G_n$. This proves
the assertion for one interval with exceptional proportion
at most $\exp(-3B^A)$ and a fixed positive constant. Indeed,
if no constant worked, taking proposed constants decreasing
to zero would supply the contrary sequence.

For the simultaneous assertion, take a grid of consecutive
intervals of length $\lfloor X\exp(-B^A)/4\rfloor$ in the
scan, ignoring any final partial interval. Every interval of
length at least $X\exp(-B^A)$ contains one of them. The grid
lengths satisfy (1) for large $X$. There are only
$O(\exp(B^A))$ grid intervals, so a union bound proves the
claimed exceptional proportion.

## 7. A short list fixed before testing the starts

Here take an interval $I$ of at least a fixed positive
fraction of $X$ inside the scan, including the full scan. The
selected gaps are $O(X/(\ln X)^{1/24})$ by the
[grouping of the centers](paired-one.md#3-paying-for-the-larger-gap-divisor).
Thus all shifts by a selected gap carry the middle third into
the middle half for sufficiently large scales.

Put
$$
       K=\lceil b\rceil,\qquad H_n^*=L_0+(b-L_0)/n,\qquad
       U_n(t)=\max\left\{\exp(-\sqrt{2c_2H_n^*}),
                                    U_*(t)e^{-b/n}\right\}.
$$
One can choose $K$ distinct gaps from $\mathscr C$ so that for
**every** $1\le k\le K$, at most $k-1$ of them fail the
conclusion (2) with $U_{k+1}$ in place of $U_*$. The constant
may depend on $\eta$ and the interval fraction and is uniform in
$k$. In particular every $k$-subset supplies at least one gap at
this rate. Taking $k=\lfloor K/2\rfloor$ gives the full coefficient
$aU_*(t)$ up to constants on at least half of the list. To get
the uniform coefficient (3) up to constants, a list of size
$\lceil b/\sqrt{\ln b}\rceil$ already suffices, since then
$\sqrt{H_{k+1}^*}=\sqrt{L_0}+O(1)$.

### Choosing the list

Use (4) with all pairs marked, the full scan and $A=2$.
Choose $G_1,\ldots,G_K$ greedily from the piece so that for
every nonzero vector of integer coefficients with
$\sum |c_i|\le3$, and $|v|\le4m^2$, we have
$$
        \sum_{\substack{B^{10}<q\le P\\q\mid v+\sum_i c_iG_i}}
                                f(q)\ll B^{-5/2}.             \tag{13}
$$
For each relation involving the new index, (5) applies with
its nonzero coefficient. There are only polynomially many
exclusions, so by (4) enough selected parameters remain.
Repeated gaps can be excluded at each choice since the step
of the line is nonzero.

### The simultaneous comparison

Suppose that $k$ gaps fail with the proposed rate and
$c_X\to0$, allowing $k$ to vary. Fix one of these gaps $G$.
Sections 4 and 5 apply with $U^\circ=U_{k+1}$. At any $t$
in the middle third and for every other failed gap $G'$ we have
$$
       f_{G,d}(t)=f_{G',d}(t)\,
              \overline{f_{G',d}(t+G)}\, f_{G,d}(t+G').       \tag{14}
$$
This identity follows directly from the common quotient in
§5. The same averaging proof shows that the periodic factors
satisfy it up to $o(1)$. Thus if the three positions on the
right are favorable, $x_{G,d}(t)=1+o(1)$ uniformly in $d$.
This also follows directly from (10) if $(t,G)$ is favorable.

Suppose both routes fail at $t$. The unfavorable position
$(t,G)$ gives two columns at offsets $0,G$ with a common
$0\le s\le3m^2$ where both have small slot maxima. For
every other failed gap $G'$ at least one of
$(t,G'),(t+G,G'),(t+G',G)$ must be unfavorable. Use the
shifted side at the first two positions and the unshifted
side at the third. We obtain $n=k+1$ columns at offsets
$A_i$ consisting of $0,G$ and one of $G',G+G'$ per other
failed gap, with possibly different $0\le s_i\le3m^2$, satisfying
$$
   \max_{1\le j\le u}2^{-j} F_P(t+A_i+s_i+m+j)
                  < c_0 U_n(t+s_i)\qquad(1\le i\le n).        \tag{15}
$$
Here $U_n$ is invariant under translations by any selected
gap. The offsets are formally distinct and each difference
has coefficient norm at most three.

Put $r=\lceil\sqrt{2H_n^*/c_2}\rceil\le u$. In each column
consider the first $r$ slots and one further slot attaining
$U_*(t+s_i)$, ignoring duplicates. On these inputs the total
negative log cost from primes in $(B^{10},P]$ is at most
$b-L_0+O(1)$. Indeed Mertens gives this for first occurrences.
No prime in this range occurs twice within one column, and
any further occurrence can be charged to a pair of slots
in distinct columns by (13), since
$|s_i-s_{i'}+j-j'|\le4m^2$. The total additional cost is
$O(n^2(r+1)^2/B^{5/2})=o(1)$.

Thus some column pays at most $(b-L_0)/n+O(1)$ for these
larger primes. On its first $r$ slots the primes through
$B^{10}$ cost at most $L_0+O(r)$ by the multiplicity argument
of §3. Taking the geometric mean gives a maximum at least
a constant times
$$
          \exp(-c_2(r+1)/2-H_n^*/r)
                      \gg\exp(-\sqrt{2c_2H_n^*}).
$$
On the extra slot the primes through $z$ give exactly
$U_*(t+s_i)$ after weighting. Primes from $z$ to $B^{10}$
cost only a constant factor, so the **same** column also
has maximum $\gg U_*(t+s_i)e^{-b/n}$. Taking $c_0$ small
enough contradicts (15). Consequently (10) or (14) gives
$x_{G,d}(t)=1+o(1)$ for all $t$ in the middle third.
Section 4 gives the contradiction.

### The order of the arithmetic floor for a list

For every $1\le k\le K$ we have
$$
   \max_{|\mathcal A|=k}\ \min_t\
        \max_{G\in\mathcal A}\Lambda_{\rm a}(t;G)
                   \asymp a\exp(-\sqrt{2c_2 H_{k+1}^*}),       \tag{16}
$$
where $\mathcal A$ ranges over sets of distinct legal strict
gaps and $t$ over the scan. For the lower bound use $k$
chosen gaps and the $n=k+1$ offsets $0,G_1,\ldots,G_k$
at $s_i=0$. The same prime count as for (15) and the
controlled-gap lower bound give the result.

For the upper bound take arbitrary legal gaps. Let
$A_0=\sum_{q\le z}f(q)=L_0+O(1)$ and
$A_1=\sum_{z<q\le\sqrt m}f(q)=b-L_0+O(1)$. Set
$R=\sqrt{2c_2(A_0+A_1/n)}-4$. For every positive $j$ with
$c_2j<R$ request total negative log mass $R-c_2j$ on
$t+m+j$ and on the $k$ corresponding shifted labels.
First assign disjoint sets of primes through $z$ greedily
to the requests. Each such prime acts on all $n$ columns
since it divides every gap. If they run out, fill the
remaining requests separately on the $n$ columns with
disjoint sets of larger primes through $\sqrt m$.
The initial demand per column is at most $R^2/(2c_2)$.
Each greedy overshoot is at most $c_2$, so the cost of
the two rounds of overshoots per column is at most $2R$.
This fits because $R^2/(2c_2)+2R<A_0+A_1/n$ for large
scales. All assignments are realized by the Chinese remainder
theorem on $t$, with modulus $\exp(O(\sqrt m))$ smaller
than the scan length. All remaining slots have
$2^{-j}\le e^{-R}$ already. This gives (16) by the upper
bound of §3. With only the common primes and
$R=\sqrt{2c_2 A_0}-4$ the same argument works simultaneously
for every legal gap, giving the matching upper bound for
the uniform floor in (3).

The sharpness in (16) is a statement about the finite arithmetic
coefficients at a common position. It does not give a matching
upper bound for the actual signed gains.
