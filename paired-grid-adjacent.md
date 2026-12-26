# A first harmonic bound on every row at one of two adjacent scales

For a common controlled strict pair at one of two adjacent scales,
the actual first harmonic of the
[disjoint lists](paired-disjoint.md#1-the-statistic) has mean
conditional modulus below **$.94944$ on every row**, simultaneously
for both references and every admissible auxiliary prime. At a
single arbitrary scale the bound is **$.925$ outside at most one
row** for each fixed step and reference. Both estimates keep the
original lengths, signs and odd pairing.

For an unpartitioned scan the [twelve-start estimate](paired-grid-doubling.md#1-the-bound)
gives a smaller bound, $.84972$, with a bounded exceptional count.
Here we control the number of exceptions by comparing just two
tests. A rectangle of differences cancels their common part.
Four translates of the rectangle give additional variance even
when its total angle is zero. The bounds still allow the
[rationality prediction](paired-poisson.md#1-statements)
$\rho=\exp(-1/(8\ln 2))=.83498887\ldots$ for the original bias.

## 1. Tests and bounds

At integer scale $X$ put $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$,
$P=m/10$, $\Pi=\prod_{\ell\le P}\ell$ and
$$
 \begin{aligned}
 V(a)&=\sum_{\substack{b\mid a,\ 1<b<a\\ (a/b,\Pi)=1}}\varphi(b),
 &N&=\lfloor X^{.8}\rfloor,\\
 h&=12q\prod_{5\le\ell\le P}\ell,
 &L&=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{aligned}
$$
Products are over primes. Use an original strict pair with gap
$G=3g_0$, $4\mid g_0$, $Q_X\mid g_0$,
$m^{1.08}\le G\le .075X$ and
$Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$.
Use any prime $q\in[m^3,2m^3]$ with $q\nmid G+u$ for
$|u|\le3m$. Then $h=3H$ in the original test.

Let $E_w$ translate an argument forward by $w$, $\Delta_w=E_w-1$.
Use $e(x)=\exp(2\pi \mathrm i x)$, $\mathbb T=\mathbb R/\mathbb Z$, and
$$
 \begin{aligned}
 Z_k(t)&=\sum_{l=1}^k 2^{-l}\big(V(t+G+l)-V(t+l)\big),\\
 D_k(t)&=\Delta_h Z_k(t),\\
 Y(t)&=D_L(t+2rh)-D_m(t+ih),
                   \qquad N\le r<2N,\quad i\in\{0,1\}.
 \end{aligned}
$$
Take $t$ uniform on the consecutive scan $I$ given by $t=3n-3+j$,
$4\mid n$, $.852X\le n\le .878X$, $0\le j\le11$. The record
$\mathcal R$ consists of $t$ modulo a specified divisor of $h$
and its cell in a partition of $I$ into at most $X^{.02}$
intervals. The partition may be chosen separately for each test.
Put
$$
    z=\mathbb E(e(Y(t))\mid\mathcal R),\qquad
    b=\mathbb E|z|,\qquad
    v=\mathbb E(1-|z|^2).
$$
Thus $v$ is the mean conditional variance, using squared distance
in $\mathbb C$, and $b^2\le1-v$.

**Adjacent scales.** Use the [common pair and adjacent scales](paired-gap-differences.md#1-results)
with $p$ tending to infinity through primes,
$$
    m=10p,\quad X=2^{m-1},\quad X_-=X-1,\quad X_+=X,\qquad
    m_-=m-1,\quad m_+=m .
$$
Take the same strict pair at both scales with a
[controlled gap](paired-gap-primes.md). In particular for
$|u|\le m$ at most $O(\ln m)$ primes in $((\ln m)^4,m^2]$
divide $G+u$. Such pairs are supplied by the cited construction.
Choose the two tests independently apart from this common pair.
Use the record modulus
$$
          d=12\prod_{5\le\ell<p}\ell,\qquad
                    h_-=dq_-,\quad h_+=pdq_+ .
$$
Subscripts indicate the scale. Then uniformly
$$
                 \frac{v_-+v_+}{2}\ge .09858-o(1).              \tag{1}
$$
Minimize $v_s$ separately at each scale. At one scale every test
has $v_s>.09857$ and therefore $b_s<.94944$ for large $m$.

**Two rows.** At any one sufficiently large scale use any legal
gap, a fixed $q$ and reference $i$, and the full record modulus
$h$. For any two distinct rows $r,r'$,
$$
                  \frac{v_r+v_{r'}}2>.14442 .                  \tag{2}
$$
Thus $b_r<.925$ outside at most one row. Neither result requires
an assumption on the irrationality of the series.

## 2. Common conditioning and omitted terms

For either comparison translate each test by writing $a=t+ih$,
so the angle becomes
$$
    y(a)=D_L(a+R)-D_m(a),\qquad R=(2r-i)h .
$$
Use the common record modulus, $d$ in (1) and $h$ in (2).
Refine both interval partitions simultaneously in the variable
$a$ for the twelve starts $t=a-ih+j$, $0\le j<12$. Translating
the intervals and using their common intersection costs $o(1)$
in the means. Discard cells shorter than $X^{.95}$, also at cost
$o(1)$ since there are $O(X^{.02})$ cells. Fix any remaining
cell and any one residue of $a$ modulo the common modulus.
All estimates below are uniform in this choice. Further
conditioning can only decrease the mean conditional variance.

Any fixed number of translations by the steps and separations
$h_s,R_s$ or their negatives preserves the residue. The cost
in averages of bounded quantities is $o(1)$ within the cell,
since these shifts are $O(X^{.8+.1/\ln2+o(1)})=o(X^{.95})$.
All sums near the boundaries use the same definitions.

Put $U=Z_L-Z_m$, using the upper scale in (1). At any bounded
number of distinct shifts $w$ of the indicated size divisible
by the common modulus, the angles $U(a+w)$ have joint limiting
law on $\mathbb T$ given by independent variables of law
$$
              \sqrt\rho\,\delta_0+(1-\sqrt\rho)\,du ,           \tag{3}
$$
where $du$ is uniform probability. Repeated sites use the same
variable.

For (2) this is the [single-site calculation in the grid estimate](paired-grid-rank.md#2-the-omitted-factors-on-finitely-many-translates)
with harmonic one. For (1) first fix $a\bmod pd$ and subdivide
the cell into intervals of length $\asymp X^{.95}$. There are
$X^{.95-.1/\ln2+o(1)}\gg X^{.80}$ terms per progression.
The small-prime product for each label is fixed, though it may
now depend on $w$. The [omitted-prime calculation](paired-poisson.md#2-reduction-to-individual-large-primes)
uses only its bounds $\gg1/B$ and $\le1$. Every prime above the
upper sieve has one residue per label in the progression.

The retained labels at distinct sites cannot coincide on the
same side of $G$ since $d\gg m$. Across sides a coincidence
would give $d\mid G+u$ with $|u|=O(\sqrt B)$, contradicting
the controlled-gap bound on primes between $m/20$ and $m/10$.
There are $O(\sqrt B)$ distinct nonzero label differences of
logarithm $O(m)$, by grouping the $O(\sqrt B)$ retained slots
by slot difference for each pair of sites and sides. Thus
the [collision and rounding estimates](paired-poisson.md#3-which-primes-can-have-two-labels)
apply unchanged. Each nonzero site frequency in a fixed joint
character contributes the two-label factor $\sqrt\rho$ as in
the grid estimate. This proves (3) after averaging out the
extra residue modulo $p$. That residue is not kept under
translation by $h_-$.

We also use two consequences of the [entering-slot estimate](paired-grid-doubling.md#4-consecutive-starts-on-a-fixed-set-of-translates).
On the common residue and at the same translates,
$$
 \begin{aligned}
     y(a+j)&=2^j y(a)+o_{L^1(\mathbb T)}(1) \qquad (0\le j<12),\\
     Z_{-,L_-}(a)-Z_{-,m_-}(a)&=U(a)+o_{L^1(\mathbb T)}(1)
                                              \qquad\text{in (1)} .
 \end{aligned}                                                   \tag{4}
$$
Here the errors are in mean circular distance. Indeed a slot at
the long endpoint costs $O(1/B)$ by the [uniform divisor bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).
At the short endpoint primes between the sieve cutoff and
$T=m\exp(2\sqrt B)$ cost $o(1)$ in hit probability by Mertens'
theorem. At larger primes, counting multiples bounds the mean
absolute contribution outside those hits by
$$
      \ll X2^{-L}\left(T^{-1}+X^{-.80}\ln X+m^{-3}\right)=o(1).
$$
The last term allows for the fixed auxiliary prime in (2).
These estimates apply at either scale. Dropping the departing
integral slot gives the first assertion by iteration. For the
second, $|L_--L_+|\le1$ by the length formula. At the common
late slots only multiples of $p$ can change with the cutoff,
an event of probability $O(B/p)+o(1)$ over all $O(B)$ slots
since we fixed only the residue modulo $d$.

## 3. The two rectangles

For the adjacent scales define
$$
 F(a)=\sum_{l=1}^{m-1}2^{-l}
                \big(\varphi(a+l)-\varphi(a+G+l)\big),\qquad
 Q_s=\Delta_{R_s}\Delta_{h_s}.
$$
Then $Q_s Z_{s,m-1}=Q_s F$ exactly. Indeed the [divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
writes $V_s(x)+\varphi(x)$ as
$x\prod_{\ell\le P_s,\ \ell\mid x}(1-1/\ell)
-\mathbf1_{(x,\Pi_s)=1}$. The two translations preserve every
sieved divisibility, and the second difference kills the affine
part. The last slot at the upper scale costs $O(1/B)$. Thus
by (4)
$$
      y_s=Q_s F+E_{R_s}\Delta_{h_s}U+o_{L^1(\mathbb T)}(1).
$$
Commuting the translations gives
$$
     Q_-y_+-Q_+y_-=
       \Delta_{h_-}\Delta_{h_+}(E_{R_-}-E_{R_+})U
                                     +o_{L^1(\mathbb T)}(1).    \tag{5}
$$
This uses $\Delta_{R_-}E_{R_+}-\Delta_{R_+}E_{R_-}
=E_{R_-}-E_{R_+}$.

For the two rows at one scale write $r<r'$, $R=(2r-i)h$,
$S=(2r'-i)h$ and denote the angles by $y_R,y_S$. Here
$y_R=\Delta_R D_m+E_R\Delta_h U$ exactly, so
$$
                 \Delta_S y_R-\Delta_R y_S
                               =(E_S-E_R)\Delta_h U .           \tag{6}
$$

The following table lists the sites on the right. Each site is
a base plus an offset. Write $n$ for the number of terms on
each side of the corresponding equation.

| Equation | $n$ | Bases $A,B'$ | Offsets |
|---|---:|---|---|
| (5) | 8 | $R_-,R_+$ | $0,h_-,h_+,h_-+h_+$ |
| (6) | 4 | $R,S$ | $0,h$ |

All $n$ sites are distinct. In (5) we have $R_+\gg mR_-$,
$R_-\gg h_+$ and $h_+\gg m h_-$. In (6) use $S-R\ge2h$.
Consider the four translates of the equation by
$\pm A,\pm B'$. The union of their sites has at most $3n$
elements, since its bases lie in
$$
         0,\quad A-B',\quad B'-A,\quad A+B',\quad 2A,\quad 2B'.
$$
In (5) all these sites are disjoint from the central sites.
In (6) the same is true unless $2R-S=h$, since
$2R-S\ge(2-i)h$. This exception requires $i=1$, $r=N$,
$r'=2N-1$. Then precisely two central sites, $R$ and $2R$,
occur in the union.

## 4. A variance bound from the four translates

Use the [twelve weights](paired-grid-doubling.md#2-two-phases-with-a-prescribed-difference)
and the functions
$$
 \begin{aligned}
   \omega_j&=(12-j)^2/650\quad(0\le j<12),&
   g(u)&=\sum_j\omega_j\cos(2\pi 2^j u),\\
   H_n(v)&=\max_{\sum_{l=1}^n u_l=v\ \mathrm{in}\ \mathbb T}
                     \sum_{l=1}^n g(u_l),&
   \delta_n&=1-\frac1n\int_0^1 H_n(v)\,dv .
 \end{aligned}
$$
Work in any subsequential limit of the joint law of the angles
in the five rectangles, including the site angles on the right.
Such limits exist by compactness. Form all events at zero in
this limiting law. We will not need convergence of finite-model
point masses.

Write $x_1,\ldots,x_n$ for the unsigned occurrences of the two
tests on the left of the central rectangle and put
$\theta=\sum_l\epsilon_l x_l$ with the indicated signs.
By (3), (5) and (6), the law of $\theta$ is
$\lambda\delta_0+(1-\lambda)\,du$ with $\lambda=\rho^{n/2}$.
The event $Z=\{\theta=0\}$ is almost surely the event that all
$n$ central sites are zero. For a positive-probability event $C$
put
$$
      D(C)=\frac1n\sum_{l,j}\omega_j
                   \operatorname{Var}(e(2^j x_l)\mid C),
$$
and let $D$ be the unconditional value. For an independent copy
denoted by primes we have
$$
               D=1-\frac1n\mathbb E\sum_l g(x_l-x_l').
$$
On $Z\cap Z'$ this gives the conditional value $D(Z)$.
Off that event $\theta-\theta'$ is uniform, and by evenness of
$g$ the sum is at most $H_n(\theta-\theta')$. Hence
$$
                 D\ge (1-\lambda^2)\delta_n+\lambda^2D(Z).     \tag{7}
$$

Now take $C$ to be the event that the four translated totals
are all zero. By the site count $\Pr(C)\ge\lambda^3$. Given $C$,
the central total has atom parameter $\lambda_C=\lambda$ in
the disjoint case, and $\lambda_C=\rho$ in the exceptional case
of (6) where two central sites remain free. Applying just the
first term of (7) under this conditioning gives
$D(C)\ge(1-\lambda_C^2)\delta_n$.

For each occurrence $l$ on the left switch its $A$ or $B'$
endpoint, keeping the step endpoint in (5). The same variable
then occurs at index $\pi(l)$ in one of the four translated
rectangles. This pairing of indices is a permutation. For
example, $y_+(a+h_-)$ in (5) occurs at the $R_-+h_-$ endpoint
in the rectangle based at $a-R_-$. Let $Z_l$ be the zero-total
event of that translated rectangle. Translation invariance
within the cell in the limit gives $(x_l,\mathbf1_{Z_l})$ the
law of $(x_{\pi(l)},\mathbf1_Z)$. Indeed the joint laws of the
angles agree before forming the indicators. As $C\subset Z_l$,
variance decomposition gives
$$
    \lambda\operatorname{Var}(e(2^j x_{\pi(l)})\mid Z)
       =\lambda\operatorname{Var}(e(2^j x_l)\mid Z_l)
       \ge\Pr(C)\operatorname{Var}(e(2^j x_l)\mid C).
$$
Thus $D(Z)\ge\lambda^2 D(C)$. Inserting this in (7) yields
$$
            D\ge\big(1-\lambda^2+\lambda^4(1-\lambda_C^2)\big)
                         \delta_n .                             \tag{8}
$$

Each test occurs $n/2$ times and its translates have identical
marginal laws in the limit. By (4), $D$ is the limit of the
weighted average over the twelve shifted starts of the two
within-cell variances, giving each test weight $1/2$. Bounds
valid for every subsequential limit hold uniformly up to $o(1)$.
Average over cells and residues, then undo the refinement.
Each shifted start gives the original mean conditional variance
as an upper bound up to $o(1)$, since its interval changes only
at the ends. Thus (8) bounds the left sides of (1) and (2)
from below up to $o(1)$.

## 5. Constants

With $M=32768$ let $H_{n,M}$ denote the maximum in $H_n$
restricted to the $M$-grid and set
$K=4\pi^2\sum_j4^j\omega_j\ge\|g''\|_\infty$. Then
$$
       \int_0^1 H_n(v)\,dv\le
          \frac1M\sum_{b=0}^{M-1}H_{n,M}(b/M)
                                  +\frac{nK}{8M^2}.            \tag{9}
$$
To see this, take maximizing lifts $u_l$ and let $s_l$ be
their partial sums with $s_0=0$. Round $Ms_l$ to
$\lfloor Ms_l+U_0\rfloor$ using one common uniform
$U_0\in[0,1)$. Differences of consecutive roundings are
unbiased roundings of $Mu_l$ to the two enclosing integers,
with variance at most $1/4$. The expected Taylor error is at most
$K/(8M^2)$ per term. The rounded total is the rounding of
$Ms_n$, so taking expectations gives linear interpolation of
the neighboring grid maxima as the upper bound for the rounded
sum. Integrating proves (9).

Run `python3 -B experiments/paired_grid_adjacent.py` for the
[integer certificate](experiments/paired_grid_adjacent.py).
Starting with the [grid cosine majorant](paired-grid-doubling.md#3-certificate-for-the-weighted-maximum),
the script doubles the number of terms by maximizing
$H_{n,M}(r/M)+H_{n,M}((b-r)/M)$ over $r$. It obtains the
following upper bounds, with denominator $650\cdot10^6 M$
for the grid average.

| $n$ | Grid numerator | Integral below, including (9) |
|---:|---:|---:|
| 4 | 64171556176092 | $3.01322$ |
| 8 | 149547003627910 | $7.02196$ |

Using $.834988<\rho<.834989$, the right side of (8) is
$$
 \begin{array}{ll}
      (1-\rho^8)(1+\rho^{16})\delta_8>.09858
                                 &\text{in (5)},\\
      (1-\rho^4)(1+\rho^8)\delta_4>.15673
                                 &\text{in the disjoint case of (6)},\\
      (1-\rho^4+\rho^8(1-\rho^2))\delta_4>.14442
                                 &\text{in the exceptional case of (6)}.
 \end{array}
$$
The certificate checks these inequalities by rational arithmetic,
using that $(1-t)(1+t^2)$ decreases on $[0,1]$. This proves
both assertions.
