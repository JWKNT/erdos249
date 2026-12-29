# One middle deletion together with the intact comparison and all late deletions

At one prescribed remote address we may delete the **whole**
proper-divisor sum. At the same start there is a positive
margin for that deletion, for reversing or doubling the input,
and for a growing list of other coefficients. Both original
signed gains are nonnegative there. The comparison keeps
the original odd pairing and uses frequency one throughout.

## 1. Statement

Use [Late Deletions §1](paired-intact-late-deletions.md#1-statement),
including its legal strict gap $G$, step prime $p$, scan,
references and true omissions. In particular $h=ph_0$,
$M=m^3$, $N=\lfloor X^{.8}\rfloor$, $T=NMh_0$,
$B=\ln m$, and $r$ is uniform on $N\le r<2N$.
With $e(x)=\exp(2\pi\mathrm i x)$ we use
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
 & Z_K(t)&=\sum_{a=1}^K2^{-a}\Delta_G V(t+a),\\
 D_K(t)&=\Delta_h Z_K(t),
 & A_i&=D_L(t+2rh)-D_m(t+ih),\\
 U_i&=A_i-D_\infty(t+2rh)+D_\infty(t+ih),
 & i&=0,1.
 \end{aligned}
$$
Here $\Delta_s f(t)=f(t+s)-f(t)$, $\Pi$ is the product of
primes through $m/10$, and $L$ is the original short cutoff.
Write $\rho=\exp(-1/(8\ln2))$ and $\beta=\sqrt\rho$.

Fix one address and any predetermined family $\mathcal K$
of $m^{o(1)}$ nonzero integers subject to
$$
 (u,v,j),\qquad u,v\in\{0,1\},\qquad
 .001m\le j,\qquad
 c_j=\frac{\ln(X2^{-j})}B\ge1500,\qquad |k|\le X^{.00008}.
$$
Put
$$
 \begin{aligned}
 R(t,r)&=(-1)^{u+v}2^{-j}V(t+2rh+uh+vG+j),\\
 g_{i,k}^{\rm mid}(t)&=\Re\mathbb E_r(e(U_i)-e(A_i-kR)).
 \end{aligned}
$$
Thus $k=1$ deletes the entire input at this address, $k=2$
reverses its sign and $k=-1$ doubles its contribution.
Every other entry and the true omission are unchanged.

**Theorem.** For every interval $I$ of $\omega(T)$ consecutive
starts in the scan, all but $o(1)$ in proportion of the legal
primes have a start $t\in I$ satisfying **simultaneously**
$$
 \boxed{\displaystyle
      g_{i,0}^p(t)\ge0,\qquad
      \min_{S\ne0}g_{i,S}^p(t)\ge .008v_- ,\qquad
      \min_{k\in\mathcal K}g_{i,k}^{\rm mid}(t)>.00778,
                     \qquad i=0,1.}                           \tag{1}
$$
Here $g_{i,S}^p(t)=\Re\mathbb E_r(e(U_i)-e(A_i-R_S))$
uses exactly the signed late removals $R_S$ of Late Deletions,
with $v_-=1-1/c_-$ and either convention for the finite
actions. The empty choice $S=0$ is the intact comparison.
The late modifications and the middle modifications are
tested on separate copies. The start can depend on the
prime and the prescribed address. The address and family
may vary by prime within predetermined lists of $m^{o(1)}$
addresses and $m^{o(1)}$ coefficients.
In fact for some absolute $\lambda>0$ the lists can each
have size up to $m^\lambda$. This permits, for example,
every integer $0<|k|\le m^\lambda/2$ at one address.

If the series is irrational, both intact inequalities
can be made strict. On intervals $|I|\ge\epsilon mT$ we
can include at the same start the quantitative intact bounds of
[Signed Mean (1)](paired-intact-signed-mean.md#1-statement)
with its exceptional-prime convention, allowing constants
to depend also on the fixed parameters of Late Deletions.

The middle estimate uses cancellation at a single whole
address on a common part of the rows. We give the details
of the tolerance for the unused mass. The following two
sets of constants work in the argument, where $b$ is a
cosine threshold, $\varepsilon$ bounds the unused mass
and $\Delta<\rho-b$ is the resulting signed margin.

| $\varepsilon$ | $b$ | $\Delta$ |
| --- | --- | --- |
| $.0007$ | $.8272$ | $.00778$ |
| $.002$ | $.8278$ | $.00718$ |

We use the first row in (1). In particular (1) covers
$.04m\le j\le .94m$ and continues through $m-B^{13}$.
With the second row one may relax $c_j\ge1500$ to $c_j\ge510$
and replace $.00778$ in (1) by $.00718$.

## 2. Single-address estimates and consecutive starts

### A common uniform component

Let $z=z_*+d_0r\in[X,5X]$ with $d_0=2h$ or $2h_0$ on $N$
consecutive rows. We need the first stride on the original
rows and the second on each parity of a block of $2N$ vertices
spaced by $h_0$. On the original rows take the prime reports
for omissions and late prescriptions at two adjacent starts.
On a vertex block use those for the single vertex omission.
These report divisibilities through $m^4$ at $O(B)$ prescribed
affine forms. By [Late Deletions §2](paired-intact-late-deletions.md#2-late-prime-observations)
the relevant units are functions of these reports up to $o(1)$,
uniformly for all prescriptions. Indeed the errors for the
entire sums, the finite actions and the omissions there are
summable over the required labels, and the drift of a frozen
linear factor is $O(T/X)$ after normalization by $X$.
The same estimates include the slot at depth $L$ entering at
the next start. Reference terms are constant in $r$.

For any selected coefficient $k$, consider the unit
$$
                      d=e(k 2^{-j}V(z)).
$$
We also allow its conjugate, any fixed nonzero integral
power, or a nonzero difference $k-k'$ in place of $k$.
The following uniform property will be used on each
progression. In any limiting joint law of $d$ and the
reported units, **a submeasure of mass at least
$1-\varepsilon$ is Haar in $d$ independently of those units**.
The marginal of the other coordinates on that submeasure
can be arbitrary. The property holds conditionally on
auxiliary data fixed before sampling the row, by uniformity.
Here is its proof.

* For $.001m\le j\le .04m$ use
  [Slot Rank (1)](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list)
  with its additional observations. It applies also when
  $d_0=2h_0$, since the same proof uses only the exponent
  of $d_0$, the divisibility by $\Pi$, $v_2(d_0)=3$ and
  the bound $2m^3$ on its prime factors. For any fixed
  nonzero harmonic the resulting multiplier of $2^{-j}V(z)$
  has modulus at most $X^{.0001}$ eventually, also for
  the differences. Every such Fourier coefficient against
  each unit-bounded function of the reports is $o(1)$.
* For $.04m\le j\le .94m$ put
  $g=(z_*,d_0)$, $W=z/g$, $q=P^+(W)$. The same assertion
  holds with the common restriction $q>X^{.201}/g$.
  Through $.888m$ this is [Giant Early (1)](paired-intact-giant-early.md).
  For $.888m\le j\le .94m$ use
  [Giant Late (1)](paired-intact-giant-late.md) above $X^{.73}/g$
  and [Late Factors (1)](paired-intact-late-factors.md)
  with $\eta=.001$ up to that boundary. Indeed there
  $W/q\ge X^{.27}$. All these records include the needed
  reports. With $a_g=1-\log_X g\ge .855$ the excluded mass
  is at most
  $$
     \mathcal D\big(a_g/(a_g-.799)\big)+o(1)
          \le\mathcal D(1000/201)+o(1)<.0007+o(1)
  $$
  by [Large Factor (1)](paired-intact-large-factor.md).
  The same proof applies on the vertex parities since all
  the hypotheses there at (3) still hold. Here $\mathcal D$
  is the Dickman function, and $(a_g-.799)/a_g$ stays in a
  compact subinterval of $(0,1)$. Even a cutoff $X^{.22}/g$
  would suffice for the second row of the table, since
  $\mathcal D(100/22)<.002$.
* For $.94m\le j$ use
  [Late Variation (1)–(2)](paired-intact-late-variation.md#1-statement).
  On a common set of mass at least $.99998$ the limiting
  law of $d$, jointly with the reports, is uniform apart
  from an atom of relative weight at most $1/c_j$ up to
  $o(1)$. More precisely, for each fixed nonzero harmonic
  $l$ the coefficient on that set against any report
  multiplier agrees, up to $o(1)$, with the coefficient
  for an atom at $e(k\theta_j)$ of relative weight
  $B/\ln(|k|X2^{-j})$. This is because replacing $|k|$
  by $|lk|$ in the denominator changes that weight by
  $o(1)$. The required reports use other inputs, distinct
  from $z$ by the depth separation and the legal step
  condition. In one vertex only the two offsets $0,G$
  are used. On the original rows $|G\pm h|>3m$ follows
  from the excluded residue classes of the step prime.
  Thus the uniform mass is at least
  $.99998(1-1/1500)>.9993$, or
  $.99998(1-1/510)>.998$ for the second row of the table.

To see the asserted property formally, include in the
limiting data the indicator of the retained rows and any
atom position and weight fixed before the row draw. On
retained rows the fixed Fourier tests above identify a
mixture of Haar and that atom times the retained report
law, by continuous approximation. In the first two ranges
use atom weight zero. The tests can be multiplied by
arbitrary bounded functions of the preselected data.
The retained mass lower bound is also uniform given
those data. This proves the conditional assertion and
allows passing to fewer coordinates by averaging.

The [rational checks](experiments/paired_middle_robust.py)
bound $\mathcal D(1000/201)$ and $\mathcal D(100/22)$ by
$.000388229287$ and $.001222866184$. On mesh $1/n$ with
$n=10^5$ integrate $-\mathcal D'(u)=\mathcal D(u-1)/u$
using monotonicity and the previous lower and upper
bounds at the endpoints. Round outwards in units of
$10^{-12}$, using the mesh point below each argument
for an upper bound.

### A change of tests on consecutive starts

In radians, for unit phases $a,a'$,
$$
    (2\Re a+\Re a')/3\le
        \cos\big(\arg(a^2\overline{a'})/3\big).                \tag{2}
$$
For fixed principal $w=\arg(a^2\overline{a'})$ maximize
$2\cos x+\cos(2x-w)$ over $x$. At a critical point either
$3x=w$ modulo $2\pi$, giving the asserted upper bound after
division by three, or $x=w+\pi$ modulo $2\pi$, giving at
most $1/3$. The right side of (2) has Haar mean
$c_*=3\sqrt3/(2\pi)<.827$.

Suppose at two consecutive starts there is a middle
cosine mean at least $b-o(1)$ at one and an intact or
late cosine mean at least $.83097-o(1)$ at the other.
Let $a,a'$ be the corresponding units on the same row,
in chronological order. In $a^2\overline{a'}$ the common
remote turns cancel modulo one by the dyadic weights.
The remaining remote factors other than the one middle
mark are the entering terms at depth $L$ and any late
multiplier. They are reported up to $o(1)$ as above.
The references contribute only constant rotations.
The middle mark occurs once with frequency $\pm k$
or $\pm 2k$, so the preceding uniform component gives
an upper bound for the mean of the right side of (2) of
$$
 c_*+(1-c_*)\varepsilon+o(1)
      \le .827+.173\varepsilon+o(1)<b
$$
for either line of the table, a contradiction. Thus
whenever each start of an interval has some test above
its threshold up to uniform $o(1)$, the two families
cannot switch. On intervals of length at least two the
same argument excludes ties between families. Choices
within a family may still vary at every start.

## 3. Excluding persistent high middle projections

We prove the following assertion. A fixed positive proportion
of primes cannot satisfy
$$
          \max_{i=0,1;\ k\in\mathcal K}
               \Re\mathbb E_r e(A_i-kR)\ge b-o(1),
                                                 \tag{3}
$$
at all but $o(1)$ of the starts in proportion per prime.
For a list of $m^{o(1)}$ different addresses one can work
on a subfamily of size $M^{1-o(1)}$ all using the same address,
where $M=m^3$. Extend all coefficient sets to their union.
The proof works for any such prime set.
Hence for each prescribed exceptional prime fraction,
all the remaining primes have a positive proportion
of starts where all middle cosine means are below $b$.

Use the vertices $a_x=z_x w_x$ of
[Many §§1–4](paired-intact-many.md) at base $t$, indexed
by $x$ in units of $h_0$. Set
$$
 \begin{aligned}
       z_x&=e(Z_\infty(t+xh_0)),\qquad
       a_x=e(Z_L(t+xh_0)),\qquad w_x=a_x\overline{z_x},\\
       d_x&=e\big(-(-1)^{u+v}2^{-j}V(t+xh_0+vG+j)\big).
 \end{aligned}
$$
The unrotated summand on the edge from $x$ to $x+p$ is
$$
           \overline{a_x}a_{x+p}\,d_{x+up}^{\,k}.
$$
Use a block of length $L_0=2N$ in place of $X^{.2}$.
Sliding within a residue class has cost
$O(L_0/(pN)+1/N)=o(1)$ and the multiplicity replacements
in Many §2 cost $O(1/B+M/L_0+L_0/(NM))=o(1)$ using bins of
width $M/B$. Thus all the other vertex and moving-mean
arguments there apply. The omission law on such a block
is unchanged since $(L_0+M)h_0/X=X^{-.0557\ldots+o(1)}$.
Use a bin retaining $M^{1-o(1)}$ primes with (3).

With $x$ uniform on the block define on each parity $e$
as in Many (4)
$$
 M_p^k(x)=\mathbb E_r\overline{a_{x+2rp}}a_{x+(2r+1)p}
                         d_{x+(2r+u)p}^{\,k},\qquad
 b_{p,e}^k=\mathbb E_{x\equiv e\ (2)}M_p^k(x).
$$
The moving-mean estimate holds with the maximum inside,
$$
       \mathbb E_{p,x\equiv e\ (2)}
              \max_{k\in\mathcal K}|M_p^k(x)-b_{p,e}^k|=o(1).
$$
In fact for each $k$ absorb $d^k$ in
just the marked endpoint sequence, allowing two different
unit sequences in Many (5). Before taking the prime average
the dual coefficients can be arbitrary centered periodic
tests, one per prime. After the two Cauchy steps in that
estimate the bound for the absolute average is
$O(M^{-1/4+o(1)}+M/L_0)$ at each fixed $k$.
More explicitly the bound for its square is
$O(1/n+\sqrt M/n+M^2/\sqrt{L_0}+M/L_0)$ on a set of
$n=M^{1-o(1)}$ primes. To avoid any cost of the bin width
in summing over $k$, select one dual maximizing $k$ and
rotation separately on each residue modulo $2p$ as in
[Late Deletions §3](paired-intact-late-deletions.md#3-uniform-moving-means-and-choice-of-prescriptions).
The periodic approximation and multiplicity errors are
uniform before summing. After subtracting the residue
means as there, split the resulting test into
$|\mathcal K|=M^{o(1)}$ centered tests, one at each fixed
$k$. The displayed bound suffices.

At each parity there is at most one $k$ with
$|b^k_{p,e}|\ge b-o(1)$. Indeed the two summand vectors for
different $k$ have inner product of modulus at most
$\varepsilon+o(1)$ by §2 applied to their difference on
the rows at every starting position. Their squared means
sum to at most $1+\varepsilon+o(1)$ by the two-vector
Gram bound, whereas $2b^2>1+\varepsilon$. By (3), Many (2) and the
moving-mean estimate there is one such choice at both
parities outside probability
$o(1)$ on the sampled base and prime. Choose these uniquely
large coefficients with the same threshold $b-o(1)$,
decreasing the error slowly enough, and use arbitrary
bounded dummy data on missing choices.

## 4. The path with one unrestricted mark

Sample $t$ uniformly in $I$, $l$ uniformly on
$[2NP_0,4NP_0)$ with $P_0$ the left bin boundary, as in
Many §4. Use the translated block at $t+lh_0$. Base and
block translations cost $o(1)$ in the start law because
$|I|/T\to\infty$. Given $t,l$, partition the primes by the
two initial weight choices $k_0,k_1$ reindexed according
to translated parity (as in Many (8)). Choose a class
proportionally to size and then a uniform prime from the
class. There are $M^{o(1)}$ classes, so outside probability
$o(1)$ they have size $M^{1-o(1)}$ after deleting those
of size below $n/(B\cdot\text{class count})$.
The data at each translated vertex include
$d^{k_0},d^{k_1}$, fixed as arrays before drawing a prime
from that class.

Denote the selected initial dual units by $\gamma_e$, so
that multiplying the corresponding initial means by these
units gives their moduli. Let $m_e e^{\mathrm i\sigma_e}$
be the large **translated** coefficients. They need not
use the initial choices. Write
$$
        \theta_e=\arccos(b/m_e),\qquad
           \eta=\max(\theta_0,\theta_1)\le\arccos b<.60
$$
in a limiting law. Draw $x$ uniformly in the translated
block, independently of the prime. On the path of indices
$x_i=x+ip$, $-4\le i\le4$, use $i$ to index the vertices,
with parity $e$ at its central vertex $i=0$, and let $D_i$
denote the mark $d_{x_i}^{k_{e_i-u}}$ at that vertex, where
$e_i$ is its parity, subscripts taken modulo two. Thus on the
edge from $i$ to $i+1$ the selected initial mark is $D_{i+u}$.
In the limit, by Many (6), (8) with the initial choices,
$$
 \mathbb E(m_0+m_1)/2
      =\mathbb E\Re\big(
        \gamma_e\overline{a_0}a_1 D_u\big).                    \tag{4}
$$
For the equality use the average of initial moduli first.
At each prime its average over the two parities differs
from the translated average by $o(1)$ after averaging over
the bases. The uniform prime law is preserved by the class
sampling up to $o(1)$. On the right use the multiplicity
replacement for that prime's selected summand and shift
$l$ by the sampled block index at cost $O(L_0/(NM))$.

Use the path conditional laws of Many §4, with the two marks
in the neighbor data together with $z,w$ at each level. Only
one ordinary time is needed. Include both sets of directions
and the translated moduli in the coefficient tuple. The
conditional conclusions needed are as follows.

* At a vertex, given its type $T_i$, the omission $w_i$ has
  law $\beta\delta_1+(1-\beta)\mathrm{Haar}$, $\beta=\sqrt\rho$.
  Indeed Many (7) is applied only to the central **omission**,
  with arbitrary neighbor arrays, uniformly for the retained
  prime classes. In particular the marks require no joint
  independence across translates.
* Given the types on the path and the coefficients, the
  complete phases, omissions and marks have a product law
  across vertices, with each vertex's law depending on its
  own type. This is the empirical conditional law argument
  of Many §4 with the two extra coordinates. At each fixed
  level the empirical law of the coefficients and other
  vertices given the current
  vertex index and arrays is a marginal of its next type.
  Thus even given the other vertices the conditional law
  of the current vertex depends only on its own type.
  The conditional law of $D_i$ at a vertex can depend
  arbitrarily on $T_i$ and $w_i$ in this step.
* After averaging over the types, at a fixed vertex given
  the coefficients and parity, the joint law of $D_i,w_i$
  dominates $\mathrm{Haar}\otimes\nu_{\rm good}$ for some
  submeasure $\nu_{\rm good}$ of the omission law with
  mass at least $1-\varepsilon$. Indeed for fixed base,
  translation, class and prime the chosen powers and the
  coefficients are fixed. The block index runs through
  $N$ consecutive rows of stride $2h_0$ on its parity.
  Apply §2 and average. This uses a single mark at a time.
  No such assertion conditional on the types is needed.

Let $S_i$ be the conditional support of $z_i$ given $T_i$.
For every consecutive triple, starting at parity $e_i$,
every $z_i,z_{i+1},z_{i+2}$ in these supports satisfies
$$
  \text{at least one of }\quad
   \overline z_i z_{i+1},\quad \overline z_{i+1}z_{i+2}
   \quad\text{lies within angle }\theta_{e_i}
                     \text{ of }e^{\mathrm i\sigma_{e_i}}.     \tag{5}
$$
Indeed (3) gives the assertion on actual references by the
uniform moving means, uniqueness of the large coefficient,
and the negligible reference tail. The fraction of failures
vanishes for each translated vertex, and the product law
gives (5) on the full supports. This is exactly the argument
for Many (9). All laws here are invariant under shifting the
sampled path index a bounded number of steps within the path,
with parity updated, by $M/L_0=o(1)$.

## 5. Charging a pair of edges to the atom

For each vertex define
$$
        H_i=\int\max_{z\in S_i}\Re(wz)\,dw
$$
for normalized circle Haar measure $dw$. By the two-arc
calculation of Many §5, using the threshold $2\eta$ for
large diameter, in any three consecutive vertices at most
one has $H_i>(\eta+\sin\eta)/\pi$, and all have
$H_i\le 2(\eta+\cos\eta)/\pi$. Indeed a diameter larger
than $2\eta$ forces both adjacent supports on either side
to have diameter at most $2\eta$ by (5). For a small
diameter the single-arc estimate applies since $2\eta<\pi/2$.
Thus by translation along the path
$$
      \mathbb E H_i\le\mathbb E\frac{2(2\eta+\cos\eta+\sin\eta)}
                                             {3\pi}.            \tag{6}
$$

On the unmarked endpoint of the central edge the continuous
part of the omission costs at most $(1-\beta)\mathbb E H_i$
in (4). Given the types and coefficients, use the uniform
omission and maximize the projection on its own direction
over the full conditional support, then apply the product
law. When only the unmarked endpoint has an atom, charge the
trivial bound $\beta(1-\beta)$.

For the remaining mass $\beta^2$, draw independently at every
vertex from its conditional law at $w_i=1$, keeping the same
type and coefficient law. This is permitted since every
conditional atom mass is exactly $\beta$. On each individual
edge the two draws have the required law for both atoms.
In this new experiment, after averaging the types, the
law of $D_i$ given coefficients and parity still dominates
$(1-a)$ times Haar, where
$$
                    a=\varepsilon/\beta .
$$
Indeed the omitted marginal has an atom of mass $\beta$
at $1$, of which at most $\varepsilon$ can be absent
from $\nu_{\rm good}$. Conditioning on the atom does
not change the type law since its conditional mass is
constant. The two marks on consecutive edges need not
be independent.

Let $\ell_i=1-\Re(\gamma_{e_i}\bar z_i z_{i+1}D_{i+u})$ in this
experiment. By (5),
$$
    \ell_0+\ell_1\ge \min_{i=0,1}
       \big\{1-\cos((\psi_i-\theta_e)_+)\big\},\qquad
 \psi_i=\left|\arg\big(\gamma_{e_i}D_{i+u}
                            e^{\mathrm i\sigma_e}\big)\right|.
$$
Here both alternatives use the **same translated target**
$\sigma_e$ and $\theta_e$, even though the initial dual
directions may differ. Conditional on the coefficients and
parity, each $\psi_i$ has law dominating $1-a$ times the
uniform law on $[0,\pi]$. By the union bound,
$$
  \Pr(\min(\psi_0,\psi_1)>s)\ge
          \max\{0,1-2a-2(1-a)s/\pi\},\qquad 0\le s\le\pi.
$$
Integrating against $\mathbf1_{s>\theta_e}\sin(s-\theta_e)$
bounds the expected pair loss from below by $L_a(\theta_e)$,
where
$$
 h_a=\frac{\pi(1-2a)}{2(1-a)},\qquad
 L_a(t)=\frac{2(1-a)}{\pi}\big(h_a-t-\sin(h_a-t)\big).
$$
Here $t\le .60<h_a$.

By path translation $\mathbb E\ell_0=\mathbb E\ell_1$.
The central parity is uniform independently of the two
translated angles. Order them as $x\le y=\eta$, and write
$H(t)=2(2t+\sin t+\cos t)/(3\pi)$. Combining the three
contributions with (4) and (6) now gives
$$
   b\,\mathbb E\frac{\sec x+\sec y}{2}
     \le\mathbb E\left[\beta-\frac{\rho}{4}
           \big(L_a(x)+L_a(y)\big)+(1-\beta)H(y)\right].        \tag{7}
$$
In particular we use the projection identity only after
averaging over the coefficient data.

### A strict gap for the two angles

Put
$$
 f(t)=b\sec(t)/2+\rho L_a(t)/4,\qquad
 g_*(t)=f(t)-(1-\beta)H(t).
$$
The gap between the two integrands in (7) is
$f(x)+g_*(y)-\beta$. On $[0,.60]$ each function has
second derivative at least $b/2$, since $L_a$ is convex,
$H$ is concave and $\sec''(t)\ge1$. Thus for any anchors
$p_0,q_0$ in this interval the gap is at least
$$
 f(p_0)+g_*(q_0)-\beta
                 -\frac{f'(p_0)^2+g_*'(q_0)^2}{b}.
$$
The [rational checks](experiments/paired_middle_robust.py)
give the following strict lower bounds.

| $\varepsilon$ | $p_0$ | $q_0$ | Lower bound |
| --- | --- | --- | --- |
| $.0007$ | $.2348$ | $.3121$ | $.00042$ |
| $.002$ | $.2340$ | $.3114$ | $.00049$ |

In each line both derivative magnitudes are below $.0001$.
The checks enclose $\beta$ in $[.91377725,.91377726]$ and
$\pi$ in $[3.14159265,3.14159266]$ using the alternating
series for the exponential and Machin's formula, with the
positive series for $\ln 2=2\operatorname{arctanh}(1/3)$.
For sine the Taylor polynomials of degrees fifteen and
thirteen give lower and upper bounds respectively. For
cosine use degrees fourteen and twelve. All arguments
are between zero and $\pi/2$. A strictly positive gap
contradicts (7), proving the assertion of §3.

## 6. Conclusion and a conditional bound at every address

First, for some absolute $\lambda>0$, with at most
$m^\lambda$ addresses and at most $m^\lambda$ coefficients
across the primes, fewer than $M^{1-\lambda}$ primes can
satisfy (3) with threshold exactly $b$ throughout $I$.
Otherwise take successively $\lambda=1/n$ and arbitrarily
large counterexamples, fixing one line of the table along
a subsequence. The two lists then have size $M^{o(1)}$ and
at least $M^{1-o(1)}$ primes have persistent high middle
means. Pigeonholing the address leaves $M^{1-o(1)}$ primes,
contradicting §§3–5. In particular the exceptional proportion
for this persistence tends to zero.

Suppose (1) fails on a fixed positive proportion of the
legal primes along a sequence. By [Poisson](paired-poisson.md)
the true omitted means are $\rho+o(1)$ uniformly. Thus every
start for each of those primes has either an intact or a late
mean at least $.83097-o(1)$, or a middle mean at least
$b-o(1)$. Indeed $\rho>.83498$, $.008v_-<.004$ and
$\Delta<\rho-b$. In the middle case the actual lower bound
$\rho-\Delta-o(1)$ exceeds $b$ eventually.
The families cannot switch by §2. By the preceding argument
only a vanishing fraction of primes can stay in the
middle family throughout. On the remaining positive
fraction, (1) fails at every start for an intact or late
test, contradicting Late Deletions (1). The same proof
covers strict intact gains under irrationality. For the
quantitative version take a contrary sequence with proposed
lower coefficients tending slowly to zero. Their factors
in Signed Mean (1) are bounded. The same argument then
applies using the quantitative version of Late Deletions
with half the allowed exceptional fraction.

There is a further consequence under the following hypothesis.
Suppose on a fixed positive proportion of legal primes, at
each start of $I$, at least one of the following holds
with uniform errors.

1. Some intact cosine mean is at least $\rho-o(1)$.
2. Some nonempty late prescription gives a cosine mean at
   least $\rho-.008v_--o(1)$.
3. Some middle choice from §1 gives a cosine mean at least
   $b-o(1)$ with the subpower lists, or at least $b$ with
   the $m^\lambda$ lists.

Then throughout any fixed strict concentric fraction of $I$,
at **every** legal prime and start, one has
$$
 \boxed{\displaystyle
     \max_{Z\in\{A_i,A_i-U_i\}}
       \big|\mathbb E_r e(Z-kR-R_S)\big|
                        \le\varepsilon+o(1).}                  \tag{8}
$$
Here one may take either reference, any one of the four
remote columns, any depth in the stated range, **any**
integer $0<|k|\le X^{.00008}$ and any late prescription
including the empty one. In (8) the late and middle
modifications can be applied on the same copy. There is
no list restriction in this conclusion.

Indeed §§2–5 exclude a persistent third alternative on
a positive fraction of primes, and it cannot switch with
the first two alternatives. Thus on a positive fraction
the hypothesis of Late Deletions (2) holds. By
[its §8](paired-intact-late-deletions.md#8-recovering-all-the-row-classes)
the complete remote exponential can be replaced by
a constant unit in mean absolute value with error $o(1)$
on every such set of rows. The complete reference also
contributes a constant unit. It remains to bound the
mean of $e(-kR-R_S)$ with or without the additional
factor $e(U_i)$. Both are bounded by $\varepsilon+o(1)$
by §2 applied to one middle input and the reports.
Uniformity gives (8).

Two sharper versions of (8) follow from the same replacement.
The reports on the original rows have logarithmic cost
$O(B^2)=o(m)$ in both results below, since there are
$O(B)$ forms through $m^4$.

* For $.04m\le j\le .94m$ the bound in (8) improves to
  $\mathcal D(5)+o(1)$ even with an extra multiplier
  $e(\alpha r)$ for arbitrary real $\alpha$, by
  [Twisted Slots (1)](paired-intact-twisted-slots.md#1-statement).
  The constant model replacement has the same cost against
  any such unit.
* For $.04m\le j\le(8/35)m$ and $1\le|k|\le X^{o(1)}$
  the bound in (8) without the extra multiplier improves to
  $o(1)$ by [Smooth Slots (2)](paired-intact-smooth-slots.md#1-statement).
  For $.001m\le j\le .04m$ this last bound already follows
  from Slot Rank throughout the full coefficient range.

In particular exact agreement is still possible. The
relative cancellation at the changed address alone could
account for the gains of the middle modifications. The
argument leaves open strict separation in the intact test.
