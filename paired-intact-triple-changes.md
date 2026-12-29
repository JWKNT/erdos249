# Three consecutive starts with two fixed endpoints

Choose one column of the original odd pairing and fix the
first and last positions in it where we change the proper-divisor
input. At one of **every three consecutive starts**, all such
integer changes give gains above $.0029$ at both references.
Only those two positions need to be fixed. The coefficients,
the other positions and all changes in the three other columns
can be optimized separately at each start. The result holds for
every legal step and uses frequency one and the original rows.

Sections 8–9 extend the result to changes right through the
last slot and allow the changed positions to vary among a
collection of blocks. In particular one can change every
slot, with a sufficiently large change at the last slot
and smaller changes at the two preceding slots.

There is also one bounded adaptive weight for both intact gains
and all these altered comparisons. The intact estimate still
permits zero discrepancy.

## 1. Statement

Use [All Changes §1](paired-intact-all-changes.md#1-statement).
For any legal strict gap $G$ and step $h$ write
$m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$, $N=\lfloor X^{.8}\rfloor$,
$P=m/10$, $\Pi=\prod_{q\le P}q$ over primes and
$L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor$. Use the
uniform mean over $N\le r<2N$ and the original scan in $t$.
With $\Delta_a f(t)=f(t+a)-f(t)$ set
$$
 \begin{aligned}
  V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
   &D_K(t)&=\sum_{j=1}^K2^{-j}\Delta_h\Delta_G V(t+j),\\
  A_i&=D_L(t+2rh)-D_m(t+ih),
   &U_i&=A_i-D_\infty(t+2rh)+D_\infty(t+ih)
 \end{aligned}
$$
for $i=0,1$. Write $e(x)=\exp(2\pi\mathrm i x)$ and
$c(x)=\Re e(x)$. The intact gains are
$g_i=\mathbb E_r(c(U_i)-c(A_i))$. Put
$H_i=\mathbb E_r\|A_i-U_i\|$ with circular distance in turns.

Use integer arrays $k_{\alpha,j}$ at columns
$\alpha=(u,v)\in\{0,1\}^2$ and slots $1\le j\le L$.
Put $Y_j=X2^{-j}$, $c_j=\ln Y_j/B$ and $\ell_{\alpha,j}=k_{\alpha,j}Y_j$.
The arrays obey
$$
 \begin{gathered}
  k_{\alpha,j}\ne0\ \Longrightarrow\ c_j\ge1.85,\qquad
  \sum_{|\ell_{\alpha,j}|>m^{500}}\ln|\ell_{\alpha,j}|\le.05\ln X,\\
  R_k=\sum_{\alpha,j}(-1)^{u+v}\ell_{\alpha,j}
                       V(t+2rh+uh+vG+j)/X .
 \end{gathered}
$$
Subtract $R_k$ from $A_i$, keeping $U_i$ unchanged.
Thus $k=1$ at an address deletes that input and $k=-1$
doubles it. The array can vary with $t$, never with $r$.

Fix one column and two positions $j_0\le j_1$. Take the
family $\mathcal K$ of all allowed arrays with **first
nonzero** position $j_0$ and **last nonzero** position
$j_1$ on that column. Consider only nonempty families.
For example one may fix a single position on the chosen
column and change arbitrarily many inputs on the other
three columns within the stated budget. Set
$$
        M_{\mathcal K}(t)=
             \max_{k\in\mathcal K}|\mathbb E_r e(A_i-R_k)|.
$$
This does not depend on $i$ because the reference is a
constant rotation.

**Theorem.** For all sufficiently large $X$, uniformly at
every legal step, gap, triple of consecutive scan starts and
family $\mathcal K$,
$$
 \boxed{\displaystyle
   .56 M_{\mathcal K}(t)+.29 M_{\mathcal K}(t+1)
                 +.15 M_{\mathcal K}(t+2)<.832.}              \tag{1}
$$
The common start asserted above follows from
$\mathbb E_r c(U_i)=\rho+o(1)$, $\rho=\exp(-1/(8\ln2))>.83498$
by [Poisson](paired-poisson.md). It can depend on the
family. The mean of $M_{\mathcal K}$ on any diverging interval
is also below $.832$ eventually, by the uniform slack in
the proof.

With the taper and notation of
[Adaptive Pair §1](paired-intact-adaptive-pair.md#1-statement)
there is one weight $1\le\omega\le K_*$ for an absolute $K_*$
determined by the intact finite cosine means and taper, such
that **simultaneously**
$$
  \boxed{\displaystyle
     [g_i]_\omega\ge 1.52\bar H_i-O(\mathcal B)\quad(i=0,1),
        \qquad [M_{\mathcal K}]_\omega<.832
                             \quad(\text{every }\mathcal K).}  \tag{2}
$$
Here $\bar F$ denotes the normalized tapered mean,
$[F]_\omega=\overline{\omega F}/\bar\omega$ and $\mathcal B$
is the endpoint cost there. The intact bound has the
alternative normalization and unbounded-scale endpoint
option of Adaptive Pair. The weight uses its construction
with a new distribution over three starts.

## 2. Two increments and an envelope

Take three arrays from the family independently and rotate
the three units $e(A_i-R_k)$ by constants to realize their
mean moduli. Denote the resulting turns by $Z_0,Z_1,Z_2$.
Put $a=.56,b=.29,d=.15$, and define
$$
 \begin{aligned}
       x&=Z_1-2Z_0,\qquad y=Z_2-2Z_1,\\
     F(x,y)&=\max_z\{a c(z)+b c(2z+x)+d c(4z+2x+y)\},\\
     G_2(x)&=\max_z\{a c(z)+b c(2z+x)\}.
 \end{aligned}
$$
The combination in (1) for these choices is at most
$\mathbb E_r F(x,y)$. Both envelopes are uniformly Lipschitz.
We have $0\le F\le1$ by averaging in $z$ for the lower
bound. Integrality cancels the original remote list in
both increments except for one entering slot in each,
as in [All Changes §2](paired-intact-all-changes.md).
Drop these entering terms before applying any record law.
Their cost in mean circular distance is $o(1)$ by
[Adaptive §1](paired-intact-adaptive-weight.md). The
references contribute constants.

Within a column write $l^s_j$ for $\ell_{\alpha,j}$ of
the trial at $t+s$, extended by zero. At a physical input
with position $j$ relative to $t$ the coefficients of
$V(n)/X$ in $x,y$, apart from the common column sign,
are respectively
$$
        A'_j=2l^0_j-l^1_{j-1},\qquad
        B'_j=2l^1_{j-1}-l^2_{j-2}.                            \tag{3}
$$
Both are integer multiples of $Y_j$. Every nonzero
position has $c_j\ge1.85-o(1)$ and lies in $[1,L]$
because it is within two places of a changed input.
At $(u,v)\in\mathbb Z^2$ write
$$
        W(u,v)=\max_{\text{columns and }j}|uA'_j+vB'_j|.
$$
Here and below $(u,v)$ denotes a pair of frequencies
when used in $W$.

### Numerical bounds

Use normalized Haar measure on turns. Define
$$
 \begin{aligned}
  H&=\iint F(x,y)\,dx\,dy,\quad
  X_0=\max_y\int F(x,y)\,dx,\quad Y_0=\max_x\int F(x,y)\,dy,\\
  Z_*&=d+\int G_2(x)\,dx,\\
  S_*&=\max_{\delta}\int\max_z
         \{a c(z)+b c(2z+x)+d c(4z+\delta)\}\,dx .
 \end{aligned}
$$
The bound $Z_*$ needs only uniform $x$, allowing any
dependence of $y$. We use
$$
    H<.7693,\quad X_0<.818,\quad Y_0<.9036,\quad
    Z_*<.8532,\quad S_*<.780 .
$$
The [integer verifier](experiments/paired_triple_changes.py)
uses the rounding method of
[Large Sliding §4](paired-intact-sliding-large.md).
Round $z,x,y$ independently at a maximizing $z$, to two
neighboring grid points of spacing $1/n$, $n=192$, with
mean preserved on a lift. Each error has variance at most
$1/(4n^2)$. By Taylor's formula and $\pi^2<10$ the total
cost is at most $5(a+5b+21d)/n^2$, omitting the last term
for $G_2$. For $S_*$ use $\delta$ in place of $y$ and
$17d$ in place of $21d$. Take the grid maximum in $z$
after rounding. Rounded uniform coordinates remain uniform
and independent of the rounded constant parameter, so
average over those coordinates before maximizing over
that parameter. The verifier bounds the cosines upward
at scale $10^7$ by folding to $[0,\pi]$, using a lower
bound for $\pi$ and the degree-20 Taylor upper polynomial.
It also checks the numerical combinations used below.

## 3. Both increments small

Suppose $\max(W(1,0),W(0,1))\le m^{500}$. Discard positions
where both coefficients vanish. The remaining inputs have
$Y_j\le m^{500}$ by integrality, so there are only $O(B)$
of them. Use [Terminal §§2–3,6](paired-intact-terminal-changes.md).
The joint reports of divisibilities through $m^{506}$ have
the independent uniform residue law up to $o(1)$ in variation,
keeping primes dividing $2h$ deterministic. Predictions from
the reports have total error $o(1)$ by All Changes §3.

At each of a bounded number of selected positions use the
flag of a hit by a random prime $P<q\le Y_j$. Its probability
of inactivity is at most $p_*=1/1.85$ in the limit by Mertens.
At these positions we can free the random hits from each
other and all remaining reports at cost $o(1)$ by Terminal §3.
Pass to subsequences to obtain limiting laws. On activation,
every nonzero coordinate from (3) is uniform because its
coefficient is a nonzero integer times $Y_j$. In detail,
apply the character test of Terminal §§3,6 at this input,
including the flag through $Y_j$ among the tests. Its
activity implies activity for the nonzero coefficient and
for each fixed nonzero harmonic. Deterministic prime tests
contribute only a rotation to the limiting marginal. The
two coordinates from the same position need not be
independent.

In the chosen column take the distinct positions among
$$
                   j_0,\quad j_0+1,\quad j_1+1,\quad j_1+2.
$$
The outer two affect only $x$ and only $y$, respectively.
The second always affects $y$ and the third always affects
$x$. Classify the positions according to whether they affect
only $x$, only $y$ or both. A class is active when it contains
at least one active flag. Conditional on all flags, two or
more active classes give independent uniform $x,y$. Indeed
at least one class supplies an independent uniform shift of
a single coordinate, with the other coordinate uniform from
another class. The bounds with a single active class are
$X_0,Y_0,Z_*$ respectively. In the singleton case $j_0=j_1$
the middle position has $B'_{j_0+1}=-2A'_{j_0+1}$ by (3),
so use $S_*$ in place of $Z_*$.

The numerical upper bounds decrease on turning on more
flags. Thus take every inactivity probability equal to
$p_*$ independently. Let $(i,j,k)$ denote the class sizes
and $r=i+j+k$. The possible triples are $(1,1,1)$ when
$r=3$ and $(2,2,0),(1,1,2),(1,2,1),(2,1,1)$ when $r=4$.
With $h_*=.7693$ and $s=.780$ for $r=3$ or $s=.8532$
for $r=4$, this gives the limiting upper bound
$$
 \begin{aligned}
   h_*+p_*^r(1-h_*)&+(1-p_*^i)p_*^{r-i}(.818-h_*)\\
     &+(1-p_*^j)p_*^{r-j}(.9036-h_*)
        +(1-p_*^k)p_*^{r-k}(s-h_*) < .83174 .
 \end{aligned}
$$
This proves (1) in the first case.

## 4. Large harmonics of the increments

We describe the report laws for the other two cases.
At each of the three starts use the prediction of All
Changes §3 at every changed input with reporting cutoff
$\max(m^{506},m^4|\ell|)$. Use a common physical base at
row $N$. There are only $O(\sqrt m)$ inputs, since the
unmarked ones number $O(B)$ and the bound on the number
of marks follows from All Changes §1 by summing the cost
of the nearest slots to $L$. Thus even with the floor
$m^{506}$, the sum of logarithms of cutoffs from $b_0$
lists is at most $(.05b_0+o(1))\ln X$. The other hypotheses
of Large Sliding §§2–3 hold as verified in All Changes §3,
including the maximum cutoff $X^{.05+o(1)}$ and the bounds
on class counts. Predictions have total error $o(1)$ on
the true rows.

Let $\nu$ denote the independent uniform residue law of
the reports, with deterministic tests kept fixed. We also
use its tilts $\nu_z$ of Large Sliding (9) for $z=0,1/2,1$,
obtained by weighting by $H_+^{z/(.05\ln X)}$ and normalizing,
with $H_+$ the product of primes having a nondeterministic
hit. Write $x,y$ also for the predictions.
For transfer in §5 each occurrence initially uses its own
cutoff so that $x$ does not involve the third list. To
estimate the model expectation we may replace each
occurrence by the prediction with the largest cutoff at
the same physical input. This changes the turns by $o(1)$
in mean under each tilt, without changing the law of the
reports. Indeed each extra tested hit has probability
$O(1/q)$ under any such tilt, giving cost
$$
         O\left(|\ell|\sum_{q>m^4|\ell|}q^{-2}\right)
                          =O(m^{-4})
$$
per changed input.

### A harmonic estimate

Call a nonzero frequency pair $(u,v)$ **tested** when
$\max(|u|,|v|)<8192$. Whenever $W=W(u,v)\ge m^{499}$,
we have
$$
              |\mathbb E_{\nu_z}e(ux+vy)|\le .0041+o(1).       \tag{4}
$$
Use a maximizing physical input with the common cutoff,
which is at least $m^4 W/O_{u,v}(1)$ by (3). Use the
candidate interval of [All Changes §4](paired-intact-all-changes.md)
$$
             \max(m^{2.01},W^{.001})<q\le W^{.995}
$$
there. Exclude primes dividing the stride or a difference
from another distinct recorded input. These exclusions
cost $o(1)$ in reciprocal mass as there, and the candidate
hits can be freed at total variation cost $o(1)$ under each
tilt. The miss probability is at most
$2.01/(499\cdot.995)+o(1)<.0041+o(1)$.

Erase the least candidate hit when present. At a residual
pattern, inserting it again changes this harmonic turn by
$\Lambda/q$ with $W/m\ll|\Lambda|\ll W$, since the same
Euler product applies to every occurrence and the cutoff
is at most $X^{.05+o(1)}$. This lower bound follows by
Mertens even using all primes through that cutoff. No
other input changes. On dyadic pieces $[Q,2Q]$ the
reciprocal criterion in All Changes §4 applies since
$(1-.995-1/499)/.995>.003$ and the lower cutoff includes
$W^{.001}$. Thus the expectation restricted to the hit
event is $o(1)$, proving (4). This uses the same joint
law of $(x,y)$ for all harmonics, even though their
maximizing inputs may differ. The same conclusion on one
hit event holds for every fixed nonzero multiple of the
tested harmonic using the original input and interval.

### Smoothing

The Lipschitz bounds of $F$ in the two arguments are
$2\pi(.28)$ and $2\pi(.15)$ respectively. For the first
replace $z$ by $z-x/2$ before maximizing. Convolve $F$
with the Fejér kernel of order $n=8192$ in both variables.
The normalized one-dimensional kernel
$K_n(t)=\sin^2(n\pi t)/(n\sin^2(\pi t))$ has first
absolute moment at most $(1+\ln n)/n$ by integrating
$\min(n,1/(4nt^2))$ over $|t|\le1/2$. The uniform cost
of this smoothing is below $.0037$. By Parseval on the
two derivatives, the absolute sum of all nonconstant
coefficients of the smoothed polynomial is at most
$$
 \sqrt{.28^2+.15^2}
   \left(\sum_{0<\max(|u|,|v|)<n}\frac1{u^2+v^2}\right)^{1/2}
             \le .318\sqrt{8(1+\ln n)}<3.
$$
One can also apply Parseval to finite differences and
take a limit on these finitely many coefficients.

## 5. All tested harmonics large

Suppose $W(u,v)\ge m^{499}$ for every tested pair. Then (4)
and the preceding smoothing give, for each of the three tilts,
$$
     \mathbb E_{\nu_z} F\le .7693+.0037+3\cdot.0041+o(1)
                                                 =.7853+o(1).
$$
Also $\mathbb E_{\nu_z}G_2>.69$ eventually. Indeed
$G_2(x)\ge.85\cos(2\pi x/3)$ on the centered lift by taking
$z=-x/3$ in its definition. For the candidate interval
of $(1,0)$ the expectation of each fixed nonzero harmonic
of $x$ restricted to a hit is $o(1)$ by §4. Thus the model
lower bound from hits is at least
$.85\cdot.9959\cdot 3\sqrt3/(2\pi)+o(1)>.69$ by continuous
approximation. Elsewhere $G_2$ is nonnegative.

For return to the true rows, use the transfer with two
budgets on $G_2$ and with three on $F-G_2+d$ as in Large
Sliding §4. Here $G_2$ has range of width less than $.47$,
since $G_2\le.85$ and $G_2\ge .56/\sqrt2$ by setting
$2z+x$ equal to $1/4$ or $-1/4$ on the centered lift of
$x$ and choosing the closer value. The correction $F-G_2+d$
is between zero and $.30$. It has expectation at most
$.7853-.69+.15+o(1)$ under each of the tilted laws.
The untilted independent models agree on the first two
reports, so the untilted terms recombine exactly to the
model mean of $F$ with the original predictions. Thus
Large Sliding (8)–(9) give the true upper bound
$$
 .7853+.47\cdot .003+.30\cdot .0215+
 (.7853-.69+.15)\left(.0978+\frac{.0163}{1-.647}\right)
                   +o(1)<.8285+o(1).
$$
This proves (1) in the second case.

## 6. A single exceptional line

In the remaining case
$$
    \max(W(1,0),W(0,1))>m^{500},\qquad W(u,v)<m^{499}
$$
for some tested pair. Take it primitive. Every tested
pair off its line satisfies $W\ge m^{499}$. Indeed two
independent exceptions would imply by matrix inversion
that $W(1,0),W(0,1)\ll m^{499}$, since the tested pairs
belong to a fixed finite set.

### Eliminating one list from the cost

We can afford the transfer with two budgets for the
**entire three-start record**. At each physical position
$j$ we have
$$
       |2u l^0_j+(2v-u)l^1_{j-1}-v l^2_{j-2}|<m^{499}.
$$
Choose one of the three lists with nonzero multiplier.
At every position its magnitude is bounded by a fixed
constant times the maximum of the other two magnitudes
and $m^{499}$. Report the largest required cutoff at each
physical input, with the same floor $m^{506}$. The sum
of the logs of these cutoffs is therefore at most the sum
of the budgets of the two other lists plus $O(B)$ per
address, since their uncharged sizes are at most $m^{500}$.
There are only $O(\sqrt m)$ addresses in the union.
Thus this sum is at most $(.10+o(1))\ln X$. All hypotheses
for Large Sliding (8)–(9) with two budgets hold. Use
its $.003+o(1)$ variation bound on $0\le F\le1$, using
the largest cutoff for all occurrences at a repeated input.

### Averaging along the line

In the untilted independent model each tested off-line
harmonic satisfies (4). Add independently to $(x,y)$ a
uniform turn times $(v,-u)$. This preserves the harmonics
on the exceptional line and annihilates the others. By §4
the model expectation of $F$ changes by at most
$$
          2\cdot .0037+3\cdot .0041+o(1)=.0197+o(1),
$$
using the smoothed polynomial for both laws. After this
averaging the integral is a continuous test of $ux+vy$
alone, since shifts preserving that coordinate form exactly
the averaging subgroup by Bézout's identity.

In continuous tests the marginal law of $ux+vy$ consists
of a uniform part and an atom of mass at most
$1/1.85^2+o(1)$ at some arbitrary rotation, up to $o(1)$.
To see this, discard all positions with $uA'_j+vB'_j=0$.
The remaining labels have $Y_j<m^{499}$ by integrality
and there are only $O(B)$ of them. Reduce their prediction
cutoffs to $m^{506}$ at $o(1)$ mean cost by the independent
tail estimate of §4, now with amplitude at most $m^{499}$.
Taking this marginal retains the uniform residue law at
each prime. Apply the one-list law of Terminal §§2–3,6
as in [Adaptive Pair §6](paired-intact-adaptive-pair.md).
All exponents are at least $1.85-o(1)$.

The chosen column supplies at least **two** nonzero
coefficients. The earliest occupied position of the first
list with nonzero multiplier among $(2u,2v-u,-v)$ cannot
cancel and neither can the latest occupied position of
the last such list. These physical positions are distinct
since at least two multipliers are nonzero and the endpoints
$j_0,j_1$ are common. Their two miss probabilities are each
at most $1/1.85+o(1)$. This proves the marginal assertion,
also when the number of contributing labels grows, since
then Terminal gives a uniform law. Only finitely many
tested primitive lines are involved.

The uniform part gives Haar on the full torus after the
independent averaging and hence contributes at most $.7693$
per unit mass. The atom gives at most $.9036$ per unit
mass. If $v\ne0$ the averaged $x$ coordinate is uniform,
so even $.8532$ suffices by §2. For $v=0$ the $y$
coordinate is uniform at fixed $x$, giving $.9036$.
Together with the two errors this gives the true upper bound
$$
     .7693+\frac{.9036-.7693}{1.85^2}+.0197+.003+o(1)
                              <.8313+o(1).
$$
This completes (1) by taking a maximizer for each start.

## 7. The common adaptive weight

We use the construction of Adaptive Pair §§2–3 with an event
adapted to these three starts. Write
$\widehat g_i=\rho-\mathbb E_r c(A_i)$ as there, and
$$
       h_i(t)=a\widehat g_i(t)+b\widehat g_i(t+1)
                                  +d\widehat g_i(t+2).
$$
For the probability mixture $(\theta,1-\theta)$ of the two
coordinates write $h_{(\theta)}=\theta h_0+(1-\theta)h_1$.
Use the events
$$
       E_\theta=\{t:t+2\text{ is in the scan},
                            \quad h_{(\theta)}(t)>.2779\}.
$$
Take $t$ in the scan throughout.

### A mixed cosine inequality

Put $f(x)=a c(x)+b c(2x)+d c(4x)$ and $r_*=.209$.
If $\mathbb E c(x)\le r_*$, then for any fixed turn $\delta$
and any $1/2\le s\le1$,
$$
   \mathbb E[s f(x)+(1-s)f(x-\delta)]\le .44+.56 r_*=.55704.
$$
By affinity it suffices to use $s=1$ and $s=1/2$. The first
is immediate. For the second, set $w=\sin(2\pi x)$ and
$u=w^2$. We have
$$
 \begin{aligned}
  &\frac{f(x)+f(x-\delta)}2
              +.28(1+c(\delta))(r_*-c(x))\\
  &\quad\le .44+.28 r_*+.28 r_* c(\delta)
      +.28 w\sin(2\pi\delta)-u(.89-.60u)\\
  &\quad\le .44+.56 r_* .
 \end{aligned}
$$
Indeed use $c(2x)=1-2u$ and $c(4x)=1-8u(1-u)$, bounding
their counterparts at $x-\delta$ by one. For the second
inequality use Cauchy on the two $\delta$ terms and square.
It suffices that
$$
     (.89-.60u)(.56 r_*+u(.89-.60u))\ge .28^2.
$$
For $u\le1/4$ bound the first factor below by $.74$.
For $1/4\le u\le1$ use $.29$ and $u(.89-.60u)\ge.185$
by concavity. This proves the inequality on taking means.

### Using the events

Fix a mixture and a dominant reference $i$, with weight
$s\ge1/2$. As in Adaptive Pair §2 take
$x=D_L(t+2rh)-D_\infty(t+ih)$ and
$\delta=D_\infty(t+(1-i)h)-D_\infty(t+ih)$.
If $g_i(t)>.626$, then $\mathbb E_r c(x)<.209$ eventually
since $\rho<.834989$ and the replacement of the reference
costs $o(1)$. Ordinary doubling through two advances as
there gives
$$
 h_{(\theta)}(t)=\rho-\mathbb E_r[s f(x)+(1-s)f(x-\delta)]
                    +o(1)\ge \rho-.55704+o(1)>.2779.
$$
Thus the entire exceptional set for the dominant reference,
apart from the last two starts, is contained in $E_\theta$.
The charging proof of Adaptive Pair (4) now gives the same
estimate $\bar H_0\ll\overline{\mathbf1_{E_\theta}}+\mathcal B$,
with the last two starts charged to the endpoint term.

Use its §3 convex hull argument with internal coefficient
$\gamma=1.521$ and crossing $p_0=.1823$. The inequalities
$(5.13-\gamma)p_0>.6575$ and
$.2779-\gamma p_0-.0001>.0005$ suffice with the original
multiplier $4000C$. With $B_t$ the resulting boost masses
and $\lambda$ the taper, the new weight is
$$
   \omega(t)=1+a B_t+
     b\frac{\lambda(t-1)}{\lambda(t)}B_{t-1}+
     d\frac{\lambda(t-2)}{\lambda(t)}B_{t-2},
$$
omitting terms from outside the scan. This is bounded
and $\bar\omega=1+\bar B$. Reindexing in each coordinate
as in Adaptive Pair §3 gives the first part of (2) with
coefficient $1.521$. The same proof there gives the
normalization and endpoint variants by the slack to $1.52$.

For every family use (1) on each such boost. The unboosted
tapered mean of $M_{\mathcal K}$ is also below $.832$ for
large $X$, by averaging (1) and translating the taper by
one and two, since normalized endpoint mass and taper
variation are $o(1)$ and the bounds have uniform slack.
This proves the second part of (2). No choice among the
families is needed for the construction of $\omega$.

## 8. Endpoint conditions down to the last slot

The same estimates (1) and (2), with the **same weight**,
hold for a larger collection of families. Allow arbitrary
integer changes throughout $1\le j\le L$, including all the
slots with $c_j<1.85$. Keep the budget of §1. In addition,
at up to $\lfloor\exp(B^{1/4})\rfloor$ addresses per trial
the coefficients $k_{\alpha,j}$ may be real, with the same
budget for $|\ell_{\alpha,j}|>m^{500}$ as at integer entries.
References and omissions stay unchanged.

Specify blocks $[a,b]\subset[1,L]$ on any columns, including
singleton blocks. On the same column leave at least two
intervening slots between successive blocks. For each block
fix a real bound $D\ge0$ and impose on that column
$$
                 |\ell_j|\le D
                \quad(j=a-2,a-1,b+1,b+2)
$$
with missing positions treated as zero. Column subscripts
are suppressed. Write $U=\min(|\ell_a|,|\ell_b|)$ on a
given trial. Count a block if $U\ge Y_L$ and $U\ge BD$.
The only other requirement on a trial is
$$
             \prod_{\text{counted blocks}}\frac{\ln U}{B}
                              \ \ge\ 1.85 .                     \tag{5}
$$
Use all such trials in $M_{\mathcal K}$. The counted blocks,
endpoints with nonzero coefficients and magnitudes can vary
independently at the three starts. As usual take a nonempty
family. With real entries use a supremum and approach it
to arbitrary precision at each start.

Here are examples with integer changes.

* Use a singleton on all four columns at a common slot with
  $c_j\ge1.167$, requiring all four inputs there to be changed
  and the two slots on either side unchanged. This works
  since $1.167^4>1.85$. One may also fix the first and last
  occupied positions in each of the four columns, with each
  last position at $c_j\ge1.167$.
* At the last slot alone require $|k_L|\ge m^{1/6}$ on each
  column, with $|k_{L-2}|,|k_{L-1}|\le m^{1/7}$. Take
  $D=4m^{1/7}Y_L$. The endpoint ratio exceeds $B$ eventually
  and $(7/6)^4>1.85$. All slots can carry changes.
* On each column specify singletons separated by at least
  two intervening slots and take $D=0$. Any choice of
  $\lceil.616\sqrt B\rceil$ or more of these positions per
  column with nonzero coefficients suffices even using only
  $c_L\ge1+1/(4\sqrt B)$, since $.616>\ln(1.85)$. Such
  choices fit within $O(\sqrt B)$ slots of the right endpoint.

The proof continues to use (3), now allowing the physical
positions to extend through $L+2$. Dropping the two entering
terms from the original list costs $o(1)$ even if other
contributions at those inputs remain. The large-harmonic
proof of §§4–5 and the budget reduction of §6 are unchanged.
Indeed the count of addresses stays $O(\sqrt m)$ by §4
for the integers, plus at most $\exp(B^{1/4})$ per trial.
The remaining work concerns projections to one or both
increments with coefficient magnitudes at most $m^{500}$.

### A supply of independent shifts

In a small projection discard labels with zero projected
vector. At positions with no contributing real entry the
remaining coefficient magnitudes are at least $Y_j$ whenever
nonzero. Hence at most $O(B+\exp(B^{1/4}))$ labels remain,
including all exceptions. Use the prediction through
$m^{506}$ as in §§3,6. The independent residue law still
transfers with $o(1)$ error to the actual rows when both
increments are small, since the proof of Terminal §2 needs
only a sum of logarithms of cutoffs $o(m)$ and $o(\sqrt m)$
labels in this application. In the exceptional case of §6
use only the one-dimensional marginal of the untilted
independent law. As there, the higher cutoff can be reduced
to $m^{506}$ by the tail bound of §4 after forming the
projection.

At each time select just enough counted blocks to meet
(5). This uses only $O(\sqrt B)$ blocks since
$\ln c_L\gg1/\sqrt B$. We will designate $O(\sqrt B)$
distinct labels from these blocks in §9. At each such
label the relevant $U$ satisfies $Y_L\le U\le2m^{500}$.
Use a flag of a hit by at least one prime in
$$
           m\exp(B^{1/3})<q\le U\exp(-B^{1/3}),
$$
excluding the deterministic step prime. Free all these
candidate hits as Bernoulli variables of means $1/q$,
independent of one another and all other reports.
This costs $o(1)$ in variation. Per pair of labels the
collision primes above the lower cutoff have reciprocal
mass $O(\exp(-B^{1/3}))$ by the $O(m)$ logarithm of their
nonzero difference. Sum over $O(\exp(2B^{1/4}))$ pairs.
The remaining cost for disjoint classes is
$O(\exp(2B^{1/4})\sum_{q>m}q^{-2})=o(1)$ by comparing
simultaneous hits, single hits and no hits.
By Mertens the inactivity probability at this label is
$$
                 B/\ln U+O(B^{-2/3}),
$$
with total error $o(1)$ on the designated labels.

### Erasing one prime per active class

Partition the designated labels into a bounded number of
classes. A class is active if one of its flags is active.
Condition on the flags. At the first active label in each
active class mark one of its candidate hits uniformly.
Reveal all reports except these marked prime identities.
The conditional probabilities of a marked prime are
proportional to $1/(q-1)$ on its candidate interval
excluding other revealed hits at the same label. Indeed
the selection probability within a label is constant
under any such replacement. The draws are independent
over the active classes. By Mertens and Markov there
are at most $m^{1/4}$ hits in the reports except on
an event of probability $o(1)$. Excluding this many
primes has negligible relative cost, since the candidate
interval has reciprocal mass $\gg1/\sqrt B$.

Consider any fixed integer harmonic of the projected turn
or turns. Suppose the absolute value of its combined
coefficient of $V(n)/X$ at one such label is
$\gg U\exp(-B^{1/3}/2)$. The harmonic turn then depends
on the erased prime by a constant plus $\Lambda/q$ with
$$
     U\exp(-B^{1/3}/2)/B \ll |\Lambda|\ll m^{500},
$$
since the residual Euler product is $\gg1/B$ by Mertens.
Its conditional character mean in that prime is $o(1)$.
Indeed take full dyadic pieces $[Q,2Q]$ within the
candidate interval. Incomplete end pieces have relative
mass $O(B^{-1/2})$. Where $|\Lambda|\ge Q^{1.1}$ use
[Carry Density Lemma 1](carry-density.md) and partial
summation as in §4. On a remaining piece the variable
$z=|\Lambda|/q$ has minimum $\gg\exp(B^{1/3}/2)/B$.
For any fixed positive integer $K$, divide each full
unit period in $z$ into $K$ equal intervals. Their
prime intervals have lengths $\gg_K Q^{.9}$.

By [Thorner–Zaman (3.2)](https://arxiv.org/pdf/2108.10878v2#page=7)
at a sufficiently large fixed power of two, summing
over odd classes, the prime weight on each such interval
is
$$
         (1+o(1))\int_{\rm interval}
                    \frac{dz}{z\ln(|\Lambda|/z)}.
$$
The relative error is uniform, and the density varies
by a factor $1+o(1)$ over a period. The two end periods
have negligible total mass compared to the whole piece
by enclosing in complete periods. Thus $z$ modulo one
approaches uniformity, first taking $X\to\infty$ and
then $K\to\infty$. This proves the character estimate.

These estimates are uniform in the other reports outside
the negligible event above. Thus we may pass to subsequences
with convergent laws of the shifts from the marked primes,
holding the rest of the reports fixed. In each limit the
class shifts are independent and have the uniformity
properties proved by the character estimates. The angular
bounds below therefore hold up to $o(1)$ uniformly before
reintegrating the reports.

## 9. Applying the endpoint conditions

### The exceptional line of §6

In the projection with $W(u,v)<m^{499}$ take $s_0,s_1$
to be the first and last indices of nonzero multipliers
among $(2u,2v-u,-v)$, indexed from zero. We have $s_0<s_1$.
Designate the physical position $a+s_0$ from each selected
block of time $s_0$, and $b+s_1$ from each selected block
of time $s_1$. These positions are distinct because
different blocks in the same column have disjoint
expansions $[a,b+2]$, and $a+s_0<b+s_1$ in the same block.

At each such label the combined coefficient has magnitude
at least $U/2$ eventually. The designated endpoint contributes
at least $U$ in absolute value. Every other nonzero term
uses a neighboring slot with magnitude at most $D\le U/B$
and a fixed multiplier. In particular $U\le2m^{499}$.
Use one class for all designated labels. Its probability
of inactivity is at most $1/1.85^2+o(1)$ by (5) at the
two times. Conditional on activity, $ux+vy$ is uniform
in the limit by §8. In the inactive case use $.9036$ as
in §6 regardless of the remaining law. This gives the
same bound as in §6.

### The two small increments of §3

From the blocks selected at time zero designate the positions
$a$, and from those at time two designate $b+2$. From
those at time one take $a+1,b+1$, counting a repeat once.
All these labels are distinct as before. We assign them to
four classes with the following properties in the limit
when active.

* Class $X$ supplies uniform $x$ independently of $y$.
* Class $Y$ supplies uniform $y$ independently of $x$.
* Class $Z$ supplies both uniform marginals, without any
  requirement of independence.
* Class $S$ supplies uniform $x$ independently of $2x+y$.

The contributions here refer to the marked prime of each
class. Only the designated labels are used to define flags.

At a time-zero position $a$ the magnitude of $A'_a$ is
at least $U/2$ and $B'_a=O(U/B)$ by (3) and the neighboring
bounds. Every fixed joint harmonic involving $x$ therefore
has combined coefficient of magnitude $\gg U$. All such
characters have zero limiting mean by §8, proving the
assertion for class $X$ by Fourier uniqueness. In the same
way the time-two positions $b+2$ belong to $Y$.

For a singleton at time one the middle position $j=a+1$
has $|A'_j|\ge U/2$ and $2A'_j+B'_j=O(U/B)$, since only
neighboring inputs remain in this last combination.
Thus use class $S$ by the same character test in the
coordinates $x,2x+y$. For a nonsingleton, the coefficient
of $y$ at $a+1$ and that of $x$ at $b+1$ each have
magnitude at least $U/2$. Call this the primary coordinate
at that label. If the other coefficient has magnitude at
least $U\exp(-B^{1/3}/2)$, take class $Z$ by the individual
character tests of §8. Otherwise every fixed joint harmonic
involving the primary coordinate has coefficient of magnitude
$\gg U$, so take the class $Y$ or $X$ of that coordinate.
In all cases $U\le 2m^{500}$ as required.

### Averaging over the four flags

Write
$$
   h_*=.7693,\quad x_0=.818,\quad y_0=.9036,\quad
              z_0=.8532,\quad s_0=.780 .
$$
On activation of $X$ or $Y$ together with any other class,
use the full uniform bound $h_*$ as in §3. With one active
class use $x_0,y_0,z_0,s_0$ respectively, conditioning on
the secondary coordinate if needed. With both $Z,S$ active
and the other two inactive still use $s_0$, by averaging
$S$ with $2x+y$ and all other contributions fixed.
Use one if no class is active. These bounds decrease upon
additional activations. Thus for the upper bound we can
weaken the exponents $(\ln U)/B$ to equality of (5) separately
at each of the three times, decreasing them only down to
one. Use the resulting reciprocal exponents as inactivity
probabilities at the individual labels up to the summably
small errors in §8.

Put $p=1/1.85$. Give each selected block weight equal to
the logarithm of its adjusted exponent divided by $\ln(1.85)$,
totaling one at each time. The outer sets from times zero
and two contribute total weight one in $X$ and one in $Y$.
At time one write $t$ for the weight of nonsingletons.
Of their $a+1$ labels let a fraction $j$ by weight belong
to $Y$, the rest to $Z$. Of their $b+1$ labels let a
fraction $i$ belong to $X$, the rest to $Z$. If $t=0$
use $i=j=0$. Singletons there supply $S$. Thus the four
classes have independent inactivity probabilities
$$
              p^{1+it},\quad p^{1+jt},\quad
                    p^{(2-i-j)t},\quad p^{1-t}.
$$
Summing the cases above gives the upper bound in the limit
$$
 \begin{aligned}
   h_*+(1-x_0-y_0-z_0+2h_*)p^{3+t}
    &+(x_0-h_*)p^{2+(1-i)t}+(y_0-h_*)p^{2+(1-j)t}\\
    &+(s_0-h_*)p^{2+(i+j)t}+(z_0-s_0)p^{3+(i+j-1)t}.
 \end{aligned}
$$
At fixed $t$ this is convex in $i,j$, so take the four
vertices. At each vertex it is convex also in $t$.
Indeed the only negative coefficient is $-.0362$ at
$p^{3+t}$. For $i=j=1$ it is absorbed by $z_0-s_0=.0732$
on the same exponent. Otherwise at least one of
$x_0-h_*,y_0-h_*$ multiplies $p^{2+t}$ and exceeds $.0362$.
Thus take $t=0$ or $1$, giving exactly the five cases
already verified in §3. This proves (1) for the enlarged
families and hence also (2) by §7.
