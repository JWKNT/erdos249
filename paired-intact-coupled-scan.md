# Signed means at multiple step primes with a Hankel loss

At any legal gap, at most one legal step prime can give a
signed mean at least $.847372$ at either reference. The
estimate also contains two finite terms. The first charges
disagreement of the two ends when both omissions nearly
vanish. The second measures the error of fitting low rank
to the intact rows.

The argument combines the six doublings and three triangles
of [Scan cap](paired-intact-scan-cap.md) with the rectangle of
[Two primes](paired-intact-two-primes.md). Separating out
the alternating part of the means costs less than controlling
their total variation along the step. The two calculations
fit together because the six doublings charge the variation
**within** each part of a rectangle partition, leaving the
variation **between** the parts available. The same projection
gives a further contribution from the Hankel approximation error.

## 1. Statements

Use [Two primes §1](paired-intact-two-primes.md#1-statement)
with the same strict gap $G$, $N=\lfloor X^{.8}\rfloor$,
$h_0=2\Pi$ and arbitrary legal steps $h=\ell h_0$ at primes
$m^3\le\ell\le 2m^3$. Write $p=\rho=\exp(-1/(8\ln2))$ and
$q=1-p$. Take a common interval $I$ of physical starts in
the scan with $N\max h=o(|I|)$. All row averages are uniform
over $N\le r<2N$. In the notation there put
$$
 \begin{aligned}
  A_i(t,r)&=D_L^h(t+2rh)-D_m^h(t+ih),\\
  C_{\ell,i}&=\Re\mathbb E_{t,r}e(A_i(t,r)),\\
  S_\ell&=\mathbb E_t s(e(A_i(t,\cdot)))^2 .
 \end{aligned}
$$
Here $s$ is the [Hankel statistic](paired-intact-hankel.md#1-statement)
with any fixed $0<\sigma<.00001$. Changing $i$ multiplies the
list by a constant unit and leaves $S_\ell$ unchanged.
Also take $H_{\ell,i}$ from
[Sharp shifts §1](paired-intact-sharp-shifts.md#1-statement).
Thus if $s=t+ih$, $s'=t+2rh$ and
$b_*(s)=\mathbf1_{\{\|D_m^h(s)-D_L^h(s)\|\le(\ln m)^{-1/2}\}}$,
then
$$
 H_{\ell,i}=p^{-2}\mathbb E_{t,r}
 b_*(s)b_*(s')\big[1-\Re e(D_m^h(s')-D_m^h(s))\big].
$$

For any probability weights on $(\ell,i)$ denote the weighted
quantities by $C,S,H$. Let $b$ be the largest marginal
weight of any one step prime. For all sufficiently large scales
$$
 \boxed{\displaystyle C+.026(1-S)+cH<.847372}                   \tag{1}
$$
in each of the following cases.

| Condition | $c$ |
|---|---:|
| $b\le .50$, either reference at every prime | $.40$ |
| $b\le .79$, either reference at every prime | $.02$ |
| At every prime the conditional weight of reference one is at most $.87$ | $.675$ |

In the last case one prime suffices. In each of the first two
cases it suffices to prove the assertion for pairs of primes
with each prime having weight at most the given limit.
Indeed the extreme points of the simplex with every coordinate
bounded by $b_0\in\{.50,.79\}$ have two nonzero entries,
$b_0,1-b_0$, by transferring mass between any two interior
coordinates. The conditional reference probabilities at each
prime are mixtures of the two choices. Uniformity in the
pair and reference choices yields (1) for the entire mixture.

The estimates keep the original weights on the rows, both
lengths and the odd pairing. They do not contradict the
rationality prediction $C=p+o(1)$, $S=1+o(1)$, $H=o(1)$.

## 2. The common progression

Use the setup of [Two primes §§2–3](paired-intact-two-primes.md#2-a-common-progression-and-its-local-laws).
For one prime one may adjoin a second legal step of zero weight.
With primes $\ell_1,\ell_2$ use the common translation
$$
    2j\ell_1\ell_2 h_0,\qquad 0\le j<J=\lfloor N/m^{10}\rfloor
$$
in the empirical law at each base. This length allows a partition
into few pieces in §3. All smoothing conclusions there persist.
Indeed the relative row shift on step $\ell_a$ is at most
$J\ell_{3-a}=o(N)$, and physical translations are $o(|I|)$.
The prime collisions, rounding in the residue expansion and
the entering term have the same bounds since $J\ge\sqrt N$.
When passing to subsequential weak limits take the translated
laws on each fixed patch, jointly at the base and both
neighboring bases at relative displacements
$\pm(2r-i)h$. They are stationary under fixed lattice
translations and simultaneous squaring as in that proof.

For each directed edge in direction $h$ the two units are
$$
    A=e(D_L^h(s)),\qquad B=e(D_\infty^h(s)),\qquad Z=A/B .
$$
In almost every limiting local law $Z$ has law
$p\delta_1+q\,\mathrm{Haar}$. Write $m_e$ for the common
conditional mean of the two units on $Z=1$ and $T_e=(a,b')$
for their two means on $Z\ne1$. Use
$$
 \begin{aligned}
 x&=|a|,\quad y=|b'|,\quad f=x-y,\quad u=\min(x,y),\quad v=\max(x,y),\\
 D&=1-\mathbb E(x^2+y^2),\quad
 W=1-\mathbb E|m_e|^2,\quad \Delta=\mathbb E(x_+-y)^2 .
 \end{aligned}
$$
The subscript $+$ denotes the neighboring base in the
positive direction. In these expectations include the weights
on primes and references. We use the same letters for limits
of $H,C,S$. The shrinking cutoff defining $H$ selects the
atom by the argument of [Sharp shifts §2](paired-intact-sharp-shifts.md#2-the-atom-and-its-two-neighbors),
which applies on our progression by the same proof of the
omission law for $O(\ln m)$ harmonics. Indeed the only extra
stride prime contributes $O(X2^{-L}(\ln m)/m^3)=o(1)$.
Thus $H=1-\Re\mathbb E m_{e,+}\bar m_e\ge W$.

Expanding the product of the local means at the two ends
and rotating the two mixed terms separately as in
[Scan cap](paired-intact-scan-cap.md), we have
$$
  C+p^2 H\le (1+p^2)/2+.0036pq-\tfrac12 q^2(D+\Delta).          \tag{2}
$$
In detail the two mixed products divided by $pq$ have
combined real part $\Re\mathbb E(a\bar m_{e,-}+b'\bar m_{e,+})$.
Sample the central pair from $Z\ne1$ and rotate the units
by conjugates of independent draws at the two neighboring
atoms, conditional on the three laws. Their ratio is Haar
and their joint law is stationary under squaring, giving
$1.0036$ by [Haar cap](paired-intact-haar-cap.md).
The remaining product on the two nonatom components contributes
at most $q^2\mathbb E x_+y=q^2(1-D-\Delta)/2$. This gives (2).

## 3. Six squarings within the rectangle events

For a pair of steps use the five parts of $Z\ne1$ from
[Two primes §3](paired-intact-two-primes.md#3-splitting-the-haar-part-by-the-active-vertex).
There are two choices of detour at each endpoint of the edge.
Each event has unconditional mass $m_*/2$ with
$m_*=2(1-p^{1/4})p^{11/4}>.05369$, the four events are
disjoint and the last part contains the remainder. They
use the raw single-site omissions on a fixed patch and
independent thinning coins. The threshold for each thinning
can depend on the local law. On every part $Z$ is Haar and
the decomposition commutes with squaring. In the single-prime
case use just one part. Use $w_l$ for the weights conditional
on $Z\ne1$, $T_{e,l}$ for the two corresponding means and
$$
             F=\mathbb E\sum_l w_l\|T_{e,l}-T_e\|_2^2 .
$$

Write $\mathcal F(u,v)$ for the seven-row maximum of
[Scan cap §3](paired-intact-scan-cap.md), namely
$\max_{M,c}c(u-M(1-v))_+^2$. We claim
$$
       q(\mathbb E\mathcal F(u,v)+F)
                      \le q D-(1-S)+pW .                     \tag{3}
$$

First we give the needed lower bound on $S$. In the common
progression law include all the raw omissions $o$ of
[Two primes §2](paired-intact-two-primes.md#2-a-common-progression-and-its-local-laws)
on a fixed patch large enough to contain every event in the
edge partition. Let $\mathcal O$ be the information of these
raw omissions inside that law. Then
$$
        \mathbb E\,\big\|\mathbb E_{\rm loc}
                       [A^{64}\mid\mathcal O]\big\|_2^2\le S .  \tag{4}
$$
The outer average is over the laws, including their bases
and directions. Independent thinning variables may be adjoined
to $\mathcal O$ without changing the conditional mean.

To prove (4) first translate the start for the matrix in
$S$ by six ordinary positions, which has negligible endpoint
cost. Its list, after removing the constant reference rotation,
differs from the row of $A^{64}$ by $o(1)$ in mean squared
norm, by the entering estimate on six shifts. The same holds
in squared Frobenius norm by the bounded row weights.
For step $\ell_a h_0$ partition the rows by residue modulo
$\ell_{3-a}$ and split each residue into consecutive pieces
of $J$ rows within that residue. The incomplete pieces have
mass $o(1)$, and there are $O(m^{10})$ full pieces. Each
piece has precisely the common progression law at its first
physical argument.

On each full piece independently choose a test $b$ from a
fixed finite set of trigonometric polynomials in the raw
omissions, including zero. Set the test to zero on incomplete
pieces. The resulting list $b_{\rm test}$ has a Hankel approximation
of rank $X^{o(1)}$ to $o(1)$ in Frobenius norm, uniformly in
the choices. Here are details for the growing number of masks.

* Each fixed polynomial has the approximation by row
  exponentials of [Hankel §4](paired-intact-hankel.md#4-converting-concentration-into-intact-signed-gain).
  Use one joint record for all the raw sites on the patch,
  predicting each bounded polynomial before the record
  expansion. There are $O(\ln m)$ omitted slots needed at
  each of finitely many sites, plus a geometric tail. The
  [record argument](paired-intact-slot-rank.md) applies to
  this union of affine inputs with the same $X^{o(1)}$ cost.
  In particular the prediction uses the original row stride
  $2h$, with the other site offsets fixed. Each argument has
  constant $F_P$ on the rows, and its relative drift $O(Nh/X)$
  times $X2^{-L}$ tends to zero. Divisibilities up to $m^5$
  suffice since the larger prime reciprocals sum to $O(m^{-4})$
  at each argument. No separation of the raw labels is
  needed for the record expansion.
* A residue mask is a sum of $\ell_{3-a}$ exponentials.
  In each fixed residue an interval mask can be applied
  on the matrix columns, replacing the row index $N+u'+v'$
  by $N+v'$ in its interval condition. The total fraction
  of entries that can change is $O(m^{10} X^{-\sigma})=o(1)$
  by the matrix dimensions. Make this replacement first
  on the bounded lists. The resulting piece masks remain
  disjoint, with the residue tested on the original row
  index. Thus replacing the finitely many polynomial lists
  by their approximants costs at most the sum of their
  squared errors in squared Frobenius norm. Column masks
  preserve rank and the number of pieces and residue
  frequencies still costs $X^{o(1)}$.

For every such test we have in start average
$$
   \mathbb E_{t,r}\big(2\Re(A^{64}\overline{b_{\rm test}})-|b_{\rm test}|^2\big)
                     \le S+o(1).
$$
Indeed for the actual matrix and any rank at most $K$ test
matrix the analogous expression is bounded by its top-$K$
squared norm, by the characterization via approximation
error. Passing to row averages costs $o(1)$ since the true
lists are bounded and the row weights differ from uniform
in total variation by $o(1)$. Choose the maximizing polynomial
on every piece. Translating its base back by $O(Nh)$ costs
$o(1)$ after averaging over pieces. The maximum of the finitely
many test integrals is continuous on laws. Pass to the limit,
then increase the polynomial sets through all rational complex
coefficients. Density and monotone convergence give (4).

On the atom in (4) use the constant test, contributing
$p(1-W)$ after averaging by stationarity. On each of the
other parts project onto $1,Z^{64}$ and the twelve additional
powers of $Z$ in the six-squaring argument of Scan cap §3.
For clarity, let $R=A$ or $B$ on this part, according to
which mean is larger in modulus, and orient the ratio
$Z'$ so the other unit is $R Z'$. At depth $j=1,\ldots,6$
the two terms in that argument are the squared moduli of
the part means of $R^{2^j} Z'^{\pm1}$. Evaluate them
at time $6-j$, using the ordering at that time. They now
test $A^{64}$ against powers with indices
$\pm2^{6-j}$ or $64\pm2^{6-j}$, since $B=A\bar Z$.
They are distinct by their two-adic valuations and avoid
$0,64$. All the tests are available in $\mathcal O$ with
the thinning variables. Bessel applies within each part,
where $Z$ is Haar.

By stationarity their expected sum is the original six-depth
sum. The polynomial estimates in Scan cap §3 bound that sum
below by the seven-row maximum on the means of the part.
This maximum is convex in the two complex means since each
$M\ge1$ and $u+Mv=\max(x+My,Mx+y)$. Jensen therefore gives
at least $\mathbb E\mathcal F(u,v)$ after averaging the parts.
The two other powers contribute
$\mathbb E\sum_l w_l\|T_{e,l}\|^2=1-D+F$ on the nonatom
component. Thus (4) gives
$$
       S\ge p(1-W)+q(1-D+F+\mathbb E\mathcal F(u,v)),
$$
proving (3).

## 4. Projecting the alternating part

This section applies to the pair of steps. In each direction
let
$$
       P_R f(t)=R^{-1}\sum_{n=0}^{R-1}(-1)^nf(t+nh).
$$
Use the limiting patch laws from §2 with their translation
invariance. Write $W_*$ for $W$ with equal direction weights.
For $\lambda=1.16$, $\mu=2.92$ we have
$$
 \limsup_{R\to\infty}\mathbb E |P_R f|^2
   \le\lambda(q/m_*-1)F
      +\mu\frac{3.2p}{m_*(1-m_*/p)}W_* .                      \tag{5}
$$

For edge $e$ write $f_{e,l}$ for the difference of the
two mean moduli on part $l$. Let $u_e^-,u_e^+$ be the
averages of the two event values at the tail and head
respectively. Put $R_e=|f_e-(u_e^-+u_e^+)/2|$. Then
$$
           R_e^2\le (q/m_*-1)
                         \sum_l w_l\|T_{e,l}-T_e\|^2 .
$$
Indeed the four event parts have relative mass
$\gamma=2m_*/q$. If the signed difference is nonnegative,
bound the loss in the first modulus by the distance to
the event-union mean. Its square costs at most
$(1-\gamma)/\gamma$ times the first coordinate's contribution
to the variance, by averaging over the union and its
complement. The gain in the second modulus is at most
the mean distance on the four events, with square bounded
by $1/\gamma$ times the second contribution. Apply Cauchy,
or interchange coordinates for a negative difference.

At vertex $t$ on a line of step $h$, average the two incident
endpoint values there, obtaining $V(t,h)$. Write
$$
 E_e=f_e-\tfrac12(V(t,h)+V(t+h,h)).
$$
Then $|E_e|\le2$ and $|E_e|\le R_e+H_e$, where $H_e$ is
one quarter the sum over both endpoints of the absolute
difference between the two incident endpoint values.
Consequently $E_e^2\le\lambda R_e^2+\mu H_e$, since
$\mu\ge4(\lambda-\sqrt{\lambda(\lambda-1)})$ as in
[Two primes (6a)](paired-intact-two-primes.md#4-variation-between-consecutive-edges).

At a vertex use the same sign at both incident edges, then
average over signs. The two events for the common sign are
identical. The detour estimates of Two primes §4 give
$$
              \mathbb E H_e
                       \le\frac{3.2p}{m_*(1-m_*/p)}W_* .
$$
In detail, the absolute difference at a vertex is at most
the sign average of the corresponding same-event differences.
For a fixed sign each is bounded by twice the sum of the four
conditional chord errors of the detour as in (8) there.
On translating each detour edge back to a common base
the eight terms over both signs form four pairs, two pairs
in each direction. The two events in a pair are disjoint
within that detour atom, with combined unconditional mass
$m_*$. Use the exact factor $p/(2(1-m_*/p))$ there in place
of $.535p$. The chord estimate in that proof gives $1.6$
times the corresponding atom variance. The ratio of sign
weight to event mass is $1/m_*$. The two endpoint weights
$1/4$ sum to $1/2$, canceling the factor two. This yields
the displayed coefficient. Finally $|V|\le1$ and the alternating
sum of the two translated vertex terms telescopes, so
$\|P_R f\|_2\le\|E_e\|_2+1/R$. This proves (5).

## 5. Choosing the parities of the three triangles

Use the constants in [Scan cap §§4–5](paired-intact-scan-cap.md),
$$
   L_0=.398,\quad k=.25485,\quad H'=5.2,\quad B'=1.04,\quad
                          z=1.05025,\qquad h'=.11855 .
$$
We need
$$
 \Delta+\delta\limsup_{R\to\infty}\mathbb E |P_R f|^2
   \ge\mathbb E\big[k f^2-L_0(x+y-z)^2
              -H'(B'|f|-1)_+^2\big]-h'.                       \tag{6}
$$
Use $\delta=.13$ for a pair with arbitrary fixed reference
at each step, and $\delta=0$ for a single prime with
reference-one weight $.87$ or zero.

Work first on the finite cyclic scan. Continuous cutoffs
to define the two moduli $x,y$ and clipping to $[0,1]$ pass
to the limits as in [Two primes §5](paired-intact-two-primes.md#5-directed-shifts-and-four-successive-doublings).
Use any fixed $R$ in the pair case. Take the three triples
$(\sigma,d,c)$ of Scan cap
$$
 (+1,.42,.07505),\quad(-1,1.25,.03004),\quad(-1,1.07,.01346).
$$
For each triple let $j$ be uniform among integers in
$[(d-.055)N,(d+.055)N]$ and $l$ an independent fair bit.
Apply $\sigma(ab+bc)-ac\le1$ to three values in $[-1,1]$
at the successive spacings $2j+\epsilon_1$ and
$2(j+l)+\epsilon_2$ in units of $h$. Here is the parity choice.

* For reference zero alone take $\epsilon_1=\epsilon_2=0$.
* For reference one alone, or reference-one probability $.87$,
  take $(\epsilon_1,\epsilon_2)=(0,1)$, except that at
  $d=1.25$ replace this choice by $(1,1)$ with probability
  $.527$, independently.

With $\theta$ the Fourier angle per step, let $T_N$ be the
sum weighted by $c$ of the average of $\sigma$ times the sum
of the two spacing cosines minus the cosine of their combined
spacing. By Parseval, for $\eta$ equal to $B'f$ clipped
to $[-1,1]$, the sum of $T_N|\widehat\eta|^2$ is at most
$h'$. Use the inequality at each frequency
$$
   k|a|^2-T_N|b|^2-H'|b-B'a|^2\le
             \mathcal A(T_N)|a|^2,\quad
   \mathcal A(V)=k-\frac{B'^2 V}{1+V/H'}
$$
on $\widehat f,\widehat\eta$. Thus it suffices that the
quadratic form for $\Delta+L_0\mathbb E(x+y-z)^2$ dominates
the multiplier
$$
     a_N=\mathcal A(T_N)
             -\delta\left|R^{-1}\sum_{n<R}(-1)^n e^{\mathrm i n\theta}\right|^2
$$
on $f$, up to $o(1)$. With
$K=\mathbb E_{r,i}\exp(\mathrm i(2r-i)\theta)$ the determinant
condition as in Scan cap is
$$
       (1-2a_N)(1+2L_0)+2(a_N+L_0)\Re K-|K|^2\ge-o(1).        \tag{7}
$$

When $N|\sin\theta|\to\infty$, both $K$ and $T_N$ tend
to zero by geometric summation. The fair bit cancels the
possible extra resonance of the combined spacing at
$\theta=\pi/2\bmod\pi$. In all other cases pass to a
subsequence on which $\theta=j'\pi+t/(2N)+o(1/N)$ with
fixed integer $j'$. Write
$$
 \begin{gathered}
    \mathrm{sinc}(y)=\sin(y)/y,\qquad \mathrm{sinc}(0)=1,\\
    C_d=\cos(dt)\mathrm{sinc}(.055t),\qquad
    E_d=\cos(2dt)\mathrm{sinc}(.11t),\\
    T=\sum c(2\sigma C_d-E_d),\qquad
    U=\sum_{d\ne1.25}c E_d+
                   .03004(1.054C_{1.25}-.054E_{1.25}).
 \end{gathered}
$$
Then $K$ tends to $m'e^{1.5\mathrm i t}\mathrm{sinc}(t/2)$.
At an even $j'$ the multiplier $T_N$ tends to $T$.
At an odd $j'$ it tends to $T$ for reference zero alone
and to $U$ for the other parity choice. Indeed the opposite
parities cancel the first two terms and reverse the sign of
the combined cosine. On the $(1,1)$ branch the first two
terms have positive signs at $d=1.25$.

At an odd $j'$ the alternating projection has limiting modulus
one for fixed $R$. It suffices to check (7) with the limiting
$K$ and $a_N$ replaced by $\mathcal A(V)-\delta'$ in three
cases $(m',V,\delta')$,
$$
             (1,T,0),\qquad (-1,U,.13),\qquad (-.74,U,0).
$$
An unneeded projection contribution can always be dropped
since the determinant is nonincreasing in $a_N$.
These checks prove (6) by compactness and Parseval, then
taking $R$ to infinity.

### Checking the multipliers

Run the [rational checker](experiments/paired_intact_coupled_scan.py)
from the repository root with assertions enabled.

    python3 -B experiments/paired_intact_coupled_scan.py

The same constants for the mesh in Scan cap apply. Both $T,U$
have modulus at most $3h'$, and their first and second derivatives
have modulus at most $.335,.455$ by bounding the two spacing
cosines and their sum individually. For $|t|\ge40$ both
multipliers have modulus at most $2.5h'/(40\cdot.055)<.135$,
so $\mathcal A<.406$ and $|K|\le .05$ suffice.
On $0\le t\le40$ the check tests (7) above $.00027$ at
spacing $.01$. For $V=T,U$ the bounds on $\mathcal A(V)$
and its first and second derivatives are $.68,.419,.64$.
Subtracting $\delta'$ does not change these bounds, since
$\mathcal A(V)>-.2$. Using the bounds $1.5,7/3$ on the
first two derivatives of $\Re K$ and $1/6$ on the second
derivative of $|K|^2$ gives 12 for the absolute second derivative
of the determinant. The interpolation cost is at most $.00015$.

For the trigonometric checks the arguments before six doublings
have absolute value at most $60/64$. Truncate cosine and
sinc through degree 22, with error at most $1/24!$.
At each doubling the new maximum error is at most five times
the preceding one plus $10^{-15}$ for rounding down.
Thus the final errors are below $10^{-10}$, and substitution
in the determinant costs less than $10^{-7}$.

## 6. Combining the estimates

The local inequality of Scan cap §5 is
$$
   .6846(1-u^2-v^2)+Y\mathcal F(u,v)+k f^2
        -L_0(x+y-z)^2-H'(B'|f|-1)_+^2>.24542,\quad Y=.3154 .
$$
Use (3) and (6) in its expectation to obtain
$$
 D+\Delta\ge .24542-h'
    +Y\big(F+(1-S-pW)/q\big)
    -\delta\limsup_{R\to\infty}\mathbb E |P_R f|^2 .
$$
For a pair use (5). The cost on $F$ is at most
$.13\lambda(q/m_*-1)<Y$, and the cost on $W_*$ is at most
$$
             c_W=\frac{.13\mu\cdot3.2p}{.05369(1-.05369/p)} .
$$
If $b_1$ is the smaller prime weight then $W_*\le W/(2b_1)$.
As $W\le H$, (2) gives
$$
 C+\tfrac12 Yq(1-S)
      +\left(p^2-\tfrac12 Ypq-\frac{c_W q^2}{4b_1}\right)H
 \le (1+p^2)/2+.0036pq-\tfrac12q^2(.24542-h') .
$$
For a single prime omit the term involving $c_W$.
The verifier checks that the right-hand side is below
$.847371982$ and $\tfrac12Yq>.026$. The coefficient on $H$
exceeds $.40$ for $b_1=.50$ and $.02$ for $b_1\ge.21$,
and exceeds $.675$ in the single-prime case. The numerical
enclosure $.83498887<p<.83498888$ follows from
[Two primes §8](paired-intact-two-primes.md#8-reproducing-the-certificates).
This proves (1) including the strict slack needed for the
passage from subsequences to all sufficiently large scales.

## 7. A bound for either reference containing the finite row means

The following variant holds for **any one prime and either
reference**, and hence after averaging arbitrary choices.
Use $C,S,H$ for that individual statistic. Write
$$
 \begin{gathered}
 a_0(s)=(1-b_*(s))e(D_L^h(s)),\qquad
 b_0(s)=(1-b_*(s))e(D_m^h(s)),\\
 Rf(s)=\mathbb E_r f(s+2rh),\qquad
 \mathcal D=\mathbb E_{t,r}|Ra_0(s')-Rb_0(s)|^2 ,\\
 L_A=(pq)^{-1}\mathbb E_{t,r}(1-b_*(s'))b_*(s)
                       \,[1-\Re e(D_L^h(s')-D_m^h(s))],\\
 L_B=(pq)^{-1}\mathbb E_{t,r}b_*(s')(1-b_*(s))
                       \,[1-\Re e(D_m^h(s')-D_m^h(s))].
 \end{gathered}
$$
The outer and inner rows in $\mathcal D$ are independent.
Here $s=t+ih,s'=t+2rh$. The additional observations can
use cyclic shifts on $I$, with vanishing boundary error. Then
$$
 \boxed{\begin{aligned}
   C+\left(p^2-\frac{pq}2\right)H+\frac q2(1-S)+\frac{\mathcal D}2
    &\le\frac{1+p^2}2+pq\min\{.0035997,.066L_A,.066L_B\}+o(1)\\
    &<.849100
 \end{aligned}}                                                \tag{8}
$$
for all sufficiently large scales. In particular this gives
another bound with steeper slope in $S$ than (1).

In §2 retain the actual quadratic term, replacing $\Delta$
in (2) by $\mathbb E|a_+-b'|^2$. The mixed term before its
upper bound is $pq\,g$ in place of $.0036pq$. For the two
rotated units $X,Y$ used there, $g=\Re\mathbb E(X+Y)-1$
and $X/Y$ is Haar. The limiting values of $L_A,L_B$ are
$1-\Re\mathbb E X,1-\Re\mathbb E Y$ respectively, by the
same smoothing and translation argument. Apply
[Weighted (10)](paired-intact-weighted.md#controlling-the-direction)
to $\zeta=X,\xi=\bar Y$. The potential terms cancel by
invariance and $\mathbb E X\bar Y=0$. This gives
$g\le .066L_B$. Interchange the units and apply Haar cap (1)
as well to get the stated minimum.

The limiting value of $\mathcal D$ is at most
$q^2\mathbb E|a_+-b'|^2$ after passing to a convergent
subsequence. Indeed smooth the two masked units first on
the common progression of §2. The expectation of the squared
difference of these smoothed values at $s',s$ tends to
$q^2\mathbb E|a_+-b'|^2$, since the atom cutoffs converge and
the longer length has vanishing tail. Apply an additional
common row translation inside that squared difference. Jensen
and translation of the scan bound the squared difference of
the two resulting means by the original average up to $o(1)$.
The extra row averaging absorbs the initial short smoothing
at cost $O(J\ell_{3-a}/N)=o(1)$ in direction $a$. This
proves the assertion. Finally (3) gives
$qD\ge 1-S-pW$ and $W\le H$, proving (8).

Under exact agreement on all the sampled rows, the complete
units on those rows equal the corresponding reference unit.
For agreement at both references throughout the scan,
the common unit is unchanged by all the relevant row
translations up to negligible boundary effects. Thus
$L_B=o(1)$ and $\mathcal D=q^2+o(1)$ by the true omission law.
The right side of (8) then matches the left since
$p+q^2/2=(1+p^2)/2$. This finite test does not force a strict
improvement over the prediction of exact agreement.
