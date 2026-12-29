# One start for changes extending into the interior

At one start both intact gains are nonnegative and a large
collection of changes all give **strict** gains relative to
the same true omission. This includes every subset of a
growing interval of entire slots, changes to a single input
a fixed fraction of the list length from the end, and their
combinations with the individual totient deletions of
[Late Deletions](paired-intact-late-deletions.md).

The good start works even for changes specified after seeing
it, with the same prescription on every row. We keep the
original odd pairing and frequency one. The proof allows
the intact gains to vanish.

## 1. The choices at a start

Use [Late Deletions §1](paired-intact-late-deletions.md#1-statement)
with its physical starts, strict gap $G$, legal step $h=2p\Pi$,
uniform rows $N\le r<2N$ and depth $L$. In particular
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 N=\lfloor X^{.8}\rfloor,\quad \Pi=\prod_{q\le m/10}q,\quad
 T=2\Pi N m^3,\\
 d_j=\ln(X2^{-j}),\qquad c_j=d_j/B,\qquad
 n_{s,j}=t+2rh+s+j,\quad s\in\{0,h,G,G+h\},\\
 V(n)=\sum_{\substack{1<a<n,\ a\mid n\\ (n/a,\Pi)=1}}\varphi(a),
 \qquad D_K(t)=\sum_{j=1}^K 2^{-j}\Delta_h\Delta_G V(t+j).
 \end{gathered}
$$
Here $P=m/10$, $q$ indexes primes and $\Delta_b f(t)=f(t+b)-f(t)$.
Put $e(y)=\exp(2\pi\mathrm i y)$ and use
$$
 \begin{aligned}
 A_i &=D_L(t+2rh)-D_m(t+ih),\\
 U_i &= A_i-D_\infty(t+2rh)+D_\infty(t+ih),\\
 g_i &=\Re\mathbb E_r\big(e(U_i)-e(A_i)\big), \qquad i=0,1 .
 \end{aligned}
$$
Fix $1<c_-<1.6$ and a positive integer $D$.
Allow both of the following choices at once.

* For $c_-\le c_j<1.6$ use any prescription $S$ of
  Late Deletions, with top counts through $D$ or the entire
  input, independently at every address. Write $R_S$ for
  the signed turn removed. Either convention for the top
  counts in that theorem works.
* At $c_j\ge1.6$ choose a set $E$ of remote addresses $(s,j)$
  and remove their entire signed inputs, with total turn $R_E$.
  At each $j$ the allowed subsets of the four columns are given below.

| Range | Allowed subset |
| --- | --- |
| $1.6\le c_j<2.5$ | Empty or all four |
| $2.5\le c_j<6$ | Any subset of even cardinality |
| $6\le c_j$ | Any subset |

The only further restriction on $E$ is
$$
                       \sum_{(s,j)\in E} d_j\le 10^{-7}\ln X .   \tag{1}
$$
As usual the signs at $0,h,G,G+h$ are $+,-,-,+$ with
weights $2^{-j}$. No omitted angle or reference is changed.

**Theorem.** For every legal gap and interval of $\omega(T)$
consecutive starts inside the scan, all but $o(1)$ in proportion
of the legal step primes have a start in that interval with
the following simultaneous bounds.
$$
 \boxed{\begin{aligned}
   g_i&\ge0 &&(i=0,1),\\
   \Re\mathbb E_r(e(U_i)-e(A_i-R_S))
       &\ge .008(1-1/c_-) &&(S\ne0,\ i=0,1),\\
   \left|\mathbb E_r e(A_i-R_S-R_E)\right|
       &< .828 &&(E\ne\varnothing,\ \text{all }S,\ i=0,1).
 \end{aligned}}                                                  \tag{2}
$$
Thus all changes in the third line have signed gains greater
than $.0069$ for sufficiently large $X$ by
[Poisson](paired-poisson.md). That line also permits any change
of the reference alone. In particular the same slots can be
removed from the references. The modulus ignores the reference
rotation. The first two lines retain the original references.

If the series is irrational, both intact inequalities can be
made strict. On intervals of at least $\epsilon mT$ starts one
can also require [Signed Mean (1)](paired-intact-signed-mean.md#1-statement)
with its exceptional-prime convention and a possibly smaller
constant depending also on $D,c_-$.

For example, (1) allows *any* subset of entire slots with
$c_j\ge1.6$ and $m-j\le .0002\sqrt m$, since the sum for
all four columns is at most
$(2\cdot .0002^2+o(1))\ln X$. It also allows a single
input at $j=\lfloor(1-10^{-8})m\rfloor$ in addition to all
these choices.

## 2. Four consecutive angles

Write $c(y)=\cos(2\pi y)$ for turns $y\in\mathbb R/\mathbb Z$.
Suppose $x$ is uniform in turns and $v$ is arbitrary, even
depending on $x$. For $i,j\in\{0,1\}$ and arbitrary constants
$\delta,\gamma$ define
$$
 \begin{aligned}
 F_{ij}(x,v,\delta,\gamma)
   ={}&.65|\cos(\pi(v-x))|+.25c(v)\\
      &+.06c(2(v-i x)+\delta)+.04c(4(v-j x)+\gamma).
 \end{aligned}
$$
We will prove the uniform bound
$$
 \boxed{\displaystyle
 \sup_{\delta,\gamma}\int_0^1
             \max_v F_{ij}(x,v,\delta,\gamma)\,dx<.793 .}
$$

Indeed this bounds the weighted real projections of the four
angles when twice the first equals $v-x$ in turns, the second
equals $v$, and the last two are the arguments of $c$ above.
Either possible first angle contributes at most
$|\cos(\pi(v-x))|$. Independent constant rotations at all four
times are allowed. If twice the first angle becomes $v-x+a$
and the second becomes $v+b$, replace $v$ by $v+b$ and $x$ by
$x+b-a$, absorbing the resulting constants into $\delta,\gamma$.
The same weights work for all four choices of $i,j$.

The maximum is taken **before** applying any limit law.
It is continuous and uniformly Lipschitz in $x,\delta,\gamma$,
since the same holds before maximizing, uniformly in $v$.
For example its Lipschitz constant in $x$ is at most
$(.65+4\cdot.06+8\cdot.04)\pi$ for circular distance.
Thus weak convergence to Haar suffices with an $o(1)$ error
uniform over varying additive constants. Indeed one may pass
to a subsequence on which all constants converge, giving uniform
convergence of the integrands. More generally weak convergence
on a compact space is uniform over tests with a common bound
and a common Lipschitz constant, by a finite uniform net.
When the constants come from other marks in a joint weak limit,
the same argument applies to the joint continuous envelope
provided the limiting $x$ is Haar conditional on those marks.
No independence of $v$ is needed.

### From continuous angles to an integer grid

Take $N_*=112$ and the equally spaced grid in turns. Round
each of $x,v,\delta,\gamma$ independently to either neighboring
grid point with probabilities giving the original value as
mean, using real lifts across the endpoint. Each rounding
error has mean zero and variance at most $1/(4N_*^2)$.
At fixed $x,\delta,\gamma$ choose a maximizing $v$.
For $c$ at an argument perturbed by a centered error $Z$,
Taylor's inequality bounds the loss in expectation by
$2\pi^2\mathbb E Z^2$. For the absolute cosine first choose
the sign of $c((v-x)/2)$ at the original arguments. The
rounded absolute value is at least that signed trial value.
The four variance bounds in units of $1/(4N_*^2)$ are
$$
       \tfrac12,\qquad 1,\qquad 5+4i,\qquad 17+16j .
$$
For example the third perturbation has coefficients $2,-2i,1$
on the independent rounding errors for $v,x,\delta$.

Replace the rounded trial $v$ by the grid maximum. The
resulting expectation now depends only on $x,\delta,\gamma$,
so no measurable choice of maximizers was required.
After integrating in $x$, its rounded value is uniform on
the grid by translation symmetry. It is independent of the
rounded $\delta,\gamma$, whose laws do not vary with $x$.
Thus we may first average the grid maximum over the rounded
$x$ and then maximize that average over grid $\delta,\gamma$.
Using $\pi^2<10$, the total error to add is at most
$$
   \frac{5}{N_*^2}
   \big(.325+.25+.06(5+4i)+.04(17+16j)\big).
$$

The [integer checker](experiments/paired_sliding.py) uses
$S=10^8$ and tabulates upper bounds for $S\cos(\pi k/N_*)$
for $0\le k<2N_*$. It folds the angle into $[0,\pi]$, replaces
$\pi$ by the lower bound $3.141592653589793$, uses the degree
20 upper Taylor polynomial for cosine and rounds upward.
Cosine is decreasing on that interval and the alternating
tail starts with a negative term of decreasing magnitude.
The bounds on $\pi$ follow by alternating arctangent sums in
$16\arctan(1/5)-4\arctan(1/239)$. For the absolute cosine
the difference index is first centered modulo $N_*$, so its
angle lies in $[-\pi/2,\pi/2]$. The four weights are scaled
to $65,25,6,4$, and every accumulated integer is bounded in
absolute value by $100N_*(S+1)<2^{62}$.

The grid upper bounds have denominator $100N_*S$. The last
column includes the continuous rounding error, rounded upward.

| $i$ | $j$ | Grid numerator | Upper bound |
|---:|---:|---:|---:|
| 0 | 0 | 887005641192 | .792590 |
| 0 | 1 | 885470707335 | .791474 |
| 1 | 0 | 878421382560 | .785021 |
| 1 | 1 | 879488613714 | .786229 |

All four bounds are below $.793$.

## 3. A common record at four starts

Fix $t,h,G$ and the four prescriptions before sampling the
uniform row $N\le r<2N$. At start $t+k$, $0\le k\le3$, write
a remote label as
$$
      n=t+k+2rh+s+j,\qquad s=uh+vG,\quad u,v\in\{0,1\}.
$$
At each start allow the actions of
[Late Deletions §1](paired-intact-late-deletions.md#1-statement)
on $c_-\le c_j<1.6$, and a set $E$ of whole remote addresses
with $c_j\ge1.6$ and $\sum_{(s,j)\in E}d_j\le10^{-7}\ln X$.
Here $d_j=\ln(X2^{-j})$ and $c_j=d_j/B$. The budget is
separate at each start. Use the following single record.

* At every late label at the four starts, and at the entering
  labels $t+2rh+s+L+i$ for $1\le i\le3$, record the prime
  divisibilities through $m^4$.
* At every selected whole address in $E$ at each start,
  record the prime divisibilities through $\exp(4d_j)$.

The primes dividing $2h$ give fixed reports. At each other
prime $q$, use a single residue of $r$ for all the tests at
$q$, merging coincident classes. The **independent model**
draws these residues independently and uniformly modulo
their respective primes, keeping the fixed reports unchanged.

The record predicts all four pairs of removed turns $R_S,R_E$
and all three turns
$$
          D_L(t+k+2rh)-2^kD_L(t+2rh)\pmod1,\qquad 1\le k\le3,
$$
to uniform error $o(1)$. Its row law differs from the
independent model in total variation by at most $.00025$
for all sufficiently large $X$. Both estimates are uniform
over the prescriptions. The independent model is for the
record itself, with no independence asserted for an additional
intact reading.

### Predicting the turns

Write $F_y(n)=\prod_{q\le y,\ q\mid n}(1-1/q)$ over primes
and $\chi_P(n)=\mathbf1_{(n,\Pi)=1}$. By the
[divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation),
a whole input with reporting cutoff $Y$ is predicted by
$$
  2^{-j}V(n)
    =2^{-j}\big(n_0(F_P(n)-F_Y(n))-\chi_P(n)\big)
       +O\left(e^{d_j}\left(\frac mY+\frac{Nh}X\right)\right),
           \qquad n_0=n-2rh .
$$
Indeed there are $O(m)$ prime divisors, so the omitted
part of the Euler product costs $O(m/Y)$, and freezing
the linear factor costs $O(Nh)$ before weighting. At late
and entering slots $e^{d_j}\le m^{1.6}$ eventually, so the
first error costs $O(m^{-1.4})$ per label. At the selected
whole addresses it costs $O(m e^{-3d_j})=O(m^{-3.8})$.
The freezing errors are summable since
$Nh/X=X^{-.05573\ldots+o(1)}$, $e^{d_j}\le X^{10^{-7}}$
on $E$, and there are $O(m)$ labels altogether.

For deletion of a bounded number $d$ of largest terms,
take the first $d$ prime complements $q>P$ in increasing
order among hits through $m^2$, taking all if fewer occur.
Indeed the order among prime complements follows from
$$
              \varphi(n/q)=\frac{\varphi(n)}
                                    {q-\mathbf1_{q^2\nmid n}} .
$$
Every larger prime complement and every admissible composite
complement has weighted term $O(m^{1.6}/P^2)=O(m^{-.4})$,
since the latter exceeds $P^2$. Thus the effect of any
displacements from the selected list is $O_d(m^{-.4})$.
For the rule restricted to visible prime complements,
use the cutoff $X2^{-j}$ instead of $m^2$.
In either case use $2^{-j}n_0 F_{m^4}(n)/q$ for each
chosen term. The denominator replacement costs
$O(m^{1.6}/q^2)$ and the product and freezing errors are
bounded as above. This proves uniform $o(1)$ total error
over the $O(B)$ late labels, including their original signs.

Finally, by integrality of the terms leaving the list after
multiplication by $2^k$,
$$
 D_L(t+k+2rh)-2^kD_L(t+2rh)
   \equiv \sum_{i=1}^k 2^{k-i-L}
              \Delta_h\Delta_G V(t+2rh+L+i)\pmod1 .
$$
The entering labels therefore suffice by the same whole-input
estimate, with the bounded extra multiplier $2^k$.

### The hit product

Let $\mathbb P$ be the row law and $\nu$ the independent
model. Discard the fixed primes from the following products.
At each remaining prime let $I_q$ indicate that at least one
reported label is hit, and let $a_q=\nu(I_q=1)$ be the number
of distinct hit classes divided by $q$. A hit specifies one
class and its entire list of positive tests. Since $q>P$
and there are $O(B)+O(\ln X/B)=o(m)$ labels, we have
$\max_q a_q=o(1)$.

Put $H=\prod_{I_q=1}q$ and $R=X^{.04}$. By
$\sum_{q\le y}(\ln q)/q=\ln y+O(1)$ over primes,
$$
 \begin{aligned}
 \mathbb E_\nu\ln H
   &=\sum_q a_q\ln q\\
   &\le O(B^2)+\sum_{k=0}^3\sum_{(s,j)\in E\text{ at }t+k}
                                              (4d_j+O(1))\\
   &\le (1.6\cdot10^{-6}+o(1))\ln X .
 \end{aligned}
$$
Counting each label separately is an upper bound even with
coincidences. The same upper bound holds under $\mathbb P$
by ordinary progression counting. The additional cost is
$O(m X^{4\cdot10^{-7}}\ln X/N)=o(1)$ since every reporting
cutoff is eventually at most $X^{4\cdot10^{-7}}$. Hence
$$
           \max\{\mathbb P(H>R),\nu(H>R)\}
                              \le 4\cdot10^{-5}+o(1).
$$

### A square for the misses

Fix a positive hit pattern of product $H_0\le R$, including
the hit class at every prime of $H_0$. It imposes one
residue of $r\bmod H_0$. Let $\mathcal Q$ be the remaining
reporting primes, all of which must miss. For $q\in\mathcal Q$
put
$$
      Y_q=\frac{a_q-I_q}{1-a_q},\qquad w_q=\frac{a_q}{1-a_q}.
$$
Write $Y_d,w_d$ for their products over the primes of
squarefree $d$ supported on $\mathcal Q$, with empty
products one. Put
$$
       G_R=\sum_{d\le R} w_d,\qquad
       \mathcal S=\left(\frac{\sum_{d\le R}Y_d}{G_R}\right)^2 ,
$$
using only these $d$. This nonnegative square equals one
when all the indicated primes miss. Under $\nu$ the $Y_q$
are independent, centered and have second moments $w_q$.
Thus $\mathbb E_\nu\mathcal S=1/G_R$. In the same model,
$$
   G_R\prod_{q\in\mathcal Q}(1-a_q)
            =\nu\left(\prod_{q\in\mathcal Q:I_q=1}q\le R\right)
            \ge1-\nu(H>R).
$$
It follows that the model mean of the majorant, including
the prescribed residue modulo $H_0$, is at most the exact
model probability of the full pattern divided by $1-\nu(H>R)$.

For the row mean the error in transferring this majorant
is $O(R^4/N)$ per pattern. In fact $|Y_q|\le1$ eventually
and $G_R\ge1$. Each $Y_d$ is a combination of at most $d$
residue indicators with coefficients bounded by one.
Opening the square therefore costs at most
$(\sum_{d\le R}d)^2=O(R^4)$ in absolute coefficient sum.
A product of residue indicators including the prescribed
one is either incompatible or specifies a single CRT class,
whose row probability differs from the model by at most
$1/N$. There are at most $\sum_{H_0\le R} H_0=O(R^2)$
patterns since the residue modulo $H_0$ specifies every
hit there. The total transfer error is $O(R^6/N)=o(1)$.

Consequently for any event $A$ of the common record,
$$
 \mathbb P(A)-\nu(A)
 \le\mathbb P(H>R)+\frac{\nu(H>R)}{1-\nu(H>R)}+O(R^6/N)
 \le 4\cdot10^{-5}+\frac{4\cdot10^{-5}}{1-4\cdot10^{-5}}+o(1).
$$
This also bounds the reverse difference by taking complements.
Even twice this upper bound is below $.00025$ eventually,
so the stated error applies also to expectations of complex
tests of modulus at most one.


## 4. A change of physical address

At four consecutive starts $t+k$, $0\le k\le3$, choose any
four prescriptions $(S_k,E_k)$. Write $Z_k$ for the remote
turn $D_L(t+k+2rh)-R_{S_k}-R_{E_k}$. Suppose that
$$
                         |\mathbb E_r e(Z_k)|\ge .828
                               \qquad(0\le k\le3).               \tag{3}
$$
Given a slot $j$ selected by $E_0$, compare its subset of
columns with the subset in $E_1$ at $j-1$. Thus we compare
the same physical inputs, since $t+j=t+1+(j-1)$.
We claim that the subsets agree in either of two situations.

1. $d_j\ge13B$.
2. Every address in the four $E_k$ has $d<13B$, where $d$
   refers to its own depth at that start.

All slots selected by any $E_k$ are at $j>m/2$ by (1).
Put $d=d_j$. At time $k$ this size increases to $d+k\ln2$,
so the same physical address is outside every late choice.

Suppose the subsets differ in $a\ge1$ columns. In case 2
the table implies
$$
  a\ge4\quad(d+\ln 2<2.5B),\qquad
  a\ge2\quad(d+\ln 2<6B).
$$
This allows for crossings between the ranges of the table.

### One prime at a differing address

In the independent model of §3 seek a prime hit at one of
these $a$ inputs in
$$
            \max(m^b,e^{.001d})<q\le e^{.999d},\qquad
       b=2.1\ \text{in case 1},\quad b=1.001\ \text{in case 2}.
$$
At every repeated input take the largest prime cutoff in
the record for all its whole-input approximations. This
retains the error bound. Discard primes dividing $2h$ or
the differences from any other distinct recorded inputs
to any of the $a$ inputs. Distinct labels are distinct
physical integers after identifying repeated translates,
by legality, since $p\nmid G+e$ for $|e|\le3m$ and $h>3m$.
All differences have logarithmic size $O(m)$. The number
of other inputs is $O(m)$ in case 1 and $O(B)$ in case 2,
so the discarded primes have reciprocal sum $o(1)$.

At each remaining candidate prime the $a$ hits are disjoint
from each other and from the other recorded hits there.
Replace them by independent Bernoulli trials of probability
$1/q$, leaving the other reports unchanged. The total variation
cost is $O(m\sum_{q>m^b}q^{-2})=o(1)$ by the sum of newly
introduced pairwise intersection probabilities.
By Mertens the probability of no candidate at any of the
$a$ addresses is now
$$
             \left(\frac{\max(bB/d,.001)}{.999}\right)^a+o(1)
                            \le .1671+o(1).                     \tag{4}
$$
In case 1 use $2.1/(13\cdot .999)$. In case 2 the three
bounds in order are
$(1.001/(1.6\cdot .999))^4$, $(1.001/(2.5\cdot .999))^2$
and $1.001/(6\cdot .999)$, up to $o(1)$.

When there is a hit, choose the first such address in a
fixed order, and erase the least candidate hit at this
address. Fix all remaining reports, including the identity
of the address. Its signed removed turn, when removed at
time $k$, is approximated by
$$
                         2^k(A+\Lambda/q)
$$
by the product formula of §3. Both coefficients are fixed
by the remaining reports. In absolute value $\Lambda$ is
$2^{-j}(t+s+j)$ times the Euler product with the
erased prime omitted. Mertens, even using every prime up to
$\exp(4(d+3\ln2))$, gives
$$
                e^d/d\ll |\Lambda|\ll e^d .
$$

For every fixed nonzero integer $l$, inserting a candidate
$q$ below the first remaining hit, or anywhere in the band
if none remain, has probability multiplier $1/(q-1)$
relative to the configuration without that hit. The sum
$$
                     \sum_q e(l\Lambda/q)/(q-1)
$$
over these insertions is $o(1)$ uniformly. Indeed on a
dyadic piece $[Q,2Q]$, for all sufficiently large $X$,
$$
                    Q^{.0005}\le |l\Lambda|/Q\le Q^{1100}.
$$
Apply [Carry Density, Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation. The power savings sum geometrically
and excluded primes cost $o(1)$ as above. Configurations
before insertion have total probability at most one per
possible chosen address, so this also proves cancellation
summed in absolute value over the residual reports.

### Applying the four angles

Rotate each $Z_k$ by a constant to realize its modulus as
a real projection, and denote the rotated turns by $Y_k$.
Write $v=Y_1$ and $x=Y_1-2Y_0$. Estimate the weighted sum
of projections with the weights of §2. Keep $Y_1$ free,
using the maximum in §2. The data needed after maximization
consist only of $Y_k-2^kY_0$ for $k=1,2,3$. This maximum
can equally well be formed directly over $Y_0$ for each
triple of differences. It lies between zero and one by
averaging over the free angle and is uniformly Lipschitz.
Thus §3 applies with cost at most $.00025+o(1)$, even
though no prediction of $Y_0$ itself is available.

For the approximated differences on the hit event,
$x$ equals a fixed translate of $\pm2\Lambda/q$ because
the two initial actions at the chosen address differ.
At times two and three the same address is either removed
or kept. If it matches time one then its contribution drops
out of $Y_k-2^{k-1}Y_1$. If it matches time zero it drops
out of $Y_k-2^kY_0$. Consequently the last two turns have
the form in §2 with the choices of $i,j$ there fixed by
these decisions and the additive constants fixed by the
remaining reports. This uses exact cancellation of the
common whole input in the record approximations, and the
entering labels are distinct from this input.

The insertion estimate permits replacing $x$ in the maximum
by an independent uniform turn, with $o(1)$ error in the whole
expectation. Approximate the maxima uniformly in $x$ by
trigonometric polynomials of bounded degree for each fixed
tolerance. The zero mode has the desired mass and each
other mode has bounded report-dependent coefficient, so
uses the absolute sum over reports just proved. Apply §2 and
use one on the miss event. The weighted mean of the four
moduli is at most
$$
                   .793+.207\cdot .1671+.00025+o(1)<.828 .
$$
This contradicts (3), proving both assertions.

## 5. Persistence and the endpoints

Fix a step prime. If there is no simultaneous success in
the given interval, at every start choose a failing test.
Each choice has remote modulus at least $.828$. This is
immediate for the last line of (2). For the first two
lines it follows from the uniform true omitted mean
$\rho+o(1)$, where $\rho=\exp(-1/(8\ln2))>.83498$, and
$.008(1-1/c_-)<.003$. The same reasoning works with strict
intact signs under irrationality. For the relative version
decrease the constant of Signed Mean so the required intact
gain is at most $.003$ everywhere, possible since
$H_i\le1/2$, $J_i\le1/4$ and $\Lambda=O(1)$ there.

An address of size $d\ge13B$ in any chosen $E$ must persist
as a deletion at the next start by §4, provided there are
three further starts. Its size increases by $\ln 2$ each
time, while its slot index decreases by one. This cannot
continue for $m$ steps by (1). Thus no such address occurs
after trimming $m+3$ starts from the **right** end. In this
shortened interval apply case 2 of §4. The identical argument
with one more trim of $m+3$ excludes every nonempty $E$.

The remaining chosen failures contradict the first two
lines of (2) throughout the middle half of the original
interval, which still has length $\omega(T)$. Apply
Late Deletions there with upper parameter $1.6$, restricting
to our prescriptions if an endpoint is present. This leaves
only its exceptional step primes. For the relative version
use that theorem with interval constant $\epsilon/3$.
This proves (2) and the extensions.
