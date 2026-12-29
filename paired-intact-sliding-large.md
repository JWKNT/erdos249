# Simultaneous deletions with a larger interior budget

We strengthen [Sliding](paired-intact-sliding.md) in two ways.
The total cost of whole inputs may now reach $.05\ln X$, and
all nonempty choices of them give remote modulus below $.824$
at the same start. For example, one may remove one of the four
inputs at a slot about five percent of the list length from
the end. The original odd pairing and frequency one remain
in force. The empty choice still permits zero intact gain.

## 1. The choices at a start

Use [Late Deletions §1](paired-intact-late-deletions.md#1-statement)
with its physical starts, strict gap $G$, legal step $h=2p\Pi$,
uniform rows $N\le r<2N$ and depth $L$. In particular
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 N=\lfloor X^{.8}\rfloor,\quad \Pi=\prod_{q\le m/10}q,\quad
 T=2\Pi N m^3,\\
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,\qquad
 d_j=\ln(X2^{-j}),\qquad c_j=d_j/B,\\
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
                       \sum_{(s,j)\in E} d_j\le .05\ln X .   \tag{1}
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
       &< .824 &&(E\ne\varnothing,\ \text{all }S,\ i=0,1).
 \end{aligned}}                                                  \tag{1a}
$$
Thus all changes in the third line have signed gains greater
than $.0109$ for sufficiently large $X$ by
[Poisson](paired-poisson.md). That line also permits any change
of the reference alone. In particular the same slots can be
removed from the references. The modulus ignores the reference
rotation. The first two lines retain the original references.

If the series is irrational, both intact inequalities can be
made strict. On intervals of at least $\epsilon mT$ starts one
can also require [Signed Mean (1)](paired-intact-signed-mean.md#1-statement)
with its exceptional-prime convention and a possibly smaller
constant depending also on $D,c_-$.

For example, (1) allows one address at $j=\lceil .95m\rceil+1$.
It also allows any subset of whole slots with $c_j\ge1.6$ and
$m-j\le.15\sqrt m$, since the total cost there is at most
$(2\cdot .15^2+o(1))\ln X$. These examples use separate budgets.

We first handle differences at $d_j\ge3000B$ using three
consecutive starts. The proof uses a square for the misses
with level depending on the positive hit pattern. The
transfer error for three starts is relatively large. We
separate the two-time part of the angle bound, and only
the small correction needs this three-time transfer.
A change of probability measure by a power of the hit
product gives the required bound on the correction.
After excluding the deep differences, the remaining
logarithmic range uses five consecutive starts.

## 2. Reports at two or three starts

Fix $b=2$ or $3$ consecutive starts $t+k$, $0\le k<b$,
with arbitrary prescriptions $(S_k,E_k)$ satisfying §1 at
each start. They are fixed across rows and may differ between
starts. Use the common record of
[Sliding §3](paired-intact-sliding.md#3-a-common-record-at-four-starts)
with one change. At a selected whole
address from $E_k$ write $j$ for its slot index relative
to the base $t$, so that its own index is $j-k$. Use
the reporting cutoff
$$
                 Y_j=\exp(d_j+\sqrt B)
$$
and add all deterministic tests at primes dividing $2h$.
Thus repeated whole selections at a physical input use
the same cutoff. The prescribed actions in the late
part of the table with $c_j<1.6$ keep their original
report and cutoff, as do the entering labels. If such a
label is also tested at another start with a different
cutoff, each approximation may use its own report.
All cutoffs at the first two starts are independent of
any choices at the third.

In detail, take the prime tests through $m^4$ at all late
inputs and at the entering labels $t+2rh+s+L+i$,
$1\le i<b$. Each test reports whether the prime divides
the input. At each prime $q\nmid 2h$ the record specifies
which of the tested residue classes contains $r$, or a
miss if none does. Coincident classes are merged.
The independent law draws one independent uniform residue
per such prime and leaves all deterministic reports in place.
By integrality,
$$
 D_L(t+k+2rh)-2^kD_L(t+2rh)
   \equiv\sum_{i=1}^k2^{k-i-L}\Delta_h\Delta_G V(t+2rh+L+i)
       \pmod1 .
$$
Thus the entering labels suffice for these differences.
Their predicted turns and all $R_{S_k}$ have uniform error
$o(1)$ by Sliding §3, including the rules for the largest
terms.

For all $R_{E_k}$ the predicted terms have total error
$o(1)$ **in row mean**, uniformly in the prescriptions.
Write $F_y(n)=\prod_{q\mid n,\ q\le y}(1-1/q)$,
$\chi_P(n)=\mathbf1_{(n,\Pi)=1}$, and $F^*_{Y_j}(n)$ for
the same product as $F_{Y_j}(n)$ including also all prime
divisors of $n$ dividing $2h$. Count each prime once. For
$n=t+2rh+s+j$ use the signed version of
$$
  2^{k-j}V(n)\ \simeq  2^{k-j}\big((t+s+j)(F_P(n)-F^*_{Y_j}(n))-\chi_P(n)\big)
$$
from the [divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Besides the cost of freezing $n$ at $t+s+j$ in the linear
factor, the expected absolute error per selected occurrence
is at most
$$
  O\left(e^{d_j}
   \left(\sum_{q>Y_j} q^{-2}+\frac1N\sum_{q\le5X}q^{-1}\right)\right)
     \ll \frac{e^{-\sqrt B}}{d_j}+e^{d_j} B/N                   \tag{2}
$$
with sums over primes. Indeed only primes not dividing
the row step are still to be counted. The bounded factor
$2^k$ is harmless. The first bound sums to $o(1)$
because $d_j$ are spaced by $\ln2$ with bounded
multiplicity and the reciprocal sum is $O(B)$. All the
freezing errors also sum to $o(1)$ since
$Nh/X=X^{-.05573\ldots+o(1)}$ and $e^{d_j}\le X^{.05}$.
For an occasional selected index just below the lower
endpoint in the coordinates of $t$, we still have
$d_j\ge1.6B-O(1)$.

Let $\mathbb P$ be the true report law and $\nu$ the
independent law of Sliding §3. At a nondeterministic
reporting prime $q$ put $v_q$ for the number of distinct
tested classes, $a_q=v_q/q$ and $I_q$ for the hit indicator.
Omit primes with $v_q=0$. Put
$$
 \beta=.05,\qquad H=\prod_{I_q=1}q,\qquad
 W=\frac{\ln H}{\beta\ln X},\qquad
 \Psi(z)=\int_0^1\frac{e^{zx}-1}{x}\,dx
              =\sum_{l\ge1}\frac{z^l}{l\,l!}.                 \tag{3}
$$
Here $e^{zx}$ denotes the real exponential.
By the budget the largest reporting prime is at most
$X^{\beta+o(1)}$ and the sum of the logarithms of the
cutoffs over all reported labels is at most
$(b\beta+o(1))\ln X$. This uses $O(\ln X/B)$ selected
addresses and $O(B)$ other labels. Hence
$$
    \max_q a_q=o(1),\qquad
                \sum_q v_q/q=O(\ln X/B)=o(\ln X).             \tag{4}
$$
For the sum use $\ln q\ge\ln P$ and
$\sum_{q\le Y}(\ln q)/q=\ln Y+O(1)$.

For each fixed $z>0$,
$$
                   \mathbb E_\nu \exp(zW)
                         \le \exp(b\Psi(z)+o(1)).             \tag{5}
$$
Indeed write $\sigma=z/(\beta\ln X)$. The logarithm
of the left side is bounded by
$\sum_q a_q(q^\sigma-1)$. Sum separately per label.
If $x_Y=\ln Y/(\beta\ln X)$, partial summation using
the preceding prime sum gives
$$
          \sum_{q\le Y}\frac{q^\sigma-1}{q}
                =\Psi(zx_Y)+O_z(1/\ln X).
$$
The error follows also by monotonicity of
$(y^\sigma-1)/\ln y$ and its size $O_z(1/\ln X)$.
The sum of the $x_Y$ is $\le b+o(1)$ and the maximum
is $\le1+o(1)$. Use convexity and $\Psi(0)=0$ to
obtain (5).

## 3. A variable cutoff in the square for the misses

First, for any fixed $0<g\le .4$ and $a>0$ we have
$$
     \mathbb P(H>X^g)
          \le \exp(b\Psi(a)-ag/\beta)+o(1).                   \tag{6}
$$
In the positive expansion of $\exp(aW)$ as a product
of $1+(q^{a/(\beta\ln X)}-1)I_q$, keep just terms
of squarefree product $d\le X^{g+\beta+.001}$. Whenever
$H>X^g$, some subproduct lies between $X^g$ and that
upper cutoff, by stopping at the first crossing. The
terms supported on this subproduct alone already sum to
at least $\exp(ag/\beta)$. Their expectation can be
bounded by retaining the entire truncated sum. Each
coefficient is at most $d^{a/(\beta\ln X)}=O_a(1)$, and
each term needs at most
$\prod_{q\mid d}v_q$ CRT classes. For any fixed $C>0$
and $R\le X$,
$$
   \sum_{d\le R}\prod_{q\mid d}(C v_q)
        \le R\prod_q(1+C v_q/q)\le R X^{o(1)}                 \tag{7}
$$
where all such sums use squarefree products of reporting
primes. Thus the total rounding error is $o(1)$.
Use (5) on the independent model to prove (6).

For each positive hit pattern of product $H_0\le X^g$
give the hit class at every prime of $H_0$. In the
remaining primes form the square of Sliding §3,
now at level
$$
          D_*=(X^{.799}/H_0)^{1/2}.
$$
For clarity put $Z_q=(a_q-I_q)/(1-a_q)$,
$w_q=a_q/(1-a_q)$ and take products $Z_d,w_d$ on
squarefree $d$ supported on the remaining primes only.
By independence, $\mathbb E_\nu Z_q=0$ and
$\mathbb E_\nu Z_q^2=w_q$, so the distinct products
are orthogonal. Consequently
$$
   \mathcal S=\left(\frac{\sum_{d\le D_*}Z_d}
                            {\sum_{d\le D_*} w_d}\right)^2
$$
is nonnegative, equals one on the required misses and
has independent expectation $1/\sum_{d\le D_*}w_d$.
Relative to the model probability of all these misses,
this last expectation is exactly
$$
         \frac1{1-\Pr_\nu(\prod_{\text{remaining }q:I_q=1}q>D_*)}.
$$

Indeed multiplying $\sum_{d\le D_*} w_d$ by the probability
of all misses gives the model probability that the remaining
hit product is at most $D_*$.

Fix $t_*>0$ and write
$$
   p(w)=\exp\left(b\Psi(t_*)-\frac{.799\,t_*}{2\beta}
                                      +t_*w/2\right),\quad
   p_{\max}=p(g/\beta).
$$
By (5) the probability in the denominator is at most
$p(\ln H_0/(\beta\ln X))+o(1)$ uniformly. Choose
$p_{\max}<1$. The total CRT rounding cost over all
patterns is $o(1)$. Indeed
$Z_q$ is a linear combination of the constant and
$v_q$ residue indicators with absolute coefficient
sum at most $3v_q$ for large $X$. Thus the cost
per pattern is $O(D_*^2X^{o(1)}/N)$ by (7), and a
given $H_0$ has at most $\prod_{q\mid H_0}v_q$
patterns. In total this is
$$
          \ll \frac{X^{.799+o(1)}}N
                 \prod_q(1+v_q/q)=o(1).
$$
The product of the pattern residue and each term in
the square is still a single CRT class or incompatible.

For any report test $0\le F\le L_*$ it follows that
$$
 \begin{aligned}
 \mathbb E_{\mathbb P}F-\mathbb E_\nu F
   &\le L_* A_*+\mathbb E_\nu Fp(W)
         +\frac{\mathbb E_\nu Fp(W)^2}{1-p_{\max}}+o(1),\\
 A_*&=\exp(b\Psi(a)-ag/\beta).                                \tag{8}
 \end{aligned}
$$
Use (6) on the omitted patterns, then
$1/(1-x)\le 1+x+x^2/(1-p_{\max})$ up to the
uniform $o(1)$ error on the retained patterns.
The nonnegative moments on the right may be extended
to all patterns.

Write $\nu_z$ for the probability tilt of $\nu$ by
$\exp(zW)$ with its own normalization. By (5),
the second and third terms on the right of (8) cost
at most
$$
 M_1\mathbb E_{\nu_{t_*/2}}F+
                  \frac{M_2}{1-p_{\max}}\mathbb E_{\nu_{t_*}}F
                            +o(1),                            \tag{9}
$$
where
$$
 \begin{aligned}
 M_1&=\exp\left(b(\Psi(t_*)+\Psi(t_*/2))
                               -\frac{.799\,t_*}{2\beta}\right),\\
 M_2&=\exp\left(3b\Psi(t_*)-\frac{.799\,t_*}{\beta}\right).
 \end{aligned}
$$
The following are upper bounds.

| $b$ | $g$ | $a$ | $t_*$ | $A_*$ | $p_{\max}$ | $M_1$ | $M_2$ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | .38 | 2.4 | 2 | .00036 | .364 | .00254 | .000053 |
| 3 | .36 | 1.5 | 1 | .0215 | .647 | .0978 | .0163 |

The [rational verifier](experiments/paired_sliding_large.py) checks
these bounds by the positive series for $\Psi$
through the 25th term, whose remaining tail is bounded
by twice its 26th term, followed by Taylor upper and
lower bounds on the exponential. In particular the
two-start comparison has total variation at most
$.003+o(1)$ by (8)–(9) on indicators.

## 4. An angular correction using three starts

Consider a slot $j$ selected by $E_0$ with $d_j\ge3000B$.
Suppose its subset differs from that of $E_1$ at slot $j-1$,
so at least one physical input changes action. Each selected
slot is at $j>m/2$ by (1). At start $t+k$ the same physical
input has depth parameter $d_{j-k}=d_j+k\ln 2$, staying
outside the late choices. Put
$$
  Y_k=D_L(t+k+2rh)-R_{S_k}-R_{E_k}+\theta_k ,
$$
where $\theta_k$ rotates the complex mean to its modulus. The two
increments
$$
                      x=Y_1-2Y_0,\qquad y=Y_2-4Y_0
$$
are predicted by the records from two and three starts,
respectively, up to the $o(1)$ mean error in §2. In
particular the predicted $x$ in the three-start comparison
is the same function of the first two reports as before.
In this section use $x,y$ also for these predictions.
As in Sliding §2, maximize over the unknown initial angle
before using any predictions. With $c(z)=\cos(2\pi z)$,
put
$$
 \begin{aligned}
 F_3(x,y)&=\max_z\big\{.69c(z)+.26c(2z+x)+.05c(4z+y)\big\},\\
 F_2(x)&=\max_z\big\{.69c(z)+.26c(2z+x)\big\},\\
 J(x,y)&=F_3(x,y)-F_2(x)+.05 .
 \end{aligned}
$$
All three are uniformly Lipschitz. Here $0\le J\le .10$,
and the range of $F_2$ has width less than $.47$.
Indeed for $v=2z+x$ one may maximize the first term
over the two lifts to get $.69|\cos\pi(v-x)|$.
Take $v=\pm1/4$ according to the sign of the representative
of $x$ in $[-1/2,1/2]$, so $F_2\ge .69/\sqrt2$.
Also the Haar average of $F_2$ is at least
$.95\cdot 3\sqrt3/(2\pi)$ by taking $z=-x/3$
on the same representatives.

### The tilted laws still give an angle

Use one of the differing addresses and the candidate
interval
$$
               \max(m^{2.1},e^{.001d_j})<q\le e^{.999d_j}
$$
as in Sliding §4. Discard primes dividing $2h$ or any difference
between this address and another distinct recorded label.
Such differences are nonzero after merging repeated translates
by legality, as $p\nmid G+e$ for $|e|\le3m$ and $h>3m$.
The discarded reciprocal mass is $o(1)$, since there are
only $O(m)$ other labels and each difference has logarithmic
size $O(m)$. The candidate primes
also lie below the reduced reporting cutoff. In the
independent models $\nu_z$ for $z=0,1/2,1$, primes remain
independent. At a prime $q$ each tested
hit class has probability
$$
    \frac{q^{z/(\beta\ln X)}}{q(1+(q^{z/(\beta\ln X)}-1)a_q)} .
$$
For the one candidate class replace this by an independent
Bernoulli hit with odds $q^{z/(\beta\ln X)}/(q-1)$,
leaving the other reports with their original tilted joint
law. This costs $O(m/q^2)$ per prime since the classes are
disjoint and $q^{z/(\beta\ln X)}=O(1)$. Thus the total cost
is $o(1)$. The failure probability for this address is at
most $.0011+o(1)$ by Mertens, since the odds have only
increased and $d_j\ge3000B$.

Erase the least candidate hit when present. In the
whole-input formula of §2, including this hit multiplies
the product by $1-1/q$. With the erased prime omitted
from that product, write $\Lambda$ for the product times
$2^{-j}(t+s+j)$. At time $k$ when this address is removed,
its contribution to the removal has the form
$2^k(A\pm\Lambda/q)$ for some fixed $A$. No other physical
label in the predictions changes. Thus $x$ is a fixed
translate of $\pm 2\Lambda/q$
with $\exp(d_j)/d_j\ll|\Lambda|\ll\exp(d_j)$, as in
Sliding §4. The constant comes from the other reports and
is unchanged under reinsertion of a prime smaller than
all the remaining hits. Indeed the Euler product with the
chosen hit removed has lower bound $\gg1/d_j$ even using
all primes through $Y_j$, and the only other deterministic
prime beyond it can be the step prime. The second increment
has the form
$$
                         y=\delta\quad\text{or}\quad
                         y=2x+\delta
$$
with $\delta$ fixed by the remaining reports, according
as the action at the third start agrees with the first
or the second at this address. This uses the offset
convention and the common cutoff at all three starts.
In particular one may replace $x$ by a uniform turn on
this event in a bounded uniformly Lipschitz envelope,
at total error $o(1)$. Indeed for each fixed nonzero
harmonic $l$ the sum over admissible insertions satisfies
$$
     \sum_q \frac{q^{z/(\beta\ln X)}}{q-1}\,e(2l\Lambda/q)=o(1).
$$
On each dyadic piece $[Q,2Q]$ we have
$Q^{.0005}\le |2l\Lambda|/Q\le Q^{1100}$ for large $X$.
Use [Carry Density, Lemma 1](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation, since the extra monotone factor
$q^{z/(\beta\ln X)}$ in the insertion odds is bounded.
The savings sum geometrically, and the discarded primes
cost $o(1)$ as above. This estimate is uniform in the
remaining reports. It is summed against probabilities
of configurations with the chosen hit absent, whose
total is at most one. Approximation in $x$ by trigonometric
polynomials of bounded degree at any fixed tolerance
then gives the assertion, keeping the constant term and
bounding all report-dependent coefficients absolutely.

### Bounds on the tilted expectations

The two integrals of the envelope $F_3$ over uniform $x$
in the cases above are at most $.8083$, uniformly in
$\delta$. The [integer verifier](experiments/paired_sliding_large.py)
uses the unbiased rounding proof of [Sliding §2](paired-intact-sliding.md#2-four-consecutive-angles),
with grid size $192$ and coefficients $69,26,5$.
For $y=2x+\delta$ use $v=2z+x$ and maximize the first
angle over its two possible lifts. For $y=\delta$ keep
$z$ as the maximizing variable. The respective squared
coefficient sums for the perturbation variances are
$(1/2,1,5)$ and $(1,5,17)$. To see the error bound,
round each variable independently to its neighboring grid
points with probabilities preserving its expectation on
a lift. With spacing $1/n$ its error variance is at most
$1/(4n^2)$. Each turn cosine therefore costs at most
$5/n^2$ times its squared coefficient sum, using Taylor's
theorem and $\pi^2<10$. For the absolute cosine take its
sign before rounding and use the signed cosine as a lower
bound after rounding. Its turn argument has coefficients
$1/2,-1/2$. After replacing the rounded free variable by
the grid maximum, rounded $x$ is uniform on the grid and
independent of rounded $\delta$. Thus one averages in $x$
before taking the maximum over $\delta$. The verifier
uses rational upward rounding of cosines by the degree-20
Taylor polynomial with the angle folded to $[0,\pi]$
as in Sliding §2. At cosine scale $10^8$
the numerators over $192\cdot100\cdot10^8$ are
$1551660005654$ and $1540726161507$. Including rounding
gives $.808273$ and $.802847$ as strict upper bounds.

Thus in each of the three models, including the possible
miss of the candidate band,
$$
                 \mathbb E_{\nu_z} F_3\le .80852+o(1),
                  \qquad \mathbb E_{\nu_z}J\le .0730+o(1).
$$
For the second bound use
$$
 (1-.0011)\big(.8083+.05-.95\cdot3\sqrt3/(2\pi)\big)
                  +.0011\cdot .10 <.0730 .
$$
Here one may use the same upper bound when the actual
miss probability is smaller, by monotonicity.

### Returning to true rows

In the untilted independent model the two-start law
is exactly the marginal of the three-start law on the
first two reports. Apply the two-start bound to $F_2$,
then (8)–(9) with $b=3$ to $J$. After restoring (2),
the weighted average of the three true moduli is
at most
$$
  .80852+.47\cdot.003+.10\cdot.0215
          +.0730\left(.0978+\frac{.0163}{1-.647}\right)+o(1)
                                             <.823+o(1).       \tag{10}
$$
In particular they cannot all reach $.824$.

## 5. The remaining labels

Fix a legal prime and suppose there is no start in the
interval satisfying (1a). At every start choose a failing
test. Its remote modulus is at least $.824$. For the first
two lines this follows from the uniform omitted real mean
$\rho+o(1)$ by [Poisson](paired-poisson.md), since
$\rho=\exp(-1/(8\ln2))>.83498$ and $.008(1-1/c_-)<.003$.
This works also for strict intact signs under irrationality.
For Signed Mean take its constant small enough that the
requested gain is at most $.003$ everywhere, possible by
the bounds in [Sliding §5](paired-intact-sliding.md#5-persistence-and-the-endpoints).

By (10) every selected address with $d_j\ge3000B$
persists to the next start whenever at least two more
starts remain. Its size increases by $\ln2$ and the slot
index decreases by one. This is impossible for $m$ steps
by (1), so after trimming $m+4$ starts on the right all
selected whole labels have $d_j<3000B$. In this range
there are only $O(B)$ labels at any fixed number of starts
and all cutoffs in Sliding §3, including the original
$\exp(4d_j)$, are polynomial in $m$. Therefore at five
starts we may use exactly the original record of
Sliding §3 with $o(1)$ transfer error. The expected
hit log product there is $O(B^2)$, and its square
argument with $R=X^{.04}$ applies unchanged. The
whole-input freezing estimate remains valid.

Suppose a slot selected by $E_0$ now differs from $E_1$
at the same physical inputs, with $a$ differing columns.
Write $d=d_j$. The table gives $a\ge4$ when $d+\ln2<2.5B$
and $a\ge2$ when $d+\ln2<6B$. Otherwise use $a\ge1$.
As in [Sliding §4](paired-intact-sliding.md#4-a-change-of-physical-address)
take the largest available reporting cutoff for each
repeated whole input. Seek a prime at one of the $a$
addresses in the band
$\max(m^{1.001},e^{.001d})<q\le e^{.999d}$.
The lower cutoff suffices to discard collisions against
$O(B)$ other labels at reciprocal cost $o(1)$.
After replacing the candidate hits by independent trials
as before, the probability of no candidate is
$$
    \left(\frac{\max(1.001B/d,.001)}{.999}\right)^a
                         +o(1)\le .1671+o(1).
$$
Here the three limiting bounds use $d/B\ge 1.6,2.5-o(1),6-o(1)$
respectively. Erase the least hit at the first successful
address in a fixed order. The insertion estimate of §4
applies with the original odds $1/(q-1)$ and the same
bounds on $|\Lambda|$ by Mertens. On a successful
erasure the free-angle problem is now to bound the
mean over the uniform $x$ of the maximum over $v$ of
$$
 \begin{aligned}
 &.631|\cos(\pi(v-x))|+.253c(v)\\
 &\qquad+.062c(2(v-i x)+\delta_2)
       +.033c(4(v-j x)+\delta_3)
       +.021c(8(v-l x)+\delta_4),
 \end{aligned}
$$
for $i,j,l\in\{0,1\}$ and arbitrary constants. Here
$v=Y_1$ and $x=Y_1-2Y_0$ as in §4, so maximizing the
first term over its two lifts gives the absolute cosine.
Each later term agrees with the first or the second
decision at this input. In the first case
$Y_k-2^kY_0$ is fixed by the remaining reports, giving
a turn $2^{k-1}(v-x)+\delta_k$. In the second case
$Y_k-2^{k-1}Y_1$ is fixed, giving $2^{k-1}v+\delta_k$.
The offsets are fixed by the remaining reports
and the endpoint rotations.

The [five-angle certificate](experiments/paired_sliding_large.py)
uses $N_*=192$ grid points for $x,v$ and $48,32,24$
points for $\delta_2,\delta_3,\delta_4$ respectively.
With $w=(631,253,62,33,21)$ and cosine scale $10^6$,
the upward rounding of the grid cosines is done
by the same rational degree-20 proof. The variance
additions use the denominators of the individual
grids. With $a=(i,j,l)$ and $b=(4,6,8)$ indexed
from zero, the total additive allowance is at most
$$
     \frac5{1000 N_*^2}\left[
       w_0/2+w_1+
       \sum_{s=0}^2 w_{2+s}\big(4^{1+s}(1+a_s)+b_s^2\big)
                     \right].
$$
All mode values including these allowances are below
$.788389$. The largest is at $(0,0,0)$ with grid numerator
$151208773335$ over $192\cdot1000\cdot10^6$.
Thus the five moduli have weighted average at most
$$
                .788389+.211611\cdot .1671+o(1)<.824 .
$$
This contradicts the chosen failures. Thus each selected
address persists as above and a second trim of $m+4$ starts
on the right excludes all nonempty $E$. On the middle half
of the original interval the remaining failures contradict
[Late Deletions](paired-intact-late-deletions.md) with
upper parameter $1.6$, outside its exceptional step primes.
The middle half still has length $\omega(T)$ and for the
relative version one may use its interval constant
$\epsilon/3$. This proves (1a) and the extensions.
