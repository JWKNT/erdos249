# Opposite omitted angles and larger gains on common rows

The [common-row theorem](paired-intact-row-signs.md) finds rows
where both original comparisons improve on the true omitted
cosines, with equality allowed at zero discrepancy. We compute
the frequency of opposite omitted angles at neighboring starts
and use it to increase both the row count and the available
gain. All comparisons keep the original lists, step, gap,
references and first harmonic.

The key event has probability of order $1/\sqrt{\ln m}$.
A prime at the first omitted position changes the angle at
the first start and disappears from the omission at the next.
Averaging over that prime leaves the full limiting distribution
of the second omission. The resulting area
formula lets us count rows across the triangular regions used
in the proof.

## 1. The comparison and the bounds

In the [disjoint test](paired-disjoint.md#1-the-statistic) put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\quad b=\ln 2,\quad
 P=m/10,\quad \Pi=\prod_{p\le P}p,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,
 \qquad T=X2^{-L},\qquad
 \rho=\exp(-1/(8b)).
 \end{gathered}
$$
Products over $p$ use primes. We take an original gap
$m^{1.08}\le G\le .075X$ and $h=2p_*\Pi$, where
$m^3\le p_*\le 2m^3$ is prime and $p_*\nmid G+j$ whenever
$|j|\le3m$. The physical starts $t=3n-3+j_0$ are consecutive,
with $4\mid n$, $.852X\le n\le .878X$ and $0\le j_0\le11$.
A row is an integer $N\le r<2N$. Write
$\Delta_a F(s)=F(s+a)-F(s)$ and set
$$
 V(z)=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d),
 \qquad D_k(s)=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(s+j),
 \qquad f(s)=D_\infty(s).
$$
The series converges by $0\le V(z)\le z$. For $i=0,1$ use
the actual, complete and omitted turns
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=f(t+2rh)-f(t+ih),\\
 U_i(t,r)&=A_i(t,r)-Y_i(t,r).
 \end{aligned}
$$
Let $\operatorname{ctr}(x)$ be the representative modulo one
in $[-1/2,1/2)$, $\|x\|=|\operatorname{ctr}(x)|$ and
$e(x)=\exp(2\pi i x)$.

**Theorem.** For each row of the table, every interval of
$2h+2$ consecutive starts in the scan contains a start $s$
where at least $cN/\sqrt B$ rows satisfy
$$
 \boxed{\displaystyle
   \cos(2\pi U_i(s,r))-\cos(2\pi A_i(s,r))
                 \ge \lambda\|Y_i(s,r)\|\quad(i=0,1).}        \tag{1}
$$

| Gain factor $\lambda$ | Row coefficient $c$ |
|---:|---:|
| $.02$ | $.00108$ |
| $.28$ | $.000410$ |
| $1$ | $.00000579$ |

This holds for all sufficiently large scales uniformly in the
gap and step. The start may depend on the chosen gain factor.
Both references use the same rows. At a zero complete turn the
two sides of (1) are zero. The result does not control the sum
of gains over all rows.

## 2. The area formula

Define the remote and reference omissions and the contribution
at the first omitted position by
$$
 \begin{aligned}
 W_r(t)&=D_L(t+2rh)-f(t+2rh),\\
 E_i(t)&=f(t+ih)-D_m(t+ih),\\
 Z_r(t)&=2^{-L}\Delta_h\Delta_G V(t+2rh+L+1).
 \end{aligned}
$$
We have the real identities
$$
 U_i(t,r)=W_r(t)+E_i(t),\qquad
                 W_r(t+1)=2W_r(t)+Z_r(t).                    \tag{2}
$$
The second follows by shifting the index of the infinite tail.
Also
$$
        W_{r-1}(t+2h)=W_r(t),\qquad
        W_{r-1}(t+2h+1)=W_r(t+1).                            \tag{3}
$$

Use area measure of total mass one on the torus of pairs of
turns. For a fixed open set $\Omega$ in this torus let
$\Omega_0=\{x:(x,0)\in\Omega\}$, with circle measure
$|\Omega_0|$. For $t,t+1$ in the scan, count rows $N+1\le r<2N$ for which
$$
              (W_r(t),W_r(t+1))\bmod1\in\Omega .
$$
One may require in addition that
$(U_i(t,r),U_i(t+1,r))\bmod1$ belong to $\Omega$ for both
$i$. If the starts translated by $2h$ are also in the scan,
one may impose these two further tests at $t+2h$ on row
$r-1$ simultaneously. Denote any of these counts by $R_t$.

**Area formula.** Uniformly in all available parameters,
$$
 \boxed{\displaystyle
        \frac{\sqrt B}{N}R_t
            \ge (1-\rho)|\Omega|+\rho|\Omega_0|-o(1).}         \tag{4}
$$
If $\Omega$ has boundary of area zero and satisfies
$$
       \inf_{(x,y)\in\Omega}\|y\|>0,\qquad
       \inf_{(x,y)\in\Omega}\|y-2x\|>0,                       \tag{5}
$$
then $\sqrt B\,R_t/N=(1-\rho)|\Omega|+o(1)$. In particular
every fixed open set of positive area eventually supplies
more than $.1650|\Omega|N/\sqrt B$ rows, since
$1-\rho=.16501112\ldots$. For example the centered
rectangle $(.007,.012)\times(-.012,-.007)$ meets (5)
and has coefficient $4.12527\ldots\cdot10^{-6}$.
Here and throughout, signs of angles refer to centered
representatives after reduction modulo one.

We prove (4) and the equality assertion in §§3–5, then
give the finite inequalities yielding (1).

## 3. Passing to independent prime records

We use the [Korobov–Vinogradov prime number theorem, Theorem 14.4](https://teorth.github.io/expdb/blueprint/chap-prime_counting_function.html)
in the weaker form
$$
           \pi(x)=\operatorname{li}(x)+O(xe^{-(\ln x)^{.55}}).
                                                               \tag{6}
$$
In particular by partial summation
$$
 \sum_{p\le x}\frac1p=\ln\ln x+C+O(1/\ln x),\qquad
 \prod_{p\le x}(1-1/p)\gg1/\ln x,\qquad
 \sum_{p>x}p^{-2}\ll\frac1{x\ln x}.
$$
Also $h=X^{.1/b+o(1)}$, so $Nh/X=X^{-.05573\ldots+o(1)}$.

For $z>1$ write
$$
 F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p),\qquad
 \chi_P(z)=\mathbf1_{(z,\Pi)=1}.
$$
We have
$$
 V(z)=zF_P(z)\left(1-\prod_{p>P,\ p\mid z}(1-1/p)\right)
                                                   -\chi_P(z). \tag{7}
$$
Indeed, writing $z=du$ with $d$ its full factor supported
through $P$, the sum including endpoints is
$\varphi(d)\sum_{v\mid u}\varphi(v)=\varphi(d)u$.
The excluded endpoints give $\varphi(z)$ and $\chi_P(z)$.
For $z\le4X$ the sum of $1/p$ over $p>P$ dividing $z$
is at most $\ln(4X)/(P\ln P)=O(1/B)$. Applying (7) up to
$3m$ positions beyond $m$, then $V(z)\le z$ beyond
that, gives
$$
                         |E_i(t)|=O(1/B).                     \tag{8}
$$

### A finite model for both turns

Put $J=\lceil5\log_2m\rceil+2$ and
$$
     z_{juv}=t+2rh+L+j+uh+vG,\qquad
     1\le j\le J,\quad u,v\in\{0,1\},\quad
     \sigma_{uv}=(-1)^{u+v}.
$$
These $4J$ inputs are distinct. On one side of the gap
use $h>J$, and across sides equality would imply
$p_*\mid G+k$ for some $|k|\le J$. Let $V^*_{juv}$
use (7) with the prefactor $z$ frozen at $z_{juv}^*$
from row $N$, keeping prime divisors only through $m^4$.
The factors at primes dividing $2h$ are deterministic,
including the step prime. Define
$$
 \begin{aligned}
  W'&=-\sum_{j=2}^J2^{1-L-j}\sum_{u,v}\sigma_{uv}V^*_{juv},
       & Z^*&=2^{-L}\sum_{u,v}\sigma_{uv}V^*_{1uv},\\
  W^*&=(W'-Z^*)/2 .
 \end{aligned}
$$
On every actual row these approximate $W_r(t+1),Z_r(t)$
and $W_r(t)$, respectively, with absolute error
$$
           O\big(T(Nh/X+m/m^4+m^{-5})\big)=o(1).               \tag{9}
$$
Indeed each input has $O(m)$ distinct prime factors and
the geometric tail uses $V(z)\le z$. We keep $W'$ as a
real number in forming $W^*$, since halving a residue
alone would lose a binary digit.

For each $P<p\le m^4$ other than $p_*$ record the hit
class of the row modulo $p$ or a miss, merging identical
classes. First use independent uniform residues at these
primes. The joint record has total variation error
$o(B^{-1/2})$ compared with the actual uniform row on
$[N+1,2N)$. To see this, expand a test of modulus at most
one by differences from the all-miss record. At a record
with $n$ hits its exact value is the sum over subsets of
these hits of the alternating differences over their
subsets, with all other entries set to misses. A difference
of order $j$ has modulus at most $2^j$. Stop at order
$H=\lceil B^3\rceil$. The error is bounded pointwise by
$$
                      2\cdot3^{H+1}\binom{n}{H+1}.
$$
For $n>H$ use
$\binom nj\le\binom n{H+1}\binom{H+1}j$ at $j\le H$ to
bound the retained terms and the original test, and for
$n\le H$ the error vanishes. In the independent model the
sum of hit probabilities is at most
$4J\sum_{P<p\le m^4}1/p=O(B)$. Hence the expected error
is at most $2\cdot3^{H+1}O(B)^{H+1}/(H+1)!$.
Expanding both the truncated sum and this positive bound
requires total absolute coefficient cost
$(O(Jm^4))^{O(H+1)}=\exp(O(B^4))$. For each specified
set of hits the Chinese remainder theorem gives error
at most $1/(N-1)$ in its probability. This proves the
total variation estimate including the actual error bound.

Put $Q_0=m\exp(B^{1/4})$. Above $Q_0$, except at $p_*$, we can
replace all the input hits by independent Bernoulli variables with
probability $1/p$ for each input and prime. The additional
total variation error is $o(B^{-1/2})$. In fact colliding
pairs at one prime can first be removed, costing $O(1/p)$
per such pair in either model. The difference of the two
inputs is a nonzero integer of size $O(X)$ and has $O(m)$
prime divisors. Thus this part costs $O(J^2m/Q_0)$ in all.
The other hits are exclusive at each prime, so replacing
them by independent ones costs $O(J^2\sum_{p>Q_0}p^{-2})$,
by counting double hits and the changes in singleton
probabilities. Both costs are $o(B^{-1/2})$. No separation
of the individual inputs at the smaller primes is required.

## 4. The distribution at the second start

We calculate the law of $W'\bmod1$ in the last model.
For the prime sums, uniformly when $Q_0\le a\le d\le m^4$
and $d\le |s|\ll_k T$ for a fixed nonzero integer $k$, we use
$$
                  \sum_{a<p\le d}\frac{e(s/p)}p=O_k(1/B).     \tag{10}
$$
In fact (6) and partial summation replace the sum by the
integral against $dx/(x\ln x)$ with the phase $e(s/x)$
at cost
$$
              O\big((1+B+|s|/a)\exp(-B^{.55})\big)=o_k(1/B).
$$
This uses the derivative bound $O(x^{-2}+|s|x^{-3})$
and $T/m\le 2\exp(\sqrt B/4)$. After substituting
$v=|s|/x$ the weight $1/(v\ln(|s|/v))$ on the interval
is decreasing and at most $1/B$, since $v\ge1$ and
$x\ge Q_0$. Integration by parts proves (10). The same
bound holds with weight $1/(p-1)$ by summing $O(p^{-2})$.

Let $K=\lceil\sqrt B\rceil+2$. In $W'$ the terms with
$j>K$ have expected absolute sum
$$
              O\big(T2^{-K}(1/P+1/p_*)\big)=o(1)
$$
by (7) and the marginal hit probabilities. The indicators
$\chi_P$ cancel in the $h$ difference. Among positions
$2\le j\le K$ the probability of any hit at $P<p\le Q_0$
is
$O(K\sum_{P<p\le Q_0}1/p)=O(B^{-1/4})$.
The step prime costs at most $O(T/p_*)=o(1)$ in turns.
For the remaining factors in (7), replacement of
$1-\prod(1-1/p)$ by the sum of hit reciprocals costs at
most the sum of their pairwise products. Its expected
cost in $W'$ is $O(T(\sum_{p>P}p^{-2})^2)=o(1)$.
Consequently, up to an error tending to zero in probability,
$$
 W'=\sum_{j=2}^K\sum_{u,v} c_{juv}
         \sum_{\substack{Q_0<p\le m^4\\p\ne p_*}}
                        \frac{\xi_{juv,p}}p,\qquad
 c_{juv}=-\sigma_{uv}\,2^{1-L-j}z_{juv}^*F_P(z_{juv}^*),
$$
where $\xi_{juv,p}$ are the independent Bernoulli hits.
In particular
$$
              T\,2^{1-j}/B\ll |c_{juv}|\ll T\,2^{1-j}.
$$
For each fixed $k\ne0$ the expectation of $e(kW')$ is
therefore, up to $o(1)$, the exponential of
$$
   \sum_{j=2}^K\sum_{u,v}\sum_{Q_0<p\le m^4}
                           \frac{e(kc_{juv}/p)-1}{p}.         \tag{11}
$$
Here the logarithm expansion costs $O(K/Q_0)$ and restoring
the missing prime costs $O(K/p_*)$.

At one input put $s=kc_{juv}$. The primes above
$\max(Q_0,|s|)$ cost $O_k(1/B)$ in the inner sum by
$\sum_{p>x}p^{-2}\ll 1/(x\ln x)$. We have $|s|<m^4$
eventually. By (10) and the reciprocal prime sum, the
whole inner sum is
$$
           -\frac{(\ln(|s|/Q_0))_+}{B}+O_k(1/B),
           \qquad a_+=\max(a,0).
$$
Indeed when $|s|>Q_0$ the logarithms of both endpoints
are $B+O_k(\sqrt B)$, and the minus-one contribution is
the negative logarithm of their ratio up to $O(1/B)$.
Now
$$
     \ln(|s|/Q_0)=\sqrt B/4-(j-1)b-B^{1/4}+O_k(\ln B).
$$
Since $K=O(\sqrt B)$, (11) is
$$
   -\frac4B\sum_{j=2}^{K}(\sqrt B/4-(j-1)b)_++o(1)
                  =-\frac1{8b}+o(1)
$$
by summing the arithmetic progression. Thus every fixed
nonzero Fourier coefficient tends to $\rho$. With $dx$
denoting uniform measure on the circle, trigonometric
approximation gives
$$
              W'\bmod1\ \Longrightarrow\
                            \rho\delta_0+(1-\rho)\,dx .       \tag{12}
$$

## 5. A prime disappearing at the next start

Use the band
$$
          Q_0<p\le Q_1,\qquad
          Q_1=m\exp(\sqrt B/4-B^{1/4}).
$$
It lies below $p_*$ for large scales. In the separated model
let $\mathcal E$ be the event of exactly one hit in this
band across all four inputs with $j=1$. The expected count
is
$$
        4\ln\frac{\ln Q_1}{\ln Q_0}+O(1/B)
                          =\frac{1+o(1)}{\sqrt B}.
$$
The second factorial moment is $O(1/B)$ by independence.
In particular
$$
                 \Pr(\mathcal E)=\frac{1+o(1)}{\sqrt B}.       \tag{13}
$$
The event depends only on the four first-position hit
lists in the band, independent of all data used in $W'$.
This independence permits the $o(1)$ errors of §4 *before*
multiplying by (13).

On $\mathcal E$ specify the input that is hit, and disclose
every variable outside these four band lists. The selected
prime then has weights proportional to $1/(p-1)$ by the
Bernoulli probabilities. The numerical value of $W'$ is
already fixed. The formula $W^*=(W'-Z^*)/2$ now takes the
form
$$
             W^*=C+H_*/p,\qquad T/B\ll |H_*|\ll T .            \tag{14}
$$
Indeed the coefficient is up to sign one half of
$2^{-L}z_{1uv}^*$ times all the other Euler factors of
that input. Their product is bounded below by the product
over all primes through $m^4$, which is $\gg1/B$.
In particular $|kH_*|/Q_1\gg_k \exp(B^{1/4})/B$
for each fixed $k\ne0$. Apply (10) with weight $1/(p-1)$
and divide by the total weight $\asymp1/\sqrt B$.
All nonzero fixed Fourier coefficients of $W^*$ tend
to zero uniformly under these disclosures. In particular
the factor $1/2$ in (14) requires no assumption about
the parity of the integer part of $W'$.

Combining this estimate with (12), the conditional law
of $(W^*,W')$ modulo one on $\mathcal E$ converges weakly to
$$
              dx\otimes\big(\rho\delta_0+(1-\rho)\,dy\big).
                                                               \tag{15}
$$
For example a Fourier mode nonconstant in the first
variable has conditional mean $o(1)$ by (14), and every
mode constant in that variable follows directly from
independence and (12).

For a fixed open $\Omega$ one can first test inside it
using a continuous function valued in $[0,1]$ whose
support has positive distance from the complement.
For sufficiently large $X$, (8) and (9) place all the
required true pairs in $\Omega$ whenever the approximating
pair belongs to that support, using (3) for the shifted
row. The total variation error in §3 is $o(1/\sqrt B)$
on the event with the test inserted. Multiplying the
limit (15) by (13), allowing the support to exhaust the
open set, and noting that the sample here has $N-1$ rows
proves (4).

To see equality under (5), the conditional measure in
(15) gives no mass to the boundary, so the same argument
from outside gives the matching upper bound on $\mathcal E$.
On any row in the region, $\|Z_r(t)\|$ is bounded away
from zero by (2) and (5). Outside $\mathcal E$ two or more
band hits have probability $O(1/B)+o(B^{-1/2})$ also
on the physical rows. The probability of an entering
hit at $P<p\le T$ outside the band is $O(B^{-3/4})$
by the reciprocal prime sums and $O(T/N)$ rounding.
Finally the mean absolute cost in $Z_r(t)$ of removing
all primes above $T$ is
$$
  \ll T\left(\sum_{T<p\le4X}\left(\frac1{p^2}+\frac1{Np}\right)
                         +\frac1{p_*}\right)=O(1/B).
$$
This follows by progression counting in (7), with the
full deterministic cost at $p_*$. With no hits through
$T$ above $P$, removal of those larger factors leaves
zero since the indicators cancel. Markov's inequality
therefore gives $o(B^{-1/2})$ for the remaining probability,
proving the equality assertion.

## 6. Two failures locate the remote point

For centered angles $x=\operatorname{ctr}(U_i)$ and
$y=\operatorname{ctr}(Y_i)$ at one reference, the gain is
$$
             \mathcal G(x,y)=2\sin(\pi y)\sin(\pi(2x+y)).
$$
Failure at that reference means $\mathcal G(x,y)<\lambda |y|$.
Thus $y\ne0$. Call a row unsuccessful at a start if at
least one reference fails there.

We will use two fixed open regions $\Omega_D$ of remote
pairs, indexed by $D=1/3,1/2$. Each consists of pairs
$(x,-w)$ with $x,w>0$ and their reflections $(-x,w)$,
all at positive distance from zero in both coordinates.
For the first orientation suppose the following rule holds
uniformly for either reference, allowing the errors (8).

* Failure at $t$ implies a centered complete turn
  $-a$ with $0<a<A$.
* Failure at $t+1$ implies a centered complete turn
  $a'$ with $0<a'<A'$.

The bounds $A,A'$ can depend on $x,w$ and satisfy
$2A+A'\le D$. For the reflected pair reverse the signs.

If the row is unsuccessful at both starts, the complete
turn that failed at $t$ is $-2a$ in centered turns at
$t+1$. Indeed $f(v+1)\equiv2f(v)\pmod1$ by integrality
of the first slot, and $2a<D\le1/2$ prevents wrapping.
Thus failure at $t+1$ is at the other reference. At this
second start the two complete turns have opposite signs
with sum of absolute values below $D$. The reflected pair
has the same property. Put
$$
            d(v)=\operatorname{ctr}(f(v+h)-f(v)).
$$
At the second start $Y_0-Y_1$ equals $d(t+1)$ modulo one.
The lifts of the two reference points relative to the remote
point thus lie on opposite sides of it, at total separation
less than a half turn. Therefore
$$
   0<|d(t+1)|<D,\qquad
   f(t+1+2rh)\bmod1
      \text{ lies on the open short arc joining }
             f(t+1)\text{ and } f(t+1+h).                     \tag{16}
$$

Suppose that the regions have the rule above and
$$
     .1650|\Omega_{1/3}|>2c,\qquad .1650|\Omega_{1/2}|>4c.     \tag{17}
$$
If every start in $[t,t+2h+1]$ has fewer than
$cN/\sqrt B$ successful rows, apply (4) with $\Omega_{1/3}$
on every pair of consecutive starts. At least one row in
that region fails at both starts, since the two sets of
successful rows together have fewer than $2cN/\sqrt B$
members. The row may vary between pairs. By (16),
$$
           0<|d(v)|<1/3\qquad(t+1\le v\le t+2h+1).
$$
For consecutive $v,v+1$ in this range the number
$2d(v)-d(v+1)$ is an integer of magnitude less than one.
Thus the $d(v)$ double as real numbers and have one
common nonzero sign.

Now apply (4) with $\Omega_{1/2}$ at $t,t+1$. The same
remote pair occurs at $t+2h,t+2h+1$ using row $r-1$,
by (3). The second inequality in (17) gives at least one
row $r$ unsuccessful at the first two starts for which
$r-1$ is unsuccessful at the last two. The common point
$f(t+1+2rh)\bmod1$ must then lie on both short arcs between
the points with indices $0,1$ and $2,3$, respectively, in
$$
                       f(t+1+jh),\qquad j=0,1,2,3 .
$$
But the three successive increments $d(t+1+jh)$ for
$j=0,1,2$ have the same sign, are nonzero and have
absolute values below $1/3$. They traverse three consecutive
arcs in one direction within a total length less than one.
The first and third arcs are disjoint. This contradiction
proves (1) under the stated failure rule and (17).

## 7. Finite regions and constants

Take $\xi=10^{-7}$. For large scales all the errors
$|E_i(t)|$ are less than $\xi/12$ by (8). For parameters
$l,\delta>0$ define the two reflected open triangles
$$
 \begin{gathered}
 \mathcal T_D(l,\delta)=
 \{(x,-w),(-x,w)\mid
          x,w>l+\xi,\quad 4x+2w+3\delta<D-\xi\},\\
 |\mathcal T_D(l,\delta)|=\frac{(D-6l-3\delta-7\xi)^2}{8}.
 \end{gathered}                                                \tag{18}
$$
We use this area formula only when the expression in
parentheses is positive. It follows by subtracting
$l+\xi$ from each positive coordinate. In each use of
these triangles, the failure rule will have
$$
             A=2x+\delta+\xi/6,\qquad
             A'=2w+\delta+\xi/6 .
$$
Then $2A+A'<D$ even when different references fail at
the two starts.

### Rates $.02$ and $.28$

Use $\Omega_D=\mathcal T_D(\delta/2,\delta)$ at both
values of $D$, with $\delta=.001592$ for $\lambda=.02$
and $\delta=.02230$ for $\lambda=.28$. We have
$4\sin(\pi\delta)>\lambda$. Throughout either triangle the
absolute values $v$ of the actual centered omissions satisfy
$$
                      \delta/2<v<1/4-\delta/2 .
$$
The lower bound follows from the margin in (18), and the
upper bound from $4x+2w+3\delta<1/2-\xi$, including the
errors $\xi/12$. Their signs agree with the corresponding
remote signs. For a positive omission $v$ and $0<y\le1/2$,
$$
   \mathcal G(v,y)\ge4y\sin(\pi\delta)>\lambda y,
$$
since $2v+y$ lies between $\delta$ and $1-\delta$.
For $y=-a<0$ with $a\ge2v+\delta$ use
$\sin(\pi a)\ge2a$ and
$\sin(\pi(a-2v))\ge\sin(\pi\delta)$.
Hence failure requires $-2v-\delta<y<0$.
The identity $\mathcal G(-v,-y)=\mathcal G(v,y)$ handles a negative omission,
including either endpoint of the centered interval by
the same inequalities. This proves the rule of §6.

For these choices the bounds on $c$ in (17) are
$$
    \frac{.1650}{16}(1/3-6\delta-7\xi)^2,\qquad
    \frac{.1650}{32}(1/2-6\delta-7\xi)^2 .
$$
At $.02$ these exceed $.0010810$ and $.0012402$,
respectively. At $.28$ they exceed $.00041057$ and
$.00069146$. This proves the first two rows of the table.

### Rate one

For a positive actual omission $v$ with $0<v<.05$,
the two gain quotients at positive and negative turns are
$$
  \frac{\mathcal G(v,y)}y=2\frac{\sin(\pi y)}y\sin(\pi(2v+y)),
                 \qquad 0<y\le1/2,
$$
$$
  \frac{\mathcal G(v,-a)}a=2\frac{\sin(\pi a)}a\sin(\pi(a-2v)),
                 \qquad 2v<a\le1/2 .
$$
Each quotient is log-concave on its indicated interval.
Indeed the second derivative of $\ln(\sin(\pi y)/y)$
is $1/y^2-\pi^2/\sin^2(\pi y)\le0$, and the remaining
sine is log-concave on its positive half-period. Thus
the minimum on each closed subinterval is attained at
an endpoint, also using continuity at zero in the first
quotient. At $1/2$ both quotients are $4\cos(2\pi v)>3$.

Use $\Omega_{1/3}=\mathcal T_{1/3}(l,\delta)$ with
$$
           l=.0254385,\qquad \delta=.0523323,\qquad
           \tau=.13 .
$$
In either orientation, at either time and reference the
magnitude $v$ of the omission satisfies
$$
             l<v,\qquad
             2v+\delta<1/3-2(2l+\delta)<.127<\tau .
$$
Indeed $2(2x+\delta)+(2w+\delta)<1/3-\xi$ with both
terms $2x+\delta,2w+\delta$ larger than $2l+\delta$,
and the margin covers the errors $\xi/12$. In particular
$v<.05$. The positive quotient at zero has limit
at least $2\pi\sin(2\pi l)>1.000001$. For the negative
quotient start at $a=2v+\delta$. Since $\sin(\pi a)/a$
is decreasing for $0<a\le1/2$, its value in the quotient
gives
$$
         \frac{\mathcal G(v,-a)}a
             \ge 2\frac{\sin(\pi\tau)}{\tau}\sin(\pi\delta)
             >1.0000008 .
$$
The endpoint bounds imply failure only for $-2v-\delta<y<0$
at a positive omission, with the reversed rule for a
negative one. Thus (18) again supplies the required $A,A'$.

For $\Omega_{1/2}$ take the two rectangles
$$
        (x,-w),\ (-x,w),\qquad
           .026+\xi<x,w<.05-\xi .
$$
Now $.026<v<.05$. Use the same positive quotient test,
and start at $a=1/6$ in the negative quotient. Its value
there is at least $6\sin(\pi(1/6-.10))>1.24$.
Failure therefore gives the necessary signs and bounds
$A=A'=1/6$ in §6.

The two bounds in (17) now equal
$$
      \frac{.1650}{16}(1/3-6l-3\delta-7\xi)^2>.0000057947,
      \qquad
      \frac{.1650}{2}(.024-2\xi)^2>.00004751 .
$$
Both exceed $.00000579$, as required. All decimal choices
above are finite inequalities. For instance the sine
lower bounds follow from $3.14159265<\pi<3.14159266$
and the alternating sine series through the negative
term of degree eleven on $[0,1]$. The bound $1-\rho>.1650$
follows from $\ln2<.693148$ and the positive exponential
series through degree six at $1/(8\cdot .693148)$.
This completes the proof.
