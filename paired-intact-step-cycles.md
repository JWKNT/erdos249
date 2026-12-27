# Odd cycles of row displacements in the intact scan

The larger of the two complex mean moduli is below **$.84459$**
for almost all step primes in at least one of two fixed intervals.
Its average over the full prime range is below **$.84614$**.
These bounds keep frequency one, all rows with equal weights and
both original references.

We start from the common nonnegative functions of
[Step Average §§2–4](paired-intact-step-average.md#2-the-two-sequences-and-their-ratio).
Their arguments differ by a random row displacement. A large
part of its distribution can be arranged in triangles and
pentagons. Coloring each translated cycle with two colors forces
a monochromatic edge. We control the unequal weights at the
vertices by a simultaneous estimate over powers of two.

## 1. Statement

Use the [disjoint test](paired-disjoint.md#1-the-statistic). At
integer scale $X$ write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad P=m/10,\qquad
 \Pi=\prod_{\ell\le P,\ \ell\ {\rm prime}}\ell,\qquad H=2\Pi,\\
 M=m^3,\quad N=\lfloor X^{.8}\rfloor,\quad D=MN,\quad T=DH,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor .
 \end{gathered}
$$
Fix a legal strict gap $G$, so $m^{1.08}\le G\le .075X$.
The step primes are those $p\in[M,2M]$ with $p\nmid G+j$
for every $|j|\le3m$. Write $h=pH$. Take any integer interval
$I$ of consecutive physical starts in the scan with $T=o(|I|)$.
The full scan consists of the points $3n-3+j_0$ with $4\mid n$,
$.852X\le n\le .878X$ and $0\le j_0\le11$.

Write $\Delta_d f(t)=f(t+d)-f(t)$ and $e(x)=\exp(2\pi\mathrm i x)$.
Use the actual divisor sums
$$
 \begin{aligned}
 V(x)&=\sum_{\substack{1<d<x,\ d\mid x\\(x/d,\Pi)=1}}\varphi(d),\\
 Z_k(t)&=\sum_{l=1}^{k}2^{-l}\Delta_G V(t+l),\qquad
 D_k(t)=\Delta_h Z_k(t),\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih).
 \end{aligned}
$$
For independent uniform $t\in I$ and $N\le r<2N$ put
$$
          B_p=\max_{i=0,1}\left|\mathbb E_{t,r} e(A_{r,i}(t))\right|.
$$
The modulus is taken **after averaging over starts and rows**.

**Theorem.** Uniformly in these gaps and intervals as $X\to\infty$,

1. All but $o(1)$ in proportion of the step primes have
   $B_p<.84693$.
2. For the uniform average over step primes,
   $\mathbb E_p B_p<.84614$ for all large $X$.
3. Fix $0<\epsilon\le .016$ and $\delta>0$. In each of the
   intervals $[M,(1+\epsilon)M]$ and $[(2-\epsilon)M,2M]$
   take subsets $\mathcal S_1,\mathcal S_2$, respectively,
   each containing at least a $\delta$ fraction of its interval's
   step primes. For all large $X$,
   $$
    \boxed{\displaystyle
     \frac23\mathbb E_{p\in\mathcal S_1}B_p+
     \frac13\mathbb E_{p\in\mathcal S_2}B_p<.84478 .}           \tag{1}
   $$
   For $\epsilon\le .001$ the right side can be reduced to
   **$.84460$**, and for $\epsilon\le .0001$ to **$.84459$**.

Thus at least one interval has a vanishing fraction of exceptions
at the corresponding threshold. Otherwise one could use the exceptions in
both intervals as the sets in (1) along a subsequence. The choice
of interval may depend on $X,G,I$.

These inequalities also bound the two signed cosine averages. The
[omission law](paired-poisson.md#1-statements) and
[complete phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
would give $B_p=\rho+o(1)$ under rationality of
$\sum_{n\ge1}2^{-n}\varphi(n)$, where
$$
      \rho=\exp(-1/(8\ln 2))=.83498887288\ldots .
$$
The bounds still allow this value. Section 7 gives a limitation
of the argument at the two endpoints.

## 2. The common functions

Here is the precise input from
[Step Average §4, (9)–(10)](paired-intact-step-average.md#4-a-common-bound-for-both-parities).
Let $\nu$ be a probability distribution on step primes with
$\max_p\nu(p)\le C\ln M/M$ for any fixed $C$. This covers all
the averages in the theorem. Indeed the divisibility exclusions
remove $O(m^2)$ primes by the size of the product of the $G+j$.
The prime number theorem then gives the required counts, including
in each fixed endpoint interval.

Fix $J\ge1$ and $\xi>0$. At each $t$ there is a random probability
measure $\mu$ on pairs $(a,b)$ of complex units. Denote expectation
over the choice of $\mu$ by $\mathcal E_t$. For $0\le j<J$ set
$$
 \begin{aligned}
 x_j(\mu)&=|\mathbb E_\mu a^{2^j}|^2,&
 y_j(\mu)&=|\mathbb E_\mu b^{2^j}|^2,\\
 X_j(t)&=\mathcal E_t x_j(\mu),&
 Y_j(t)&=\mathcal E_t y_j(\mu).
 \end{aligned}
$$
These functions are common to all the primes and both references.
For $p\sim\nu$ take $n$ uniform on the integers $[pN,2pN)$
independently of $t$. Then for each $j<J$,
$$
   \mathbb E_{p\sim\nu}B_p
   \le\mathbb E_{p,n,t} X_j(t+2Hn)Y_j(t)+\xi+o(1).             \tag{2}
$$
We may work cyclically on $I$ at cost $O(T/|I|)$, absorbed in
$o(1)$. The distribution of $\mu$, including a uniform choice of
$t$, has every subsequential limit supported on laws satisfying
$$
        a/b\ \sim\ q\delta_1+(1-q)d\theta,\qquad q=\sqrt\rho,   \tag{3}
$$
where $d\theta$ is Haar probability on the circle.

The same random measure supplies every $j$. Also, for every
continuous function $f$ of a law taking values in $[0,1]$, the mean
$\mathcal E_t f(\mu)$ changes by $O(1/W)$ under $t\mapsto t+2H$,
with $W=\lfloor N^{1/3}\rfloor$, before periodization. Indeed
the first choice in $\mathcal E_t$ is a uniform block origin
$t+lH$, $0\le l<2W$, and the remaining choices depend only
on that origin. On the cyclic interval the same bound holds
in mean with an additional $O(H/|I|)$.

### Concentrating the common part

For use in (2) enlarge $x_j,y_j$ as in
[Step Average §6](paired-intact-step-average.md#6-simultaneous-doubling-and-the-final-bounds).
For fixed $\eta>0$ put $f_\eta(w)=(1-|1-w|/\eta)_+$.
Using independent draws from $\mu$, add to $x_j$ the term
$$
 \frac12\mathbb E_{\mu\otimes\mu}
 f_\eta(a_1/b_1) f_\eta(a_2/b_2)
             |a_1^{2^j}-a_2^{2^j}|^2 ,
$$
and add the analogous term for $b$ to $y_j$. Call these enlarged
functions $x'_j,y'_j$ and their $\mathcal E_t$ means $X'_j,Y'_j$.
They are bounded by one by the variance identity. They preserve
the smoothing property and can only increase the right side of
(2). The two functions of $\mu$ are continuous at fixed $\eta$.

In the limiting law (3), as $\eta\downarrow0$, the addition
to $x_j$ tends to $q^2$ times the variance of $a^{2^j}$ on
the event $a=b$. Thus the two enlarged functions in the limit
can be computed as follows. Draw $\zeta$ from the conditional
law of the common unit on that event, replace the entire common
part by $(\zeta,\zeta)$, and average the new squared means over
$\zeta$. This follows by expanding the squares. Use the same
$\zeta$ for every $j$.

For a single such replacement divide both coordinates by
$\zeta$. This preserves all squared moduli. On the complementary
law let $U,V$ denote the resulting units, with Haar ratio,
and write
$$
 A_j=\mathbb E U^{2^j},\quad C_j=\mathbb E V^{2^j},\qquad
 \gamma_j=\Re(A_j+C_j)-1,\qquad s=1-\rho,\quad \tau=2q(1-q).
$$
The squared means for the whole replacement are
$x=|q+(1-q)A_j|^2$, $y=|q+(1-q)C_j|^2$. Bessel's inequality
applied to $U^{2^j}$ against the constant and the powered ratio
gives $\Delta_j=1-|A_j|^2-|C_j|^2\in[0,1]$. Hence
$|\gamma_j|\le1+\sqrt2<5/2$ and
$$
      v=x+y-1-\rho
       =\tau(\gamma_j-\beta\Delta_j),\qquad
      \beta=\frac{1-q}{2q}.                                  \tag{4}
$$
In particular $v\ge-5\tau/2-(1-q)^2>-.5$.

## 3. Directed edges on a triangle or pentagon

Let $k=3$ or $5$. Take the equal mixture of any $k$ positive
integer lags $\ell_i=2Hn_i=O(T)$ permitting a partition into
two paths of equal total length, using one and two edges for $k=3$,
two and three edges for $k=5$. Repeated lags are allowed.
Traversing one path forward and the other in reverse gives an
odd closed walk. Each edge has distinct endpoints since its
length is negligible compared with $|I|$. We may take arbitrary
mixtures of such walks.

In this section only, fix $j$ and abbreviate $X=X'_j$, $Y=Y'_j$,
$v_t=X(t)+Y(t)-1-\rho$. Write $R_t=(1-X(t))+(1-Y(t))=s-v_t$.
Independently color each $t$ with a bit $b_t$ of probability
$(1-X(t))/R_t$ of being one, arbitrarily if $R_t=0$. Expanding the
product gives
$$
 \mathbb E_{t,i}X(t+\ell_i)Y(t)
    =\rho+\mathbb E_t v_t+
       \mathbb E_{t,i,b}R_tR_{t+\ell_i}
                         {\bf1}_{b_t=0,\ b_{t+\ell_i}=1}.     \tag{5}
$$
After $2ab\le a^2+b^2$ the last term is at most
$\mathbb E_{t,b}h_t R_t^2/2$, where
$$
 h_t=\frac1k\sum_i
  \left[{\bf1}_{b_t=0,\ b_{t+\ell_i}=1}
       +{\bf1}_{b_t=1,\ b_{t-\ell_i}=0}\right].
$$
For each coloring, put $h'_t=\max(1/3,h_t)$. Then
$$
                \mathbb E_t h'_t\le1-1/k.                     \tag{6}
$$

Indeed $\mathbb E_t h_t$ is the mean proportion of edges changing
color in a uniform translate of the odd cycle, since the two
directions of a change have equal counts at each lag.
Write $L_0$ for the number of monochromatic edges. It is always odd,
and the available slack is $\mathbb E(L_0-1)/k$.

Call the common start of the two paths the bottom and their
common end the top. On a triangle, $h_t=0$ forces the whole
triangle to be monochromatic when its bottom is $t$ with
$b_t=0$, or its top is $t$ with $b_t=1$. These two
events for the same translated triangle are disjoint. The slack
is at least $2\Pr(h_t=0)/3$.

On a pentagon permute the edges on each path uniformly.
When $b_t=0$, base the bottom at $t$. The two first edges
are both monochromatic with probability one if $h_t=0$ and
probability at least $1/2$ if $h_t=1/5$. At most one edge index
is exceptional in the latter case, and its path has at least
two edges. For $b_t=1$ use the top and the last edges in the
same way. Again these witnesses are disjoint in a translated
pentagon, since the two-edge path has a common middle vertex.
Both the bottom and the top are uniform under translation.
Either witness gives $L_0\ge3$. Thus the slack is at least
$$
           \tfrac25\Pr(h_t=0)+\tfrac15\Pr(h_t=1/5),
$$
which covers the increase on replacing $h_t$ by $h'_t$.
This proves (6).

Using $h'$ in the bound and expanding $R_t^2$ gives
$$
 \mathbb E_{t,i}X(t+\ell_i)Y(t)\le
 \rho+\frac{s^2}2(1-1/k)+
       \mathbb E_{t,b} g_{h'_t}(v_t).
                                    \tag{7}
$$
Here $g_d(v)=(1-ds)v+d v^2/2$. The two endpoint functions
at $d=1/3,1$ are convex on the whole line and increasing on
$[-.5,\infty)$. For $d\in[1/3,1]$ the function $g_d$ interpolates
these two functions linearly. This is why the lower bound $1/3$ in
(6) is useful.

## 4. A uniform bound over the powers

For any $U,V$ of Haar ratio let $v_j=\tau(\gamma_j-\beta\Delta_j)$
as in (4). Let $c_d$ interpolate linearly between
$$
             c_{1/3}=.003004,\qquad c_1=.003624.
$$
The estimate needed below is
$$
    \frac1J\sum_{j<J}
      \max_{1/3\le d\le1}\big\{g_d(v_j)/\tau-c_d\big\}
                                              \le O(1/J).     \tag{8}
$$
The constant is absolute. In particular the maximizer can change
at each power, even after seeing the law. Section 6 proves (8).

Apply (7) to the enlarged functions from §2 and subtract
$\tau c_{h'_t}$ from the nonlinear term. The remaining term
is bounded above by
$$
   \mathcal E_t \max_{1/3\le d\le1}
     \{g_d(x'_j(\mu)+y'_j(\mu)-1-\rho)-\tau c_d\}
$$
by convexity. This maximum is a continuous convex function of
the sum, since only the two endpoints are needed. This step
removes the coloring before any passage to a limit. The
subtracted constant costs at most $\tau c_{1-1/k}$ in mean
by (6), since $c_d$ is increasing and affine.

For fixed $J,\xi$, take a subsequential limit of the distribution
of $\mu$ along a subsequence attaining the upper limit of the
quantity being bounded. The last display after averaging over
$t$ passes to the limit by continuity. Now let $\eta$ decrease
to zero by bounded convergence. Use convexity again, this time
over the draw of $\zeta$ on the common part from §2. We obtain
the expression in (8) multiplied by $\tau$, after averaging
over $j$ and the limiting laws and draws. It costs $O(1/J)$.
All these steps require only the marginal distribution of a
single conditional law.

For any remaining displacements, use $2xy\le x^2+y^2$ and
translation invariance to bound the product average by
$\mathbb E_t[(X'_j)^2+(Y'_j)^2]/2$. Apply Jensen and the
same limiting argument. After the draw on the common part,
the full law has ratio (3) and the expression to average
over $j$ is
$$
      \tfrac12\left(|q+(1-q)A_j|^4+|q+(1-q)C_j|^4\right).
$$
By [Sharp Grid §1, (1)](paired-grid-sharp.md#1-weighted-theorem)
at exponent four and equal weights it is at most
$J_*+O(1/J)$ in mean, where $J_*=(1+\rho^2)/2$.

Consequently the following constants bound the three parts of
a mixture in (2), up to the errors just given.
$$
 \begin{aligned}
  B_3^*&=\rho+s^2/3+\tau(c_{1/3}+c_1)/2<.84458731,\\
  B_5^*&=\rho+2s^2/5+\tau(3c_{1/3}+7c_1)/10<.84642210,\\
  J_*&<.848603209 .
 \end{aligned}                                               \tag{9}
$$
They apply respectively to the uniform edge of a triangle, the
uniform edge of a pentagon, and any remaining mass. The mixture
is over displacements independently of $t$ and $j$.
All bounds are uniform in the displacements, so the mixtures may
vary with scale. An $o(1)$ total variation error in the lag law
costs $o(1)$ by boundedness. After taking limits as above, send
$\xi$ to zero and then $J$ to infinity.

## 5. Decomposing the displacement laws

Work in units of $2H$, so an edge has index $n$. A weight $w$
on a random walk of $k$ edges below contributes $kw$ to the
probability law of $n$, with each edge contributing $w$ times
its marginal law. This convention will be useful in verifying
the packing for uniform primes.

### The endpoint mixture

Let $\mathcal A$ be the integer points of
$[(1+\epsilon)D,(2-\epsilon)D)$, with
$m_0=|\mathcal A|=(1-2\epsilon)D+O(1)$. At every lower prime
the interval $[pN,2pN)$ contains $\mathcal A$, with conditional
probability per point at least $1/((1+\epsilon)D)$. At every
upper prime it contains all $2a$ and $2a+1$ for $a\in\mathcal A$,
up to at most two boundary points, with probability per point
at least $1/(2D)$. Thus one can take a common component of mass
$$
                 w=\frac{1-2\epsilon}{1+\epsilon}
$$
up to $O(1/D)$, preserving the weights $2/3,1/3$. In this
component the lower index is uniform on $\mathcal A$ and the
upper index is $2a$ plus a uniform bit for $a$ uniform there.
The smoothing property in §2 allows dropping the bit at cost
$o(1)$. We now have exactly the equal mixture of the three
indices $a,a,2a$. Hence the upper limit of the left side of
(1) is at most $w B_3^*+(1-w)J_*$. This gives all three
thresholds in part 3 of the theorem.

### Arbitrary prime weights

We will use a coupling of three copies of the uniform integer
law on $[-a,a]$ with sum zero. Take $u$ uniform there and set
$v=u+a$ when $u\le0$, $v=u-a-1$ otherwise. Then $v$ is uniform,
and $-u-v$ is uniform as well, by considering the two parities.
The triple can be used in any signed sum by negating the
variables whose signs are negative. Two copies with sum zero
are obtained by taking opposite values.

For each $p$ separately put $L_1=\lfloor pN/13\rfloor$.
The two integer blocks
$$
             [13L_1,19L_1],\qquad[22L_1,26L_1]
$$
lie in $[pN,2pN)$ up to $O(1)$ boundary points. Their relative
masses are $6/13,4/13$ up to $o(1)$. Couple three copies of
the first block with two of the second. The centers close since
$3\cdot16L_1=2\cdot24L_1$, and the offsets sum to zero on each
side by the preceding couplings. Hence $10/13$ of the law is
covered by pentagons up to $o(1)$ in total variation, also
after mixing the primes. This yields
$$
 \limsup\mathbb E_{p\sim\nu}B_p\le (10B_5^*+3J_*)/13<.84693 .
$$
If part 1 failed, the uniform distribution on the exceptions
along a subsequence would satisfy the weight bound in §2,
giving a contradiction.

### Uniform primes

For uniform step primes the probability of integer $n$ is
$$
 \frac{1}{D}\left(f(n/D)+o(1)\right),\qquad
 f(x)=
 \begin{cases}
   \ln\min(x,4/x)&1\le x\le4,\\
   0&\text{otherwise}.
 \end{cases}                                                 \tag{10}
$$
Indeed the probability times $D$ is the average of
$u^{-1}{\bf1}_{u\le n/D<2u}$ over $u=p/M$. The prime number
theorem with partial summation gives (10) uniformly in the
endpoints, and the exclusions are negligible.

Let $Q=12$, and let $L_2=D/Q+O(1)$ be an odd integer. At grid
index $i$ use the law of $iL_2$ plus the sum of two independent
integer uniforms on $[-(L_2-1)/2,(L_2-1)/2]$. Its probability
at $n$ is
$$
                L_2^{-1}(1-|n/L_2-i|)_+ .
$$
A tuple of three or five grid indices whose centers close gives
a random triangle or pentagon with these marginals. In each
of the two sets of offsets, close a signed triple and add an
opposite pair in the five-edge case. The sets are independent
of one another. This gives exact integer equalities.

The array of walks in the
[verifier](experiments/paired_intact_step_cycles.py) lists
$34$ tuples with weights in millionths. Each row gives the
weight followed by the indices of the longer path, then the
shorter one. The verifier checks all closing equations. The
total weights for triangles and pentagons are respectively
$$
                  w_3=.055993,\qquad w_5=.165316 .
$$
If $m_i$ is the weight of occurrences of index $i$, counting
multiplicity, the check gives $Qm_i\le f(i/Q)$ for all $i$.
Only $Q<i<4Q$ occur. For the logarithm the code uses a strict
lower bound from the first fifteen positive terms of
$2\operatorname{atanh}((y-1)/(y+1))$ at
$y=\min(i/Q,4Q/i)>1$.

It follows that the proposed edge probabilities at $n$, multiplied
by $QL_2$, are bounded above by the linear interpolant of $f$
at $n/(QL_2)$. The interpolant lies below $f$ on $[1,2]$ by
concavity. On $[2,4]$ the second derivative is at most $1/4$,
so the pointwise excess is at most $1/(32Q^2)$. Since
$QL_2=D+O(1)$, by (10) the total positive excess over the
available probabilities is at most $1/(16Q^2)+o(1)$.

To remove this excess, mark an edge at $n$ with probability
equal to the positive excess there divided by its proposed
aggregate probability, taking zero for a zero denominator.
Discard the whole walk if any of its edges is marked. The
remaining aggregate edge probabilities are bounded pointwise
by the actual finite-scale probabilities of $n$. By the union
bound the weight of walks lost is at most the total positive
excess. Assign the remaining unused probability to the arbitrary
part of (9).

With $r_k=k(J_*-B_k^*)$ this gives
$$
 \limsup\mathbb E_p B_p
   \le J_*-w_3r_3-w_5r_5+\frac{\max(r_3,r_5)}{16Q^2}
   <.84614 .                                                 \tag{11}
$$
For the numerical check one may replace all three constants
in (9) by outward upper bounds before computing the savings
$r_k$. This amounts to bounding every surviving mixture by
the same upper bounds. This proves part 2.

## 6. The estimate on laws and its integer certificate

We prove (8). All decimals in the certificate are exact rationals.
Put $\lambda=.0988$ and $\alpha=.39$. The
[sharp potential inequality (4)](paired-grid-sharp.md#2-a-potential-on-laws)
on the Haar component, summed over $j$, gives
$$
                 \sum_{j<J}(\gamma_j-\lambda\Delta_j)\le6 .   \tag{12}
$$
We will deduct the same multiple $\alpha$ of this expression at
both endpoint values of $d$. This retains a contribution from
the deficit $\Delta_j$ in (4).

### Secants at the conditional mean

At a given time write $z=-\gamma_j\in[-1/2,5/2]$.
For $d=1/3,1$ we have
$$
 \frac{g_d(v_j)}{\tau}-\alpha(\gamma_j-\lambda\Delta_j)
                 \le -F_d(z),                                \tag{13}
$$
where
$$
 \begin{aligned}
  F_d(z)
   &=\min_{\substack{u\in\{0,1\}\\ r\in\{\rho_-,\rho_+\}}}
      \left[(1-d(1-r))x-\frac{d\tau_+}2x^2
                                -\alpha(z+\lambda u)\right],\\
  x&=z+\beta_- u,\\
  \rho_-&=.834988872,\quad \rho_+=.834988873,\qquad
  \tau_+=.157576766,\quad \beta_-=.04717930.
 \end{aligned}
$$
Indeed the left side of (13) is convex in $\Delta_j$ for fixed
$z$, so we can take the maximum at $u=0,1$. Replacing $\beta$
by its lower bound $\beta_-$ increases the argument of $g_d$
from $-\tau(z+\beta u)$ to $-\tau x$. Both arguments exceed
$-.5$. Now expand, using the upper bound $\tau_+$ in the
quadratic term after division by $\tau$, and the worse of the
two bounds on $\rho$ in the linear term. This proves (13).

The function $F_d$ is concave as a minimum of concave functions.
On each subinterval $[l,r]$ of the mesh in the verifier take the
secant $K(z)=m z+b$ of $F_d$. The mesh in hundredths covers
$[-50,250]$. Write $U^{2^j}=e(x)$ and $V^{2^j}=e(x-w)$,
using $x$ now for a phase, and put
$$
   L_0(x)=1-\cos(2\pi x),\qquad
   C(w,x)=L_0(x)+L_0(w-x)-L_0(w).
$$
Since $w$ is Haar modulo one, $\mathbb E C=z$. For the
subinterval containing this **mean** we have
$$
                   F_d(z)\ge K(z)=\mathbb E K(C).
$$
It is important that one secant is used across the entire
conditional law, including values of $C$ outside that interval.

### One potential for all the secants

Lift $w$ to a Haar variable on $\mathbb R/(128\mathbb Z)$ by
taking an independent uniform integer part initially. Double
both $w,x$ at each time by the map $\mathcal T(w,x)=(2w,2x)$.
The enlarged $w$ marginal remains Haar. At time $j$ the ratio
$U^{2^j}/V^{2^j}$ is $e(w)$ at the current phase. The verifier constructs
one potential $P_*$, with $|P_*|<100$, for which every secant
for $d$ satisfies
$$
      \mathbb E[ K(C)+P_*-P_*\circ\mathcal T]\ge-c_d           \tag{14}
$$
under every law with that marginal. In particular (13) implies
$$
 \max_{d=1/3,1}\{g_d(v_j)/\tau-c_d\}
 \le \alpha(\gamma_j-\lambda\Delta_j)
                  +\mathbb E[P_*-P_*\circ\mathcal T].
$$
The maximum equals the maximum over the full interval by affine
dependence on $d$. Summing, the potential telescopes and (12)
gives (8) with upper bound $(6\alpha+200)/J$.

### Verification of (14)

Run the [verifier](experiments/paired_intact_step_cycles.py)
with Python 3. It uses only the standard library, with unbounded
integers and rational arithmetic.

~~~sh
python3 experiments/paired_intact_step_cycles.py
~~~

Use $R=256$ and $S=2^{24}$. The trial table has $128R$ rows in
$w$ and $R$ columns in $x$, both with spacing $1/R$. The code
generates it by 26 backward iterations using the smaller of the
two rewards $F_d(C)$ and a row normalization. Only the resulting
integer entries enter the verification. Divide them by $S$ and
interpolate on triangles with diagonal of constant $x-w$, taking
periodic boundary conditions.

On the grid of spacing $1/(2R)$, both $P_*$ and
$P_*\circ\mathcal T$ are affine on every fine triangle. At a fine
vertex the first is a coarse value or a midpoint, and the second
is a coarse value. Round the initial midpoint down in integer
units, which is safe in a lower bound. For $K(C)$ the barycentric
rounding of a point to fine vertices gives variance at most
$1/(16R^2)$ in each of $x,w,w-x$, since all three coordinates
vary over one grid spacing and round without bias in local
coordinates. Each cosine has second derivative of absolute
value at most $4\pi^2$. The interpolation error for $C$ is at
most $3\pi^2/(8R^2)$.

At the fine vertices the verifier computes $L_0$ from the
degree-44 Taylor polynomial on $[0,\pi]$, with a rational
approximation to $\pi$ bracketed by Machin's identity and
alternating series. Before conversion to integer units the
error is less than $1/S$, using $\pi^{46}/46!$ and the error
in the argument. After truncation the error in $C$ is below
$6/S$. Each exact secant slope lies in $(0,2/3)$. The slope
is rounded down to a multiple of $10^{-8}$, with the original
intercept retained. This change costs at most
$(5/2)10^{-8}$ because it can be made at $z=\mathbb E C$.

For each rounded slope, minimize over the fine columns in each
row and take the arithmetic mean of the minima, including the
exact intercept. The linear interpolant of the row minima is
a lower bound on each fine triangle, since the barycentric
weights on the two rows have fixed totals at a given $w$.
Its integral under the uniform row marginal is precisely the
arithmetic mean just computed.

For efficiency, on a fixed row each column is treated as a
line in the integer slope parameter $t=10^8 m_{\rm rounded}$.
If $c$ is the integer sample of $C$ and $b_0$ is the integer
potential difference, the line is $ct+10^8 b_0$. Process the
lines in order of nonincreasing $c$, keeping only the lower
envelope. When a line of smaller slope is added, it can become
minimal only on a final interval. Its first winning integer
against the last retained line is given by the ceiling of their
crossing abscissa. Pop a line if that integer is at or before
the beginning of its interval. For tied slopes keep the lower
intercept. This computes the minima exactly.

The largest negatives of the resulting arithmetic means over
the secants are, respectively for $d=1/3,1$,
$$
       \frac{8152044458516953}{2748779069440000000},\qquad
       \frac{1231863065870203}{343597383680000000}.
$$
Adding
$$
   \frac23\left(\frac{3\pi^2}{8R^2}+\frac6S\right)
                                  +\frac52\,10^{-8}
$$
gives values below $.003004$ and $.003624$. This proves (14).

The same verifier checks the packing weights and all the
numerical thresholds in §§1–6. It bounds $\ln2$ by the first
18 terms of $2\operatorname{atanh}(1/3)$ with a geometric
tail, then bounds $q=\exp(-1/(16\ln2))$ by the alternating
exponential series. The bounds on $\rho,\beta,\tau$ follow
by rational arithmetic.

## 7. A limitation at the endpoints

In the [free scalar example of Step Average §8](paired-intact-step-average.md#8-a-limitation-with-the-true-omission-field)
take the square wave $\sigma$ of period $8T$. The construction
there keeps the actual omissions and uses one freely chosen
complete unit $e(2^t\theta)$ at a fixed gap and scale. It gives
the signed mean
$$
           \mathbb E_{t,r}\rho^{1-\sigma(t+2rh)+\sigma(t)}
                +o(1)
$$
for either reference, uniformly in the step. The proof applies
unchanged to this period, since the frequency of switches is
$O(1/T)$ and the row range has only a bounded number of pieces
of constant sign.

Measure displacement in units of $2T$. Blocks of each sign have
length two. For $1\le x\le2$ the limiting fraction of different
signs is $x/2$ at displacement $x$ and $2-x$ at displacement
$2x$. Their mixture of weights $2/3,1/3$ has mismatch fraction
exactly $2/3$. Each direction of a change has half that frequency.
Equal signs contribute $\rho$ and opposite signs average to $J_*$.
Thus the ideal endpoint mixture attains
$$
        \rho+\tfrac23(J_*-\rho)=\rho+s^2/3=.8440650969\ldots .
$$
For the actual endpoint intervals the difference is
$O(\epsilon)+o(1)$ by the Lipschitz dependence of the mismatch
fraction on displacement. This illustrates the loss that can
remain when the scalar is free. The totient series fixes that
scalar arithmetically.
