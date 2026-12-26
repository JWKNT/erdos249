# An exact comparison of cyclic alternating energies

The omitted angle at length $m$ is the unique minimum-energy
representative of its fractional parts up to a constant. This
holds for the two cubic splines below, even among integer changes
of **unrestricted height**. It gives an unconditional comparison
between the actual and omitted energies at two consecutive starts.
There is no additive error, including at the boundary rows.

## 1. The grid and the comparison

Use the [original disjoint test](paired-disjoint.md#1-the-statistic)
with either reference $i$, any allowed auxiliary prime $p_*$,
the strict gap $G$ and its original signs and odd pairing.
Write $t\in I$ for the [consecutive scan](paired-alternating.md#1-statement),
$h=3H$, $D=2h$, $P=m/10$, $N=\lfloor X^{.8}\rfloor$, $B=\ln m$.
Let $\operatorname{ctr}$ take the representative in $[-1/2,1/2)$.
Write
$$
 \begin{aligned}
 u_t(r)&=\operatorname{ctr}(D_{m,t}(2r)-D_{m,t}(i)),\\
 v_t(r)&=D_{m,t}(2r)-D_{\infty,t}(2r)-D_{m,t}(i)+D_{\infty,t}(i),\\
 A_z(t)&=z_{t+1}-2z_t .
 \end{aligned}
$$
Thus $u_t$ uses the actual proper divisors and $v_t$ is the
negative omitted tail. By the [uniform tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation)
we have $v_t=O(1/B)$. The vector $A_u(t)-A_v(t)$ is integral
because the infinite sums double modulo one when the start
advances. This holds without a hypothesis on $S$.

Take **any** interval of $M$ rows inside $[N,2N)$ with
$N/2\le M\le N$, including the whole progression.
Sampling of the row vector is cyclic with period $M$. No input
in a list is modified. Use $T_1=2\lceil m/2\rceil$. Let $T_2$
be the least even integer $\ge\sqrt2\,m$ with $(T_1,T_2)=2$.
Then $T_2=\sqrt2\,m+O(\sqrt m)$. Indeed in a length-$\sqrt m$
interval the number of integers coprime to $n=T_1/2$ is
$\sqrt m\,\varphi(n)/n+O(\tau(n))$ by inclusion-exclusion, which
is positive for large $m$ by the divisor bound and Mertens'
estimate. Put
$$
 \begin{aligned}
 Q&=\lfloor X^{.75}\rfloor,\\
 W(x)&=\sum_{j=0}^4(-1)^j\binom4j(x-j)_+^3,\\
 S_{T,q}z(r)&=\sum_{b=0}^{4T}(-1)^b W(b/T)z(r+qb),\\
 E(z)&=\frac1{2Q}\sum_{T=T_1,T_2}\sum_{q=1}^Q
                                   \mathbb E_r |S_{T,q}z(r)|^2 .
 \end{aligned}
$$
For any real linear combination $z$ of the $v_t$ and $A_v(t)$
with absolute coefficient sum at most $C$, and **every** integral
vector $y$ on the rows,
$$
              |E(z+y)-E(z)-E(y)|\ll (C/B)E(y).                 \tag{1}
$$
In particular, for fixed $C$ at large scales the energy increases
strictly unless $y$ is constant, in which case it stays the same.
For every $t,t+1\in I$ this gives
$$
 E(A_u(t))=E(A_v(t))+(1+O(1/B))E(A_u(t)-A_v(t)).              \tag{2}
$$
The same holds for the difference of these vectors at any
two starts $t\ne t'$ with successors.

Set $f(t)=\max_{\nu=0,1}\prod_{p\mid D,\ p\mid t+\nu G+m+1}(1-1/p)$.
Write $Z_z=A_z(t)$ or $A_z(t)-A_z(t')$ and put $f_*=f(t)$
or $\max(f(t),f(t'))$ accordingly. Then
$$
             E(Z_u)\ge E(Z_v)\asymp f_*^2/(m B).               \tag{3}
$$
Thus for the original smooth sums, without multiplying through
by $T^3$, one has
$$
                \max\{\sqrt{E(u_t)},\sqrt{E(u_{t+1})}\}
                          \gg f(t)/\sqrt{mB}.                   \tag{4}
$$
This follows by the triangle inequality. The same argument with
$t,t'$ distinguishes the two pairs of grids. Also $f(t)\gg1/B$
by Mertens' product estimate. The original and omitted vectors
could still agree at all sufficiently large scales. Strict inequality
in (3) requires a nonconstant integer correction.

## 2. The cyclic multipliers

Use $e(x)=\exp(2\pi i x)$,
$K_T(y)=\sum_b W(b/T)e(by)$, and
$$
 G(\xi)=\frac1{2Q}\sum_{T,q}|K_T(1/2+q\xi)|^2.
$$
This is the cyclic spectral weight. For even $T$,
$K_T(1/2)=0$ exactly, since the generating function of $W(b/T)$
is $T^{-3}(1-z^T)^4\sum_{j\ge1}j^3 z^j$, regular at $-1$.

Uniformly for $\|y\|\le 10/m$ one has
$$
                |K_{T_1}(y)|^2+|K_{T_2}(y)|^2\gg m^2 .          \tag{5}
$$
Indeed with $y=a/m$ and $|a|\le10$ the normalized sums $K_T(y)/T$
converge uniformly to the integrals of $W(x)e(\tau ax)$ for
$\tau=1,\sqrt2$. The spline is six times the fourth convolution
power of the indicator of $[0,1]$, so the transforms vanish
precisely when $\tau a$ is a nonzero integer. They have no common
zero on the compact interval.

Put $L_0=\operatorname{lcm}(1,\ldots,\lfloor P\rfloor)$, so
$L_0=X^{.1/\ln 2+o(1)}$ by the prime number theorem. Then
$$
 G(\xi)\gg m
 \quad\text{unless }\|\xi-a/d\|\le10/Q\text{ for some }d\le P.
                                                                    \tag{6}
$$
In fact Dirichlet approximation gives a reduced fraction of
denominator $d\le Q/4$ with error at most $5/(dQ)$. Off these
arcs $d>P$. For each complete block of $d$ consecutive strides,
the points $q\xi$ are a common rotation of a full grid with
perturbations at most $5/Q$. Since $d>m/10$, at least $c d/m$
of these points lie within $10/m$ of $1/2$, even for a rotated
grid. Now use (5).

Set $A=\lfloor Q/(m^2L_0)\rfloor$ and let $\tau_j$ be cyclic
translation by $j$. In the operator formulas $I$ denotes the identity. Uniformly for $1\le a_i\le A$,
$$
 \left\|\prod_{i=1}^4(I-\tau_{a_i L_0})y\right\|_2^2
                              \ll E(y)/m,                      \tag{7}
$$
using normalized row measure. By Parseval it suffices to bound
the squared multiplier by $O(G(\xi)/m)$. Off the arcs in (6)
this is immediate. On such an arc write
$\xi=a/d+\delta\bmod1$, $|\delta|\le10/Q$. Since $d\mid L_0$,
the squared multiplier is $O((Q|\delta|/m^2)^8)$.

Among the strides $Q/(200m)\le q\le Q/(100m)$ keep the multiples
of $d$, a fraction $\gg m^{-2}$ of all strides. For either $T$,
$$
   |K_T(1/2+q\xi)|\gg T(q|\delta|)^4 ,
$$
by the generating function since $Tq|\delta|\le1/4$ and
$\sum j^3z^j=z(1+4z+z^2)/(1-z)^4$ by continuation near $-1$.
It follows that $G(\xi)\gg (Q|\delta|/m)^8$, sufficient for (7).
At every nonzero grid frequency $\xi=k/M\bmod1$ we also have
$$
                   G(\xi)\gg m^{-16}(Q/M)^8.                    \tag{7a}
$$
Indeed on an arc in (6) with $\delta\ne0$ we have
$|\delta|\ge 1/(dM)$, so the preceding bound suffices.
For $\delta=0$ take $a/d$ reduced. If $d=2$, every odd stride
uses $K_T(0)\gg m$. For $d>2$, at least one $T$ is not divisible
by $d$. For $q\equiv1\bmod d$ the generating function gives
$|K_T(1/2+q\xi)|\gg T^{-3}d^{-4}$. In fact $|1-z^T|\gg1/d$
at $z=e(1/2+a/d)$, $|1-z|\le2$ and
$|1+4z+z^2|\ge2$. This proves (7a) since a fraction $\gg1/d$
of the strides are used. Off the arcs (6) is stronger.

## 3. Integer differences at two scales

For **integral** $y$ the mean absolute value of the expression
inside the norm in (7) is bounded by the same right hand side.
Put $J_0=A^{-1}\sum_{a=1}^A\tau_{aL_0}$. Averaging over four
independent translations gives
$$
        \|(I-J_0)^4y\|_1\ll E(y)/m .                            \tag{8}
$$
For long translations we use integrality once more. For independent
uniform rows $r,r'$ we have by Jensen and (7a)
$$
 \begin{aligned}
 \|y-\mathbb E_r y\|_1&\le\mathbb E_{r,r'}|y(r)-y(r')|
   \le \mathbb E_{r,r'}|y(r)-y(r')|^2\\
 & =2\|y-\mathbb E_r y\|_2^2
                 \ll m^{16}(M/Q)^8 E(y).                       \tag{9}
 \end{aligned}
$$

## 4. Uniform bounds on the omitted vector

Use the normalized operator
$\mathcal K=(2Qm)^{-1}\sum_{T,q} S_{T,q}^*S_{T,q}$ and put
$b_z=\mathcal K z$. We claim that for $z=v_t$ or $A_v(t)$,
$$
 \|b_z\|_\infty\ll 1/B,\qquad
 \|J_0^* b_z\|_\infty\ll m^2/A .                               \tag{10}
$$
The first inequality includes all wrapping rows. Reference
constants disappear. For $A_v(t)$ the remote term is exactly the
signed entering slot at $s=m+1$, multiplied by $2^{-m}$.
For $v_t$ use slots $s=m+j$ with multipliers $-2^{-m-j}$ for
$1\le j\le 3m$, at cost $O(2^{-3m})$ before applying $\mathcal K$.
So it suffices to treat the four remote inputs at a single slot
with multiplier $2^{-m}$.

For $x=Dr+\gamma$, $\gamma=t+s+\varepsilon h+\nu G$,
$\varepsilon,\nu\in\{0,1\}$, set
$f_\gamma=\prod_{p\mid D,\ p\mid\gamma}(1-1/p)$.
By the [sieve identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
each input $2^{-m}V(x)$ has an affine term and a remainder
$$
     -\frac{x f_\gamma}{2^m}
       \sum_{\substack{1<d\le4X,\ (d,D)=1\\d\mid x}}\frac{\mu(d)}d.
                                                                    \tag{11}
$$
In the affine term the coefficients multiplying $x$ and the
constant terms are unchanged on adding $h$ since every prime of
$D$ divides $h$. Hence the signed sum of these terms is constant
in $r$. At a single row (11) is $O(1/B)$ by expanding the Euler
product and using that at most $O(m/B)$ primes above $P$ divide $x$.

The operator $\mathcal K$ is the average over $q$ of combinations
of $\tau_{qj}$ for $|j|\le4T_2$, each coefficient $O(1)$
by the spline autocorrelation divided by $m$. For $j\ne0$ and
a fixed row, as $q$ varies the translated row crosses the boundary
at most once. On each piece the condition $d\mid x$ uses a single
class of $q\bmod d/(d,j)$ or none, so the overall proportion
is at most $(d,j)/d+2/Q$. Including the zero shift separately,
the first norm in (10) is bounded by a constant times
$$
 B^{-1}+\frac{m\ln X}Q+
       m\sum_{d>1,\ (d,D)=1}\frac{\tau(d)}{d^2}\ll B^{-1}.
$$
Here $\tau(d)$ counts divisors. We used
$\sum_{1\le j\le4T_2}(d,j)\ll m\tau(d)$ and
$\prod_{p>P}(1-p^{-2})^{-2}-1\ll1/(mB)$ by the prime number
theorem or partial summation of the Chebyshev bound.

For the second inequality apply $J_0^*$ first, as it commutes
with $\mathcal K$. For every base row the translated rows
$r-aL_0$ cross the boundary at most once. On each piece the
coefficient $x f_\gamma/2^m$ has bounded supremum and variation.
Since $(d,DL_0)=1$, partial summation replaces the divisibility
test by $1/d$ at cost $O(1/A)$ in the average. After summing
in (11) the error is $O(m/A)$. The new main term is once again
affine with coefficients unchanged on adding $h$, hence constant
after the signed differences and killed by $\mathcal K$.
The operator norm on bounded functions is $O(m)$, proving (10).

## 5. Exact comparison

The mixed term is $2m\langle y,b_z\rangle$. Pair $(I-J_0)^4y$
with $b_z$ first, at cost $O(E(y)/B)$ including the factor
$2m$ by (8) and (10). Each remaining term contains a positive
power of $J_0$, which can be transferred to $b_z$ by adjunction.
Subtract the mean of $y$ since $b_z$ has mean zero. By (9) and
(10) these terms together cost
$$
 O\left(\frac{m^{19}(M/Q)^8}{A} E(y)\right)
       \ll X^{-.20} E(y)
$$
since $8(.8-.75)-(.75-.1/\ln2)<-.20$. This proves (1) and (2)
including the asserted equality case.

## 6. The scale of the omitted energy

For $Z_v$ discard rows that wrap at a given stride when evaluating
the squared norm, at cost $O(m^3 Q/M)=X^{-.05+o(1)}$.
Freeze $x$ in the prefactor of (11) at $DN+\gamma$, and truncate
at $R=\lfloor X^{.05}\rfloor$. The error after applying each
spline is $O(m DN\ln X/X+m X^{o(1)}/R)$ by the elementary
divisor bound. These errors are negligible at every logarithmic
scale.

Expand the remaining divisibility conditions in characters and
discard constants. For reduced $k\bmod l$, $1<l\le R$,
$(l,D)=1$, the coefficient at frequency $Dk/l$ on the rows is
$$
 -h_l \sum_\gamma a_\gamma e(k\gamma/l),\qquad
 h_l=\sum_{d\le R,\ l\mid d,\ (d,D)=1}\frac{\mu(d)}{d^2},
 \qquad
 a_\gamma=\frac{DN+\gamma}{2^m}
           \sum_{\gamma_i=\gamma}\sigma_i f_{\gamma_i},
$$
where $\sigma_i$ are the signs at the four or eight inputs.
We have $|h_l|\ll l^{-2}$ and
$\max_\gamma|a_\gamma|\asymp f_*$. For the latter, strip the
common factor $(DN+\gamma)/2^m\asymp1$ at each point. The result
is the difference of a measure and its translate by $h$.
Before differencing, the two points for $t$ have opposite signs
and those for $t'$ have the signs reversed. Any coincidence then
has equal signs. Thus the largest absolute mass is at least
$f_*$. Telescoping in steps of $h$ recovers that mass from at
most eight nonzero coefficients.

The frequencies are distinct with spacing $\ge R^{-2}$. For
each spline and stride the squared norm on nonwrapping rows
is $(1+o(1))$ times the sum of squares of the coefficients after
applying the multiplier. Indeed each off-diagonal kernel is
$O(R^2/M)$ by geometric summation and there are at most $R^2$
frequencies. The diagonal factor is $1+O(mQ/M)$.

Each $G(Dk/l)$ lies between constant multiples of $m$. For the
lower bound use (6) since $l>P$ and $1/(lP)>10/Q$.
For the upper bound complete the stride average modulo $l$,
at cost $O(m^2 l/Q)$. Orthogonality gives $O(m)$ on the full
period since each spline index has $O(1+m/l)$ partners in its
class. Thus the squared norm is at most
$$
 O\left(m f_*^2\sum_{l>P,\ (l,D)=1} l^{-3}\right)
                      \ll f_*^2/(mB)
$$
by the Euler product and partial summation over primes.

For a lower bound use the primes $100m<p\le200m$ avoiding $D$
and every nonzero difference of two offsets. There are
$\gg m/B$ such primes, since the excluded logarithmic mass is
at most $(28\ln2+.11+o(1))m$. For each, the squared norm of the
sum over $\gamma$ on the reduced numerators is $\gg p f_*^2$
by orthogonality, losing only $O(f_*^2)$ from removing zero.
Also $|h_p|\gg p^{-2}$ since $\sum_{j\ge2} j^{-2}<1$. These
primes give the matching lower bound. This proves (3) and (4).

## 7. The individual centered measurements over a scan

The integrality needed in (1) belongs to a pair of adjacent
starts. The following two consequences concern $u_t$ itself.
First, each nonconstant integral $y$ has
$$
                         E(y)\gg m/M.                            \tag{12}
$$
If $(I-\tau_{L_0})^4 y\ne0$, this follows from (7), since at
least one entry of that integral vector has magnitude at least
one. Otherwise $y$ has period dividing $g=(M,L_0)$ by Parseval.
Its variance is $\gg1/g$ since the entries are integers and
at least two distinct values occur. Then (7a) gives
$E(y)\gg m^{-16}(Q/M)^8/L_0\gg m/M$.

Next take any $a<b$ in the scan. Put $w_t=u_t-v_t$ and
$$
 \mathcal E(z)=\sum_{t=a}^b (3/4)^{t-a} E(z_t).
$$
Then
$$
 \mathcal E(u)=\mathcal E(v)+(1+O(1/B))\mathcal E(w)
                          +O\big(m^2 (3/4)^{b-a}\big).          \tag{13}
$$
Indeed for $t\le b$,
$$
 w_t=2^{t-b}w_b-\sum_{s=t}^{b-1} 2^{t-s-1} A_w(s).
$$
In the mixed form against $v_t$, the terminal term costs
$O(m^2 2^{t-b})$ by the trivial bounds. Each $A_w(s)$ is
integral, so (1) bounds the other terms by
$O(B^{-1}\sum_{s=t}^{b-1}2^{t-s} E(A_w(s)))$.
After weighting and summing, the geometric series and
$E(A_w(s))\le 2E(w_{s+1})+8E(w_s)$ give (13).
The same comparison has zero additive error if every $z_t$
is replaced before calculating $\mathcal E$ by
$z_t-2^{t-b}z_b$. This sets the terminal term to zero,
leaves $A_w$ unchanged and uses (1) with $C\le2$.

For example, suppose $b-a\ge 10m$. If the inequality in (3)
for a single adjacent pair is strict anywhere at $a\le t\le b-5m$,
then by (12) we have $\mathcal E(w)\gg(3/4)^{t-a}m/M$.
This dominates the terminal error and (13) gives
$\mathcal E(u)>\mathcal E(v)$. If no such strict comparison
occurs, $A_w$ is constant across the rows at each of these
times. The same backward recurrence then gives
$$
 \max_{r,r'} |w_a(r)-w_a(r')|\ll 2^{-(b-a-5m)}.
$$
In particular an entire long scan of equality forces exponentially
small variation in the initial error. The argument has no
lower bound excluding zero variation.

## 8. Exact finite comparison

Run `python3 -B experiments/paired_cyclic_energy.py`. The
[check](experiments/paired_cyclic_energy.py) uses the reduced
parameters in [the disjoint example](paired-disjoint.md#6-a-finite-comparison-on-518-disjoint-intervals)
at $X=2^{22}$, $m=23$, $P=7$, $H=140$, $G=3684$, $n=3573548$,
$t=3n$, and $M=N=128$. It uses $T_1=24,T_2=34,Q=92681$.
These stride and length parameters include many wraps on the small
row interval. The comparison uses integer arithmetic throughout,
with decimals for display.

| Reference | $E(A_u(t))$ | $E(A_v(t))$ | $E(A_u(t)-A_v(t))$ |
|---|---:|---:|---:|
| 0 | 491.97372 | 0.85330 | 492.69054 |
| 1 | 503.94917 | 0.85330 | 502.45696 |

In both cases the integer correction takes values of both signs.
One can certify the energy inequality for **every** integer
correction here. Write the energy matrix as $K$ after clearing
its positive common denominator as in the script. Complete stride
periods give a lower bound $b_0$ for its nonconstant eigenvalues.
Indeed the order of every nonconstant frequency is an even
divisor of 128. Only autocorrelations at multiples of that order
survive complete averaging, all nonnegative, so we can keep just
the diagonal. The incomplete periods contribute a positive
semidefinite matrix.

For $z=A_v(t)$ the script checks
$2(\max Kz-\min Kz)/b_0<.784$. This bounds
$2|y^{\mathsf T}Kz|/(y^{\mathsf T}Ky)$ for every nonconstant
integer vector $y$. Subtract its mean and use
$\sum|y-\bar y|\le2\sum|y-\bar y|^2$ as in (9), subtracting
also the midpoint of the range from $Kz$ in the numerator.
This gives a finite strict comparison. There is no assertion
that the correction must vary at unbounded scales.
