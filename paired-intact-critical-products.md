# Signed products of complete trials near the cutoff

We use Fourier tests of products of full row lists at
$O(\sqrt{\ln m})$ successive starts. One may choose the
product and the tests separately at each start, from the
whole arithmetic data. At net harmonic one the gain
bound (4) below has the same coefficient as for a single
test. Section 4 treats all net harmonics simultaneously
with only a logarithmic loss. The gains always refer to
the intact trial at frequency one. It remains open whether
these tests detect a positive discrepancy.

## 1. The tests

Use [Critical Spectrum](paired-intact-critical-spectrum.md)
with the original odd pairing, scan, strict gap $G$, legal
step $h$, uniform row $N\le r<2N$ and both references.
Recall
$$
 \begin{aligned}
 m&=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad
 R=\sqrt B,\quad b=\ln2,\quad e(y)=\exp(2\pi\mathrm i y),\\
 z(r)&=e(D_\infty(t+2rh)),\\
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
 g_i(t)&=\Re\mathbb E_r(e(U_i)-e(A_i)).
 \end{aligned}
$$
Thus $A_i$ uses the finite proper-divisor lists and
$U_i$ is their actual omission. Fix $A,C>0$, with
$C>1/(4b)+2$, and use the slot range
$$
   l_-=\lfloor\log_2(X/m)-CR\rfloor,\qquad
   l_+=\lceil\log_2(X/m)+CR\rceil .
$$
At each start allow any integral $k$ and coefficient table
$c_{\alpha,l}$, where $\alpha=(d,e')\in\{0,1\}^2$. Use
$c_{\alpha,l}=k$ through $l_-$ and zero after $l_+$.
Require $|k|,\ |k-c_{\alpha,l}|\le\exp(AR)$. Write
$$
 n_{\alpha,l}=t+2rh+dh+e'G+l,\qquad
 \sigma_\alpha=(-1)^{d+e'},\qquad
 a_c=e\left(\sum_\alpha\sum_{l\ge1}
        \sigma_\alpha c_{\alpha,l} 2^{-l} V(n_{\alpha,l})\right),
 \qquad w_c=a_c\overline{z}^k .
$$
One can keep the coefficients the same in all four columns.
The table may depend on all the data of the trial at the
start, fixed across rows. In particular $k=1$ allows
late insertions or deletions with the earlier
part intact. The gains themselves always test the original
frequency one.

Here is a version using only the full original lists.
Take any finite string of integers $a_v$ for
$0\le v\le C'R$, with $\sum |a_v|\le\exp(A'R)$,
where $A',C'$ are fixed. Then
$$
             e\left(\sum_v a_v A_i(t+v,r)\right)
$$
is, up to rotation, an $a_c$ above, taking $A,C$
sufficiently large in terms of $A',C'$. Indeed
$k=\sum_v a_v2^v$ and $c_{\alpha,l}=\sum_{v\ge l-L}a_v2^v$,
since shifting the origin changes the weights and drops
only initial integer terms. This keeps every shifted
terminal input. For the $O(R)$ boundary starts we can
use the same definitions just outside the scan, or omit
these starts in the comparisons at cost $O(R/X)$.
The analogous product of the **true**
omissions agrees with $w_c$ up to rotation by the exact
doubling identity. When $k=1$ these products therefore
compare directly to the original intact disagreement at
each row. For example $a_0=1-2a_1$ with any allowed $a_1$
uses two complete trials, including both shifted and
unshifted references. Arbitrary independent integer
combinations of prefixes with cutoffs in the layer
also fit within the stated coefficient bounds, with $k$
equal to the sum of their coefficients.

## 2. The omitted law

For $l>l_-$ put
$$
   u_{\alpha,l}=\frac1R
      \left(\ln\frac{|k-c_{\alpha,l}|X}{m\,2^l}\right)_+,
 \quad
   \tau_c(y)=\frac2R\sum_\alpha\sum_{l>l_-}
                    \mathbf1_{0<y\le u_{\alpha,l}},
$$
using zero when the coefficient difference vanishes.
This is a finite step density with uniformly bounded
height, support and variation. Let $F_c(n,v)$ be the
probability of the event that the point count is below $n$,
or it is exactly $n$ and the sum of the point locations is
at most $v$, for a Poisson point process of intensity
$\tau_c(y)\,dy$. Use $F_c(0,0)$ for the
no-point mass.

For fixed $n\ge1$, uniformly in $v$ in a bounded range, and
also at $(0,0)$,
$$
 \begin{aligned}
 \|P_Q w_c\|_2^2&=F_c(n,v)+O(\ln R/R),\\
 \mathcal L_S(w_c)^2&=F_c(n,v)+O(\ln R/R).                \tag{1}
 \end{aligned}
$$
Here $Q=m^n e^{vR}$, $S=\lfloor Q^2\rfloor$, and
$Q=S=1$ at $(0,0)$. Use the grid projections of
Critical Spectrum §1. Thus $P_Q$ keeps every Fourier
coordinate $s$ for which $s/N$ is within $W/N$ modulo one
of a fraction of denominator at most $Q$, with
$W=\lceil e^{R^{2/3}}\rceil$. Also $\mathcal L_S$ is
the largest norm on any $S$ grid coordinates. At most
a fixed number of $n$ values is used. The same first assertion
holds with $w_c$ multiplied by any unit row vector constant
on $J$ equal blocks up to the unused rows, zero on those
unused rows, as in Critical Spectrum §4. Here $J\le R^{10}$
is allowed. All errors are uniform over the tables.
For $a_c=e(kD_{j(u)}(t+2rh))$ with $C>u/b+1$ this
is the same law as for $w_u$
with $u$ replaced by $u+\ln|k|/R$, up to $O(1/R)$ in
mass, for every $1\le|k|\le e^{AR}$. Indeed the density
is the triangular one up to $O(1/R)$ in $L^1$ by counting
slots.

### Prime factors and their Fourier masses

Here are details of the uniformity. Take
$H=\lceil(C+(A+2)/b+2)R\rceil$ and
$U=m\exp((A+bC+3)R)$, and retain the labels with
$l_-<l\le\log_2(X/m)+H$. At every prime $P<p\le U$ we have
$p\nmid 2h$, so each retained input $n_{\alpha,l}$
has one row class $r_{\alpha,l,p}\bmod p$ on which it
is divisible by $p$. Use the phases
$$
   t_{\alpha,l}=\sigma_\alpha(c_{\alpha,l}-k)
                   2^{-l} n_{\alpha,l}^0 F_P(n_{\alpha,l})
$$
where $n_{\alpha,l}^0$ denotes the input at the first
row and $F_P(n)=\prod_{p\mid n,\ p\le P}(1-1/p)$ is
fixed along the progression. Merge coincident classes in
the local functions
$$
      f_p(r)=e\left(\frac1p
        \sum_{\alpha,l:\ r\equiv r_{\alpha,l,p}\bmod p}
                           t_{\alpha,l}\right).
$$
Then $\|w_c-\prod_p f_p\|_2=O(e^{-c_0R})$ for fixed
$c_0>0$ uniformly in the table. Indeed apply
[Poisson §2](paired-poisson.md#2-reduction-to-individual-large-primes)
with these labels and signs. The triangle
bounds for discarded terms use
$\sum |k-c_{\alpha,l}|X2^{-l}\ll m\exp((A+bC)R)$,
and beyond the last label the analogous sum is
$\ll m e^{-2R}$. The Euler endpoint indicators, if
not cancelling, cost only $O(m\exp((A+bC)R)/X)$.

More explicitly, put $Z=m\exp((A+bC)R)$ and let $p_*$
denote the step prime. The mean absolute phase error from
the prime and slot tails through $3m$, freezing and
linearization, apart from the endpoint terms just bounded,
is at most a constant times
$$
  m e^{-2R}/P+
   Z\big(U^{-1}+B/N+1/p_*+BNh/X+P^{-2}+B^2/N\big)
$$
by Poisson (4)–(5). Beyond $3m$ use $V(n)\le n$.
This proves the row estimate by boundedness of the units.

Let $a_p$ be the nonconstant Fourier mass on the
independent uniform residue at $p$. Define
$$
 b_p(j)=p^{-1}\sum_{r\bmod p}f_p(r)e(-jr/p),\qquad
 a_p=1-|b_p(0)|^2,\quad
 \mu_X=\sum_{P<p\le U}a_p\delta_{\ln(p/m)/R}.
$$
Then $a_p\ll R/p$, and $|b_p(j)|\ll R/p$ for $j\ne0\bmod p$,
since each $f_p-1$ is supported on $O(R)$ classes.
Uniformly on all intervals $I$ we have
$$
  \mu_X(I)=\int_I\tau_c(y)\,dy+O(\ln R/R).                 \tag{2}
$$
Indeed the total mass from $p\le mR$ is $O(\ln R/R)$ by
the hit bound. Above $mR$, collisions cost $O(1/R)$
since the $O(R)$ distinct nonzero
differences of inputs have product of logarithm $O(mR)$,
so the reciprocal sum of these collision primes is
$O(1/B)$. On all other primes expand
$1-|b_p(0)|^2$. The squared mean-increment terms cost
$O(R^2/m)$. For an individual label replace
$|e(t_{\alpha,l}/p)-1|^2$ by
$2\mathbf1_{p\le |t_{\alpha,l}|}$ in the reciprocal
prime sum for marks in $I$ at cost $O(1/B)$.
Indeed below the cutoff the cosine term costs $O(1/B)$
by [Poisson §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
on the given prime interval, with $|t_{\alpha,l}|/p\ge1$.
Above it use the bound $O(|t_{\alpha,l}|^2/p^2)$ and
partial summation. These estimates can use the full prime
interval because the sum of the collision and low-prime
costs already covers all terms restored there.
Zero labels need no estimate. Changing the cutoff to
$|k-c_{\alpha,l}|X2^{-l}$ costs $O(\ln B/B)$ since
$1/B\ll F_P\ll1$. On $y=\ln(p/m)/R\ge0$ the reciprocal mass per label is
given by $dy/(R+y)$ up to $O(1/B)$ interval error by
Mertens. Replacing it by $dy/R$ costs $O(1/B)$ on the
bounded range. The range from $P$ to $m$ costs $O(1/B)$
per label as well. Summing proves (2).
The prime estimate is uniform for every nonzero label
as $|t_{\alpha,l}|/P\ll\exp((A+bC)R)$.

### Transfer to the row grid

Apply the proof of Critical Spectrum §3, this time
retaining degrees $<J'=\lceil B\rceil$. Under the independent
law the $d$th factorial moment divided by $d!$ of the
number of hit primes is at most $C_1^d/d!$ since
$O(R)\sum_{P<p\le U}1/p=O(1)$. To transfer through
degree $2J'$ to the rows, the number of prescriptions
is at most $\exp(O(B^2))$ and each rounding costs
at most $1/N$. Thus by the stopped expansion and its
squared binomial bound in Critical Spectrum §3 the
$L^2$ error for the polynomial expansion is
$\exp(-\Omega(B\ln B))$ under both measures. The
orthogonal truncation on independent residues has no
larger error there. The two polynomials have at most
$\exp(O(B^2))$ frequencies with denominators $\le U^{J'}$
and coefficients at most $\exp(O(B^2))$, so the squared
norms of their difference under the two laws differ by
$N^{-1+o(1)}$ by the geometric sum estimate. Hence
the orthogonal truncation has the same error order
on the rows. With the block multiplier, the $L^2$ approximation loses at most
$O(\sqrt J)$ and tails outside radius $W$ in the grid
are $O(J^2/W)$ per unit mode by summation on the blocks.
Distinct modes are separated by $N^{-o(1)}$ and the
aggregate absolute cross terms are $N^{-1+o(1)}$ by
Critical Spectrum §3. These estimates still hold for
the neighborhoods of all denominators $\le Q$.

Each rational frequency of the independent product is a
sum of local frequencies $j/p$ modulo one. Its coefficient
is the product of the corresponding $b_p(j)$ by the Chinese
remainder theorem. Write $D$ for its reduced denominator.
When sampling according to the squared coefficient,
the reduced denominators select independent primes with
probabilities $a_p$. Replace by the Poisson process of
intensity $\mu_X$ at cost $O(\sum a_p^2)=m^{-1+o(1)}$.
For the event $D\le Q$, degrees below $n$ fit, degrees
above $n$ do not, and at degree $n$ test the sum of the
marks against $v$. Equation (2) implies the claimed error
against $F_c(n,v)$ by telescoping a fixed number of
convolution factors, conditioning on all other marks.
This proves the first estimate, including at $(0,0)$
by the no-selection probability.

For the second estimate use the same separated grid
windows. A degree $n$ mode
with denominator $>Q R^{10(n+1)}$ has squared mass
$\ll (O(R))^{2n}Q^{-2}R^{-20(n+1)}$. Higher degrees
have mass $m^{-2n-2+o(1)}$ or less per mode. Conversely,
all denominators $\le Q R^{-10(n+1)}$ can be included
using $O(R^2)$ nearest grid entries per mode at cost
$o(S)$ places with missed mass $O(1/R^2)$. For this
argument $n\ge1$ and no block multiplier is needed.
The larger modes outside these bounds can contribute only
$o(1/R)$ at any $S$ places by the individual bounds,
apart from their total grid tails and cross terms.
The lost strip has probability $O(\ln R/R)$ by (2) and
boundedness of the $n$-fold convolution density. At
$S=1$ only the mass of the zero mode is needed since
every other individual mode has squared mass $m^{-2+o(1)}$
or less and the zero mode lies exactly on the grid.

There is also a higher-accuracy option for the predetermined
sets $P_Q$. Replace $F_c$ by the same Poisson law for the
discrete measure $\mu_X$ of (2), with the true merged-class
coefficients. All errors above for $P_Q$ are then
$O(\exp(-c_1R^{2/3}))$ for a fixed $c_1>0$. This follows from
the actual bounds stated above and $W=\lceil e^{R^{2/3}}\rceil$
(the degree truncation gives
$\exp(-\Omega(B\ln B))$ by the factorial bound).
It remains true for $J\le\exp(R^{2/3}/10)$ blocks.

## 3. Signed tests without loss at harmonic one

Fix any bounded number of cuts, allowed to vary in the
same bounded ranges as above. At each start form disjoint
Fourier sets by differencing
the nested projections $P_Q$, starting with $P_1$ and
including the remaining frequencies at the end. Write
$p_{c,j}(t)$ for the norm of $a_c$ on each such set
and $q_{c,j}$ for the square root of the corresponding
increment of $F_c$, including the initial mass and
final remainder to one. Define
$$
  \Delta_c(t)=1-\sum_j p_{c,j}(t)q_{c,j}
             =\tfrac12\sum_j(p_{c,j}(t)-q_{c,j})^2 .
$$
Put
$$
    \Delta_*(t)=\sup_{c:\ k=1}\Delta_c(t),\qquad
    e_R=\sqrt{\ln R/R}.
$$
Allow adaptive choices of cuts inside the supremum.
With the discrete option also compute the $q_{c,j}$ from
the merged classes, and take $e_R=\exp(-c_2R^{2/3})$
for a smaller fixed $c_2>0$. For $k=1$ the identity
$a_c\overline{w_c}=z$ gives
$$
     \big\|\operatorname{pr}_V z\big\|_2
            \le 1-\Delta_*(t)+O(e_R) .
$$
Here $V$ is the block space of §2. For any unit vector
$v$ there, $\langle z,v\rangle=\langle a_c,vw_c\rangle$.
Apply Cauchy on each Fourier set and use that all
projected norms of $vw_c$ have error $O(e_R)$ by (1).

Consequently with $x_0^2=[p_0^2]$ for the **original**
intact finite phase as in Critical Spectrum, each reference
separately satisfies
$$
  \left|[\mathbb E_r e(A_i)]\right|
     \le x_0[(1-\Delta_*)^2]^{1/2}+O(e_R+1/B).            \tag{3}
$$
Also with the common weight from
[Cosine Loss](paired-intact-cosine-loss.md) and the
normalized central taper of Critical Spectrum,
$$
 \boxed{\displaystyle
 \left\langle\frac{g_0+g_1}2\right\rangle_\omega
      \ge .48455\langle2\Delta_*-\Delta_*^2\rangle-O(e_R).}  \tag{4}
$$
Indeed take $J=\lceil R^2\rceil$ or
$J=\lceil\exp(R^{2/3}/12)\rceil$ for the discrete option,
respectively. Repeat Critical Spectrum §4, keeping
the scan mean of the squared sum. In detail, either
scan mean of $|Z(t)|^2$ there equals the corresponding
mean of $\|\operatorname{pr}_V z\|_2^2$ up to
$O(J/N+Nh/X)$ by the unused rows and translations.
Thus the unweighted bound there gives (3) with
errors $O(1/J+\sqrt{J/N+Nh/X}+1/B)$ besides the
projection error. The $O(1/B)$ in (3)
is the reference correction. For (4)
use both factors $z$ in the same averaging step with
the taper as in [Hankel §6](paired-intact-hankel.md).
Here $|\mathbb E_r z(r)|\le\|\operatorname{pr}_V z\|_2+O(J/N)$
by testing against the constant on the covered rows.
Use the arithmetic mean bound on the two squared norms.
This bounds
$|\langle\mathbb E_r e(Y_i)\rangle|$
by $\langle\|\operatorname{pr}_V z\|_2^2\rangle$ up to
$O(1/J+J/N+Nh/X)$, so Cosine Loss gives (4).
Its exponentially small boundary term is absorbed since
$Nh\ll X^{.945}$. In particular the maximum
over a family of arbitrary size at each start still uses
the same weight, average and exact intact gains.

## 4. Arbitrary simultaneous harmonics

Fix a nonnegative integer $D\le\lceil AR/b\rceil$ and set
$$
     \Delta_D(t)=\sup_{1\le|k|\le2^D,\ c}\Delta_c(t)
$$
using the tables of §1 and all cuts above. The bound
$|k|\le e^{AR}$ is retained even at the last dyadic scale.
There is a uniform bound
$$
 \left\langle\frac{g_0+g_1}2\right\rangle_\omega
     \ge\frac{.48455}{D+1}\big(\langle\Delta_D\rangle-O(e_R)\big).
                                                               \tag{5}
$$
In particular the cost is logarithmic even for all adaptive
integer harmonics together. The same statement uses $D+1$
for the range $1\le |k/2^v|\le 2^D$ with $k/2^v$ integral
and one fixed $v\ge0$, if $|k|\le e^{AR}$. No penalty for
$v$ occurs.

For this argument only write $V(y)=1-\cos(2\pi y)$.
From the identity $a_c\overline{w_c}=z^k$,
$$
   \Delta_c(t)\le\mathbb E_r V(kY_i(t,r))+O(e_R)
$$
at both references. For every $y$,
$$
  \sup_{1\le k\le2^D}V(ky)\le\sum_{j=0}^D V(2^j y).
$$
If $\|2^jy\|<1/4$ for $0\le j<D$, the last term
dominates by monotonicity on $[0,1/2]$. Otherwise for
one such index the two consecutive costs sum to at
least two, since $3-c-2c^2\ge2$ for
$c=\cos(2\pi 2^j y)\in[-1,0]$.
Apply this to $2^vY_i$ and use
$2^jY_i(t,r)\equiv Y_i(t+j,r)$ modulo one. The taper
cost is $O((D+1)(D+v)/X)$ by bounded variation. Now
apply Cosine Loss to prove (5).

There is a sharper asymptotic when $D\to\infty$. Put
$$
   C_*=\sum_{n=1}^\infty V(2^{-n})=3.3946498\ldots .
$$
Then (5) holds with $D+1$ replaced by
$(2/C_*+o(1))D$, giving a signed coefficient
$(.82243\ldots+o(1))/D$ in front of
$\langle\Delta_D\rangle-O(e_R)$. To see this let $C_J$
be the minimum of $\sum_{|j|\le J}V(y_j)$ over circular
orbits $y_{j+1}=2y_j$ and $\|y_0\|\ge1/4$. Then $C_J$
increases to $C_*$. The orbit through $1/2$ with halved
predecessors gives the upper bound. A sequence of
minimizers has a subsequence converging on each finite
window. A limiting two-sided orbit of finite cost is
eventually zero because the norm doubles once all future
norms are below $1/4$. Its last nonzero entry is $1/2$,
and successive predecessors have norms at least
$1/4,1/8,\dots$, proving the lower bound.

Take $J=\lceil\sqrt D\rceil$. Whenever a high index
$\|2^jy\|\ge1/4$ as above occurs, charging $2/C_J$
times the sum of costs in a window of radius $J$ pays
for every harmonic. Use the actual $Y_i(t+j,r)$ also
for negative $j$ here. The extra $O(R)$ shifts outside
the scan pose no issue since the same infinite sums are
defined there. If no high index occurs, charge just
the endpoint as before. Thus the averaged cost factor
is at most $1+(2/C_J)(D+2J+1)$, as claimed.

## 5. Individual rational frequencies

In (3)–(5) the discrete option also allows a separate
coordinate for **each individual rational frequency**
of degree $<J'$. For reduced $\theta$ whose denominator
is a product of fewer than $J'$ distinct primes in
$(P,U]$, use
$$
         E_\theta=\{s:\|s/N-\theta\|\le W/N\},
$$
including $\theta=0$ for the empty product. Take the actual
coordinate to be the norm of the Fourier transform of
$a_c$ on $E_\theta$, and the predicted coordinate the
modulus of the product of the $b_p(j)$ corresponding to
$\theta$ in §2. Include one last coordinate on the remaining
grid frequencies, with predicted squared norm the total
mass of discarded degrees. Use $\Delta_c$ defined by
the resulting unit vectors. One may also group any of
these coordinates into larger sets by taking Euclidean
norms. The same comparisons hold with error
$e_R=\exp(-c_2R^{2/3})$ for sufficiently small $c_2>0$.

Indeed transfer with a block multiplier of norm one as
in §2. In the orthogonal truncation the absolute cross
terms of distinct modes summed over the entire grid
cost $N^{-1+o(1)}$. The total squared mass of individual
tails outside their respective windows is $O(J^2/W)$
after weighting by the original masses. The omitted
degrees and row approximation errors are smaller still,
with change of squared masses bounded in $\ell^1$ by
Cauchy. Thus the vector of squared masses has error
$O(\exp(-cR^{2/3}))$ in $\ell^1$. Taking square roots
gives the same form of bound in $\ell^2$ with smaller
$c$. The tests of §§3–4 only require this latter bound.
These predicted coordinates retain the local
arithmetic of the start, step and gap.

## 6. Prescribing the initial energy with two complete lists

For fixed $d>0$ take $s=\lfloor dR/b\rfloor$ and form
the two-start product at either reference
$$
      f_i(t,r)=e\big((1-2^s) A_i(t,r)+A_i(t+s,r)\big).
$$
Write $f_i^{\,o}$ for the same product of true omissions.
Its net harmonic is one. With $u=1/4$ the density of §2
is, up to $O(1/R)$ in $L^1$ on $y>0$,
$$
      \frac8b\big((u+d-y)_+-(u-y)_++(u-d-y)_+\big).
$$
Indeed in the first $s$ slots after $L$ the coefficient
difference has magnitude $2^s-1$, and thereafter it has
magnitude one. Each sum of indicators in §2 is therefore
a count of slots in an interval with bounded rounding error.
Thus the squared mass in the first window and also the
largest single squared Fourier coefficient of $f_i^{\,o}$ are
$$
   \exp\left(-\frac4b\big((u+d)^2-u^2+(u-d)_+^2\big)\right)
                                      +O(\ln R/R).
$$
In particular with $\rho=\exp(-1/(8b))$, $d=1/4$ gives $\rho^6$ as the limiting
mass. Varying $d$ gives every limiting mass strictly
between zero and $\rho^2$. These choices may be used
simultaneously in (3) and (4) on any fixed compact
range of positive $d$. Under exact agreement the same
limits are required for the finite products $f_i$.
We have no proof that the actual finite lists violate
any of these requirements.
