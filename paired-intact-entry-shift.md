# A translation test for the entire odd difference at a prime entry

At two consecutive scales use only the original trials.
Either the weighted signed gains at the lower scale are
positive by a specified amount at both references, or at
the upper scale the autocorrelations of the **whole odd
difference** and of its omission are separated by a constant
at one translation. This uses a subset of starts of relative
size $\asymp1/\ln m$, with $m$ the bit length. No divisor,
column, row or slot is deleted.

The same distinction holds for the finite reference.
The two actual changes can therefore cancel after subtracting
that reference. We do not prove a nonzero gain for this final
subtraction.

## 1. Original trials and bounds

Use [Raw Covariance §1](paired-intact-raw-covariance.md),
with $m=10p$, $p$ prime, $X_+=X=2^{m-1}$ and $X_-=X-1$.
Write $B=\ln m$ and take a common legal gap $G$ with
$p\nmid G$. Use the same legal step prime $q$ on both
scales, uniform on the intersection of the two legal pools.
This keeps a proportion $1-o(1)$ of each pool. In particular
$q\asymp m^3$, $q\nmid G+j$ for $|j|\le3m$.
Let $\Pi_-$ be the product of primes below $p$,
$\Pi_+=p\Pi_-$ and $h_\pm=2q\Pi_\pm$.

As usual write $e(u)=\exp(2\pi\mathrm i u)$ and set
$$
 \begin{aligned}
 V_\pm(y)&=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi_\pm)=1}}\varphi(d),&
 Z_{\pm,k}(s)&=\sum_{n=1}^k2^{-n}\Delta_G V_\pm(s+n),\\
 D_{\pm,k}&=\Delta_{h_\pm} Z_{\pm,k},&
 \Delta_b F(t)&=F(t+b)-F(t).
 \end{aligned}
$$
Let $I=[2.557X,2.633X]\cap\mathbb Z$.
Write $\mathbb E_t$ for the uniform mean there.
At the upper scale put $N=\lfloor X^{.8}\rfloor$,
$L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor$,
$x=t+2rh_+$ and $s=t+i h_+$ for $i=0,1$.
Use the four turns
$$
 \begin{aligned}
 A(t,r)&=D_{+,L}(x),& U(t,r)&=A(t,r)-D_{+,\infty}(x),\\
 T_i(t)&=D_{+,m}(s),& U_i^*(t)&=T_i(t)-D_{+,\infty}(s).
 \end{aligned}
$$
The original comparison uses $A-T_i$ against $U-U_i^*$.
For $E\subset I$ put
$$
      R_q(F)=\mathbb E_{t\in E}\mathbb E_{N\le r<2N}
                        e(\Delta_{2h_-} F(t,r)).
$$
Only $t$ is shifted. Both starts are in the original scan.

**Theorem.** Fix $0<\epsilon<.1$. For each sufficiently
large scale as above and every indicated gap there is a
set $E$, independent of $q$ and $r$, of relative size
$\delta=|E|/|I|\asymp_\epsilon 1/B$.
At least a proportion $1-\epsilon$ of the common legal
primes satisfy at least one of the following.

* Both signed gains at the lower scale, with the common
  [Four Advances](paired-intact-four-advances.md) weight
  and central taper, exceed $\epsilon\delta/100$.
* At the upper scale,
  $$
    |R_q(A)|<\epsilon,\qquad |R_q(T_i)|<\epsilon
                    \quad(i=0,1).                              \tag{1}
  $$

For **every** common legal prime,
$$
     R_q(U)=\rho^2+o(1),\qquad R_q(U_i^*)=1+o(1),\qquad
                 \rho=\exp(-1/(8\ln2)).
                                                                    \tag{2}
$$
Thus the second alternative compares the actual and omitted
odd differences under exactly the same sampling. For example
$\epsilon=.05$ gives gaps in real parts greater than $.64$
and $.94$, respectively. Under rationality the changes of
the two complete readings are identical modulo one at
sufficiently large scales. This allows both (1) and (2).

## 2. Erasing one prime in a linear range

Here is the estimate used for the erasure. Fix $c>0$
small. Let $\mathcal W$ contain at least $c_0 m/B$
primes in $[p/2,p)$, with absolute $c_0>0$. Give these
primes weights proportional to $1/w$ and normalized to
total one, denoted $\mu_w$. Uniformly when
$2^{cm/2}\le |D|\le 2^{3cm}$,
$$
 \mathbb E_q\left|\sum_{w\in\mathcal W}
             \mu_w e(qD/w)\right|^2
                       \ll_{c_0} c+o(1).                       \tag{3}
$$
Here the implied constant is independent of $c$.

To see this put $J=\lfloor m^{.01}\rfloor$.
For fixed $w_0$ consider all $w$ with
$$
        \|b(D/w-D/w_0)\|\le m^{-2.5}
                      \quad\text{for some }1\le b\le J^2 .
$$
Their total weight is $O_{c_0}(c)+o(1)$. Indeed for each
such $w$ there is a rational $v_w$ of denominator
$\le J^2$ with
$$
        |D-wD/w_0-wv_w|\le m^{-1.5}.
$$
Take $v_{w_0}=0$. All points $(w,wv_w)$ are collinear.
For any three the determinant with a column of ones
is $O(m^{-.5})$ by the last display, and a nonzero
determinant has modulus at least $J^{-6}$.

If there is a second point, the intercept is within
$O(m^{-.5})$ of $D$, so is nonzero. From any two points
its expression is
$ww'(v_w-v_{w'})/(w'-w)$, up to sign. The denominator
before reduction is prime to $w,w'$, so its reduced
numerator is divisible by **every** prime in this group.
Its log magnitude is $O(cm+B)$, proving the weight claim.

For completeness majorize the primes on $[m^3,2m^3]$
by
$$
             S(n)=\left(\sum_{d\mid n,\ d\le J}\lambda_d\right)^2
$$
with $\lambda_1=1$, $|\lambda_d|\le d$ and
$\sum S(n)\ll m^3/B$. To construct them let
$G_J=\sum_{k\le J}\mu(k)^2/\varphi(k)\gg\ln J$ by
the squarefree density, with $\mu(k)$ the Möbius function.
Use
$$
    y_k=\mu(k)/(\varphi(k)G_J),\qquad
    \lambda_d=d\sum_{k\le J,\ d\mid k}\mu(k/d)y_k .
$$
The coefficient bounds are immediate, and the main
density on expanding the square is
$\sum_{k\le J}\varphi(k)y_k^2=1/G_J$
by the divisor identity for the gcd and inversion.
Rounding costs $O(J^4)$.

Average the nonnegative square in (3) over all integers
with this majorant, dividing by the number $\gg m^3/B$
of common legal primes. In the expansion the pairs just
counted cost $O_{c_0}(c)+o(1)$. For each other pair,
geometric summation on every progression of modulus
$\operatorname{lcm}(d,d')\le J^2$ costs $O(m^{2.5})$.
The normalized error is $O(J^4 B m^{-.5})=o(1)$.
This proves (3).

## 3. Selecting the starts

Put $F(y)=\prod_{w<p,\ w\mid y}(1-1/w)$ over primes,
$P_0=2\Pi_-$, and
$$
       C(t)=-P_0\sum_{v\ge1}2^{-v}
               \Delta_G(\mathbf1_{p\mid y} F(y))_{y=t+v}.
$$
By [Disjoint (2)](paired-disjoint.md)
$$
       D_{+,\infty}(t)=\Delta_{h_+}Z_{-,\infty}(t)+q C(t).      \tag{4}
$$
The coprimality terms cancel under $\Delta_{h_+}$
and $h_+/p=qP_0$. In particular $C$ is periodic modulo
$\Pi_+$.

Among primes $w\in[p/2,p)$ classify $w$ by whether it
divides $G+e$ for some $|e|\le m$ with $p\mid G+e$,
and if so by $e$ itself. There are boundedly many classes,
and at most one such $e$ per prime since nonzero differences
are multiples of $p$ by a factor at most 20 in magnitude.
Take a largest class $\mathcal W$, as in §2 for an
absolute $c_0>0$ by the prime number theorem.

In the absence of a collision put $\sigma=0$. Otherwise
$p\nmid G$ implies $e\ne0$. Use $\sigma=0$ if $e>0$
and $\sigma=G$ if $e<0$. Thus a collision between the
two sides, for both $p$ and a member of $\mathcal W$,
can only put a companion **later** than the target at
side $\sigma$.

Fix $0<c<.001$ small depending on $\epsilon$. Use the
integers
$$
        n\in[\log_2 P_0-2cm,\log_2 P_0-cm].
$$
This interval lies inside $[1,m]$ by the prime number
theorem and has length less than $p$. Let $E$ consist of
those $t\in I$ for which some such $n$ gives an odd
$y=t+\sigma+n$ divisible by $p$ and at least one
$w\in\mathcal W$. The index $n$ is unique. By CRT,
$$
         \delta=(1+o(1))\frac{cm}{2p}
                    \sum_{w\in\mathcal W}1/w\asymp c/B .
$$
Indeed $\Pi_+=X^{.1/\ln2+o(1)}$, so replacing $t$
by independent uniform prime residues costs a power
saving, and multiple hits in $\mathcal W$ cost
$O(1/B)$ relatively.

## 4. A small first harmonic on the selected starts

We prove
$$
       \mathbb E_q\left|\mathbb E_{t\in E}
             e(q\Delta_{2h_-} C(t))\right|\ll\sqrt c+o(1) .     \tag{5}
$$
Truncate $C$ at $m$ at cost $O(qP_0 2^{-m})=o(1)$ in
the phase. Sample $n$ uniformly as in §3 and use
independent uniform prime residues for $t$ conditional
on the parity and the required $p$ hit. Sample $w$
independently with weights $\mu_w$ from §2. Replace
$t\bmod w$ by the residue forcing $w\mid y$. By §3,
this produces the required law up to $o(1)$ total
variation on residues. In fact the only change from
conditioning on at least one hit in $\mathcal W$ is
weighting by the number of hits, plus CRT rounding.

Consider all labels through $m$ divisible by $p$ at
$t$ and $t+2h_-$. Each list has at most 20 entries.
The old residue before replacement misses all of them
at $w$ except with probability $O(1/m)$. At $t$ the
new assignment affects the target and at most one
companion on the other side at depth $n+|e|$ as in §3.
Indeed joint hits on the same side would need indices
differing by at least $pw>m$.

At $t+2h_-$, since $w\mid h_-$, a new hit at $w$
could only occur at one of $O(1)$ indices per side for
fixed $w,n$. For each such index membership in the
$p$ list specifies one class of $q\bmod p$, since
$2h_-=2qP_0$. The proportion of common legal primes
in these classes is $O(B/m)$ by counting integers.
Hence we may ignore these cases in (5).

Up to this negligible exceptional mass the replacement
multiplies the original character by $e(qD/w)$, with
$D$ equal up to sign to
$$
         P_0\,2^{-n}
             \big(F(y)-2^{-|e|}F(y')\big),
$$
omitting the second term if there is no companion $y'$
in range. Here $F$ is computed **before** replacement.
In particular $D$ is independent of $w$ and $q$ at a
given $n$ and original residue vector. The companion
when present is the same throughout $\mathcal W$.

By Mertens' theorem $F(y)\gg1/B$, so a companion
with $|e|>B$ is negligible in the bracket. For $|e|\le B$
the bracket cannot vanish. If the odd prime supports differ,
the largest prime in their symmetric difference survives
in the denominator on one side after common factors
are canceled, since every smaller prime contributes a
smaller numerator. For identical odd supports,
$F(y)\ge F(y')$ since $y$ is odd. The expected log of the
product of the two denominators is $O(B)$ by summing
$\ln\ell/\ell$ over old primes $\ell$, with a bounded
extra cost for parity. Thus with probability $1-O(1/B)$
the nonzero bracket has modulus at least $\exp(-O(B^2))$.
Consequently $2^{cm/2}\le|D|\le 2^{3cm}$ off a set of
vanishing probability.

For each original residue vector and $n$, the original
character is a unit depending on $q$ but independent of the
sampled $w$. Take the absolute value after averaging over
$w$, then use Cauchy–Schwarz in $q$ and (3). This proves
(5). Fix $c$ sufficiently small so the left side of (5)
is at most $\epsilon^2/4$ for large $m$. For all but an
$\epsilon/2$ fraction of $q$, the inner modulus is
at most $\epsilon/2$.

## 5. Transfer at the two original scales

For each $q$ write $\eta_q=\min_i\bar H_{-,i}$, where
$H_{\pm,i}$ is the row mean distance to an integer of
the difference of the two complete turns at that scale,
as in [Odd Covariance](paired-intact-odd-covariance.md).
The bar denotes the central taper there. If the first
alternative fails, Four Advances gives
$\eta_q\le\epsilon\delta/200$ for large $m$.
The boundary error is exponentially small in a power
of $X$. The two tapers and the uniform measure on $I$
differ by $O(X^{-.05})$ in total variation, even after
translations by $O(Nh_+)$ since $Nh_+=X^{.94427\ldots+o(1)}$.

For $|u|\le p+1$, uniformly after such translations $b$,
$$
   \mathbb E_t\|\Delta_{2u h_-} D_{-,\infty}(t+b)\|
                 \le 2\eta_q+O(X^{-.05}).
$$
Compare two lower remote rows distance $u$ apart to the
same minimizing reference, average over their overlap,
and translate back as in Odd Covariance §6. The overlap
loss is $O(p/N)$. As $p$ is odd, the identity
$$
 \begin{aligned}
 \Delta_{2h_-}\Delta_{h_+}Z_{-,\infty}(t)
    &=D_{-,\infty}(t+p h_-)-D_{-,\infty}(t+h_-)\\
    &\quad +D_{-,\infty}(t+(p+1)h_-)-D_{-,\infty}(t)
 \end{aligned}
$$
bounds the mean norm on the left by $4\eta_q+O(X^{-.05})$.
By (4) and periodicity, for $b=2rh_+,i h_+$,
$$
 \mathbb E_t|e(\Delta_{2h_-}D_{+,\infty}(t+b))-z(t)|
           \le8\pi\eta_q+O(X^{-.05}),\qquad
             z(t)=e(q\Delta_{2h_-} C(t)).                         \tag{6}
$$

Uniformly in $t$,
$$
          \mathbb E_r e(\Delta_{2h_-} U(t,r))=\rho^2+o(1).
$$
This follows from [Poisson §§2–4](paired-poisson.md) with
two copies of the four labels, translated by $2h_-$ and
opposite in sign. Indeed differences of offsets
$u h_++vG+j+2a h_-$ for $u,v,a=0,1$ and omitted slots
$j\le 3m$ are nonzero for distinct labels. Across $v$
use $q\nmid G+j'$ for $|j'|\le3m$. For equal $v$ use
$h_+=p h_-$ and $h_->3m$.

The row step is invertible at all primes above $p$
except $q$. For each copy the small-prime products are
constant along the row and unchanged across $u$.
The discarded difference primes, the uniform bounds
on the frozen coefficients and the CRT error in Poisson
are thus unchanged up to absolute factors. The first
moment exponent from the prime sum doubles, giving the
display. Also $|U_i^*|=O(1/B)$ uniformly by Disjoint (5).
This proves (2).

Restricting (6) to $E$ costs a factor $1/\delta$.
Thus $R_q(A)$ and $R_q(T_i)$ differ from
$\rho^2\mathbb E_{t\in E}z(t)$ and $\mathbb E_{t\in E}z(t)$
respectively by at most $8\pi\eta_q/\delta+o(1)$.
Using §4 and the bound on $\eta_q$ gives (1).

## 6. Signed covariance on the full scan

Discard at most a further $\epsilon/2$ fraction of $q$.
For each remaining $q$ failing the lower gain alternative,
and each $i$ for which the **upper** weighted gain
is at most $\epsilon\delta/100$, we have
$$
   \mathbb E\Re K(A,T_i)>.3\delta,\qquad
   \mathbb E|K(U,U_i^*)|\ll 1/(mB).                              \tag{7}
$$

Here take uniform $t$ on **all** of $I$ and uniform rows.
Use any report $\mathcal R=f(t,q)$ unchanged by
$t\mapsto t+2h_-$ except with probability $o(1/B)$,
including the empty report. Set
$$
 K(V,W)=\mathbb E(e(V-W)\mid\mathcal R)
     -\mathbb E(e(V)\mid\mathcal R)
           \overline{\mathbb E(e(W)\mid\mathcal R)} .
$$
The same conclusions hold with the central taper. By
[One Sign §4](paired-intact-one-sign.md) one may also append
the labeled terminal hit table specified there. Indeed
the estimate on its law at fixed $t,q$ is uniform, so the
change in the conditional mean of $Z$ from appending it
costs $o(1/B)$ in mean absolute value.

In fact with $Z=e(T_i)$, (1) gives
$$
      \mathbb E_t|Z(t+2h_-)-Z(t)|^2\ge2(1-\epsilon)\delta
$$
by positivity on the complement of $E$. Hence
$\mathbb E|Z-\mathbb E(Z\mid\mathcal R)|^2
\ge (1-\epsilon)\delta/2-o(\delta)$ by the squared
triangle inequality and translation. By
[One Sign §1](paired-intact-one-sign.md) outside the
further exceptional set,
$\sup_t|\Im\mathbb E_r e(U)|\le m^{-1/2}$ by Markov,
whereas the real part is uniformly $\rho+o(1)$.
Consequently One Sign §2 at this fixed $q$ gives
$$
 \mathbb E\Re K(A,T_i)
   \ge (\rho-o(1))(1-\epsilon)\delta/2
                 -4\pi\mathbb E H_{+,i}-o(\delta).
$$
Four Advances gives $\mathbb E H_{+,i}\le
\epsilon\delta/200$ for large $m$, so this proves
(7) together with the reference tail bound of One Sign.
Passing to the taper costs $o(1/(mB))$ throughout.

Thus small gains on the two original scales force a
positive signed covariance of the two measured phases
at the upper scale, including with no conditioning.
This is compatible with a common rotation of the two
omission units depending on the start.
