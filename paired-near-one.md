# The intact lists at real frequencies close to one

There is a fixed separation between the actual and omitted
Fourier transforms on all but boundedly many points of a
geometric grid of frequencies tending to one. It works at
**every** start, on the original full progression, with both
original lengths and all sites, coefficients and divisor terms
intact. The frequency is applied to the real sum before
reduction modulo one. The point one itself can still be
exceptional.

## 1. Results

Use the [original disjoint lists](paired-disjoint.md#1-the-statistic)
on any strict pair with the original odd pairing, writing
$m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $b=\ln 2$, $P=m/10$,
$t=3n-3+j$, $h=3H$, and $e(y)=\exp(2\pi i y)$. At any one
start take either reference $i$, either $K=L,m$, and define
the signed **real** sums
$$
 W=D_K(2r),\qquad A=W-D_m(i),\qquad
 U=A-D_\infty(2r)+D_\infty(i).
$$
The reference in $A$ is a constant across rows. Use uniform
$r$ on any progression in $[N,2N)$ of $M\ge\exp(2B^2)$
terms with positive $P$-smooth step, including the full
interval and either parity. All limits are uniform over these
choices and the original auxiliary primes.

For $0<c_0<c_1$ fixed, use either sign of the real offset
$\delta$ in
$$
  c_0\le c(\delta)=\frac{\ln(|\delta|X/m)}{\sqrt B}\le c_1,\qquad
  p(c)=\exp(-2c^2/b),\qquad
  \rho=p(1/4)=.83498887288\ldots .
$$
Let $\mathcal D$ be any finite grid of such offsets, subject
only to
$$
  |\delta-\delta'|\ge B^{-C}\max(|\delta|,|\delta'|)
                 \qquad(\delta\ne\delta')                      \tag{1}
$$
with $C>0$ fixed.

For every fixed $\eta>0$, at most $O_{c_0,c_1,C,\eta}(1)$
offsets in $\mathcal D$ fail the bound
$$
        |\mathbb E_r e((1+\delta)A)|\le p(c(\delta))+\eta .
                                                                  \tag{2}
$$
On the same tests, at **every** such real offset,
$$
        \mathbb E_r e((1+\delta)U)=\rho_K+o(1),\qquad
          \rho_L=\rho,\quad \rho_m=1.                           \tag{3}
$$
In particular, take $c_0>1/4$ for $K=L$, or any $c_0>0$ for
$K=m$. The gap between the two moduli is then bounded below by
a fixed positive constant outside the bounded exceptional set
for sufficiently small fixed $\eta$. For example at
$c_0=1/2$ the upper bound in (2) can be taken below $.49$.
One may use every dyadic offset $2^{-d}$ in the range. This
gives $\asymp\sqrt B$ tests, each still exactly dyadic on
the actual side. The exception list can depend on the start
and the other parameters.

There is also an interval version. Within $[\Delta,2\Delta]$
in this range the fraction violating (2) is $O_J(B^{-J})$
for every fixed $J$. Indeed take a maximal separated subset
of violations with $C=J$ in (1). Intervals of radius
$2\Delta B^{-J}$ about that bounded set cover the violations.
The same holds with negative signs.

Here is the scale below which the test cannot distinguish
nearby frequencies. If $|\delta|X\le m\exp(o(\sqrt B))$,
then
$$
             \mathbb E_r|e(\delta W)-1|=o(1).                  \tag{4}
$$
In particular $|\mathbb E_r e((1+\delta)A)|$ differs by $o(1)$
from its value at one. The constant reference need not have
small phase and is removed before taking absolute values.

### A bound retaining the unknown first harmonic

At a slot $s$ let $x_{uvs}=t+(2r+u)h+vG+s$,
$u,v\in\{0,1\}$. For $z=|\delta|X$ let $C_z$ be the event
that there is no hit
$$
        p\mid x_{uvs},\qquad P<p\le z2^{-s},\qquad
                         1\le s\le K                            \tag{5}
$$
by a prime at any of the four endpoints. Put
$E_B=\ln B/\sqrt B$. For an **arbitrary** function $|f(r)|\le1$
common to the whole grid, set
$$
    R_\delta(f)=\mathbb E_r f(r)e(\delta W)
                           -\mathbb E_r f(r)\mathbf1_{C_z}.
$$
For any $n$ distinct offsets satisfying (1),
$$
 \sum_\delta\frac{|R_\delta(f)|^2}{1-p(c(\delta))}
                        \le 1+O_{c_0,c_1,C}(n E_B).             \tag{6}
$$
We can also bound the right side by
$(1-p(c_{\max})+O(E_B))(1+O(nE_B))$ where
$c_{\max}$ is the largest $c(\delta)$ in the sum. In particular
for $f=e(A)$ the part on the clear rows in (6) uses the actual
unmodified first harmonic with exactly its original coefficient.
Taking $f=e(A-U)$ gives the corresponding comparison after
subtracting the omitted angle.

If $S=\sum_{j\ge1}2^{-j}\varphi(j)$ is rational, a stronger
asymptotic would hold **without** exceptions,
$$
          |\mathbb E_r e((1+\delta)A)|
                       =\rho_K p(c(\delta))+o(1).              \tag{7}
$$
Thus the separation in (2)–(3) is consistent with rationality.
At nonintegral frequencies, real sums that agree modulo one
can have different Fourier transforms. A strict violation of
(7) along unbounded scales would resolve the question.

## 2. Early prime hits at one and two thresholds

For $z=m\exp(c\sqrt B)$ with $0\le c\le c_1$ write
$p_z=p(c)$. We need the following uniform estimates, with
$z,z'$ in this range and $z\ge z'$ in the last line:
$$
 \begin{aligned}
   \Pr(C_z)&=p_z+O(E_B),\\
   \mathbb E_r\mathbf1_{C_z}|e(\delta W)-1|&\ll E_B
                       &&(|\delta|X\le z),\\
   \mathbb E_r\mathbf1_{C_{z'}}e(vW)
        &=p_z+O(E_B)
                       &&(B^{-C}z\le |v|X\le 2z).
 \end{aligned}                                                  \tag{8}
$$
The last assertion also holds without the indicator.
The estimates use the same prime law as for
[the omitted sum](paired-poisson.md#2-reduction-to-individual-large-primes)
but here it is the **beginning** of the intact sum that is
sampled. We give the details for the two thresholds.

Put
$$
     T=m\exp((c_1+3)\sqrt B),\qquad
     D=\lceil(c_1+3)\sqrt B/b\rceil .
$$
For large $m$ these satisfy $T<p_*$ and $D<L$. At each slot
used, other than the possible fixed auxiliary prime, a prime
above $P$ has hit probability at most $1/p+1/M$. Uniformly
for $P\le y\le T$,
$$
   \mathbb E_r \sum_{p>y,\ p\mid x_{uvs}}1/p
             \ll (y\ln y)^{-1}+ B/M+1/p_* .
$$
On $C_z$ use this with $y=\max(P,z2^{-s})$, the
[proper-divisor bound](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$V(x)\le x\sum_{p>P,\ p\mid x}1/p$, and sum with weights
$z2^{-s}$. This costs $O(1/\sqrt B)$, proving the middle
line even for the absolute real argument in place of the
circular error.

For the last line the above bound permits dropping $s>D$
and primes above $T$ at mean cost $O(\exp(-\sqrt B))$.
For $s\le D$, let
$$
   c_{vs}=\frac{t+vG}X
         \prod_{p\le P,\ p\mid t+vG+s}(1-1/p),
                   \qquad 1/B\ll c_{vs}\ll1 .
$$
The factors at small primes are fixed since $\Pi\mid h$.
The [linearization](paired-poisson.md#2-reduction-to-individual-large-primes)
now replaces $v_0W$ for the frequency $v_0$ of (8) by
$$
   \sum_{u,v,s\le D}^{*} w_{uvs}
               \sum_{P<p\le T,\ p\mid x_{uvs}}1/p,\qquad
     w_{uvs}=(-1)^{u+v} v_0 X\,2^{-s} c_{vs},                   \tag{9}
$$
where the star uses both binary indices and $1\le s\le D$.
The additional cost in mean absolute value is
$O(z(P^{-2}+B^2/M+B(Nh+D)/X)+|v_0|)=o(E_B)$.
Indeed the quadratic error uses two distinct primes at one
slot with joint probability at most $1/(pp')+1/M$. The
error of freezing the linear coefficient uses the bound
$O(B)$ on the prime reciprocal sum. The coprimality indicators
cost $O(|v_0|)$ even before their cancellation.

Drop primes through $mB^2$ above $P$ and primes dividing
a nonzero difference of two retained labels, from both the
event and the character. The cost for these bounded tests
is $O(E_B)$ by the
[collision estimate](paired-poisson.md#3-which-primes-can-have-two-labels).
Indeed the $4D$ arguments are distinct, with $O(D)$ different
nonzero differences of logarithm $O(m)$, and a discarded hit
is charged its probability. Each remaining prime has disjoint
residues for all the labels.

Use independent uniform residues at these primes. This costs
$o(E_B)$ in the means. In fact at a hit the local multiplier
is zero for the excluded portion $p\le z'2^{-s}$, and
$e(w_{uvs}/p)$ otherwise. Its modulus is at most one and
its change from one at most two. The
[stopped expansion](paired-poisson.md#3-which-primes-can-have-two-labels)
through $\lceil B\rceil$ hits therefore applies without change,
since $4D\sum_{P<p\le T}1/p=O(1)$ and $M\ge\exp(2B^2)$.
The logarithm of the product of model expectations is
$$
     \sum_{u,v,s\le D}^{*}\sum_{P<p\le T}
       \frac{\mathbf1_{p>z'2^{-s}}e(w_{uvs}/p)-1}{p}
                                               +O(E_B).        \tag{10}
$$
Indeed the Taylor error is $O(D^2/P)$ and restoring the
discarded primes costs $O(E_B)$. Without the indicator use
$z'=0$ here.

For $p>z2^{-s}$ the total is $O(1/\sqrt B)$ by
$|w_{uvs}|\ll z2^{-s}$ and the prime reciprocal-square
bound. For $p\le z2^{-s}$ the negative terms in (10) sum to
$$
      -\frac4B\sum_{s\ge1}\max(0,\ln(z/P)-bs)
                  +O(B^{-1/2})=-2c^2/b+O(B^{-1/2}).           \tag{11}
$$
This uses the [reciprocal prime sum](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
at each label. It also proves the first line of (8) by using
just the indicator for $C_z$ in the model.

The remaining oscillatory sum at a single label runs over
$\max(P,z'2^{-s})<p\le z2^{-s}$. By
[the same partial summation](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
one can replace it by the integral of $e(w_{uvs}/x)/(x\ln x)$
on that subinterval with error $o(1/B)$. The derivative bound
there only needs $|w_{uvs}|/P\le\exp(O(\sqrt B))$. Substitute
$y=|w_{uvs}|/x$. At the lower end $y\gg B^{-1-C}$ by the
bound on $c_{vs}$ and $|v_0|X\ge B^{-C}z$. The portion
through one costs $O_C(\ln B/B)$ by absolute values.
Above one the decreasing weight
$1/(y\ln(|w_{uvs}|/y))$ is $O(1/B)$ and integration against
$e(\pm y)$ costs $O(1/B)$. Summing over $4D$ labels proves
(8). Taking $z=\max(m,|\delta|X)$ in the first two lines
also proves (4).

## 3. The exceptional frequencies

Write $g_\delta=e(\delta W)-\mathbf1_{C_z}$ for
$z=|\delta|X$. Then
$$
 \mathbb E_r |g_\delta|^2=1-p_z+O(E_B),\qquad
 \mathbb E_r g_\delta\overline{g_{\delta'}}=O(E_B)
                                          \quad(\delta\ne\delta').
$$
Indeed, assuming $z\ge z'=|\delta'|X$, the difference frequency
satisfies the last bounds in (8) by (1). The four terms in
the cross product have main terms $p_z,-p_z,-p_z,p_z$.
For the term with $\mathbf1_{C_z}$ and frequency $-\delta'$
use the middle line of (8). For the last term use
$C_z\subset C_{z'}$.

The Gram matrix of $g_\delta/\sqrt{1-p_z}$ has norm
$1+O(nE_B)$ by row sums, as $c_0>0$. This proves (6)
by duality. For the stronger version set $z_*=m\exp(c_{\max}
\sqrt B)$ and restrict all these vectors to the complement of
$C_{z_*}$. Their Gram matrix still has the same upper bound.
The squared norm of $f$ on this complement is at most
$1-p_{z_*}+O(E_B)$. Each scalar product changes by $O(E_B)$
by the middle line of (8), so their squared moduli change in
total by $O(nE_B)$, absorbed because $1-p_{z_*}$ is bounded
below.

In particular for $f=e(A)$ an exceptional frequency in (2)
requires $|R_\delta(f)|\ge\eta/2$ for large $X$, since
$e(\delta(W-A))$ is constant across rows. Applying (6) to
the exceptional set bounds its size by $O(\eta^{-2})$.
For (3), the geometric bound on the tails gives
$|\delta U|\ll|\delta|X2^{-L}=o(1)$ uniformly. The
[ordinary omitted estimate](paired-poisson.md#1-statements)
and the [uniform error at $m$](paired-disjoint.md#2-disjointness-and-exact-cancellation)
give (3).

## 4. The prediction for the same real frequencies

For rational $S$, $A-U$ is integral at all large scales by
[exact affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and the divisibility of the gap. Thus up to the constant
$e(-\delta D_m(i))$ the mean in (7) is
$\mathbb E_r e(U+\delta W)$.
For $K=m$ this is $p_z+o(1)$ by (8) without the indicator.
For $K=L$ use (9) simultaneously with the linearization of
the remote omitted sum, whose sites start at $s=L+1$.
The reference tail costs $o(1)$ uniformly.
The additional retained slots are $L+1,\ldots,L+D$ and use
$X2^{-L}=m\exp(\sqrt B/4+O(1))$ in place of $z$. Increase
$c_1$ to at least one for the truncations if necessary.
The two sets of labels are disjoint by the spacing of the
original starts and $p_*\nmid G+e$ for $|e|\le3m$.
Their union still has $O(D)$ distinct nonzero differences,
by grouping according to which two of the early and late
blocks are involved. Thus the collision cost and the stopped
expansion apply to their union. The logarithms in (10) add,
since after collision removal each prime hits at most one
label. This gives $p_z\rho+O(E_B)$ as required.

## 5. Extending the range of the real transform

Write
$$
        R_c=m\exp(c\sqrt B)/X,\qquad
        R_*=\exp(c_*\sqrt{\ln M})/X,
$$
where $c_*>0$ is an absolute constant, sufficiently small.
Assume $M\ge\exp(B^3)$ in the remaining sections.
For each fixed $\epsilon>0$ and sufficiently large constant
$D=D(\epsilon)$ we have
$$
    \sup_{R_D\le|\delta|\le R_*}
    \max_{a=0,1}|\mathbb E_r e(\delta W+aU)|\le\epsilon .      \tag{12}
$$
In particular the large real transforms of the intact comparison
have a sharp bound on their total width in *any* interval of
length $R_*$, as shown in Section 6.

Put $z=|\delta|X$, $d=\ln z$, $J=\lceil5d/b\rceil$, $Y=e^{4d}$.
Keep the first $J$ slots of the remote lists and, for the term
with $U$, also $K+1,\ldots,K+J$. The reference contribution is a
constant. All $8J$ labels are distinct by the original spacing and
the exclusion on $p_*$, since $J=o(m)$. For each label $x=x_{uvs}$
use
$$
    (t+vG)(F_P(x)-F_Y(x)),\qquad
        F_y(x)=\prod_{p\le y,\ p\mid x}(1-1/p)
$$
in place of $V(x)$. The geometric tail and the pointwise
replacement error combined cost
$$
  O\left((z+X2^{-K})
       (2^{-J}+m/Y+(Nh+2m)/X+1/X)\right)=o(1).
$$
This uses $X2^{-K}=O(z)$ and charges the coprimality indicator
in the exact formula absolutely.

Fix the hits at $p_*$ if in range. Use independent uniform
residues of the progression index at the remaining primes
in $(P,Y]$. By the
[grouped expansion](paired-real-mesh.md#3-transfer-and-local-factors)
the error in any bounded test of all hits is $o(1)$.
Indeed there are $O(d)$ labels and each band with upper
endpoint $Y^{2^{-i}}$ and lower endpoint its square root,
clipped at $P$, has model expectation $O(d)$ of hit primes.
Truncating at $C d$ differences in each band for a sufficiently
large absolute $C$ costs $O(e^{-d})$ in the model. The expansion
and its positive error majorant have total coefficient mass
$\exp(O(d^2))$ by summing the logarithms of the upper endpoints.
The rounding cost $\exp(O(d^2))/M$ is negligible for $c_*$
sufficiently small. No independence across labels at a given
prime has been used.

Take $A_0$ large in terms of $\epsilon$, then $D>10(A_0+2)$.
Target only the first $H_0=\lfloor A_0\sqrt d\rfloor$ slots
at $u=v=0$. Mark primes in
$$
  [Y_0,Y_1]=
  [z\exp(-(2A_0+2)\sqrt d),\,z\exp(-(A_0+1)\sqrt d)].
$$
Here $Y_0/m$ grows faster than every power of $d$, since
$(d-B)/\sqrt d$ is increasing and at the lower endpoint
tends to $D$. Exclude from marking $p_*$ and every prime
dividing a nonzero label difference. These exclusions number
$O(d^2m)$, so their reciprocal mass is smaller than every
negative power of $d$. Every marked prime now hits at most
one label.

Reveal all unmarked primes. At each marked prime reveal
whether it hits a nontarget label, and if so which one.
The number of such hits has expectation $O(d)$ by prime
reciprocal summation, so except with probability $o(1)$
this removes at most $d^3$ primes. Write $\mathcal P$ for
the remaining marked primes. Conditionally, each $p\in\mathcal P$
hits each specified target with probability $1/(p-8J+H_0)$.
These $H_0$ possibilities are mutually exclusive.
Different primes remain independent. Use both blocks in
this exposure even if $a=0$.

At a target slot $s$ the exposed product through $Y$ is
at least a constant times $1/d$ by Mertens. The remaining
part of the argument of the character therefore has the form
$$
  \sum_{s=1}^{H_0} Q_s
     \left(1-\prod_{p\in\mathcal P,\ p\mid x_{00s}}(1-1/p)\right),
         \qquad z2^{-s}/d\ll|Q_s|\ll z2^{-s},
$$
up to a constant. Linearize just this product. Distinct primes
are independent, so the conditional mean absolute error is
$O(z H_0(\sum_{p\ge Y_0}p^{-2})^2)=o(1)$. The logarithm of
the modulus of the resulting product of expectations is
$$
  -H_0\sum_{p\in\mathcal P}1/p+
   \Re\sum_{s\le H_0}\sum_{p\in\mathcal P} e(Q_s/p)/p+o(1),
$$
where the Taylor error and the change of denominators cost
$O(d^2/Y_0)$.

For $p$ throughout the full marked interval we have
$\exp(\sqrt d/2)\le |Q_s|/p\le\exp((2A_0+3)\sqrt d)$.
Thus the [prime integral estimate](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
replaces each oscillatory prime sum by the corresponding
integral with error $o(1/d)$. Indeed $\ln Y_0\sim d$ and
the partial summation loss $\exp(O_{A_0}(\sqrt d))$ is
absorbed by the prime theorem error. Restoring all exclusions
from the band costs $o(1/d)$. Substitution as in Section 2
bounds the integral by $O(\exp(-\sqrt d/2)/d)$.
The negative term tends to $-A_0(A_0+1)$ since
$\sum_{Y_0\le p\le Y_1}1/p\sim(A_0+1)/\sqrt d$.
Choosing $A_0$ large enough proves (12).

## 6. Width of the exceptional spectrum

Fix $0<\alpha<1$, and put $c_\alpha=\sqrt{-(b/2)\ln\alpha}$.
On **any** interval $I$ of length $R_*$ and for an arbitrary
fixed weight $|f(r)|\le1$,
$$
 \left|\{\nu\in I:|\mathbb E_r f(r)e(\nu W)|>\alpha\}\right|
                       \le B^{O_\alpha(1)} R_{c_\alpha}.         \tag{13}
$$
Here the outer bars denote Lebesgue measure. More precisely the
set is covered by $O_\alpha(B)$ intervals of this length bound.
For a threshold $p(c)+\eta$ with fixed $c,\eta>0$ one needs
only $O_{c,\eta}(1)$ intervals of radius $R_c$.
The exponent $c_\alpha$ in (13) is best possible for general
weights. For the actual test take $f=e(A)$ and $\nu=\delta$.
This gives a fraction at most
$\exp(-c_*\sqrt{\ln M}+B+c_\alpha\sqrt B+O_\alpha(\ln B))$
of violations. Throughout $|\delta|\le R_*$ the omitted mean
is still $\rho_K+o(1)$ by the geometric estimate in Section 3.

To prove (13) choose $D>c_\alpha+1$ using (12) with
$\epsilon=\alpha^2/4$. A set of $n$ exceptional frequencies
spaced by at least $R_D$ satisfies
$$
                    n\alpha^2\le 1+(n-1)\alpha^2/4
$$
by the Gram bound on their characters. Thus a maximal such
set gives a covering by $O_\alpha(1)$ intervals of radius
$R_D$. Split each into halves of length $R_D$.

Within a half, take frequencies separated by at least $R_c$
for $c$ in a fixed compact subinterval of $(0,D)$. On
$C=C_{XR_c}$ each mean costs at most $p(c)+O(E_B)$.
On the complement, each off-diagonal inner product satisfies
$$
             \mathbb E_r(1-\mathbf1_C)e((\nu-\nu')W)=O(E_B)
$$
by subtracting the two versions of (8) with
$z=|\nu-\nu'|X$ and $z'=XR_c$. Hence for a set of $n$ such
exceptional frequencies,
$$
 n(\alpha-p(c)-C_2 E_B)_+^2\le 1+C_2 n E_B                   \tag{14}
$$
for some fixed $C_2$. This already gives the constant-size
covering when $\alpha=p(c)+\eta$, taking $D$ larger if needed.

For (13) we give the refinement of (14) that replaces the
final $E_B$ by $B^{-4}$. Translate the left endpoint of the
half into $f$, so the frequencies are now bounded by $R_D$.
Use (9) with $c_1=D$, discarding primes through $mB^{10}$
and all collision primes. This changes each character in
mean absolute value by $O(E_B)$. Let $W^*$ denote the resulting
real expression with the frequency factored out. On the
retained primes take the event $\mathcal H$ that some retained
label has a hit with
$$
                        p\le XR_c 2^{-s}/B^{10}.
$$
By (11) and the same discarding estimates,
$\Pr(\mathcal H)=1-p(c)+O(E_B)$. For $R_c\le|v|\le R_D$,
$$
           |\mathbb E_r\mathbf1_{\mathcal H}e(vW^*)|
                                                \le B^{-4}.
$$
Indeed subtract the two products in (10), with and without
these hits forbidden, working only over retained primes.
The stopped expansion error and the Taylor errors are
$o(B^{-5})$ before restoring any primes. In the difference
of logarithms only the oscillatory terms on the specified
hit ranges remain. Restoring collision primes above $mB^{10}$
costs $O(B^{-10})$ over all labels by the difference count
in Section 2. The integral at each label now starts, after
substitution, at $y\gg B^9$. It is $O(B^{-10})$ and the prime
theorem error is smaller than every fixed negative power of
$B$. This proves the claim since both logarithms have
nonpositive real part.

Apply the Gram estimate on $\mathcal H$ with the approximating
characters, charging $O(E_B)$ on the left of (14) for each
original mean. Taking $c=c_\alpha+C_3 E_B$ with $C_3$
sufficiently large, the positive part is $\gg E_B$ since
$p'(c_\alpha)<0$. The refined bound gives
$n\ll E_B^{-2}\ll B$. A maximal separated set covers the
exceptions with radii $R_c=B^{C_3} R_{c_\alpha}$, proving (13).

For sharpness take $f=1$ and $c=c_\alpha-C_4 E_B$. For
sufficiently large $C_4$, (8) gives modulus above $\alpha$
on $[R_c/2,R_c]$, matching (13) up to powers of $B$.
Multiplying $f$ by a character of $W$ translates this example.

Under rationality, for $0<\alpha<\rho_K$, the measure of the
actual exceptional set on $[-R_*,R_*]$ would be
$$
                      R_{c_{\alpha/\rho_K}} B^{O_\alpha(1)}
$$
with upper and lower bounds up to powers of $B$. Indeed (12)
with $a=1$ cuts the range down to $[-R_D,R_D]$ for large fixed
$D$. The proof of (7) gives error $O(E_B)$ uniformly on compact
positive ranges of $c(\delta)$, so the preceding threshold
argument with $c_{\alpha/\rho_K}\pm C_4 E_B$ applies. This still
leaves the value at exactly one undetermined.
