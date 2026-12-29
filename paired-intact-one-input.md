# Restoring one complete input at any prescribed depth

The pointwise estimate of [Early](paired-intact-early-band.md)
continues to hold when one arbitrarily prescribed input in
the four remote lists is restored in full. The estimate is
uniform even in a new real frequency multiplying its entire
proper-divisor sum. All inputs in the last $W$ slots of all
four lists can simultaneously be restored in full.

The argument handles a single additional physical input.
It leaves open how to control several of these at once or
force a discrepancy between the full comparison and its
true omission.

## 1. Statement

Use the notation of Early §§1–5 and assume $.1\le a\le .13$,
with $c$ in $W=\lfloor c\sqrt A\rfloor$ sufficiently small.
All reference terms can be taken in full, since they are
constant in $r$. On the remote lists take $B_j$ of Early
except for any one designated input
$$
                   n=t+2rh+s_*+j_*,\qquad
 s_*\in\{0,h,G,G+h\},\qquad 1\le j_*\le L.
$$
Write $B^\circ$ for this reading with the term at $n$
deleted. Then uniformly for **all real $\xi$**, all legal
trial parameters and the $k,\ell_i,\alpha$ in Early (1),
$$
 \boxed{\displaystyle
  \left|\mathbb E_r \mathrm e(k B^\circ+\ell_0U_0+\ell_1U_1
                                    +\alpha r+\xi V_P(n))\right|
                                  \ll e^{-\Omega(W)}.}         \tag{1}
$$
In particular choosing $\xi$ equal to the indicated signed
$k2^{-j_*}$ restores the original input in full. One may additionally replace $B_j$ by $V_P$
on **every** remaining remote input with $L-W<j\le L$.
In fact any subset in those last slots can be taken in
full. All the omission phases are the original ones.

For a factorization $n=de$ with $(d,e)=1$, split the new
totient phase using
$$
            \varphi(de)=\varphi(d)e
                    +\varphi(d)(\varphi(e)-e).
$$
The method of Early tolerates the full linear twist in
$e$. The remaining coefficient $\xi\varphi(d)\bmod 1$
needs to be binned only to a precision determined by
$e-\varphi(e)$. A cut by descending prime size controls
this difference even when $e$ is large. Cauchy within
each bin then reduces the estimate to Early on two
progressions. Large prime values of $e$ require a
separate treatment of their primality condition.

## 2. The progression and a two-list estimate

Set
$$
 H=2h\prod_{P<q\le am}q,\qquad
 \lambda_0=.1/\ln2,\quad \lambda=a/\ln2,\quad
 \delta_0=.2-\lambda_0.
$$
Split $r$ modulo the extra prime product in $H$ with
original weights. In each class $n$ lies on an interval
$I$ of length $R=2hN$ in one class $n_0\bmod H$,
up to endpoint rounding. Its sample size is
$R/H+O(1)$, where
$$
 H=X^{\lambda+o(1)},\qquad \Delta=R/X=X^{-\delta_0+o(1)},
 \quad .055<\delta_0<.056,\quad
 .2\le\lambda+\delta_0<.2433 .
$$
All finite inputs used through $L+W$ lie between
$2X$ and $4X$. Write $g=(n_0,H)$,
constant on this class. All prime divisibilities through
$am$ are constant, both at $n$ and at its offsets.
Consequently $\xi(nF_P(n)-\chi_P(n))$ is affine and can
be absorbed into the twist. Write
$$
 \Psi(n)= \mathrm e(k B^\circ+\ell_0U_0+\ell_1U_1+\alpha' n)
$$
for the remaining phase before inserting $\mathrm e(-\xi\varphi(n))$,
where the arbitrary $\alpha'$ accounts for all affine twists.
Write $\mathrm e(x)=\exp(2\pi\mathrm i x)$ throughout. All estimates
of $\Psi$ also hold with the stated changes in the last
$W$ slots.

For a fixed small constant $\varepsilon_0>0$ call $d$ good
if
$$
      Z(d):=\sum_{\substack{am<q\le Y,\ q\mid d\\q\nmid H}}
                      v_2(q-1) \le\varepsilon_0 W^2 .
$$
For instance $\varepsilon_0=10^{-5}$ suffices. Consider
$de\in I$ in the required class, with $(d,H)=g$ and
$e$ running in its class modulo $H/g$, or a refinement
to a class modulo $H$. On any subinterval of at least $X^{.001}$ such $e$, for good $d$,
$$
                  |\mathbb E_e\Psi(de)|\ll e^{-\Omega(W)}.      \tag{2}
$$
Here and below the variable $e$ in products denotes an
integer. We use $\mathrm e(\cdot)$ for the exponential.
On the analogous common progression of two good
$d,d'$ congruent modulo $H$, with both products in $I$,
$$
        |\mathbb E_e\Psi(de)\overline{\Psi(d'e)}|
                                  \ll e^{-\Omega(W)}           \tag{3}
$$
except when
$$
                  d'\ell=d\ell'                                \tag{4}
$$
for two offsets $\ell,\ell'$ of recorded inputs relative to
$n$. Record the first $W$ slots other than $n$, the entire
last $W$ slots if using the optional additions (always
excluding $n$), and the $W$ slots after $L$ on each base.
All these offsets are nonzero since $n$ was deleted, and
there are $O(W^2)$ exceptional $d'$ for each fixed $d$.

Here are the details applying Early. Each variable input
is $de+\ell$ or $d'e+\ell'$. For the first $W$ slots
freeze $e\bmod 2^{W+2}$ in the progression parameter to
know the dyadic records as in Early §3. For any additional
full slots among the last $W$ replace $V_P$ by $V_P-V_Y$
and freeze the linear factor $de+\ell$ in that expression
at the corresponding physical input with $2rh$ omitted.
The errors after weighting are at most
$$
 O\left(e^{.01W}\big(XA e^{-W}+Nh\big) 2^{W-L}\right)
                                     \ll e^{-.25W}.
$$
Use the same approximation for the omissions as in
Early §3. The other slots are affine in the progression
parameter. Thus the entire expression still has a linear
phase of slope fixed before observing any new prime,
times a function of the recorded hits. There are at most
$24W$ hit classes per prime. Early §2 works with this
fixed multiple by decreasing $c$. Use the argument of
Early §4, with $T=X^{.00003}$ there, since the pieces
after the dyadic split have length at least $T^{19}$.

In Early §5 use a base different from $s_*$ on the first
list. In $e^{.8W}<q\le e^W$ remove primes dividing
either slope, any nonzero offset difference within a
list, or one of the cross differences $d'\ell-d\ell'$.
The number removed is polynomial in $A$, also after
the exclusions for the Dirichlet denominator and the
progression step. All others see distinct classes and
the Poisson replacement is unchanged. The valuation
check for this base uses the following facts.

* The small primes through $am$ contribute $o(W^2)$
  deterministically by Early §5 (with the fixed larger
  endpoint in its integer count). The auxiliary prime
  contributes $O(\ln A)$.
* Each additional prime dividing $d$ and not the fixed
  modulus hits at most one tested slot because $am>W$.
  It contributes in total at most $Z(d)$ over these
  slots. For the other primes the argument bounding $Z$
  of Early §5 applies on the original $e$ progression
  before the dyadic or Dirichlet splits. It uses
  independent residues by Early §2, since the slope
  is invertible there. The same bound transfers to
  the split pieces in exactly the order used there.

Thus at least $.05 W$ good tested slots remain apart
from $e^{-\Omega(W)}$ probability. The other list and
late records do not affect the single-hit inverse
contraction at those slots. This gives (2) and (3).
These bounds are uniform in an extra real linear phase
in $e$.

## 3. Elementary divisor estimates and exceptional sets

Let $\tau_H(n)$ count divisors coprime to $H$. For any
fixed $C>0$ its $C$th moment is at most $A^{O_C(1)}$ on
any interval progression of at least $X^{.001}$ terms
in $[1,4X]$ with step supported on primes of $H$. To
see this, factor the part of $n$ coprime to $H$ into
a bounded number of pieces $\le X^{.0004}$ and a
bounded number of individual larger primes. Greedily
multiply small primes up to the limit and restart.
Each consecutive pair of finished small pieces has
product exceeding the limit, so their count is bounded.
By submultiplicativity $\tau_H(n)^C$ is bounded by
a constant times
$$
 \sum_{\substack{d\mid n,\ (d,H)=1\\d\le X^{.0004}}}
                                        \tau(d)^{C'}
$$
for some fixed integer $C'$. Average by ordinary multiple
counts and use $\sum_{d\le X}\tau(d)^{C'}/d\ll A^{O_{C'}(1)}$
from the Euler product over primes up to $X$. In
particular all powers of $\tau_H$ and $A$ in the errors
below are absorbed by exponential savings in $W$ via
Cauchy.

On the original $n$ progression, $Z(n)>\varepsilon_0 W^2$
has probability $e^{-\Omega(W)}$ by the same estimate
as Early §5 with just one tested class per prime.
Since $Z(d)\le Z(n)$ for $d\mid n$, we may discard
summands with bad fixed factors $d$, including after any
of the decompositions below, whenever their total absolute
weight at each $n$ is bounded by $(A\tau_H(n))^{O(1)}$.

Apart from probability $e^{-\Omega(W)}$, no prime above
$Y$ divides $n$ twice and the full part of $n$ supported
on primes through $Y$ is at most $X^{.4}$. For squares
use $\sum_{Y<q\le 2\sqrt X}(q^{-2}+O(H/R))$. For
the size claim divide $n$ by $g$. If its part through
$Y$ exceeds $X^{.20}$, it has a divisor $d$ supported
there in $[X^{.20},X^{.21}]$. Such a divisor must be
coprime to $H/g$ and occurs with probability at most
$1/d+O(H/R)$. The reciprocal sum here is at most
$$
 X^{-.20/W}\prod_{q\le Y}(1-q^{-1+1/W})^{-1}
                  \ll X^{-.20/W}\ln Y=e^{-\Omega(W)}
$$
by Mertens and $q^{1/W}-1\ll\ln q/W$. Since $g\le H$,
the assertion follows.

## 4. A product estimate

Here is the sum needed in both cases. Write $Q=X^{.246}$
and use factors $n=de$ with
$$
      Q\le e\le Q^2,\qquad (e,H)=1,\qquad (d,H)=g .
$$
Use arbitrary separate coefficients $a_d,b_e$ of
magnitudes at most $(A\tau_H(d))^{O(1)}$ and
$(A\tau_H(e))^{O(1)}$ respectively, and arbitrary real
$\theta_d$. The sum
$$
 \sum_{\substack{de\in I,\ de\equiv n_0\bmod H\\d\ {\rm good}}}
      a_d b_e\, \mathrm e(\theta_d w(e))\,\Psi(de)                    \tag{5}
$$
is $\ll (R/H)e^{-\Omega(W)}$ in either of these cases.

* $w(e)=e$.
* $w(e)=\varphi(e)$, with $b_e$ supported on integers
  satisfying $e/P^-(e)<Q$, where $P^-$ is the least prime
  factor.

Split $d$ into intervals $[D,D(1+\Delta))$. On each, all
possible $e$ lie in an interval of length $\ll E\Delta$
with $E=X/D$ and $e\asymp E$. Write $w(e)=e+w_1(e)$.
The integer $w_1(e)$ either vanishes or satisfies
$$
        |w_1(e)|=e-\varphi(e)
              \le e\sum_{q\mid e}1/q\ll A Q
$$
on the support of $b_e$, by the prime restriction.

Split $d$ within the interval by residue modulo $H$,
using only classes with gcd $g$, so the required
$e$ progression modulo $H/g$ is common. The orders of
magnitude of the upper counts of $d$ per class and of
$e$ on that progression are respectively
$$
                  Z=D\Delta/H,\qquad Y_1=E\Delta g/H .
$$
Here $Y_1\ge X^{.002}$, $Z\ge X^{.26}$ for sufficiently
large $X$. The sum of squared weights in each range is
$\ll A^{O(1)}Z$ and $\ll A^{O(1)}Y_1$ by §3, enlarging
to full intervals as necessary.

Leave $\theta_d e$ unchanged. When $w_1$ is nonzero,
bin the fractional part of each $\theta_d$ into
$M\ll A Q X^{.005}$ intervals of width at most
$X^{-.005}/(AQ)$. In $\theta_d w_1(e)$ replace the
coefficient modulo one by its bin center at cost
$O(X^{-.005})$ per unweighted pair. For $w_1=0$ take
one bin. Uniformly
$$
                         M/Z\ll X^{-.01}.                     \tag{6}
$$
Indeed $D\gg X/Q^2$ so the exponent of the ratio is
at most $3(.246)-1+\lambda+\delta_0+.005+o(1)<-.01$.

Apply Cauchy in $e$ separately in each bin, with the
$b_e$ and the common oscillation on the outside. If
$\mathcal D$ is the set of $d$ in the bin, the square
of its contribution after rounding is at most
$$
 A^{O(1)}Y_1
 \sum_{d,d'\in\mathcal D}|a_d a_{d'}|
   \left|\sum_{\substack{e\ \text{in the common progression}\\
                            de,d'e\in I}}
    \mathrm e((\theta_d-\theta_{d'})e)
                 \Psi(de)\overline{\Psi(d'e)}\right|.          \tag{7}
$$
The inner sum is over the whole interval intersection
within the progression, without any factorization or
coprimality restrictions on $e$. Use a common containing
interval of length $O(E\Delta)$ throughout. Off the
exceptional pairs (4) it costs $Y_1 e^{-\Omega(W)}$
by (3), including the trivial bound for intersections
of fewer than $X^{.001}$ terms. For the others it costs
$O(Y_1)$, and the sum of their weight products is
$O(W^2\sum_{d\in\mathcal D}|a_d|^2)$ by the degree
bound in (4). Sum square roots over the bins. By §3
and Cauchy on the diagonal costs, the result per $d$
residue and size interval, including the rounding cost,
is
$$
       \ll A^{O(1)}Y_1\left(Z e^{-\Omega(W)}+\sqrt{MZ}\right)
              \ll Y_1 Z e^{-\Omega(W)} .
$$
There are at most $H/g$ residues and $O(A/\Delta)$
size intervals. Since $Y_1 Z (H/g)=X\Delta^2/H$,
this proves (5).

## 5. Inputs with no prime above Q

We first sum over $n$ with $P^+(n)\le Q$, writing $P^+$
for largest prime factor and $P^-$ for smallest, with
$P^+(1)=1$. Apart from the exceptions of §3, multiply
the largest primes of $n$ in decreasing order until
their product $e$ first reaches $Q$. Then $e\le Q^2$,
$P^-(e)>Y$ and for $d=n/e$ we have
$P^+(d)<P^-(e)$. The product just before
the final factor was included is $e/P^-(e)<Q$.

Conversely, use all $d,e$ satisfying
$$
  Q\le e\le Q^2,\quad P^+(e)\le Q,\quad e/P^-(e)<Q,\quad
       P^-(e)>Y,\quad P^+(d)<P^-(e).
$$
These form a unique representation whenever they apply,
with $P^+(de)\le Q$ and $\varphi(de)=\varphi(d)\varphi(e)$.
Thus replacing the original smooth part by this sum and
discarding bad $d$ costs $O((R/H)e^{-\Omega(W)})$.
The last inequality separates into products of $d$ and
$e$ weights with total coefficient budget $O(A)$. Indeed
on cyclic integers of modulus $\lceil 10X\rceil$, expand
the positive interval for $P^-(e)-P^+(d)$ up to $4X$.
The coefficients are bounded by $1$ at zero and
$O(1/\min(j,M-j))$ at every other frequency $j$ of the
cyclic modulus $M$. Apply (5) with
$\theta_d=-\xi\varphi(d)$ to finish this case.

## 6. Inputs with a prime above Q

Apart from repeated large primes, write $n=d_0 q$
with $q>Q$ prime and $P^+(d_0)<q$. Restore $\varphi(n)$
as $\varphi(d_0)(q-1)$. Replace the prime condition on
$q$ by the weight
$$
                  \mathbf1_{(q,H)=1}\Lambda(q)/\ln q.
$$
The error from prime powers is negligible. Each
$q=p^j>Q$, $j\ge2$, coprime to $H$ divides a fraction
$\le 1/q+O(H/R)$ of the inputs. The sum of the reciprocals
is $O(A Q^{-1/2})$ by counting powers dyadically, and
their number through $4X$ is $O(A\sqrt X)$. The other
factors have modulus at most one. Repeated largest primes
above $Q$ have already been bounded in §3.

Here is the finite identity for the von Mangoldt weight.
Let $U$ be Möbius restricted through $(4X)^{1/5}$,
and $\mathbf1$ the constant arithmetic function. Then
through $4X$,
$$
 \Lambda=\sum_{j=1}^5(-1)^{j-1}\binom5j
          U^{*j}*\mathbf1^{*(j-1)}*\log .                     \tag{8}
$$
Indeed $\Lambda*\mathbf1=\log$, and the fifth convolution
power of the identity of convolution minus $U*\mathbf1$
is zero through $4X$. The factors of $q$ in (8) are all
restricted to be coprime to $H$. Thus for given $n$
the total absolute coefficient cost, even before the
factor $1/\ln q$, is $(A\tau_H(n))^{O(1)}$. This is why
one must avoid a divisor bound counting all the forced
small primes of the input.

### A free factor

If some factor is at least $Q$, take the first one in a
fixed ordering with this property. It has weight one or
a logarithm, since the $U$ factors are shorter. Write it
as $z$ and the product of all other factors from (8) as
$u$. The input is $d z$, $d=d_0 u$, and the phase from
the restored totient is
$\mathrm e(-\xi\varphi(d_0)(u z-1))$, an affine twist in $z$.
We can restrict to good $d$ by §3. Given $d_0$ and the
other factors, $z$ lies in an interval from the conditions
on $n$, $q=u z$, $P^+(d_0)$ and $Q$, subject to
$(z,H)=1$ and $d z\equiv n_0\bmod H$. Thus $(d,H)=g$
and at most $g$ classes of $z\bmod H$ are needed. On
each, remove the logarithmic weights by partial summation
(their supremum and total variation are $O(A)$) and
apply (2) with the affine twist on arbitrary subintervals.
The available upper count per class is $O(R/(dH))$
and $R/(dH)\gg Q\Delta/H\ge X^{.002}$,
so the short subintervals also satisfy the needed bound
trivially with this normalization. The total estimate is
$$
 \ll A^{O(1)} e^{-\Omega(W)}
       \sum_{\substack{d\le4X/Q\\g\mid d}}
            \tau_H(d)^{O(1)}\,\frac{gR}{dH}
              \ll (R/H)e^{-\Omega(W)} .
$$
Indeed $\tau_H(gd')=\tau_H(d')$ and the reciprocal
divisor moment is polynomial in $A$ as in §3.

### All factors below Q

In the fixed order multiply the factors of $q$ from (8)
until their product $e$ first reaches $Q$, which it must
since $q>Q$. Split by the position of that factor. Then
$Q\le e\le Q^2$, and the condition on the preceding
partial product is entirely on the $e$ side. Write
$q=u e$ and $d=d_0 u$. The restored totient factor is
$$
              \mathrm e(\xi\varphi(d_0))\,
              \mathrm e(-\xi\varphi(d_0) u e),
$$
of the first type in (5). The remaining interaction
between the $d$ and $e$ weights is
$$
           \frac{\mathbf1_{u e>\max(Q,P^+(d_0))}}{\ln(u e)} .
$$
Define this to be zero when the indicator is zero.
Expand it in the integer $e$ variable on the same
cyclic group as in §5, using zero off $1\le e\le 4X$.
Its total variation and supremum are bounded uniformly
in $d_0,u$. The geometric sum estimate and partial
summation give coefficient bounds with the same
summable budget $O(A)$, independent of the $d$ label.

There can be several $d_0,u$ for a fixed $d$, and
hence several $\theta_d$. For precision, before
applying (5), collapse the factorizations of $e$
into a single $b_e$ with the claimed divisor bound.
On the other side the sum of absolute coefficients
at fixed $d$, after extracting the uniform Fourier
coefficient bound just given, is at most
$(A\tau_H(d))^{O(1)}$. Choose one label at each $d$
randomly with probability proportional to its absolute
coefficient, giving it their full absolute mass times
its unit phase. Ignore empty or zero-mass choices.
The expectation recovers the entire sum and (5)
applies uniformly to each choice. As before bad $d$
were discarded at negligible cost by §3. This finishes
the last case of (8) and proves (1).

The restored input can therefore appear with exactly
its original weight, whatever its slot. At the prescribed
start, a sum involving the full remainder would require
control of its dependence on many different shifts of
$n$. The reduction to (3) above only handles the added
nonlinear term at one of them.
