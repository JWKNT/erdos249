# Joint early phases persist under observations finer than the residual scale

At every legal gap, step and physical start, an early part of the
actual proper-divisor phase supplies **$W-o(W)$ bits of entropy**
in its first $W$ binary places, with $W$ of order $\sqrt{\ln X}$.
This persists after giving real approximations to the whole
reading and the remainder, and enough prime observations to
predict the true omitted turns through $W$ ordinary advances.
The conditional entropy result is in §10.

For the intact test, cancellation would require the remainder
to carry almost the entire early word even after these reports.
The criterion in §§11–12 uses the original odd pairing at
frequency one with all rows. A fixed proportional information
deficit at one step implies many starts with both signed gains
positive at almost all steps. A deficit greater than $.332$
by a fixed amount suffices at the tested step itself.
No such deficit is established for the actual remainder.

Use [Early Band](paired-intact-early-band.md), with any fixed
$.1\le a<.1+.8\ln2$. The estimate (1) there continues to hold
with a weight from the **full real actual reading and its real
remainder** at resolution
$$
                         X e^{-KW}
$$
for any fixed $K\ge1$, taking $c$ sufficiently small depending
on $K$. This includes observations much finer than the scale
$Xe^{-.68W}$ of the available absolute error bound.
The key is to hide two primes per slot, giving exponential
conditional angular cancellation on each of a positive proportion
of the slots. This allows Fourier inversion even with exponentially
many real frequencies. The result does not exclude cancellation
by the fractional part of the remainder.

## 1. Statement

Fix $K\ge1$ and a positive integer $d$. At a common integer
scale $X$ take $d$ trials as in Early Band §1, each with
its own legal $t_v,p_v,G_v$, for $1\le v\le d$.
Use the **same** original row $r$ in all of them. Let
$A_{vi},B_{vi}^*,E_{vi},U_{vi}$ for $i=0,1$ be their full
actual, early sublist, residual, and true omitted turns
respectively, with common $W=\lfloor c\sqrt{\ln X}\rfloor$
and common $a$. Thus $E_{vi}=A_{vi}-B_{vi}^*$ as real
numbers. To recall the cut, $P=m/10$ with $m$ the bit length
of $X$, $Y=e^W$, $\Pi=\prod_{q\le P}q$ over primes,
$h_v=2p_v\Pi$ and $N=\lfloor X^{.8}\rfloor$.
The full reading uses complementary divisors with all primes
above $P$, at the original lengths $L$ and $m$. The sublist
requires one of these primes at most $Y$ at slots $j\le W$,
or at most $am$ at later slots. We also allow restoration
of the whole last $\lfloor KW\rfloor$ slots as in §7.

Take $c$ sufficiently small in terms of $K,d,a$.
Set $\mathbf x=X^{-1}(A_{vi},E_{vi})_{v,i}$.
Write $e(u)=\exp(2\pi\mathrm i u)$.

Take arbitrary integers $k_v$, not all zero, $|k_v|\le e^{.01W}$.
At each trial choose either reference $i_v$. It suffices to have
one $v$ with $k_v\ne0$ whose column $t_v+2rh_v$ is separated
from the other active columns with the same step. Precisely,
for each $u\ne v$ with $k_u\ne0$ and $p_u=p_v$, require
$$
       |t_v-t_u-s|>2W\qquad
                      (s\in\{0,h_u,G_u,G_u+h_u\}).            \tag{1}
$$
This is automatic for a single nonzero $k_v$ and unrestricted
other observations. No separation hypothesis is needed across
distinct steps. Then uniformly in all the choices, real $\alpha$,
integers $|\ell_{vi}|\le e^{.01W}$, and complex-valued functions
$F$ on $\mathbb R^{4d}$ bounded by one with Lipschitz constant
at most $e^{KW}$,
$$
   \boxed{\displaystyle
    \left|\mathbb E_r F(\mathbf x) e\left(
       \sum_v k_v B_{v i_v}^*+ \sum_{v,i}\ell_{vi}U_{vi}+\alpha r
                             \right)\right|\le e^{-\Omega(W)} .}   \tag{2}
$$
Here and below the constants can depend on $d,K,a$.
The same assertion holds with $\mathbf x$ enlarged by the
normalized real readings $X^{-1}B^*_{vi}$, by composing with
a fixed linear map and slightly increasing $K$.

## 2. A mixed reciprocal sum over two primes

Suppose $2^{.04W}\le D=2^s\le 2^{.2W}$ and $a_0$ is odd.
Take two disjoint prime lists $\mathcal P_1,\mathcal P_2$
in $[e^{.8W},e^W]$, each with reciprocal mass bounded below
by a fixed positive constant. Draw $b,q$ independently from the
respective lists with probability proportional to the reciprocal
prime. Bars below denote inverses modulo $D$.
For any fixed $B_0>0$ uniformly over real $|\Lambda|\le e^{B_0W}$,
$$
 \left|\mathbb E_{b,q} e\left(
   \frac{a_0(1-\bar b)(1-\bar q)}D
       +\Lambda(1-1/b)(1-1/q)\right)\right|
                          \le e^{-\Omega_{B_0}(W)}.             \tag{3}
$$

First consider all odd integers $q$ in $[V,2V)$ with
$e^{.8W}/2\le V\le e^W$. If $a'$ is an integer with
$D/\gcd(a',D)\ge4$ and $|\Lambda'|\le 2e^{B_0W}$, then
$$
       \sum_{q\text{ odd}}\frac1q
              e\left(\frac{a'\bar q}D+\frac{\Lambda'}q\right)
                          \ll e^{-\Omega_{B_0}(W)}               \tag{4}
$$
on any subinterval of $[V,2V)$. Put $H=V/D\ge e^{.65W}$ and
$Z=|\Lambda'|/V$. For $Z\le e^{.2W}$ the complete dyadic
sum over odd residues vanishes by inversion and summing the
geometric progression. Partial summation gives $O((1+Z)/H)$.

For $Z>e^{.2W}$ split into the odd residue classes modulo $D$.
In each, the modular phase is constant. Write $q=u+Dn$ and
$f(n)=\Lambda'/(u+Dn)$ on the resulting interval of length
at most $H+1$. Use $l=\lceil4B_0+8\rceil$ differences with
shift length
$$
               R=\left\lfloor H(e^{.15W}/Z)^{1/l}\right\rfloor .
$$
Then $e^{.35W}\le R=o(H)$. Repeated Cauchy gives
$$
  \left| H^{-1}\sum_{n\in I}e(f(n))\right|^{2^l}
    \ll_l R^{-1}+\mathbb E_{1\le r_1,\ldots,r_l\le R}
       \left|H^{-1}\sum_{n\in I'}e(\Delta_{r_1}\cdots\Delta_{r_l} f(n))
       \right| .                                                \tag{5}
$$
Here $I'$ keeps all translates inside $I$. For one step extend
the summand by zero, replace it by its average over shifts
$1,\ldots,R$, and apply Cauchy over the interval enlarged by $R$.
Expanding the square and grouping by positive differences gives
the estimate, and iteration with Jensen gives (5).

Except on a fraction $O_l(e^{-.03W/l})$ of shift tuples all
$r_i\ge R e^{-.03W/l}$. By integrating $f^{(l+1)}$ over the
shift box, the derivative of the differenced phase is monotone,
of fixed sign and magnitude
$$
   \asymp_l \frac ZH\prod_{i=1}^l\frac{r_i}H,
   \qquad
   \gg_l e^{.12W}/H,\qquad \ll_l e^{.15W}/H<1/2 .
$$
Thus the inner sum is $O_l(H e^{-.12W})$ by the elementary
first derivative bound. Indeed for the differenced phase $g$
the consecutive increments $g(n+1)-g(n)$ are monotone under the
same bounds. Write $e(g(n))$ as the difference of successive
exponentials divided by $e(g(n+1)-g(n))-1$ and sum by parts.
The inverse denominators have size and total variation
$O_l(H e^{-.12W})$ by the cotangent formula, with an endpoint
term of size at most one. This proves exponential saving in (5).
Summing the $D$ classes and using partial summation for $1/q$
gives (4).

To prove (3) apply Cauchy over the prime $q$, then majorize
the squared absolute value over $q$ by the sum over **all odd
integers** in the indicated range with weight $O(1/q)$.
Expanding the square leaves two independent primes $b,b'$.
Up to a constant phase the inner character is (4) with
$a'=a_0(\bar b-\bar b')$ and $|\Lambda'|\le2e^{B_0W}$.
Failure of its dyadic hypothesis requires $b\equiv b'\pmod{D/2}$.
For fixed $b$ the probability of this is
$O(W/D+e^{-.8W})$ by counting all integers in the residue
class on dyadic intervals. Pay $O(W)$ for the inner $q$ sum
in this case. Otherwise sum (4) over $O(W)$ dyadic intervals.
This proves (3), without an exponential sum over primes.

## 3. Approximating the real readings

Use the same $\nu,T,M$ and initial splitting of $r$ as in
[Early Band §3](paired-intact-early-band.md#3-the-observed-terms-and-the-true-tails).
Set $C_0=10(K+2)$, $J=\lceil C_0 W\rceil$, $Y'=e^J$.
Record the hits of all primes up to $Y'$ at the four remote
bases of all $d$ trials, in the slots
$$
                 1\le j\le J,\qquad L<j\le L+J.
$$
At each prime above $am$ not dividing the progression step
this requires observing $O_d(J)$ distinct residue classes,
merging coincidences. Through $am$ all records are fixed on
each $M$-class, as they are also at the individual step prime
for its own trial. Invert the slope at each other label.
The distribution estimate and majorants in Early Band §2
apply with $W$ there enlarged to a sufficiently large fixed
multiple of $W$ here and with $c$ decreased accordingly.

The phase $\sum k_v B^*_{v i_v}+\alpha r$ has exactly the
form of Early Band (3), even with all these trials, since
every later band term is affine on each $M$-class and every
early one has its required dyadic residue. Approximate the
omissions as in Early Band §3 using $J,Y'$ instead of $W,Y$.
The total error after the multipliers is $O(e^{-2W})$.
For the normalized real $A_{vi}$ use only slots through $J$
on the remote side, replacing $V_P$ there by $V_P-V_{Y'}$
and replacing the linear factor $n$ in the product difference
by its value at $r=0$. Keep every reference exactly as a
constant. The normalized error is
$$
       O(2^{-J}+ (\ln X)e^{-J}+N\max h_v/X)
                                      =O(e^{-(K+2)W}).
$$
For the normalized real $B^*_{vi}$ truncate and freeze the linear
factor in the same way, without any change of prime cutoff.
Use differences of these approximants for the normalized real
$E_{vi}$. All are functions of the record. The Lipschitz
cost is $O_d(e^{-2W})$. Crucially, the dyadic angle of
$B^*_{vi}$ in the exponential remains **exact**, with no such
freezing there.

Apply the argument of Early Band §4, including the bounded
weight in the record function. The large-denominator cases
are complete. In each small-denominator piece the linear phase
is fixed to negligible error, the new step primes are frozen,
and independent uniform residues at the remaining primes give
the record law with total error $e^{-\Omega(W)}$.

## 4. Independent pairs across many slots

Use the index $v$ of (1) and $s=0$ in its remote list at
$.1W\le j\le.2W$. Define available primes as in Early Band §5
but also exclude all step primes and all divisors of **nonzero**
determinants of distinct remote labels in the enlarged record.
For the linear forms $t_u+s+j+4p_u\Pi r$, remove the common
factor $4\Pi$ and use the determinants
$$
       p_u(t_{u'}+s'+j')-p_{u'}(t_u+s+j).
$$
Only polynomially many primes in $\ln X$ are excluded.
For equal steps, no active early column of another trial
coincides with the tested label by (1), and none of the other
three columns at the chosen trial can coincide by legality.
For different steps an identically zero determinant requires
$p_v\mid t_v+j$. This affects at most one tested $j$, which
we discard. Coincidences with late slots carrying a dyadic
term beyond $W$ do not matter since their cutoff $am$ is below
the available primes. Coincidences with the other real
observations are permitted. In the independent model each
available prime acts at a given class on **all** its labels
at once.

Use two disjoint subranges $e^{.8W}<b\le e^{.9W}$
and $e^{.9W}<q\le e^W$ for the available primes. Their
reciprocal masses are bounded below by Mertens' theorem.
Use the Poisson replacement of Early Band §5 on the distinct
classes. In particular at distinct tested slots these counts
are independent with the corresponding means. As there,
the total variation cost is $e^{-\Omega(W)}$ and one can
read repeated prime hits by retaining only the distinct
prime factors at each label.

Freeze all unavailable primes and take the good slots (5)
of Early Band. Their valuation estimate still applies
verbatim after the enlarged pattern comparison, since one
uses only the original trial $v$ for that estimate and removing
more available primes from the product can only decrease
the valuations. More precisely the exceptional probability
was bounded using **all** primes through $Y$ on the original
sample before any splitting, so the same upper bound covers
any choices of the available subsets on the small-denominator
pieces. There are at least $.04W$ good slots except with
total probability $e^{-\Omega(W)}$, allowing the one deletion
above.

At each good slot independently the event of exactly one
available prime in each of the two subranges has probability
bounded below by a fixed positive constant. Except with
probability $e^{-\Omega(W)}$ at least $\eta W$ such slots
succeed for a fixed $\eta>0$, by the binomial lower tail.
Freeze these success indicators and all remaining data except
for the two prime names at every successful slot. Those names
have precisely the independent laws of §2.

At one such slot put $D=2^{j-v_2(k_v C_j)}$ with $C_j$ as
in Early Band §5. Its range is as in (3). The exact
dyadic phase at the active label has the dependence
$$
                    a_0(1-\bar b)(1-\bar q)/D
$$
up to a constant, with $a_0$ odd. All other active early
labels are unaffected. Every frozen-linear real observation
in §3, including the omission approximants, depends on
these two primes through a **real affine function of**
$(1-1/b)(1-1/q)$. Indeed all prime cutoffs involved are
either below both primes, or at least $Y$ and thus include
both. In the latter case the no-prime indicator vanishes.
The linear factor and every other product factor are fixed.
No label can meet two different successful slots in this
dependence, by the determinant exclusions and distinctness
of the tested bases. Consequently each real observation is
a constant plus a sum over successful slots of such functions.
The individual coefficients are bounded by $e^{O_{d,K}(W)}$
even including the omission multipliers.

## 5. Paying for the observations

On these conditional records approximate the bounded Lipschitz
weight by a trigonometric polynomial with frequencies at most
$e^{(K+3)W}$ in each coordinate up to rounding. All real
normalized approximants lie in an absolute compact box,
also on the artificial patterns since all product factors
lie in $[0,1]$. Multiply by a fixed cutoff equal to one
on this box, extend periodically with a sufficiently large
fixed period, and use product Fejér means. The first moment
of the order-$n$ Fejér kernel is $O((\ln n)/n)$ by its
elementary sine bound, so the approximation costs
$O_{K,d}(e^{-2W})$. The sum of absolute coefficients is
$e^{O_{K,d}(W)}$ by counting frequencies.

For each Fourier term, independently at every successful slot
apply (3), with $B_0$ a fixed constant depending only on $K,d$.
This bounds the conditional expectation of that character by
$e^{-\Omega_{K,d}(W^2)}$. Summing the absolute coefficients
still gives the desired estimate. The discarded probability
and the errors of passing to the conditional records were
charged **before** this Fourier expansion, at bounded cost.
This proves (2).

## 6. Consequence for actual cancellation

At a fixed trial with $A_i\equiv U_i\pmod1$ on every row,
(2) applied with $k_v=-1$ and the corresponding $\ell_{vi}=1$
implies
$$
     \left|\mathbb E_r F(\mathbf x)e(E_i+\alpha r)\right|
                                      \le e^{-\Omega(W)} .
$$
Thus exact agreement forces cancellation at the first harmonic
of the residual even
after observing its own real magnitude or those of the other
trials with arbitrarily large fixed $K$ as in (2). This is consistent
with an absolute error of many turns. The argument does not
deduce strict separation of the actual full means.

## 7. Restoring longer terminal intervals

The theorem includes the extension of Early Band §7 and allows
the entire final $\lfloor K W\rfloor$ slots of each list
to be restored in full. More generally each trial may use
a separate final length from zero to $\lfloor K W\rfloor$.
Take the resulting $B^*,E$ in both the phase and the real
observations. To see this, add all remote labels of these
terminal slots to the record. Keep the exact affine terms only
between the early and final slots, and for the restored terminal
values use the same real approximation as for the omission in §3.
The error in the angle including the multiplier is
$$
   O_d\big(e^{.01W}2^{KW}X2^{-L}
            ((\ln X)e^{-J}+N\max h_v/X)\big)=O(e^{-2W}).
$$
The normalized real estimates of §3 are unchanged because
these terminal slots are beyond $J$. Any coincidence of a
terminal label with a hidden slot of a different trial merely
adds another affine function of the real product in §4 with
coefficient of size at most $e^{O_{K,d}(W)}$. Thus the proof
through §5 is unchanged.

## 8. Arbitrary readings of real bins

In (2), including §7, $F$ can instead be any bounded-by-one
function of the following integer observations for **all**
the trials and both references. Independently for each
$Z\in\{A_{vi},B_{vi}^*,E_{vi}\}$ take any real shift
$u_Z$ and any grid width $\Delta_Z\ge Xe^{-KW}$, and report
$$
                  \left\lfloor\frac{Z-u_Z}{\Delta_Z}\right\rfloor.
                                                                    \tag{6}
$$
One can thus disclose the reading and residual to many more
binary places than the exponent $.68W$ in the real bound on
the residual, with no regularity condition on the use of these
reports. This statement also covers the indicators of finitely
many intervals. For a one-sided threshold choose a grid larger
than the whole real range with a boundary at that threshold.
A fixed number of grids per coordinate works by the same proof.

To verify the extra freedom, put $K'=\max(K,4)$, and refine
each grid into equal subdivisions of width $\Delta'$ satisfying
$$
               Xe^{-K'W}/2\le\Delta'\le Xe^{-K'W}.
$$
For example divide by $\lceil\Delta_Z e^{K'W}/X\rceil$.
Use throughout the choices for (2) with $K'+2$ in place
of $K$, including that choice of small $c$. We claim that
for each single report,
$$
         \sup_{u\in\mathbb R}
         \Pr_r\left(\left\|(Z-u)/\Delta'\right\|\le e^{-W/2}\right)
                                       \le e^{-\Omega(W)} .       \tag{7}
$$
After this, replace the step function of the refined real
bins by its average under independent uniform shifts of each
coordinate of sizes at most $\Delta'e^{-W/2}$ in real units.
The resulting function stays bounded by one and has Lipschitz
constant $O_d(e^{(K'+.5)W})$ in normalized coordinates, by
translating the averaging boxes. Outside the boundary strips
it agrees with the original function. Equations (2) and (7)
therefore give the assertion. For several grids on one
coordinate one may average with a shared shift of size at most
the smallest such tolerance.

### Proof of the boundary estimate

It suffices to show
$$
           |\mathbb E_r e(l Z/\Delta')|\le e^{-\Omega(W)}
                                 \qquad(1\le |l|\le e^{.1W})     \tag{8}
$$
by interval discrepancy, or the Fejér kernel with order
$\lfloor e^{.1W}\rfloor$ centered at $u/\Delta'$ and normalized
to have height one. This kernel is bounded below by $1/2$
in the target strip for large $W$, with constant coefficient
the reciprocal of its order and coefficient absolute sum one.

Use just the trial of $Z$ in the real approximations and
prime observations in §3. Their normalized real errors,
multiplied by $|l| X/\Delta'$, are $O(e^{-2W})$. There is
no additive row twist here. Use independent prime observations
directly on the original interval as in Early Band §2.
At remote base zero use the slots
$$
   \begin{cases}
     .1W\le j\le .2W &\text{for } Z=A_{vi}\text{ or }B_{vi}^*,\\
     1.1W\le j\le 1.2W &\text{for } Z=E_{vi}.
   \end{cases}
$$
The latter slots lie after the early terms, before any
restored terminal ones. There the unrecovered term is
$V_{am}$, approximated by $V_{am}-V_{Y'}$ with frozen
linear factor. Use available prime ranges
$$
              e^{.4W}<b\le e^{.5W},\qquad e^{.75W}<q\le e^{.8W}.
$$
Remove the step prime and the divisors of all nonzero label
differences as before. The same Poisson comparison gives
at least one slot with exactly one of each of these primes,
except with probability $e^{-\Omega(W)}$. No valuation check
is needed. Freeze the first such slot, all multiplicities
and all other prime identities. The two names remain
independent with reciprocal weights.

The conditional phase is a constant plus
$\Lambda(1-1/b)(1-1/q)$, where
$$
  e^{2.9W}\le |\Lambda|\le e^{(K'+1)W}.
$$
Indeed each case uses one Euler product through $Y$ or $Y'$
with its full coefficient $\pm l2^{-j}(t_v+j)/\Delta'$.
The product of all the other factors is at least a constant
times $1/J$ by Mertens' theorem, even in the artificial model.
The bound follows since $K'\ge4$ and $j\le1.2W$.

Apply the Cauchy argument of §2 without the modular phase.
The diagonal $b=b'$ costs $O(W e^{-.4W})$ after enlarging
the $q$ sum to odd integers. For distinct $b,b'$,
$|1/b-1/b'|\ge e^{-W}$. Thus with
$|\Lambda'|=|\Lambda|\cdot|1/b-1/b'|$ the parameter
$|\Lambda'|/V$ exceeds $e^{.2W}$ for every dyadic interval
in the $q$ range. Use exactly the large-$Z$ differencing
argument proving (4) with progression modulus two for the
odd integers, so $H=V/2\ge e^{.65W}$. That argument used
no nontrivial dyadic phase. It gives exponential saving
uniformly, proving (8) and (7).

## 9. What is left after these observations

As a concrete specialization let $d=1$, $i=0$ or $1$ and
write $\mathcal D$ for the vector of reports (6).
Choosing phases of the function of $\mathcal D$ optimally in
(2), with $k=-1$ and omission multiplier one at reference
$i$, gives for the original intact test
$$
  \mathbb E_{\mathcal D}
     \left|\mathbb E_r[e(E_i+\alpha r)\mid\mathcal D]\right|
      \le e^{-\Omega(W)}
            +2\pi\mathbb E_r\|A_i-U_i\| .                      \tag{9}
$$
This is a conditional statement averaged over the actual
reports, with the frequency $\alpha$ fixed outside the
average. A lower bound for the left side larger than the
exponential term would give a genuine discrepancy. But the
real grid width $Xe^{-KW}$ still grows, even for arbitrarily
large fixed $K$. Nothing above controls the last fractional
turn of the residual after conditioning on $\mathcal D$.

## 10. Almost all $W$ binary places after conditioning

For one trial the entropy conclusion reaches the full length
of the early word, up to $o(W)$ bits. Keep any $a$ as in §1
and either the original sublist or the restoration in §7.
Write $[y]_W=\lfloor2^W\{y\}\rfloor$. All entropies below
are in bits over the original uniform row variable.

Use the reports $\mathcal D$ of §8 for this trial. Also disclose
the following record $\mathcal R$ at each physical start $t$.

* Give $r$ modulo $M=2^{W+2}\prod_{P<q\le am}q$.
* With $K'=\max(K,4)$ and $J=\lceil10(K'+4)W\rceil$, at every
  remote base give the divisibilities at primes through $e^J$
  at offsets $L-\lfloor KW\rfloor<j\le L+J$. If desired, omit
  the offsets up through $L$.
* Give all reports $\mathcal D$.

Then at every legal trial, uniformly, for either reference
$$
                     H_r([B_i^*]_W\mid\mathcal R)
                                   =W-o(W).                     \tag{10}
$$
More precisely for any fixed $0<\epsilon<1/10$ and
$w=\lfloor(1-\epsilon)W\rfloor$, the joint law of
$[B_i^*]_w,\mathcal R$ is within $e^{-\Omega_\epsilon(W)}$
in total variation of a uniform $w$-bit word independent of
the actual record. Its conditional entropy is
$w-O(e^{-\Omega_\epsilon(W)})$.

References are constants at fixed trial. The record determines
$U_i(t+s,r)$ to error $o(2^{-W})$ for every $0\le s<W$
using the same approximations as §3, since at least
$J-W$ late slots beyond each advanced cutoff are available.
If such a start lies just past the scan use the defining formulas
there. The approximations use no hidden prime names in the
early slots.

### Simultaneous control of larger dyadic frequencies

Fix $0<\epsilon<1/10$. Repeat §§2–5 with the following changes.
The tested slots are now
$$
              (1-\epsilon/8)W\le j\le W .
$$
The valuation argument of Early Band §5, applied to
all slots through $W$, gives at least $\epsilon W/20$ slots
with $v_2(C_j)\le\epsilon W/8$ outside probability
$e^{-\Omega_\epsilon(W)}$. Indeed the total contribution
from the random primes can be restricted to less than
$\epsilon^2 W^2/1000$, with an exceptional single slot for
the two-part of $n$. The other deterministic contributions
are $o(W^2)$, uniformly at fixed $\epsilon$. The pattern
lemma only needs to be used here at the original choice
of $c$, independent of $\epsilon$. At least $\eta_\epsilon W$
of these slots have the successful pair of available prime
hits except on the same order of exceptional probability.
For every integer
$$
                    1\le |k|\le2^{(1-\epsilon/2)W}
$$
at every one of these successes
$$
                 2^{\epsilon W/4}\le 2^{j-v_2(k C_j)}\le2^W.
$$
Use disjoint prime ranges with logarithms in
$[.92W,.95W]$ and $[.96W,W]$, respectively. The proof
of (3) now has $H=V/D\ge e^{.25W}$. In the derivative
argument take $l=\lceil 10 B_0+20\rceil$ so
$R\ge e^{.13W}$, and use the same $.2W,.15W,.12W$
thresholds. The exceptional pair probability remains
exponentially small, now depending on $\epsilon$.
Consequently the conditional character bound remains
$e^{-\Omega_\epsilon(W^2)}$ simultaneously for this entire
frequency range. None of the new names affect the extra
records at late offsets, by disjointness at this trial.

For clarity, the Dirichlet step must be common to these
frequencies. Unlike (2) we require no separate linear twist
here. On an $M$-class write the affine slope from the later
slots as $\beta$ **before** multiplying by $k$, and do the
approximation $|\beta-b/d'|\le2/(d'T^8)$ once per class.
All large-denominator majorant bounds persist for every such
$k$, because on each progression of modulus $l'\le T^{.1}$
we have $0<|kl'|<d'$ when $d'>T$. Thus
$\|k l'\beta\|\ge1/(2d')$, and the loss after summing over
the frequencies still leaves a negative power of $X$.
When $d'\le T$, freeze $\beta u$ before applying any Fourier
expansion as in Early Band §4. Its error is $O(T^{-5})$.
The records, the successful slots and the exceptional events
are now independent of the tested frequency.

### Turning the simultaneous estimate into entropy

Put $w=\lfloor(1-\epsilon)W\rfloor$, and add to $B_i^*$ an
independent real variable $U'$ uniform on $[0,2^{-w}]$.
We claim that $[B_i^*+U']_w$ and $\mathcal R$ have joint law
within $e^{-\Omega_\epsilon(W)}$ in total variation of a uniform $w$-bit word
independent of the actual record.

To test this take any function of that word and the record
bounded by one, subtract its uniform word mean at each record
and integrate in $U'$. The resulting function of the angle
has zero constant coefficient at each record, bound two and
Lipschitz constant $O(2^w)$ by translating the uniform interval.
Smooth the real reports exactly as in §8, costing $o(1)$ by
(7), preserving the zero angle mean. The continuous function
of the normalized real coordinates has Lipschitz bound
$O(e^{(K'+.5)W})$. All remaining discrete record parameters
are fixed before integrating the hidden names in the model.
The real approximations of §3 for the coordinates and §7 for
the restored terminal phase incur $o(1)$ after these Lipschitz
costs. In particular the terminal error before multiplication
by the angular Lipschitz constant is
$O(2^{KW}e^{-J+o(W)}+2^{KW}N h\,2^{-L})$.

On the large-denominator classes pass to pattern majorants
**before** expanding, at bounded-function error
$e^{-\Omega(W)}$. At fixed pattern use Fejér approximation in
the angular variable only, of order
$\lfloor2^{(1-\epsilon/2)W}\rfloor$. Its error is $o(1)$
uniformly by the first moment bound, and the constant term
vanishes. The progression estimate above then suffices.
On the other classes use the product law and discard the bad
events before any Fourier expansion. At fixed discrete records
and frozen data use the same angular Fejér approximation
and the real-coordinate approximation of §5. The constant
term in the angle is still zero. Each remaining term saves
$e^{-\Omega_\epsilon(W^2)}$ and the absolute coefficient sum
is $e^{O_K(W)}$. This proves the claim, including arbitrary
bounded tests on the unsmoothed discrete records.

All the $o(1)$ errors here are exponentially small at fixed
$\epsilon$. In particular the angular Fejér error is
$O(W2^{-\epsilon W/2})$. Apply this smoothed result with
$w'=\lfloor(1-\epsilon/2)W\rfloor$ instead of $w$. The
unsmoothed $w$-bit word can differ from the first $w$ bits of
the smoothed $w'$-bit word only when the latter lands in the
first fine bin of a coarse bin, since the added shift lies in
$[0,2^{-w'}]$. This has probability at most
$2^{w-w'}+e^{-\Omega_\epsilon(W)}$, proving the stated
total variation estimate without smoothing.

Conditional on $\mathcal R$, couple the unsmoothed word to a
uniform one with mean mismatch probability
$\delta\le e^{-\Omega_\epsilon(W)}$. Given the former, the
mismatch indicator and on mismatch the latter word suffice to
recover the uniform word. Thus the entropy loss is at most
$h_2(\delta)+w\delta$, with $h_2$ binary entropy. This proves
the more precise assertion, and gives (10) by taking
$\epsilon$ arbitrarily small with the same $c$.

## 11. The information needed to cancel the early part

Keep the single trial of §10 with a fixed legal gap and step.
For start $t$ write $Y_i=A_i-U_i$ and
$$
  g_i(t)=\mathbb E_r\big[\cos(2\pi U_i)-\cos(2\pi A_i)\big],
      \qquad H_i(t)=\mathbb E_r\|Y_i\|,
      \qquad C(t)=\left|\mathbb E_r e(A_i)\right| .
$$
The last modulus is common to both references, which change
only a constant rotation of the remote list. Use the taper
and common weight $\omega_*$ of
[Weighted §8](paired-intact-weighted.md#8-a-larger-coefficient-from-the-signed-transfer)
on the full scan $I$ with central interval $[2.557X,2.633X]$.
For any start function write
$$
 \langle f\rangle=\frac{\sum_I\lambda f}{\sum_I\lambda},\qquad
 \Gamma_i=\frac{\langle\omega_*g_i\rangle}{\langle\omega_*\rangle},
 \qquad \bar H_i=\langle H_i\rangle .
$$
Use any permitted reports of §10 at each start, common to both
references. Write
$$
   I_i(t)= I_r([B_i^*]_W\,;\,[E_i]_W\mid\mathcal R),\qquad
   \mathcal I=\langle I_0\rangle/W .
$$
Here $I_r$ denotes conditional mutual information in bits.
The definitions at the two references differ by $O(1)$ bits
pointwise, since changing a reference adds only a constant to
each reading, costing at most a binary carry per word. Thus
$\langle I_1\rangle/W=\mathcal I+O(1/W)$.

Let $h_2$ be binary entropy with its inverse taken on $[0,1/2]$.
Uniformly over all legal gaps and steps,
$$
 \boxed{\begin{aligned}
   \Gamma_i &\ge 1.424\,\bar H_i-o(1)
           \ge \frac{1.424}{3}\,h_2^{-1}(1-\mathcal I)-o(1)
                                                    \quad(i=0,1),\\
   \langle C\rangle &\le 1-2h_2^{-1}(1-\mathcal I)+o(1),\\
   \langle\min(g_0,g_1)\rangle
       &\ge\rho-\langle C\rangle-o(1)
        \ge\frac{\ln 2}{1.1}(.668-\mathcal I)-o(1),
 \end{aligned}}                                                  \tag{11}
$$
where $\rho=\exp(-1/(8\ln2))$. The last estimate is proved in §12.
Thus an $o(1)$ weighted gain would force **$(1-o(1))W$ bits of
conditional mutual information**. If the mutual information
is $o(W)$ on average, the full complex row means tend to zero
in tapered mean absolute value and the two tapered gains tend
to $\rho$. A fixed gap below $.668$ in $\mathcal I$ gives
$\gg X$ starts with both gains above a fixed positive constant
at that same prime.

There is also a consequence of **any fixed deficit from one**.
If $\mathcal I\le1-\xi$ for one legal prime, then
$\bar H_0\gg_\xi1$ by the estimate below. Since $\sum_I\lambda\gg X$
and $H_0\le1/2$, the unweighted sum of $H_0$ remains
$\gg_\xi X$ on deleting a sufficiently small fixed fraction
of the scan at each end. Apply
[Excess (1)](paired-intact-excess.md) to this prime as the
tested $q$, averaging its first inequality over all rows.
For any fixed $\eta>0$, all but at most an $\eta$ fraction
of the legal primes $p$ for this same gap have
$$
                \sum_{t\in I}(\min(g_{0,p}(t),g_{1,p}(t)))_+
                              \gg_{\xi,\eta} X .
$$
The length requirement of Excess holds since
$Nm^3\Pi=X^{.8+.1/\ln2+o(1)}$.
In particular each such prime has $\gg_{\xi,\eta} X$ starts
where both means are positive by fixed margins.

### From the word to the distances

Since $B_i^*=Y_i+U_i-E_i$ and $U_i$ is known to $o(2^{-W})$
from the record, knowledge of $[Y_i]_W,[E_i]_W$ and the record
determines $[B_i^*]_W$ up to $O(1)$ rounding choices on the circle.
Therefore (10) gives at every start
$$
 \begin{aligned}
 H_r([Y_i]_W\mid\mathcal R)
   &\ge H_r([B_i^*]_W\mid[E_i]_W,\mathcal R)-O(1)\\
   &\ge W-I_i(t)-o(W).
 \end{aligned}                                                    \tag{12}
$$
Encode the initial digit of $Y_i$ and the changes of consecutive
digits. The complete discrepancy doubles exactly by integrality
of $V_P$. Thus a change at position $0\le s<W-1$ requires
$\{Y_i(t+s,r)\}\in[1/4,3/4)$, implying
$$
          2\|Y_i(t+s,r)\|+\|Y_i(t+s+1,r)\|=1 .
$$
Subadditivity and concavity of $h_2$ give
$$
        1-\mathcal I\le h_2(\min(1/2,3\bar H_i))+o(1)
$$
after averaging (12). Indeed the mean change probability is
at most $3\bar H_i+o(1)$, since translating the normalized
taper by up to $W$ costs $O(W/X)$ in total variation. Here
the taper extended by zero is unimodal and $\sum_I\lambda\gg X$.
Use continuity of the inverse and the normalized theorem of
Weighted §8 to obtain the first line of (11).

### Reading the digits in reverse order

Write the $W$ digits of $Y_i$ as $b_0,\ldots,b_{W-1}$.
At start $t+s$ the complete unit equals
$$
 e(Y_i(t+s,r))=(-1)^{b_s}
      e\left(\sum_{j=s+1}^{W-1}2^{-(j-s+1)} b_j\right)
                         +O(2^{s-W}).
$$
By §10 the omitted unit at that start is determined up to $o(1)$
by $\mathcal R$. Conditional on the later digits and the record,
let $d_s$ be the absolute bias of the sign $(-1)^{b_s}$, so
$C(t+s)\le\mathbb E d_s+O(2^{s-W})+o(1)$. Its conditional bit
entropy is $\mathbb E h_2((1-d_s)/2)$. Hence by the reverse chain
rule, Jensen and (12),
$$
   1-I_i(t)/W-o(1)
        \le h_2\left(\frac{1-W^{-1}\sum_{s<W}\mathbb E d_s}{2}\right).
$$
All sums over $s<W$ start at zero. This gives a pointwise
bound for the average of $C(t+s)$ over the $W$ starts.
Averaging with the taper and using concavity of $h_2$ again
gives the second line of (11). The first inequality of the
third line follows from the omitted mean
$\rho+o(1)$ uniformly by [Poisson](paired-poisson.md).

## 12. A stronger joint bound from an exponential weight

At each individual start $t$ we have
$$
   \frac1W\sum_{s<W}C(t+s)
       \le \frac{\ln 3.153-(1-I_i(t)/W)\ln 2}{1.1}+o(1).
                                                                    \tag{13}
$$
In particular the bound involving $.668$ in (11) holds also
as a local statement with $I_i(t)/W$ and the average of the
two-gain minimum over that block of $W$ starts, provided these
starts lie in the scan. For the numerical implication use
$\rho>.8349$ and $\ln 3.153<1.1(.8349)+.332\ln 2$.

### Arbitrary directions

For arbitrary real angles $\theta_s$ in turns set
$$
           P(y)=1.1\sum_{s<W}\cos(2\pi(2^s y+\theta_s)).
$$
We prove
$$
                  \int_0^1\exp(P(y))\,dy\le 3.153^W 2^{-W}.
                                                                    \tag{14}
$$
For each $s$ rotate the actual mean at $t+s$ to the positive
real direction, with arbitrary rotation for a zero mean. Add
to the rotation angle the record approximation of the omitted
turn there. For these choices $\theta_s$ depend only on
$\mathcal R$ at fixed $t$, and
$$
             \mathbb E_r P(Y_i)=1.1\sum_{s<W} C(t+s)+o(W).
$$
On each interval $[b2^{-W},(b+1)2^{-W})$ the variation of
$P$ is at most $2.2\pi$. Thus (14) bounds the sum of the
exponentials at the left endpoints by $e^{2.2\pi}3.153^W$.
At each fixed record use the probability distribution on words
proportional to these exponentials. Nonnegativity of relative
entropy against this distribution, followed by averaging over
the records, gives
$$
   H_r([Y_i]_W\mid\mathcal R)\ln 2
     \le W\ln 3.153-\mathbb E_r P(Y_i)+O(1).
$$
Combining with (12) proves (13). Averaging with the taper as
in §11 gives the last line of (11).

### The two preimages under doubling

Write $w(x)=\exp(1.1\cos(2\pi x))=\sum_j u_j e(jx)$.
The coefficients $u_j$ are nonnegative by expanding the
exponential of $.55(e(x)+e(-x))$. For an angle $\theta$ let
$$
          (L_\theta f)(y)=\sum_{2x=y\bmod1}w(x+\theta)f(x).
$$
If $f$ has Fourier coefficients $a_j$, the new coefficients
are bounded in absolute value by $2\sum_j u_{2n-j}|a_j|$
at index $n$. Define even weights $v_j$ on the integers by
$$
 \begin{aligned}
  10^6(v_0,\ldots,v_8)
    &=(1000000,728689,808349,653414,831332,\\
    &\hspace{35mm}621217,727058,627992,838515),\\
  v_j&=|j|/8\qquad (|j|\ge9).
 \end{aligned}
$$
We use the estimate
$$
             2\sum_n v_n u_{2n-j}\le3.153 v_j.                    \tag{15}
$$
Indeed each transfer increases $\sum_j v_j|a_j|$ by a factor
at most $3.153$. Starting from one and applying the transfers
in order $s=0,\ldots,W-1$, the constant coefficient of the
result equals $2^W\int_0^1\exp(P(y))\,dy$ by change of variables.
This proves (14).

For $j\ge24$ use $v_n\le1+|n|/8$ and $m'=2n-j$.
The sum of $u_{m'}$ over one parity is at most $\cosh(1.1)<1.67$,
and $\sum |m'|u_{m'}\le\sum (m')^2u_{m'}=1.1e^{1.1}$ by the
second derivative at zero. The left side of (15) is thus at
most $(2+j/8)1.67+1.1(3.01)/8<3.153j/8$. Negative indices
follow by evenness. For $0\le j<24$ the following integer
and rational check uses the exponential expansion through
degree 23. The remaining tail costs at most
$4(1+(23+24)/16)(1.1)^{24}/24!$ by the geometric series,
since the term of degree $l$ costs at most
$2(1+(23+l)/16)(1.1)^l/l!$.

```python
from fractions import Fraction as F
from math import comb, factorial

v = [1000000,728689,808349,653414,831332,621217,727058,627992,838515]
def weight(j):
    return F(v[abs(j)],1000000) if abs(j)<9 else F(abs(j),8)

def bound(j):
    z=F(1,10**16)
    for l in range(24):
        if (l+j)%2 == 0:
            z+=2*F(11,20)**l/factorial(l)*sum(
                comb(l,b)*weight((j+l)//2-b) for b in range(l+1))
    return z

L=F("3.153")
for j in range(24):
    assert bound(j)<=L*weight(j)
x=F(11,10)
assert 4*(1+F(23+24,16))*x**24/factorial(24) < F(1,10**16)
def exp_hi(t):
    return sum(t**l/factorial(l) for l in range(24))+2*t**24/factorial(24)
assert exp_hi(x)<F("3.01")
assert sum(x**l/factorial(l) for l in range(0,24,2))+2*x**24/factorial(24)<F("1.67")
a=x*F(".8349")+F(".332")*F(".693")
assert sum(a**l/factorial(l) for l in range(24))>L
```

These estimates still allow the residual to carry the full
word required for exact agreement. We have no unconditional
upper bound for $\mathcal I$ strictly below one.
