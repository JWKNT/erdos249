# A common possible exception across all gaps and steps

Use the [disjoint trial](paired-disjoint.md) with its full
interval $I$ of physical starts, length $.078X+O(1)$. Every
legal gap is at most $.075X$. Put $M=m^3$, $h_p=2p\Pi$ and
$J=\lfloor c\sqrt m\rfloor$ for a sufficiently small absolute
$c>0$. A selection $S$ removes the proper divisors in the bands
$(2^{j-1},2^j]$ for $j\in S\subseteq[J,2J]\cap\mathbb Z$.
Write $V_S$ for the retained table. The empty selection is
the **original test**. Use the same selection at both lengths
in the original odd pairing and retain all $N$ rows at
frequency one.

## 1. Statement

There are constants $a>0$, $K<\infty$ such that at every sufficiently
large scale, **apart from at most one selection**, the following
hold for every legal gap.

* For **each** legal prime step and each reference separately,
  at least $aX$ starts have gain $>.62$.
* For **all but $K$** legal step primes, at least
  $aX$ starts have both gains $>a$ simultaneously.

The possible exception is common to the two conclusions and to
**all** gaps and steps. The prime exceptions in the second
conclusion can depend on the selection and gap. The gain is
the true omission mean minus the actual mean. One can use
either the original omission or the omission after the same
deletions. We also allow the initial band $1<d\le2^{J-1}$
as one additional independent choice. In particular the family
includes every prefix cut through $2^j$, $J\le j\le 2J$.

In fact, if **any** selection fails either conclusion, every
other selection has at least $.0007X$ starts at **every**
legal gap and step where all four actual and complete cosine
means have absolute value below $.58$. In particular a failure
at a nonempty selection would force this conclusion for the
unchanged comparison. We do not prove such a failure. The
empty selection may still be the sole exception.

The proof goes through a conditional distribution on the rows,
which also yields a stronger conclusion for a short obstructing
gap.

## 2. A common consequence of either failure

Write
$$
 Y_S(y)=\sum_{n\ge1}2^{-n}V_S(y+n),\qquad
 \Delta_u f(y)=f(y+u)-f(y),\qquad e(x)=\exp(2\pi i x).
$$
Call $S$ the first selection and $F$ its gap. Along a sequence
with $a\to0$ and $K\to\infty$ in the conclusions of §1,
a failure at $S,F$ gives **one** legal prime $p$ for which
$$
 \mathbb E_{t\in I}
   \big\|\Delta_{2h_p}\Delta_{h_p}\Delta_F Y_S(t)\big\|=o(1).
                                                               \tag{1}
$$
Here $\|\cdot\|$ is distance to the nearest integer. More
precisely either of the next two hypotheses suffices.

1. At one legal prime, for one reference, the gain exceeds
   $.62$ on only $o(X)$ starts. Apply
   [the fixed-threshold proof, §§2–3](paired-intact-threshold.md)
   through (7) with $k=1$ and any intermediate threshold strictly
   between $.62$ and $3\rho/4$. Its distance is precisely that
   in (1). The estimate holds on every fixed strict interior,
   hence gives (1) by boundedness.
2. On a family of legal primes of size tending to infinity,
   per prime, the larger actual cosine mean is at least
   $\rho-o(1)$ outside $o(X)$ starts. Apply
   [the growing-family estimate (1)](paired-intact-diverging.md)
   at this selection and gap. It bounds the mean square of
   the chord corresponding to the turn in (1), averaged over
   the family, by $o(1)$. Cauchy and selection suffice.

Both applications are valid for the retained tables. Since
$V_S$ is integral, the complete turns still double exactly
modulo one at an ordinary advance. Sliding the remote mean
by $2h_p$ still changes only its endpoints. Removing the bands
changes each omitted turn, and each scaled entering slot,
by $O(2^{4J-L})=o(1)$, since the sum of the available weights
at any slot is $O(2^{4J})$. Thus the reference tail bound,
the limiting joint omission laws and the small mean cost of
each fixed number of entering slots used in those proofs
are unchanged. In particular both omission means tend
uniformly to $\rho=\exp(-1/(8\ln2))$.

## 3. The other selection over the full progression

Assume (1) and take **any** other selection $T$ and any
legal gap $G$ and step prime $q$ for it. Let
$$
 B_T(y)=\Delta_{h_q}\Delta_G Y_T(y),\qquad y=t+2rh_q,
 \qquad I_0=I\cap(I-\max(F,G)).
$$
The complete remote phase over all $N\le r<2N$ is $B_T(y)$.
For uniform $t\in I_0$ we claim the empirical distribution of
$$
                          \Delta_F B_T(y)                    \tag{2}
$$
on the rows tends to Haar measure in probability. If $F=o(X)$,
on $I\cap(I-G)$ this holds even for **$B_T(y)$ itself**.

We prove a conditional form. In the first case put
$B=\Delta_F B_T$ and in the second put $B=B_T$. Take the
columns in this expression before cancellation. Record at
their first $20J$ slots and their slots
$L+1,\ldots,L+\lceil5\log_2 m\rceil+2$ all prime valuations
through $2^{.9J}$ capped at $1+\lfloor\log_\ell 2^{2J}\rfloor$
for prime $\ell$. Call this record $\mathcal R$.
For each fixed nonzero integer $k$ we prove
$$
 \mathbb E_{t,r}
   \left|\mathbb E[e(k B(y))\mid t,\mathcal R]\right|=o(1).   \tag{3}
$$
This gives the distribution claims by finite trigonometric
approximation.

Insert an arbitrary multiplier $g(t,\mathcal R)$ of modulus
at most one. Difference in $t$, keeping $r$ unchanged,
along each of the increments $h_p,2h_p$ and, in the second
case only, $F$. All these increments are $o(X)$. Specifically,
for a bounded integrand $u(t,r)$ of modulus at most one
and an increment $v$, average over the shifts $t\mapsto t+av$,
$0\le a<A$, and apply Cauchy to get
$$
 |\mathbb E_{t,r}u|^2\le
 \frac1A+\frac2{A^2}\sum_{d=1}^{A-1}(A-d)
 \left|\mathbb E_{t,r}u(t+dv,r)\overline{u(t,r)}\right|+o(1).
$$
The boundary error vanishes for fixed $A$. Iteration reduces
the proof to vanishing of the final correlations for every
fixed tuple of positive multipliers $d$ of the increments.
Indeed we can send the averaging lengths to infinity from
the last step backwards.

In each resulting phase replace $Y_T$ by $Y_T-Y_S$.
The contribution removed tends to zero in mean circular
distance by (1). To see this, commute all differences and
use $\Delta_{dv}=\sum_{a=0}^{d-1}E^{av}\Delta_v$, where
$E$ advances by one. The two $h_p$ increments together with
the $F$ difference supply the three factors in (1).
The extra translations are $o(X)$ or $G+o(X)$, including
the shift by $2rh_q$. Thus (1) is applied inside $I$ up to
$o(X)$ boundary terms. Both starting intervals have length
at least $.003X+O(1)$.

## 4. Cancellation after differencing

The remaining exponential involves only a signed sum of the
bands, at the columns of a product of differences. The **least**
column occurs once, with coefficient $\pm k$ and base $y$.
Every increment is positive and exceeds $20J$, so its early
slots are disjoint from all other early slots. There is no
separation requirement among the other columns. In particular
no condition on $F-G$ or on the primes outside their respective
legal trials is needed.

Here is the precise extension of
[the band estimate](paired-intact-bands.md) used at this step.

* For fixed $t$ couple the capped valuations in $r$ through
  $2^{2J}$ to independent residues at the different primes as
  in [the record proof, §§2 and 5](paired-intact-information.md).
  Include the early and late slots in all translated copies of
  the record, identifying repeated labels. Each final
  correlation involves at most $32$ columns and $O(J)$ labels,
  regardless of the fixed multipliers of the increments.
  Thus enlarging the absolute constant in the truncation
  parameter $R$ there and then choosing $c$ small gives
  total variation error $\exp(-\Omega(J))$. The tail of the
  bands after $20J$ costs $O_k(2^{-16J})$.
* At the least column $y+n$, the compulsory part supported
  on primes through $P=m/10$ is small enough at the required
  slots with probability $1-o(1)$ averaged over $t$ and the
  model residues. Indeed the expected logarithm of this part
  at each slot is $O(\ln m)$ for ordinary $t$ and fixed row,
  by summing $\ln\ell$ over prime-power divisibility tests.
  The event that the part exceeds $2^{.01j}$ is determined by
  the capped record. Markov and the coupling suffice for
  $\gg j$ good slots in $[.25j,.4j]$, with $j$ the highest
  differing band index.
* In the independent model leave unexposed primes in
  $(2^{.97j},2^j]$ except divisors of nonzero label
  differences. Only $m^{O(1)}$ primes are excluded. The
  multiplier, a product of translated record functions,
  is exposed. Each designated hit at the least column
  changes only that column of the low sum. A late slot
  supplies no term to the truncated low sum. All other
  outcomes are allowed in the nonnegative squared-modulus
  comparison. The slot argument of §§2–5 of the band
  estimate therefore gives $o(1)$, using coefficient
  $\pm k$ on the top band and the same signed combination
  of earlier bands at this column. If only the initial band
  differs, put $j=J-1$ and use instead (4) of
  [the full-progression proof](paired-intact-gram.md)
  with lower cutoff one. Its unexposed primes also exceed
  $2^{.9J}$ for large $J$.

This proves (3) by duality. The proof also gives (3) with
$B=B_T$ and **the entire scan** if $G=F$, even when $F$ is
large. Use just the first two increments in §3. The target
difference $\Delta_G$ already supplies $\Delta_F$ in (1),
leaving only translations of size $o(X)$. More generally if
$G=lF$ for a fixed positive integer $l$, use
$\Delta_G=\sum_{i=0}^{l-1}E^{iF}\Delta_F$ when disposing
of $Y_S$. This gives the same conclusion for $B_T$ itself
on $I\cap(I-(G-F))$.

## 5. Two ordinary times on two translates

At a start $s$ write $H(s)$ for the larger of the moduli of
the complete and length-$L$ remote means for $T,G,q$. Thus
$H$ bounds the absolute values of the two actual and the
two complete cosine means, regardless of the reference rotations.

The remote omission at each of $t,t+1,t+F,t+F+1$ is determined
by $t,\mathcal R$ to uniform error $o(1)$, using the first
case of (3). Indeed at a late input $x=t+b+2rh_q+n$, for
column offset $b$, replace $V(x)$ by
$$
              (t+b)(F_P(x)-F_{m^4}(x))-\mathbf1_{(x,\Pi)=1},
$$
where $F_z(x)=\prod_{\ell\le z,\ \ell\mid x}(1-1/\ell)$
over primes. By (2) of the disjoint trial the total weighted cost
including deletion, freezing, prime truncation and the tail is
$$
 O\left(2^{-L}(2^{4J}+Nh_q+m+Xm/m^4+Xm^{-5})\right)=o(1).
$$
All primes used here are within the record. In the cases
of (3) giving $B_T$ itself we need only $t,t+1$. Thus in
these cases $H(t)=o(1)$ in probability, and the actual and
complete remote turns individually tend to Haar over the rows
in probability on the specified intervals.

For general $F,G$ set
$$
 x=B_T(y),\qquad x'=B_T(y+F),\qquad z=x'-x.
$$
At time one the complete turns are $2x,2x'$ modulo one.
Condition first on the record and start. The absolute values
of the conditional means of $e(x),e(x'),e(2x),e(2x')$,
averaged over the record, bound the respective $H$ values
up to $o(1)$ by the preceding observation. Rotate each
conditional mean independently to the positive real axis.
Absorb the initial two rotations into $x,x'$ and hence
translate $z$ by a record-dependent amount. With
$$
 f_a(x)=2\cos(2\pi x)+\cos(2\pi(2x+a))
$$
we obtain, for all but $o(X)$ starts of $I_0$,
$$
 \frac{2H(t)+H(t+1)+2H(t+F)+H(t+F+1)}6
 \le \sup_{a,b}\int_0^1\max_x
              \frac{f_a(x)+f_b(x+z)}6\,dz+o(1).                \tag{4}
$$
Indeed after maximizing in $x$ the resulting functions of
$z$ and all their translates are uniformly equicontinuous
and bounded. Approximate by finitely many Fourier modes and
apply (3) at each nonzero frequency. This gives vanishing
mean error even with the record-dependent rotations.

The [rational check](experiments/paired_intact_twotime.py)
bounds the integral supremum in (4) by
$$
             55632233129/96000000000<.58.
$$
Here are the rounding details. Round $a,b$ to neighboring
points of the $1/A$ grid, $A=32$, with weights preserving
the mean. For the two shifted cosines the total loss after
normalization is at most $\pi^2/(6A^2)$ by Taylor's
inequality and variance at most $1/(4A^2)$. Take the maximum
and integral before bounding the convex combination by the
largest grid value.

For these fixed parameters round $x$ and $x+z$ by
$u\mapsto\lfloor Du+U\rfloor/D$, $D=128$, using a **common**
uniform $U\in[0,1)$. The normalized cost is at most
$\pi^2/D^2$, since the second derivative weights of the two
harmonics are $2,4$ on each side. Regardless of $x$, the
rounded difference is an unbiased rounding of $z$ to
neighboring grid points. Hence integrating over $z$ gives
uniform differences on the grid, even when $x$ was a maximizing
choice depending on $z$. Bound the rounded objective for each
difference by its discrete maximum. The check enumerates
these maxima with upper Taylor bounds on the cosines and
uses $\pi^2<10$ in both error terms.

## 6. Counting and uniformity

By (4) one of the four displayed starts has $H<.58$
for all but $o(X)$ initial positions in $I_0$. Exclude
endpoints where an extra ordinary advance leaves the scan.
Each successful start can be used at most four times.
As $.003/4>.0007$, this proves the asserted count for the
second selection, independently of its gap and prime.

If this implication from failure of either conclusion of
§1 were false for every choice of constants, take
$a=1/n$ with exceptional prime bound $K=n$,
and scales arbitrarily large for each $n\to\infty$.
The offending first selections and gaps give one of the
hypotheses of §2 along a subsequence. A second selection
violating the $.0007X$ count contradicts §5. All estimates
apply to the selected pair without summing errors over
the choices.

To deduce the common exception, any two failures involving
a failure of simultaneity are ruled out for small enough
$a$ by the same implication, since $\rho-.58>.25$.
If both failures are for individual references, use (1)
for each selection, with its own step and gap. Commute
the two operators in (1) on $I_0$. Their product applied
to $Y_T-Y_S$ has mean circular distance $o(1)$ there.
Indeed all translations to invoke (1) lie in $I$ apart
from $o(X)$ boundary points. On the other hand the first
harmonic of this product has mean $o(1)$ by §4, this time
coupling the uniform ordinary start directly by §2 of the
record proof, with at most $64$ columns. The least column
still has coefficient one. This contradiction, with the
same sequence argument for the constants, proves §1.

## 7. What a nonempty exception would imply for the series

Suppose (1) holds along a sequence with a nonempty selection
$S$. Write $\mathcal S=\sum_{n\ge1}2^{-n}\varphi(n)$.
Then for uniform $t$ on any subinterval of $I$ of length
$\asymp X$, the turns
$$
                         2^t(2^F-1)\mathcal S
$$
tend to Haar measure. If $F=o(X)$, the turns $2^t\mathcal S$
themselves tend to Haar measure on the same intervals.

Indeed test each fixed nonzero harmonic as in §3, now just
in $t$, without a row or record multiplier. Use the increments
$h_p,2h_p$, adjoining $F$ for the second assertion. After
differencing, the uncut series phase equals the corresponding
differences of $-Y_\varnothing$ modulo one. The terms
$xF_P(x)-\mathbf1_{(x,\Pi)=1}$ are affine along $h_p$ at
each slot and the totient series differs from its shifted
tail by an integer. By (1) the resulting $Y_\varnothing$
can be replaced by $Y_\varnothing-Y_S$. Apply §4 in the
ordinary start variable just as in §6. This proves both
limits. They depend on (1) for a **nonempty** selection.

## 8. A two-start estimate without any failure hypothesis

Use the good starts of [the full-progression proof](paired-intact-gram.md)
with the last start omitted if needed. Fix the same step and gap
for two distinct selections. Denote their respective functions
from §5 by $H_S,H_T$ and put
$$
             W_S(t)=(2H_S(t)+H_S(t+1))/3.
$$
Then unconditionally at each such start
$$
                      W_S(t)+W_T(t)<1.16.
$$
Indeed use $x=B_S(y)$ and $x'=B_T(y)$ at the **same** start.
Their difference is already a signed band sum. The least-column
argument in §4 works directly in the row variable, including the
late record and using the good-start bound on the compulsory part
at $t+2rh_q+n$. If $j=J-1$, the same deterministic bound outside
$.01J$ bad slots in the first $2J$ still leaves $\gg j$ slots,
and the extra-part moment bound is unchanged. Thus every fixed
nonzero conditional Fourier coefficient of $x'-x$ tends to zero
in mean over the record. Apply (4) exactly as before. All bounds
are uniform over the selections. In particular if the intact
remote modulus is at least $.832$ on both starts, **every**
nonempty deletion gives $W_T(t)<.328$.
