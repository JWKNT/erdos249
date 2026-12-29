# The term from the full smooth part at every slot

In the pointwise harmonics of [Early band](paired-intact-early-band.md)
and [One input](paired-intact-one-input.md), one can add the
totient of the full smooth part at every slot where it gives
a proper divisor. This restores a complete input whenever
at most one prime above the cutoff divides it, counting
multiplicity. No primality test is used in the selection.

The same addition works in the fourth column of
[Three columns](paired-intact-three-columns.md), including
the sum of Fourier energies over all legal primes. The
pointwise and three-column results have different hypotheses,
specified below. The remaining terms at inputs with a composite
rough part could still cancel the resulting phase.

## 1. The enlarged list

Keep the notation and parameters of the cited results,
writing $X$ for the integer scale, $A=\ln X$,
$m=\lfloor\log_2 X\rfloor+1$, $P=m/10$,
$W=\lfloor c\sqrt A\rfloor$, $Y=e^W$ and $L$ for the
remote depth. The primes are denoted by $q$. Recall
$$
 \begin{aligned}
 F_z(n)&=\prod_{q\le z,\ q\mid n}(1-1/q),&
 \chi_z(n)&=\mathbf1_{\text{no prime }q\le z\text{ divides }n},\\
 V_z(n)&=\sum_{\substack{1<d<n,\ d\mid n\\
                 q\mid n/d\ \Rightarrow\ q>z}}\varphi(d)
             =nF_z(n)-\varphi(n)-\chi_z(n).
 \end{aligned}
$$
For $z\ge P$ write
$$
      D=D_z(n)=\prod_{q\le z}q^{v_q(n)},\qquad
      R=R_z(n)=n/D,
$$
and set
$$
       B_z^+(n)= V_P(n)-V_z(n)+\mathbf1_{1<D<n}\varphi(D).
$$
The added term has complementary divisor $R$, the largest
divisor supported on primes above $z$. When present, this
term is in $V_z$ and so is disjoint from the previous
selection. The remaining proper sum is exactly
$$
              V_P(n)-B_z^+(n)
            =\mathbf1_{R>1}\varphi(D)\big(R-1-\varphi(R)\big). \tag{1}
$$
Indeed $nF_z(n)=R\varphi(D)$ and $(D,R)=1$. For $R>1$
the endpoint correction $\chi_z(n)$ equals $\mathbf1_{D=1}$.
For $R=1$ the sum $V_z$ is empty.

**Theorem.** In each of the following settings any occurrence
of the indicated band $V_P-V_z$ may use $B_z^+$ instead,
independently at each position, with the decision fixed over
the rows. All the listed conclusions hold uniformly for
sufficiently small fixed $c>0$. The constants in exponential
savings may decrease.

* In [Early band (1)](paired-intact-early-band.md#1-statement)
  take $z=Y$ at depths $j\le W$ and $z=am$ subsequently,
  with $.1\le a<.1+.8\ln 2$. Retain the option of restoring
  the entire last $W$ slots as in §7 there. The pointwise
  bound $e^{-\Omega(W)}$ for the harmonic holds with the same
  frequency ranges, including the arbitrary real row twist.
* In [One input (1)](paired-intact-one-input.md#1-statement)
  use the same choices with $.1\le a\le .13$. Keep the
  designated input out of the band rule and use its full
  $V_P(n)$ with arbitrary real frequency as in that theorem.
  The last $W$ slots can simultaneously be restored in full.
  The pointwise exponential estimate remains valid.
* In [Three columns §1](paired-intact-three-columns.md#1-statement)
  leave the three full remote columns unchanged. In the fourth
  column allow the enlargement at every kept early slot
  ($z=Y$) and every intermediate slot ($z=a_jm$), using the
  same ranges of $a,a_j$ as there. A deleted early slot still
  contributes zero. Keep all final slots in full. The
  four-copy estimate (4) there and the averaged estimate
  (1) for the enlarged supremum hold. In
  [Three columns §5](paired-intact-three-columns.md#5-a-sum-of-fourier-energies-over-all-legal-primes)
  require the original separation of at least $.01W$ early
  keep-or-delete decisions between different sublists. This
  concerns the decisions to use a band or zero, regardless
  of the optional added terms. For sufficiently small
  $\kappa>0$ in $K=\lfloor e^{\kappa W}\rfloor$, the
  enlarged maxima obey
  $$
     \sum_{p\ \mathrm{legal}}\sum_{\sigma=0,1}
          \mathbb E_{t\in I} D(p,F,t,\sigma)
                   \le 1+e^{-\Omega(W)}
  $$
  apart from an exponentially small fraction of retained pairs.
  Here $D(p,F,t,\sigma)$ denotes the maximum of the sum of
  squared row Fourier coefficients defined there.

In all cases keep the original signs, odd pairing, slot
weights, uniform rows and true omissions. At a fixed start
the references can be taken in full as they give constants
in the row variable. In particular, on taking every available
addition, every retained band is complete at every input
where $R_z(n)=1$ or $R_z(n)$ is prime.

## 2. Reduction to additional valuation records

The proof modifies the progression argument of
[Early band §§2–5](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations).
We first make two replacements on the original progression,
before passing to products of two progressions in One input.

At an enlarged position temporarily use
$$
              nF_P(n)-\chi_P(n)-n F_z(n)+\varphi(D_z(n)).     \tag{2}
$$
This agrees with $B_z^+$ except at $R_z(n)=1$.
Only when computing $D_z(n)$ in the last summand, cap
the exponent at one for $e^{.8W}<q\le Y$.

Here are the error bounds. First split by the product of
the primes in $(P,am]$, with original weights. On each
resulting class the physical inputs run on progressions
of common step $H_0$, the original physical step times
that product. This is $H$ of One input §2 in the first
two settings. In the third it is $2pp'H$ or $2pH$ of
Three columns times the product. In every case
$$
 H_0=X^{a/\ln 2+o(1)},\qquad
  \text{length in terms}\ \ge X^{s+o(1)},\qquad
              s=\tfrac12\big(.8-(a-.1)/\ln 2\big)>0.
$$
The bound in the third setting uses the minimum interval
length $X^{.8-\nu}$ there with $\nu=(.8-(a-.1)/\ln 2)/20$,
also allowing the repeated-prime case $q'=-q$ in the
signed notation of §5 there.

For any one input let $g_0=(n,H_0)$, fixed on the class.
If $R_z(n)=1$, the integer $n/g_0$ is $Y$-smooth and
exceeds $X^{s/3}$ since $n\asymp X$ and
$1-a/\ln 2=2s+.2-.1/\ln 2$. Hence it has a divisor
in $[X^{s/4},X^{s/3}]$ supported on primes through $Y$.
Every such divisor is coprime to $H_0/g_0$ and occurs with
probability $\le 1/d+O(X^{-s+o(1)})$ for divisor $d$.
The reciprocal sum is at most
$$
       X^{-s/(4W)}\prod_{q\le Y}(1-q^{-1+1/W})^{-1}
               \ll X^{-s/(4W)}\ln Y=e^{-\Omega(W)}
$$
by Mertens and $q^{1/W}-1\ll\ln q/W$. The rounding cost
is negligible. The exponent cap can change a term only
if $q^2\mid n$ for some $e^{.8W}<q\le Y$, whose total
probability is at most
$$
            \sum_{e^{.8W}<q\le Y}
                         \big(q^{-2}+O(X^{-s+o(1)})\big)
                \ll e^{-\Omega(W)}
$$
since those primes are coprime to $H_0$. These errors
sum to $e^{-\Omega(W)}$ over all $O(A)$ inputs. This
allows us to prove the harmonic bound for the modified
expression (2) on **all** inputs. No smoothness assertion
is needed on the product progressions in One input.

In [One input §2](paired-intact-one-input.md#2-the-progression-and-a-two-list-estimate)
it suffices to establish its estimates (2) and (3) with
the modified expression. In (3) exclude proportional
offsets among all positions now recorded, with the
designated input still deleted. There are $O(A)$
nonzero offsets, so at most $O(A^2)$ exceptional partners
per fixed factor by (4) there. This changes only a polynomial
in $A$ in the bound following (7) there.

## 3. Recording the prime powers

Consider one of the progression averages to which Early
band is applied. In the second setting this includes
the single and paired averages just specified, and in
the third it includes both the diagonal and separated
averages detailed in §6 below. Write $u$ for the progression
parameter before splitting off any dyadic record. Each input
of interest is an integer linear form $B+C u$ with slope
divisible by $H_0$. In One input the forms have the shape
$d e+\ell$ on $e=e_0+(H_0/g)u$ or $e=e_0+H_0 u$, where
$(d,H_0)=g$. In its paired estimate the second slope
also has the required divisibility.

At an input requiring the $q$-part, first remove
$q^{\min(v_q(B),v_q(C))}$ from the form. The remaining
valuation is zero if the reduced slope is not a unit
modulo $q$. Otherwise the extra valuation is $v_q(u-b_q)$
for a fixed $q$-adic root $b_q$ depending on this input.
Call such a root active. Distinct forms can have the same
root modulo $q$.

Split $u$ into residue classes modulo the product over
$q\le100\sqrt m$ of the least powers $q^{k_q}\ge e^{2W}$.
The product is $\exp(o(A))$ by the prime number theorem.
Use the valuations at these primes with extra part capped
at $k_q$. In the mean before the split the chance that
any active root has extra valuation at least $k_q$ is
$e^{-\Omega(W)}$, by ordinary interval rounding. The
initial progression has at least $X^{.001}$ terms in
One input and at least $X^{s+o(1)}$ in the other cases.
This split also fixes the dyadic record, including the
residues needed in Early band §3. The remaining primes are
coprime to the extra step. Recompute the roots on each
piece.

Let $a_q$ count active roots with multiplicity for
$q>100\sqrt m$, including any tests requesting only
divisibility. For $q\le am$, activity for an extra
valuation implies $q\mid B$, since $q\mid C$. There
are therefore $O(m/q+1)$ such roots at $q$, since the
inputs are in a bounded number of consecutive slot ranges.
One may use $16((m+W)/q+2)$ in all the cases here. Mere
divisibility through $am$ is fixed already. For $q>am$ we
need only $O(W)$ forms, since at a middle slot the smooth
part in (2) uses only primes through $am$. In particular
$$
     a_q/q\le 1/2,\qquad
     \sum_{100\sqrt m<q\le Y} a_q\frac{\ln q}{q}
                  \ll W^2+\sqrt m\ln m.                        \tag{3}
$$
Use integer counting in the first range and Mertens
in the second. Ignore empty prime records.

For the remaining primes through $e^{.8W}$ let $l_q$
be the largest extra valuation over all active roots
at $q$. If $l_q=0$, report no hit. Otherwise report
$l_q$ and the residue of $u$ modulo $q^{l_q+1}$.
This fixes the entire valuation vector. The event for
any admissible positive report is exactly that single
congruence. It is harmless to request valuations also
at active roots where only divisibility is needed.
For $e^{.8W}<q\le Y$ retain only the divisibility
labels of Early band, using the cap of §2. Here take
$l_q$ to be one for a hit at an active root and
zero otherwise. Forced divisibilities from a slope and intercept both divisible
by $q$ are already known at this precision.

## 4. Distribution and the linear phase

We give the extension of Early band §2 for these
prime-power observations. The model takes independent
uniform $q$-adic residues, one per prime, for the
remaining progression parameter. Group primes according
to $W2^{-b-1}<\ln q\le W2^{-b}$, let
$$
            \mu_b=\sum_{q\ {\rm in\ group}\ b}a_q/q,
         \qquad D_b=2\lceil C_1(W+\mu_b)\rceil
$$
for a sufficiently large absolute $C_1$. Retain patterns
with $\sum l_q\le D_b$ in each group. To witness a
violation one can specify orders $j_q\ge0$ with sum
$D_b$ and $l_q\ge j_q$. Each positive order requires
one of at most $a_q$ congruences modulo $q^{j_q}$.
In the independent model the union bound in that group
is at most
$$
  2^{-D_b}\prod_{q\ {\rm in\ group}\ b}
        \left(1+a_q\sum_{j\ge1}(2/q)^j\right)
                 \le 2^{-D_b}e^{3\mu_b}.
$$
The same bound times two holds in the integer interval
law by ordinary rounding for each witness, using the
modulus bounds below. There are $O(\ln W)$ groups.

On each retained pattern impose the positive reports
exactly and use even Bonferroni at order $D_b$ on
each group's no-hits. The resulting majorant is
nonnegative. Its independent relative excess per
pattern is $e^{-\Omega(W)}$ since the factorial tail
$\mu_b^{D_b+1}/(D_b+1)!$ is at most
$e^{-2\mu_b-\Omega(W)}$ and the group avoidance
probability is at least $e^{-2\mu_b}$. Every term
has a modulus of logarithm at most
$$
     \sum_b 3D_b W2^{-b}
                \ll_{C_1} W^2+\sqrt m\ln m.
$$
Indeed the positive orders use at most twice their
sum in exponents, and the no-hit expansion adds at
most $D_b$ primes in that group. For a given modulus
$l$ the number of descriptions is at most $l^2$.
Each prime power carries at most its modulus many
residues and at most two choices for a prescribed or
expansion hit. For a prime power of exponent above
one the exact positive order is determined by the
exponent.

Take a fixed $\nu_0>0$ with $20\nu_0<\min(.001,s)$
and set $T=X^{\nu_0}$. By first choosing $c$ sufficiently
small, both the largest modulus and the total expansion
length are at most $T^{.1}$. The pieces after the
extra small-prime split have length at least $T^{19}$.
Thus ordinary rounding gives the same total variation
and majorant bounds as in Early band §2. In detail,
the total positive excess of the retained pattern
probabilities over the independent probabilities is
bounded by the independent majorant excess plus
$O(T^{.1}/T^{19})$. This and the discarded probability
bound the total variation distance. The summed excess
of the majorants over the true indicators is also
$e^{-\Omega(W)}$, by summing their means and subtracting
the true retained mass.

The change (2) from the earlier band is a function
of the extended record. At every intermediate slot
the part involving the linear factor of the input
is affine with coefficient fixed before any new
hits. Use the same replacements at the final and
omitted slots as in the original proofs. Thus we
are still averaging a record function times an
additive character whose frequency is fixed on the
piece before these observations.

Use [Early band §4](paired-intact-early-band.md#4-removing-the-linear-phase)
with $T$ as above. First replace all retained pattern
indicators by the majorants just proved and discard
the rest. The total error is exponentially small.
The estimate for Dirichlet denominator $d>T$ uses
only the progression lengths and moduli, so is
unchanged. When $d\le T$, a class modulo $d$ may fix
only some $q$-adic digits at a reporting prime dividing
$d$. To justify the transfer, on each block of length
between $T^3$ and $2T^3$ and each $d$-class, replace
the character by a constant as in that proof. Transfer
each majorant to the independent model conditioned on
the class by CRT. Use the block length divided by $d$
as the weight of each class. Each expansion term is
a single progression indicator with rounding error at
most one, so the total normalized rounding error is
$O(T^{-1.8})$.

Undo the majorants and restore discarded patterns in
the model after averaging over the full set of
$d$-classes with equal weight. Their total error
is bounded by the unconditional model errors just
proved, because the absolute value of every extra
phase is one. This gives the required replacement
without a coprimality hypothesis on $d$. The residues
at primes not dividing $d$ remain independent uniform
coordinates.

## 5. An inverse term and a linear term at each tested slot

Use [Early band §5](paired-intact-early-band.md#5-a-supply-of-random-inverse-residues)
on the usual tested early slots, in a column away from
the designated input in the one-input case. Exclude
from $(e^{.8W},Y]$ the primes dividing the slopes, the
Dirichlet denominator and the differences or cross
differences as in the corresponding progression proof.
Only polynomially many in $A$ are removed, even with
the enlarged offset sets, so the remaining available
reciprocal mass is $\ln(1/.8)+o(1)$. All observations
at an available prime are ordinary divisibility labels,
and the classes are disjoint between the distinct
addresses. The independent Poisson replacement of
Early band §5 still costs $e^{-\Omega(W)}$ in total
variation. It involves $O(W)$ slots per available
prime. As there, evaluate artificial patterns using
the distinct prime divisors at each slot.

The bound on the valuations uses exactly the original
factors of $nF_Y(n)$, excluding the available primes.
In the notation of Early band put
$$
        C_j=n\prod_{\substack{q\le Y,\ q\mid n\\
                          q\ \text{unavailable}}}(1-1/q),
$$
where $n$ is the tested input. Only its dyadic residue
is needed, as in Early band §3. The original checks of
excessive valuations are made **before** the extra
small-prime, dyadic and Dirichlet refinements. On a
base of consecutive inputs in the tested range, the
primes through $am$ contribute $o(W^2)$ in total by
Early band §5. There is at most one high power of
two to exclude, and the fixed auxiliary primes
contribute $O(\ln A)$. In One input the extra fixed
divisors of the progression slope cost at most
$10^{-5} W^2$ in the notation of its §2. For all
other primes the same exponential moment estimate
as in Early band §5 applies on the original progression.
This last step only needs the ordinary divisibility
law on the tested slots. Removing available factors
can only decrease their contribution to the upper
bound. Transfer the exceptional probability to the
full independent laws using §4, with the true weights
on the small-prime splits. In the model the Poisson
step keeps the unavailable factors fixed. Therefore
the same positive proportion of tested slots with
$v_2(C_j)<.04W$ is available off probability
$e^{-\Omega(W)}$.

Freeze all unavailable data. On a single available
hit $q$ at a good enlarged slot, write $D=qD'$,
where $D'$ is fixed because of the exponent cap.
Up to an additive constant and a sign, the dependence
of the angle in (2) on the prime name is
$$
               \frac{k}{2^j}\left(C_j\bar q+
                                     \varphi(D')q\right),
$$
with inversion modulo $2^j$. Indeed the additional
totient is $(q-1)\varphi(D')$. Where the term was not
added use zero in place of the linear coefficient.
In the three-column application $|k|=1$. After
cancelling common powers of two the phase is
$$
           \frac{u\bar q+v q}{2^b},\qquad
       .04W\le b\le .2W,\qquad 2\nmid (u,v).
$$
The lower bound uses only the inverse coefficient,
since $j\ge .1W$, $v_2(C_j)<.04W$ and
$1\le |k|\le e^{.01W}$.

For uniform odd $x\bmod 2^b$, except on at most four
classes modulo $2^{10}$ one has $r=v_2(v-u/x^2)<10$.
Indeed $vx^2=u\bmod 2^{10}$ is impossible with unequal
parities, and for both odd has at most four solutions.
The kernel of squaring consists of the classes
$\pm1\bmod 2^9$, by factoring $x^2-1$. On each
good class the map $f(x)=u/x+vx$ satisfies
$$
            v_2(f(x)-f(y))=r+v_2(x-y)
$$
for distinct odd integer representatives in the
class, by factoring the difference. Thus it maps
that class to the uniform distribution in one
residue class modulo $2^{10+r}$ inside the residues
modulo $2^b$. Indeed it factors through the
argument modulo $2^{b-r}$, where the images are
distinct and the cardinalities coincide. Any arc
of length $.02$ in turns has probability at most
$.02+4/512+o(1)$ under $f(x)/2^b$. For the
actual single-hit prime multiply by at most ten,
using the Brun–Titchmarsh estimate of Early band
§5. This gives a fixed contraction by projection
onto the direction of the mean. The single-hit
event has probability bounded below, and there
are independently contracting slots in number
$\gg W$. Thus the required harmonic is bounded
by $e^{-\Omega(W)}$.

This proves the pointwise assertion of Early band.
For One input it proves the single and paired
estimates (2) and (3) of that paper with the
modified formula (2) above. Its product estimate
and prime factor decompositions apply without
further changes. Undoing the two replacements of
§2 on the original progression finishes (1) of
One input for the enlarged lists.

## 6. The three-column applications

For clarity, these are the places the enlarged lists
are used in [Three columns](paired-intact-three-columns.md).

* In its §3 use the same four separated copies and
  the same progressions. At early depths the masks
  permit zero or a kept slot, and among kept slots
  use either form. Each intermediate cutoff $a_jm$
  is at most $am$, so all its possible primes
  divide the split modulus $H_0$. Only
  $O(m/q+1)$ forms need extra valuations at such
  a prime $q$ by §3 above. The final and omitted
  slots use the old approximations. On the first
  list there are at least $.05W$ kept slots in
  $[.1W,.2W]$. Hence the valuation check and §5
  give at least $.03W$ contractions off the same
  exceptional probability, proving (4) there.
  Its §4 only uses this uniform estimate after the
  choices of masks at the four starts are fixed.
* In the diagonal of its §5, two different masks
  have at least $.01W$ positions where exactly
  one keeps an early slot. At each one, in the
  difference, the new linear term either occurs
  with the same sign as the inverse term or is
  absent. Use those slots for contraction. All
  other early slots, including those where both
  masks keep a band with different choices of the
  extra term, are at distinct addresses from
  these. Record each address just once with all
  needed valuations. With the valuation allowance
  there, at least $.005W$ contractions remain.
  For the same sublist the different row
  frequencies remain orthogonal. Thus its (9)
  holds with some fixed exponential saving.
* In the off-diagonal of its §5 the four mask
  offsets use the enlarged list rule. The nine
  offsets for omitted inputs only require late
  hits, merging duplicate addresses. This keeps
  the $O(W)$ count at primes above $am$ and
  the $O(m/q+1)$ count at smaller reporting
  primes. For opposite signed primes of equal
  magnitude the step has one fewer auxiliary
  prime, with the same bounds. The separations,
  free lengths, and frequency linearity are
  unchanged. Applying §§2–5 here gives the
  same exponential saving at (10) there after
  fixing the four starts on the sufficiently
  long intersections.

The counting of short intersections and of gaps,
and the subsequent energy argument, are unchanged.
Choosing $\kappa$ sufficiently small for the new
savings gives (7) there, including the exceptional
bounds $O(X^{-c_2})$ in retained-pair probability
and $\exp(O(W))$ in distinct gap count. The
projection test of that section can therefore use
the new remainder (1) wherever a slot was enlarged.
No lower bound on the required projected energy
of this remainder follows here.
