# Prime observations at scattered slots and one complete input

A single logarithmic budget allows different prime ranges at
different inputs of the original odd pairing. We can inspect
their **full prime powers**, use the data to choose which
proper divisors to retain and even choose a new linear row
phase after the observations. The first harmonic is still
exponentially small. The estimate keeps both complete references,
all final $W$ slots, one arbitrary additional input in full
and both true omitted turns.

For example, on each of the four remote columns we can go up to
$m^{10}$ at any $\lfloor\eta m/\ln m\rfloor$ slots, or up to
$\exp(m^{.1})$ at any $\lfloor\eta m^{.9}\rfloor$ slots,
for sufficiently small fixed $\eta>0$. We can simultaneously
keep the usual early band and the smooth term at every eligible
input. The issue for the intact reading is still the contribution
of composite rough parts.

## 1. Observations and theorem

Use the legal trials, signs, depths and uniform row $N\le r<2N$
of [One input §§1–2](paired-intact-one-input.md), with
$$
 A=\ln X,\qquad m=\lfloor\log_2 X\rfloor+1,\qquad
 P=m/10,\qquad W=\lfloor c\sqrt A\rfloor,\qquad Y=e^W .
$$
Write $x_\lambda=t+2rh+s+j$ for a remote input, with
$\lambda=(s,j)$, $s\in\{0,h,G,G+h\}$, $1\le j\le L$,
and write $\sigma_s$ for its sign in $\Delta_h\Delta_G$.
Take any one designated input $n=x_{\lambda_*}$.
Use
$$
 V_z(x)=x F_z(x)-\chi_z(x)-\varphi(x),\qquad
 F_z(x)=\prod_{q\le z,\ q\mid x}(1-1/q),\qquad
 \chi_z(x)=\mathbf1_{\text{no prime through }z\text{ divides }x}.
$$
Throughout, $q$ is prime. $V_P$ is the original proper-divisor
sum and $U_0,U_1$ are the true omissions, unchanged.

Fix $.1\le a\le .13$. At each input with $j\le L-W$ inspect
all prime powers through $am$, and choose any further primes
$am<q\le Y$ to inspect. Choose these sets before drawing the
row. Let $h_q$ count the inputs requesting each further prime.
The only restriction on the additional requests is
$$
              \sum_{am<q\le Y} h_q\frac{\ln q}{q}
                                      \le\delta A .             \tag{1}
$$
The disclosed record $S$ includes **every** requested valuation
$v_q(x_\lambda)$ and the row modulo
$2^{W+2}\prod_{P<q\le am}q$. Also inspect all prime powers through $Y$
at $n$, whether or not it is in the last $W$ slots. Write
$S_n$ for these valuations alone. They cost $O(W)$ in
(1), which we allow separately. Make no further requests
in the last $W$ slots. Choose sufficiently small absolute $\delta,c>0$.

Write
$$
         T(r)=\sum_{\lambda\ne\lambda_*,\,L-W<j\le L}
                        \sigma_s2^{-j}V_P(x_\lambda).
$$
For every legal trial, every real function $\xi=\xi(S_n)$ and all
$1\le|k|\le e^{.01W}$ integral, $|\ell_i|\le e^{.2W}$ real,
we have
$$
 \boxed{\displaystyle
   \mathbb E_S\sup_{\alpha\in\mathbb R}
     \left|\mathbb E_r\left[
       e\left(kT(r)+\xi V_P(n)+\ell_0 U_0+\ell_1 U_1+\alpha r\right)
                             \mid S\right]\right|
                       \le e^{-\Omega(W)} .}                   \tag{2}
$$
Here $e(u)=\exp(2\pi\mathrm i u)$. The omission multipliers are fixed before the observations.
Only the valuations at $n$ may influence $\xi$. In
particular we can use the original coefficient at $n$, even
when $n$ is in the middle. The row average is over all original
rows with their original weights. It suffices to bound the
unconditional mean with an additional factor
$w(S)e(\alpha(S)r)$ for arbitrary $|w|\le1$ and $\alpha$.
Indeed there are only finitely many observed records. On
each take a maximizing slope and rotate its conditional mean
to the positive real axis.

### Actual proper divisors

At a queried input other than $n$ use any subset $\mathcal Q$
of the requested primes that includes the primes through $P$.
Write $D$ for the full part supported on $\mathcal Q$, $R=x_\lambda/D$,
and define $V_{\mathcal Q}$ like $V_z$ using $\mathcal Q$
in place of the initial segment of primes. We can add at
the original slot weight
$$
           V_P-V_{\mathcal Q}
              +\mathbf1_{1<D<x_\lambda}\varphi(D)              \tag{3}
$$
or just the difference without the last term. The choices may
depend on $S$. In fact one can split into groups indexed by
the $\mathcal Q$-part $b$ of the complementary divisor. For
$b\mid D$, $b>1$ with no prime factor through $P$, the sum
for the group is exactly
$$
         \varphi(D/b)R-\mathbf1_{b=D}.
$$
Indeed the actual divisors are $(D/b)e'$ with $e'\mid R$,
excluding divisor one. This group sum is affine in $r$ at
fixed record. One may choose the groups separately and
even single out their terms with $e'=1$. In the group
$b=1$ the possible extra term with $e'=1$ is the last
term of (3). Its upper endpoint test is known exactly,
since $R=1$ if and only if $D\ge X$ on the physical
range $X\le x_\lambda\le4X$, using $R>P$ when $R>1$.
This proves admissibility of (3) by taking all the groups
with $b>1$ and that extra term. Both full references are
constant rotations.
The examples above follow from
$\sum_{q\le z}(\ln q)/q\ll\ln z$. Requesting the early range
through $Y$ on $4W$ inputs costs $O(W^2)$, absorbed by taking
$c$ small after $\delta$.

The omitted value of the input in (3) is zero for $R=1$ and
$\varphi(D)(R-1-\varphi(R))$ otherwise. In particular the
reading is exact if $R$ is prime. Still missing is a bound
on the effect of putting back **all** these omitted values.

## 2. Reduction to progressions

Split by the extra product through $am$ and take $n$ as the
variable as in [One input §2](paired-intact-one-input.md#2-the-progression-and-a-two-list-estimate).
The physical modulus is $H=2h\prod_{P<q\le am}q$. Write
$g=(n,H)$, constant on this class. Absorb
$\xi(nF_P(n)-\chi_P(n))$ as an affine phase. The remaining
exceptional factor is $e(-\xi\varphi(n))$. In the notation of
that proof take $\Psi(n)$ to include the two arbitrary
record-dependent factors and the other terms of (2), excluding
this exceptional factor.

We prove the bounds (2) and (3) of One input for this $\Psi$,
permitting an additional arbitrary fixed affine phase in the
progression parameter. In them the lists use
$$
       n=d e_0\quad\text{or jointly}\quad n=d e_0,\quad n'=d'e_0
$$
with $e_0$ varying in a common progression of step $H/g$ or
$H$, of at least $X^{.001}$ terms. All physical inputs are
therefore forms $d e_0+b$ and possibly $d'e_0+b'$, where
$d,d'$ have gcd $g$ with $H$. We may exclude
$d'b=db'$ whenever $b$ is a **nonzero** offset from the
first copy and $b'$ is any offset of the second. Include
the first $W$ omitted slots in these offsets. There are
$O(m^2)$ excluded partners per factor in either direction.
In particular $b=b'=0$ does not exclude any pair.
Coincidences among nonessential prime tests are merged.

These estimates suffice by [One input §§3–6](paired-intact-one-input.md#3-elementary-divisor-estimates-and-exceptional-sets).
In the product estimate (7) there the number of excluded
partners contributes only a polynomial in $A$ and the
power saving in (6) absorbs it. The free-factor estimate
uses the one-list bound on subintervals with the same fixed
additional twist. Here is the detail for the varying frequency.
In One input §5 the selected factor has least prime above
$Y$, so $\xi$ in the totient term is a function of $d$
alone. Its product estimate allows arbitrary $\theta_d$.
In §6 there, first set the frequency of the totient term
to the value read from the cofactor $d_0$ of the prime
$q>X^{.246}$. This is exact on the prime sum. Keep this
value when expanding the von Mangoldt weight, even for
artificial factorizations of $q$. It remains fixed in
the free-factor sum and belongs to the $d$-side label
in the product estimate there. The affine part involving
$F_P$ always stays inside $\Psi$, evaluated on the actual
product. These changes do not affect any absolute
coefficient bounds.

For both estimates use the terminal approximation of
[Early band §§3,7](paired-intact-early-band.md#7-restoring-the-final-slots-in-full).
At inputs counted in $T$, replace $V_P$ by $V_P-V_Y$ and
freeze the real factor of the Euler product difference at
the row-zero value of that input. Do the same for the true
remote omissions through $W$ slots after $L$ and truncate
beyond them. The errors in turns including all multipliers
are $O(e^{-.25W})$. Indeed the respective errors before
multipliers are
$$
    O((XAe^{-W}+Nh)2^{W-L}),\qquad
    O((XAe^{-W}+Nh)2^{-L}+X2^{-L-W}).
$$
Both products in the two-list estimate range in the original
short interval, so the same freezing error works for both.

## 3. A weighted count of prime tests

Put $T_0=X^{10^{-5}}$. We describe the common progression
after preliminary splits. Its parameter will be $u$.
The prime tests include the requested powers and all the
terminal and omission reports just used, the latter needing
divisibility only. Let $a_q^*$ count the further requests
above $am$ in both copies, including those reports, before
any identifications. Then
$$
         \sum_{am<q\le Y}a_q^*\frac{\ln q}{q}
                          \ll\delta A+W^2 .                    \tag{4}
$$
The new labels cost $O(W^2)$ since there are $O(W)$ terminal
and omission labels and $\sum_{q\le Y}(\ln q)/q\ll W$.

First split the progression parameter modulo all primes
$q>am$ with $a_q^*>q/2$, at total log cost
$O(\delta A+W^2)$ by (4). Such primes are $O(m)$.
Also split by the small powers as in
[Smooth terms §3](paired-intact-smooth-terms.md#3-recording-the-prime-powers),
using for $q\le100\sqrt m$ the least power $\ge e^{2W}$.
This costs $o(A)$ and fixes the disclosed row residue.
For the latter assertion the row difference per original
progression step is divisible by $\prod_{P<q\le am}q$,
and $e^{2W}>2^{W+2}$. Use the capped small-prime valuations
there, with error $e^{-\Omega(W)}$ averaged over this
split. In detail, remove the powers common to the slope
and intercept before splitting. If the reduced slope is
a unit then exceeding the cap requires a single class
modulo the chosen power, and otherwise the remaining
valuation is zero. There are only polynomially many forms
and small primes. One may evaluate the bounded functions
at capped records, extending arbitrarily with the same
bounds where necessary.

Take $\delta,c$ small enough that every resulting piece
has at least $T_0^{19}$ terms. For $q>100\sqrt m$ write
$a_q$ for the number of active roots, counted with
multiplicity as in Smooth terms §3. For $q\le am$ or a
prime included in the first split, the physical slopes are
divisible by $q$. A root for an extra valuation then
requires the intercept to be divisible by $q$. There are
at most $8((m+W)/q+2)$ such inputs in the two copies by
consecutiveness on each column. At every other prime
$a_q\le a_q^*$. Hence
$$
    a_q/q\le1/2,\qquad
    \sum_{100\sqrt m<q\le Y} a_q\frac{\ln q}{q}
                      \ll\delta A+W^2+\sqrt m\ln m .             \tag{5}
$$

Use the positive reports of Smooth terms §3 at **all** these
primes, without a large-prime cap. With $l_q$ the maximum
extra valuation, report a miss when $l_q=0$, and otherwise
$l_q$ and the residue of $u$ modulo $q^{l_q+1}$. This also
works for divisibility-only tests. For any possible positive
report its event is a single congruence. In the model use
independent uniform $q$-adic integers for $u$ at each prime.
A zero value of a form in this model has probability zero.

Here are the resulting majorants, to specify their uniformity.
Group primes by $W2^{-b-1}<\ln q\le W2^{-b}$, set
$\mu_b=\sum_{q\text{ in group }b}a_q/q$ and take
$D_b=2\lceil C_1(W+\mu_b)\rceil$ for a large absolute $C_1$.
Keep full patterns $\mathcal P$ with $\sum l_q\le D_b$
per group. Impose their positive reports and on the remaining
primes use the even Bonferroni upper bound of order $D_b$
for no hits in that group. The product $M_{\mathcal P}$
of these bounds and the required positive indicators is
a nonnegative majorant. As in
[Smooth terms §4](paired-intact-smooth-terms.md#4-distribution-and-the-linear-phase),
all resulting progression moduli have logarithm at most
$$
       \sum_b 3D_b W2^{-b}
                    \ll_{C_1}\delta A+W^2+\sqrt m\ln m .
$$
This counts twice the positive orders and once the number
of no-hit tests used in a term. The number of descriptions
at modulus $l$ is at most $l^2$, since the exponent specifies
the order at each positive prime and there are at most
$l$ residues and $2^{\omega(l)}$ tags. Choose $\delta,c$
small enough that both the largest modulus and the summed
expansion length are at most $T_0^{.1}$.

For clarity, the independent probability lost per group
is at most $2^{-D_b}\exp(3\mu_b)$ by specifying orders
with sum $D_b$ below the realized ones. This bound doubles
on the progression by rounding on each such congruence.
In the model the expected relative excess of the no-hit
bound is at most $e^{2\mu_b}\mu_b^{D_b+1}/(D_b+1)!$
in each group. Thus the sum of all majorant excesses
is $e^{-\Omega(W)}$ in the model and also on the interval,
using termwise rounding and the discarded mass bounds.
All estimates hold separately after the preliminary splits.

## 4. Choosing a slope after the observations

On a piece from §3 every summand in the desired average has
the form
$$
                 f(\mathcal P)e(\beta(S)u),\qquad |f|\le1 ,
$$
up to the stated errors. The full pattern $\mathcal P$ includes
the terminal reports. For two copies, $S$ here means the two
disclosed records together. Take a reduced approximation separately
for each $S$, with
$$
    |\beta(S)-b/d_1|\le 2/(d_1T_0^8),\qquad 1\le d_1\le T_0^8 .
$$
Replace retained pattern indicators by their majorants and
discard the other patterns. The total error from §3 applies
even with these varying slopes.

If $d_1>T_0$, then $\|l\beta(S)\|\ge1/(2d_1)$ for every
expansion modulus $l\le T_0^{.1}$. Geometric summation
gives an unnormalized bound $O(T_0^8)$ per term.
All these contributions together are $O(T_0^{-10})$ after
normalization.

For $d_1\le T_0$ split into blocks of length between $T_0^3$
and $2T_0^3$, then into classes modulo $d_1$. The additive
phase can be frozen on each piece with error $O(T_0^{-5})$.
In each block replace the count for an expansion term on one
class by the block length divided by $d_1$, times the model
probability of that congruence conditional on the class.
Here we include uniform local coordinates at all primes of
$d_1$ even when not observed. CRT gives error at most one,
including when the congruence and that class have a common
factor. This costs $O(T_0^{-1.9})$ in total by the expansion
length bound.

Now undo the majorants and restore discarded patterns in
the model. In taking absolute error bounds use the following
identity **separately for each full pattern**. For either
its nonnegative majorant excess or a discarded indicator $D$,
$$
      \frac1{d_1}\sum_{a_1\bmod d_1}
              \mathbb E(D\mid u\equiv a_1\bmod d_1)
                                =\mathbb E D .                 \tag{6}
$$
Although $d_1$ can vary from pattern to pattern, the right
side always uses the original product law. Thus the errors
sum to $e^{-\Omega(W)}$. For restored patterns extend all
functions of the disclosed observations as bounded functions
on model records and use the approximant assigned to that
record. In particular (6) also permits discarding in the
model the event that the disclosed record shows extra
valuations at active roots at more than $D_b$ distinct
primes $q>100\sqrt m$ in a group. It is dominated by the full
discarded probability. For all remaining $S$, sum first
over **all** hidden patterns in the model at fixed $S$ and
$d_1$-class. Its conditional mass, averaged over these
classes and summed over $S$ on the major arcs, is at most
one by (6). This ordering avoids a loss proportional to
the number of possible records.

## 5. A reciprocal phase on the final inputs

Fix such an $S$ and class of positive conditional mass. Since
the disclosures at distinct primes are separate, their local
coordinates remain independent after conditioning. The only
unfrozen factor in $f$ we need is in the first list at
$$
                  .72W\le L-j\le .78W
$$
on a base different from the designated one. These inputs have
nonzero offsets relative to $n$. Use the primes
$$
                    e^{.35W}<q\le e^{.40W} .
$$
Remove primes dividing the progression slopes, $d_1$, any
within-list offset difference of distinct addresses or any
nonzero cross determinant $d'b-db'$. Also remove any prime
with a positive disclosed test. For primes not dividing
the slopes such hits necessarily have positive extra valuation. All these exclusions together
are polynomial in $A$ by the retained disclosed counts and
the sizes of the integers. Every selected terminal address
now has a distinct residue test from all other addresses
in either copy, by the exclusions of §2. The prime tests at
other addresses need not be distinct from one another.

At each remaining prime the disclosed checks are misses
on some $b_q=O(m)$ distinct classes. Thus each available
terminal or omission class has conditional probability
$1/(q-b_q)$. Merge coincident classes. Replace their hit
indicators by independent Poisson counts of means $1/q$
per class. The total variation cost is
$$
           O\left(m^2\sum_{q>e^{.35W}}q^{-2}\right)
                                             =e^{-\Omega(W)}.
$$
Indeed the change in individual means costs $O(m^2/q^2)$
in total per prime, as does replacing one categorical draw
by independent Poisson variables. No extra terminal valuations
are used at this stage. Freeze the other data, including all
pool reports outside the selected terminal addresses. These
addresses now have independent pool draws. Each has probability
bounded below of a single hit, since the mean is
$\lambda=\ln(.40/.35)+o(1)$ by Mertens. Its name $q$ on this
event has weights $1/(\lambda q)$.

Up to a constant and sign, the phase from the hit is
$C_j/q$, with
$$
        C_j=|k|\,2^{-j}(t+s+j)
                 \prod_{\text{other reported primes }p
                           \text{ at this address}}(1-1/p).
$$
Here the product uses all hits through $Y$ other than the
single pool hit. This follows from the frozen formula for
$V_P-V_Y$, since $\chi_Y$ vanishes on a hit. Mertens'
product bound gives a lower bound $\gg 1/W$ for the product.
Therefore
$$
          e^{.49W}< C_j < e^{.56W}
$$
by $.72\ln2>.49$, $.78\ln2+.01<.56$ and $X2^{-L}=e^{o(W)}$.

On a dyadic range $Q<q\le2Q$ meeting the pool, the inverse
image of a circular arc of fixed length $\tau>0$ under
$C_j/q$ is covered by $O(C_j/Q)$ intervals of length at
most $4\tau Q^2/C_j$. Here $C_j/Q\gg e^{.09W}$ and
$Q^2/C_j\gg e^{.14W}$. The ordinary interval prime upper
bound from [Brun–Titchmarsh](https://archimede.pages.math.cnrs.fr/tme-emt-wiki/_downloads/7c45357d156132d1bf94ff51ee6d5c75/tme-emt-wiki.pdf#page=67)
on the full covering intervals gives $O(\tau Q/W)$ primes.
Divide by $Q$ and sum over $O(W)$ dyadic ranges. The arc
therefore has conditional probability $O(\tau)$, with an
absolute constant for sufficiently large $X$ depending on
$\tau$. Choose $\tau$ small enough to make this less than
$1/2$. Projecting onto the direction of the mean gives a
fixed contraction conditional on one hit, hence also without
that condition. Multiplying over the $\gg W$ independent
addresses gives $e^{-\Omega(W)}$. All other factors,
including the affine phase frozen in §4, have modulus at
most one and are independent of these names at this stage.

This proves both progression estimates of §2 and hence
(2). The argument uses real variation at full terminal
inputs. It gives no bound of this size after inserting
the unrestricted earlier residuals with their true signs.

## 6. Full prime powers in the three-column estimate

The [progression theorem](paired-intact-progressions.md#1-the-progression-and-record-tests)
permits a different set of reports and sublists on every
progression. We can also give it the logarithmic budget (1)
above. In this application **three whole columns** remain
unchanged. We do not use a designated extra input.

Use $x$ in place of $X$, with the entire range
$.1\le a<.1+.8\ln2$ and the partitions, moduli, normalization
and $\epsilon$ of that theorem. On each progression $\mathcal P$
allow the following additional reports, specified before reading
the row.

* On all four remote columns at all $j\le L-W$ allow full
  prime powers through $am$ and further prime powers through
  $Y$ subject to (1), with $\delta$ there replaced by a
  sufficiently small constant $\delta_*$ depending on $\epsilon$.
  This is per progression, summed over all four columns.
* The original reports of the progression theorem remain
  available, including those in the terminal region with its
  original exclusion. The original early and designated middle
  reports through $Y$ on $O(W)$ inputs can be granted separately
  at cost $O(W^2)$.

In the fourth column at $j\le L-W$ we can now retain (3),
or any of the group choices of §1, on the basis of the
cell's disclosed data. For a choice using only some reports,
require the powers used to specify $D$ to have been requested
on that progression. Take full $V_P$ at the last $W$ positions.
This includes the option of restoring every input whose
rough part for the selected prime set is prime or one.

**Claim.** The bound (5) of Progressions, including its
exception count, holds for this enlarged family after
taking $c,\kappa$ sufficiently small. In particular at
more than $21\%$ of starts, for each pair outside the
power-saving exceptional fraction, one orientation works
for every legal prime. On these starts the modified gains
on the original rows exceed $.034$ for both references,
simultaneously for all the allowed choices on that orientation.

To prove the claim it suffices to verify the separated
four-test estimate used in
[Progressions §2](paired-intact-progressions.md#2-the-diagonal-and-the-intersection-of-four-progressions).
The extraction of the three full columns, the cell norm
bound and the exceptional-gap count do not involve the
structure of the reports. Fix the four starts, intervals
and residue classes as in that argument. On a long
progression there are at least $x^{\epsilon/2}$ terms,
all label sets are fixed, and each physical input is $y$
plus its offset, with common slope divisible by every
prime through $am$. The four modified column bases are
distinct from one another and from all five unmodified
bases. The nine offsets have separations greater than $3m$.

Use the union of the four record systems, merging identical
physical addresses. For the proof we may refine the record
at all $j\le L-W$ to the requested powers, including all
the primes through $am$, without changing the tests. Conditions
on late slots are exactly those of Progressions. In particular
none of the other copies discloses a test at a protected
fourth-column address. The full patterns used to evaluate
the frozen terminal and true omitted turns include also the
protected reports. With products of four adjusted tests
the total further cost (4) is $O(\delta_*\ln x+W^2)$.
For (5) there are at most $16((m+W)/q+2)$ candidate
extra roots per prime already dividing the common slope,
by consecutiveness. Use the preliminary splits, pattern
majorants and argument of §§3–4 with
$T_0=x^{\min(\epsilon/100,10^{-5})}$. The same length
conditions follow by taking $\delta_*,c$ small. Each
selected earlier sum is affine on the refined record,
so the total slope can indeed be chosen at that stage.
Each terminal replacement is as in §2, also for the
allowed real omission coefficients in Progressions.

For §5 use the protected slots of the first modified
column. Their multipliers are all $1$ or $-1$. In the
pool the disclosed *terminal* reports are divisibilities
only, so a miss still excludes one residue per distinct
test. Earlier power requests also only exclude residues
on a miss. Any disclosed hits at pool primes can be
removed from the pool as before. Its remaining primes
give the same independent contraction, unaffected by
the other three copies. This proves the required
$e^{-\Omega(W)}$ bound. In particular it applies after
the randomized expansion of a linear combination in
Progressions §2.

Finally use (5) there with $\Lambda=1$ and tolerance
$e^{-\kappa W}$. At a fraction at least
$1-1/(2\cdot.8^2)-o(1)$ of starts, at most one signed
prime has local squared energy greater than $.8^2$.
Choose the orientation avoiding it. Cauchy with the
cell weights gives modulus at most $.8$ for the
unconditional row mean on that orientation, proving
the gain assertion by the true omitted mean. The
unselected terms at composite rough parts can still
destroy this gain.
