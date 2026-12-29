# Conditional uniformity of the leading bits of an actual sublist

At every fixed start, gap and step the sublist in
[Early Band](paired-intact-early-band.md) has nearly uniform
leading fractional bits over the original rows. One can disclose
the **true** leading bits of both omissions, the leading bits of the
full readings on the real scale, and many of the sublist's own
following bits and future readings. The error in mean conditional
total variation is exponentially small in $W=\lfloor c\sqrt{\ln X}\rfloor$.

For the first harmonic we may disclose the entire residue modulo
$2^W$ of every early sublist input except for **one specified bit**
at each tested slot on one base. The harmonic still cancels
even with an arbitrary linear row phase. We can also keep the entire
last $W$ slots on each list in both results.

The proof uses a small positive probability of several prime hits
at one slot. Their normalized odd factors multiply. On a component
of this distribution the missing bits are exactly uniform, even
given the other bits. The number of opportunities for this event is
proportional to $W$. The result concerns a sublist. Its complement could still
cancel it against the true omission. Section 7 gives a quantitative
constraint on that possibility.

## 1. Statements at the original depths

Use [Early Band §1](paired-intact-early-band.md#1-statement),
including all signs, the odd pairing, the two original depths
$L,m$, and the uniform row $N\le r<2N$. Write
$$
 \begin{gathered}
 A=\ln X,\quad b=\ln 2,\quad W=\lfloor c\sqrt A\rfloor,
 \quad Y=e^W,\quad Y'=e^{3W},\quad P=m/10,\\
 .1\le a<.1+.8b,\quad
 \nu=(.8-(a-.1)/b)/20,\qquad T=X^\nu,\\
 M=2^{W+2}\prod_{P<q\le am}q,\quad
 n_{s,j}=t+2rh+s+j,\qquad s\in\{0,h,G,G+h\},
 \end{gathered}
$$
with $q$ prime. Fix $a$ and $0<\epsilon<1$.
Take $c>0$ sufficiently small depending on these constants.
The estimates are uniform in the legal trial. At an ordinary
shift $v$, replace $t$ by $t+v$ throughout, with the same row,
gap, step and lengths. As in Early Band the counting arguments
permit the scan enlarged by $O(W)$ at either end. All the
relevant finite inputs remain between $2X$ and $3X$.

Explicitly, with $\Delta_d f(x)=f(x+d)-f(x)$,
$$
 \begin{aligned}
 A_i(t+v)
   &=\sum_{j=1}^L 2^{-j}\Delta_h\Delta_G V_P(t+v+2rh+j)\\
   &\quad-\sum_{j=1}^m 2^{-j}\Delta_h\Delta_G V_P(t+v+ih+j),
                      \qquad i=0,1 .
 \end{aligned}
$$
The true omission $U_i(t+v)$ is this sum minus its continuation
to infinity in both lists. At each integer argument $n$ put
$$
    B_j(n)=
    \begin{cases}
       V_P(n)-V_Y(n),&1\le j\le W,\\
       V_P(n)-V_{am}(n),&j>W .
    \end{cases}
$$
These are actual proper-divisor terms. Choose $\sigma=0$ or $1$.
For $\sigma=0$ take these terms alone. For $\sigma=1$ **replace**
$B_j$ by $V_P$ in the final $W$ slots at each depth, as in
[Early Band §7](paired-intact-early-band.md#7-restoring-the-final-slots-in-full).
Write $S_i(v)$ for the resulting signed sublist of $A_i(t+v)$,
$R_i(v)=A_i(t+v)-S_i(v)$, and keep the original true omitted turns
$U_i(t+v)$ throughout. Let $C_v^\sigma$ be the contribution to
$S_i(v)$ from the remote inputs at slots $W<j\le L$, common to
the two references. It includes the restored terms when
$\sigma=1$. In particular $C_v^0=0$ if $a=.1$.

For a real $x$ let $[x]_d=\lfloor 2^d\{x\}\rfloor$.
Take an integer $1\le u\le(1-\epsilon)W$ and put
$$
       \mathcal J=\{j\in\mathbb Z:(1-\epsilon/2)W\le j\le W\}.
$$
All the following observations form the data $Z_u$.

* Give $r\bmod M$. For each $s$, record which primes through
  $Y$ divide $n_{s,j}$ for $1\le j\le 3W$, and which primes
  through $Y'$ divide it for $L-W<j\le L+\lfloor 2.5W\rfloor$.
  Erase just the incidence tests of primes $q>e^{.8W}$ at
  $s=0$, $j\in\mathcal J$. An erased positive hit gives
  no report.
* For $s=0$, $j\in\mathcal J$, give $B_j(n_{0,j})\bmod 2^W$
  except for the bits in positions $j-u,\ldots,j-1$, with
  positions numbered from zero. All other early residues
  are already determined by the first observation.
* Give the true floors
  $$
        \lfloor 2^W U_i(t+v)\rfloor,\qquad
        \lfloor 2^W A_i(t+v)/X\rfloor
          \qquad(i=0,1,\quad 0\le v\le W).
  $$
  These include the integer parts.

**Conditional harmonic.** For all real $\alpha$ and integers
$1\le |k|\le e^{.01W}$ with $v_2(k)<u$,
$$
  \boxed{\displaystyle
  \mathbb E_r\left|\mathbb E_r
      \big(e(kS_i(0)+\alpha r)\mid Z_u\big)\right|
                           \le e^{-\Omega(W)} .}                \tag{1}
$$
Here $e(x)=\exp(2\pi\mathrm i x)$. For $k=1$ one may take
$u=1$. The only bit omitted from each tested residue is then
the one contributing half a turn. The indicated prime tests
are still erased.

**Conditional digits.** Define
$$
    w_*=
      \begin{cases}
          \lfloor .02\log_2 T\rfloor,&\sigma=0,\\
          2W,&\sigma=1 .
      \end{cases}
$$
Let $\mathcal D_u$ consist of $Z_u$ and the following additional
observations.

* Give $[C_v^\sigma]_{w_*}$ for $0\le v\le W$.
* Give $[S_i(v)]_{w_*}$ for $i=0,1$ and $u\le v\le W$.
* At $v=0$ give the fractional digits in places $u+1$ through
  $w_*$ of both $S_i(0)$, numbering fractional places from one.

Write $\mathsf U_u$ for uniform measure on $\{0,\ldots,2^u-1\}$.
For each $i=0,1$,
$$
  \boxed{\displaystyle
  \left\|\mathcal L_r([S_i(0)]_u,\mathcal D_u)
      -\mathsf U_u\otimes\mathcal L_r(\mathcal D_u)\right\|_{\rm TV}
                  \le e^{-\Omega(W)} .}                         \tag{2}
$$
This is the mean over the data of conditional total variation
from uniformity. It gives almost the entire first $W$ bits by
taking $u=\lfloor(1-\epsilon)W\rfloor$. The two reference
readings have a common remote term, so we assert (2) for
each separately. When $a=.1$, $\sigma=0$, the given future
words specify the entire future fractional values, since the
sublist terminates at $W$. Constants in the savings can
depend on $a,\epsilon,c$.

## 2. The prime records and the exact floor observations

Throughout the proof use the full incidence record **before**
erasure when applying [Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations).
There are at most $26W$ tested addresses and $Y'=e^{3W}$.
Thus we can apply that lemma with width $3W$ and a
sufficiently small $c$, with interval exponent $\nu$.
It gives total variation error $e^{-\Omega(W)}$ against
independent uniform residues at the reporting primes coprime
to the progression step. The nonnegative majorants there
use at most $T^{.1}$ progression terms altogether, each
of step at most $T^{.1}$ in the free variable. Their total
excess and the discarded mass are $e^{-\Omega(W)}$.
All physical offsets of the recorded addresses are distinct
by the separation in Early Band §3.

We first predict the true floors in $Z_u$ from its incidence
reports, with error probability $e^{-\Omega(W)}$. This is
an estimate on the original row sample, before conditioning
on any class. Use
$$
 V_P(n)=nF_P(n)-\varphi(n)-\chi_P(n),\qquad
 F_z(n)=\prod_{q\mid n,\ q\le z}(1-1/q)
$$
as in Early Band. Replace $V_P(n_{s,j})$ by
$$
                (t+s+j)\big(F_P(n_{s,j})-F_z(n_{s,j})\big)
                                                                  \tag{3}
$$
on a recorded address, taking $z$ to be the retained cutoff
there, down to $e^{.8W}$ at erased addresses.
After division by $X$ the error is
$O(X^{-.04}+A/z+1/X)$, since $Nh/X\ll X^{-.05}$, and
the argument has $O(A)$ prime divisors. Keep references as
constants. For $A_i(t+v)/X$ keep only the first $2W$ slots
relative to the shift. For the omitted remote tail keep only
its first $\lfloor1.5W\rfloor$ slots. The errors are at most
$e^{-.8W+o(W)}$ and $e^{-W+o(W)}$, respectively, since
$X2^{-L}=e^{o(W)}$, $1.5b>1$, and $0\le V_P(n)\le n$.

Here is the boundary estimate that permits **exact** floors.
Work first in the independent model for $r$. At one of the
four remote bases use the first $\lfloor .05W\rfloor$ positions
of the selected sum, relative to its own beginning, and primes
$$
                   e^{.50W}<q\le e^{.53W}.
$$
Exclude factors of the step and of any nonzero address
difference. Their excluded reciprocal mass is
$e^{-.50W+o(W)}$ or smaller, by summing logarithms. Thus
some such prime hits a selected position except with
probability $e^{-\Omega(W)}$ by Mertens and independence.
These primes are below the erased band.

For an upper bound on the probability of a boundary event
with such a hit, change that prime's record to a miss. If
$v_q$ classes are tested, the probability ratio for inserting
a specified hit in place of a miss is $1/(q-v_q)\le 2/q$.
Sum over possible marked addresses and primes against the
normalized law of the record after the change. This is a
union bound. No inverse probability of the other reported
hits occurs.

For each fixed resulting record and address, insertion changes
the predicted value to $C+D/q$ with constants independent of
$q$ on the permissible insertions. The only changing factor
in (3) is $1-1/q$ at the chosen address. Mertens gives
$\prod_{p\le Y'}(1-1/p)\gg1/W$, and the slot weight relative
to the beginning is at least $2^{-.05W}$. Hence
$e^{-.04W}\le |D|\le e^{o(W)}$. In any interval $Q<q\le eQ$
of the range, there are $O(1+2^d|D|/Q)$ relevant boundaries
of the grid of step $2^{-d}$. The logarithmic length of the
preimage of a $\delta$-neighborhood of each is
$O(\delta Q/|D|)$ by differentiation. Even counting all
integers in those intervals, the insertion cost is
$$
             \ll (1+2^d|D|/Q)(\delta Q/|D|+1/Q).               \tag{4}
$$
With $d=W$, $\delta=e^{-.75W}$ this is $e^{-\Omega(W)}$,
using $b<.75$ and $b<2(.50)$. The sums over addresses,
logarithmic intervals, references and shifts cost powers
of $W$. Transfer the boundary estimate by the record law.
The deterministic errors are smaller than $\delta$, as
required. We may use these predicted floors throughout
the proof at exponential total error.

## 3. A component with independent fair bits

Split the rows into $M$-classes and write $r=r_0+Mz$ with
class length at least $T^{19}$ by the prime number theorem.
On each class the record before erasure determines
$B_j(n_{s,j})\bmod 2^W$ for $j\le W$ since
$$
   B_j(n)=n(F_P(n)-F_Y(n))-\chi_P(n)+\chi_Y(n).
$$
Each denominator in an Euler product has at most one
factor of two. Use the fixed $n\bmod 2^{W+2}$ and invert
the odd factors after clearing any two. The same rule
defines the residue on independent records.

We describe the argument on the independent models needed
below. On an $M$-class we may further split into intervals
and residue classes of $z$ modulo $d\le T$, using pieces
of at least $T$ terms with the original weights. Frozen
primes keep their actual answers. The available primes are
those in $(e^{.8W},Y]$ not dividing $2hMd$ or any nonzero
address difference. Take $d=1$ when there is no further
residue split. The excluded primes in this range have
polynomial cardinality in $A$ by the size of these integers.
Uniformly,
$$
           \lambda=\sum_{q\ \mathrm{available}}1/q
                      =\ln(1/.8)+o(1).
$$
Each such prime can hit at most one address. As in
[Early Band §5](paired-intact-early-band.md#5-a-supply-of-random-inverse-residues),
replace its hits by independent Poisson counts of mean
$1/q$ per address. The total variation cost is
$O(W^2\sum_{q>e^{.8W}}q^{-2})=e^{-\Omega(W)}$.
Use products with multiplicity on artificial repeated hits.
This agrees with the true computation whenever there are
no repetitions. At each address the total available count
has law $\mathrm{Poisson}(\lambda)$. Given the count, the
primes are independent with masses $1/(q\lambda)$.

At $j\in\mathcal J$ define
$$
            C_j'=n_{0,j}
             \prod_{q\mid n_{0,j},\ q\le Y,\ q\ \mathrm{unavailable}}
                         (1-1/q).
$$
Use the residue interpretation above. Call a slot good when
$a_0=v_2(C_j')<\epsilon W/4$. At least $\epsilon W/4$
slots are good except with **total** probability
$e^{-\Omega(W)}$.

To justify the quantifier, use the valuation estimate of
[Early Band §5](paired-intact-early-band.md#controlling-powers-of-two)
on all $W$ consecutive positions, in the original sample.
Apart from at most one input with unusually high two-part,
the total from the inputs' two-parts, the primes through $P$
and the step prime is $o(W^2)$. The remaining sum of
$v_2(q-1)$ over hits through $Y$ is at most any prescribed
fixed positive multiple of $W^2$ outside $e^{-\Omega(W)}$
probability. Indeed the independent exponential moment there
is $\exp(o(W^2))$, and the record comparison applies before
any splitting. Take that multiple smaller than $\epsilon^2/32$.
Deleting available factors can only decrease the valuation
bound. The conclusion therefore holds in aggregate for
the actual pieces, regardless of which factors on each
piece are frozen. The record comparison on each piece
transfers the estimate to the independent models. The
Poisson change leaves the unavailable factors fixed.

### Multiplication of odd units

Suppose $R>20$ and $\mu$ is a probability on the odd units
modulo $2^R$, with point mass at most $600/\varphi(2^R)$.
For an absolute $K$, the product law of $K$ independent
draws has a component of mass at least $.99$ uniform within
the fibers of reduction modulo $2^{20}$.

In fact for a character of order $>2^{18}$ its values are
equally spaced roots, each receiving at most $600$ times
uniform mass. Any arc of length $.0001$ in turns has mass
$<.1$. Projection on the direction of the mean gives
$|\widehat\mu(\chi)|\le1-\delta_0$ for an absolute
$\delta_0>0$. Every character of order at most $2^{18}$
factors through $2^{20}$, since $v_2(5^{2^l}-1)=l+2$
by induction and $5^{2^{18}}$ generates the reduction
kernel. Compare the density of the product law relative
to uniform measure to its average over this kernel.
By Fourier inversion and Parseval the pointwise difference
is at most
$$
      \sum_{\mathrm{ord}(\chi)>2^{18}}|\widehat\mu(\chi)|^K
                     \le 600(1-\delta_0)^{K-2}<.01
$$
for sufficiently large absolute $K$. The positive part of
the averaged density minus $.01$ is dominated by the product
density and gives the claimed component.

### Application at a good slot

For one of the available prime names the probability of
each odd residue modulo $2^W$ is at most $30/\varphi(2^W)$.
Indeed the [Brun–Titchmarsh calculation in Early Band §5](paired-intact-early-band.md#angular-contraction)
now uses $\ln(V/2^W)\ge(.8-\ln2)W-O(1)$ in each dyadic
interval $(V,2V]$, giving constant
$$
       \frac{2(.2/\ln 2)}{(.8-\ln 2)\ln(1/.8)}+o(1)<30 .
$$
The point-density bound projects to smaller powers of two.
In particular some $1\le f\le10$ has
$\Pr(v_2(q-1)=f)\ge1/20$, by excluding
$q\equiv1\pmod {2^{11}}$ and averaging. With probability
bounded below by an absolute positive constant, possibly very
small, there are exactly $K$ available hits at the slot and
all $K$ have that valuation.

Under this event the names are independent with the
corresponding conditional law. Put $R=W-a_0-Kf$.
Then $R>20$ for large $W$ and $R+f\le W$.
Each odd unit
$$
                    U=(q-1)/(2^f q)\pmod {2^R}
$$
has point mass at most $600/\varphi(2^R)$ because it fixes
$q\equiv(1-2^f U)^{-1}\pmod {2^{R+f}}$. The residue of
$B_j$ modulo $2^W$ is a translation of
$$
                -2^{a_0+Kf}(C_j'/2^{a_0})\prod_{l=1}^K U_l .
$$
Here $\chi_Y$ vanishes. By the multiplication argument,
on a component of fixed positive probability all bits from
position $a_0+Kf+20$ upwards are independent fair bits
independent of the lower bits. Translation and odd
multiplication preserve uniformity within the relevant
residue classes. The omitted block starts at
$j-u\ge\epsilon W/2>a_0+Kf+20$ for large $W$.

Given the unavailable factors, these components can be
sampled independently at all good slots. Except with
probability $e^{-\Omega(W)}$ at least one is selected.
Use the first such slot. Given the component choices,
all data at other slots and the disclosed bits at this
one, its omitted block is uniform on $2^u$ choices.
The available prime reports at this slot were erased.
No predicted floor in §2 uses them. Its contribution to
each $S_i(0)$ is, up to sign and translation, exactly the
uniform word divided by $2^u$ modulo one.

## 4. The conditional harmonic

On an $M$-class let $C_v=C_v^0$, the contribution after
slot $W$ without restoration. The divisibilities through
$am$ are fixed on the class, so $C_0$ is affine in $z$.
When restoring the final slots, add the weighted $V_{am}$
on the last $W$ remote positions. The replacement
$$
      V_{am}(n_{s,j})\longmapsto
             (t+s+j)(F_{am}(n_{s,j})-F_{Y'}(n_{s,j}))          \tag{5}
$$
there costs at most
$O(2^W X2^{-L}(Ae^{-3W}+X^{-.04}+1/X))\le e^{-2.2W}$
in turns by the bound for (3). This holds also at each
shift $0\le v\le W$. Reference terms are constants and
are always kept exactly.

Test (1) by inserting any $Z_u$-measurable multiplier of
modulus at most one, replacing the floor observations as in
§2. The exponent $kS_i(0)+\alpha r$ is a linear phase
$\gamma z$ plus a function of the record before erasure,
up to the exponentially small replacement error from (5).
The slope $\gamma$ is fixed on the class before the new
reports. Follow [Early Band §4](paired-intact-early-band.md#4-removing-the-linear-phase)
with
$$
      |\gamma-b_0/d|\le2/(dT^8),\qquad
                  1\le d\le T^8,\quad (b_0,d)=1 .
$$
For $d>T$ the record majorants in §2 have at most $T^{.1}$
progression terms. For each step $l\le T^{.1}$ we have
$\|l\gamma\|\ge1/(2d)$, so the entire normalized sum is
$O(T^{.1}T^8/T^{19})$ plus the exponential excess and
discard errors.

For $d\le T$ split into blocks of lengths between $T^3$
and $2T^3$ up to rounding and then classes modulo $d$.
The linear phase is constant up to $O(T^{-5})$ modulo one
on each piece. Use the independent record models of §3
there. Conditional on the data specified at the end of §3,
the average over the uniform block vanishes because
$2^u\nmid k$. The multiplier and the restoration
approximation are fixed under this averaging. Restoring
all exceptional probabilities and taking the supremum
over the multipliers proves (1).

## 5. Observing the later contributions at many shifts

For (2) we need more information on the affine term.
Let $\beta$ be the slope of $C_0$ on an $M$-class. There
are constants $c_v$ and affine functions $D_v$ there with
$$
   C_v\equiv c_v+2^v\beta z+D_v(z)\pmod1,\qquad
         D_0=0,\quad \sup_z|D_v(z)|\ll X^{-.04}.               \tag{6}
$$
Indeed on advancing by $v$ the departing late positions
$W+1,\ldots,W+v$ contribute terms with dyadic denominators
at most $2^W$, fixed modulo one by $M$. Incoming terms
after $L$ are affine on the class with total variation
$O(2^W Nh\,2^{-L})\ll X^{-.04}$. Include their values at
one row in $c_v$.

For each $0\le v\le W$ we will use the $w_*$-bit word
of $C_v^\sigma$ and also the words with either reference
contribution included. The three shifts of the grid are
fixed before the prime reports. We show how to determine
these words in the independent models with total error
$e^{-\Omega(W)}$, without using available hits at the
tested early slots.

### Separating the linear term from the record

Use the approximation of §4 now for $\beta$ in place of
$\gamma$. For $d\le T$ make the same split as there.
On each piece $\beta z$ has an affine lift varying by
$O(T^{-5})$, subtracting the integral increments of the
rational approximation. Thus each expression in (6)
including any reference shift has an affine lift varying
by $o(2^{-w_*})$. For $\sigma=0$ split further at the
changes of the indicated grid words, at most $O(W)$ cuts,
assigning boundary equalities according to the floor.
Each original piece has length $\gg T^2$, so discarding
subpieces shorter than $T$ costs $O(W/T)$. The remaining
pieces admit §3 with their original step. This gives the
grid words exactly. For $\sigma=1$ we can simply freeze
each lifted expression at a point on the piece with error
$O(2^W T^{-5}+X^{-.04})$ in turns. We handle its sum
with the restored contribution below.

For $d>T$ partition $x=\{\beta z\}$ into
$\lceil T^{.05}\rceil$ equal intervals. The joint law
of its interval and the incidence record before erasure
is within $e^{-\Omega(W)}$ in total variation of independent
uniform $x$ and the independent prime records on the class.
Indeed replace the record indicators by the majorants
described in §2. Their total excess does not increase when
subdividing by the intervals, since they form a partition.
For each of the at most $T^{.1}$ progression terms of
step $l\le T^{.1}$, and $1\le h'\le T^{.5}$, we have
$\|h'l\beta\|\ge1/(2d)$ by $h'l<d$ and the approximation
error. Erdős–Turán on a progression of length $N'$ gives
unnormalized interval count error
$$
                    O(N'T^{-.5}+T^8\ln T).
$$
Summing absolute errors over progressions and intervals,
dividing by class length $\ge T^{19}$, costs $O(T^{-.3})$.
Replacing progression frequencies by reciprocal moduli
has still smaller rounding cost. Removing the independent
majorants costs their original excess. This proves the
product comparison.

Take the interval midpoint for $x$ and omit $D_v$ in (6).
The error is $O(2^W T^{-.05}+X^{-.04})$ in turns.
For $\sigma=0$ mark all intervals where a desired word
can be affected. Under uniform $x$, $2^v x$ is uniform
modulo one, so their measure is
$$
          O\big(W2^{w_*}(2^W T^{-.05}+X^{-.04})\big)
                          =e^{-\Omega(W)} .
$$
The comparison just proved transfers the estimate.

### Exact grid words with the final slots restored

For $\sigma=1$ in both regimes, add (5) to the frozen
values from (6). The total deterministic error is
$o(e^{-1.6W})$. Work in the independent model on each
piece or with the interval of $x$ fixed in the product
model. Test the proximity of each proposed sum to the
$2^{-2W}$ grid, including each reference shift.
Use the argument of (4) with the last $\lfloor .05W\rfloor$
positions of the restored block at one base and primes
$$
                         e^{1.2W}<q\le e^{1.25W}.
$$
Exclude prime factors of the piece step and of nonzero
address differences. Their logarithmic mass is polynomial
in $A$, so the miss probability is again $e^{-\Omega(W)}$.
The coefficient in (4) now satisfies
$e^{-.04W}\le |D|\le e^{.04W}$, since the slot weight
times $X$ is between $X2^{-L}$ and
$2^{.05W}X2^{-L}$ and the remaining product is $\gg1/W$.
In particular the prime affects the $F_{Y'}$ term in (5)
and no other tested address. In (4) take $d=2W$ as digit
width and $\delta=e^{-1.6W}$. This gives exponential saving
since $2b<1.6$, $1.25+.04<1.6$, and $2b+.04<2(1.2)$.
The comparison transfers the boundary estimate before
the Poisson replacement. This proves the desired grid
prediction for both choices of $\sigma$.

## 6. Uniformity of the leading word

Consider the early contribution at a shift $u\le v\le W$.
An original tested position $j$ still present there has
denominator $2^{j-v}$. Every erased bit now has integral
weight because $j-v\le j-u$. The new early positions are
covered by the complete incidence reports there. Thus
the future early fractional values are determined from
the supplied data. They lie on the grid of step $2^{-W}$.
Adding them to the predicted late and reference words
of §5 gives the exact $w_*$-bit future words off the
stated errors, since $w_*\ge W$.

The same grid identity at time zero gives the current
$w_*$-bit words once the erased blocks are included.
Apply the independent-component argument in §3 to the
models of §5. The valuation estimate applies on the union
of the pieces with their actual weights, using the product
comparison for $d>T$. All predicted late words use only
the piece or interval and the reports away from the tested
early slots. The error probabilities bound changes of the
whole joint law, so no conditioning on a successful floor
prediction is needed.

With a selected uniform block as in §3, all the indicated
data except the current following digits are fixed under
its variation. Its contribution to each current word is a
translation by a multiple of $2^{w_*-u}$ modulo $2^{w_*}$.
This also fixes the following digits. The leading $u$
digits of each reading separately are therefore exactly
uniform on this component. The exceptional probabilities
and total variation comparisons cost $e^{-\Omega(W)}$
on the joint law and on its marginal. This proves (2)
without summing discrepancies over the $2^u$ words.

## 7. A constraint on the complementary proper divisors

Set $w=\lfloor(1-\epsilon/2)W\rfloor$ and
$w'=\lfloor(1-\epsilon/4)W\rfloor$.
Add to $\mathcal D_u$ the current fractional digits
$u+1$ through $w$ of both $R_i(0)$ and the first $w$
fractional digits of both $R_i(v)$ for $u\le v\le W$.
Write $\mathcal D'_u$ for the enlarged data. Then
$$
\begin{aligned}
 &\left\|\mathcal L_r([R_i(0)]_u,\mathcal D'_u)
      -\mathsf U_u\otimes\mathcal L_r(\mathcal D'_u)\right\|_{\rm TV}\\
 &\quad\le e^{-\Omega(W)}+2\Pr_r\left(
   \max_{\substack{i'=0,1\\ v\in\{0,u,u+1,\ldots,W\}}}
     \|A_{i'}(t+v)-U_{i'}(t+v)\|>2^{-w'}\right).               \tag{7}
\end{aligned}
$$
With just $\mathcal D_u$ on the left one can restrict
the maximum to $i'=i,v=0$.

Indeed at any tested time the probability that
$U_{i'}-S_{i'}$ lies within $4\cdot2^{-w'}$ of the grid
of step $2^{-w}$ is $e^{-\Omega(W)}$. Apply (2) at that
time with width $w'$ and parameter $\epsilon/4$, retaining
only the true omitted word as data. The conditional count
of bad leading words costs $O(2^{w-w'})$ under uniform
measure. This estimate is unconditional after averaging.
Use $c$ small enough for both parameters and allow the
scan enlargement through $2W$ shifts for this application.

Form proposed complementary words by differencing the
width-$W$ floor approximations of $U_{i'}$ and $S_{i'}$.
At time zero leave the first $u$ fractional bits of
$S_{i'}$ blank, filling them with zeros. The proposed
following bits of $R_{i'}$ are unaffected by these choices.
At future times no such bits are blank. Thus the proposed
additional data are functions of $\mathcal D_u$ alone.
Restoring the current first $u$ bits of $S_i$ yields the
proposed leading word of $R_i$ by a permutation depending
only on $\mathcal D_u$. Outside the event in (7) and the
grid exceptions, all these proposals agree with their
true values, by $R_i=U_i-S_i+(A_i-U_i)$. Apply (2) and
the triangle inequality on the joint law and its marginal.

In particular exact agreement would require the complement
to supply these uniform bits even given its own following
bits and the indicated future readings. The argument gives
no lower bound on the left side of (7) that would rule
out such agreement.
