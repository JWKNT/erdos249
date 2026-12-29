# Conditioning on every input of the intact comparison

For every legal step and gap, all but boundedly many rows
have modulus below **$.848604$** even after revealing
the small-prime part of **every actual argument** in the
eight original columns. The bounds of
[Fresh](paired-intact-fresh.md) hold under the same
conditioning. In particular, the two-window estimate
**$.84330$** survives, as does the common-window bound
**$.842887$** of [Fresh Blocks](paired-intact-fresh-blocks.md).

We may reveal all valuations at primes up to $c m$ for
every fixed $c<\ln 2$. A secondary threshold appears
within order $\sqrt m$ of the point where the primorial
fills the scan. On the other side of this threshold,
even two columns usually identify the start exactly.

## 1. Statements

Use [Fresh §1](paired-intact-fresh.md#1-trials-and-bounds)
for the paired lists, row $r$, legal step $h$, gap $G$,
uniform physical start $t$, and phase
$$
        A_i(t,r)=D_L(t+2rh)-D_m(t+ih),\qquad i=0,1.
$$
First use a single integer scale $X$ with
$m=1+\lfloor\log_2 X\rfloor$, $P=m/10$,
$B=\ln m$, $N=\lfloor X^{.8}\rfloor$ and the whole
starting scan. Put
$$
 \theta(z)=\sum_{q\le z}\ln q,\qquad
 P\le z\le m,\qquad W=\ln X-\theta(z),\qquad
                 W/\sqrt m\longrightarrow+\infty .             \tag{1}
$$
Here and below $q$ denotes a prime. At fixed $r,i$ give
the report $\mathcal R$ consisting of all $v_q(t+d+j)$
for
$$
     q\le z,\quad 1\le j\le m,\qquad
     d\in\{ih,2rh\}+\{0,h\}+\{0,G\}.
$$
This includes the remote positions beyond $L$ through $m$.
The report may also contain the observations in §2.

For a fixed integer $k\ne0$ and a fixed degree bound, put
$$
 C_i^*(r)=
   \sup_F\mathbb E_{\mathcal R}
      \left|\mathbb E_t[e(k A_i+F(t))\mid\mathcal R]\right|,
 \qquad e(x)=\exp(2\pi\mathrm i x).
$$
Here $F$ is any real polynomial separately on each class
modulo $h$, selected before observing the report. The
outer average is within a row. Taking $k=1$, $F=0$
keeps exactly the original first harmonic.

**Single scale.** For each $\epsilon>0$, uniformly in the
step and gap, at most boundedly many $N\le r<2N$ satisfy
$$
 \max_i C_i^*(r)> J_*+\epsilon,\qquad
 J_*=(1+\rho^2)/2<.848603209,\qquad
 \rho=\exp(-1/(8\ln 2)).                                        \tag{2}
$$

**Two windows.** All the row-modulus estimates in
[Fresh §1](paired-intact-fresh.md#1-trials-and-bounds)
hold with $C_i^*$ replacing the row score. For this
assertion use $X_0=2^{10p-1}$ in (1), $m=10p$,
$P=m/10$ and $B=\ln m$ throughout the report. Use
the actual $m_s,L_X$ in the phase. The every-gap and
common-side bounds are $.84330,.84318$ for a fixed
reference and $.84344,.84332$ for row choice, with
the weights and rank conventions there. The sharper
common-side table in
[Fresh Blocks §1](paired-intact-fresh-blocks.md#1-statements)
also applies in full to these moduli, in particular
$.842887,.843009$ at the endpoint weight $.634$.

For the valuation report alone and any of the stated
strict numerical bounds, (1) can be relaxed to
$W\ge C\sqrt m$ with a sufficiently large fixed $C$.
Indeed otherwise one could take $C\to\infty$ along a
sequence of violations, requiring the number of exceptions
or the rank to grow as well when applicable. Conversely,
if $\limsup W/\sqrt m<8/3$ the valuation report on just
one reference and one remote column gives score
$1-o(1)$ averaged over rows, as shown in §6.
The prime number theorem gives the leading cutoff
$c=\ln 2$ in the introduction. These results leave
the rationality prediction $\rho$ possible.

## 2. Additional observations

The following observations may be included together under
(1). The constants in (2) and in the rank estimates may
depend on the asymptotic bounds imposed on the reports.

* Give $t$ modulo
  $$
    D_s=\prod_{q\le z}q\,
       \prod_{q\le\sqrt m}
                 q^{\lfloor 6B/\ln q\rfloor-1}.
  $$
* At each of the eight bases, on the first $J$ slots,
  give all divisibilities by primes in
  $$
        \mathcal P=(m B^6,m\exp(2\sqrt B)],
        \qquad \ln(2J)=o(\sqrt B).
  $$
* Outside $\mathcal P$, at primes $q\le Y$ with
  $\ln(2Y)=o(W)$, allow adaptive queries of the form
  $v_q(a t+b)$ for arbitrary integers $a,b$, using
  $v_q(0)=\infty$. Specify a deterministic decision
  tree for the given trial. Its choices may use the
  preceding observations and all earlier answers.
  If $k_q$ counts the queries at $q$ with repetitions,
  require on every branch
  $$
                    \sum_q k_q\frac{\ln q}{q}=o(W).               \tag{3}
  $$

For example the report can include all divisibilities
by integers up to $Y$ on the first $J$ slots if
$J\ln Y=o(W)$. Test all primes there through $Y$,
which fits (3) by Mertens. Repeated factors above $z$
at these sites may be ignored, since they occur with
probability $O(J\sum_{q>z}q^{-2}+J/\sqrt X)=o(1)$
by counting in the scan. On such an exceptional event
the actual report and the simulated one can differ.
Any bounded test costs $o(1)$ in mean from this change.
The same argument in the windows uses $X_0$.

Another example is testing every slot at all primes in
a narrow interval $[M,(1+\eta)M]$ outside $\mathcal P$
and above $z$, with $W\gg m$, $\ln M=o(m)$ and
$\eta=o(1)$. The prime number theorem gives
$\sum(\ln q)/q=o(1)$ there. One may also test any
slots through different prime cutoffs outside $\mathcal P$
with combined logarithmic cost $o(W)$.

## 3. Comparison with independent prime residues

In proofs at the two windows write $X$ temporarily for
the central scale $X_0$. Take boundedly many translated
reports as above and a bounded number of additional late
sites with $O(\sqrt B)$ slots each. All arguments lie
between $X$ and $4X$. Include at the late slots all
prime divisibilities in $\mathcal P$. We compare these
jointly to the independent residue model below.

Condition first on a residue modulo
$$
           D'=D_s\prod_{\ell\in\mathcal L}\ell,
$$
including any bounded number of distinct step primes.
In particular, include those of all trials in use. By
the prime number theorem,
$\ln D'\le\theta(z)+O(\sqrt m)=\ln X-W+o(W)$.
Split the scan into consecutive blocks of length
$\lfloor X\exp(-W/3)\rfloor$, losing an $o(1)$ remainder.
On each block and class write $t=t_0+D'n$. In the model
$n$ has independent uniform residues at different primes,
with the compatible uniform lifts to higher powers.
Every prescribed congruence on $n$ has probability within
$\exp(-(2/3+o(1))W)$ of this model by interval counting.

First reduce the valuation observations to sparse tests
on $n$. At $q\le\sqrt m$ the prescribed powers determine
all valuations unless a slot is divisible by a power
exceeding $m^6$. This costs $o(1)$ in the full scan by
the union bound over $O(m\pi(\sqrt m))$ inputs and primes,
testing the first such power. For $\sqrt m<q\le z$,
$D'$ contains $q$ exactly once. At most $O(m/q+1)$
slots per column are multiples of $q$, already known.
At each such slot ask for its full valuation as a
query on an affine form in $n$.
The new tests have total cost in (3) at most
$$
    O\left(\sum_{\sqrt m<q\le z}
               (m/q^2+1/q)\ln q\right)=O(\sqrt m)=o(W)
$$
by partial summation. The probability exceptions here
are charged before conditioning. On unused or inconsistent
branches extend the queries with the same budget, stopping
if necessary.

Now combine these queries, the early and late tests in
$\mathcal P$ and all adaptive trees, running them in
sequence. All are valuation queries on integer affine
forms in $n$, keeping only the divisibility answers in
$\mathcal P$. Those tests add cost
$O((J+\sqrt B)\sqrt B)=o(W)$ in (3) by Mertens.
Thus all tests obey (3) with $Y$ enlarged to include
the upper endpoint of $\mathcal P$.

For clarity one may apply
[Adaptive Records §1](paired-intact-adaptive-records.md#1-the-experiment-and-the-threshold)
directly to this tree. Write $M$ for the number of
progression indices on the block, with
$\ln M=(2/3+o(1))W$. At auxiliary scale
$X'=\lceil M^{5/4}\rceil$ one has
$\lfloor (X')^{.8}\rfloor=M$ for large $M$.
Translate the index interval to $[M,2M)$ and use
initial modulus one. Translation keeps the forms
affine and the independent prime law uniform.
The budget $o(W)=o(\ln M)$ is below any fixed
positive fraction of $\ln M$, and $\ln(2Y)=o(\ln M)$.
Thus the full tree law differs from the independent
model by $o(1)$ in total variation on every block and
class, after the small-prime truncation above.

## 4. Late phases against the reports

Use the raw unit $w(t)=e(B_L(t)-B_\infty(t))$ at the
working scale, with the notation of
[Fresh §§2–3](paired-intact-fresh.md#2-a-common-phase-at-the-two-cutoffs).
Consider any fixed number of sites for these units,
pairwise separated by $10\ln m$ or more. Their late
slots are at offsets $L+l$ with $1\le l\le K=O(\sqrt B)$
as in Fresh. Assume also that none of these slots is
an early slot in a report. We claim that a product of
fixed continuous tests of the raw units with at least
one centered factor has mean $o(1)$ against **any
bounded function of the reports**. Center using
$$
       \nu=\rho^{1/4}\delta_1+(1-\rho^{1/4})\,d\theta
$$
where $d\theta$ is Haar probability on the circle.

It suffices to estimate fixed joint characters, with
the trivial character immediate. Use the reduction in
[Poisson §§2–4](paired-poisson.md#2-reduction-to-individual-large-primes)
as in Fresh. For fixed harmonics retain $O(\sqrt B)$
late slots and only primes in $\mathcal P$. Here primes
between $P$ and $mB^6$ have total hit probability
$O(K\ln B/B)=o(1)$ in the original scan by Mertens.
The large-prime and linearization errors are the same
as in Fresh, charged in mean before any conditioning.
Freeze the argument divided by $X$ on each physical
block of §3, at error $\exp(-W/3+O(B))=o(1)$ in the
turns. The small-prime products at the late slots are
fixed by the progression class. Thus §3 applies to
the remaining character and the reports.

In the model discard late hits at primes causing a
coincidence modulo $q$ between two late slots or between
a late and an early slot. Such primes divide a product
of $O(J+B)$ distinct nonzero differences whose absolute
product has logarithm $O((J+B)m)$. Indeed differences
within each pair of lists depend only on the relative
slot offset. Their prime divisors above $P$ have
reciprocal sum $O(\ln(J+B)/B)$ by Mertens through
$m(J+B)^3$ and counting factors above that point.
The discarded late hits therefore cost
$O(\ln(J+B)/\sqrt B)=o(1)$. Keep all dependencies
among the early tests. At the remaining primes in
$\mathcal P$, late and early classes are disjoint,
so replacing the two groups by independent groups
costs at most
$$
               O\left(JK\sum_{q>P}q^{-2}\right)=o(1)
$$
in total variation by the one-prime probabilities.
The other reports use only primes outside $\mathcal P$
and the early outcomes. They too are independent of
the retained late hits after this replacement.

Now Poisson §4 gives a factor $\rho^{1/4}+o(1)$
for each nonzero character exponent, uniformly on
the frozen classes and blocks. Its coefficient at
each slot is bounded below by a positive constant
times $1/B$ and above by a constant as in Fresh §3.
This proves the claim by Fourier approximation.

The same cancellation holds with an extra polynomial
phase of fixed degree separately on each class modulo
$D'$. Use van der Corput with shifts $jD'$ on the
whole scan as in Fresh §3. Each fixed shift is $o(X)$.
Each pair of late sites forbids at most one shift
difference for separation across copies, and each
late site and early base forbid at most one for
coinciding slots in a given orientation, since
$D'\gg J+B$. Thus only boundedly many differences
are lost. On the others the degree has dropped,
the reports in the two copies are allowed jointly
and at least one centered factor remains. At degree
zero the residue factor is fixed in §3. Taking the
number of shifts to infinity after the scale limit
proves the assertion by induction.

For comparison, the true omitted turn
$U_i=A_i-D_\infty(t+2rh)+D_\infty(t+ih)$ satisfies
$$
       \mathbb E[e(kU_i)\mid\mathcal R]
                            =\rho+o_{L^1}(1)
$$
on every original row. Indeed the long-reference
error is $O(1/B)$ by Disjoint §2. The four remote
raw units and all eight early lists have the required
separations, since distinct bases differ by more
than $3m$ by the step-prime exclusion. Thus the
untwisted joint character calculation above gives
the assertion by duality. With an extra polynomial
twist as in §1 the same proof gives the conditional
mean of the twist multiplied by $\rho$, up to
$o_{L^1}(1)$, by decomposing around the separate
raw means. In particular the omission analogue of
$C_i^*(r)$ is $\rho+o(1)$.

## 5. Applying the projection

Choose near-maximizing twists and multiply each integrand
by a unit depending on the report to realize the conditional
modulus. The projection in
[Fresh §3](paired-intact-fresh.md#3-projection-onto-common-conditional-means)
applies with these extra multipliers. We check the details
where the added observations enter.

For the two windows use the trial distributions there.
For the single scale fix the step and gap and use
**any** distribution of rows with maximum mass $o(1)$,
choosing the reference separately by row. Recenter
at the reference $t+ih$, writing $b=(2r-i)h$.
At a single scale use just two sites $s,s+b$, with
common fields
$$
        F_0(s)=e(D_\infty(s)),\qquad
        W_0(s)=e(D_L(s)-D_\infty(s)).
$$
The second field is the signed product of the four raw
units with appendages $0,h,G,G+h$. The observed unit is
$(F_0W_0)(s+b)\overline{F_0(s)}$ to vanishing mean error
by [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Use these fields and the four underlying raw coordinates
as the case $a=1$ of Fresh (4). In both settings, after
translating the original scan through any fixed number
of successive advances use the corresponding powers of
the fields by Fresh §2. Translate the report multiplier
and polynomial exactly, including the advance in their
arguments.

The energy increment for the finite partition in Fresh
uses only boundedness of the multiplier. For the raw
law inside the cells we need §4 at the singleton labels
in the moment argument there. Each such term contains
the centered raw character at the label, other fixed
raw tests, and products of the translated multipliers.
The step moduli divide $D'$. The extra reports are at
the distinguished site of a label and its neighbors
in the sampled trials, with the same fixed appendages
as for the raw coordinates and bounded advances.
The number of labels, reports and translates is fixed
until after taking the scale limit.

Here is the separation check. With $a=2,4$ the
distinct raw labels have the separation proved in
Fresh §3. With $a=1$ each label sum in that proof
uses the single neighbor displacement $b$ or $-b$
per nonzero position. Distinct labels differ at a
position with nonzero coefficient of $b$.
After freezing all other samples the probability of
a specified value is $o(1)$ even with the reference
choice. All these sums are multiples of $h$, so
in any interval of length $O(J+B)$ the same $o(1)$
bound applies. Within one label the four appendages
are separated by more than $3m$ by legality for
large $m$.

For an early and a late slot in any of the three cases,
their underlying base difference is a sum of sampled
displacements and fixed appendages, plus a bounded
advance. If some displacement has a nonzero formal
coefficient, freeze all other samples. For $a=2,4$
the argument of Fresh §3 gives probability $o(1)$
of each particular value, by row, step-prime or
gap diffuseness as appropriate. The varying quantities
are multiples of the common prime product through
$\lfloor\sqrt{\ln\ln((1-\xi)X_0)}\rfloor$ of Fresh,
of size $\exp((1+o(1))\sqrt B)$. Thus the same
estimate holds for any target interval of length
$O(J+B)$, as already checked for $a=1$. When all
coefficients vanish, only the difference of fixed
appendages and a bounded advance remain. Since that
difference before the advance is zero or has size
above $3m$, coincidence of an early and a late slot
is impossible. The required separations therefore
hold with probability $1-o(1)$.

Thus §4 supplies the centered cancellation in every
singleton term, with the period enlarged to $D'$.
The other moment terms and the sign count in Fresh
are unchanged, including for $a=1$ with one neighbor.
The conditional laws on the partition may consequently
be adjusted to have the prescribed product raw marginal,
at vanishing cost. After applying the projection and
taking absolute values the report multipliers disappear.
For the two windows the rest of Fresh applies unchanged,
as does [Fresh Blocks §2](paired-intact-fresh-blocks.md)
with the same projected fields in the common-side case.

For $a=1$ each adjusted law gives a pair of units
$(F_0^k,(F_0 W_0)^k)$ whose ratio has law
$\rho\delta_1+(1-\rho)d\theta$. At each advance
the bound is the product of the moduli of the means
of the two corresponding powers at $s$ and $s+b$.
Bound it by half the sum of their squares. The two
locations are uniform on the cyclic scan, so the
average over $T$ successive advances is at most
$J_*+O(1/T)$ by
[Sharp Grid §1](paired-grid-sharp.md#1-weighted-theorem)
with exponent two. Send the partition error to zero
and then $T$ to infinity. A growing set of rows violating
(2) would contradict this bound using its uniform law.

## 6. Recovery from two columns

Here use only the valuation report, taking the first
$m$ inputs at $t+ih$ and $t+2rh$. The known positions
of multiples give $t$ modulo each prime $q\le z$ and
modulo $q^2$ for every $q\le\sqrt m$. This supplies
a modulus of logarithm $\theta(z)+(1+o(1))\sqrt m$.
A single column would already give exact recovery on
every row if $\limsup W/\sqrt m<1$.

Fix $A>1$. For $\sqrt m<q\le A\sqrt m$ let $I_q$
indicate a multiple of $q^2$ in either column, giving
the additional factor $q$ in the modulus. Throughout
this interval $q\mid h$ but $q^2\nmid h$. In the
uniform residue model for $t\bmod q^2$ and $r\bmod q$,
the two starting arguments are equal modulo $q$ and,
conditional on this residue, have independent uniform
lifts modulo $q^2$. Indeed $2h/q$ is a unit modulo $q$.
The conditional probability of a multiple in one
column is $m/q^2+O(1/q)$, by counting the possible
slots. Thus
$$
            \mathbb E I_q
             =2m/q^2-m^2/q^4+O(1/q).
$$
These variables are pairwise independent in the product
residue model. Both first and second moments of
$\sum I_q\ln q$ have errors $o(1)$ on replacing the
model by uniform $t,r$ on the actual intervals, by
complete periods of polynomial size. The variance
is $O_A(\sqrt m\ln m)$. By partial summation and the
prime number theorem,
$$
 \frac1{\sqrt m}\sum_{\sqrt m<q\le A\sqrt m} I_q\ln q
         \ \longrightarrow\
           \int_1^A(2x^{-2}-x^{-4})\,dx
            \quad\text{in probability}.
$$
The integral tends to $5/3$ as $A\to\infty$.
If $\limsup W/\sqrt m<8/3$, choose fixed $A$
sufficiently large. With probability $1-o(1)$ the
known modulus exceeds the scan length, and the start
is determined exactly. This proves the reverse claim,
for both references simultaneously.

The argument still works on the actual column lengths
$m_s,L_X$ of either window. Truncating both lengths to
$L_X=m-O(B)$ loses at most $O(B^2)$ in the guaranteed
first and second power logarithms, by counting skipped
integers, and changes the displayed integral by $o(1)$.
An $O(1)$ change of $\ln X$ is immaterial here.

## 7. Signed estimates with a phase from the report

Write $Y_i=D_\infty(t+2rh)-D_\infty(t+ih)$.
At each trial let $\eta_i(t,r)$ be a unit given by
the report in §§1–2, up to $o(1)$ in mean distance,
with
$$
    \mathbb E_t|\eta_i(t+1,r)-\eta_i(t,r)^2|=o(1) .             \tag{4}
$$
Require these errors uniformly. The signed estimates
of Fresh (3) and Fresh Blocks (1) remain valid upon
multiplying **both** $e(A_i)$ and $e(Y_i)$ by $\eta_i$
before taking real parts, keeping the quiet tests
unchanged. Indeed translate through the fixed advances
on the original scan first. At advance $j$ the multiplier
may be taken to be the $2^j$th power of the approximating
unit at the initial report. Extend this same rule when
changing to the central interval. Use §5 with all these
multipliers. In Fresh §4 and Fresh Blocks §6 replace
the product of the atom draws by its product with
that initial unit. The same powers occur in the
projected observed product and on the all-atom part
of the complete product. The angular estimates and
quiet-cutoff errors there apply without change.

There is a single-scale assertion at every step and
gap. Use the full uniform rows, independently choosing
$i$ with $\Pr(i=1)=\xi_1$, $0\le\xi_1\le.68$. Let
$b_*(s)=\mathbf1_{\{\|D_m(s)-D_L(s)\|\le B^{-1/2}\}}$
and $s=t+ih$, $b=(2r-i)h$. Then
$$
 \boxed{\displaystyle
 \mathbb E_{i,t,r}\left[
   \Re(\eta_i e(A_i))+
    b_*(s)b_*(s+b)(1-\Re(\eta_i e(Y_i)))\right]<.847372 .}     \tag{5}
$$
In particular this extends
[Scan Cap (1)](paired-intact-scan-cap.md#1-statement).

To prove (5), use §5 with $a=1$ and both the observed
and complete products. First enlarge each quiet event
to $|\arg W_0|\le\delta$ at a fixed positive $\delta$,
using $D_m-D_\infty=O(1/B)$. The charge is nonnegative.
At each advance test the corresponding power, as in
Fresh. In the adjusted law each ratio has mass $\rho$
at one and Haar remainder, so the extra charge beyond
the all-atom event is $O(\delta)$. On this event the
observed product and the complete product coincide,
giving the total contribution $\rho^2$ after charging.

Write $z(s)=\eta_i(s-ih,r)$ using its report approximation
and suppressing $i,r$. At each cyclic position take
the projected pair $(F_0W_0,F_0)$, its common atom
unit $m_s$ drawn from the conditional law there, and
its pair $(A_s,B_s)$ off the atom. Here the unit
$m_s$ denotes a draw, unrelated to the window lengths.
Draw independently given the laws. At time $j$ take
the $2^j$th powers of all units including $z$, using
the same letters for them. The two mixed terms sum to
$\rho(1-\rho)$ times the mean real part of
$$
 z(s-b)A_s\overline{m_{s-b}}
       +\overline{z(s)}B_s\overline{m_{s+b}},
$$
by translating one term. These two summands have Haar
ratio, conditional on the locations and atom draws.

Average uniformly over $0\le j<T$. Pass to a joint
limit of the laws at $s,s\pm b$ and the rotations
as $T\to\infty$, taking the projection errors and
$\delta$ to zero, with the scale sufficiently large
for each fixed $T,\delta$. Equivalently keep the
conditional atom and off-atom laws separately in this
compactness argument. The limit is stationary under
simultaneous squaring by the time average. Hence the
mixed contribution is at most $1.0036\rho(1-\rho)$
by [Scan Cap §2](paired-intact-scan-cap.md).

Let $x,y$ be the moduli of the means of $A_s,B_s$
in the off-atom law at the sampled time. The remaining
term is at most $(1-\rho)^2\mathbb E x(s+b)y(s)$.
At each time the fields $x,y$ on the finite cyclic
scan are common to all $r,i$, so the directed translate
inequality of Scan Cap §4 applies to them before
passing to the limit. Its §3 uses only stationarity
and the off-atom Haar ratio. Consequently its §§3–5 give
$$
  1-2\mathbb E x(s+b)y(s)
  =\mathbb E[1-x(s)^2-y(s)^2+(x(s+b)-y(s))^2]
      \ge .24542-.11855 .
$$
Combining the three contributions gives (5) by the
same numerical check.

## 8. Deletions allowing an unrestricted smooth part

Let $D\ge1$ satisfy $\ln\ln(3D)=o(\sqrt B)$.
Allow deletion of **any subset** of the original
summands whose proper divisor $d$ satisfies
$$
           d=u v,\qquad u\le D,\qquad
                        q\mid v\ \Longrightarrow\ q\le z .     \tag{6}
$$
There is no size restriction on $v$. For the signed
results in §7 the mask is fixed across starts and
slots, with separate choices allowed by column, row
and trial. Subtract the same signed deletion turn
from $A_i$ and $Y_i$, using the original two finite
cutoffs in both deletion turns. For the modulus
bounds of §1 the subset can also vary with slot.
For instance at $z=P$, $D=1$ this permits deleting
the term of the full $P$-smooth part of each input
whenever it contributes.

In (6) one may further allow $v$ to use a fixed
set of primes $\mathcal S$ above $z$, outside
$\mathcal P$, up to $Y$ with $\ln Y=o(W)$ and
$$
                m\sum_{q\in\mathcal S}\frac{\ln q}{q}=o(W).
$$
Indeed their divisibilities at all slots are allowed
by (3). The full valuations can be included at the same cost.

Write $V_0(n)=V_1(n)V_2(n)$ for the part of $n$
supported on primes up to $z$ and on $\mathcal S$,
respectively. For uniform $n\le4X$,
$$
  \mathbb E(\ln V_1(n))^2\ll B^2,\qquad
  \mathbb E\ln V_2(n)\ll\sum_{q\in\mathcal S}\frac{\ln q}{q}
                          =o(1).
$$
Expand by prime powers, using the upper bound $1/d$
on the probability of any divisor $d$. Distinct primes
in the first estimate give the square of $O(B)$
by Mertens. Equal primes cost $O((\ln q)^2/q)$ each
by geometric summation.

Take $J=\lceil 20\ln(3D)+B^4\rceil$. Each individual
slot has distribution dominated by a constant times
the uniform law above. Thus with probability $1-o(1)$
all slots $j>J$ through $m+1$ have $V_0(n)\le 2^{j/2}$.
Indeed for $V_1(n)>2^{j/4}$ the total probability
costs $O(B^2/J)$ by summing the second moment bound.
For $V_2(n)>2^{j/4}$ the sum of the probabilities
costs $O(\mathbb E\ln V_2)=o(1)$ by summing under the
common dominating law. On the first $J$ slots
$D V_0(n)<X$ outside another such set by the first
moment bounds.

The report gives every divisibility through $D$ at
the first $J$ slots by §2 since $J\ln(2D)=o(W)$.
It also gives $V_0(n)$ up to the exceptions above.
Take $u$ in (6) to contain only primes outside the
allowed support of $v$. Thus the selected divisors
are known, including properness and the original
condition $(n/d,\Pi)=1$. At any slot the total
of all eligible summands is at most
$$
   \sum_{u\le D}\ \sum_{v\mid V_0(n)}\varphi(uv)
       \le \sum_{u\le D} u V_0(n)\ll D^2 V_0(n)
$$
by $\varphi(uv)\le u\varphi(v)$. The tail after $J$
therefore costs $O(D^2 2^{-J/2})=o(1)$ in turns
on the good event. The deletion unit is available
from the report in mean distance. When fixed across
slots, its advance obeys (4) by the same estimate at
the entering position and integrality at the departing
one. This proves the claims. The estimates also work
on both windows using $X_0$ for the dominating law.
