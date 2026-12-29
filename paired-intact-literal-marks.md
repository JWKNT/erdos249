# Individual proper-divisor terms in four remote columns

At a typical trial choose one physical input in each of the four
remote columns. Keep those same inputs through a block of
$\lfloor .01m\rfloor$ consecutive starts. The statistic uses the
original odd pairing at frequency one. A **mask** deletes chosen
terms $\varphi(d)$ from those four inputs, preserving the original
signs and coefficients of all remaining terms.

* With a fixed mask over the block, all but at most one mask give
  signed gain above $.3331$ at both references on each typical
  trajectory in §§1–9. The empty mask is included.
* The masks can also vary with the start, the cofactors and a
  record of the true omissions. Either both weighted intact gains
  exceed $.242$ or all these nonempty adaptive deletions have
  tapered gains above $.242$ at both references.
* Sections 1–6 give $m^{\ln 2+o(1)}$ individually removable terms
  per column. Sections 8–9 raise the exponent to any fixed
  $\gamma<1$ above $\ln2$.
* Sections 10–12 give a version above exponent one.
  Different subsets can now give identical subtotals. We prove
  the fixed-mask estimate between distinct subtotal vectors,
  and find at least $\kappa m$ independent binary choices in
  each column, for some constant $\kappa>0$.
* Section 13 allows all nonempty adaptive binary masks on
  $m^{\gamma+o(1)}$ terms per column for any
  $\ln2<\gamma<\mathrm e\ln2$. This upper endpoint is optimal
  as a fixed exponent for one input.
* Sections 14–15 attain the endpoint up to powers of
  $\ln m$. The two versions use different cofactor sizes.
  With the smaller cofactors every nonempty binary deletion
  is allowed adaptively. With the larger ones we get at
  least $\kappa m$ independent fixed choices in each column.

The intact trial can still be exceptional. Section 7 explains the
obstruction to using the same cofactor information for much more
than $\sqrt m$ complete inputs.

## 1. Setup and results

Use the notation and starting scan of [Burst §1](paired-intact-burst.md#1-results),
$Q=2h$, $N=\lfloor X^{.8}\rfloor$, $x=t+Qr$, $B=\ln m$,
and $A_{i,k},Y_{i,k},U_{i,k}$ at $t+k$ with both original
references $i=0,1$, at any legal gap and step.
Here $e(y)=\exp(2\pi\mathrm i y)$ and $c(y)=\Re e(y)$.
Use its definitions with the longer block length
$K=\lfloor .01m\rfloor$. In the four remote columns
$uh+vG$ in any fixed order, respectively choose slot numbers
$j_i$ from the windows of $W=\lceil\ln B\rceil$ consecutive
integers beginning at
$$
           \lceil .42m\rceil,\quad \lceil .51m\rceil,\quad
           \lceil .60m\rceil,\quad \lceil .69m\rceil .
$$
Write $\langle\cdot\rangle$ for the mean over $0\le k<K$.
Here and below the column index is denoted $i$ only when
no confusion with the reference is possible. The physical
sites $z_i=x+u_i h+v_iG+j_i$ are now in slots $j_i-k$ at
advance $0\le k<K$. Require
$$
            z_i=a_i p_i,\qquad p_i>X^{.995}\ \text{prime}.
$$
They satisfy $a_i\le 4X^{.005}$. The additional tests below
will complete the selection rule. Write $E$ for success.

At each selected input put $b_i=\prod_{q>P,\ q\mid a_i}q$
over primes. The individually marked terms are
$$
   \varphi(z_i/d)=\varphi(a_i/d)(p_i-1),\qquad
                           d\mid b_i,\quad d>1 .
$$
These are exactly the literal entries in $V(z_i)$ containing
the giant prime in their divisor argument. Their number is
$2^{\omega(b_i)}-1=m^{\ln2+o(1)}$. In particular there are
at least $m^{.69}$ in each column eventually. One may also
include any of the remaining terms in a deletion. Those are
constant given $a_i$, with total at most $a_i$, hence
uniformly $o(1)$ in turns even summed over the columns.
A nonempty mask must remove at least one marked term.
Two masks are distinct if they differ among the marked terms. Thus
all four complete inputs may be deleted at once.

Write $\varepsilon_i=(-1)^{u_i+v_i}$. For a vector $\ell$
with coordinates $\ell_{i,d}\in\{-1,0,1\}$ on the marked
terms define
$$
      P_k(\ell)=\sum_i\varepsilon_i 2^{k-j_i}
                \sum_{d\mid b_i,\ d>1}\ell_{i,d}\varphi(z_i/d).
$$
An ordinary deletion uses only zero and one. The zero vector
gives the intact trial. Leave all terms unchanged off $E$.

**Supply.** For each fixed row a $1-o(1)$ proportion of
the block origins $t$ have success. Consequently all but
$o(X)$ origins have row probability $1-o(1)$ of success.
The choice of eligible sites on success is completely free,
fixed through that block. If a partition into nonoverlapping
blocks is desired, some origin modulo $K$ gives success
probability $1-o(1)$ under the central taper, ignoring the
at most two partial blocks.

**Fixed masks.** For a $1-o(1)$ proportion of $(t,r)$,
simultaneously for every successful selection and all distinct
binary masks $S,T$ fixed over the block, and any two
references $i,i'$ (equal or different),
$$
 \begin{aligned}
    B_i(S)+B_{i'}(T)&\le1.00361,\qquad
       B_i(S)=\langle c(A_{i,k}-P_k(S))\rangle,\\
       \langle c(U_{i,k})\rangle&=\rho+o(1).
 \end{aligned}                                                  \tag{1}
$$
Thus among all masks, including the empty one, all but at most one have gain
above $.3331$ at both references, even if one sees the
entire trajectory before choosing them. If the empty mask
has gain $o(1)$ at either reference, every other mask
has gain above $.666$ at both.
The same statements hold on almost every block after
averaging every row, with $S,T$ allowed to depend arbitrarily
on $r$ provided they differ on every successful row.
The two masks need not remove different numbers of terms.

**Adaptive masks.** Partition each $K$-block into chunks of
comparable lengths $\asymp m/B^2$. Disclose the following record
in each chunk.

* Give $t$, the four positions $j_i$ and exact cofactors $a_i$.
* Give $r\bmod D$ for any positive integer $D\le X^{.01}$
  fixed at the anchor before drawing the row.
* Give all hits through $m^6$ on the four remote columns at
  the first $\lceil10B\rceil$ omitted slots at every start
  in this chunk.
* Give a message of $\exp(o(B^{2/3}))$ possible values,
  computed from the entire trial and constant through this
  chunk. The same conclusion holds with a separate message
  at each shorter subchunk of length $\asymp B^{2/3}$.

At every advance select any nonzero vector $\ell(k)$ as
above from this record $\mathcal R$. Then for every origin
$t$ and both references one has
$$
   \frac1K\sum_{k<K}\sup_{\ell,\,|f|\le1}
     \left|\mathbb E_r\mathbf1_E f(\mathcal R)
          e(P_k(\ell))\right|=o(1).                             \tag{2}
$$
The same bound holds after multiplying inside by
$e(\pm U_{i,k})$ and with any fixed nonzero integer harmonic
on $P_k$. Fix the message functions and the selection rule
before taking the average and supremum. In particular the supremum over masks can be
taken separately at every advance and on every record.

Use the central taper and weights of [Adaptive Pair §1](paired-intact-adaptive-pair.md#1-statement),
with the central interval of length comparable to $X$ and
at distance $\gg X$ from the scan endpoints.
On a partition with the supply above, (2) gives all the
adaptive conclusions of [Many Density §§1,8–9](paired-intact-many-density.md),
with $P_s$ there replaced by $P_k$ here. Write
$$
  F(t+k)=\sup_{\ell,|f|\le1}
     |\mathbb E_r\mathbf1_E f(\mathcal R)e(A_{i,k}-P_k(\ell))|,
$$
setting $F=0$ on partial blocks. This is independent of
the reference. Then the smaller $G_{\rm int}$ of the two
weighted intact gains satisfies
$$
                 G_{\rm int}\ge \frac{2.29}{2\pi}\bar F-o(1).
                                                                    \tag{3}
$$
Moreover either $G_{\rm int}>.242$ or **every** nonempty
adaptive deletion has ordinary tapered signed gains above
$.242$ at both references. At all but $o(X)$ individual
starts either both intact gains exceed $.1983$ or the same
is true for all these adaptive changes.

## 2. Supply and absence of short relations

Set $T=\lfloor B^{2/3}\rfloor$, $H_0=2^{4T}$.
In addition to the conditions in §1 require

1. all primes above $P$ in $a_i$ simple and $p_*\nmid a_i$,
2. $|\omega(b_i)-B|\le B^{3/4}$,
3. no nonzero integer relation
   $$
             \sum_{d\mid b_i} c_d/\varphi(d)=0,\qquad
                                |c_d|\le H_0,                    \tag{4}
   $$
4. no shared prime above $P$ between any two selected inputs.

For the first three tests a general integer $n$ uniform in
$[2X,4X]$ has all the properties needed except on $o(X)$
points whenever a giant prime is present. Indeed squares
above $P$ have total probability $o(1)$, and the chance of
the factor $p_*$ is $o(1)$. The number of prime factors
in $(P,X^{.3}]$ has mean $B-O(\ln B)$ and variance $O(B)$
by the first two CRT moments. Larger primes contribute $O(1)$.
Thus test 2 holds after removing the giant.

For test 3 one can include every prime above $P$ in the
squarefree product, by the following argument.
Let $N_j$ count prime factors of $n$ in
$(P,P^{2^{j+1}}]$. Then
$\mathbb E(3/2)^{N_j}\ll 2^{(j+1)/2}$ by expanding into
squarefree divisors and using Mertens. Fix
$A\to\infty$ so slowly that $2^A\ln(2H_0+1)=o(\ln P)$.
Outside probability $o(1)$, $N_j\le A+j$ for all $j$
by Markov and a geometric sum.

In any relation take a minimal vanishing subsum and divide
its indices by the common factors. Let $q$ be the largest
prime still present, say $P^{2^j}<q\le P^{2^{j+1}}$.
Let $d$ be the product of the other remaining primes.
For fixed $d$ the coefficients on indices dividing $d$ or
$q$ times a divisor of $d$ have at most
$(2H_0+1)^{2\cdot2^{A+j}}=P^{o(2^j)}$ choices. Each determines
at most one $q$ since the relation is $C+D/(q-1)=0$ with
both parts nonzero by minimality. The cost of $dq\mid n$
is $O(1/(dq))$. The sum of $1/d$ over squarefree products
of primes in the indicated range down to $P$ is $O(2^{j+1})$
by Mertens. Summing over $j$ proves the claim.

For the giant use [Matomäki–Radziwiłł, Theorem 1](https://arxiv.org/pdf/1501.04585#page=1)
at window length $W$ for the multiplicative indicator of
$X^{.995}$-smooth integers. At all but $o(X)$ window starts
in $[2X,4X]$ the proportion with a giant is
$\ln(1/.995)+o(1)$, since the same is true over the full
dyadic interval by counting multiples and Mertens.
Tests 1–3 cost $o(1)$ in proportion in almost every window
by averaging. For fixed $r$ each candidate interval is a
translate of the anchor scan and remains in $[2X,4X]$.
Two sites from distinct windows have nonzero difference
of size $O(X)$. The reciprocal sum of its prime divisors
above $P$ is $O(1/B)$ by counting them. Thus the chance
in the starting scan of any shared prime above $P$
is $O(W^2/B)=o(1)$, also allowing negligible rounding.

This proves supply. For a partition, average over the
$K$ possible origins of the partition, using that the
taper has total mass $\asymp X$ and relative variation
$o(1)$ on individual blocks, and that the at most two
incomplete blocks cost $O(K/X)$.

## 3. Positive majorant of bounded mass per position tuple

Fix the anchor $t$ and a position tuple and vary $r$.
To any admissible cofactor tuple associate the line of
rows with $a_i\mid z_i$ for all $i$, skipping incompatible
tuples. Write
$$
         g_i=(a_i,Q)=(z_i,Q),\qquad
         M=[a_i/g_i:1\le i\le4]\le\prod_i a_i\le X^{.021}.
$$
Use only candidates with the prescribed gcd equality,
necessary on true rows. The line is a residue class
modulo $M$. The number of possible cofactor tuples is at
most $X^{.021}$. Write $a_i=u_i b_i$ with $u_i$ supported
through $P$. Here $u_i$ is a multiplier, independent of
the $0,1$ used to name the columns in §1. The $b_i$ are
pairwise coprime and coprime to $Q$, so
$$
         M=M_0\prod_i b_i,\qquad M_0=[u_i/g_i:1\le i\le4].
$$

On the line impose exact unit tests at primes through $P$
on each $z_i/a_i$, by inclusion-exclusion. There are
$X^{o(1)}$ terms including classes, since each such prime
has at most four bad classes after ignoring constant
outcomes. A variable unit test at $q\le P$ requires
$q\mid g_i$ at some input since $q\mid Q$. Thus multiplying
$M$ by all such distinct primes costs at most
$M\prod_i g_i\le\prod_i a_i\le X^{.021}$ in total modulus.

In addition use the nonnegative Selberg square
of [Selected Inputs (7)](paired-intact-selected-inputs.md#2-counting-residue-classes-with-exclusions)
with support $D_0=X^{.003}$, sieving primes
$m^6<p\le X^{.0001}$ outside divisors of $Q\prod_i a_i$
and of the six nonzero site differences.

At each such prime there are four distinct roots for
$\prod_i(z_i/a_i)$ in the line parameter, since the step
and cofactors are units. The omitted reciprocal sum is
$o(1)$ by the size of the excluded products. The square
has model mean $O((B/m)^4)$ by Mertens, as
$\sum 4(\ln p)/p\le .0004\ln X+O(1)<(\ln D_0)/2$.
Its absolute expansion cost including classes is $O(D_0^6)$,
and its moduli are at most $D_0^2$. The square and the
unit tests equal one on all genuine rows.

Summed over cofactor tuples, the mass of this positive
majorant, normalized by $N$, is $O(1)$. Indeed, rounding costs
$X^{.021+.018-.8+o(1)}$. In the main term let $\nu_u$ denote
the local probability of the required unit tests at primes
through $P$ on the line. For fixed $b_i$ we have
$$
                         \sum_{u_1,\ldots,u_4}\nu_u/M_0\le1 .
$$
The divisibilities $u_i\mid z_i$ have density $1/M_0$,
and conditioning additionally on the $b_i$ does not affect
the model at primes through $P$. The unit tests then say
the $u_i$ are the **exact** small-prime parts, disjoint
conditions for distinct tuples. The $b_i$ sum costs at most
$\prod_{P<p\le4X}(1-1/p)^{-4}\ll(m/B)^4$ by Mertens.
This cancels the sieve loss. Including all positions gives
$O(W^4)=\exp(o(T))$.

## 4. Arbitrary adaptive masks on a short subchunk

Within each chunk partition its advances into subchunks of
lengths $T'\in[T,2T]$, with $T=\lfloor B^{2/3}\rfloor$.
Take one such subchunk beginning at $k_0$ and fix any
mask functions and record rotations, extending them to
formal records and retaining nonvanishing. On a fixed
cofactor line extend the marked terms by the affine functions
$\varphi(a_i/d)(z_i/a_i-1)$. In a nonconstant term of the
[positive product](paired-intact-many-cofactors.md#4-averaging-over-advances)
over $0\le s<T'$, the total affine slope in $r$ is
$$
 Q\sum_i\varepsilon_i\,2^{k_0-j_i}\frac{N_i}{a_i},
 \qquad N_i=\sum_{d\mid b_i,\ d>1}\varphi(a_i/d)
                \sum_{s\in S}\pm2^s\ell_{i,d}(k_0+s).          \tag{5}
$$
Here $S\ne\varnothing$ and the tests use one fixed record.
The inner coefficients have size $<2^{2T+1}$ and are not
all zero by reduction modulo two after removing $2^{\min S}$.
Since $\varphi(a_i/d)=\varphi(a_i)/\varphi(d)$ by test 1,
(4) ensures at least one $N_i$ is nonzero. We have
$$
       (4X^{.005})^{-1}\le |N_i|/a_i\le 2^{2T+1}
                                     \quad\text{if }N_i\ne0
$$
using the sum of the totients of all divisors. The earliest
nonzero position therefore dominates by the $.09m-o(m)$
spacing. Uniformly the absolute slope is between $X^{-.56}$
and $X^{-.26}$ since $\log_X Q=.1442695\ldots+o(1)$ and
$k_0\le.01m$.

To impose the actual chunk record, partition the line
by the exact residue modulo $D$ first. Remove constant
prime answers, and otherwise record the hit classes, at
most $O(m/B^2)$ classes per prime since the chunk advances
are consecutive. Their independent total hit mass is
$O((m/B^2)\ln B)$ by Mertens. Put $J=\lceil m/B^{3/2}\rceil$.
Discard rows with more than $J$ variable hit primes on the
line. This costs $o(1)$ jointly over the genuine tuples
since each variable prime hit also occurs on the original rows
at a prime coprime to $Q$. Thus the original probability
is at most
$$
    (O(m\ln B/B^2))^J/J!+X^{-.8+o(1)}
$$
by expanding the order-$J$ binomial moment, since the number
of formal CRT terms is $X^{o(1)}$. For (2) this bound is
needed only on each chunk separately.

For patterns with $\le J$ hit primes, impose the hits and
use the nonnegative even Bonferroni majorant through $2J$
for the other primes. All pattern expansions have total
cost $(1+Cm^7)^{3J+O(1)}=X^{o(1)}$ per line and residue.
To bound the sum of model means of these majorants by two,
observe that the tail for a given pattern on the remaining primes costs
at most $(O(m\ln B/B^2))^{2J}/(2J)!$ times the probability
of its specified positive hits, and the sum of the latter
probabilities is at most $\exp(O(m\ln B/B^2))$. The product
of these bounds tends to zero.

Combine these positive majorants with §3. Conditional on
the residue of the line modulo $D$, variable hits use primes
coprime to $D$ above $P$ and through $m^6$. They are disjoint
from the unit tests and sieve square. Thus after summing
the patterns the model main terms are bounded by twice
those of §3, summing the residue classes back before using
its mass bound. This argument allows $D$ to share primes
with the sieve or the unit tests.

For a fixed possible message, multiply the combined
majorant by the positive product on the subchunk,
$$
   \prod_{s<T'}\Big(1+\lambda\Re\big(
         f_{k_0+s}(\mathcal R)e(P_{k_0+s}(\ell))\big)\Big),
                \qquad 0<\lambda<1/2.
$$
Evaluate it at the formal record of each term, fixing the
whole pattern before its Bonferroni expansion. The constant
term contributes $O(W^4)+o(1)$ including rounding. For a
nonconstant term all congruences put $r$ in one class
modulo an integer at most $X^{.021+.01+.006+o(1)}$ or are
incompatible. The product of this modulus with the slope
(5) is $o(1)$. Its geometric sum on the class is therefore
$O(X^{.56})$ even before division by $N$. All cofactor,
position, residue, square, unit, pattern and product costs
sum to at most $X^{.021+.01+.018+o(1)}$ terms counted with
absolute weights. Hence all nonconstant terms together
cost $O(X^{-.18})$ after normalization.

Sum over messages to obtain a positive bound $\exp(o(T))$
on the integral under the actual successful law, after
discarding the stated rare hit excess. If the aligned real
mean over a subchunk exceeds $\eta>0$, the product with
$\lambda=\eta/3$ exceeds $\exp(\eta^2T/5)$. Thus for each
prescription its positive excess over $\eta$ has integral
$o(1)$, uniformly in the choices. Align the separate
conditional expectations and take the maximizing masks
and rotations before applying this argument. Restoring the
discarded rows only for the bounded summands and taking
$\eta$ to zero proves (2) on each subchunk, hence also
over $K$. Any fixed harmonic gives the same result by
multiplying (5) by a fixed integer. The true omission
factors are allowed since the record approximates them
to $o(1)$ as in [Many Cofactors §4](paired-intact-many-cofactors.md#4-averaging-over-advances).

## 5. Fixed masks through a long block

For two distinct binary masks choose $\ell=S-T$, so
$\ell$ is fixed through all $K$ advances with coefficients
$0,\pm1$. Use the product over all $K$ with constant unit
rotations, no reports, and any fixed nonzero harmonic.
Allow also any of the four deterministic reference
rotations at each harmonic arising by adding
$D_m(t+k+ih)-D_m(t+k+i'h)$ inside the tested turns,
with $i,i'$ fixed through the block. They depend on
$k$ but do not change the slope estimate.
The integers $N_i$ in (5) now have the form
$$
       \left(\sum_{s\in S'}\pm2^s\right)
                 \sum_{d\mid b_i,\ d>1}\ell_{i,d}\varphi(a_i/d)
$$
for a nonempty subset $S'$ of advances. The first factor
is a nonzero **common** integer of absolute value at most
$2^K$. By (4) and spacing the second factors give a nonzero
slope before multiplication by the common integer, with
the same lower bound as in §4 and the same upper bound
after multiplication, taking $k_0=0$.

For this step one can simply sum over all cofactor lines
without the majorants, using total mass at most $m^{O(1)}$.
Indeed
$$
   \sum_{a_1,\ldots,a_4\le 4X}1/[a_1,\ldots,a_4]
       \le \prod_{p\le4X}
          \left(1+\sum_{j\ge1}
             \frac{(j+1)^4-j^4}{p^j}\right)\ll m^{15}.
$$
To pass from the unrestricted lcm to $M$ in §3,
$[a_1,\ldots,a_4]\le QM$, so this crude estimate by itself
would lose $Q$. Instead sum directly over $a_i/g_i$ by
the same inequality, because each $g_i$ is already fixed
by the anchor and position. Over the cofactor tuples
$3^K\le X^{.016+o(1)}$ product terms are still affordable
by the estimate of §4. The number of masks on any list is
$\exp(m^{\ln 2+o(1)})=\exp(o(K))$ by test 2. Sum the
positive product over each pair of masks on each line.
The exponential tail as in §4 now produces, simultaneously
for all the tuples and distinct masks on genuine rows,
$$
             \langle e(\tau(P_k(S)-P_k(T)))\rangle=o(1)
$$
for each fixed harmonic $\tau\ne0$, also with those reference
rotations, except on a set of row probability
$o(1)$ at each fixed anchor. A diagonal choice through any
sufficiently slowly increasing harmonic bound gives uniform
weak convergence to Haar.

For each fixed anchor, on all but $o(1)$ rows over the $K$
advances, the true omission mean is $\rho+o(1)$ for both
references and the mean doubling error of $A_{i,k}$ in chord
is $o(1)$. For the former use [Many Cofactors §5](paired-intact-many-cofactors.md#5-the-two-gain-comparisons),
the two-block covariance calculation there with advances
at distance at least $10B$. This works on $K=.01m+O(1)$
since even including the retained tails the offsets span
less than $m$, so the required disjointness still holds.
It gives the assertion by the second moment, using
$O(KB)$ close pairs. For the latter use the mean entering
term bound in [Burst §5](paired-intact-burst.md#5-simultaneous-doubling-and-the-two-signed-readings)
and Markov over rows. Both statements are independent of
the masks. The changed turns still double with that same
error, so the conditional argument of Burst §5 using
[Haar Cap](paired-intact-haar-cap.md) now works on
each such trajectory and proves the signed bound in (1).
Intersect with the supply in §2 for the typical joint
statement. Averaging over rows at a typical starting point
preserves the bound because all choices were simultaneous.

## 6. Intact gains

Choose the partition supplied in §2. The value $F$ is the
same for both references since they contribute constant
rotations in the row. Replacing $A_{i,k}$ inside $F$ by
$U_{i,k}$ costs at most $2\pi H_i$ in Many Density notation.
After replacement (2) gives $o(1)$ in tapered mean. Thus
(3) follows from [Adaptive Pair (1)](paired-intact-adaptive-pair.md#1-statement).

The rest of [Many Density §§8–9](paired-intact-many-density.md)
uses only the following facts, all preserved here. The event
has mean probability $1-o(1)$, the taper varies relatively
by $o(1)$ on a block, all fixed harmonics in (2) are
controlled including omitted rotations and arbitrary record
multipliers, and any two distinct binary masks differ by an
admissible signed vector. When discussing fixed-index subsets
at a single start one can retain exactly $\lfloor m^{.69}\rfloor$
coordinates per column ordered by $d$, so that any two
different index masks differ on every successful sample.
The proof of the circle inequality there gives
$\bar F\le .064+5\min_i\bar H_i+o(1)$, and the changed
gain is at least $\rho-\bar F-o(1)$. Hence the larger of
the smaller weighted intact gain and the infimal tapered
changed gain exceeds $.242$. For the individual-start
alternative use the triangle inequality for aligned
readings on $A_i$ and $A_i-P_k$ and (2) for the continuous
test $|1+e(x)|$ as there, giving a sum of moduli at most
$4/\pi+o(1)$ uniformly at all but $o(X)$ starts.
This proves the claimed gains. The argument gives no positive
lower bound on $\bar F$ in (3).

## 7. How many complete inputs can share a cofactor progression?

A separate upper bound explains the distinction between
literal terms and whole inputs. Fix any constant $A>0$.
At the anchor allow *any* set of positions among all $4m$
remote inputs, with any prime $p_i\mid z_i$ and cofactor
$a_i=z_i/p_i$ at each. They need not satisfy our selection
rule. Suppose only that the lcm of the row moduli satisfies
$$
            M=[a_i/(a_i,Q):i\text{ selected}]\le X^A .
$$
Then for each fixed row the expected maximum number of
selected positions over the consecutive starting scan
is $O_A(\sqrt m)$. In particular any such selector attaining
$\omega(\sqrt m)$ whole inputs has success probability $o(1)$,
even with arbitrary dependence on all slots. The same bound
holds for the anchor scan on any fixed partition into blocks
of length $K\le m$, still at each fixed row.

In fact let $b_i^*$ be the part of $a_i$ supported on primes
above $m$ other than $p_*$. Each prime in these parts appears
at most once per column since two different positions differ
by less than $m$. No such prime divides $Q$. Therefore
$$
                       \prod_i b_i^*\le M^4\le X^{4A}.
$$
This limits positions with $\ln b_i^*>\sqrt m$ to
$O_A(\sqrt m)$ on every sample. Let $u(z)$ be the part of
$z$ supported through $m$ with $p_*$ included as well.
For a uniform integer $z$ in $[2X,4X]$,
$$
                         \mathbb E(\ln u(z))^2\ll B^2.
$$
Indeed sum over ordered pairs of prime powers with weights
$\ln p\ln q$, using probability $O(1/[p^i,q^j])$ and
Mertens' prime sums. The diagonal sum over equal primes is
$\ll\sum_{p\le m}(\ln p)^2/p+O(1)\ll B^2$.

Consequently $\ln u(z)>\sqrt m$ has probability $O(B^2/m)$.
At any remaining position with $\ln b_i^*\le\sqrt m$ and
$\ln u(z_i)\le\sqrt m$, one has
$$
             a_i\le e^{2\sqrt m},\qquad
             p_i\ge 2X e^{-2\sqrt m}.
$$
Such a prime divides a uniform integer of $[2X,4X]$ with
probability at most
$$
          \ll\sum_{2X e^{-2\sqrt m}\le p\le4X}\frac1p
          \ll m^{-1/2}
$$
by the prime-counting upper bound on each dyadic segment.
To transfer both exceptional set bounds to any fixed row
and any partition, each integer appears $\ll m/K$ times as
a remote input when summing over $\asymp X/K$ block anchors,
four columns and all $m$ slots. The mean count per anchor
is therefore $O(B^2+\sqrt m)$, proving the assertion.

A further consequence holds without imposing the upper
bound on $M$. If a selector records the positions and
cofactors of $\omega(\sqrt m)$ whole inputs whenever it
succeeds, then outside a set of measure $o(1)$ every
successful record determines the entire row. Indeed the
preceding bound with $A=1$ shows that $M>X$ except on
such a set. The recorded congruences determine the row
modulo $M$, hence uniquely in its interval. Any unit
phase can therefore be canceled by a multiplier depending
only on this record, with negligible mean loss. In
particular an analogue of (2) with this information and
nonvanishing success probability is impossible. This
leaves open techniques avoiding disclosure of cofactors.
Even without recorded positions, any $\omega(\sqrt m)$
cofactors determine the row up to $\exp(o(m))$ possibilities
outside this same kind of exceptional set. Indeed take any
$\omega(\sqrt m)$ of them of cardinality $o(m/B)$ and
list at most $4m$ positions for each, retaining only those
assignments with $M>X$. Thus an extra $o(m)$-bit message
could specify the row in this variant as well.

## 8. Increasing the support to any exponent below one

Use $c$ as a parameter in place of the cosine notation
in this section. Fix any
$$
          1<c<1/\ln2,\quad \gamma=c\ln2,\quad
          W=\lceil m^{1/4}\rceil,\quad Z=X^{1/B^2}.
$$
Use these new window lengths. Replace test 2 of §2 by
$|\omega(b_i)-cB|\le B^{3/4}$. Thus we mark
$m^{\gamma+o(1)}$ terms per column, still allowing deletion
of all four complete inputs. Retain tests 1, 3 and 4.
Assertion (1) holds simultaneously for every eligible selection.
For (2)–(3) and the adaptive assertions we show **existence**
of a selection rule fixed across each block. In either case
the success probability remains $1-o(1)$ over the scan at
each fixed row.

Write $\nu(n)$ for the number of distinct prime factors
of $n$ in $(P,Z]$. Set
$$
 f(n)=c^{\nu(n)},\quad f_+(n)=f(n)2^{\#\{p\mid n:p>X^{.995}\}},
 \quad R=\prod_{P<p\le Z}(1+(c-1)/p)=m^{c-1+o(1)} .
$$
On $[2X,4X]$ these satisfy
$f_+-f=f\mathbf1_{\{\text{giant}\}}$. Both multiplicative
functions belong to $\mathcal M(4X;1,2,1)$ of
[Mangerel, Corollary 1.8](https://arxiv.org/pdf/2108.11401#page=7)
since all prime values are between one and two and
each function is bounded by the divisor function.
The minimizing twist is zero, the Euler mean factor
is $O(R)$ and the variance scale factor (called $H$
there) is $m^{(c-1)^2+o(1)}=o(W)$ by Mertens.
Consequently both averages over $W$ consecutive integers
agree with their dyadic averages up to $o(R)$ at all but
$o(X)$ window positions in the scan range. Indeed the
real-interval estimate with integral $W$ gives the
integer result since the short sum is constant between
integer endpoints.

The mean of the difference is $\gg R$. In the positive
expansion
$$
      f(n)=\sum_{d\mid n}(c-1)^{\omega(d)}
$$
over squarefree $d$ supported on $(P,Z]$, keep only
$\omega(d)\le 2B$ and count $n$ also divisible by a prime
in $[X^{.996},X^{.997}]$. Its choice is unique. The product
of $d$ and that prime is $\le X^{.998}$ eventually, so the
density is at least half the reciprocal product. The prime
sum of reciprocals is bounded below and the $d$ sum gives
$\gg R$ since the harmonic expansion for $R$ has average
$\omega(d)\le(c-1)B+O(1)$ under its normalized weights.

In this weighted law the exclusions in tests 1–3 still
cost $o(R)$ on the full interval. For every positive
integer $d$ we have
$$
         \mathbb E_n f(n)\mathbf1_{d\mid n}
                            \ll R\, c^{\nu(d)}/d                \tag{6}
$$
by the same expansion using the lcm. This covers test 1.
For test 2 multiply $f(n)$ by $\exp(\theta\omega_{>P}(n))$,
where the subscript restricts the distinct primes. At
$\theta=\pm B^{-1/3}$ upper bound the expectation by the
nonnegative expansion with prime weights $ce^\theta$ on
$(P,Z]$ and $\max(1,e^\theta)$ on $(Z,4X]$. Thus the mean
is at most
$$
  O(R)\exp(c\theta B+O(B\theta^2+|\theta|\ln B))
$$
by Mertens. This proves the claim by Markov, removing one
prime from the count for a giant.

For test 3 take $a>1$ so near one that
$2^{c(a-1)}<a$. Then
$\mathbb E_n f(n)a^{N_j}\ll R 2^{(j+1)c(a-1)}$
by the same argument. This gives the same simultaneous
$N_j\le A+j$ as in §2 outside $o(R)$ mass. In the minimal
subsum proof use (6) on $dq$. The extra factor is
at most $c^{A+j}$ since $dq$ has at most $A+j$
prime factors. This does not affect the summation of
$P^{-(1-o(1))2^j}2^{j+1}c^{A+j}$.
Thus at almost all positions each window contains
candidates satisfying all individual tests with total
weight $\gg WR$ by the two short-interval estimates and
averaging the exclusions.

For test 4 take any distinct physical candidates
$z,z'=z+\Delta$ from two windows, $r$ fixed, varying the
anchor. Write $f_*(n)=f(n)\mathbf1_{\nu(n)\le2B}$, so
$f_*=f$ at every individually allowed candidate. We claim
$$
 \mathbb E_t f_*(z) f_*(z')
       \mathbf1_{\{\exists p>P:\ p\mid z,\ p\mid z'\}}
                   \ll R^2/B .                                \tag{7}
$$
In fact the possible shared primes divide $\Delta$ and
have reciprocal sum $O(1/B)$. For each impose $p\mid z$.
Expand both weights with $\omega(d),\omega(d')\le2B$,
at most $X^{o(1)}$ choices, obtaining an upper bound by
dropping the remaining count restrictions. Each compatible
congruence has probability $O(1/[p,d,d']+1/X)$.
At $p$ the Euler cost is at most $c^2/p$, and at other
primes $q$ of $(P,Z]$ it is
$1+2(c-1)/q+\mathbf1_{q\mid\Delta}(c-1)^2/q$.
Hence their product is $O(R^2)$ by the same reciprocal
bound. Rounding is negligible. This proves (7).

Declare success when the total weight of all admissible
tuples, with weight $\prod_i f(z_i)$, is at least
$\delta_0 (WR)^4$ for a sufficiently small fixed
$\delta_0>0$. By (7) and Markov the excluded pairs cost
$o((WR)^2)$ weight for almost all anchors. The total
weight in each window is $O(WR)$ on the same typical
set by the short-interval estimate, so the excluded
tuples cost $o((WR)^4)$. This proves the stated supply.
For fixed masks §5 is unchanged since $W^4$ is still
polynomial in $m$ and $\exp(m^{\gamma+o(1)})=\exp(o(K))$.

## 9. One selector for all adaptive masks on the enlarged support

To overcome the cost of $W^4$ positions in the adaptive
argument, first select a tuple on success at random
proportional to its weight in §8, once per row and block.
Its conditional probability for that tuple is at most
$$
                  \frac{\prod_i f(b_i)}{\delta_0(WR)^4} ,
$$
since giant primes exceed $Z$. Use this constant on
the corresponding cofactor line in §§3–4. All power
saving errors survive since the weights are $m^{O(1)}$.
For the model main term the sum over the $b_i$ in §3
now costs at most
$$
           \prod_{P<p\le4X}(1+f(p)/p)^4
                                   \ll (Rm/B)^4 .
$$
Consequently the whole majorant has mass $O(1)$ after
including all tuples. Thus §4 gives (2) averaged over
this auxiliary choice. More precisely, for any one
subchunk of $T'\in[T,2T]$ advances, assemble the real
tests in the product of §4, at any fixed nonzero harmonic.
Write $L_{r,J,d}$ for the mean of the real tests over this
subchunk at row $r$, tuple $J$ and message $d$. Then
$$
  \mathbb E_{r,J}\mathbf1_E\max_d L_{r,J,d}\le o(1)
$$
uniformly over the masks and rotations and any message
alphabet of size $\exp(o(T))$. Indeed §4 sums the positive
product over all messages. Rows above the CRT hit cap there
can always be discarded at cost $o(1)$ before this argument.

To fix the selection deterministically choose independently
on different successful rows. At a fixed block and subchunk
we can approximate the preceding expectation to $o(1)$
simultaneously for every table of tests. First ignore rows
where more than $J_0=\lceil m/B^{3/2}\rceil$ prime hits occur
at primes coprime to $Q$ in the chunk. This costs $o(1)$
under every choice by the original-row binomial bound
of §4. Thus the possible hit reports number at most
$(1+Cm^7)^{J_0+O(1)}=X^{o(1)}$ since the other prime
answers are fixed by the anchor. There are at most
$X^{.021}$ cofactor tuples per position tuple and
$X^{.01}$ residues at any fixed $D$. The number of
records including even $\lceil\exp(T)\rceil$ possible
messages is therefore at most $X^{.04}$. For each record,
each advance has at most $\exp(m^{\gamma+o(1)})$ signed
masks, and one need only use a $1/m$-net of the unit disk
for the rotations at cost $O(1/m)$ additive error.

Thus even allowing all $D\le X^{.01}$, subchunks,
harmonics of magnitude at most $m$ and message alphabet
sizes up to $\lceil\exp(T)\rceil$, the total number of
tables needed at a block is at most $\exp(X^{.05})$.
Here the message itself can always be chosen after the
tuple since we bound the maximum at each row. Hoeffding's
inequality on the independent tuple choices for this
bounded maximum gives failure probability at most
$2\exp(-N/(2m^2))$ for tolerance $1/m$ per table.
This proves simultaneous approximation by one selection
on the block. Use that selection in the simultaneous
bound, restricting back to $\exp(o(T))$ alphabet sizes.
Alignment and the true omission transfer are as in §4.
Thus (2), (3) and all their consequences hold for one
selection through each block with the enlarged support.

## 10. Adaptive deletions on more than linearly many terms

There is another regime in which the sums of different
masks need not be distinct. We first treat adaptive changes
against the intact trial. For any fixed
$$
    1/\ln2<c<2,\qquad \gamma=c\ln2,\qquad
    (c-1)^2<\beta<1 ,
$$
take $W=\lceil m^\beta\rceil$ in the windows of §1.
Use $c$ for the parameter as in §8. Require now
$p_i>X^{1-\delta}$ for a sufficiently small fixed
$0<\delta\le .005$. Define
$$
              R_0=\lfloor m/B^6\rfloor .
$$
In each column mark all the terms in §1 whose complementary
divisor $d$ satisfies $1<d\le2^{R_0/2}$. Each selected site
has $m^{\gamma+o(1)}$ such terms, so **more than linearly
many in each column**. The other terms in §1 containing
$p_i$ are also available for deletion.

There is a supply as in §1 with the following property.
For **every** selection of eligible inputs fixed through
a block, (2) and (3) and the two adaptive alternatives
with constants $.242$ and $.1983$ hold for all the
following changes. At each advance remove **any nonempty
subset** of these marks. Also remove any of the remaining
terms of the four inputs. In particular we may delete
the four complete inputs. Use the record of §1, now allowing
a message with $\exp(o(B^4))$ possible values common to
the chunk. The message can even be separate for each
class of advances modulo $4R_0$ in that chunk.

More generally in the notation of §1, for an arbitrary
signed mask on all the terms containing the giant primes,
define the four integer subtotals
$$
       C_i(\ell)=\sum_{d\mid b_i,\ d>1}\ell_{i,d}\varphi(a_i/d).
                                                               \tag{8}
$$
Require at least one column with $C_i\ne0$ and
$$
           |C_i|\ge a_i 2^{-R_0}
                 \qquad\text{or}\qquad
           \nu_2(C_i)\le R_0 .                                 \tag{9}
$$
The same adaptive conclusions against the intact trial
hold with this requirement. The first option covers all
the binary masks stated above since
$\varphi(a_i/d)\gg a_i/(md)$ by Mertens.

### The larger supply

Put $\eta=\delta/100$ and $Z=X^\eta$. Use §8 with this
$Z$ and the new $c,W$ and giant threshold. Here test 1
remains, and test 2 requires the count in each of
$$
   (P,4X],\qquad (P,Z],\qquad (P,X^{1/B^9}]
$$
for the prime factors of the cofactor to be within
$B^{3/4}$ of $cB$. Omit tests 3 and 4. All eligibility
conditions are now individual. The product of the primes
in the last interval belonging to a candidate is at most
$X^{2/B^8}<2^{R_0/2}$, which gives the claimed count of
marks by taking all nontrivial divisors of that product.
Test 2 on the first interval gives the matching upper bound.

In detail, the two Mangerel estimates still apply since
the variance parameter is $m^{(c-1)^2+o(1)}=o(W)$ and
the two prime weights remain between one and two.
For the lower bound on the difference of long means
use primes between $X^{1-.8\delta}$ and $X^{1-.7\delta}$
and keep $d\le X^{\delta/4}$ in the expansion of §8.
This retains at least half the harmonic weight $R$ since
the expected log divisor under those weights is
$$
     \sum_{P<p\le Z}\frac{(c-1)\ln p}{p+c-1}
        \le \eta\ln X+O(1).
$$
Counting multiples of the resulting products works as
before. The weighted tests of §8 work for all three
counts since changing the upper endpoint in that proof
changes the prime reciprocal sum by $O(\ln B)$.
Thus for some $\xi>0$ the total weight of eligible sites
in each window is $\ge \xi WR$ except at $o(X)$ starts
for each fixed row. Each column can be chosen separately.
Section 11 imposes one further individual test with
the same supply, reducing $\xi$ if necessary.

### The adaptive estimate

Unlike the shorter products of §4, we can use crude
polynomial-in-$m$ upper bounds for the mass before the
product. Repeat §5's sum over the cofactor lines, using
no unit tests or sieve square. In particular shared
prime factors are allowed. Include the exact residue
modulo $D$ and the hit patterns by the same positive
expansion as in §4. Thus the constant term over all
lines costs only $m^{O(1)}$. As in §4 discard the
original-row excess in the number of hit primes.

Within a chunk restrict the advances to any class
modulo $4R_0$. Its length in advances is $\asymp B^4$.
For each formal record and advance classify the chosen
mask by **one** witness of (9), specifying the column
and which option. There are eight types. Apply the
positive product of §4 separately for each type,
replacing its test by zero at all advances of other
types. Classification takes place before expanding
the positive majorant for the reported hits. Thus each
nonconstant term with nonzero coefficient uses a
nonempty subset $S$ of advances all of the designated
type. In the corresponding slope the four numerators
in (5), now with the exponents given by the actual
advances $k$, are
$$
          N_i=\sum_{k\in S}\pm 2^k C_i(\ell(k)).
$$
The designated column has $N_i\ne0$. With the first
option of (9) the term with largest $k$ dominates all
others by spacing and $|C_i|\le a_i$. With the second
option the term with smallest $k$ has strictly least
two-adic valuation.

Take the earliest column with nonzero **aggregate**
$N_i$, whether or not it is the designated column.
The bounds $1\le |N_i|\le 2^K a_i$ there and the
spacing of windows keep the total slope in the range
$[X^{-.56},X^{-.26}]$ in absolute value, using $k_0=0$
in (5). Thus §4 still gives a power saving on all
nonconstant terms, since even the product cost
$3^{O(B^4)}$ is subpower. The constant term over
all messages is $\exp(o(B^4))$. The positive product
argument gives $o(1)$ mean upper bound after dividing
by the length of the class, for each of the eight
masked real tests. Sum over types, average the residue
classes and use alignment as there. This proves (2)
and hence (3) and the asserted alternatives.

These alternatives compare each admissible change to
the intact trial. Two different masks may have identical
subtotals. In particular the difference of two adaptive
masks need not meet (9).

## 11. A linearly large family with distinct subset sums

At every chosen input in §10 we may require a set of
$\ge \kappa m$ marked coordinates from §1 on which the
integers $\varphi(a_i/d)$ have distinct binary subset
sums, with $\kappa>0$ fixed. The indices here range
over all nontrivial divisors of $b_i$, including those
above the cutoff of §10. Equivalently these integers
form a dissociated set, meaning that no nonzero
relation with coefficients $0,\pm1$ vanishes.
We prove the necessary supply.

Write $q_1<\dots<q_l$ for the primes of an integer $n$
in $(P,Z]$, using §10. Start with the single number
one. At each successive prime $q_j$, append to the
current list its copy multiplied by $q_j-1$. Retain
the first
$$
      t_j=\min(2t_{j-1},\lfloor \epsilon\ln q_j\rfloor),
             \qquad t_0=1,\qquad \epsilon=1/10
$$
entries. These are indexed by distinct divisors $r$
of $q_1\cdots q_j$ and have values $\varphi(r)$.

The construction fails to be dissociated at some stage
only on a set of $f$-weighted mass $o(R)$ on the full
interval. Indeed consider the first failed prime $q$
in a dyad $(Y,2Y]$, $Y\ge P$. With $d$ the product
of the previous primes, their list is fixed, and has
length at most $\epsilon\ln(2Y)$ for large $X$.
A nonzero relation in the enlarged list has the form
$C+(q-1)D=0$, where $D\ne0$ by dissociation before this
step. Each of at most $3^{2\epsilon\ln(2Y)}$ assignments
of coefficients determines at most one $q$. By (6)
the mass on $dq\mid n$ is $O(R c^{\omega(d)+1}/(dY))$.
The sum of $c^{\omega(d)}/d$ over squarefree $d$ with
primes in $(P,2Y]$ is $O((\ln(2Y)/\ln P)^c)$.
Thus the dyadic sum is $o(R)$ since
$2\epsilon\ln3<1$. This exclusion transfers to the
short intervals by averaging.

To bound $t_l$ from below write
$$
 Y_j=Z^{2^{-j}},\qquad
 M_j(n)=\#\{p\mid n:Y_j<p\le Z\}
$$
where $Y_j$ is defined for all $j\ge0$ and the counts
are used when $Y_j\ge P$. We claim we may
require for one sufficiently large **fixed** $L_0$
$$
                         M_j(n)\ge j-L_0
                         \qquad\text{for every such }j.        \tag{10}
$$
Choose a small fixed $\theta>0$ with $ce^{-\theta}>1$
and $a=c(1-e^{-\theta})\ln2-\theta>0$.
The positive divisor expansion of $f(n)e^{-\theta M_j(n)}$
and Mertens give
$$
  \mathbb E_n f(n)e^{-\theta M_j(n)}
        \ll R\exp(-j c(1-e^{-\theta})\ln2).
$$
For each fixed $j$ the same upper bound, up to $o(R)$,
holds in almost every window by Mangerel as in §8,
since all prime weights remain between one and two
and the variance factor has only decreased. Thus the
mean weight excluded by (10) for $0\le j\le J$, any
fixed $J$, is at most
$$
          C R e^{-\theta L_0}\sum_{j\ge0}e^{-aj}+o(R)
$$
in almost every window, for some $C$ independent of
$J,L_0$. Choose $L_0$ so the first term is below
$\xi R/4$. For the remaining $j>J$ the global bound
gives total excluded mean $O(R e^{-aJ})$.
By Markov the proportion of windows where this costs
more than $\xi R/4$ has upper limit $O_\xi(e^{-aJ})$.
Letting $J$ tend to infinity proves the claim, with
positive weight left in almost every window.

For each $q_s$ choose $j$ with $Y_{j+1}<q_s\le Y_j$.
Then $l-s\ge M_j(n)$, and
$$
       2^{l-s}\lfloor\epsilon\ln q_s\rfloor
               \ge 2^{-L_0-2}\epsilon\eta\ln X .
$$
Also $2^l=m^{\gamma+o(1)}$ by the revised test 2,
hence $2^l/m\to\infty$. The recurrence for $t_l$
gives $t_l\gg m$ since its value is the minimum of
$2^l$ and the displayed quantities over $s$.

At a genuine input $n=z_i$ take the literal indices
$d=b_i/r$ from this final list, discarding $d=1$ if
present. Test 1 gives
$$
           \varphi(a_i/d)=\varphi(a_i/b_i)\varphi(r).
$$
Thus at least $\kappa m$ terms as claimed survive.
All tests and choices used in this construction depend
only on the selected cofactor.

## 12. Simultaneous fixed masks classified by the four subtotals

Use the supply of §§10–11 with sufficiently small fixed
$\delta>0$. On almost every trajectory, (1) holds for
**every pair of masks** on the full $m^{\gamma+o(1)}$
terms per column of §1 whose four subtotals (8) differ
in at least one coordinate. No restriction (9) is needed.
Thus at most one class of masks, specified by the four
subtotals, can fail to have gain above $.3331$ at both
references. Distinct masks within such a class have
identical contributions from the giant terms. Other
terms at the four sites contribute uniformly $o(1)$
as in §1.

In particular one may vary **at least $\kappa m$ independent
binary choices in every column**, while keeping any common
mask on the rest. There is then at most one exceptional
choice on that family. Even among *all* binary masks,
the fraction exceptional is at most $2^{-4\kappa m}$,
since fixing every coordinate outside the four
dissociated families gives at most one choice realizing a
prescribed vector of subtotals. The empty mask is the
only one with all four subtotals zero, so if the intact
gain tends to zero at either reference, **every nonempty
binary mask** on the giant terms has both gains above
$.666$.

For the proof, by compactness and [Haar Cap (1)](paired-intact-haar-cap.md)
there exist a fixed integer $H_*$ and fixed $0<\zeta<1/2$
with the following property. A probability law on pairs
of angles gives cosine sum at most $1.003605$ if
its first $H_*$ nonzero positive harmonics of the difference
have magnitude $\le\zeta$ and it is within $\zeta$ of its
simultaneous doubling image in bounded Lipschitz distance.
Otherwise a sequence with bounds $H_*\to\infty$ and
$\zeta\to0$ would have a weak limit invariant under
simultaneous doubling, with Haar difference and cosine
sum at least $1.003605$, contradicting that result.

Fix a tuple and cofactor line in §5. For any difference
of the two masks, the part of the difference turn from
giant terms is specified by a vector
$$
      (C_i)_{i=1}^4,\qquad |C_i|\le a_i,
$$
by taking (8) on the signed difference. It suffices to
control the at most $X^{4\delta+o(1)}$ nonzero integer
vectors in this box. For each use the product over $K$
as in §5, including the reference rotations and any
harmonic through $H_*$. The earlier slope bounds use
only the magnitude bound and that some $C_i$ is a
nonzero integer, since all advances have the same vector.
Thus, for each of the four additional constant rotations
$1,-1,\mathrm i,-\mathrm i$, this product still has
integral at most $m^{O(1)}$ after summing the cofactor
lines for any one assignment of vectors to them.

If the tested complex harmonic has magnitude above
$\zeta$, one of the rotations has real average above
$\zeta/2$. The corresponding product with
$\lambda=\zeta/6$ is then at least
$\exp(\zeta^2K/20)$ by $\ln(1+u)\ge u-u^2$.
Take $\delta$ so small that
$$
                4\delta\ln2<.01\zeta^2/20 .
$$
Summing over all the vector choices, including the
fixed number of tests and references, the exceptional
probability is $o(1)$ at every anchor. Rows failing
the omission or mean chord estimate of §5 still have
probability $o(1)$, independently of the vector.
On the remaining rows the bounded Lipschitz distance
for each empirical pair is $o(1)$ by the mean chord
estimate and the endpoint loss $O(1/K)$. Apply the
compactness bound to the giant terms alone in the
changes, then allow the optional small terms. This
proves the asserted simultaneous bound. As in §5,
the pairwise inequality survives averaging all the
rows at a typical anchor if the two vectors differ
on every successful row.

## 13. All masks under one cofactor cutoff, up to the maximal exponent

We give a second construction. It increases the range
of exponents and removes (9) altogether. It uses smaller
cofactors, so we cannot have linearly many dissociated
terms per site in this version. Indeed their subset sums
are integers in $[0,a_i]$ after removing $p_i-1$.

Take constants
$$
  1<c<\mathrm e,\qquad \gamma=c\ln2,\qquad
  I(c)=c\ln c-c+1,\qquad I(c)<\beta<1 .
$$
Use the windows of §1 of length $R=\lceil m^\beta\rceil$.
Put $w=\lfloor m/B^7\rfloor$. We show the following
simultaneous results on the same supply of mass $1-o(1)$.

* Select one physical input $z_i=a_i p_i$ in each window
  with $2^w\le a_i\le 2^{2w}$ and $p_i$ prime. Use test 1
  and require $|\omega(b_i)-cB|\le B^{3/4}$.
  Shared prime factors are allowed.
* All $m^{\gamma+o(1)}$ terms per column of §1 are now
  available, with any eligible choice of the four inputs
  fixed through the block. All fixed masks with distinct
  four-subtotal vectors satisfy (1).
* For adaptive masks use the record of §10. The only
  requirement on any signed mask is that its subtotal
  vector be nonzero. Thus (2), (3) and the two adaptive
  alternatives hold for **every nonempty binary deletion**
  among these terms. At all but $o(X)$ individual starts
  two adaptive masks that have different subtotal vectors
  at every successful row cannot both have gain at most
  $.1983$ at some reference each.

Given supply, the fixed assertion follows from §5 since
now the number of vectors in §12 is $\exp(O(w))=\exp(o(K))$,
so every fixed nonzero harmonic can be controlled to
$o(1)$. The adaptive assertions follow from §10 since
$1\ge a_i 2^{-R_0}$, applying §6 also to differences
of masks for the last comparison.

The exponent approaches the highest possible for any
one physical site. Indeed over the consecutive scan at
each fixed row the chance that **any** of $4m$ remote
inputs has more than $(\mathrm e+\epsilon)B$ distinct
prime factors is $o(1)$ for any fixed $\epsilon>0$.
Expand $\mathrm e^{\omega(z)}$ as in §8 to bound its
mean by $O(m^{\mathrm e-1})$ and use Markov and the
union bound. If $\Omega_{>P}(z)-\omega_{>P}(z)\ge 3$,
then either $p^4\mid z$ for some $p>P$, or $p^2q^2\mid z$
for two different $p,q>P$. The union over the $4m$ sites
costs $O(m/P^2)=o(1)$. Since the complementary divisor
uses only primes above $P$, the number of terms at
each input is at most $2^{\Omega_{>P}(z)}$.
Thus no larger fixed exponent than $\mathrm e\ln 2$
can occur on a positive fraction of these trials.

### The short-window estimate

We adapt [Many Density §§3–7](paired-intact-many-density.md).
Use its $A=\ln X$, $\mathcal L,D_0,\delta_0$, and
the prime weight $W(p)$ with the present $w$.
Denote its $\alpha$ before the following modification
by $\alpha_0\asymp w/(mB)$. Add an extra set of primes
$$
        \mathcal P=\{p:e^{B^2}<p\le \exp(w/B^2)\},
        \quad \lambda=\sum_{p\in\mathcal P}1/p=B+O(\ln B).
$$
Let $k_*=\lfloor c\lambda\rfloor$,
$J=2\lceil50B\rceil$ and define the nonnegative weight
$$
   F(v)=\sum_{j=0}^J (-1)^j\binom{k_*+j}{k_*}\binom v{k_*+j}.
$$
It is one at $v=k_*$ and zero at all other
$v\le k_*+J$. At larger $v$ it equals
$\binom v{k_*}\binom{v-k_*-1}J\le3^v$ by the
partial alternating binomial identity.

For $v$ the number of independent hits at $\mathcal P$
with hit probabilities $1/p$, let $\mu=\mathbb E F(v)$.
Then
$$
   \mu\sim e^{-\lambda}\lambda^{k_*}/k_*!
        =m^{-I(c)+o(1)},\qquad
   \mathbb E F(v)^2\ll\mu .                                    \tag{11}
$$
The same estimates hold if the hit probabilities are
$1/p+O(1/p^2)$. Indeed the probability of no hit is
$(1+o(1))e^{-\lambda}$. The sum of the odds is
$\lambda+O(e^{-B^2})$, and the elementary symmetric
function of order $k_*$ in the odds is asymptotic to
$\lambda^{k_*}/k_*!$ by excluding repeated indices
in the power expansion. The relative cost of those
indices is $O(k_*^2 e^{-B^2}/\lambda)$. Finally the
tail of the second moment costs at most
$\sum_{v\ge J}(9(\lambda+o(1)))^v/v!\ll m^{-100}$.
This proves (11) by Stirling.

Use
$$
            \alpha=\alpha_0\mu,\qquad \tau=R\alpha
                                      =m^{\beta-I(c)+o(1)}
$$
in defining the auxiliary bands of Many Density §3.
They are disjoint from $\mathcal P$ since the largest
log endpoint there is $B^{1+o(1)}$. Multiply the
cofactor weight $f(a)$ there by $F(v(a))$ where
$v(a)$ counts distinct prime factors of $a$ in
$\mathcal P$. Use this new weight in $c_n$.
All estimates (3)–(6) of Many Density hold with the
new $\alpha$ and the following one change to its (3).
Replace $w\delta_0$ there by $w\delta_0\mu$.
The implicit constants may depend on $c,\beta$.

Here are details justifying the use of those estimates.

* In the cofactor moment calculation the extra factor
  remains $F(v(a))$ also in $f_i$ and in $g$ since every
  extracted prime lies outside $\mathcal P$. In the
  normalized Euler model the prime indicators in
  $\mathcal P$ are independent of the band and exclusion
  conditions. Their probabilities are $1/p+O(1/p^2)$,
  so (11) supplies the required factor $\mu$ in both
  moments. This proves the modified (3) there.
* The first estimate of (4) there uses this second
  moment once. The shifted bound uses the first moment
  separately at the two cofactors, thus retaining $\mu^2$.
  The rounding errors remain negligible since on the
  cofactor support $F(v(a))\le3^{\omega(a)}=X^{o(1)}$.
  This proves (4) and hence (5) there.
* The band extraction in §5 there remains exact. All
  the conditions used in the high-frequency argument
  persist. In particular $\tau\to\infty$, the first
  band has upper endpoint at most $\tau=R\alpha$,
  $\ln\tau\asymp B$ and the sum of the band log
  endpoints is $B^{1+o(1)}=o(w)$. Thus the first small
  band and the preceding large-value calculation use
  precisely the modified (5) with the new $\alpha$.
  In §6 there the giant weights are unchanged and the
  cofactor reciprocal sum still costs $O(w)$ by the
  modified (3). The exceptional-set error
  $O_C(A^{-C})$ is negligible for $C$ sufficiently
  large since $\alpha=m^{-I(c)+o(1)}$. This proves
  (6) of Many Density.

At low frequencies in §7 there the remaining multiplier
$d$ also carries the factor $F(v(d))$. Expand it before
the small-prime exclusions. Its exact divisor expansion
uses squarefree divisors $r\mid d$ supported on $\mathcal P$
with at most $k_*+J$ prime factors, and coefficients
$(-1)^{\omega(r)-k_*}\binom{\omega(r)}{k_*}$.
In particular $r\le\exp(O(w/B))$ and the absolute sum
of all coefficients is $\exp(o(w))$.
The case $\omega(r)<k_*$ has coefficient zero.
These divisors are coprime to $D_0$.
After imposing $r\mid d$, the reciprocal-weighted
integral comparison in §7 there has the extra factor
$1/r$ and the length is still at least $2^{w-o(w)}$.
The same small-prime expansion therefore gives error
exponentially small in $w$, even summing the absolute
cost of the extra expansion. The main factor from the
sum of coefficients divided by $r$ is **exactly** $\mu$
by independent residues. This proves the required
low-frequency formula with the new $\alpha$.
The Plancherel argument of that section now gives total
weight at least $R\alpha/2$ in all but $o(X)$ windows.

### Removing the exceptional cofactors

The support of the prime weight already gives
$2^w\le a\le2^{2w}$. Call such an $a$ bad if it is
divisible by $p^2$ for a prime $p>P$, if $p_*\mid a$,
if $v(a)>k_*+J$, or if the number of distinct prime factors
above $P$ outside $\mathcal P$ exceeds $B^{3/4}/2$.
Then
$$
             \sum_{a\le e^{4w},\,a\ {\rm bad}}1/a
                      \ll w/m=o(w\delta_0\mu).
$$
Indeed in the unrestricted harmonic Euler model through
$e^{4w}$ the square and $p_*$ tests cost $O(1/m)$ by
summing reciprocals. The upper tail of $v$ costs
$O(m^{-100})$ by the binomial bound in (11).
The remaining primes above $P$ outside $\mathcal P$
have total reciprocal sum $O(\ln B)$, so the last test
costs $o(m^{-100})$ by the factorial moment bound.
The last comparison uses $I(c)<1$.

Cauchy and the second moment in the modified (3)
of Many Density show the sum with our cofactor weight
on these bad $a$ is $o(w\delta_0\mu)$.
There are $O(X/(am))$ prime choices per such cofactor.
Thus the bad contribution to the global mean of $c_n$
is $o(\alpha)$, and by averaging it is below
$\alpha/4$ in mean on almost every window. The remaining
positive weights force $v(a)=k_*$ and meet the required
count bound since $|k_*-cB|=O(\ln B)$.
This proves supply in each translated window as in §2
and completes the construction.

## 14. Combining the linear family and the maximal exponent

The linearly many independent choices of §11 can in fact
coexist with the full range $1/\ln2<c<\mathrm e$ in §13.
In this variant use $w=\lfloor\sigma m\rfloor$ for a
sufficiently small fixed $0<\sigma<10^{-5}$. Keep the
window length $R$, the test on $\omega(b_i)$ and all
other supply conditions in §13 with this new $w$.
Require also a dissociated family of at least $\kappa m$
terms in each input, with some fixed $\kappa>0$.
Then all the **fixed** conclusions of §12 hold, taking
$3\sigma$ in place of the small parameter $\delta$ there.
For adaptive masks use (9) as in §10, instead of §13's
unrestricted version. We may require the count of marks
with $d\le2^{R_0/2}$ in §10 still to be $m^{\gamma+o(1)}$.
These assertions follow immediately from §§10–12 once
the indicated supply is proved. Here are the details of
the alterations to §13.

### Large-prime requirements on the cofactor

In §13 put $Z=\exp(w/B^2)$ and $Y_j=Z^{2^{-j}}$ for all
$j\ge0$. A set of $k_*$ primes from $\mathcal P$ is good
if its number of primes above $Y_j$ is at least $j-L_0$
for every $j$ with $Y_j\ge e^{B^2}$, for a sufficiently
large fixed integer $L_0$. Replace $F$ in §13 by
$$
  F_*(\mathcal Q)=
    \sum_{\substack{S\subseteq\mathcal Q,\ |S|=k_*\\ S\ {\rm good}}}
    \ \sum_{j=0}^{J}(-1)^j\binom{|\mathcal Q\setminus S|}j
$$
where $\mathcal Q$ is the set of prime factors in
$\mathcal P$. This lies between zero and $F(|\mathcal Q|)$
by the same binomial identity. At $|\mathcal Q|=k_*$
it requires precisely the goodness condition.
It has the same bounds on support and absolute coefficients
for the low-frequency expansion, since a divisor with
$k_*+j$ prime factors receives the common sign $(-1)^j$
times the number of good $k_*$-subsets of its factors.

In the independent model of §13, conditional on exactly
$k_*$ hits their positions are distributed like independent
draws proportional to the odds, conditioned to be distinct.
The latter conditioning costs $1+o(1)$ by (11). A draw
lies above $Y_j$ with probability
$(j\ln2+O(1))/(\lambda+o(1))$ by Mertens. The same
$\theta$ and $a>0$ as in §11 therefore bound the
probability of fewer than $j-L_0$ such draws, after
conditioning, by
$$
       O(1)\exp(-\theta L_0-aj)
$$
since $k_*=\lfloor c\lambda\rfloor$. Hence the good sets
retain at least half the exact-count probability by
taking $L_0$ large enough. Redefine $\mu$ as the mean
of $F_*$ with independent probabilities $1/p$.
It remains comparable to the previous $\mu$, so the
two moment upper bounds of §13 still hold.

Next impose one further prime in each band
$$
       \mathcal T_j=(\exp(U_j),\exp(1.9U_j)],\qquad
       U_j=2^j w/B^2,\quad j=0,\ldots,J_1 ,
$$
stopping at the last $U_j\le w/1024$. Here $J_1=O(\ln B)$.
Use these as additional bands in the cofactor weight of
Many Density §3, giving each prime the reciprocal of its
band's reciprocal prime sum as coefficient. They are
disjoint from each other, $\mathcal P$ and the earlier
bands. The product of the added primes has logarithm
at most $3.8w/1024<w/200$.

### Checking the short-interval argument

The extra bands multiply the Euler-model first moment
in the modified (3) of Many Density by $1+o(1)$,
since the first moment in each band is
$1+O(\exp(-U_j))$. They multiply the second moment
by at most $B^{C_0}$ for an absolute $C_0$.
Each reciprocal prime sum is $\ln(1.9)+o(1)$, and the first
two factorial moments of its prime count are bounded.
This applies to $f$ and all $g$ there, with the
extracted primes still from the original bands only.
Use
$$
                  \alpha=\alpha_0\mu,\qquad
                  \tau=R\alpha/B^{C_0}
$$
in the original band construction. We still have
$\ln\tau\asymp B$. The diagonal term of (4) there
and the term $V\alpha/M$ of (5) there acquire the
same factor $B^{C_0}$, and the shift bound is unchanged.
This gives exactly the same (6), since in the first
small band $Z'\le\tau$ at each dyadic scale $Z'$.
Thus $VB^{C_0}\alpha Z'/X\le VR\alpha^2/X$.
For subsequent small bands the inserted prime powers give
product scales $M\gg X$ as before. The remaining set of
exceptional frequencies has the same bound since only
the original bands enter the frequency tests.

The larger $w$ requires the following further checks in
Many Density §§4–7.

* Every giant dyadic scale is now at least
  $X^{1-2\sigma+o(1)}$ and the representation by such
  a prime is still unique. All cofactor supports in the
  moment bounds are below $e^{4w}$ since the scales of
  the products before separating the giant are
  $X\exp(o(w))$. The rounding error summed over pairs
  of cofactors in (4) there costs at most
  $X^{.03+8\sigma/\ln2+o(1)}$ per shift, negligible.
  The extra coefficients are $X^{o(1)}$ by divisor
  bounds and the number and sizes of the extra bands.
* In §6 there the contribution of prime powers of
  exponent at least two costs
  $X^{-1/2+\sigma+o(1)}$ pointwise. Each retained product
  box has scale between $X^{.999}$ and $O(X)$. Thus the
  longest factor still has scale at least $X^{.24}$,
  and if it has scale at most $X^{.56}$ the remaining
  product still exceeds $X^{.43}$. The kernel and
  derivative bounds and the small-value estimate for
  Dirichlet polynomials in that section apply unchanged.
* In §7 there, remove the additional marked primes before
  the integral comparison and use the expansion of $F_*$
  as in §13 above. The remaining length is at least
  $2^{w-o(w)}\exp(-w/200)$, sufficient for all the
  exponentially small errors. The additional marked
  primes have normalized total reciprocal mass one per
  band, so the main constant remains $\alpha$.

Thus the same weighted short-interval conclusion holds.
To the bad cofactor tests of §13 add a test excluding
$>B^{3/4}/2$ prime factors above $X^{1/B^9}$.
Their reciprocal mass up to $e^{4w}$ is $O(\ln B)$,
so the harmonic cost of this new exclusion is
$o(wm^{-100})$ as there. Also exclude failure of
the dissociation algorithm of §11 on **any subset**
of primes of $a$ above $e^{B^2}$, processing that subset
in increasing order. The same first-failure argument,
with ordinary harmonic weight on $a\le e^{4w}$,
bounds this last harmonic cost by
$$
   \ll w\sum_{Y\ge e^{B^2}\ {\rm dyadic}}
                        Y^{-1+2\epsilon\ln3}\ln(2Y)
                      =o(wm^{-100}).
$$
Here the dyads start at $e^{B^2}$, $\epsilon=1/10$,
and the product $d$ of earlier primes in §11 already
runs over every possible preceding subset. A divisibility
$dq\mid a$ costs $O(w/(dq))$ in harmonic weight.

Consequently the same Cauchy argument removes all bad
cofactors, since the factor $B^{C_0}$ in the second
moment is absorbed by $I(c)<1$ and the fixed power
margin. On surviving positive weights the primes from
$\mathcal P$ meet the goodness condition. The new count
test gives $cB+O(B^{3/4})$ primes above $P$ but at most
$X^{1/B^9}$. All divisors of their product meet the
upper cutoff of §10 by its size estimate.

Finally run the algorithm of §11 on the primes from
$\mathcal P$ followed by one prime from each $\mathcal T_j$.
After the first group the recurrence gives length
$\gg\ln Z=w/B^2$ by the same proof using goodness and
$2^{k_*}=m^{\gamma+o(1)}\gg m$.
At the additional stages the logarithms of the primes
are at least $2^j w/B^2$. Thus the recurrence gives
final length $\gg 2^{J_1}w/B^2\gg w\gg m$.
This supplies the required dissociated family after
removing at most one index as in §11.

## 15. An endpoint estimate up to powers of $\ln m$

One can make the exponents in §§13–14 explicit up to
logarithmic losses. In either construction take
$$
    R=\lceil m/B\rceil,\qquad
    k_*=\lfloor\mathrm e B-32\ln B\rfloor .
$$
Use the count test
$|\omega(b_i)-k_*|\le B^{3/4}$ together with
$\omega(b_i)\ge k_*$. Then each selected site has at least
$$
               \frac{m^{\mathrm e\ln2}}{3B^{32\ln2}}
$$
giant-prime terms. The fixed conclusions of those sections
and their respective adaptive versions persist. The count
test for the upper cutoff of §10 in the second construction
can remain $m^{\mathrm e\ln2+o(1)}$.

To verify the parameters, the two values of
$\lambda$ are $B-D\ln B+O(1)$ with $D=11$ in §13 and
$D=4$ in §14. By Stirling and the estimates in (11),
$$
      \mu\asymp m^{-1} B^{32-D(\mathrm e-1)-1/2}.
$$
Indeed the exponent $-x+y+y\ln(x/y)$ has derivatives
$\mathrm e-1,-1$ at $(x,y)=(B,\mathrm e B)$.
The quadratic error is $O((\ln B)^2/B)$.
The good-set argument in §14 still holds with any
fixed $c$ strictly between $1/\ln2$ and $\mathrm e$
as a lower bound for $k_*/\lambda$.
There one may take $C_0=5$ for the extra band moments,
since each normalized second moment is at most
$1+1/\ln(1.9)+o(1)<3$ and there are at most
$2(\ln B)/\ln2+O(1)$ bands. Thus the factor $B^{C_0}$
is absorbed in the Cauchy bound for bad cofactors since
in both versions $B^{C_0}/m=o(\delta_0\mu)$, using
$C_0=0$ for §13.

Now $\alpha_0\asymp B^{-8}$ in §13 and
$\alpha_0\asymp B^{-1}$ in §14. Hence
$\tau=R\alpha_0\mu/B^{C_0}\to\infty$ in both cases.
Here $\ln\tau\asymp\ln B$ in place of $\asymp B$.
The band argument of Many Density §§3–5 requires only
$\tau\to\infty$ for the lower growth rate. More explicitly,
the first log endpoint still tends to infinity, the
stopping rule still gives a sum of log endpoints at
most $B^{1+o(1)}$, and the comparisons with the first
band use only its bound by $\tau$. The proof is otherwise
unchanged. In particular the last count in the surviving
cofactors is at least $k_*$ from the selected primes
in $\mathcal P$, so the claimed lower bound follows.

For comparison the upper argument of §13 can use
$$
      \mathbb E\,\exp(\omega_{>P}(z))\ll(m/B)^{\mathrm e-1}
$$
by Mertens. Thus with probability $1-o(1)$ on the scan
none of the $4m$ inputs has more than $\mathrm e B-\ln B$
distinct prime divisors above $P$, by the union bound
$O(B^{2-\mathrm e})$. Including the possible two extra
factors with multiplicity, the maximum number of literal
terms per site is then at most
$4m^{\mathrm e\ln2}/B^{\ln2}$.
