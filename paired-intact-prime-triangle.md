# A triangular test using the true smaller totients

Use the original odd pairing at frequency one and the notation
of [Unmarked Profile §1](paired-intact-unmarked-profile.md#1-statement)
at the first integer scale $X$ of any sufficiently late cell.
In particular $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$,
$P=m/10$, $\Pi=\prod_{p\le P}p$, $h_0=2\Pi$, and $I_*$
is the middle half of the strict interior of the scan.
Products indexed by primes are over primes only.
The quantile $D_\delta$ there is bounded by the corresponding
quantile of the summed positive parts of the smaller of
the two signed gains.

We give **lower bounds on these original gains** from errors
of an explicit arithmetic predictor. Only the predictor uses
a larger sieve. It reads finite proper-divisor sums at nearby
addresses with the entire target input omitted.

* For $\asymp X/m$ odd targets $d$ we use only totients at
  odd indices below $.79d$ and their power-of-two multiples.
  The number of wrong predictions of $\varphi(d)$ is
  $O(D_\delta)$, even without local factor queries at $d$.
* For a hidden prime $X^{.55}\le p\le X^{.60}$ we can use
  numerical readings made with **no multiples of $p$** and
  no totients at $m^\gamma$-smooth indices, for a fixed
  $\gamma>0$. The sum of $1/p$ over errors is $O(D_\delta/X)$.
  In particular one error costs $\gg X^{.40}$.
* Eight reading lists per prime suffice on average. On bins
  of relative width $X^{-.21}$ these can erase all multiples
  of all primes in the bin, simultaneously.

The addresses still depend on the hidden prime. We do not
prove that any prediction must fail.

Set $Z=.65m$ and take any prime $q$ in
$[.510m,.511m]$. Such primes exist for all sufficiently
large $m$ by the prime number theorem. Write
$$
 \mathcal P=\prod_{p\le Z,\ p\ne q} p,\qquad
 V(n)=\sum_{\substack{1<e<n,\ e\mid n\\(n/e,\mathcal P)=1}}\varphi(e),
 \qquad \mathcal D=\{d\text{ odd}: qd\in I_*\}.
$$
There are $\asymp X/m$ targets $d\in\mathcal D$.
For each, hide the **whole physical input** at $qd$.
Calculate the checking value by multiplicativity,
$$
 W_d=qd\prod_{\substack{p\mid d\\p\mid\mathcal P}}(1-1/p)
      -\mathbf1_{(d,\mathcal P)=1}-(q-1+\mathbf1_{q\mid d})\varphi(d).
                                                               \tag{1}
$$
This is $V(qd)$ by [Disjoint §2](paired-disjoint.md).
For prime $d$ it is $d+q-2$.

We first prove
$$
                \#\{d:\widehat W_d\ne W_d\}\ll D_\delta .       \tag{2}
$$
With local factors through $Z$ supplied at $d$, solve (1)
for $\varphi(d)$. Section 4 removes those factor queries.

## 1. The two long directions

Write $T_a f(s)=f(s+a)$, $\Delta_a=T_a-1$, and use $Q$ of Unmarked Profile §1 in
$$
       A_\infty^*(s)=\sum_{j\ge1}2^{-j} V(s+j),
       \qquad H_*=4\mathcal P Q\operatorname{lcm}
                                 (1,\ldots,\lfloor\ln B\rfloor).
$$
For every $A=a h_0,\ J=b H_*,\ C=c H_*$ with
$1\le a\le q,\ 1\le b,c\le m^6$, we have
$$
     \sum_{s\in I_*+[-X^{.94},X^{.94}]}
        \|\Delta_A\Delta_J\Delta_C A_\infty^*(s)\|
                         \ll D_\delta.                         \tag{3}
$$
Use the quantile subfamily of
[Unmarked Profile §2](paired-intact-unmarked-profile.md#2-from-the-two-gains-to-third-differences).
The first two directions are legal in
[Excess (2)](paired-intact-excess.md#1-total-excess-over-one-row)
since $a\le2m^3$, $J/h_0$ is even and
$$
 J/h_0\le X^{.55/\ln2+o(1)}<N,\qquad
 H_*=X^{.65/\ln2+o(1)}<X^{.939}.
$$
As there, $C$ is a bounded signed sum of retained gaps since
$d_0Q\mid H_*$ for bounded $d_0$ and $C=o(X/Y)$ in the
sumset notation. Telescoping inside the strict interior gives
(3) for the original complete column. The change of sieve
is affine along multiples of $\mathcal P$ at every slot
by the proper-divisor identity. It disappears under
$\Delta_J\Delta_C$.

## 2. Avoiding neighboring odd multiples

Set $K=\lfloor .005 m\rfloor$, $T=m+K$.
Partition the $m+2$ low binary positions into consecutive
blocks $[b,b+k)$ of length $k=K$ except possibly the last.
Write $l=b+k$. For each such block the start is
$s=qd-l$, so the hidden address occurs at slot $l\le T$.
A translation of the start outside $[l-T,l-1]\bmod2q$
avoids odd multiples of $q$ in slots $1,\ldots,T$.

Take an even $u=.001m+O(1)$. The complement is an interval
of length $2q-T\ge.015m$ within $[1,2q-1]$. Take the first
multiple $ru$ of $u$ in it. Then $1\le r\le1100$ and
$(r+1)u,(r+2)u$ are still in it. Choose $A,J,C$ in (3)
all congruent to $u\bmod2q$, with multipliers at most $q$.
This is possible since $h_0,H_*$ are even and coprime to $q$.

Form the integer polynomial
$$
    P_b(x,y,z)=(1-x)(1-y)(1-z)
                     \sum_{a_1+a_2+a_3<r} x^{a_1}y^{a_2}z^{a_3}
$$
over nonnegative indices. It has constant term one and
the only other degrees are $r,r+1,r+2$, since through
degree $r-1$ the sum agrees with the reciprocal product.
Use the complete reading
$$
             F_b=P_b(T_A,T_J,T_C)A_\infty^* .
$$
Its shifts are $o(X^{.94})$. Expanding the sum before
multiplying and using (3) gives
$$
      \sum_{t\in I_*+[-2m,2m]}\|F_b(t)\|\ll D_\delta.          \tag{4}
$$

Multiplying the polynomial out
shows that the length-$T$ finite version of $F_b(s)$ contains
the hidden address exactly once. The untranslated term has
only one odd multiple of $q$ since $T<2q$, and all nonconstant
terms avoid every odd multiple of $q$ by their total degrees.
Let $G_{d,b}$ be this finite version with $2^{-l}W_d$
removed. To compute it skip the corresponding slot entirely.
By the uniform tail estimate in Disjoint §2,
$$
            F_b(s)=G_{d,b}+2^{-l}W_d+O(2^{-K}/B).              \tag{5}
$$
Indeed $V\le V_P$ and the polynomial coefficient sum
in absolute value is bounded independently of the scale.

Every retained input $n$ satisfies $n=qd+O(X^{.94})$.
A complementary divisor $n/e$ is either greater than $Z$
or equals $q$, since $q^2>Z$. In the first case
$e\le(.511/.65+o(1))d<.79d$. In the second case $n/q$
is even and its odd part is at most $(.5+o(1))d$.
Only the stated smaller odd entries of the table are needed.

## 3. Full words and binary transitions

For each target start at the lowest block. Given the
previously predicted residue $w\bmod 2^b$ in $[0,2^b)$,
predict the next block of $W_d$ by
$$
         -\operatorname{nint}(2^k G_{d,b}+w/2^b)
                                           \pmod{2^k}.
$$
Use $\operatorname{nint}(x)=\lfloor x+1/2\rfloor$.
The concatenated result is $\widehat W_d$. Since
$0\le W_d<4X<2^{m+2}$ this recovers the full integer
unless some block has nonzero
$$
    E_{d,b}=\operatorname{nint}(2^k G_{d,b}+W_d/2^b)
                                     \pmod{2^k}.
$$
Indeed when all earlier blocks are correct, the predicted
block differs from the correct one by $-E_{d,b}$.
Write $\mathrm{var}(E)$ for the number of changes in
the $k$ bits of $E$, in increasing order with a zero
placed before the first bit. We prove
$$
        \sum_{d\in\mathcal D}\sum_b\mathrm{var}(E_{d,b})
                                     \ll D_\delta.              \tag{6}
$$
As the variation is positive for every nonzero word,
this proves (2) as well.

By (5), $\|F_b(s)-E_{d,b}/2^k\|\le(.5+o(1))2^{-k}$.
Every change at bit $i$ of $E=E_{d,b}$ implies
$\|E/2^{i+1}\|\ge1/4$ including at bit zero. The total
cost of replacing $E/2^k$ by $F_b(s)$ in
$\sum_{j<k}\|2^j E/2^k\|$ is $O(1)$. Moreover if
$E\ne0$, then $\|F_b(s)\|\ge .4\cdot2^{-k}$, so
some $0\le j<k$ has $\|2^jF_b(s)\|\ge .19$ by ordinary
doubling without wrap until this threshold is reached.
Thus the $O(1)$ loss can be absorbed, with nothing to
pay for $E=0$. Since all the coefficients in $P_b$ are
integers, $2^jF_b(s)\equiv F_b(s+j)\bmod1$. Consequently
$$
          \mathrm{var}(E_{d,b})\ll
                 \sum_{j<k}\|F_b(qd-b-k+j)\|.
$$
For each block these intervals are disjoint over odd $d$
by $k<2q$. Apply (4) and sum over the boundedly many
blocks to obtain (6).

## 4. Recovery with no local factor queries

Take thirteen primes $q$ in a sufficiently short fixed
subinterval of $[.510m,.511m]$ so the common odd target
set $\mathcal D_0$ has size $\asymp X/m$. Such primes
exist by the prime number theorem. Give the decoder only
the primes and thirteen predicted integers from §3.

Write $U=d\prod_{p\le Z,\ p\mid d}(1-1/p)$, $V_0=\varphi(d)$
and $\chi=\mathbf1_{p\nmid d\ \forall p\le Z}$. Then (1) is
$$
 q(U-V_0)+V_0-\chi\quad(q\nmid d),\qquad
 q(U-V_0)+qU/(q-1)\quad(q\mid d),                               \tag{7}
$$
except for an extra $-1$ in the second expression if $q$
is the only prime through $Z$ dividing $d$. This exception
occurs at most once.

Search for integers $1\le U,V_0\le4X$, $V_0$ even, and
$\chi=0$ or $1$ giving either expression at twelve or
more sites. Return $U,V_0$ if found. Any two putative
solutions agree on at least eleven sites, with at least
three of the same pair of expression types. A mixed pair
is impossible there since multiplication by $q-1$ gives
a polynomial identity of degree at most two, with nonzero
value $U$ on the rational side at $q=1$. Two affine
expressions determine $U-V_0,V_0-\chi$ and thus $U,V_0$
by evenness. Two rational ones determine $U-V_0,U$.
This proves uniqueness. By (2) only $O(D_\delta)$ targets
can have any wrong input to this decoder.

## 5. The cost of a false proposed integer

For any integer $W$, let $C_d(W)$ be the cost in (6) at
$d$, replacing $W_d$ by $W$ in the definition of all
the words $E_{d,b}$. For any two proposals,
$$
 \operatorname{var}_{m+2}((W-W')\bmod 2^{m+2})
             \ll C_d(W)+C_d(W')+1 ,                           \tag{8}
$$
with the same convention on binary transitions as before.
Indeed put $L_j(u)=\sum_{i=1}^j\|u/2^i\|$ for integers $u$.
Then $\operatorname{var}_j(u\bmod2^j)\le4 L_j(u)$ by the
proof of (6), while $L_j(u)\le\operatorname{var}_j(u\bmod2^j)$.
For the latter express the binary word as a signed sum of
powers of two at its changes, modulo $2^j$, and use the
triangle inequality. On each block $[b,b+k)$ the two rounded
words differ from $(W-W')/2^b$ modulo $2^k$ by at most
one. Summing the dyadic distances on this block therefore
costs at most their two variations plus one. The number
of blocks is bounded, giving (8).

## 6. Predicting a prime without any of its multiples

There is a stronger use of (8) with just **one** fixed $q$
as in §1. Partition $[X^{.55},X^{.60}]$ into consecutive
multiplicative bins $[P_0,(1+\eta)P_0)$ for sufficiently
small fixed $\eta>0$, truncating the last bin if necessary.
For each prime $p$ in a bin gather the following data. The
decoder is told the bin, the trial parameters and a list of
auxiliary integers $a$. Its only other data are numerical
readings $G_{pa,b}$ for the blocks of §§2–3 with the hidden
input $qpa$ omitted. It is told neither the absolute addresses
nor any residues of $p$. Even these readings can be made using
**no multiple of $p$** whatsoever as detailed below.

There is a deterministic decoder with
$$
             \boxed{\displaystyle
        \sum_{\substack{X^{.55}\le p\le X^{.60}\\
                         p\ {\rm prime},\ \widehat p\ne p}}
                    \frac1p \ll D_\delta/X .}                 \tag{9}
$$
The full sum of reciprocal primes here is
$\ln(.60/.55)+o(1)$. In particular one wrong prediction
forces $D_\delta\gg X^{.40}$.
The estimate even survives arbitrary changes to a sufficiently
small fixed proportion of the reading lists per prime.

### Common choices in a bin

Take $Y=X/(mP_0)$. There is an interval of $a\asymp Y$
of length $\gg Y$ on which $qpa\in I_*$ for **every**
$p$ in the bin. This follows from $|I_*|\asymp X$ and
$\eta$ sufficiently small. Restrict to odd
$a=c\ell$ with $\ell$ prime in $[Y^{.94},Y^{.96}]$.
There are $\asymp Y$ such $a$ by summing over $\ell$
using Mertens, counting odd multiples. The representation
is unique. In particular $c\ll Y^{.06}$ and $a<p$.
The same set $\mathcal A$ is used throughout the bin.

Write $f(c)=\prod_{v\mid c,\ v\mid\mathcal P,\ v\text{ prime}}
(1-1/v)$ and $\chi(c)=\mathbf1_{(c,\mathcal P)=1}$.
At $d=pa$, by (1) the checking integer is
$$
 W_a(p)=p L_a + (q-1+\mathbf1_{q\mid a})\varphi(a)-\chi(a),
 \quad
 L_a=q a f(a)-(q-1+\mathbf1_{q\mid a})\varphi(a).
$$
This formula is used with any integer candidate for $p$
in the bin. All its coefficients can be supplied with $a$.
With $a=c\ell$,
$$
         L_a=\ell L_c+(q-1+\mathbf1_{q\mid c})\varphi(c).
$$
Here $L_c$ is a strictly positive integer, because
$c f(c)\ge\varphi(c)$ and the inequality is strict if
$q\mid c$. Thus every $L_a$ has at most $O(Y^{.06})$
preimages by fixing $c$.

### Removing all other multiples

Take $J=C$ in §1. In each block $b$ replace the chosen
$J$ by $J+v q H_*$, and $C$ by the same value, for
$v=0,\ldots,m^4-1$. This change preserves every congruence
in §2. This remains within the multiplier bound $m^6$ in (3),
so (3)–(6) still hold uniformly. Take the same $v$ for all
blocks. A reading list
is the vector of all block readings at a given $(a,v)$.
Write $C_{d,v}$ for its cost from §5 before any changes
of the readings.

Exclude, before taking any readings, a $v$ if for some
block a retained physical address would be divisible by $p$.
Supply arbitrary values on those lists, without revealing
the exclusions to the decoder. This discards $O(m)$
values of $v$ per prime. Indeed, offsets relative to $qpa$
are of the form
$$
        u_1 A+(u_2+u_3)(J+v q H_*)+j-l
$$
for bounded nonnegative $u_i$, $j\le T$ and the parameters
of that block, excluding the hidden address. When
$u_2+u_3=0$ the offset is nonzero of size $o(p)$ since
$A=X^{.1/\ln2+o(1)}$. Otherwise its coefficient of $v$
is coprime to $p$ by the factors of $H_*$ and $p>q$,
so at most one $v$ is excluded per pattern and slot.
There are $O(m)$ patterns including the slots. Thus no
address used for a measurement, nor any divisor queried
there, is a multiple of $p$.

### Decoding and charging the mistakes

Minimize over the integers $p'$ in the stated bin the
average cost $C_{pa,v}(W_a(p'))$ **computed from the
supplied lists**, using every $(a,v)$ and arbitrary tie
breaking. The notation $pa$ indicates the source of the
list and is not used in computing its cost.
If $p'\ne p$, the difference in checking integers
is $(p'-p)L_a$. The residues of these differences modulo
$2^{m+2}$ have multiplicity $O(Y^{.06})$ over $a$.
Indeed $0<L_a\le qa$, and $|p'-p|qa<4X$
with a common sign. Thus reduction modulo $2^{m+2}$
cannot identify distinct such products.

There are at most $2^{.1m}$ words of $m+2$ bits with
fewer than $.01m$ transitions, by the binomial bound.
Since $Y^{.94}\gg 2^{.2m}$, for any one false $p'$,
all but $o(Y)$ of the products have at least $.01m$
transitions, uniformly in $p'$. On each such $a$,
equation (8) shows the combined cost for $p'$ and $p$
is $\gg m$ at every $v$, even for arbitrarily supplied
readings. Consequently if the minimizer is wrong then
the supplied average cost for the true $p$ is $\gg m$.
Each list costs at most $m+2$, so the original correct
readings before the exclusions must also have average
cost $\gg m$. This still holds after allowing arbitrary
additional changes on a sufficiently small fixed fraction
of the lists.

Average the unaltered costs over $v$. Each wrong prime
therefore costs $\gg mY\gg X/p$ after summation over
its $a$. All targets $d=pa$ are distinct, even across
bins, since $p>X^{.5}$ and $d<X$. Apply (6) at each $v$
and average to obtain (9). Whether the predictor must
give any wrong answer remains unresolved.

## 7. Eight lists and simultaneous erasure of whole bands

For each bin there is a common eight-list experiment, with
$O(m)$ retained physical addresses and $O(m)$ supplied bits
per hidden prime, for which (9) holds. The eight lists can
be selected without inspecting the readings, in the sense
of an **averaged** estimate over explicit admissible choices
below. Some choices therefore work with the same deterministic
bound for the total error. At the original fixed relative
width $\eta$, erase all multiples of $p$ as in §6. At
relative bin width $X^{-.21}$, erase **all multiples of
all the primes of that bin** in every query. Both versions
survive one additional arbitrarily damaged list per prime.

Draw eight independent uniform pairs $(a_i,v_i)$ from
$\mathcal A$ and $0\le v_i<m^4$. Impose the following
conditions on the tuple separately for each bin.

* For every nonzero difference $x$ of two integers in
  the bin, at most two lists have
  $\operatorname{var}_{m+2}(x L_{a_i}\bmod2^{m+2})<.01m$.
  In the narrow version require at most one such list.
  For fixed $x$ each list has probability at most
  $O(2^{.1m}Y^{-.94})\ll X^{-.27}$ by the same count
  as §6. The number of possible $x$ is $O(X^{.60})$,
  or $O(X^{.39})$ in the narrow version. Thus the
  probability of failure is $o(1)$ in either case by
  independence and the union bound.
* No two lists have retained offsets divisible by the
  same prime $p$ of the bin. For fixed $v_i$ there are
  $O(m)$ such primes in total, as all the offsets
  are nonzero, of size $O(X^{.94})$, and independent
  of $a_i$. Each of these primes rules out only $O(m)$
  choices of another $v_j$ as in §6. The probability
  of failure is therefore $O(m^{-2})$.
* In the narrow version, require for every prime $p$
  in the bin that at most one list has no retained
  offset divisible by $p$ but has some retained address
  divisible by another prime $p'$ of the same bin.

For the last condition fix $p,v_i$ and one retained
offset $w$ with $p\nmid w$. If
$$
               qpa+w=(p+x)u,\qquad p+x=p'\ne p,
$$
write $y=qa-u$. Then
$$
          y+\frac wp=\frac{xu}p,\qquad xu=py+w\ne0 .
$$
Here $|x|\ll p X^{-.21}$, $u\ll X/p$, so $y$
lies in an interval of length $O((X/p)X^{-.21})$.
For each $y$, the number of $x$ is at most twice the
divisor count of $|py+w|=O(X)$, hence $X^{o(1)}$
by the elementary divisor bound. Each $x$ then fixes
$u$ and $a$. With $O(m)$ offsets and $\gg X/(mp)$
choices of $a$ this gives probability
$X^{-.21+o(1)}$ for a fixed $p$ and one list, uniformly
in $v_i$. A union bound over pairs of lists and
$O(X^{.39})$ primes gives $o(1)$ as required.

Condition the draws in each bin on these events, which
have joint probability $1-o(1)$ uniformly. These are
checks of geometry and the public multipliers only,
using no values of the physical table. Whenever a list
would require a forbidden multiple, give arbitrary
readings for that entire list instead, without identifying
it to the decoder. Thus at most one list is missing
in the wide version and two in the narrow one. Permit
one more arbitrary change in each case. Each full list
consists of a bounded number of dyadic values $G_{pa,b}$
modulo one, each with at most $T$ bits.

Choose the integer candidate $p'$ minimizing the sum of
the smallest six supplied list costs in the wide version,
or the smallest five in the narrow version, breaking
ties arbitrarily. The true candidate has score at most
the sum of the eight original true costs. For a wrong
winner, among its selected lists at least one has both
unaltered readings and at least $.01m$ transitions for
the word $(p'-p)L_a$, since $6-2-2>0$ and $5-3-1>0$.
By (8) the sum of the eight original true costs must
then be $\gg m$. This assertion is simultaneous for all
allowed damage patterns.

The expected weighted sum of wrong predictions, even
taking the worst allowed damage at every prime, is
therefore at most
$$
 \ll\sum_{\text{bins}}\sum_{p\ \text{in bin}}
       \frac1{mpY}\sum_{a\in\mathcal A}
          \mathbb E_v C_{pa,v}(W_a(p))
 \ll D_\delta/X .
$$
Here $p$ ranges over primes, and the expectation on the
right is **unconditioned**, since conditioning a nonnegative
upper bound on the admissibility event costs a factor at
most two per bin. Use $mpY\asymp X$, uniqueness of $d=pa$,
and (6) at every $v$. This proves the asserted version of (9).

## 8. Erasing every smooth entry

In §§6–7 erase also **every summand $\varphi(e)$ for which
all prime factors of $e$ are $\le m^\gamma$**, for some fixed
$\gamma>0$. This includes all odd table indices $\le m^\gamma$,
and all their doubles and higher powers of two. The same
(9) holds with no additive term. No actual values from that
part of the table are needed. The public multipliers in $W_a$
can be calculated directly from $a$ using the elementary prime
product and no table access.

### A common set of possible missing corrections

Let $E=m^\gamma$, $0<\gamma<.01$. A list adds up at most
$C_0m$ occurrences of physical inputs, in a bounded number of
intervals of length $T$. Here $C_0$ is fixed independently of
$\gamma$. At each occurrence $n$ there can be at most one
summand with $E$-smooth index $e$, since $e$ would have to be
the full $E$-smooth part of $n$. Such a hit also requires $n$
to have no prime divisor in $(E,m^{.1}]$.

In any interval of length $T$ there are $O(\gamma m)$ such
integers, with absolute implied constant for each fixed
$\gamma$ and sufficiently large $m$. Indeed use the elementary
Selberg upper square on squarefree $d\le R=m^{.1}$ with
prime divisors in $(E,R]$, as in [Literal Incidence §2](paired-intact-literal-incidence.md).
The count is at most $T/G+O(R^4)$, where $G=\sum_d1/\varphi(d)$.
Here $G\gg1/\gamma$. To see this, restrict the Euler product
to $E<p\le R^{1/4}$. Its mass is $\asymp1/\gamma$ by Mertens,
and the weighted mean of $\ln d$ in this product is
$\sum (\ln p)/p\le(.25+o(1))\ln R$. Markov leaves a fixed
fraction below $R$.

For each translation variant $v$ the vector of missing
corrections, one component per block, belongs to a common
finite set $\mathcal T_v$ of size at most $2^{.01m}$, for
small enough fixed $\gamma$. This set can be calculated
without knowing $p$ or $a$.

* Guess the residue of the common base $qpa$ modulo
  $\prod_{r\le E} r^{1+\lceil\log_r(2m)\rceil}$ over primes.
  This costs $O(E\ln m)=o(m)$ bits. It fixes the capped
  valuations at each occurrence. Where a cap is reached,
  guess the exact valuation up to $m+3$. There is at most
  one such position per prime in each interval, so this
  again costs $o(m)$ bits.
* Guess which occurrences contribute, at most $O(\gamma m)$
  out of $C_0m$. This costs $O(\gamma\ln(1/\gamma)m)+o(m)$
  bits by the binomial bound. The valuation data determine
  each possible index $e$ uniquely. Even the base values
  $\varphi(r)$ for the primes $r\le E$ may be left unspecified
  and guessed as integers in $[0,r]$, at cost $o(m)$ bits.
  Compute all required products by the prime-power formula
  and use the original signs and dyadic weights.

The true removed correction is among the guesses, irrespective
of any inconsistent additional guesses. Taking $\gamma$ small
proves the cardinality bound.

### Testing both the word and the correction

For each candidate use the least cost after adding a member
of $\mathcal T_v$ back to the supplied list. In particular
the true score on undamaged lists is at most the original
cost. We need a version of the separation in §7 which holds
for all choices of two corrections simultaneously.

There is a set of at most $2^{.1m}$ exceptional words of
$m+2$ bits, depending on $v$ only, such that if two integer
candidates $W,W'$ both have cost at most $.001m$ on a
common list after their respective corrections, the word
$(W-W')\bmod2^{m+2}$ is exceptional. Indeed, guess both
correction vectors and both full families of rounded
error words $E_b,E'_b$ from §3. For each family the
transition locations in the $m+2$ bit positions, with
the reset to zero before each block, determine all words.
There are at most $2^{.02m}$ choices per family by the
binomial bound. For the two guessed corrections $T,T'$
the difference satisfies on each block
$$
       (W-W')/2^b \equiv E_b-E'_b-2^k(T_b-T'_b)+O(1)
                                                \pmod {2^k},
$$
with error at most one from the two roundings. Thus the
integer block $\lfloor(W-W')/2^b\rfloor\bmod2^k$ has at
most four possibilities. The product of these constant
costs is bounded since the number of blocks is bounded.
This gives the asserted word count.

Replace low variation in §§6–7 by membership in this exceptional
set and condition on $v$ before counting the $a$'s. All word
counts and union bounds are unchanged. A separated list now
forces combined cost at least $.001m$. The decoder and the
charging arguments therefore still work, choosing a smaller
fixed damage tolerance in §6 as needed.

### Scope of the erasure

These are statements about specific numerical readings. The
remaining addresses depend on $p$, and smaller divisors there
can still encode the residues of $p$. For instance a raw
record of all prime divisibilities through $Z$ in one whole
untranslated interval, with the single hidden position omitted,
would itself identify $p$ for the auxiliaries of §7.
For each prime $r\le Z$ coprime to $qa$ at least one
occurrence gives $r\mid qpa+j-l$, since $T>r$ and the hidden
address is not divisible by $r$. Thus the record gives $p$
modulo their product. By the prime number theorem this product
is at least $X^{.65/\ln2+o(1)}/(q c)$ since the large prime
$\ell$ of $a=c\ell$ exceeds $Z$. This is larger than $X^{.60}$
by $c\ll Y^{.06}$. No such record is supplied to the decoder.
Whether even the restricted aggregate readings force at least
one incorrect prediction is open here.
