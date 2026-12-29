# Small actual summands at nonintegral slots

The small proper divisors in [Masks](paired-intact-small-divisor-masks.md)
give large changes to the original comparison. But they do
so in a prefix where all the totient turns are integral with
probability tending to one. The other proper divisors in that
same prefix already compensate for these changes.

Here we locate two transitions at larger divisor sizes.
The first counts actual summands past this prefix. The second
counts them only where the corresponding totient turn is
nonintegral. Both counts have Poisson limits with uniform
circle jumps. At one such nonintegral input, its small
summand and the rest of that input are jointly uniform
modulo one in the limit. Section 7 uses this split to test
the intact signed gains. The remaining inputs could still
compensate for both parts.

## 1. Statement

Use [Small Divisor Law §1](paired-intact-small-divisor-law.md#1-statements)
with the original odd pairing, all signs, all rows and any
legal strict gap and step. Thus $m=1+\lfloor\log_2 X\rfloor$,
$B=\ln m$, $T=\sqrt B$, $b=\ln 2$, $P=m/10$,
$\Pi=\prod_{p\le P}p$, $h=2p_*\Pi$ and $H=2h$.
Put $J_0=\lfloor2B-\sqrt{6B\ln B}\rfloor$. For a remote address
$$
    n=t+Hr+\sigma+j,\qquad \sigma=uh+vG,\qquad
    \epsilon_\sigma=(-1)^{u+v},\qquad u,v\in\{0,1\},\quad 1\le j\le L,
$$
call the address active if $v_2(\varphi(n))<j$. Its
contribution to the remote sum $D_L(t+Hr)$ is
$\epsilon_\sigma2^{-j}V(n)$ with
$$
       V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d)
           =nF_P(n)-\chi(n)-\varphi(n),
$$
where $F_P(n)=\prod_{p\le P,\ p\mid n}(1-1/p)$ and
$\chi(n)=\mathbf1_{(n,\Pi)=1}$.
For $d$ with a prime factor above $P$ and not a prime power,
a hit means $d\mid n$ and $(n/d,\Pi)=1$.
Take uniform starts $t$ in the consecutive scan $I$
and uniform rows $N\le r<2N$, $N=\lfloor X^{.8}\rfloor$.
The following two choices of center $J$
and retention rule will be compared.

* Take $J=J_0$ and retain the slots $j>J$, with
  $\pi(u)=\mathbf1_{u>0}$.
* Take $J=\lfloor2B\rfloor$ and retain the individual
  active addresses, with $\pi(u)=\Phi(u/\sqrt6)$, where
  $\Phi$ is the standard normal distribution function.

For $c\in\mathbb R$ count hits with $d\le 2^{J+cT}$
and
$$
                       2^j<d
$$
among the retained addresses. Call the count $N_c$.
Let $Z_c$ be the total contribution of **all** hits
through this divisor cutoff among the retained addresses,
using their original weights $\epsilon_\sigma2^{-j}\varphi(d)$,
including also $d\le2^j$. Define
$$
     \tau(c)=4 e^{-\gamma_E}b\ln(2b)
                  \int_{-\infty}^c(c-u)\pi(u)\,du .            \tag{1}
$$
In the first case this is
$2 e^{-\gamma_E} b\ln(2b)\max(0,c)^2$.

**Theorem.** In either case $(N_c,Z_c\bmod1)$ has the
finite-dimensional limits of a Poisson counting process
on clock $\tau(c)$ and its sum of independent uniform circle
jumps. In particular $\mathbb E e(kZ_c)=\exp(-\tau(c))+o(1)$
for fixed nonzero integers $k$. These statements hold in
mean absolute conditional error given

* the start $t$ and the residue of $r$ modulo any prescribed
  $P$-smooth $D\le X^{.7}$, enlarged by taking its least
  common multiple with
  $D_y=\prod_{p\le y}p^{1+\lfloor\ln y/\ln p\rfloor}$ for
  $y=2^{J+CT}/P$, $C$ any fixed upper bound for the cutoffs,
* all prime hits through $m^6$ in all four remote columns
  in the first $\lceil10B\rceil$ late slots beyond $L$,
* all the score prime data in [First Active §2](paired-intact-first-active.md)
  at the four columns in slots $1\le j\le3B$.

The last bullet uses only primes in
$(Y,Z]=(\exp(B^3),X^{1/B^5}]$. Conditional errors concern
each fixed bounded continuous test. The record determines
the true omitted units $e(U_i)$ to uniform error $o(1)$
by Small Divisor Law §1. Uniform bounded
densities on the starting scan, in particular the central
taper, are allowed.

## 2. Prefix consistency at smaller cutoffs

At **every** start, except on $o(1)$ of its rows, all
totient turns at slots $1\le j\le J_0$ are integral.
Indeed use the score coupling of First Active §2. The
maximum score error is $O(\ln B)$ with probability $1-o(1)$.
For every fixed $u$ the threshold $J_0+O(\ln B)$ is below
$\alpha+u\beta$ in that paper, so the union probability is
at most $4e^u+o(1)$ by (4) there. Take $u\to-\infty$.
Now $V(n)=n F_P(n)-\chi(n)-\varphi(n)$ and $\Pi\mid h$,
so the exact remote prefix equals, modulo one,
$$
        C(t)=h\sum_{j\le J_0}2^{-j}
                        \big(F_P(t+G+j)-F_P(t+j)\big).          \tag{2}
$$
This is a constant on the rows. At all but $o(X)$ starts
both corresponding reference prefixes also equal $C(t)$
by the identical prime model with uniform $t$ instead of $r$.

Fix $D_*=2^{J_0+o(T)}$. For **all** masks through $D_*$
simultaneously, the effect of their deletions past $J_0$
in the remote sum tends to zero in mean *circular distance*,
uniformly at every start. More precisely the sum of the
individual circular distances tends to zero in row mean.
For $D_*<P^2$ every qualifying $d$ is $sp$, $P<p\le D_*$
prime, $s\le D_*/P$ the full smooth part at the address.
The value of this smooth part, or that it is too large,
is determined on row classes modulo $D_{D_*/P}=X^{o(1)}$
as in Masks §6.1. Every tested $p$ hits with probability
$1/p+X^{-.8+o(1)}$. For $d\le2^j$ the total expected
circular cost at an address is at most
$$
     \sum_{P<p\le\min(2^j,D_*)/s}
                      s(p-1)2^{-j}/p
             \ll B^{-1}\min(1,D_*2^{-j})
$$
up to negligible rounding by the prime counting bound.
For $d>2^j$ the total probability is
$O((1+(\ln D_*-bj)_+)/B)$ by Mertens, zero for $2^j\ge D_*$.
Summing proves the claim. In particular at every mask
through $D_*$ the remaining actual summands **in this
prefix alone** give $C(t)$ minus the full deletion phase,
up to $o(1)$ in mean circular distance, uniformly. No
nonlocal cancellation is needed to explain activity there.

## 3. Freezing the active addresses

Through $3B$ slots the joint hit law for the primes
$P<p\le D_C=2^{J+CT}$, all score data and all late
data can be replaced by the uniform independent prime
residue model given the smooth class. Here
$D_C=m^{2b+o(1)}<P^2$, $D_y=X^{o(1)}$, and the remaining
progression has length $X^{.1-o(1)}$ or more. The
degree $B^3$ expansion of First Active §2 still applies
since the summed prime mass is $O(B^2)$, the largest
prime is $Z$, and the number of terms $X^{o(1)}$
absorbs rounding uniformly. In particular score hits
are independent of all small-divisor and late tests.
At the remaining slots $j>3B$ the same calculation as §2
gives total mean absolute cost $O(D_C 2^{-3B}/B)=o(1)$.

For the second rule let $S_{n}$ be the additive score
at this label as in First Active §2, using $Y<p\le Z$.
In the first rule no score truncation is needed. In
the second we claim it suffices to replace activity
by $S_n<j$. For $j\le J-A T$ with fixed large $A>0$,
both conditions require $S_n<j$. Uniformly,
$$
   \Pr(S_n<j)
     \ll\exp(-c_0(2B-j)^2/B)
$$
for an absolute $c_0>0$. In fact the mean score is
$2B+O(\ln B)$ and the sum of second moments of individual
marks is $O(B)$ by the weighted prime sums there. Apply
the exponential bound using $e^{-x}\le1-x+x^2/2$ for
$x\ge0$. The model estimate in §2 for the expected count
of $d>2^j$ plus the expected absolute turn at $d\le2^j$
at a slot is $O_C((1+T+|J-j|)/B)$, independent of the
score. Thus the total expected cost before $J-A T$
tends to zero as $A\to\infty$ after the scale limit,
using the bounded-error comparison for the indicator of
any hit and the turn error capped at one. Thus one need
not transfer unbounded counts via total variation.
For $\lvert j-J\rvert\le(A+|C|+1)T$ the terms $d\le2^j$
cost $O_{A,C}(T/B)=o(1)$ by §2, even without the score.
For larger $j$ the remaining geometric tail is negligible.

At each potential hit in this central window,
$$
           S_n\le v_2(\varphi(n))
$$
and we only need their difference to be $o(T)$ in
probability over the hits with $d>2^j$. More precisely
for fixed $\xi>0$ the expected number of such hits where
the difference exceeds $\xi T$ tends to zero.
Here is an elementary verification under the uniform $t$
law at a fixed row.

* The smooth part $s$ contributes $v_2(\varphi(s))$.
  Its weighted sum with weights $1/s$, $s\le y$, is
  $O(B\ln B)$. Indeed sum valuations over odd prime
  divisors and powers of two by multiples. The sum of
  $v_2(p-1)/p$ through $y$ is $O(\ln B)$ by
  Brun–Titchmarsh or the weighted prime sums.
  For a specified $sp$, the hit probability is
  $O(1/(spB))$ by a complete period modulo $sp\Pi$.
  Since for fixed $s,j$ the relevant primes have
  reciprocal mass $O_{A,C}(1/T)$, the summed expected
  smooth valuation over the relevant hits is $O_{A,C}(\ln B)$.
* The chance that any tested prime divisor through $D_C$
  at any slot in the window has $v_2(p-1)>\xi T/10$
  is $o(1)$ by the reciprocal bound over integers
  $>1$ congruent to $1\bmod 2^{\lfloor\xi T/10\rfloor}$,
  which is $O(B2^{-\lfloor\xi T/10\rfloor})$.
  To bound the expected number of bad hits with such a
  divisor, first handle the prime of the hit itself by
  this same bound. For all other such primes use the next
  conditional count.
* Given a relevant hit $sp$, the integer $n/(sp)$ is
  uniform on a long interval of length $\asymp X/(sp)$
  subject to being coprime to $\Pi$. Thus for
  $P<q\le X^{.5}$ the conditional probability that $q$
  divides this quotient is $O(1/q)$ by complete periods
  modulo $q\Pi$. This bounds the conditional expected
  contribution from primes $q\in(P,Y]\cup(Z,X^{.5}]$
  by $O(\ln B)$ by the weighted prime sums. Repetition
  of odd primes adds no extra factor of two. For primes
  above $X^{.5}$ there are at most three factors, and
  conditionally the chance that one has dyadic valuation
  of $q-1$ above $\xi T/10$ is
  $O(B2^{-\lfloor\xi T/10\rfloor})$. Indeed count all
  multiples up to $4X/(sp)$, drop the sieve at cost
  $O(B)$, and sum the prime reciprocals in the progression
  by Brun–Titchmarsh on dyads above $X^{.5}$.
  The mean number of relevant hits is bounded.

These bounds and Markov prove the assertion. The score
by itself satisfies $(S_n-2B)/T\Rightarrow\mathcal N(0,6)$
uniformly by First Active §2. Its probability of lying
between $j-\xi T$ and $j$ is $O(\xi)+o(1)$, by continuity
of the limiting distribution. By independence in the
prime model and the bounded expected hit count, the
replacement follows on sending $\xi$ to zero.

## 4. Disjoint mask increments

We now work on a fixed central window
$J-AT\le j\le J+CT$ with $A>|C|+1$ and use the
score conditions. We can discard all early primes
through $mB^6$ at cost $O_{A,C}(T\ln B/B)=o(1)$.
For the remaining primes discard the ones dividing
differences of distinct labels, both early–early and
early–late, as in
Small Divisor Law §3. Their total reciprocal sum is
$O(B^{-5})$. Thus on this window use independent
Bernoulli hits of probabilities $1/p$, independent of
the late report and of the score data up to $o(1)$ in
total variation. The independent replacement cost
is $O(B^2\sum_{p>P}p^{-2})$ as before. All estimates
are conditional in mean absolute error by bounded
test duality against the common record.

In fact allow any fixed finite number of disjoint
deterministic index masks $\mathcal D\subseteq[1,D_C]$
obeying the restrictions above. At each site and
tested prime the index $sp$ belongs to at most one
mask. Use the per-site weights
$$
    F_j(s)=\sum_{\substack{sp\in\mathcal D,\ p>P\\sp>2^j}}1/p,
               \qquad 0\le F_j(s)\ll_{A,C}1/T .
$$
The expected number of retained hits given the smooth
residue and the scores is the sum of
$\mathbf1_{\rm retained} F_j(s)$, up to the negligible
prime discards. In the score rule replace the indicators
by $\pi((j-J)/T)$ to error $o_{L^1}(1)$ in this sum.
Indeed by First Active §2 the scores couple to independent
compound Poisson variables up to $O(\ln B)$ throughout
the window off probability $o(1)$. Their probabilities
in these short boundary strips tend uniformly to zero
by the normal limit. After replacement independence
gives variance $O_{A,C}(1/T)$ by the single-site bound.

For either rule the smooth part weights can now be
averaged over $t$ in this sum with error $o_{L^1}(1)$.
Partition the window at zero in scaled coordinates and
into a large fixed number of intervals with scaled
mesh $\delta$. On each, replacing by an endpoint weight
costs $O(\delta+o(1))$ in total, since Mertens gives
$O((1+\delta T)/B)$ for the change of $F_j(s)$ across
each interval, uniformly in $s$, and $\pi$ is Lipschitz
away from its possible single step. Use
[Divisor Variance](paired-intact-divisor-variance.md)
on each interval with $v=O(1/T)$ and single-column
mean bounded. As in Masks §9, $M=\Pi D_y$ suffices,
since $\ln y=(2b-1+o(1))B<B$. Take $\delta\to0$
after the scale limit. The resulting deterministic
intensity for the mask is
$$
   \lambda(\mathcal D)=4\frac{\varphi(\Pi)}{\Pi}
       \sum_j\pi((j-J)/T)
                      \sum_{\substack{d\in\mathcal D\\d>2^j}}1/d
                  +o(1).                                    \tag{3}
$$
Only the indicated central slots are used here.

For the full mask through $2^{J+cT}$ this has limit
$$
      4e^{-\gamma_E}b\ln(2b)\int_{-A}^c(c-u)\pi(u)\,du .
$$
Indeed for $j<J+cT$ the sum over $s\ge2$ at each
$P<p\le2^j$ equals $b(J+cT-j)+O(1)$ with weight $1/s$.
The prime reciprocal sum tends to $\ln(2b)$ uniformly.
Primes above $2^j$ cost $O_{A,C}((1+T)^2/B)=O_{A,C}(1)$.
Thus (3) gives the integral by Riemann summation.

## 5. Angles

For the conditional transform of the count and the
circle sum in each mask use joint test
$z^{\rm count}e(k\cdot{\rm turn})$ with $|z|=1$
and fixed integer $k$. The logarithms of independent
Bernoulli factors have total quadratic error
$O_{A,C}(T\sum_{p>P}p^{-2})=o(1)$. At $k=0$ the log
therefore equals $(z-1)\lambda(\mathcal D)+o_{L^1}(1)$
by (3). Otherwise we show the oscillatory terms cost
$o(1)$ in mean absolute value. The log will then be
$-\lambda(\mathcal D)+o_{L^1}(1)$ as required.

Split $p$ into dyads $Y'<p\le2Y'$ doubling from $P$.
At the given $s$ it suffices to retain slots with
$j\le\log_2(sY')-20\log_2 B$. This costs
$O_{A,C}(T\ln B/B)$ in total by Mertens for the
discarded subinterval per slot. Now there are only
$O_{A,C}(T)$ relevant dyads for each $s$. Within any
one of them the prime selection $sp\in\mathcal D$ is
independent of $j$. Use the proof of Masks (14)
on this interval of slots with multiplier $k$:
$$
 \sum_j\left|
    \sum_{\substack{Y'<p\le2Y'\\sp\in\mathcal D}}
              e(k\varphi(s)(p-1)2^{-j})/p\right|
                    \ll_{A,C,k}\sqrt T\, (1/B)^{7/8}.
$$
In detail, align the inner sums, take the eighth
moment over all integers in the dyad and use Hölder.
If $j_*$ is the last retained slot, then
$Y'|k|\varphi(s)2^{-j_*}\gg B^{19}$ and
$|k|\varphi(s)2^{-j}\le m^{-1+o(1)}$ throughout,
since $s\le y$ and $j=2B+O(\sqrt{B\ln B})$.
The eighth power has derivative
$O_{A,C,k}(T^8m^{-1+o(1)})$, so integral comparison
and averaging complete periods give an eighth moment
$O_{A,C,k}(T^4)$ by the dyadic martingale bound of
Masks §10. The primes have total reciprocal mass $O(1/B)$.

Average the resulting bound by $\Pr_t(s(n)=s)\ll1/(sB)$
with $s(n)$ here denoting the smooth part. Since
$\ln y=O(B)$, all slots, smooth parts, columns and dyads
together cost $O_{A,C,k}(T^{3/2}B^{-7/8})=o(1)$.
Conditional retention indicators may be ignored in this
absolute bound because they only depend on the scores
after §3. This proves the transform estimate.

Apply it to the disjoint increments up to any fixed
list of cutoffs. Exponentiation is Lipschitz on the left
half-plane. Take $A\to\infty$ in (3), with the tails
controlled by §3. The uniform boundedness of the expected
model count gives tightness, and Fourier approximation
then proves the assertion for bounded continuous tests
in mean absolute conditional error.

## 6. A whole actual input around a small summand

Use the second rule and the full cutoff through $2^{J+cT}$
for fixed real $c$. On an event of limiting probability
$1-\exp(-\tau(c))$ a measured small summand occurs at
an actual nonintegral address. We can select one such
address and read a second, asymptotically uniform angle
from the whole input there, even after giving the
measured small summands.

More precisely put $w=\lceil(\ln B)^2\rceil$. Use as
selection data the start, the low row word
$r\bmod 2^{\lceil4B\rceil}$, and at the early labels
through slot $3B$ and late labels in the first
$\lceil10B\rceil$ slots after $L$

* the full smooth part when at most $y$, and an overflow
  flag otherwise,
* the hit indicators at primes in $(P,Z]$,
  $Z=X^{1/B^5}$.

Thus all small hits through $3B$ are known, as are the
score indicators and the genuine omissions to $o(1)$.
The scores stand in for actual activity as in §3. Here omit the arbitrary
smooth modulus allowed in §1. On these data choose
one hit with
$$
              sp>2^j,\qquad S_n<j-200w
$$
at slots $j\le3B$, or choose none if impossible. Any rule
given these data works. The event of selection differs by
$o(1)$ in probability from $N_c>0$. On selection, with
probability $1-o(1)$ every eligible address has
$j-v_2(\varphi(n))\ge100w$. Indeed by §3 the total chance
of any hit at a score within $200w$ of the boundary, or
a mismatch after increasing the actual valuation by
$100w=o(T)$, tends to zero. First use a fixed central
window, then discard its tails as before.

At the chosen address take the actual weighted turn
$P_{\rm site}=\epsilon_\sigma 2^{-j} V(n)$, and give in
addition the exact $v_2(\varphi(n))$ at that address and
all odd prime valuations through $Z$ on the listed labels.
The initial $2w$-bit word of $P_{\rm site}$ is uniform
up to $o(1)$ conditional total variation in mean, with
these data, on the selection event. The same holds for
the sum of all remaining terms at this address after
deleting any subset of its small summands chosen from
the data, including the deletion of the term giving
the hit.

### Check of the selection extension

Use the selection lemma in [First Active §3](paired-intact-first-active.md#3-conditional-angles-at-a-data-dependent-input).
All tests on which the selection depends are available in
that proof's final record. In particular $s(n)\le y$ and
its value then are read from valuations at primes through
$P$, with the dyadic part decided by the low row word.
Thus the sum of retained estimates in (6) there and
the exclusions independent of the selection apply without
change.

The preliminary exclusions involving the selection use
First Active (3) with one or two prescribed primes
above $Z$, through $X^{.3}$. For decisions depending
only on the prime hits above $P$ and on the additional
small smooth valuations and dyadic word, the same (3)
holds. Indeed condition first on $r$ modulo the least
common multiple of $D_y$ and $2^{\lceil4B\rceil}$.
This has size $X^{o(1)}$. After also imposing the one
or two large-prime tests, each conditioning progression
still has length at least $X^{.1}$. Its step is coprime
to all the tested primes in $(P,Z]$ except deterministic
tests at the step prime, which may be omitted. Apply
the bounded-report comparison of First Active §2.
The conditional weights of these initial residue classes
change by total variation $X^{-.2+o(1)}$ by CRT. This is
absorbed by its $\exp(-\Omega(B^3))$ error. It follows
that the two factorial moment estimates and the
logarithmic cost on selected rows in First Active §3
still hold. This proves the needed selection version.

Apply the lemma with $2w$ in place of $w$ and its required
valuation gap $100w$. It supplies a uniform $4w$-bit
word in conditional mean total variation for the signed
totient turn. To pass to $P_{\rm site}$ use
$$
               V(n)=n F_P(n)-\chi(n)-\varphi(n).
$$
The first two terms divided by $2^j$ are known modulo
one from the low row word since $H F_P(n)$ is integral
and fixed given the start. Any deleted small terms are
known. Rounding the uniform $4w$-bit word after a known
rotation costs $O(2^{-2w})$ in total variation at $2w$
bits by counting boundaries.

## 7. Two independent pieces at a single address

In §6 give priority by increasing $(j,\sigma,p)$ in
lexicographic order. On the event $E$ that a hit is chosen
write its turn and the rest of the **same** actual input as
$$
 X_1=\epsilon_\sigma2^{-j}\varphi(sp),\qquad
 X_2=P_{\rm site}-X_1,
$$
and set both to zero off $E$. Put $p_c=1-\exp(-\tau(c))$.
Given the record $\mathcal R_0$ of §1 with
$D=2^{\lceil4B\rceil}$ but **omitting** the extra
residue modulo $D_y$, on $E$ these two turns are jointly
uniform modulo one in the weak sense, with mean absolute
conditional error $o(1)$. More precisely, for fixed integers
$a,b'$,
$$
 \mathbb E\left|
  \mathbb E[\mathbf1_E e(aX_1+b'X_2)\mid\mathcal R_0]
             -p_c\,\mathbf1_{a=b'=0}\right|=o(1).               \tag{4}
$$
For $b'\ne0$ this follows from §6 by conditioning further.
For $a=b'=0$ use the count assertion of §1. For $a\ne0$
and $b'=0$ work again on the fixed central window with
the independent hits of §4, temporarily restoring the
extra residue modulo $D_y$. The conditional expectation is
a sum of the §5 oscillatory terms multiplied by the
probabilities that no earlier eligible hit occurred. We
may omit earlier primes at the **same site** from this
last condition at total cost
$O_{A,C}(T(1/T)^2)=o(1)$ by the bound on $F_j$. The
multiplier now depends only on the site and the record
and has modulus at most one. The absolute bound of §5
applies unchanged. Remove the window as there.

Write $A_i=D_L(t+Hr)-D_m(t+ih)$ for the unaltered
comparison as in Small Divisor Law. For the three changes
$$
        \mathcal M=\{X_1,X_2,X_1+X_2\}
$$
write $\bar g_i(M)=\mathbb E_c\Re(e(U_i)-e(A_i-M))$,
where $\mathbb E_c$ uses the central taper and ordinary
rows. Use the common weight of
[Four Advances](paired-intact-four-advances.md#1-setup)
for the original signed gains. For **both** references
$$
 [g_i]_\omega \ \ge\ \frac{2.57}{2\pi}
  \max_{M\in\mathcal M}\mathbb E_c
     \left|\mathbb E[\mathbf1_E e(A_i-M)\mid\mathcal R_0]\right|
                -o(1).                                         \tag{5}
$$
Indeed replacing $A_i$ by $U_i$ costs at most $2\pi\bar H_i$
in the conditional mean norm. The resulting response
vanishes by (4), since the omitted unit is known to
$o(1)$ from the record. Apply Four Advances as in
Masks §11. The right side is common to both references
since their actual units differ by a rotation given $t$.

There are also unconditional estimates with **one choice
for both references**, using the ordinary central taper.
For all sufficiently large fixed $c$ and scales,
$$
 \begin{aligned}
   \max_{M\in\mathcal M}\min_i\bar g_i(M)&>.310,\\
   \max_{M\in\mathcal M\cup\{0\}}\min_i\bar g_i(M)&>.355 .
 \end{aligned}                                                   \tag{6}
$$
One can suppress the changes whenever the actual address
fails the activity test at an additional cost $o(1)$.

To see (6), take a minimizing reference separately for
each option and average the actual cosines over the
options. Off $E$ use the trivial upper bound one. On $E$
factor out $e(A_0)$ and take absolute values. The coefficients
of the remaining polynomial in $x=e(-X_1)$ and $y=e(-X_2)$
are units given $t$. By (4) replace $x,y$ by independent
Haar units, at cost $o(1)$, using a finite net for all
coefficients. With three choices the bound for the average
is therefore
$$
              1-p_c+p_c\,\mathbb E|1+x+y|/3+o(1),
$$
by rotation and division by $xy$. With four the corresponding
constant is
$$
             \max_{|\lambda|=1}\mathbb E|1+x+y+\lambda xy|/4.
$$

The maximum occurs at $\lambda=-1$. Indeed define
$F(u,v)=\mathbb E_y|\sqrt u+y\sqrt v|$ for $u,v\ge0$.
For $0\le v<u$,
$$
 F(u,v)=\sqrt u\sum_{k\ge0}\binom{1/2}k^2(v/u)^k.
$$
Its mixed derivative is nonpositive there, since
$k(1/2-k)\le0$, and likewise when $u<v$.
The first derivatives are continuous across the positive
diagonal by bounded convergence in the angular integral.
Hence for $u\le u'$ and $v\le v'$,
$$
        F(u,v)+F(u',v')\le F(u,v')+F(u',v).
$$
This extends to zero by continuity. For fixed marginal
laws the expectation of $F$ is therefore largest in
opposite quantile order, by sorting equally weighted finite
samples and taking limits. Here $u=|1+x|^2$, $v=|1+\lambda x|^2$
have identical laws and $\lambda=-1$ gives $v=4-u$.

For clarity the resulting constants are less than $.52495$
and $.4799$, respectively. These finite rational checks
use $a_k=(-1)^k\binom{1/2}k$. All terms after the constant
in the expansion of $\sqrt{1-z}$ in $z$ are nonpositive
when $0\le z\le1$. For the first bound take
$z=1-|1+x+y|^2/9$, using
$\mathbb E|1+x+y|^{2l}=\sum_{j=0}^l\binom lj^2\binom{2j}j$.
For the second use $|1+x+y-xy|^2/4=1+\Im(x)\Im(y)$,
whose centered odd moments vanish. Explicitly the upper
bounds are
$$
 \sum_{k=0}^{250}a_k\sum_{l=0}^k\binom kl(-1/9)^l
                  \sum_{j=0}^l\binom lj^2\binom{2j}j<.52495,
 \qquad
 \frac12\sum_{k=0}^{5}a_{2k}\binom{2k}k^2/16^k<.4799.
$$
By [Poisson (1)](paired-poisson.md), the omitted means
are $\rho+o(1)$ with $\rho=\exp(-1/(8\ln2))>.83498$.
Letting $c$ be sufficiently large gives (6). These
alternatives allow the intact gain to vanish.
