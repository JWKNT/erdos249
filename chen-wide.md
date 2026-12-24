# Testing almost every digit by exact nonconstant returns

The [strict construction](chen-frequency.md#5-how-many-binary-digits-are-tested)
uses windows covering a positive fraction of the digit positions.
Allowing the middle level to equal or exceed the entering level,
and allowing a zero rounded endpoint, gives coverage tending to **one**.
We still have two unit signs, exact recovery and a nonzero
first increment. We require a disjoint matching, repeated gaps
and a nonzero rounded value at one of the first two levels.
Section 5 also gives a smaller matching with asymptotically one
test per block of digits. Section 6 gives a visible midpoint
at one of the two slots, at a level exceeding any fixed
fraction below one half of $B\ln B/\ln2$.

This yields a set of Hausdorff dimension zero for phases passing
almost all the rounded tests at every sufficiently large scale.
It does not show that the phase of the totient sum lies outside
that set.

## 1. Statement

Put $L=\ln X$, $B=\ln L$, $\tau=(\ln B)^{-1/2}$ and
$Q=B\ln B$. Fix $0<\kappa<1$ and $\epsilon>0$ sufficiently
small that $\epsilon<\kappa$ and $\kappa+9\epsilon<1$. Set
$$
 R=\lfloor\kappa Q/\ln2\rfloor,\qquad
 h=\lfloor\epsilon Q/\ln2\rfloor,\qquad Z=2^h,
 \qquad Y=X/Z^2.
$$
Take the notation of [the rounding proof](chen-rounding.md#1-one-pair).
Thus $a_n=\varphi(n)/2$, $W(n)=2a_n+a_{n+1}$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ and
$T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$.
For a pair $n>v$ put $A=a_n-a_v$, $P=P_{n-1}-P_{v-1}$
and $T=T_n-T_v$.

At each sufficiently large integer scale $X$ there is a matching
of $\asymp\tau X$ disjoint pairs in $[2.4X,2.7X]$ with
$$
 \begin{gathered}
 W(n)=W(v),\qquad A\ne0,\qquad Z\mid n-v,\\
 2^R\mid P,\qquad \max(n-v,|A|,|T|)\le Y,\\
              |T-J|\le 1/Z,\qquad J\in Z\mathbb Z.             \tag{1}
 \end{gathered}
$$
Each gap occurring in the matching occurs at least $Z$ times.
Each pair has odd current pairing at $\gg X/L$ legal depths
$K\in[X,1.03X]$ by
[the translated-prime estimate](two-unit-return.md#6-returning-to-the-two-columns).
The rounded integers at the three slots are $J,2J-A,4J$,
since the true real differences are $T,2T-A,4T$.
At least one of $J,2J-A$ is nonzero. The prefixes at those
slots have differences $P,2P+A,4P$. At least one of the
first two has valuation at most $\log_2 X+O(1)$ since $A\ne0$.
We do not assert that this is the slot with nonzero rounding,
or that the entering and final levels are visible.

For $H=\lfloor\sqrt B\rfloor$, all but $o(X)$ integer starts
in $[2.4X,2.7X]$ have $\gg\tau H$ **larger endpoints** in
their next $H$ sites. The same is true after deleting any
$o(\tau X)$ pairs. In particular the digit blocks of length $R$
ending at these $n-2$ cover all but $o(X)$ digits in that range.

## 2. Many sites in almost every short interval

Let $\mathcal U$ consist of the integers $n\in[2.4X,2.7X]$
with $P^+(n)>X^{1-\tau}$. Here $P^+$ is the greatest prime
factor. Such $n$ have a unique representation $n=mp$ with
$p>X^{1-\tau}$ prime and $m\le3X^\tau$. We claim
$|\mathcal U|\asymp\tau X$, with $\gg\tau H$ members in all
but $o(X)$ of the length-$H$ intervals in the statement.

On either $[2X,4X]$ or $[2.4X,2.7X]$ the density of this set
with the corresponding endpoints is
$$
       \sum_{X^{1-\tau}<p\le4X}\frac1p+O(1/L)
          =-\ln(1-\tau)+O(1/L)\sim\tau.
$$
Indeed primality above the cutoff allows no double count, floor
errors cost $O(X/L)$ and we used Mertens' prime reciprocal
estimate. Apply [Matomäki–Radziwiłł, Theorem 1](https://arxiv.org/pdf/1501.04585#page=1)
at scale $2X$ with the real multiplicative function
$\mathbf1_{P^+(n)\le X^{1-\tau}}$ and tolerance $\tau/8$.
Their theorem is uniform in the multiplicative function, the
interval length and the tolerance. It uses $[x,x+H]$ with
normalization $1/H$, so we may take the next $H$ sites
$x+1,\ldots,x+H$ with extra error at most $1/H$. Apply the
estimate to the smooth-number indicator and take complements
to count the members of $\mathcal U$. The additional error
$O(\ln\ln H/\ln H)$ is $o(\tau)$, and
the exceptional fraction is
$$
 \ll \frac{(\ln H)^{1/3}}{\tau^2 H^{\tau/200}}
           +\frac1{\tau^2 L^{1/50}}=o(1).
$$
Indeed $\ln H\sim(\ln B)/2$, so the logarithm of
$H^{\tau/200}$ is asymptotic to $\sqrt{\ln B}/400$, dominating
$\ln\ln B$. This proves the claim, allowing $O(H)$ boundary
starts. Any deletion of $o(\tau X)$ sites preserves the lower bound outside $o(X)$
starts, by counting incidences of deleted sites with windows.

## 3. Making the two totients jointly injective

We use [the shifted-prime argument](exact-returns.md#3-a-large-factor-passed-to-the-second-totient).
The additional point is to make the cost of selecting a witness
$o(\tau X)$, so as to keep the short-interval conclusion.

Choose an absolute constant $0<\delta<.01$ sufficiently small
for the [elementary upper sieve](chen-collision.md#2-the-one-dimensional-sieve).
Take the pool of primes
$$
 X^{\sqrt\tau}<r\le X^\delta,\qquad
   \xi\mid r-1\quad\text{for some prime }r^{.33}<\xi<r^{.4}.
$$
Fix one such $\xi=\xi(r)$ per prime. The sum of $1/r$ over
this pool is $\gg\ln(1/\tau)$. On every full dyadic interval
$[U,2U]$ in the indicated range, restrict to
$(2U)^{.33}<\xi<U^{.4}$. Apply
[Bombieri–Vinogradov in the prime-counting form, Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
at $U,2U$ with exponent $1/2-.1$ and logarithmic saving
three, summing the counts of $r\equiv1\bmod\xi$.
Mertens gives the main term
$(\pi(2U)-\pi(U))(\ln(.4/.33)+o(1))$, with error
$O(U/(\ln U)^3)$ from the progression estimate. Each $r$
occurs at most three times. The reciprocal sum per dyadic interval
is therefore $\gg1/\ln U$, uniformly once $X$ is large.
Summing gives $\gg\ln(\delta/\sqrt{\tau})\gg\ln(1/\tau)$.

Require some $r$ in this pool to divide $n+1$. At fixed $m$
the cost of having no such witness, while $p$ is prime, is
$$
  \ll \frac X{mL}
     \prod_{r\text{ in pool}}\left(1-\frac1{r-1}\right)
       =o\left(\frac X{mL}\right)
$$
uniformly. Indeed relax $p>X^{1-\tau}$ and sieve the integer
variable $p$ in $[2.4X/m,2.7X/m]$ of length $\asymp X/m$
by excluding zero modulo each prime
through $X^\delta$, and also $-1/m$ at primes of the pool,
where $r>m$. The elementary sieve just linked applies with
one or two classes per prime and its actual survival product.
Equivalently use those same dyadic bands and Bonferroni orders,
whose bounds use only the upper bound two for the number of
excluded classes. Omit the first few primes if necessary.
Taking $\delta$ smaller than half the absolute sieve exponent
there allows cutoff $X^\delta$ for all $m\le3X^\tau$.
The rounding cost $O((X/m)^{1/2})$ is negligible, since the
extra product is $\gg 1/L$ by Mertens. Sum over
$m\le3X^\tau$ using $\sum 1/m\ll\tau L$. This proves the
required deletion.

For completeness, suppose two distinct retained sites $n=mp$,
$v=m'p'$ have both totients equal to their counterparts. Then
$m\ne m'$ and the first equality fixes
$p'=1+\varphi(m)(p-1)/\varphi(m')$. Set
$$
 A_0=m'\varphi(m),\qquad
 B_0=(m'+1)\varphi(m')-A_0,\qquad
 \varphi(m')(v+1)=A_0p+B_0.
$$
For the witness $r\mid n+1$, we have $r\nmid v+1$.
Otherwise $r\mid m B_0-A_0$. Its absolute value
is $O(X^{3\tau})<r$, so it vanishes. As in the linked proof
this gives
$$
 \varphi(m)-\varphi(m')=\varphi(m')/m'-\varphi(m)/m .
$$
The integer on the left has absolute value less than one,
forcing $m=m'$, a contradiction.

The prime $r$ contributes the factor $r-1$ to $\varphi(n+1)$.
Thus $\xi\mid\varphi(v+1)$, so $\xi^2\mid v+1$ or some prime
$\ell\mid v+1$ satisfies $\ell\equiv1\bmod\xi$. Since
$\xi>X^{.33\sqrt\tau}>A_0$, the three cases of
that proof give at fixed $m,m',r$ a total of
$$
             \ll \frac{XL}{mr\xi}\,d(A_0)
$$
possibilities for $p$, with $d$ the divisor function. Indeed
besides its prescribed class modulo $r$, either $p$ lies in
one class modulo $\xi^2$ or one class modulo a prime
$\ell\le\sqrt{3X}$ with $\ell\equiv1\bmod\xi$, or we write
$v+1=w\ell$ with $w\le\sqrt{3X}$ for a larger such prime.
In the second case $\ell\ne r$ and the reciprocal sum is
$O(L/\xi)$ even over integers in the class. In the last case
$r\nmid w$ and $v+1\equiv w\bmod w\xi$ fixes $p$ in one
class modulo $w\xi/(w,A_0)$. Summing uses
$\sum_{w\le\sqrt{3X}}(w,A_0)/w\ll Ld(A_0)$.
All combined moduli are $\ll X^{1/2+2\delta}=o(X/m)$.
As $\xi>X^{.33\sqrt\tau}$ and even $d(A_0)\ll X^{2\tau}$,
the count after summing over $m,m',r$ is
$$
 \ll X^{1-.33\sqrt\tau+3\tau} L^3
 \le X^{1-.3\sqrt\tau}
$$
eventually. Here $\sum 1/m,\sum 1/r=O(L)$, the number of
$m'$ is $O(X^\tau)$ and $p'$ is determined.
Removing all sites involved costs $o(\tau X)$ and makes the map
$n\mapsto(\varphi(n),\varphi(n+1))$ injective.

## 4. Orienting the matches

Use the [common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $2X$, with $n-1$ as the start. After deleting
$o(\tau X)$ sites there is one $M$ with
$$
   \ln M=(1+o(1))Q,\qquad M\mid\varphi(n),\varphi(n+1).
$$
Indeed the [proof of its exceptional bound](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
gives $O(XB^{-37})$ exceptions for unrestricted integers.
Group the remaining sites by
$$
 \left(
   W(n),\ n\bmod Z,\ P_{n-1}\bmod 2^R,
   \left\lfloor n/Y\right\rfloor,
   \left\lfloor a_n/Y\right\rfloor,
   \left\lfloor T_n/Y\right\rfloor,
   \left\lfloor Z^2\{T_n/Z\}\right\rfloor
 \right).
$$
Here $M\mid 2W(n)$, so there are at most
$$
    O\left(\frac XM\,2^R Z^9\right)
        =o(\tau X)
$$
keys. In fact $W(n)=O(X)$, each coarse bin has $O(Z^2)$
possibilities, and the last coordinate has $Z^2$ possibilities.
Equality in that coordinate puts the tails within $1/Z$ of each
other modulo $Z$. One can use finite tail truncations with
bins half as wide
for the two tail coordinates. Truncating after
$\lceil 2\log_2 X\rceil$ terms makes errors $O(1/X)$, negligible
even against $1/Z$. Every pair of distinct members of a key
satisfies (1), with $A\ne0$ from joint injectivity.

Sort each key increasingly. Independently per key choose one of
the two alternating adjacent matchings, pairing ranks $1,2$
then $3,4$ and so on, or ranks $2,3$ then $4,5$ and so on.
At most two sites per key remain unmatched. Every site except
the first in a key is the larger endpoint with probability
$1/2$. Ignoring the first sites costs $o(\tau X)$, so outside
$o(X)$ starts there are still $\gg\tau H$ candidates per
window. Within each window all keys are distinct since $H<Z$.
Thus a Chernoff bound gives probability $o(1)$ of fewer than
a fixed positive fraction of these as larger endpoints, since
$\tau H\to\infty$.
By expectation some matching has only $o(X)$ such windows.
Remove gaps with fewer than $Z$ copies. This costs at most
$Y Z=X/Z=o(\tau X)$ pairs, preserving the window assertion.
Any subsequent deletion of $o(\tau X)$ pairs has the same
property.

## 5. Consequence for the rounded predictions

Fix one such matching for each large integer $X$, independently
of the phase $\theta\in[0,1]$ to be tested. Ask whether
$$
          \|(2^{n-2-R}-2^{v-2-R})\theta\|\le 1/(Z2^R) .         \tag{2}
$$
For $S=\sum_{i\ge1}2^{-i}\varphi(i)$ and the actual phase
$\theta=S-3/4$ this is equivalent to $2^R\mid J$
by (1) and $P+T=(2^{n-2}-2^{v-2})(S-3/4)$. Here $\theta\in[0,1]$
since $\varphi(i)\le i$ with a saving of one at $i=2$.
Rationality implies
this divisibility for all sufficiently late pairs. Indeed if
$q$ is the odd denominator part of the sum then $qT$ is integral
eventually and $q|T-J|<1$ forces $T=J$. The prefix identity
then gives the congruence modulo $2^R$.

For any deterministic sequence $\delta_X\to0$, the phases
passing (2) for all but a fraction $\delta_X$ of the pairs
at every sufficiently large integer scale have Hausdorff
dimension zero. We give the covering argument. For a fixed
choice of the passing subset the blocks of $R$ digits ending
at $n-2$ cover all but $o(X)$ positions in $[2.4X,2.7X]$
by Section 1. Select disjoint blocks still covering all but
$o(X)$ positions as follows. A block starts at $n-R-1$.
Restrict to blocks contained in the digit interval, then greedily
select the leftmost available block disjoint from all previous
selections. Each uncovered gap contains no admissible block
start. In fact any block starting there would have been available
before the next selection, or after the last selection for the
final gap. For a gap of length $d$, at least $\max(0,d-H)$
windows of length $H$ lie wholly in the gap and therefore have
no such start. Translating the windows by $R+1$ to larger endpoints
shows there are $o(X)+O(R+H)$ such windows over all gaps, accounting
for the boundaries. With $O(X/R)$ gaps the total loss is
$O(XH/R+R)+o(X)=o(X)$.

As in [the binary encoding](chen-frequency.md#5-how-many-binary-digits-are-tested),
given all preceding digits, each selected block has $O(1)$
possibilities. In fact with $g=n-v$ and $k=n-2-R$, write
$2^k\theta=m+x$, with $m$ known and $0\le x<1$.
The condition $\|(1-2^{-g})(m+x)\|\le1/(Z2^R)$ restricts
$x$ to at most two intervals of length $\le4/(Z2^R)$.
For every fixed prefix preceding the scale interval we can
therefore specify the digits in that interval using $o(X)$
bits. The passing flags cost $O(\tau X)$, the uncovered digits
cost $o(X)$ and each of $O(X/R)$ selected blocks costs $O(1)$
bits. Use terminating expansions at dyadic points and include
one separately.

Finally take $X_j=\lfloor(9/8)^j\rfloor$. Consecutive intervals
$[2.4X_j,2.7X_j]$ meet to within $O(1)$ positions. Omit any
selected block crossing a boundary, at a further cost $O(R)$
per interval. Given success from any fixed stage onwards, the
total number of binary cylinders through digit $\lfloor2.7X_j\rfloor$
is $2^{o(X_j)}$, by summing over geometric scales. This proves
dimension zero, taking the countable union over initial stages.
In particular the same conclusion holds for phases passing a
proportion tending to one with no fixed rate. Indeed for
each fixed integer $k$ one may allow a failure fraction $1/k$
throughout the proof. The exceptional window fraction then
increases by $O(1/k)$ by the incidence bound, giving dimension
$O(1/k)$ after a countable union over initial stages. Let $k$
tend to infinity.

### A smaller fixed matching

We may also use just $(.3+o(1))X/R$ pairs, chosen independently
of $\theta$, if the desired conclusion is digit coverage and
dimension zero. Apply the greedy disjoint-block selection above
to the full matching, before any tests. Again discard gaps with
fewer than $Z$ copies in this submatching. This removes at most
$YZ=X/Z=o(X/R)$ pairs, since $R/Z\to0$. The remaining blocks
are disjoint and cover all but $o(X)$ positions. Their number
is asymptotically minimal for this coverage with length-$R$
blocks. Now any fraction $\delta$ of failed tests uncovers
at most $O(\delta X)$ additional positions, immediately giving
the same dimension conclusion by the preceding encoding. This
smaller matching need not have the local density of Section 1.

## 6. A high visible midpoint with a rounded prediction

Choose $\epsilon<\rho\le\kappa$ with
$\rho+\kappa+9\epsilon<1$ and put $R'=\lfloor\rho Q/\ln2\rfloor$.
We may insist on $2^{R'}\mid A$ as well as all the preceding
conclusions, by including $a_n\bmod2^{R'}$ in the key. The
number of keys is still $o(\tau X)$. In particular we may
take $\rho=\kappa$ for any $\kappa<1/2$ with small enough
$\epsilon$.

In each pair write $P(0)=P$, $P(1)=2P+A$, and choose
$j\in\{0,1\}$ with the smaller valuation, breaking ties by
choosing zero. Put $t=v_2(P(j))$. Then
$$
 R'\le t\le v_2(A)\le\log_2 Y
$$
since $P(1)-2P(0)=A\ne0$. Thus at depth $K+j$ for every
odd-pairing depth $K\in[X,1.03X]$ given by Section 1 the pair
has a visible midpoint
at level $t+1$. Indeed the signed finite prefix on positions
$n-1-K,v-1-K$ differs from $P(j)$ by a multiple of
$2^{K+j}$, with $K\ge X$. The true tail difference
$T(j)=T_{n+j}-T_{v+j}$ satisfies
$$
 |T(j)-J_j|\le 2/Z,\qquad J_0=J,\qquad J_1=2J-A .
$$
Under rationality we therefore have for all sufficiently large
$X$
$$
         T(j)=J_j,\qquad J_j\equiv 2^t\pmod{2^{t+1}}.          \tag{3}
$$
The same common-denominator argument as for (2) applies since
$t=O(L)$. In particular $J_j=0$ would be a failure of the
rounded prediction. There is no requirement that $J$ be
nonzero for this test.

For general phases consider
$$
 \|(2^{n+j-2-(t+1)}-2^{v+j-2-(t+1)})\theta\|
                      \le 2/(Z2^{t+1}).
$$
At the actual phase this tests exactly the congruence in (3).
The phases passing a proportion tending to one again have
Hausdorff dimension zero. In fact the displayed condition implies
$$
 \|(2^{n-2-R'}-2^{v-2-R'})\theta\|\le 2/(Z2^{R'}),
$$
by multiplying the expression inside the norm by the integer
$2^{t+1-j-R'}$ and using $\|m x\|\le m\|x\|$ for positive
integers $m$. The proof of Section 5 works with this fixed
block length $R'$ and doubled tolerance. Thus the digit coverage
and dimension conclusions can be obtained with a test at an
individually certified high visible level on every pair. The
question of a strict drop and visibility at all three slots
remains open for this matching.
