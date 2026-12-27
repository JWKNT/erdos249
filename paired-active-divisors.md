# Every significant complementary divisor at one interior site

The [bound on exceptional masks](paired-divisor-family.md) extends to all
individual terms large enough to affect a fixed harmonic. This
includes complements built entirely of primes larger than $Z$,
even a complementary prime of fixed power size. All active terms
together have jointly fair words of any common depth $o(\ln m)$,
even alongside $o(m)$ bits of their total. The intact comparison
still has a possible exceptional harmonic. The isolated
terms in which just **one** varying prime remains in the totient
require a linear prime sum. A maximal monomial works for all
other terms. There is one necessary identification of masks
when the site's own bits are retained.

## 1. Statements

Use the fixed interior input, $P=m/10$, $B=\ln m$, $Z=X^{1/B^{24}}$,
$\varepsilon,j,n,\sigma,A,\mathcal R$ and consecutive scan of
[the family argument](paired-divisor-family.md#4-all-subset-deletions-down-to-the-original-cutoff).
Here $n=t+c+j$ is fixed by the choice of column and slot,
$\varepsilon m\le j\le(1-\varepsilon)m$ with fixed
$0<\varepsilon<1/2$, and $\mathcal R$ is the
[prime record](paired-odd-resampling.md#1-the-conditional-law).
Write $e(x)=\exp(2\pi i x)$. Let $b_\infty$ be the full part of $n$ on primes above $P$, and put
$$
 \mathcal I=\{d>1:d\mid b_\infty,\ n/d\ge 2^j\},\qquad
 Y_0=2^{-j}V(n),\qquad Y_d=\sigma2^{-j}\varphi(n/d).
$$
All the original weights and the odd pairing are retained. With
probability $1-o(1)$ the active terms $d\in\mathcal I$ are literal
summands, none of their indices appears at another input through
slot $2m$, and
$$
                 \sum_{d\in\mathcal I}Y_d=\sigma Y_0+o(1).
                                                               \tag{1}
$$
The error holds in absolute value and is negligible even after
multiplication by any prescribed $X^{o(1)}$.
The same active set results from using $\varphi(n/d)\ge2^j$.

Use a record $\mathcal D$ giving $\mathcal R$, $v_2(\varphi(n))$,
the full prime part through $Z$, the ordered list of prime factors
above $Z$ by **box indices** and valuations $v_2(p-1)$, and the
active set by factor subsets, including the numerical ordering
of the divisors. Use the geometric boxes in §3. No exact value
of a prime above $Z$ is required. All these assertions use
arbitrary defaults on negligible exceptional sets. In particular
masks use ranks or subsets of the ordered prime factors. They
are not given numerical values of large prime factors. Write
$[x]_l=\lfloor 2^l\{x\}\rfloor$.

**Harmonic results.** For a prescribed $q=o(m)$ augment
$\mathcal D$ by $[Y_0]_q$ to form $D$. Write $A_S$ for the actual
comparison with the indices for $S\subseteq\mathcal I$ deleted
everywhere. For every fixed integer $l\ne0$ there is a common
error $\rho_D\ge0$ of mean $o(1)$ such that
$$
     \sum_{\varnothing\ne S\subseteq\mathcal I}
        \big(|\mathbb E(e(lA_S)\mid D)|-\rho_D\big)_+^2
                      \le1 .                                  \tag{2}
$$
This counts **all nonempty masks**, regardless of their sizes.
One can include the empty mask by dropping the full mask, or
include both if $[Y_0]_q$ is not revealed. Indeed (1) explains
why the empty and full masks cannot generally be distinguished
by orthogonality after revealing many bits of $Y_0$. The same
inequality holds with $e(lA)$ replaced by any common unit-bounded
weight in the equivalent deletion test. In particular, on typical
records there are at most $4/\lambda^2$ exceptional singletons or
nonempty masks at tolerance $\lambda>0$.

**All words.** Sections 7–8 give a simultaneous law at the
sharp common depth $s=o(B)$. The individual active words
$[Y_d]_s$ are jointly fair in mean conditional TV given $D$,
even for $q=o(m)$. With $w=m^{o(1)}$ further bits common to
the masks, exceptional masks for the remaining comparison at
fixed positive TV tolerance span a binary space of dimension
$O(1+s+w)$ on typical records.

**Two parts.** For every split of the active terms into two
nonempty groups chosen using $\mathcal D$, Section 9 gives
$o(m)$ fair bits of each group sum jointly. Either group may be
a singleton, even an isolated term containing just one large prime.

**Polynomial depths.** Take $P_*=\exp(m^\gamma)$, $s=\lfloor m^\beta\rfloor$,
$0<\beta<\gamma<1$, $q=2s$. Put
$b_-$ and $b_+$ equal to the full parts on $(P,P_*]$ and
$(P_*,\infty)$. For every $u\mid b_-$ put
$$
        \mathcal I_u=\{d=ur\in\mathcal I:1<r\mid b_+\}.
$$
The joint digits $[Y_d]_q$ for $d\in\mathcal I_u$ have conditional
TV distance $o(1)$ from independent uniforms, in mean given $D$,
**even with the maximum over $u$ inside that mean**. In
particular $u=1$ gives the full large-prime family at once.
These digit assertions also hold with a common odd multiplier
chosen from $\mathcal D$ applied to $Y_0,Y_d$ before digit extraction.
We do not include unrestricted affine twists in the full result.

The [information inequality (4)](paired-divisor-family.md#5-bits-after-deletion-and-additional-observations) therefore holds on
each $\mathcal I_u$, simultaneously with a common mean-$o(1)$
remainder. For $w$ additional bits common to all choices, the
fraction of exceptional singletons for $s$ bits at fixed tolerance
is at most
$$
           (1+s+w)\,m^{-(1-\gamma)\ln 2+o(1)}                  \tag{3}
$$
on typical records. Indeed the number of groups is
$m^{\gamma\ln2+o(1)}$ and there is at most one additional term
$r=1$ per group. All $d>1$ dividing the full part on $(P,Z]$
are active with high probability and already give
$m^{\ln2+o(1)}$ indices by the two prime-divisibility moments.
The total number of prime divisors above $P$ is $B+o(B)$ in
probability, since beyond $Z$ the expected number is $O(\ln B)$.
The number above $P_*$ is $(1-\gamma)B+o(B)$ by the same reasoning.
In particular $s|\mathcal I_u|=o(m)$ on the typical set.

## 2. A gap around the activity threshold

For fixed sufficiently small $\rho>0$ put
$\delta=\rho^{11/10}$, $L=\ln(1/\delta)$ and $K=\lceil1.1L\rceil$.
We may suppose
$$
    n=a\prod_{i=1}^k p_i,\qquad
    p_i>X^\delta,\qquad a\le X^{\rho/8},\qquad k\le K
$$
with distinct $p_i$ all the primes above $X^\delta$.
The loss tends to zero as $X\to\infty$ then $\rho\downarrow0$.
Indeed the small part has expected logarithm
$O(\delta\ln X)$ by prime-power counting. The primes in
$(X^\delta,X^{1/4}]$ have mean and variance $L+O(1)$ by
the first two moments. There are at most four larger primes.

Outside a further loss with the same limits **no divisor of
$n$** lies in $[2^j X^{-\rho},2^j X^\rho]$. Here are details
to avoid a union bound costing a power of $\ln X$. Such a divisor
would give a squarefree product $pq$ of primes above $X^\delta$
in $[2^j X^{-2\rho},2^j X^{2\rho}]$, with a designated prime
$p\ge X^{\varepsilon/(2K)}$. Write $\omega_0$ for the number of
distinct prime factors above $X^\delta$. We use
$$
   \sum_{v\le Y}2^{-\omega_0(v)}
                      \ll Y\sqrt{\delta L}
          \qquad (X^{\varepsilon/2}\le Y\le4X) .               \tag{4}
$$
The constant may depend on $\varepsilon$. To see (4), use only
primes up to $X^{\varepsilon/(100L)}$ in this count and expand
$\prod_{p\mid v}(1-1/2)$ on that band by even Bonferroni through
$2\lceil10L\rceil$ hits. Products are below $X^{\varepsilon/3}$.
The independent main term is bounded by the full product
$\prod_p(1-1/(2p))\ll\sqrt{\delta L}$ plus the next factorial
term $\ll (e(L+O(1))/(40L))^{20L}$, using Mertens. By unique factorization the total rounding cost before division
by $Y$ is at most $X^{\varepsilon/3}$, which is negligible.

Now $\omega_0(n)\le K$, and on the squarefree large part the
weight $2^{-\omega_0(n)}$ factors over $pq$ and $n/(pq)$.
Apply (4) with $Y=4X/(pq)\ge X^{\varepsilon/2}$. The probability
of the unwanted divisor is at most a constant times
$$
  2^K\sqrt{\delta L}
    \sum_q\frac{2^{-\omega_0(q)}}q
       \sum_{p:\ pq\ {\rm in\ band},\ p\ge X^{\varepsilon/(2K)}}\frac1p
         \ll_\varepsilon 2^K\sqrt{\delta L}\,\delta^{-1/2}\rho K .
$$
Here $q$ runs over squarefree products of primes above
$X^\delta$, including the empty product. The $q$ sum is
bounded by the Euler product over
$X^\delta<p\le4X$ and the inner sum by Mertens at fixed $\rho$.
The resulting bound is
$O_\varepsilon(\rho^{1-1.21\ln2}L^{3/2})+o_\rho(1)$
which tends to zero since $1.1^2\ln2<1$.

Consequently in a retained factorization the status of
$\varphi(n/d)$ is determined by the set of $p_i$ remaining,
independently of the divisor removed from $a$. Indeed for each
$S\subseteq\{1,\ldots,k\}$ the product $\prod_{i\in S}p_i$ is
either above $2^j X^\rho$ or below $2^j X^{-\rho}$. The active
sets $S$ form an upward closed family. Also
$\varphi(y)\ge y/(1+\omega(y))$ by ordering the prime factors.
The entire contribution from inactive indices is bounded
by $\tau(n)X^{-7\rho/8}$ after scaling, so the divisor bound
gives (1) even with the stated extra multiplier. For isolation, if the index occurs
elsewhere then $\gcd(n,n+c')\ge2^j$ for a nonzero fixed shift
$c'$ from the other inputs. The chance is
$O(2^{-j}\tau(|c'|))$ by counting multiples of its divisors.
The auxiliary prime exclusion through $3m$ guarantees
nonzero shifts in this range. The union over $O(m)$ inputs is negligible. Any change in the
later omitted tail costs $O(X2^{-2m})$ in total on this event.


## 3. The maximal surviving monomial

Take boxes of ratio $1+\tau$ with $\tau=e^{-10W}$,
$W=\max(T,\ln(\#\text{cells}))$ as in
[the exposure](paired-odd-linear.md#3-exposing-the-large-primes).
Use a common grid from $Z$ to $4X$ independent of $\rho$,
including a boundary at $X^{\varepsilon/8}$. Narrower end boxes
may use the same bounds by extending their weights by zero.
Discard boundary boxes at $X^\delta$, ties, cell straddles and
large valuations $v_2(p_i-1)>10B$ as there. Denote the exposed
lower endpoints by $P_i$. Keep product boxes lying on a single
side of each activity cutoff with margin $X^{\rho/2}$ in place
of $X^\rho$. This loses no further good inputs of §2. The
numerical order of divisors can also be fixed on boxes. Two
divisors whose relative order might change have, after cancelling
common factors, coprime parts $v,w$ with $v\ge X^\delta$ and
$|w-v|\ll_\delta\tau v$ since some exposed prime differs.
As $vw\mid n$, the total probability is
$O_\delta(\tau\ln X+X^{-\delta})$ by summing $1/(vw)$.
Thus all the extra record fields are fixed by the cofactor,
boxes and individual valuations before opening the prime sums.

For a mode write $c_0$ for the coefficient on $V$, absorbing
$\sigma$ in coefficients $c_d$ of the active terms. Denote by
$B_a$ the full part of $a$ above $P$, and put
$d(S,v)=v\prod_{i\notin S}p_i$ for $v\mid B_a$. Since the
input is squarefree above $P$ outside a negligible set, the
coefficient of $\prod_{i\in S}(p_i-1)$ in
$c_0 V+\sum c_d\varphi(n/d)$ at each active $S$ is
$$
            C_S=\sum_{\substack{v\mid B_a\\d(S,v)>1}}
                   (c_0+c_{d(S,v)})\varphi(a/v).               \tag{5}
$$
Other monomials come only from $V$. The constant correction
for the divisor one does not affect any active $S$, since
$\varnothing$ is inactive. If all coefficients are $X^{o(1)}$
then $|C_S|\le aX^{o(1)}$ by summing totients over divisors.

Suppose some active $C_S\ne0$. Take an inclusion-maximal such
$S$ and fix the other primes. All strict supersets of $S$
are active, so the top coefficient of the remaining phase
in the variables of $S$ is exactly $h C_S/2^j$ with common
odd integer $h$. Its reduced denominator $Q$ satisfies
$$
 X^{\varepsilon-\rho/8-o(1)}
        \le Q\le 2^j\le X^{-\rho/2}\prod_{i\in S}P_i .
$$
For $|S|\ge2$ apply (2)–(3) of the
[multilinear estimate](paired-proper-middle.md#2-a-multilinear-estimate)
to obtain a power saving, uniformly with all the lower terms.
The weights include only separate prime conditions after splitting
the record congruences as in that proof.

For $S=\{i\}$ the phase is linear on a **prime** variable.
The restrictions on this variable within the box are congruences
modulo $X^{o(1)}$, including its two-adic valuation restriction.
Expand these additively, at cost $X^{o(1)}$. For each resulting
rational frequency the reduced denominator $Q'$ differs from $Q$
by a factor between $X^{-o(1)}$ and $X^{o(1)}$. In particular
$$
              X^{\varepsilon/2}\le Q'\le P_i X^{-\rho/3}.
$$
For clarity use the [Vaughan identity](paired-odd-linear.md#from-intervals-to-primes)
there with cutoff $U=X^{\rho/20}$. The short-variable terms
have outer variable $l\le U^2<Q'$. Their inner geometric sums
on any subinterval are bounded by $Q'$ since the frequency
times $l$ is nonintegral. Thus their total is
$O(U^2 Q'\ln^2 X)$. In the last convolution the two dyadic
scales $M,N$ are $\gg U$ with $MN\asymp P_i$. Cauchy in one
variable and expansion in the other bound the normalized
square by
$$
         X^{o(1)}
           (1/M+1/N+1/Q'+Q'/(MN)).
$$
Indeed the inner restriction is an interval after fixing the
outer pair. Sum the geometric bound for its frequency over
outer differences in periods of $Q'$. Both estimates save a
power. Prime powers cost $O(\sqrt{P_i}\ln^2 X)$, and partial
summation removes the prime logarithm. This controls even a
term $\varphi(a/v)(p_i-1)$ when $p_i$ is the only remaining
exposed prime.

In every case the normalized saving is $X^{-c(\rho)}$ for
fixed $\rho$. As in the
[record summation](paired-proper-middle.md#3-adaptive-record-and-bits),
apply the bounded record truncation before any Fourier expansion,
with all extra fields of $\mathcal D$ held fixed as parameters.
The tests below have $X^{o(1)}$ modes of bounded coefficients
per formal evaluation. At most $X^{o_\rho(1)}$ choices of boxes,
valuations and split residues occur, and there are
$O_\rho(X/\prod_i P_i)$ possible cofactors for a box tuple.
Thus the contribution of these modes is $o_\rho(1)$, provided
each has a nonzero active coefficient in (5). Errors of initial
restrictions are charged on the bounded original test, once.
Finally decrease $\rho$ to zero.

## 4. All masks, including masks with exponentially many choices

Take $|c_d|\le H=P^{o(1)}$, and $|c_0|\le X^{o(1)}$.
If $|c_0|>H$, every nonempty sum (5) has constant sign.
Otherwise the [no-relation lemma](paired-divisor-family.md#2-an-integer-relation-bound)
applied to divisors of $B_a$ at height $2H$ gives
$$
          C_S=0\ \text{at all active }S
            \quad\Longrightarrow\quad c_d=-c_0
                                    \quad(d\in\mathcal I).
$$
We impose this only on $B_a$, a restriction on the cofactor.
The bad set of cofactors is negligible by the same lemma
for $b_\infty$. The coefficient vector of the difference of
two distinct nonempty masks is nonconstant, after multiplication
by $\sigma l$, so the displayed obstruction cannot occur.

More precisely, put
$$
 \Delta_D=\max_{S\ne S',\ S,S'\ne\varnothing}
      \left|\mathbb E\left[
            e\left(l\sum_{d\in\mathcal I}
              (\mathbf1_S(d)-\mathbf1_{S'}(d))Y_d\right)
                                \mid D\right]\right|.
$$
Then $\mathbb E\Delta_D=o(1)$. Choose the maximizing masks
and a rotation separately on each record and each digit of
$Y_0$. The test uses just one pair of masks per digit. To
justify opening this choice, first obtain mean conditional
uniformity of $[Y_0]_q$ given $\mathcal D$ by the one-coordinate
proof in §3 with $c_0\ne0$. Its full coefficient is nonzero
with probability tending to one since there is a prime factor
in $(P,Z]$ with high probability. More generally angular
neighborhoods of radius $2^{-2(q+B^2)}$ of the digit boundaries
have negligible probability by the same estimate at depth
$2(q+B^2)$. Convolve the digit indicators in $Y_0$ with one
Fejér kernel of order $2^{3(q+B^2)}$. The combined test remains
bounded by one, with error $o(1)$ by the boundary estimate and
kernel tail. Every resulting mode is covered by (5). Without
the additional digit, $c_0=0$ so even a constant nonzero vector
of differences is allowed.

For any $M$ selected masks the Gram norm of the single-site deletion
characters is at most $1+(M-1)\Delta_D$. Consequently the
$\ell^2$ norm of the vector of their absolute correlations
against a common unit-bounded weight is at most
$1+\sqrt{M\Delta_D}$. For the precise threshold form (2), use
instead the weighted Gram inequality
$$
       \sum_S b_S|z_S|\le\|b\|_2+\sqrt{\Delta_D}\,\|b\|_1
                           \qquad(b_S\ge0)
$$
for these single-site correlations $z_S$, by inserting aligning
rotations before Cauchy. Take $b_S=(|z_S|-\sqrt{\Delta_D})_+$.
The error in passing to actual deletion correlations is at
most twice the conditional probability of isolation failure.
This proves (2).


## 5. Polynomial digits in all groups

For one group $\mathcal I_u$, use frequencies of height
$H_1=2^{3s}$ on its coordinates and on $Y_0$. In the full
coefficient $C_{[k]}$, every group term has complementary
divisor $ur$ with $r>1$ supported on primes above $P_*$.
Consequently their total after division by $\varphi(a)$ is
bounded by $|\mathcal I_u|H_1/(P_*-1)=P_*^{-1+o(1)}$.
The coefficient from $c_0\ne0$ has absolute value at least
$P_*^{-1/2}$ after the same division. Indeed with probability
$1-o(1)$ some prime in $(P,P_*^{1/2}]$ divides $n$, by the
first two moments, and every such prime divides $a$. Thus the
full coefficient is nonzero if $c_0\ne0$. If $c_0=0$, choose
any active $S$ with a nonzero group frequency. Dividing (5)
by $\varphi(a/u)$ leaves a combination of $1/\varphi(r')$
on distinct $r'\mid a$ supported above $P_*$, allowing
$r'=1$ when $S$ is proper. The same no-relation lemma at
lower endpoint $P_*$ and height $H_1=P_*^{o(1)}$ makes it
nonzero. Its good event holds simultaneously for all $u$.

To obtain the maximum over groups **after** seeing $[Y_0]_q$,
at each digit choose a group and a test set of its output
words attaining positive excess over uniform. Multiply by the
indicator of that digit and sum over digits. Enlarge the
individual unions of boxes by $2^{-5s/2}$ per coordinate and
convolve with the product Fejér kernels of order $2^{3s}$.
Since the enlarged digit intervals overlap at most twice and
use the same smoothing kernel in that coordinate, the sum is bounded by three
for large $X$, including division by the kernel mass in the
enlarging box.
The extra product-Haar mass, summed with the enlarged interval
length of each total digit, is
$O((1+\max_u|\mathcal I_u|)2^{-s/2})$, as are the kernel tails.
The first-coordinate probabilities agree with Haar up to
vanishing summed error by the one-coordinate estimate of §4.
The centered test has at most
$2^{2s}\exp(O(s(1+\max_u|\mathcal I_u|)))=X^{o(1)}$
modes on typical records. Thus §3 gives the asserted maximum
conditional TV. Coupling separately in each group, with the
same maximum TV and isolation errors as upper bounds, proves
(3) by the information inequality in the linked proof.

## 6. Restoring arbitrary affine twists with two classes

The digit result of Section 5 remains valid with **arbitrary
separate real affine twists** in $n$ after one split per group.
Choose the twist on the total using $\mathcal D$ before reading
its word. The group and the twists on its individual terms may
also use that word. Record the
two largest distinct prime factors $p',p''$ in $(Z,X^{\varepsilon/8}]$
by box index only. Use a grid boundary at the upper endpoint.
Both exceed $X^\delta$ off a loss tending to zero in the
iterated limits, by the two divisibility moments. In each group
split the complementary divisors according as $p'$ divides
them or does not. The conclusion of §5 holds for each class
with the same type of conditional maximum. The count (3)
therefore still holds with twice as many groups.

Indeed in either class there is an active proper set
$S_0=[k]\setminus\{i\}$ carrying no class term, using $p_i=p''$
for the containing class and $p_i=p'$ otherwise. It is active
since $a\le X^{\rho/8}$ and $p_i\le X^{\varepsilon/8}$.
Allow an arbitrary affine phase in addition to the preceding
mode. In the basis $\prod_{i\in S}(p_i-1)$ subtract the full
coefficient $C_{[k]}$ from every $C_S$, absorbing
$hC_{[k]}\prod_i p_i/2^j$ and the linear twist into
$\Lambda\prod_i p_i$. Some active proper difference coefficient
is nonzero. In fact
$$
 C_{S_0}-C_{[k]}=c_0\varphi(a)-
          \sum_{d\ {\rm in\ the\ class},\,d\mid a}c_d\varphi(a/d).
$$
The second term is $o(\varphi(a))$ as in §5, and if it vanishes
with $c_0=0$, the full coefficient is zero so §5 applies directly.

Let $U=\prod_i P_i$ and take a reduced Dirichlet approximation
$A/d$ to $\Lambda$ with $d\le UX^{-\xi}$ and error at most
$2X^\xi/(dU)$, for a sufficiently small fixed $\xi>0$ depending
on $\rho$. If $d\ge X^\xi$ use the full multilinear bound (3)
in the middle-bit proof. Otherwise take the maximal active
proper set with nonzero difference and fix all variables outside
it. The rational top coefficient formed with $A/d$ has denominator
between $Q/d$ and $Qd$ for $Q$ as in §3 applied to that difference.
The approximation error times the active product of scales is
$O_\rho(X^\xi)$. In (2) of the middle-bit proof this costs
$O_\rho(1+X^\xi)$ on the powered mean by perturbing the last
linear sums. For a singleton it costs the same on the unpowered
sum by partial summation. Taking $\xi$ sufficiently small compared
with $\delta,\rho$ leaves a power saving in either case.
The split is relevant since summing over all exposed prime
subsets at a fixed cofactor can itself produce an affine function.


## 7. All active words at once, even given the site total

There is also an **unsplit** bit theorem, using the
[weighted relation idea](paired-family-depth.md#3-the-weighted-relation-bound).
Let $s=o(B)$ and $q=o(m)$, both nonnegative integers. Then
$$
 \boxed{\quad
  ([Y_0]_q,([Y_d]_s)_{d\in\mathcal I})
   \quad\text{has mean conditional TV }o(1)\text{ from
   independent fair words given }\mathcal D .
 \quad}                                                        \tag{6}
$$
One may apply a common arbitrary odd multiplier and separate
rotations chosen on $\mathcal D$. The same record includes
the valuations and the factor boxes in §1. The total can be
read much deeper than the individual words, despite (1).

In particular, for $s\to\infty$, $s=o(B)$, use $2s$ in the
individual coordinates of (6). The [information inequality (4)](paired-divisor-family.md#5-bits-after-deletion-and-additional-observations) gives $O((s+w)/\lambda^2)$ exceptional singletons
**in total** among all active indices at any fixed TV tolerance
$\lambda>0$, on typical records after revealing $[Y_0]_q$.
There is no loss for groups. The same rank conclusion holds
for masks of size at most $o(2^s)$ because the rounding cost
in the information argument is then still negligible.

### Replacing each exposed block by one independent Haar angle

For the proof work on the common retained boxes in §§2–3.
We may require $m^{.5}\le|\mathcal I|\le\tau(b_\infty)\le m^{.75}$.
Use a bounded test of all words, convolved on the circles with
the product of Fejér kernels at orders $m^5 2^s$ on each individual
term and $m^5 2^q$ on the total (round up). The resulting
Fourier list has length $X^{o(1)}$. The smoothing error is
negligible. In detail the probability of a displacement greater
than $m^{-2}/2^s$ on an individual coordinate is $O(m^{-3})$,
and similarly at depth $q$. Each marginal has probability
$O(m^{-2})$ of being within that distance of a boundary, up to
the summable errors on retained boxes. To see this use the
doubled boundary strips convolved with the same kernel as a
majorant up to a factor $1+o(1)$. Their nonzero modes all have
nonzero active coefficient in (5). One may sum these tests
before record expansion, paying at most $O(m)$ times the
factorial error, still negligible. Discarded inputs are paid
for once on the bounded original test.

For each active $S$ put
$$
        d(S,v)=v\prod_{i\notin S}p_i,\qquad
        k_v=\varphi(B_a/v),
$$
where $v\mid B_a$ and $d(S,v)>1$. Give this block a fresh
independent Haar angle $x_S$. In the smoothed test one can
replace its individual angles by $\sigma k_v x_S$ and the total
angle by
$$
              \omega+\sum_{S}\left(\sum_{v} k_v\right)x_S .   \tag{7}
$$
Here rotations are put back separately and $\omega$ is the
actual contribution of the inactive terms to the multiplied
total. It can be kept pointwise, even with a huge multiplier.
Indeed the projection onto these variables kills exactly the
modes with some $C_S\ne0$, since
$\varphi(a/v)=\varphi(a/B_a)k_v$. The other modes agree
pointwise before and after the projection. More explicitly put
$$
 x_S^0=h2^{-j}\varphi(a/B_a)\prod_{i\in S}(p_i-1),
 \qquad K_S=\sum_v k_v,\qquad
 \omega=hY_0-\sum_S K_S x_S^0 .
$$
For the smoothed test $f$ incorporating rotations, apply the
record expansion to the single bounded difference
$F(x^0)-\int F(x)\,dx$, where
$$
 F(x)=f\left(\omega+\sum_S K_S x_S,
                          (\sigma k_v x_S)_{S,v}\right).
$$
Recompute $\omega$ with the chosen multiplier on each formal
record. Modes with every $C_S=0$ cancel identically in this
difference. All other modes enter with their original phase,
including the actual inactive contribution, so their total
integral is negligible by Section 3. This avoids any assumption
that the exposed blocks are arithmetically independent given
the inactive terms.

### Bounding the Fourier tail in the total angle

Write $D_*=2^s=m^{o(1)}$. For one block let
$K_S=\sum_v k_v$. The vector of its individual words as a
function of $x_S$ is constant on at most $D_* K_S$ intervals
of the circle, with any fixed rotations. For any nonzero
frequency $l$ of the total, the complex masses of all these
word patterns under the weight $e(lK_S x_S)$ have sum of
absolute values at most
$$
                    \min(1,D_*/(\pi |l|)).
$$
Indeed the integral on each interval is bounded by
$1/(\pi |l|K_S)$. The same holds after the independent Fejér
rotations. Since (7) uses independent angles, these bounds
multiply across blocks when testing with any bounded function
of all the patterns. There are at least two nonempty blocks
by the two prime choices in §6 and the existence of a prime
in $(P,Z]$ in $a$. Hence frequencies $|l|>m^{.1}$ cost in
total $O(D_*^2 m^{-.1})=o(1)$, uniformly in $\omega$ and $q$.
This estimate is why the total need not have small depth.

### Low frequencies and the shifted relation count

Fix $|l|\le m^{.1}$. Use the Fourier expansion on the individual
circles after extracting that total frequency. At integer
frequency vector $(c_d)$ the absolute coefficient is bounded
by $\prod_d W(c_d)$ with
$$
 W(c)=\mathbf1_{|c|\le\lceil m^5 D_*\rceil}
             \left|\frac{\sin(\pi c/D_*)}{\pi c/D_*}\right|,
                 \qquad W(0)=1 .
$$
Indeed integrate over the digit boxes and sum absolute values
of the box integrals. Every surviving vector obeys in each
active block the relation
$$
              \sum_v (l+\sigma c_{d(S,v)})k_v=0.               \tag{8}
$$
Write $a_d=l+\sigma c_d$. The case all $a_d=0$ at $l=0$ gives
the desired Haar main term. At $l\ne0$ its weight is at most
$\exp(-c|\mathcal I|/D_*^2)$ for an absolute $c>0$, using
the sinc bound. These terms sum to $o(1)$.

Let $E_l$ be the sum of weights of all minimal nonempty
relations on divisors $d\mid b_\infty$ of the form
$\sum_d a_d/\varphi(d)=0$, with $a_d\ne0$ on the support
and weight $\prod_{d\ {\rm on\ support}} W(a_d-l)$.
Any solution of (8) with nonempty support partitions into such
minimal relations, since each block uses a common removed
prime product. Dropping the weights on zero entries can only
increase the estimate. Thus the other terms have total weight
at most $\exp(E_l)-1$.

For clarity, on one common good set of probability $1-o(1)$,
$$
           \mathbb E\,\mathbf1_{\rm good} E_l
                       \le m^{.75-1+o(1)}                     \tag{9}
$$
uniformly in $l$. Use the counts $N_k\le A+k$ of the
[no-relation proof](paired-divisor-family.md#2-an-integer-relation-bound)
for all prime factors above $P$, with $A\to\infty$ so slowly
that $2^A(s+\ln B)=o(B)$. Also use squarefreeness and the
bound $m^{.75}$ on the divisor count. Remove the common factor
of the indices of a minimal relation. This gives at most
$m^{.75}$ lifts for a given primitive relation. In the latter
take the largest prime $p$ appearing, say
$P^{2^k}<p\le P^{2^{k+1}}$, and let $d_0$ be the product of
the other primes. For fixed $d_0$ keep $p$ symbolic.
The weight sum of all coefficient arrays is at most
$$
       (1+O(D_*\ln m))^{2^{A+k+1}}=P^{o(2^k)}.
$$
This uses $\sum_a W(a-l)\ll D_*\ln m$ regardless of the
shift, including when the unit divisor is present. Each
minimal array fixes at most one $p$ by the equation
$C+D/(p-1)=0$ with both constants nonzero. Charging divisibility
by $d_0 p$ at cost $O(1/(d_0p))$ and summing $1/d_0\ll 2^{k+1}$
in total by the Euler product proves (9).

In particular $\sum_{|l|\le m^{.1}}E_l=o(1)$ in probability.
On this event the corresponding exponential bounds also sum
to $o(1)$ after subtracting one each. The exceptional inputs
are charged on the bounded projected test, **after** the
projection, so this last good event need not be determined
by the boxes. This proves (6).

The common depth $o(B)$ is sharp in order. For $s\ge cB$
with fixed $c>0$, with probability bounded below there are
$k$ prime factors in $(P,P^2]$ for any fixed $k$, by the CRT
factorial moments. For their product $b'$ all the nonunit
divisors are active and the corresponding angles are multiples
of one angle by $\varphi(b'/v)$. Their grid cuts the circle
into at most $2^s b'$ intervals. Under independent uniform
digits the mass of those patterns is at most
$P^{2k}2^{-s(2^k-2)}=o(1)$ on choosing $k$ sufficiently large.
The record identifies these primes.


## 8. Arbitrarily large masks at small depth

In fact for $s=o(B)$ and $w=m^{o(1)}$ the exceptional masks at
fixed positive TV tolerance have binary rank $O_\lambda(1+s+w)$
**without a restriction on mask size**. Retain the digit
$[Y_0]_q$ for any $q=o(m)$. This extension uses §4 directly.

Take $M=m^{o(1)}$ and any family of at most $M$ masks independent
over $\mathbb F_2$ modulo the span of the all-ones vector. For
$L=o(B)$, their $L$-bit **sums**
$$
            \left[\sum_{d\in S} Y_d\right]_L
$$
have $o(1)$ mean conditional TV from independent uniforms given
$D$, even maximizing over such families inside the mean.
Indeed apply the adaptive majorant of §5 on each $q$-bit digit
of the total. For a coordinate of depth $b=q$ or $L$, enlarge by
$2^{-b}/R$, convolve at order $\lceil2^b R^2\rceil$ with
$R=(M+1)^2\exp(\sqrt B)$. The total excess and tail errors
are $O((M+1)/R)$. There are $X^{o(1)}$ modes including the
sum over total digits, and the induced vector $c_d$ has
height at most $M\lceil 2^L R^2\rceil=P^{o(1)}$. A nonzero
linear combination of the masks cannot be constant over the
integers, by the odd minor of the augmented matrix. Consequently
every nonconstant mode has some nonzero (5), by §4.

Use $L=2s+C_\lambda$ with a sufficiently large fixed integer
$C_\lambda$. Apply the information inequality to these sums
instead of the individual words, revealing $[A]_L,W$. Rounding
now costs at most $2\cdot 2^{-L}$ in circular distance per mask,
hence $O(2^{s-L})$ in TV error by the same boundary argument.
Choose $C_\lambda$ so this costs below $\lambda/4$. Outside
$o(1)$ probability the additional common coupling and isolation
errors are below $\lambda/4$. Thus an independent family modulo
ones of exceptional masks of cardinality at most $M$ has size
at most $2(\ln2)(L+w)/\lambda^2$. Take $M$ just above this bound
and add one dimension for the all-ones vector. This proves the
claim. The estimate still allows a particular isolated index,
or the intact comparison, to be exceptional.

## 9. Every proper partition gives two long words

For **every** nonempty proper subset of the active terms chosen
using $\mathcal D$, its signed sum and the signed sum of its
complement have jointly uniform words of any prescribed depths
$o(m)$ in mean conditional TV given $\mathcal D$. There is no
restriction on the fraction placed in either part. In particular
we can single out a prescribed rank or the largest term. Use
defaults on the negligible event of fewer than two active terms.

More generally take any nonconstant integer array
$(e_d)_{d\in\mathcal I}$ of height at most $H=P^{o(1)}$.
One may choose the array using $D$, **after** reading $q=o(m)$
bits of $Y_0$. Then any $s=o(m)$ leading fractional bits of
$\sum_d e_d\,\sigma Y_d$ are uniform up to $o(1)$ mean conditional
TV given $D$. The same result holds with a common odd multiplier
on both angles, chosen before the reading. Here $H$ is a height
bound, unrelated to the original progression step.


Use the retained boxes of Sections 2–3
at fixed small $\rho$. Denote the exposed primes by $p_i$,
$1\le i\le k$, and the part of the cofactor $a$ above $P$
by $B_a$. Keep a prime in $(P,Z]$ and an exposed prime
$p_i\le X^{\varepsilon/8}$, as in Section 6. The losses vanish
in the iterated limit. The block indexed by $[k]$ and that by
$[k]\setminus\{i\}$ are both active and nonempty. Require
squarefreeness above $P$ and the height-$2H$ no-relation condition
on divisors of $B_a$, as allowed by
[the divisor criterion](paired-divisor-family.md#2-an-integer-relation-bound).

We can additionally impose
$$
                  (B_a,\varphi(B_a))=1 .
$$
Indeed an offending prime pair would satisfy $P<p<p'$, $pp'\mid n$
and $p'\equiv1\pmod p$. Even counting integers for $p'$ costs
$$
 \ll \sum_{p>P}\frac1p\sum_{1\le h\le4X/p}\frac1{1+hp}
 \ll (\ln X)\sum_{p>P}p^{-2}\ll\frac{\ln X}{P\ln P}=o(1)
$$
by the prime counting upper bound. This new restriction depends
only on $a$.

For **any** $0<|l|\le X^{o(1)}$, $|c_0|\le X^{o(1)}$ consider
the phase $c_0Y_0+l\sum_d e_d\,\sigma Y_d$.
In an active block $S$, equation (5)
after division by $\varphi(a/B_a)$ is
$$
 c_0 K_S +l\sum_{v'} e_{d(S,v')}\varphi(B_a/v'),
 \qquad K_S=\sum_{v'}\varphi(B_a/v').
$$
Here $v'\mid B_a$ with $d(S,v')>1$. For a proper block
$K_S=B_a$, while $K_{[k]}=B_a-\varphi(B_a)$. If every coefficient
vanished, $c_0/l$ times both these coprime integers would be
integral. Thus $c_0/l$ is an integer of modulus at most $H$.
Dividing by $l$ and using the height-$2H$ condition in each
block forces $e_d=-c_0/l$ for every active index. This is
impossible by nonconstancy.

Thus every nonconstant mode in this two-angle problem is covered
by Section 3. For $l=0$ and $c_0\ne0$ the full block already
suffices. Apply the digit argument in Section 5 to a test set of
output words chosen for each total digit. At each of the two depths
$b=q,s$ enlarge by $2^{-b}/m$ and use a Fejér kernel of order
$\lceil m^2 2^b\rceil$, dividing by its mass in that radius.
Summing over the total digits costs only bounded overlap, and
the Haar excess is $O(1/m)$. The total mode count is $X^{o(1)}$.
This proves the conditional statement.

For the partition result fix its choice on $\mathcal D$.
Give the two parts frequencies $l_1,l_2$ and absorb $\sigma$ in
their signs. On the active blocks this is the calculation above
with $e_d$ the indicator of the first part, $l=l_1-l_2$ and
$c_0=l_2$. When $l=0$ a nonconstant mode still has $c_0\ne0$.
The inactive terms do not enter the phase and do not change
any active coefficient. Hence Section 3 and the same two-coordinate
majorants prove joint uniformity, also with a common odd multiplier.
This joint assertion conditions on $\mathcal D$ alone. Given the
total word as well, the two parts can be strongly dependent.

## 10. Adaptive middle bits with separate odd multipliers

Let $V=V(n)$, $Z_*=\sum_{d\in\mathcal I}e_d\varphi(n/d)$, with
integer $|e_d|\le H=P^{o(1)}$ and nonconstant $e$ on the active
indices. Use $\mathcal D$ of Section 1. For each
of $V,Z_*$ use its own arbitrary odd multiplier and integer translation.
Read $o(m)$ distinct bits per number at positions $J-1$ numbered from zero with
$$
             \epsilon' m\le J\le j+o(m)
$$
for fixed $\epsilon'>0$. This includes any $o(m)$ leading fractional
bits of both $2^{-j}V$ and $2^{-j}Z_*$. The answers are independent
fair bits up to $o(1)$ mean conditional TV given $\mathcal D$.

The $V$ parameters may depend on $\mathcal D$. Choose the mask
and the $Z_*$ parameters **after** any initial queries of $V$ and
before the first query of $Z_*$. All positions may be chosen after
previous answers, also interleaving queries once the mask is fixed.
The precise comparison is with the same decision tree driven by
independent fair bits, with a uniform $o(m)$ bound on path length.
In particular the conditional TV for a subsequent fixed-length
$Z_*$ word remains small in mean after the initial $V$ transcript,
even maximizing over the subsequent mask choice inside that mean.

### Minimum valuation of an active coefficient

Use the retained boxes of Section 9 with the no-relation bound
at height $2H$. On active blocks form two integer columns
$$
 A_S=\sum_v\varphi(a/v),\qquad B_S=\sum_v e_{d(S,v)}\varphi(a/v),
$$
over the allowed $v\mid B_a$. They have rank two. Indeed if
$B_S=rA_S$ throughout, dividing by $\varphi(a/B_a)$ shows both
$r B_a$ and $r(B_a-\varphi(B_a))$ are integral. Coprimality gives
$r\in\mathbb Z$ and the weighted averages give $|r|\le H$.
The no-relation condition then forces $e_d=r$ throughout.

Take a nonzero two-row determinant $D_0$, so $|D_0|\le 2Ha^2$.
For any integers $u,v$ with at least one odd the adjugate gives
$$
 r_*:=\min_S v_2(uA_S+vB_S)\le v_2(D_0)
                            \le (\rho/4+o(1))m .
$$
Fix all primes outside a minimizing $S$. Every strict superset
is active and contributes an extra even factor $p_i-1$, so the
top coefficient retains **exactly** valuation $r_*$. For the
phase $(uV+vZ_*)/2^J$ its reduced denominator therefore lies between
$X^{\epsilon'/2}$ and $X^{-\rho/3}\prod_{i\in S} P_i$ for fixed
sufficiently small $\rho$. This gives the prime or multilinear
saving of Section 3 even for unbounded numerators.

Use bounded record truncation on a centered test of the transcript.
On each formal record expand into at most $2^{o(m)}$ paths. Each
path is a product of bit indicators with fixed choices on that
path. Its all-constant term is the fair path probability.
Expand the remaining Walsh products by
[the middle-bit argument](paired-proper-middle.md#3-adaptive-record-and-bits).
Their Fourier absolute cost is $X^{o(1)}$. At the largest used
$J$ at least one numerator is odd, even after the two independent
odd multiplications. Thus the saving sums as required. This
argument requires no smoothing. At formal records the rules extend by selecting
any valid mask, or using zero for invalid records. The total
constant contribution cancels by centering under the fair tree.

One cannot permit an arbitrary extra observed bit before choosing
a single mask. For instance choose $e$ or $-e$ according to the
first fractional bit of $2^{-j}Z_*$ so that the chosen angle lies
in the first half-circle, except for the negligible boundary.
Nor is simultaneous independence of all differences asserted.

The same proof applies to any fixed number $r$ of such sums,
including the total if used, when their columns on the active
blocks have rank $r$ on every retained box and path. Use one
multiplier and translation per sum, fixed before its first query.
A nonzero $r$-row minor is bounded by $r!(Ha)^r$. Choose
$\rho$ sufficiently small in terms of $r,\epsilon'$ and apply
the adjugate as above. Independence of the original masks alone
does not ensure this rank condition, since terms sharing a
single block are all multiples of the same monomial.

The [finite check](experiments/paired_active_divisors.py) tests
(5) and extracts the top coefficient by exact mixed differences.
It covers maximal monomials with one, two and three variables,
and exhibits two collisions without the relation hypothesis.
