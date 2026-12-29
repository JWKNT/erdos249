# Many complete inputs on one side and both opposite columns

We keep a growing number of complete inputs on one side
of the odd pairing together with **every** input on the
opposite side. One address can be prescribed at any
fixed fraction of the first $.944m$ slots. We take
further addresses from any set of sufficiently many
slots. For just one further address, every choice works,
including adjacent slots or the same slot in two columns.

On an arithmetic event the phase has almost a full word
of conditional entropy. This gives a strict bound below
one at the original first harmonic. The argument leaves
uncontrolled other full inputs in the middle of the
marked side, so it still permits agreement of the
intact list with its true omission.

## 1. Statements

Use the trial, strict pairs, steps and columns of
[Interior Pair §1](paired-intact-interior-pair.md)
with $H=2h$, $x=t+Hr$, $\gamma=.1/\ln2$,
$m=1+\lfloor\log_2 X\rfloor$, $N=\lfloor X^{.8}\rfloor$.
Take every row $N\le r<2N$ and any interval of
$\gg X$ consecutive scan starts $t$, both uniformly.
Write $e(v)=\exp(2\pi i v)$ and $L$ for the original
cutoff. Use the complete proper-divisor sum
$$
 V(y)= y F_P(y)-\varphi(y)-\chi_P(y),\quad
 F_P(y)=\prod_{q\le P,\ q\mid y}(1-1/q),\quad
 \chi_P(y)=\mathbf1_{(y,\Pi)=1}
$$
where $P=m/10$, $q$ runs over primes and
$\Pi=\prod_{q\le P}q$.

Fix $0<\eta<.01$, and choose distinct addresses
$$
 \begin{gathered}
    n=x+u h+s,\qquad
    n_i=x+u_i h+s_i=n+\Delta_i\quad(1\le i\le a),\\
    u,u_i\in\{0,1\},\qquad
    \eta m\le s\le(.8+\gamma-\eta)m,\qquad
    1\le s_i\le L .
 \end{gathered}
$$
Consider
$$
    Z=\varepsilon 2^{-s}V(n)
       +\sum_{i=1}^a\varepsilon_i2^{-s_i}V(n_i)+Y(x+G)
                                                        \tag{1}
$$
with any signs $\varepsilon,\varepsilon_i\in\{1,-1\}$.
Here $Y$ is any real function independent of $t,G$,
chosen before sampling the gaps, possibly from a
prescribed $X^{o(1)}$-size menu, and allowed to depend
on the other deterministic parameters. For example,
take
$$
             Y(y)=\Delta_h\sum_{j=1}^L 2^{-j} V(y+j)
$$
and the original signs, thus retaining both complete
opposite columns. The assertions hold also after
interchanging sides.

Fix $C_0>0$. Use the record $\mathcal R$ of valuations
at primes $q\le 2^{4J}$, capped at
$1+\lfloor4J\ln 2/\ln q\rfloor$, of at most $C_0J$
prescribed integer affine forms of the row $r$ as in
[Site Pair §1](paired-intact-site-pair.md). These
forms may depend on $t,G$. Include $r\bmod 2^J$.
Use either of the following ranges for sufficiently
small positive constants $c_0,c_1$.
$$
 \begin{array}{c|c}
                  J & a \\ \hline
  \lfloor\sqrt m/\ln m\rfloor & 1\le a\le c_1\sqrt m\\
  \lfloor c_0\sqrt m\rfloor & 1\le a\le c_1\sqrt m/\ln m .
 \end{array}
$$

**Theorem.** There are fixed $\nu,c_2,c_3>0$ and
events $\mathcal A$ specified in §3 with the following
properties. Outside a vanishing fraction of the strict
pairs, uniformly in the choices above and all lists
of size $\le H_0$, for $D=\lfloor\nu m\rfloor$,
$$
 \Pr\{\mathcal A,\ \lfloor2^D\{Z\}\rfloor\in
                  \operatorname{list}(t,\mathcal R)\}
                    \ll H_0 2^{-D}+\exp(-\Omega(m/J)).         \tag{2}
$$
For $a=1$ **every** second address gives
$\Pr(\mathcal A)\ge c_2$. In general, from any
set of $M\ge a^2/c_1$ further addresses at least a
fraction $(c_2/a)^a$ of the $a$-tuples of distinct
addresses satisfy
$$
                  \Pr(\mathcal A)\ge (c_2/a)^a .              \tag{3}
$$
Thus this conclusion applies even inside any interval
of $\lceil a^2/c_1\rceil$ consecutive available slots.
The sets of addresses and slots are fixed outside the
averages.

At such tuples the word in (2) has conditional entropy
$D-O(a\ln(2a))$ bits given the record and start on
$\mathcal A$, and
$$
     \mathbb E_{t,\mathcal R}|\mathbb E(e(Z)\mid t,\mathcal R)|
                                      \le 1-(c_3/a)^{3a}.
$$

## 2. A physical selection at the first address

We use [Marked Slot](paired-intact-marked-slot.md)
with a pool of primes
$$
            X^{.4}<p\le X^{.41} .
$$
Fix a sufficiently large constant $C$ and write
$n=pz$. We exhibit a selection $\mathcal S$ of these
factorizations depending only on the physical integer
$n$ and the deterministic trial parameters, independent
of $t,r,G$. Define
$$
     D_*(n)=\mathbf1_{2X\le n\le3X}\,
                  \#\{(p,z)\in\mathcal S:n=pz\}\le2 .
$$
Our selection will satisfy, for some fixed $\sigma>0$,
$$
 \sup_{\alpha\in\mathbb R}
  \left|\mathbb E_r D_*(t_0+Hr)
   e\big(k2^{-s}V(t_0+Hr)+\alpha r\big)\right|
                                      \ll X^{-\sigma}          \tag{4}
$$
for **all** integers $t_0$, $1\le|k|\le X^\sigma$.
In this formula take the summand zero outside the
displayed physical support.

### Changes to Marked Slot

Require $(n,H)\le m^C$, $p\nmid z$, and impose the
arithmetic restrictions of Marked Slot §2 or §7
according to the depth $s$. Omit the requirement
that $z$ avoid other pool primes. We only need $V$,
which on this support satisfies
$$
    V(n)=p(z F_P((n,H))-\varphi(z))+\varphi(z)-\chi_P(n).
$$
Any requested tolerance in the restrictions of that
paper is available here. Section 3 will choose it
small but fixed.

Once this formula is substituted, drop the restriction
$p\nmid z$ in the resulting expression. The total cost
is at most $\sum_p(1/p^2+1/N)\ll X^{-.38}$ uniformly,
since $(p,H)=1$. The remaining conditions on $z$ are
independent of $p$.

There is no need for an endpoint restriction on $p$
in the selection. Keep the **exact** physical product
inequalities throughout §§2–7 of that proof. At fixed
$d$ and interval of $q$ in the lower case, or fixed
interval of $z$ in the upper case, all possible $p$
still lie in an interval of length $O(\tau Q)$,
where $Q$ denotes the current dyadic prime size and
$\tau=HN/X$. Apply Cauchy on this entire interval to
remove the $p$ weights. The resulting geometric
sums run over intersections of two intervals, one for
each of the two values of $q$ or $z$. They have
the identical bounds. This also covers arbitrary
$t_0$ by intersection with $[2X,3X]$.

To see (4) suppose the modulus is $X^{-o(1)}$ along
a sequence with $1\le |k|\le X^{o(1)}$. Split $p$
dyadically at polynomial cost in $m$. Write
$Q=X^{.4+\beta}$ with $-o(1)\le\beta\le .01$.
We use the original argument with summation weight
$1$ instead of $p/(2Q)$, dividing the sums just by $N$.
In Marked Slot §§2–6, $R_p=X^{.2+\beta+o(1)}$,
$R_q$ unchanged, $d q=X^{.6-\beta+o(1)}$. Thus the
volume estimate used before its (3) is still polynomial
and $R_p\prod L_i\gg X^{.8-\theta-a+o(1)}$ as there.
The weaker upper bound $X^{-.2+o(1)}$ for $1/R_p$
is unnecessary here. All four counting arguments
following (5) and the contradiction remain unchanged.
The composite crossing at $X^{.24}$ remains possible
by $z>X^{.58}$ and the same small-part bound.

In Marked Slot §7 we have $Z=X/Q$,
$R_z=X^{.4-\beta+o(1)}$, $R_p$ as above, and
$$
  X^{-.2-\beta+\eta+o(1)}\le B_0\le X^{\delta-\beta+o(1)}.
$$
Cauchy now gives precision $X^{-.2-\beta+o(1)}$,
so (10), (11), the count over endpoints and the
resulting contradiction apply as stated. This rules
out the sequence and proves (4), including a fixed
positive exponent on $k$ by diagonalization.

## 3. Positive mass with large primes on further addresses

Fix $0<\beta_*<.01$ sufficiently small after $\sigma$
and put $\beta_0=\beta_*/a$. Use the event
$$
   \mathcal A=\{ D_*(n)>0,\quad
    n_i=b_i l_i,\quad 1\le b_i\le X^{\beta_0},
                   \quad l_i\ {\rm prime}\quad(1\le i\le a)\}.
$$
In (2) the vector $\mathbf b$ may be revealed in
addition to the record. First consider just one
further input $n'=n+\Delta$ and the event
$D_*(n)>0$, $n'=b l$ with $1\le b\le X^{\beta_0}$
and $l$ prime.
The representation of $n'$ is unique. We verify that
for fixed arithmetic selections independent of
$\beta_0$, this event has probability $\gg\beta_0$
in the scan, for all steps and gaps. This independence
avoids a circular choice when using (4) with a sieve.

For fixed $r$, count representations $n=pz=b l-\Delta$
using only $p\nmid\Delta$ and without the other
arithmetic restrictions on $n$. Normalize
by the number of starts, and count with multiplicity
in $p$. The congruence on $l$ is one unit class
modulo $p$. The interval has length comparable to
$X/b$. As in Site Pair §2, Bombieri–Vinogradov applied
to $l$ gives mass
$$
 \left(\ln(.41/.4)+o(1)\right)(-\ln(1-\beta_0)).
                                                               \tag{5}
$$

Only boundedly many pool primes divide $\Delta$.
Relative to this measure the following counts apply.
Constants can be independent of $\beta_0$ in the
bounds before the $o(1)$ terms.

* For $d\le X^{.05}$ coprime to $b\Delta$, the condition
  $d\mid z$ gives one unit class modulo $pd$. Thus at
  fixed $b$ its probability in the main-term model is
  $1/\varphi(d)$. The sum of absolute errors over these
  $d$ and $p$, then over $b$ with the original
  normalization, is $O_A(m^{-A})$ for each fixed $A$.
  Indeed $pd\le X^{.46}<(X/b)^{.48}$ and $p$ is determined
  by $pd$, so the same theorem applies, with any fixed
  extra logarithmic loss allowed.
* For a prime power $q^v\le X^{.22}$, put
  $g=(b,q^v)$. The additional requirement $q^v\mid z$
  is impossible unless $g\mid\Delta$. Otherwise it
  prescribes one class modulo $q^v/g$, necessarily
  a unit for any contribution. Brun–Titchmarsh on
  $pq^v/g$ bounds its contribution at fixed $b,p$
  by $O(g/q^v)$ times the main term for these indices,
  since $pq^v\le X^{.63}$. The main weights for $b$
  are comparable to $1/(b\ln X)$.
  Averaging over $b$ gives probability $O((v+1)/q^v)$,
  since the relative harmonic mass of multiples
  of $q^j$ is at most $q^{-j}$.
* Prime powers with $v\ge2,\ q^v>X^{.22}$ and
  $q^v\mid n$ together cost $o(1)$, by discarding
  all arithmetic constraints and counting multiples
  along the starts. The same argument using the
  Euler sum in Fixed Resonance §2 handles
  $\nu_2(\varphi(z))>\lambda m$ at each fixed
  $\lambda>0$, since $\varphi(z)\mid\varphi(n)$.

Consequently $\mathbb E\ln(n,H)=O(\ln m)$, permitting
the cutoff $m^C$. The largest-prime exclusion in
Marked Slot §2 costs $O(\kappa)+o(1)$ by the second
estimate. Squares above $X^\xi$ and the repeat of $p$
cost $o(1)$. The expected log of the part through $X^\xi$
is $O(\xi\ln X)+o(\ln X)$, giving the same selection
as in that section. For the two required prime bands
use only primes not dividing $b\Delta$. The exclusions
cost $o(1)$ in the reciprocal sums uniformly at each $b$
because each band begins at a fixed power of $X$.
The first estimate therefore gives both factorial
moments with the same limits as the ordinary CRT model.
This completes the lower range.

For the upper range use the missed bands in Marked Slot
§7, temporarily using $a$ also for the exponent there, with the exponents chosen sufficiently small so that
all products in the Bonferroni proof, even with an extra
first power below the band, are at most $X^{.05}$.
Primes dividing $b\Delta$ within the bands do not
change the missed-band counts. Indeed a hit by such a
prime requires $q\mid\Delta$ since $q<l$, and these
primes in the bands have total hit probability $o(1)$
by the second count. Under the first count, the
independent-prime probabilities are $1/(q-1)$ instead
of $1/q$ at fixed $b$, with the same limiting band
masses and Bonferroni bounds.
The estimate on log mass through $X^{a/K}$ on
missing $(X^{a/K},X^a]$ also persists. Higher powers
have bounded log cost up to $X^{.22}$ by the second
count, and those above it have total expected log
cost $o(\ln X)$ by the third. First powers dividing
$b\Delta$ with a hit require $q\mid\Delta$, so cost
$O(\sum_{q\mid\Delta}(\ln q)/q)=O(\ln m)$ by splitting
at $m$. For all other first powers use the first
count including a prescribed hit together with the
upper Bonferroni estimate. This gives
$O(a\ln X/K^2)$ as required in Marked Slot §7.
The remaining prime below the bands is found by the
same factorial moments as in the lower range.

Thus the selections can be made to retain half of (5).
Since each $n$ has at most two representations, this
proves the probability bound.

Here (5) and the retained proportion there remain
uniform for $\beta_0\gg1/\sqrt m$. The main term is
of order $\beta_0$, and the harmonic sum over $b$
still gives the same relative asymptotic. All
Bombieri–Vinogradov errors are smaller than any fixed
inverse power of $m$, and the absolute costs of large
prime powers, squares above a fixed power, and the
valuation exclusion are power-small in $X$. One
can ignore $p\mid\Delta_i$ in each individual lower
bound. If $T$ counts the members of a set of $M$ further addresses
with a representation as above then
$\mathbb E\mathbf1_{D_*(n)>0} T\gg\beta_0 M$.
Consequently the mean of $\Pr(\mathcal A)$ over the
tuples is at least
$$
  \mathbb E\left(\frac{(\mathbf1_{D_*(n)>0}T-a)_+}M\right)^a
                           \ge(c_4\beta_0)^a
$$
by Jensen. Take $c_1$ small enough that $a/M\le c_1/a$ makes
this last lower bound valid. This proves (3) and the
proportion claimed.

## 4. The opposite side

Work on the cyclic group of order $16X$ with the
zero-extended function
$$
           f_k(n)=D_*(n)e(k\varepsilon 2^{-s}V(n)).
$$
Take $1\le|k|\le X^\sigma$. Just as in
[Interior Pair §8](paired-intact-interior-pair.md#8-transfer-to-strict-gaps),
(4) implies that, for some $\sigma'>0$, except on a
vanishing fraction of strict pairs,
$$
   \mathbb E_t\left|\mathbb E_r B(r)
       f_k(n)e(kY(x+G))\right|\ll X^{-\sigma'}                 \tag{6}
$$
for any prescribed $|B(r)|\le1$ independent of $t,G$.
This is simultaneous over menus of at most
$X^{\sigma'}$ such weights (allowing other parameters
from the same menu, including $k$) chosen before $G$.
Indeed translate $n$ and the opposite input together,
so the opposite factor is a fixed function of $n+G$.
Use the argument there for $f_k/2$
of modulus at most one. For the start average over
the cyclic group there is at most one translate by
$16X$ giving nonzero terms since $HN=o(X)$.
Thus (4) indeed supplies the cyclic average
required in that proof. The factors $X^{o(1)}$
do not affect the power saving, including for
the gap majorant with parameter $T_*=X^{\sigma/20}$.
Taking $\sigma'$ sufficiently small pays for the
menu, all choices of slots and step primes and both
orientations. Restriction of the outer absolute mean
to any interval of $\gg X$ sites preserves the saving.

Our sieve will spend at most $X^{\sigma'/2}$ in
the total number of terms, coefficient costs and
choices of parameters. All tuples and signs cost
$m^{O(\sqrt m)}=X^{o(1)}$. We can choose $\beta_*$
after fixing $\sigma'$.

## 5. An upper bound using all smooth parts at once

Fix $t$, and fix a small $\delta>0$ depending on
$\sigma'$. For notation put $Y_0=2^{4J}$,
$Z_0=X^{\beta_0}$. For each prime $q\le Y_0$ remove
deterministic valuation levels in each form of the record
as in Site Pair §4. Each remaining condition of depth
$j$ means membership in one class modulo $q^j$,
with higher levels nested. Let $d_q$ be the largest
attained reduced depth, using the stated caps, and put
$D_0=\prod q^{d_q}$.

The probability of $D_0>X^\delta$ is
$\exp(-\Omega_\delta(m/J))$. Indeed in that case
$D_0$ has a divisor $X^\delta<b\le X^{2\delta}$ by
multiplying in one prime at a time. The event
$b\mid D_0$ is a union of at most $(C_0 J+1)^{\omega(b)}$
classes modulo $b$. Take
$\alpha=1/(10J)$ and the multiplicative function
$J_\alpha(q^v)=q^{\alpha v}-q^{\alpha(v-1)}$ for $v>0$.
Since all its terms are nonnegative, on the event
$$
    \sum_{b'\mid D_0,\ b'\le X^{2\delta}}J_\alpha(b')
          \ge\sum_{b'\mid b}J_\alpha(b')=b^\alpha>X^{\delta\alpha}.
$$
Counting the classes at each $b'$ and using
$X^{2\delta}=o(N)$ bounds the probability by
$$
 \ll X^{-\delta\alpha}
     \prod_{q\le Y_0}
       \left(1+(C_0J+1)\sum_{v\ge1}J_\alpha(q^v)q^{-v}\right)
       \le X^{-\delta\alpha}\exp(O_{C_0}(J)).
$$
Indeed the sum in $v$ is $O(\alpha(\ln q)/q)$ since
$q^\alpha\le 2^{.4}$. This proves the assertion for
the stated $J$ and for $J=\lfloor c_0\sqrt m\rfloor$
with $c_0$ sufficiently small.

### Prescribing the reports

Work on $D_0\le X^\delta$. First prescribe $D_0$
and one row residue modulo $[D_0,2^J]$.
For every $q$ this fixes the recorded valuations
through depth $d_q$. Discard inconsistent choices.
To obtain the exact record we only need to forbid
further hits at depth $d_q+1$ for forms which have
not reached their cap. For each tuple of integers
$1\le b_i\le Z_0$ prescribe also
$$
            b_i\mid n_i,\qquad (n_i/b_i,\prod_{q\le Z_0}q)=1.
$$
These conditions are necessary for our event with
this tuple. The positive prescriptions put the row
in a single class $r=r_0+L_0 w$, with
$L_0\le D_0 2^J\prod b_i$, unless inconsistent.
Each remaining condition at a prime $q$ either is
deterministic or forbids one residue of $w\bmod q$.
There are at most $a+C_0J$ forbidden residues per
prime through $Y_0$ and at most $a$ per prime above.
Handle only primes through $\max(Y_0,Z_0)$.

Consider the model where $r$ has independent uniform
prime-power residues. The events prescribed this way
are **disjoint** over all positive prescriptions.
Indeed each admissible $b_i$ must be the exact part
of $n_i$ supported through $Z_0$, and $D_0$ and the
row residue are uniquely determined by the recorded
hits and the row. Thus their total model probability
is at most one.

### A positive sieve with bounded mean

On a range of primes through $Z'$ having at most $d$
forbidden residues each, we majorize the event that
none occurs. This applies separately below $Y_0$ and
above it. If a prime forbids all residues discard the
event. Use exact residue tests for $q\le2d$, of total
modulus $\exp(O(d))$. Split the rest into blocks
$$
           2^{w_j/2}<q\le 2^{w_j},\qquad w_j=2^{-j}\log_2 Z',
                          \qquad j=0,1,\ldots
$$
intersected with the range. Use the even Bonferroni
upper polynomial of degree the next even integer
above $C(d+j+1)$ in the hit indicators on that
block, with $C$ large absolute. This polynomial is
nonnegative and at least one on the no-hit event.
The expected number of hits in the block in the
independent model is $O(d)$ by Mertens and the
no-hit probability is at least $\exp(-O(d))$ since
all individual probabilities are $\le1/2$.
By the next Bonferroni term the mean excess is at
most $(C'd)^v/v!$ with $v$ one more than the degree.
Thus the mean ratio to the exact probability is
$\le 1+2^{-j-1}$. Multiplying the nonnegative
polynomials and exact factors gives a majorant
with mean at most a constant times the exact
probability. These calculations apply conditionally
on the positive class, since the remaining variable
$w$ has independent uniform prime-power residues.

The product of prime moduli used in any term is
at most $\exp(O(d\ln(2Z')))$ by summing $w_j(d+j+1)$.
The same expression with a larger constant bounds
the total term count, since a product specifies its
selected primes, and splitting into single classes
costs at most its modulus.
Applying this to the two ranges, the total number
of terms over all positive prescriptions, their
maximum moduli in $r$, and the total coefficient
cost at fixed $t$ are thus bounded by
$$
         X^{O(\delta+\beta_*)}\exp(O_{C_0}(J^2+aJ))
$$
using $Z_0^a=X^{\beta_*}$. The constants here are
independent of $\delta,\beta_*,c_0,c_1$. By counting
the single residue classes on the row interval we
therefore retain the $O(1)$ total mean bound there,
with error a power smaller than one.

## 6. Applying the local estimate

For (2), at each formal value of $t,\mathcal R$
majorize the list subset of the circle by a bounded
positive trigonometric polynomial of degree
$K=\lceil 10\cdot2^D\rceil$ with constant term
$O(H_0 2^{-D})$. For instance, convolve the union
enlarged by $2^{-D}$ with the positive Fejér kernel
of order $K$ and multiply by an absolute constant.
Use these majorants on each positive prescription
with its corresponding record, start and $\mathbf b$,
and average with the nonnegative sieve majorants
and the weight $D_*(n)$. Replace $V(n_i)$ by
$$
    (b_i F_P(b_i)-\varphi(b_i))n_i/b_i
                           +\varphi(b_i)-\chi_P(b_i)
$$
throughout. This formula holds on $\mathcal A$
with these $b_i$, by multiplicativity and $l_i>b_i,P$.
Consequently this procedure bounds the required
probability up to the earlier error on $D_0>X^\delta$.
The constant
term now costs $O(H_0 2^{-D})$ for lists since
$D_*(n)\le2$. Every other frequency uses (6) with
the two types of additional row weights
$$
       \mathbf1_{r\equiv r_0'\bmod M'},\qquad
       e\left(kHr\sum_i\varepsilon_i2^{-s_i}
                  (b_i F_P(b_i)-\varphi(b_i))/b_i\right)
$$
in product. The omitted rotations are constant at
each $t$. All the indicators are admitted by taking
all moduli up to the displayed bound and all residues.
All the twists are admitted by listing $\mathbf b$
and the parameters. The number of possible terms,
including the menu and total coefficient cost, is at
most $X^{\sigma'/2}$ by taking
$\delta,\beta_*,\nu,c_0,c_1$ sufficiently small in
the stated order.
The absolute mean in (6) permits arbitrary variation
by $t$ of the chosen terms and their coefficients.
This proves (2). It gives the identical bound for any
circle interval of length $l$ chosen from the same
data, with $H_0 2^{-D}$ replaced by $l+O(2^{-D})$,
by covering with word cells.

For the tuples of (3), divide both estimates by the
event probability. Taking $c_1$ sufficiently small
keeps the error $\exp(-\Omega(m/J))$. Taking
intervals of length a sufficiently small constant
times $(c_2/a)^a$ proves the claimed first harmonic
bound of §1, using a quadratic lower estimate
for $1-\cos$. The conditional entropy follows by
the same argument as for (2) with an extra loss
$O(\ln(1/\Pr(\mathcal A)))$. More explicitly, given
the record and start the expected mass on cells
of probability exceeding $2^{u-D}$ is bounded by
the list bound for lists of size $2^{D-u}$ after
conditioning on the event. Integrate the minimum
of this bound and one for $0\le u\le D$.

## 7. The remaining inputs

For the original signs and $Y$ of §1, let $Z_i$
denote $Z$ of Site Pair §1, except including **all** terms
on the opposite side. Thus on the marked side
it keeps every proper divisor at all $a+1$ chosen
addresses and every divisor up to $2^J$ elsewhere.
It also retains the complete remote inputs in the
slots $m-J$ through $L$ if desired. The references are unchanged.
For the original omitted turn $U_i$ at reference
$i$, both $Z_i$ and $Z_i-U_i$ equal $Z$ up to a
function of the record, start and an error $O(2^{-2J})$,
by the record calculation in Site Pair §7 with
$C_0$ sufficiently large. Hence for the second range of §1 and tuples satisfying
(3),
$$
        \mathbb E_t|\mathbb E_r e(Z_i-vU_i)|\le1-(c_5/a)^{3a},
                         \qquad v=0,1 ,
$$
by taking $c_1$ sufficiently small after $c_0$ so the
error $O(2^{-2J})$ is negligible compared to $(c_3/a)^{3a}$.
For bounded $a$ the initial slots through $(2-\delta)\ln m$
for fixed $0<\delta<1$ can likewise all be restored
for this assertion, at cost $o(1)$ as there.

Suppose now the true complete phase $A-U_i$ is
integral on all rows and starts, as it would be under rationality at all
sufficiently large scales. Use $Y$ with the
**infinite** opposite sum instead. Then the
remaining inputs of the marked side, through infinity,
must have $D-O(a\ln(2a))$ bits of entropy in their $D$-bit
word given the record and start on $\mathcal A$.
Indeed they are, modulo one, a translate of $-Z$
by a reference value determined by $t$. Only a
bounded ambiguity in the word is incurred. This
requirement includes all remaining slots on that side
and still permits exact cancellation in the intact unit.

## 8. Long consecutive intervals at both ends

Here is a different additional set for the first address
$n$, in place of the tuple in §1. This variant uses
rare congruences and gives a smaller gap from one.
It permits **prescribing** the inputs individually.
It keeps both columns on the marked side throughout
a first interval of length proportional to $\sqrt m$,
all terminal slots of §7, and every opposite slot.

Take $J=\lfloor c_0\sqrt m\rfloor$, $c_0$ sufficiently
small. Use any prescribed nonempty set $\mathcal J$ of
additional marked-side addresses $n_i$ disjoint from
$n$, with
$$
                 \sum_{i\in\mathcal J}s_i\le c_6 m,
                                                        \tag{7}
$$
for sufficiently small $c_6>0$. Keep the original signs
and $Y$ from §1, and let $Z_i^{\mathcal J}$ be the §7
comparison with the tuple there replaced by
$\mathcal J$, using both the low divisors and terminal
restorations. Here $i=0,1$ denotes the reference. Then
outside a vanishing fraction of the strict pairs, for
$v=0,1$,
$$
      \mathbb E_t|\mathbb E_r e(Z_i^{\mathcal J}-vU_i)|
                     \le 1-\exp(-C\textstyle\sum_{j\in\mathcal J}
                                                   (s_j+\ln m)).
                                                        \tag{8}
$$
For example use every address in the first
$\lfloor c_7\sqrt m\rfloor$ slots of both columns
for sufficiently small $c_7>0$. More generally
$\mathcal J$ can start at a later position with length
subject to (7). The marked side still omits terms from
the other interior slots, and (8) alone does not
beat the mean real part of the true omission.

### Progression and retained mass

Choose distinct primes $q_j$ for $j\in\mathcal J$ with
$$
     q_j>m^5,\qquad q_j\equiv1\bmod 2^{s_j},\qquad
        q_j\nmid(n_j-n),\qquad
             \ln q_j\ll s_j+\ln m .
$$
This follows from Linnik's theorem exactly as in
[Early Rotation §4](paired-intact-early-rotation.md).
For example use the classes $1+2^{s_j}b$ modulo
$2^{s_j+\lceil10\log_2 m\rceil}$ for
$m^6\le b\le m^7$. We have more than enough choices
to avoid existing primes and the prime factors of the
nonzero difference $n_j-n$.

Impose $q_j\mid n_j$ and put $Q_0=\prod_j q_j$.
Since there are at most two labels per slot, (7)
implies $|\mathcal J|=O(\sqrt m)$, so
$Q_0\le X^{O(c_6)+o(1)}$. The imposed congruences
are a single unit class for $n\bmod Q_0$. At each
$t$ they impose one row class modulo $Q_0$, denoted
$\mathcal C_t$, since $(H,Q_0)=1$. On this class
$$
       2^{s_j}\mid\varphi(n_j),\qquad
       V(n_j)\equiv n_jF_P(n_j)-\chi_P(n_j)\bmod 2^{s_j}
$$
so that the additional angles are affine in $r$,
with combined slope of denominator dividing
$2^{\max s_j}$. Indeed $H F_P(n_j)$ is integral.
If both columns are used at each of these slots,
the slopes even cancel.

Inside this class $D_*(n)>0$ with probability bounded
below on the joint sample of starts and rows. Indeed
fix $r$ and count as $t$ varies. The imposed progression
for $n$ has length $\gg X/Q_0$ and $p\mid n$ has
probability $1/p+O(Q_0/X)$ for each pool prime of §2.
After imposing this last condition $z=n/p$ runs on
one unit class modulo $Q_0$ of length
$\gg X/(Q_0 p)>X^{.57}$. The estimates in Marked Slot
§§2,7 apply directly by counting multiples there.
In detail, each additional divisor $d$ coprime to $Q_0$
has hit probability $1/d+O(X^{-.57})$, and primes of
$Q_0$ have zero hit probability, with total reciprocal
mass $o(1)$. This proves the band counts and log bounds
by the same CRT and Bonferroni sums, all using products
through $X^{.22}$ or first and second moments on the
smaller bands. For sums of log weights at powers of
small primes one can count all powers directly, with
$O(m)$ powers per prime. The repeat of $p$ costs
$o(1)$, and for other squares one sums up to base
$O(X^{.3})$. The cutoff on $\ln(n,H)$ follows by
summing $\ln q$ at prime powers of $H$ as before.
For $\nu_2(\varphi(z))>\lambda m$ the unconditional
Euler sum of Fixed Resonance §2 bounds the relative
cost by $O(Q_0 X^{-\lambda/2+o(1)})=o(1)$ on taking
$c_6$ sufficiently small. All these selections can
therefore retain at least half the representation
mass. Sum in $p$ by Mertens and use $D_*(n)\le2$.

### Conditional test

Repeat §§5–6 inside the row class $\mathcal C_t$,
with no $\mathbf b$. For clarity, the new row
parameter is $w$ with $r=r_0+Q_0 w$. Every record
form is affine in $w$, so the same depth reduction
and estimates apply with the row length
$\asymp N/Q_0$. The initial row residue gives one
class in $w$ for each allowed value, since $Q_0$
is odd. Choose the truncation parameter small as
before so all rounding errors are negligible.
In physical rows each resulting class has modulus
multiplied by $Q_0$. The additional phases use just
the linear twists of denominator $2^{\max s_j}$,
so their total menu costs at most $X^{c_6+o(1)}$.
The conditional normalization costs another
$O(Q_0)$. Decreasing $c_6$ pays for all three
changes in (6), also simultaneously over all sets in
(7) since they number $\exp(O(\sqrt m\ln m))$.

This proves the interval version of (2) on
$D_*(n)>0$, conditional on $r\in\mathcal C_t$.
Thus for sufficiently small fixed arc length the
probability outside any such prescribed arcs is
bounded below in this conditional sample.
The same holds with the restorations of §7 since
their approximation error tends to zero uniformly.
Use arcs centered at the arguments of the original,
unrestricted first moments at each start. The
probability outside these arcs in the original sample
is $\gg1/Q_0$, proving (8).

## 9. A signed gain at both references on a progression of starts

A different choice of primes forces a slightly shorter
interval at the beginning on **every row** of a
progression of starts. We get a large signed gain at
both references on most of these starts. Only one
prescribed interior address of the marked side is
retained in addition to the two end intervals and the
low divisors. Every opposite input is retained as before.

In (7) replace the budget by $c_8 m/\ln m$ for a
sufficiently small fixed $c_8>0$. This includes both
columns through $\lfloor c_9\sqrt{m/\ln m}\rfloor$
for a sufficiently small fixed $c_9$. Use
$J=\lfloor c_0\sqrt m\rfloor$ as in §8. In this
section we can take
$$
                   \eta m\le s\le(1-\eta)m .
$$
For any such choices there is a progression of starts
modulo $Q_1\mid\Pi$, with
$\ln Q_1\le(\ln m)\sum_{j\in\mathcal J}s_j$,
such that, outside a vanishing fraction of the strict
pairs, all but a vanishing fraction of the starts of
this progression in the scan satisfy
$$
   \max_{i=0,1,\ v=0,1}
         |\mathbb E_r e(Z_i^{\mathcal J}-vU_i)|\le .0002.
                                                               \tag{9}
$$
In particular, at both references,
$$
       \mathbb E_r\big(\cos(2\pi U_i)-\cos(2\pi Z_i^{\mathcal J})\big)
                                                          >.8347
$$
by [Poisson §1](paired-poisson.md#1-statements).
The omitted turn in this test is the true one. The
actual product still lacks other interior terms on
the marked side.

### Building the progression

Allocate $s_j$ distinct primes of $(P/2,P]$ to each
$j\in\mathcal J$, disjoint over $j$. There are enough
primes by the prime number theorem. Impose on the
starts that each $n_j$ is divisible by all its
allocated primes. This is possible by CRT, and each
condition then holds on every row since the primes
divide $H$. Take $Q_1$ equal to their product.
On this progression $2^{s_j}\mid\varphi(n_j)$, so
the additional phases are affine with the same
denominator bound as in §8.

For all but a vanishing fraction of the prescribed
starts we have $g=(n,H)\le X^{\eta/4}$.
Indeed $g$ does not depend on the row, and the
mean of $\ln g$ is at most
$\ln Q_1+O(\ln m)$ by counting the remaining prime
powers of $H$ on the progression. More precisely
$\mathbb E\ln(g/(g,Q_1))=O(\ln m)$ since the
allocated primes occur to the first power in $H$.
Take $c_8$ sufficiently small so $Q_1\le X^{\eta/8}$.

### The full first harmonic

Use [Odd Numerators §§1–2](paired-intact-odd-numerators.md)
at $n$, with $\zeta=\eta/2$ and selection tolerance
$.00001$. In place of $f_k$ in §4 take
$$
        f(n)=\mathbf1_{2X\le n\le3X}
              \mathbf1_{(n,H)\le X^{\eta/4}}
              \mathbf1_{\mathcal S}(n)
                      e(\varepsilon 2^{-s}V(n)),
$$
where $\mathcal S$ is the physical selection in that
theorem. Here $s/m\le1-\eta\le1-\log_X g-\zeta$
whenever the gcd test holds.
At each eligible start this selection misses at most
$.000119+o(1)$ of the rows, using the prime area bound
there. The replacement satisfies (4) for some positive
$\sigma$, since the theorem is uniform in row intervals
and twists. Indeed any progression meeting $[2X,3X]$
stays in $[X,5X]$, and the cutoff $[2X,3X]$ is an
interval restriction.

Thus (6) holds with $f$ in place of $f_k$, $k=1$,
for some fixed positive exponent. Apply §§5–6 with
no $\mathbf b$ and with a single **linear** test
instead of the interval majorant. More explicitly,
we need (6) against a bounded function of the record
to include the restorations and the true omission.
Use the bounded table expansion of Site Pair §4.
It uses row residue classes with moduli and total
cost $\exp(O(J^2))$, with $o(1)$ mean absolute
error uniformly at each start. Include the initial
row residue by splitting over it. The extra affine
row phases need only $2^{\max s_j}=X^{o(1)}$ twists,
and the sets in the budget number $X^{o(1)}$.
After taking $c_0,c_8$ sufficiently small all these
costs, including the cost $O(Q_1)$ to restrict the
start average in (6), still leave a power saving.
The reference rotations at fixed start do not
change the estimates. The approximation errors
from §7 remain $o(1)$ on the prescribed starts.

It follows that the selected row means have modulus
$o(1)$ outside a vanishing fraction of these starts,
by Markov. Restoring the omitted rows costs at most
$.000119+o(1)$ at each eligible start. This proves (9).
