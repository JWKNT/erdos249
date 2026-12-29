# Pointwise cancellation for an early part of the actual proper divisors

At **every** physical start, gap and step, one explicit sublist
of the actual proper divisors has exponentially small first
harmonic, even against the true omissions. The cut uses ordinary
slot numbers and prime factors of the complementary divisor.
It respects the original odd pairing, uniform row weights, signs
and lengths.

The full signed reading as a real number is approximated by this
sublist with relative error $\exp(-\Omega(\sqrt{\ln X}))$ outside
an exponentially small fraction of rows. The harmonic estimate
is uniform even with an arbitrary additive character of the row.
In particular one can keep a second band of primes through **all**
slots in the same estimate.

The residual is still large in absolute units. It could cancel
the displayed sublist exactly modulo one against the omission.
This is a result on the arithmetic terms of the intact test,
**not a proof of strict separation for the full phase**.

## 1. Statement

Use [Disjoint §1](paired-disjoint.md#1-the-statistic) and the
[weighted comparison](paired-intact-weighted.md#1-statement).
Take any legal gap $G$, auxiliary prime $p$ and physical start
$t$. Write
$$
 \begin{gathered}
 A=\ln X,\quad m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad h=2p\Pi,\quad N=\lfloor X^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}
                                  \right\rfloor,\qquad
 W=\lfloor c\sqrt A\rfloor,\quad Y=e^W .
 \end{gathered}
$$
Here $c$ is a sufficiently small fixed positive constant, and
$q$ denotes a prime. Put
$$
 \begin{aligned}
 F_z(n)&=\prod_{q\le z,\ q\mid n}(1-1/q),&
 \chi_z(n)&=\mathbf1_{\text{no prime }q\le z\text{ divides }n},\\
 V_z(n)&=\sum_{\substack{1<d<n,\ d\mid n\\
                        q\mid n/d\ \Rightarrow\ q>z}}\varphi(d)
      = nF_z(n)-\varphi(n)-\chi_z(n).
 \end{aligned}
$$
The identity for $n>1$ is [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
For $k=L,m,\infty$ put
$$
   D_k(s)=\sum_{j=1}^k 2^{-j}\Delta_h\Delta_G V_P(s+j),
         \qquad \Delta_a f(s)=f(s+a)-f(s).
$$
With $r$ uniform on $[N,2N)\cap\mathbb Z$ and $i=0,1$ set
$$
 \begin{aligned}
 A_i&=D_L(t+2rh)-D_m(t+ih),\\
 U_i&=A_i-D_\infty(t+2rh)+D_\infty(t+ih).
 \end{aligned}
$$
Thus $U_i$ is the **true** omitted turn for the full comparison.

Fix $.1\le a<.1+.8\ln 2$. At every input at slot $j$
in $A_i$ take the following actual terms, with no duplication.
$$
     B_j(n)=
       \begin{cases}
         V_P(n)-V_Y(n),&j\le W,\\
         V_P(n)-V_{am}(n),&j>W .
       \end{cases}
$$
That is, require at least one prime divisor of $n/d$ up to the
indicated bound. For $a=.1$ only the early part remains.
Write $B_i^*$ for the resulting reading, and $E_i=A_i-B_i^*$.
The remote term is identical in both readings.

**Theorem.** Write $e(x)=\exp(2\pi\mathrm i x)$. Uniformly in
the legal trial, $i$, all real $\alpha$ and integers
$1\le |k|\le e^{.01W}$, $|\ell_0|,|\ell_1|\le e^{.01W}$,
$$
 \boxed{\displaystyle
 \left|\mathbb E_r e\big(kB_i^*+\ell_0U_0+\ell_1U_1+\alpha r\big)\right|
                   \le e^{-\Omega(W)} .}                         \tag{1}
$$
Both $c$ and the savings can depend on $a$. In particular with
the sublist the actual cosine mean is $O(e^{-\Omega(W)})$
while the true omitted mean is $\rho+o(1)$ by
[Poisson](paired-poisson.md), where $\rho=e^{-1/(8\ln 2)}$.

For the **full** real reading the following estimates hold
at every trial, with no reduction modulo one.
$$
 \boxed{\displaystyle
 |E_i|\le X e^{-.68W},\qquad
 \sup_{u\in\mathbb R}\Pr_r\big(|A_i-u|\le X e^{-.6W}\big)
                                          \le e^{-\Omega(W)} .} \tag{2}
$$
In particular outside a set of probability $e^{-\Omega(W)}$
one has $|E_i|\le e^{-.08W}|A_i|$. The sum of the absolute
values of the excluded terms also obeys the first bound in (2).

The distinction between relative and absolute accuracy matters.
For example if $A_i\equiv U_i$ then (1) would force the
**remaining** sum $E_i$ to have the same cancellation estimate
at the first harmonic, with both omitted multipliers zero.
We give a stronger constraint on this possibility in §6.

## 2. A distribution estimate for many simultaneous prime observations

Here and below bounds are for sufficiently large $X$. We record
an elementary version with exponential error. Let $\epsilon>0$
be fixed, $W=\lfloor c\sqrt{\ln X}\rfloor$ with $c$ small in
terms of $\epsilon$. On an integer interval of length at least
$X^\epsilon$, for any subset of primes $P<q\le Y$ observe which
of $h_q\le 10W$ specified distinct classes modulo $q$ the variable
hits, or that it misses them all. The full joint law differs
in total variation by at most $e^{-\Omega(W)}$ from that for
independent uniform residues. The classes may vary arbitrarily
with $q$. This applies also after changing the variable on an
arithmetic progression of that many terms, omitting from the
observations the primes dividing its step.

We will need some detail on the counting proof. It gives a
positive upper bound for the indicator of each retained pattern
by a sum with signed coefficients of progression indicators.
The total number of terms over all retained patterns, counting
multiplicity, is at most $X^{\epsilon/10}$ and each modulus
is at most $X^{\epsilon/10}$. The total excess in normalized
count and the discarded probability are $e^{-\Omega(W)}$.

Partition the primes into groups
$$
                W2^{-b-1}<\ln q\le W2^{-b},\qquad b\ge0 .
$$
There are $O(\ln W)$ nonempty groups and in each one
$\sum h_q/q\le C_0 W$ for an absolute $C_0$ by Mertens'
theorem. Retain only patterns with at most $D=2\lceil C_1 W\rceil$
hits per group, for a large absolute $C_1$. In the independent
law the union bound over subsets of $D$ hits costs at most
$(C_0W)^D/D!$ per group. For the interval law the same bound
times two suffices by the Chinese remainder theorem, since every
product of $D$ primes in the group is at most $e^{DW}$.
This gives exponentially small discarded probability in both laws.

For each retained pattern impose its hits exactly. In each
group replace the indicator of avoiding all the other classes
by inclusion-exclusion through even order $D$ in the indicators
of hits at the remaining primes. This is nonnegative and bounds
avoidance from above. Multiply these bounds across the groups.
Under independent residues the expected avoidance bound in one
group exceeds the correct probability by at most
$(C_0W)^{D+1}/(D+1)!$, by the two consecutive Bonferroni bounds.
The correct probability is at least $\exp(-2C_0W)$ since
$h_q/q=o(1)$. Thus the expected product including its prescribed
hits is at most $(1+e^{-\Omega(W)})$ times the probability of
that pattern under independent residues.

Every term imposes at most $2D$ hits per group, so its modulus
is at most $\exp(4DW)$. For each squarefree modulus, every
factor can be tagged as a prescribed or expansion hit and
assigned one of at most $10W$ classes. This gives at most
$(20W)^{2D\,O(\ln W)}=\exp(o(W^2))$ descriptions per modulus.
Take $c$ small enough for the two asserted $X^{\epsilon/10}$
bounds. Replacing the independent probabilities term by term
by interval frequencies now has total error at most
$X^{-9\epsilon/10}$. Summing positive excesses over all
patterns proves the total variation claim, and summing the
majorants proves the additional excess bound.

## 3. The observed terms and the true tails

Set
$$
 \nu=\big(.8-(a-.1)/\ln 2\big)/20>0,\qquad T=X^\nu .
$$
Use §2 with $\epsilon=\nu$. At fixed $t$, split $r$ into
residue classes modulo
$$
                 M=2^{W+2}\prod_{P<q\le am}q .
$$
By the prime number theorem each class has at least $T^{19}$
terms. Write $r=r_0+Mu$, with $u$ on the corresponding interval.
We keep the classes with their original weights. On each one
the observations below are functions of $u$.

Use all four remote bases $s\in\{0,h,G,G+h\}$, at arguments
$n=t+2rh+s+j$. Record hits by primes $am<q\le Y$ at
$$
             1\le j\le W\qquad\text{or}\qquad L<j\le L+W .
$$
For $q\mid 2hM$ the answers are already fixed. Otherwise
take all distinct classes of $u$ for these hits, at most
$8W$ per prime. Every possible pair of physical offsets is
distinct. Indeed the only potentially close bases are $G,h$,
and $|G-h|>3m$ follows from legality at $p$. The small primes
through $P$ divide the step, so their answers are fixed as well.

On the early slots we know $B_j(n)\bmod 2^j$ exactly. In
$$
          B_j(n)=n(F_P(n)-F_Y(n))-\chi_P(n)+\chi_Y(n)
$$
each denominator in either product has two-part at most two.
Thus $n\bmod 2^{W+2}$ suffices, with the odd factors inverted
after clearing the possible two. On the later slots through $L$
use the same formula with $am$ replacing $Y$. There it is
an affine function of $u$ in real units, since the divisibility
data through $am$ are fixed by the residue class. All references
are constant in $u$. Consequently the phase $kB_i^*+\alpha r$
has the form
$$
                       \beta u+\text{function of the record}
                               \pmod1,                         \tag{3}
$$
where $\beta$ is fixed **before** observing any prime above $am$.

The true omissions admit an exponentially accurate approximation
from the late part of the same record. For $n\le4X$,
$$
             0\le V_Y(n)\le n\sum_{\substack{q>Y\\q\mid n}}\frac1q
                           \ll X(\ln X)e^{-W}.                \tag{4}
$$
In the $W$ remote slots after $L$ use $V_P-V_Y$ in place
of $V_P$, and freeze the linear factor $n$ there to
$t+s+j$. Since $X2^{-L}=e^{o(W)}$ and
$Nh=X^{.8+.1/\ln 2+o(1)}$, both replacements together
cost $O(e^{-(1-o(1))W})$ in turns. The slots beyond $L+W$
cost $O(X2^{-L-W})$ by $V_P(n)\le n$. Keep the reference
omissions exactly as constants. This proves that the added
phase $\ell_0U_0+\ell_1U_1$ changes (3) only by another
record function and $O(e^{-.66W})$.

## 4. Removing the linear phase

Apply Dirichlet approximation separately on each $M$-class,
writing
$$
                 |\beta-b/d|\le 2/(dT^8),
             \qquad 1\le d\le T^8,\quad (b,d)=1 .
$$
If $d>T$, use the progression expansions in §2 on that
class. Replace each retained pattern indicator by its
nonnegative majorant and discard other patterns. For any
record function of modulus at most one the error in the
mean is $e^{-\Omega(W)}$. On every resulting progression
of step $l\le T^{.1}$ one has $\|l\beta\|\ge1/(2d)$, so
its unnormalized exponential sum is $O(T^8)$. The normalized
total from at most $T^{.1}$ progressions is $O(T^{-10})$.

If $d\le T$, split the $u$ interval into blocks of lengths
between $T^3$ and $2T^3$ up to integer rounding and split
each block into classes modulo $d$. Each piece has at least
$T$ terms. On such a piece $e(\beta u)$ is constant to
$O(T^{-5})$. All observations at $q\mid d$ are fixed.
By §2 use independent uniform residues for all remaining
reporting primes at cost $e^{-\Omega(W)}$ in the mean.
In this replacement the already frozen primes keep their
observed answers. In particular there is **no** assumption
of typical divisibility on an individual $M$-class or $d$-class.
We will bound the cost of atypical frozen answers after averaging
these pieces with their actual weights.

## 5. A supply of random inverse residues

We use the base $s=0$ and the integer slots
$$
                        .1W\le j\le .2W .
$$
Call the primes $e^{.8W}<q\le e^W$ available if they do not
divide $2hMd$ or any nonzero difference of the physical offsets
in §3. Only $O((\ln X)^4)$ primes in the range are excluded,
by the number and size of these integers. By Mertens' theorem,
uniformly in the exclusions,
$$
                \lambda=\sum_{\text{available }q}\frac1q
                       =\ln(1/.8)+o(1)>0 .
$$
In the independent model of §4 an available prime hits
one of the $8W$ slots with probability $1/q$ **per slot**,
with no coincidences. Replace this by independent Poisson
counts of mean $1/q$ at those slots. This costs in total
variation at most
$$
       O\left(W^2\sum_{q>e^{.8W}}q^{-2}\right)=e^{-\Omega(W)}
$$
by comparing the probabilities of zero, one and multiple
hits. Thus at each tested slot, independently, the probability
of exactly one available prime is $\lambda e^{-\lambda}$.
On that event its name $q$ has probabilities $1/(q\lambda)$.
One may define the functions on multiple hits by using distinct
prime divisors at each slot and ignoring repeated copies. This
agrees on every original pattern and allows independence between
the slots in the Poisson model.

### Controlling powers of two

Freeze everything except the available primes. Put
$$
     C_j=n\prod_{\substack{q\le Y,\ q\mid n\\q\text{ unavailable}}}
                    (1-1/q), \qquad n=t+2rh+j ,
$$
where here and below all primes outside the available set are
called unavailable. We need only its dyadic residue. On the
original model $C_j$ is an integer. On artificial patterns
interpret the formula modulo $2^W$ by the same inversion rule
as in §3, using the recorded residue of $n$. At all but
$e^{-\Omega(W)}$ total probability, at least $.05W$ tested
slots satisfy
$$
                          v_2(C_j)<.04W.                        \tag{5}
$$

Here is a verification that includes the possible concentration
of frozen prime factors. In the consecutive $n$ at most one
has $v_2(n)>2\log_2 W$ since all the others differ from it
by less than $W$. The total contribution of the small primes
to the upper bound for valuations is
$$
   \sum_{q\le P}(W/q+1)v_2(q-1)=o(W^2).
$$
For the $W/q$ part even $O(W\ln^2 m)$ suffices. For the
other part sum the first $\lceil2\log_2\ln m\rceil$ levels
using the prime number theorem and higher levels by counting
all integers $2\le q\le P$ congruent to $1$ modulo each
power of two. The result is $o(m)=o(W^2)$ at fixed $c$.
The step prime contributes at most $O(\ln m)$.

For every other $P<q\le Y$, count its hits at the tested
slots. In the original row sample §2 applies directly with
free variable $r$ before **any** residue splitting. A prime
can hit at most one such slot. In the independent model
the sum $Z$ of $v_2(q-1)$ over these hits satisfies
$$
 \ln\mathbb E\, 2^{Z/2}
 \le W\sum_{P<q\le Y}\frac{2^{v_2(q-1)/2}}q=o(W^2).
$$
Indeed the part with $v_2(q-1)\le K$ costs
$O_K(W\ln W)$, and the rest is $O(2^{-K/2} W^2)$
by $\sum_{2\le n\le Y,\ n\equiv1\bmod 2^l}1/n\ll W/2^l$.
Let $K$ tend to infinity after $X$. Thus for any fixed
$\delta>0$ the event $Z>\delta W^2$ costs $e^{-\Omega(W)}$
in the actual sample by Markov and §2. This proves (5)
there by taking $\delta$ small. Removing available factors
can only lower the valuation contribution. In particular
the exceptional probability on the union of the $d\le T$
pieces is bounded by the same estimate, irrespective of
how $d$ was chosen on each $M$-class. Applying §2 on those
pieces transfers the bound to their independent models.
The Poisson replacement does not change the unavailable
factors.

### Angular contraction

At each good slot in (5), on a single hit the dependence of
$kB_i^*$ on that prime, up to sign and an additive constant,
is
$$
                   \frac{k C_j\bar q}{2^j}\pmod1 ,
$$
with $\bar q$ the inverse modulo $2^j$. Indeed the product
acquires the factor $1-1/q$ and $\chi_Y$ vanishes.
The omission record and all other slots are independent of
this name. After cancelling the two-part, the modulus
$D=2^{j-v_2(kC_j)}$ satisfies $2^{.04W}\le D\le 2^{.2W}$.
Multiplication by an odd integer and inversion permute its
odd classes.

The conditional probability of each odd class modulo $D$
is at most $10/\varphi(D)$ for large $X$. To see this, on
every dyadic interval $(V,2V]$ with $V\ge e^{.8W}/2$ use
[Brun–Titchmarsh](https://archimede.pages.math.cnrs.fr/tme-emt-wiki/_downloads/7c45357d156132d1bf94ff51ee6d5c75/tme-emt-wiki.pdf#page=67)
to bound the reciprocal prime sum in the class by
$2/(\varphi(D)\ln(V/D))$. There are at most
$.2W/\ln 2+2$ such intervals needed and we divide by
$\lambda$. The stated constant follows from
$\ln(V/D)\ge(.8-.2\ln 2)W-O(1)$.

Thus an arc of length $.02$ in turns has probability below
$.21$ for the single-hit angle. Projecting onto the direction
of its mean, the modulus of that mean is bounded away from
one. Including the other counts preserves a fixed saving
since the single-hit event has probability bounded below.
Independence across the good slots now gives $e^{-\Omega(W)}$
for the conditional harmonic. Averaging, with (5) and the
errors of §§3–4, proves (1).

## 6. Real concentration and the contribution still needed

The first bound of (2) follows from (4) through $W$ and
the geometric bound $O(X2^{-W})$ beyond $W$. We prove the
second one using the same early records. There is no linear
twist needed here. Replace the **full** $A_i$ on the real
line by its early band through $W$ only. Freeze the linear
factors $n=t+2rh+s+j$ there to $t+s+j$ as in §3. This costs
$O(X2^{-W}+X(\ln X)e^{-W}+Nh)=o(X e^{-.6W})$ in total,
including all four bases and the reference. The result is
a function of the early prime records and $t$. Use §2 with
the free variable $r$ itself.

Now use available primes in the range
$$
                    e^{.18W}<q\le e^{.21W}
$$
excluding the step prime and primes dividing differences of
the physical offsets. The same Poisson comparison as in §5
has cost $e^{-\Omega(W)}$. At the same $.1W$ to $.2W$
slots of base zero at least one single hit occurs except
with probability $e^{-\Omega(W)}$. Choose the first such
slot. Reveal all other information apart from its prime
name, including the counts that determined the choice. Its
probabilities are proportional to $1/q$ and each is
$O(e^{-.18W})$.

The real value now depends on this prime only as
$\gamma\pm D'/q$, where
$$
           D'\gg 2^{-.2W}X/W .
$$
Indeed the dependence comes from the one factor $1-1/q$
in $F_Y$, and the product of all the other factors is at
least $\prod_{l\le Y,\ l\ {\rm prime}}(1-1/l)\gg1/W$
by Mertens' theorem. The indicator $\chi_Y$ vanishes at
that hit. Values for distinct prime names are separated by
at least $D'e^{-.42W}$, which exceeds $10X e^{-.6W}$
for large $X$. At most one name can put the reading in
the enlarged target interval. This proves (2).

There is also a joint assertion for the integer and fractional
scales. Let $I_0,I_1$ be arbitrary real intervals, possibly
unbounded. The estimate (1) holds with **the additional factor**
$$
                \mathbf1_{\{A_0\in I_0,\ A_1\in I_1\}}.        \tag{6}
$$
These events refer to the full readings. To prove this, take
the same real approximations just used and drop every prime
above $e^{.8W}$ from their early Euler products and indicators.
The further cost is $O(X(\ln X)e^{-.8W}+1)$, so by (2)
the resulting indicator differs from (6) with probability
at most $e^{-\Omega(W)}$.
The resulting indicator is fixed by the records **without**
the available names in §5. It can be inserted throughout
§§3–5 since only its absolute bound is used on the minor
arcs and it is fixed before the angular contraction.

### What must happen in the remaining proper divisors

For example, combining (1), (6) with the identity
$E_i=U_i-B_i^*+(A_i-U_i)$ gives, for either reference,
$$
 \begin{aligned}
 \left|\mathbb E_r \mathbf1_{\{A_0\in I_0,\ A_1\in I_1\}}
                  e(E_i+\alpha r)\right|
 \ \le\ e^{-\Omega(W)}
       +2\pi\,\mathbb E_r \mathbf1_{\{A_0\in I_0,\ A_1\in I_1\}}
                                    \|A_i-U_i\| .               \tag{7}
 \end{aligned}
$$
Here $\|x\|$ denotes distance to the integers. Thus exact
agreement would force the remainder to have exponentially
small linear Fourier coefficients even when restricted by
the real values of the two full readings. The left side
uses just original finite terms. There is no lower bound
here that forces the second term on the right to be positive.

## 7. Restoring the final slots in full

One can also keep the **entire last $W$ slots** at each original
depth, in addition to the sublist of §1. That is, replace
$B_j(n)$ by $V_P(n)$ at $k'-W<j\le k'$ in the list of depth
$k'=L$ or $m$. All assertions (1), (2), (6), (7) still hold
with these new $B_i^*,E_i$ and with the original $A_i,U_i$.

Indeed in §2 we may increase $10W$ to $12W$, using $24W$
in the tag count and decreasing the absolute constant $c$.
On the remote bases report the $4W$ additional final positions
through $Y$ in §3. In their full contribution use $V_P-V_Y$
and freeze $n$ to $t+s+j$. By (4) and the same estimate as
in §3 the error is at most
$$
                 O\big(2^W(e^{-W+o(W)}+Nh\,2^{-L})\big)
                   =O(e^{-.30W})
$$
before the multiplier $k$. This whole part is now a record
function. In (3) use the affine formula only at intermediate
slots $W<j\le L-W$. All arguments for the available primes
remain valid with $12W$ offsets in place of $8W$. The
reference changes are constant in the row. In (2) the
excluded absolute mass can only decrease, and the real
concentration estimate used the full $A_i$ from the outset.
This proves the extension. The terms outside both ends
with complementary divisor free of primes through $am$,
together with the early terms free of primes through $Y$,
can still account for arbitrarily many turns within our
bounds.
