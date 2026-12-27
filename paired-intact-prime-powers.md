# One prime-power coefficient for every step

Fix any legal gap at a sufficiently large scale. There is a prime
$q$ in the step range and an exponent $k\in\{2,3,4\}$ such that
**deleting just the coefficient at $q^k$** makes both actual cosine
means less than $1/2+\epsilon$ together on $\gg_\epsilon X/m^{24}$
starts at **every** legal step, including the step with prime $q$.
The starts can depend on the step. A prime outside the step range
suffices with count $\gg_\epsilon X/m^6$. Any prescribed positive
threshold is possible by enlarging the fixed range of exponents
or primes.

The gap need not satisfy any extra prime-factor bounds. For
[controlled gaps](paired-gap-primes.md) the argument also gives a
stronger alternative for **each** of the candidate coefficients.
Either one unchanged mean falls below $.832$ or both changed means
fall below $-.83$, on $\gg X/q^k$ starts. Section 5 gives the
version for other gaps and explains why the changes alone do
not decide irrationality.

## 1. Trial and quantifiers

Use the [disjoint trial](paired-disjoint.md#1-the-statistic). Write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad
 P=m/10,\qquad \Pi=\prod_{\ell\le P,\ \ell\ \mathrm{prime}}\ell,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
The physical starts $t=3n-3+j$, with $4\mid n$,
$.852X\le n\le .878X$ and $0\le j\le11$, form an interval $I$
of $.078X+O(1)$ consecutive integers. One may replace $I$ in
all the counts by any subinterval of length at least $\delta X$
for fixed $\delta>0$, with constants depending on $\delta$.
Choose the interval before forming the exception sets.

Take a legal gap $G=3g$, with $4\mid g$, $Q_X\mid g$,
$Q_X=\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)$,
and $m^{1.08}\le G\le .075X$. For a prime $p\in[m^3,2m^3]$
put $h=2p\Pi$. The step is legal if $p\nmid G+e$ for
every integer $|e|\le3m$. The original positions, signs and
odd pairing of a strict pair are unchanged throughout.

For a divisor coefficient $d$ the new table is
$$
 V^{(-d)}(y)=V(y)-
     \varphi(d)\mathbf1_{1<d<y,\ d\mid y,\ (y/d,\Pi)=1},
 \qquad V(y)=\sum_{\substack{1<a<y,\ a\mid y\\(y/a,\Pi)=1}}
                                  \varphi(a).
$$
Use this change at every eligible occurrence, in both references
and all remote columns, with all other coefficients retained.
For the unchanged table set
$$
 \begin{aligned}
 Y_j(x)&=\sum_{1\le n\le j}2^{-n}V(x+n),\qquad
 D_j=\Delta_h\Delta_GY_j,\qquad \Delta_b f(x)=f(x+b)-f(x),\\
 A_i(t,b)&=D_L(t+2bh)-D_m(t+ih),\\
 F_i(t,b)&=D_\infty(t+2bh)-D_\infty(t+ih),\qquad
 U_i=A_i-F_i,\\
 Z_i(t)&=\mathbb E_b e(A_i(t,b)),\qquad
 Z_i^\infty(t)=\mathbb E_b e(F_i(t,b)),\qquad C_i(t)=\Re Z_i(t).
 \end{aligned}
$$
Here $e(v)=\exp(2\pi\mathrm i v)$, $i=0,1$, and $b$ is uniform on
all $N\le b<2N$. Use superscript $(-d)$ on the corresponding
quantities for the changed table. This includes the complete
sums and their true omissions.

**Theorem.** Fix $\epsilon>0$, an odd integer $s\ge3$ and a
positive integer $K$. All conclusions hold for sufficiently
large $X$, uniformly in the permitted gap and step. Write
$$
 \alpha_s=\sin\frac{\pi}{2s},\qquad
 R=\#\{q\text{ prime}:m^3\le q\le2m^3\}\sim\frac{m^3}{3B},
 \qquad D_G=\sum_{\substack{\ell\le P\text{ prime}\\\ell\nmid G}}\frac1\ell .
$$
From the primes in $[m^3,2m^3]$ discard $o(R)$ depending only
on the scale and the fixed parameters. Also discard primes dividing
some $G+e$, $|e|\le3m$, a further $o(R)$ uniformly in $G$.
Use the remaining candidates $d=q^k$, $2\le k\le K$. At any
one legal step we may include $k=1$ as well when $q\ne p$.

There is a constant $a>0$ depending only on the fixed parameters
such that at each legal step, apart from at most $E$ candidates,
$$
 \#\{t\in I:\ \max_{i=0,1} C_i^{(-d)}(t)<\alpha_s+\epsilon\}
                   \ \ge\ a X m^{-3(s-1)K}.                    \tag{1}
$$
One may use the following exception counts.

| Condition | $E$ |
|---|---:|
| $s=3$, every legal gap | $2$ |
| Any $s$, $D_G\ge\ln(8s)$ | $s-1$ |
| Any $s$, every legal gap | $3(s-2)$ |

In the second row one may use every controlled gap with a fixed
implicit constant in [(1) of the gap estimate](paired-gap-primes.md).
Indeed $\sum_{\ell>B^4,\ \ell\mid G}1/\ell\ll B^{-3}$ there,
so $D_G\to\infty$ uniformly by Mertens' theorem. The first and
third rows require no such hypothesis.

The exceptions can depend on the step and gap. Summing over
at most $R$ steps, **at least $(K-1-E-o(1))R$ distinct powers**
with $2\le k\le K$ work at every step for the given gap.
For $s=3$, $K=4$ this is $(1-o(1))R$ or more. For a prescribed
family of $J$ gaps with $J$ fixed, replace $E$ here by $JE$,
using a common upper bound for the family. The resulting choice
may depend on the scale, interval and prescribed gaps. The starts
can depend on the gap as well as the step. No common choice for
the set of all legal gaps is claimed.

Alternatively use first powers in $[3m^3,10m^3]$. Apply (1) with
$K=1$ to this interval, with the same exclusions. It contains
$(7+o(1))R$ primes and none equals a step prime. Thus for $s=3$
at least $(5-o(1))R$ primes work at every step for the given gap.
For general $s$ use an upper endpoint $C m^3$ with
$C>3+E$ fixed. All proofs below allow $m^3\le q\le C m^3$.
In contrast, deletion at the first power $p$ is invisible at
its own step. On the trial inputs its eligibility indicator is
periodic modulo $p\Pi$, which divides $h$.

One can also require the actual and complete cosine means together
at a slightly higher threshold. In (1) replace the maximum by
the maximum of the four real parts and replace $\alpha_s$ by
$$
                 \alpha_s+\frac{2(1-\rho)}\pi,\qquad
                 \rho=\exp(-1/(8\ln 2)).
                                                               \tag{2}
$$
The exception counts apply separately to this assertion.

## 2. Choosing one slot for several powers of the same prime

We will prescribe rotations to any fixed accuracy. For all but
$o(R)$ primes in $[m^3,Cm^3]$, the vectors
$$
       \left(2^{-n}q^{k-1}(q-1)\bmod1\right)_{1\le k\le K}
                                                               \tag{3}
$$
visit each box of a fixed finite grid on the torus at
$\gg B$ indices $n$ in $[B,2B]$ divisible by the product of the
primes through $2s$. The grid can be as fine as desired, fixed
before taking the scale limit.

To prove this, take a nonzero integer character $(a_k)$ and put
$f(x)=(x-1)\sum_{k=1}^K a_k x^{k-1}$. This is nonconstant.
Let $J_*$ be the largest allowed index. For $x$ uniform modulo
$2^{J_*}$ and $v=\lceil C_f\ln B\rceil$ with $C_f$ large enough,
$$
                  \Pr(v_2(f'(x))\ge v)=o(1/B).
$$
Indeed, if $f'$ has degree $d'>0$, at most $d'$ classes modulo
$2^w$, $w=\lfloor v/(2d')\rfloor$, meet the event. Interpolation
at $d'+1$ points in different classes would give the fixed
nonzero leading coefficient valuation at least $v-d'(w-1)$.
A constant derivative gives the bound directly.

Off this event, each output $f(x)\bmod 2^{J_*}$ has at most
$2^{2v+1}$ preimages. Within a class modulo $2^{v+1}$ the
difference quotient at $x,x'$ is congruent to $f'(x)$ modulo
$2^{v+1}$. Equal outputs therefore imply equal inputs modulo
$2^{J_*-v}$.

For $y$ uniform modulo $2^{J_*}$, the average of $e(2^{-n}y)$
over the allowed indices exceeds any fixed tolerance in modulus
with probability $\exp(-\Omega(B))$ or less. Truncating the
fractional part to its first $b_0$ bits costs at most
$2\pi 2^{-b_0}$, which can be made smaller than half the tolerance.
Partition the indices by their ordinal numbers modulo $b_0$.
Within each part the blocks of $b_0$ bits are disjoint, and the
truncated exponentials are independent with mean zero. Apply
Hoeffding's inequality to the real and imaginary parts. The
preimage bound and the derivative exception now give $o(1/B)$
failure probability with $y=f(x)$.

Since $2^{J_*}\le m^{2\ln 2}=o(m^3)$, lifting to the interval
$[m^3,Cm^3]$ costs at most a constant factor in the proportion
of integers. Even counting every failure as prime costs $o(R)$.
For each grid box take a continuous nonnegative function supported
in its interior with positive integral, and approximate uniformly
by a trigonometric polynomial to within one fourth of that
integral. Finitely many character tests at sufficiently small
tolerance prove the assertion. Finally the log of the product of
the $6m+1$ nonzero integers $|G+e|$ is $O(m^2)$, proving the
additional exclusion in §1.

## 3. Simultaneous reference rotations

Fix a trial and a list of at most $s$ distinct candidate powers.
We compare the effects of **separate** deletions at the same
starts. For each listed $d=q^k$ prescribe a turn $\beta_d$.
Call a prime active if any prescribed turn at that prime is nonzero.
Write $k_q$ for its largest listed exponent, $j_q$ for its smallest.
We will realize, for all the individual deletions on the list,
$$
       Z_i^{(-d)}(t)=e(-c_i(d)\beta_d) Z_i(t)+O(\eta)+o(1),
                                                               \tag{4}
$$
with the same formula for $Z_i^\infty$. Here $\eta>0$ is any
fixed accuracy, used in choosing the grid of §2. The number of
common starts is
$$
                       \gg X\prod_{q\ \mathrm{active}}q^{-k_q}.
                                                               \tag{5}
$$
The constants can depend on $s,K,C,\delta,\eta$. The two
integer multipliers for each $d$ are known before the turns
are prescribed. They are $(1,-1)$ if $D_G\ge\ln(8s)$.
Otherwise they are
$$
           c_0(d)=1+\mathbf1_{d\mid G-h},\qquad
           c_1(d)=-1-\mathbf1_{d\mid G+h}.                    \tag{6}
$$
Thus the only possibilities are $(1,-1),(2,-1),(1,-2)$,
since $d\nmid 2h$ for every listed candidate.

### Possible occurrences

Put $x=t+h$ and $T=\lceil(3K+5)\log_2 m\rceil$. In any
one list the total weight of coefficient $d$ after $T$ is
$\le\varphi(d)2^{-T}=o(1)$. Both lengths exceed $T$.
For each active $q$ choose an index $n_q$ by §2 to approximate
all its prescribed turns to within $\eta$, including zeros.
Require $q^{k_q}\mid x+n_q$. The six reference offsets from
$x$ are
$$
                       z=-h,0,h,G-h,G,G+h.
$$
An occurrence through $T$ in a slot $n_q+e$ requires
$$
                     q^{j_q}\mid z+e,\qquad |e|\le T .         \tag{7}
$$
For each offset at most one such $e$ exists. For $e=0$ only
$z=0,G-h,G+h$ are possible, by the exclusions on $q$ and
$d\nmid 2h$. Choose the indices distinct, also requiring
$n_q+e\ne n_{q'}$ for every nonzero displacement in (7) and
every active $q'$. This leaves $\gg B^A$ tuples when $A$
primes are active, since only boundedly many differences are
forbidden for each pair. Here $A$ denotes the number of active primes.

### Cofactor conditions

On these large inputs $d$ is automatically a proper divisor
whenever it divides the input. As $q>P$, the cofactor condition
is precisely that the input be coprime to $\Pi$. First sample
$x$ uniformly modulo $\Pi$ subject to
$$
                          (x+n_q,\Pi)=1
                        \quad(q\ \mathrm{active}).             \tag{8}
$$
The density of (8) is $\gg_s B^{-A}$. At primes through $2s$
only one residue is excluded if $A>0$. At the others at most
$A$ are excluded, giving the bound by Mertens' product theorem.
Under (8) the allowed residues at distinct primes are independent.

With conditional probability $1-o(1)$ all the unwanted
occurrences at nonzero displacements in (7) are suppressed.
Indeed each prime $\ell\le\sqrt{\ln\ln X}$ divides both $h$
and $G$. Unless it divides the nonzero integer
$$
                  D=\prod_{q'\ \mathrm{active}}(n_q+e-n_{q'}),
$$
one further allowed residue makes $x+n_q+z+e$ divisible by
$\ell$. The sum of $1/\ell$ at these available primes tends to
infinity uniformly. To see this, $|D|\ll_{s,K} B^A$, so its
prime divisors above $\ln B$ have bounded reciprocal sum by
counting factors. The sum over all primes between $\ln B$ and
$\sqrt{\ln\ln X}$ diverges by Mertens' theorem. Thus the
conditional probability of coprimality is $o(1)$ for each of
the boundedly many displacements.

It remains to decide the status at $x+n_q+G$, which also
determines coprimality at $x+n_q+G\pm h$.

* If $D_G<\ln(8s)$, require all these inputs coprime to
  $\Pi$. At each prime missing from $G$, conditional on (8),
  the extra restriction costs a factor at worst
  $1-A/(\ell-A)$. All these primes exceed
  $\sqrt{\ln\ln X}$. Their product of factors is bounded
  below by $\exp(-4AD_G)$ for large scales.
* If $D_G\ge\ln(8s)$, require all the inputs to fail
  coprimality. We may first discard $o(B^A)$ of the slot
  tuples so that, for each $q\ne q'$ among the active primes,
  $$
         \sum_{\substack{\ell\le P,\ \ell\nmid G\\
                         \ell\mid G+n_q-n_{q'}}}\frac1\ell=o(1),
  $$
  with the sum over primes. Indeed average over independent
  choices from the sets of $\gg B$ indices in §2. The
  probability of the congruence is $O(1/\ell+1/B)$ by counting
  integers. The weighted sum of these bounds is $o(1)$ since
  $\ell>\sqrt{\ln\ln X}$ and $D_G\ll\ln B$. Apply Markov and
  then impose the bounded list of forbidden differences as
  before. For a retained tuple, at every missing prime outside
  these overlaps, one allowed residue makes $x+n_q+G$ divisible
  by the prime. The probability it is coprime to $\Pi$ is
  therefore at most $\exp(-D_G+o(1))$. Summing over $q$ leaves
  conditional probability bounded below for the desired
  simultaneous failures of coprimality.

In either case a fixed positive fraction of (8) meets all the
conditions, including the nonzero displacements.

### Counting starts and checking the signs

At each inactive prime forbid the at most $6T$ classes of $x$
modulo $q^{j_q}$ giving any reference hit through $T$.
The fraction lost is $o(1)$. At active primes impose the single
class already specified. The combined modulus is at most
$\Pi(Cm^3)^{sK}=X^{.1/\ln 2+o(1)}=o(X)$, so the Chinese
remainder theorem transfers the product density to the interval.
The $\gg B^A$ tuples give disjoint classes at the active primes,
as $n_q$ ranges over an interval shorter than $q$. This cancels
$B^{-A}$ and proves (5).

For a given active $d=q^k$ the only hits through $T$ are the
middle one at $x+n_q$ and any permitted hits at
$x+n_q+G\pm h$ in the same slot. In $D_m(t),D_m(t+h)$
the middle coefficient has signs $-,+$ respectively.
The hit at $G-h$ has sign $-$ in the first reference, and
the hit at $G+h$ has sign $+$ in the second. Deleting and
then subtracting the reference therefore gives the factor
in (4) with the stated multipliers. Inactive deletions have
rotation zero up to the tail.

In a given remote column and slot a hit prescribes at most
one class of $b$ modulo $d/(d,2h)\ge q$, including when
$q=p$ and $k\ge2$. The fraction of rows affected through
$T$ is $O(T/q+T/N)=o(1)$, uniformly for every start.
The geometric tails cover the rest. This proves (4) for the
two complex means, with error at most $4\pi\eta+o(1)$.
For the actual omissions one even has, pointwise on every
row and without the start restrictions,
$$
                   U_i^{(-d)}-U_i=O(d\,2^{-L})=o(1).          \tag{9}
$$

## 4. Covering the two references at one start

Suppose more than $E$ candidates fail (1). We select $s$ of
them and assign turns so that for each $i$ the values
$c_i(d)\beta_d$ run through the $s$ equally spaced turns
$j/s$, $0\le j<s$.

* For $s=3$ select any three. Two have the same quotient
  $c_1/c_0$ modulo three, since both entries are units. Give
  them turns in $\tfrac13\mathbb Z/\mathbb Z$ making
  $c_0\beta_d$ equal to $1/3,-1/3$ respectively, and give
  the third zero.
* For general odd $s$ take $s-1$ with a common multiplier
  pair, and any further one. This is possible by the indicated
  exception counts since there is only one pair for
  $D_G\ge\ln(8s)$ and at most three in general. Assign the
  first $s-1$ turns $1/s,\ldots,(s-1)/s$ and the last zero.
  Multiplication by either entry permutes the nonzero turns.

At most $s-1$ primes are active, so (5) supplies
$\gg X m^{-3(s-1)K}$ starts. At any one such start and either
$i$, the turns $v$ for which
$\Re(e(-v)Z_i)>\alpha_s$ form an open arc of length at most
$(s-1)/(2s)$, or the empty set, since $|Z_i|\le1$. This
excludes at most $(s-1)/2$ of the equally spaced turns.
Together the two references exclude at most $s-1$ candidates.
Take $4\pi\eta<\epsilon/2$ in (4). At least one deletion thus
satisfies both strict bounds at this start. Summing over the
starts and dividing by $s$ contradicts failure of all $s$
candidates for a sufficiently small constant in (1).

For the joint assertion use the midpoint of $Z_i,Z_i^\infty$
as the complex number tested by the arc. The distance to
either endpoint is at most
$$
 \frac12\mathbb E_b |1-e(U_i)|
       =\frac{2(1-\rho)}{\pi}+o(1).
$$
Indeed the [omitted law](paired-poisson.md#1-statements)
and the [uniform reference tail](paired-disjoint.md#2-disjointness-and-exact-cancellation)
give weak convergence modulo one to mass $\rho$ at zero
and mass $1-\rho$ uniform on the circle. The chord is continuous
and has uniform integral $4/\pi$. The same law holds after
deletion by (9). This proves (2).

## 5. What follows for the unchanged comparison

There are two ways the proof involves the original table.

**Using the original as the zero turn.** In §4 the candidate
assigned zero can be replaced by the unchanged comparison.
Thus if $s-1$ deletions with a common multiplier pair fail
(1) at one trial, the unchanged comparison satisfies (1) at
that very trial. For $s=3$ the same holds for two failures
with equal quotient modulo three. In particular for controlled
gaps two such failures need no further compatibility test.
If this happens at unbounded scales with $\alpha_s+\epsilon<.832$,
it implies irrationality by the [unchanged comparison](paired-poisson.md#1-statements).

**A quantitative alternative for each coefficient.** At each
trial take any single candidate $d=q^k$ from §1. There are
$\gg X/d$ starts on which at least one of the following holds.
$$
 \begin{aligned}
   &\min_i C_i(t)<.832,\\
   &\max_i C_i^{(-d)}(t)<\begin{cases}
            -.83 &\text{if }(c_0,c_1)=(1,-1),\\
             .065 &\text{otherwise}.
                         \end{cases}
 \end{aligned}                                                 \tag{10}
$$
In particular at least one alternative occurs on $\gg X/d$
starts. For the first multiplier pair use (4) with
$\beta_d=1/2$. For the other pairs use $\beta_d=1/3$.
Each rotated real part of a point in the unit disk with
real part at least $.832$ is then at most
$$
             -.832/2+(\sqrt3/2)\sqrt{1-.832^2}<.0645 .
$$
Take $4\pi\eta<.0002$ in addition to the earlier accuracy
requirement. This proves (10) by (5).

The negative threshold always applies for controlled gaps,
and at any gap when $q=p$ and $k\ge2$. In fact at any gap,
for each fixed $q^k$ with $k\ge2$, at most one legal step
can require the weaker threshold. The congruences
$q^k\mid G\pm2p\Pi$ prescribe opposite residue classes of
$p$ modulo $q^k$. Two different step primes cannot have
difference or sum divisible by $q^k\ge m^6$.

The order of the count in (10) is sharp for a change of fixed
size in the means. Outside the reference hits through $T$,
(4) with zero rotation holds up to $o(1)$ by the remote and
tail estimates, without further restrictions. Each reference
input has an eligible hit on $O(X/(Bd))$ starts by counting
modulo $\Pi d$ and Mertens' product theorem. There are only
$6T=O_K(B)$ possible inputs.

For clarity, if $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is rational,
then eventually $Z_i^\infty=1$ and $Z_i=\rho+o(1)$ uniformly.
Indeed
$$
 V(y)=y\prod_{\ell\le P,\ \ell\mid y}(1-1/\ell)
                 -\mathbf1_{(y,\Pi)=1}-\varphi(y)
$$
with product over primes, by summing totients over divisors.
At each slot the first two terms are affine along the $h$
direction, so their contributions cancel between the two
comparisons in $F_i$. The totient tails are $2^xS$ modulo
one at start $x$. Hence
$$
 F_i\equiv-2^t(2^{2bh}-2^{ih})(2^h-1)(2^G-1)S\pmod1.
$$
The order of two modulo the fixed odd part of the denominator
eventually divides $Q_X\mid G$, and $2^t$ clears the two-part.
The omitted law gives the assertion about $Z_i$.

Consequently under rationality (4) would itself give, for every
candidate at every trial, both changed means below
$-\rho/2+\epsilon$ on $\gg_\epsilon X/d$ starts, using the
third turn. With the first multiplier pair the half turn
gives $-\rho+\epsilon$. Thus the successes after deletion are
compatible with rationality. The proof does not establish the
first alternative of (10) at unbounded scales.

## 6. One prime for a growing prescribed family of gaps

Fix $0\le\sigma<1/(s-1)$ and prescribe a nonempty family
$\mathcal G$ of at most $X^\sigma$ legal gaps. Put
$Z=m^7|\mathcal G|$. All but $o(Z/\ln Z)$ primes
$q\in[Z,2Z]$ give the following bound at every prescribed
gap and every one of its legal steps.
$$
        \#\{t\in I:\ \max_i C_i^{(-q)}(t)<\alpha_s+\epsilon\}
                                \gg X/Z^{s-1}.                \tag{11}
$$
In particular for $s=3$ one can prescribe up to $X^\sigma$
gaps for any fixed $\sigma<1/2$.

Discard all primes dividing $z+e$ at a nonzero reference
offset $z$ of §3, with $|e|\le m$, over the whole family and
all legal steps. These integers are nonzero by the size of
$G,h$ and the legality of $p$. Their number is
$O(m^4|\mathcal G|)$ and their sizes are $O(X)$, so at most
$O(m^5|\mathcal G|)=o(Z/\ln Z)$ primes are lost. For the
first-power test of §2 the bad residues occupy $o(1)$ of
the classes modulo $2^{J_*}$. Since $2^{J_*}<Z^{1/4}$,
the [Brun–Titchmarsh inequality](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44)
bounds the prime count per class by $O(Z/(2^{J_*}\ln Z))$
for odd classes. Thus this further exclusion costs $o(Z/\ln Z)$.

At any trial, if $s$ remaining primes failed (11), assign
the $s$ equally spaced turns with one zero. There are
$\gg B^{s-1}$ choices of active slots, with disjoint
congruence classes as before. No additional reference
hits are possible through slot $m$ at the active primes.
To count starts for one tuple, impose the $s-1$ prime
divisibilities and expand the coprimality conditions (8)
by inclusion and exclusion. The main term is
$\gg X/(Z^{s-1} B^{s-1})$ as in §3 and the rounding cost
is at most $s^{\pi(P)}=X^{o(1)}$, negligible by the strict
inequality on $\sigma$. Forbidding every reference hit at
the inactive prime costs at most $O(m(X/Z^s+1))$ starts,
also negligible. The remote hits through slot $L$ affect
only $O(m/Z+m/N)$ of the rows. This gives (4) for the
actual means with $(c_0,c_1)=(1,-1)$ and count
$\gg X/Z^{s-1}$ after summing over the slot tuples.
The covering argument leaves at most $s-1$ exceptional
primes per trial. Their union over the family and all steps
has size $O_s(m^3|\mathcal G|)=o(Z/\ln Z)$, proving (11).

## 7. Requiring the deleted coefficient to act

In (1) one may further require an actual change to **each**
reference angle of at least a fixed positive circular distance,
with count $\gg X m^{-3sK}$ and the same exception bounds.
Indeed perturb the zero turn in §4 by a small fixed nonzero
amount, much smaller than the slack. Every target now moves
both references, since $s$ is odd and the multipliers have
magnitudes one or two. Choose the accuracy smaller still. At
most $s$ primes need activation in (5). This version applies
also to (2), with its own exceptions.

One can additionally isolate an original nonintegral totient
in the slot of the deletion. Fix $0<\zeta<1$. Allow a count
$\gg X m^{-3sK}B^{-s}$, and a further $o(R)$ preliminary
prime exclusions. For each successful start require a slot
$n=2B+O_{s,\zeta}(\sqrt B)$ where the coefficient occurs at
$y=t+h+n$ and the following conditions hold.

* $v_2(\varphi(y))<n-\sqrt B$.
* The other five reference inputs at slot $n$ have totients
  divisible by $2^n$.
* For at least $1-\zeta$ of the rows all four remote inputs
  at that slot have totients divisible by $2^n$.

On these rows only the signed middle totient contributes
modulo one in that whole slot of the **unchanged** comparison,
by the affine cancellation in §5. This does not assert that the
earlier slots are integral.

### Choosing the slot and the start

Discard primes $q$ with $v_2(q-1)>B^{1/6}$, at cost $o(R)$
even counting integers. Use $\lfloor B^{1/4}\rfloor$ consecutive
slots centered at $2B+z\sqrt{6B}$, retaining the same multiples
as in §2. Choose a fixed negative $z$ with
$4s\Phi(z)<\zeta/4$, where $\Phi$ is the standard normal
distribution function. The proof of §2 still works since the
exponential error $\exp(-\Omega(B^{1/4}))$ absorbs every
fixed power of $B$ and $2^{J_*}=m^{2\ln 2+o(1)}$. In §3
the bound for the probability of an overlap becomes
$O(1/\ell+B^{-1/4})$, still sufficient there. Choose one
admissible tuple of slots with all primes active, as above.
Let $Q=\prod_q q^{k_q}$. The sample of starts specified by
this tuple has size $\gg X/(QB^s)$ and is a union of classes
modulo $Q\Pi$ in the interval, all in one class modulo $Q$.

### The valuation count

For any fixed number of distinct inputs $u=x+w$ of the trial,
including any prescribed row, set
$$
  S_u=\sum_{\substack{m^{10}<\ell\le Y,\ \ell\mid u\\
                         \ell\ \mathrm{prime}}}v_2(\ell-1),
                       \qquad Y=X^{1/B^{1/6}} .
$$
On this sample $(S_u-2B)/\sqrt{6B}$ converge jointly to
independent standard normals, uniformly in the distinct inputs.
Indeed on each admissible class modulo $Q\Pi$ the fixed joint
moments of order $j$ agree with those from independent uniform
residues at the score primes, up to
$O_j(Y^j m^j Q\Pi/X)=o(1)$ by CRT. This error absorbs the
centering factors too.

The [weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
give marginal mean $2B+O(\ln B)$, variance $6B+O(\ln B)$
and higher fixed cumulants $O_j(B)$. Indeed at mark $a$
the reciprocal mass is
$2^{-a}(\ln\ln Y-\ln\ln(m^{10}))+O(2^{-a/2})$ and the
Bernoulli corrections with squared
reciprocals are negligible. A nonzero input difference of
size $O(X)$ has only $O(m)$ prime divisors above $m^{10}$.
Their total contribution to any fixed cumulant is $o(1)$
by summing $(\ln\ell)^j/\ell$, decreasing on that range.
At the remaining primes the hits are mutually exclusive, so
mixed cumulants cost $O_j(\sum_{\ell>m^{10}}(\ln\ell)^j/\ell^2)$.
These estimates give the stated convergence by moments.

At each selected middle input $y$ the difference
$v_2(\varphi(y))-S_y$ is $o(\sqrt B)$ in probability.
There are no prime factors through $P$. The primes of $Q$
cost $O_s(B^{1/6})$, and other primes through $m^{10}$
cost $O(1)$ in expectation by progression counting in each
class and the same weighted prime sums. There are
$O(B^{1/6})$ factors above $Y$. To bound their marks, temporarily
drop the conditions modulo $\Pi$. Write $y\equiv a_0\bmod Q$,
$g_0=(a_0,Q)$. For $\ell>Y$ dividing $y$ write
$y=g_0 v\ell$. Then $v\le4X/(g_0Y)$, $(v,Q/g_0)=1$,
and $\ell$ lies in one unit class modulo $Q/g_0$. A mark
at least $u_0=\lceil B^{1/6}\rceil$ also requires
$\ell\equiv1\bmod 2^{u_0}$. Brun–Titchmarsh as in §6 bounds
the count at each $v$ by
$$
                    \ll\frac{X}{g_0v\varphi(Q/g_0)2^{u_0}\ln Y},
$$
since $(Q/g_0)2^{u_0}=Y^{o(1)}$. Sum over $v$ and divide by
the sample size, using $(Q/g_0)/\varphi(Q/g_0)=O(1)$. The
resulting proportion is $O_s(B^{s+1/6}2^{-u_0})=o(1)$.
Thus the larger primes cost $O(B^{1/3})$ off a negligible set.

Impose $S_y<n_q-2\sqrt B$ at each selected middle input
$y=x+n_q$, and $S_u\ge n_q$ at its five companion inputs.
All the tested addresses are distinct by the slot choice and
the step legality. The event has positive limiting probability,
and the preceding bound gives the required middle valuations
outside a negligible set. Conditional on the score event,
for each fixed row the probability of any remote score below
its slot threshold is at most $4s\Phi(z)+o(1)$ by the joint
law. Average over the rows and apply Markov. A fixed positive
fraction of the sample meets all the requirements. Applying
§4 on that fraction proves the claimed bound.
