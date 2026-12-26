# Large alternating sums of the actual integer labels

Here is an unconditional lower bound on the [alternating sums](paired-alternating.md#1-statement).
It uses one entering slot of the proper-divisor lists. We keep both the
strict pair and the original odd pairing. No hypothesis on the series
or on the five readings is used.

## 1. Result

Keep $t=3n-3+j\in I$, $B=\ln m$ and $N=\lfloor X^{.8}\rfloor$.
For **every** permitted strict pair and all sufficiently large scales,
there is an admissible $H$ in the
[disjoint construction](paired-disjoint.md#1-the-statistic) such that
$$
 \#\{t\in I: |A_M(t)|\ge c/B\}\ \ge\ X\exp(-C m/B)                 \tag{1}
$$
for absolute constants $c,C>0$. This works for each reference $i$
and every even $M\in[m,2m]$. It also works for at least a fixed
positive fraction of the even $M$ in **each** interval of $m$
consecutive integers in $[2,2N]$, for instance lengths within $m$ of $N$.

For **every** admissible $H$ there is also a version on a subprogression.
Some $1\le q\le P$ works in (1) with $A_M$ replaced by
$$
 A_{M,q}(t)=\sum_{k=0}^{M-1}(-1)^k
   \operatorname{ctr}\big(D_m(2(N+qk))-D_m(i)\big).
$$
Use the same lengths with $2N$ replaced by $\lfloor 2N/q\rfloor$.
These indices all belong to $[N,3N]$ in the variable $r$, as in the
alternating-sum bounds. For $q=1$ the two sums agree up to $(-1)^N$.

**Lower bound throughout the deviation range.** Put $\sigma=(mB)^{-1/2}$.
Under the very same conditions on $H,q,M$, for every center $y$ on
the circle and $1\le\lambda\le\sqrt{m/B}$, we have
$$
 \Pr_{t\in I}\big(\|A_{M,q}(t)-y\|\ge c\lambda\sigma\big)
                 \ge \exp(-C\lambda^2).                         \tag{1a}
$$
Section 6 proves this stronger result. At $\lambda=1$ a positive
proportion reach the scale of the root mean square upper bound
under rationality. At $\lambda=\sqrt{m/B}$ this recovers (1).
These bounds are compatible with rationality, since the entering
terms giving them would still be present in that case.

## 2. A single slot

Write $h=3H$, $U=\Pi p_*$, $F_U(v)=\prod_{p\mid U,\ p\mid v}(1-1/p)$,
$e(y)=\exp(2\pi i y)$, and $\Delta_a V(v)=V(v+a)-V(v)$.
Use the leftmost $\lfloor X/m^3\rfloor$ integers of $I$, starting at
$t_0$. Let $v=t+m+1+2hN$ and $v_k=v+2hqk$. Shifting the lists one
slot gives
$$
 A_{M,q}(t+1)-2A_{M,q}(t)\equiv W(t):=
 2^{-m}\sum_{k=0}^{M-1}(-1)^k\Delta_G\Delta_h V(v_k)\pmod1.       \tag{2}
$$
The dropped terms are integral and the reference occurs with total
weight zero. It suffices to force $c'/B\le W(t)\le C'/B$. Then for
large scales at least one of $|A_{M,q}(t)|,|A_{M,q}(t+1)|$ is
$\ge c'/(3B)$, with at most twofold counting.

We first arrange many primes $2m<p\le4m$ at which one coefficient
of the sum in (2) is large. The choices below give $\gg m/B$ such
primes. For each of them take the residue $a_p$ defined by
$$
 4hq a_p\equiv-1\pmod p .
$$
We will require, for a sufficiently small absolute $\eta>0$,
$$
 \|a_ph/p\|\ge\eta,\qquad \|a_p G/p\|\ge\eta,\qquad
                       \|M/(2p)\|\ge\eta.                        \tag{3}
$$
Here $\|\cdot\|$ denotes distance to an integer.

## 3. Choosing the step and lengths

The prime number theorem gives $(2+o(1))m/B$ primes in this band.
At most $(\ln2+o(1))m/B$ divide $G$ by the size of its product of
prime factors. Discard them.

First take $q=1$, allowing $p_*$ to vary among its admissible primes
in $[m^3,2m^3]$. The first norm in (3) is $1/4+O(1/p)$. For a fixed
remaining $p$, the residue $a_pG$ permutes the nonzero classes as
$p_*$ runs through those classes modulo $p$. The second condition
therefore removes $O(\eta p+1)$ classes.

Each class contains $O(m^2/B)$ primes in $[m^3,2m^3]$. To see this,
use the [elementary upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
on the progression of length $D\asymp m^2$ with step $p$ and
$z=\lfloor m^{1/4}\rfloor$. Each modulus $[d,e]$ of the sieve is
coprime to $p$, giving the same main term and rounding error,
$O(D/\ln z+z^4)$. There are $\asymp m^3/B$ admissible primes $p_*$
since excluding the prime factors of the $6m+1$ integers $G+s$ with
$|s|\le3m$ removes $O(m^2/B)$. Thus the excluded fraction for any
one $p$ is $O(\eta+1/m)$. By averaging, some admissible step keeps
$\gg m/B$ primes satisfying the first two conditions.

For the version with fixed $H$, vary $1\le q\le P$ instead. Each of
$a_ph$ and $a_pG$ takes distinct nonzero residues modulo $p$ as $q$
varies. At most $O(\eta p+1)$ of these $q$ fail one of the two tests
for a given $p$. Again some $q$ keeps $\gg m/B$ primes.

For $m\le M\le2m$ the last condition in (3) holds automatically
when $\eta<1/8$. In an interval of $m$ consecutive integers only
$O(\eta m+1)$ even lengths fail it for a given $p$, since
$2m<p\le4m$. For sufficiently small $\eta$, at least half the even
lengths in any such interval keep at least half the remaining primes.
This proves the required supply for each of the lengths claimed.

## 4. Prescribing the prime contributions

Take a set $\mathcal P$ of $\lfloor\delta m/B\rfloor$ primes
satisfying (3), for a fixed sufficiently small $0<\delta<.01$.
Write $L=\prod_{p\in\mathcal P}p$ and $R=UL$. Then
$$
 \ln R=(.1+\delta+o(1))m,\qquad
 J:=X/(m^3 R)\gg N X^{.02}.
$$
First choose $t\bmod U$ with $F_U(v)\ge1/4$. A positive proportion
of classes work, since the average of $F_U$ is
$\prod_{p\mid U}(1-1/p^2)\ge\prod_{n\ge2}(1-1/n^2)=1/2$.

For $z$ equal to any of the four arguments at a slot, expand
$$
 V(z)=z F_P(z)-\mathbf1_{(z,\Pi)=1}
 -z F_U(z)\sum_{l\mid L}\frac{\mu(l)}l\mathbf1_{l\mid z}
              \sum_{\substack{d\le4X\\(d,R)=1}}
                     \frac{\mu(d)}d\mathbf1_{d\mid z}.          \tag{4}
$$
This follows from the [divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and $z<4X$. The first two terms and the term $l=d=1$ disappear
from (2) since they are affine on progressions of step $h$.

Take $d=1$ first. For each $l\mid L$, $l\mid z$ selects one
class of $k$ modulo $l$ since $(l,2hq)=1$. As $l$ is odd, the
alternating sum of the increasing positive weights $z/2^m$ on
that class is $O(1)$. Thus all composite $l$ together cost
$O((\sum_{p\in\mathcal P}1/p)^2)=O(B^{-2})$. For $l=p$ prime,
replace $z/2^m$ by $t_0/2^m$ on the lower side and
$(t_0+G)/2^m$ on the upper. The errors are monotone in $k$ and
$O(m^{-3})$ because $Nh/X$ decays by a power of $X$. The same
alternation thus costs $O(m^{-3}/p)$ for prime $p$.

Write $a=2^{-m}t_0 F_U(v)$ and $b=2^{-m}(t_0+G) F_U(v+G)$,
constant in the chosen class since $U\mid h$. Define
$$
 L_p(u)=\sum_{k=0}^{M-1}(-1)^k\mathbf1_{p\mid u+2hqk},\qquad
 f_p(u)=b\Delta_h L_p(u+G)-a\Delta_h L_p(u).
$$
The prime contribution after replacement is $f_p(v)/p$. The function
$f_p$ has mean zero modulo $p$ and bounded magnitude by the odd-step
alternation. Its Fourier coefficient at $a_p$, with the convention
$p^{-1}\sum_u f_p(u)e(-a_pu/p)$, equals
$$
 (e(a_ph/p)-1)(b e(a_pG/p)-a)
                \frac1p\sum_{k=0}^{M-1} e(-k/(2p)).
$$
Indeed $2hqa_p\equiv(p-1)/2\pmod p$. The last factor has modulus
$|\sin(\pi M/(2p))|/(p\sin(\pi/(2p)))$. All three factors are
bounded away from zero by (3) and $a\gg1$, using
$|b e(y)-a|^2=(b-a)^2+4ab\sin^2(\pi y)$ for $b\ge0$.

Consequently the mean of $|f_p|$ is bounded below. By mean zero and
boundedness, $f_p\ge c_1$ on at least $c_1p$ classes for an absolute
$c_1>0$. Choose any such class for $v$ at each prime. The Chinese
remainder theorem gives $\gg R c_1^{|\mathcal P|}$ classes of $t$
modulo $R$, including the choices modulo $U$. Throughout each one,
the $d=1$ terms of (4) in (2) sum to a value between two positive
constant multiples of $1/B$, since $\sum_{p\in\mathcal P}1/p\asymp1/B$.

## 5. Remaining divisors on the prescribed classes

On any one of these classes let $t=t_*+Rj$ run over the chosen
interval, of length $\asymp J$ in $j$. We show that the root mean
square contribution to (2) from $d>1$ in (4) is
$$
                  O((PB)^{-1/2}+m\sqrt{M/J})=O(\sigma).            \tag{5}
$$
As $\sum_{l\mid L}1/l=O(1)$, it suffices by the triangle inequality
to prove this for each $l$ and each of the four shifts separately,
omitting the coefficient $\mu(l)/l$. The factor $F_U(z)$ is constant.
Restrict $k$ to the class modulo $l$ selected by $l\mid z$, which
does not change with $j$ since $l\mid R$.

Expand $\mathbf1_{d\mid z}$ in additive characters as in the
[mean square argument](paired-alternating.md#4-high-divisors-in-mean-square).
The zero frequency costs $O(\sum_{d>P}d^{-2})=O(1/P)$ by alternation
on the selected class of $k$. Each other reduced frequency $u/s$ has
$(s,R)=1$, $s>P$ and coefficient bounded by $\sum_{s\mid d}d^{-2}
\ll s^{-2}$. The frequencies in $j$ are $Ru/s$, distinct modulo one
on reduction, still with denominator $s$. Split $z/2^m$ into a
bounded factor depending on $t$ alone and a bounded weight in $k$
of bounded variation. In each part the sum over the selected $k$ has
absolute value
$$
 \ll\min(M,1/\|2hqlu/s+1/2\|).
$$
This follows by partial summation on the class of odd step $l$.
Since $(s,2hql)=1$ and $s$ is odd, summing the squares over reduced
$u\bmod s$ gives $O(s\min(s,M))$.

In $D\le s<2D$ there are $O(D/B)$ possible denominators by the
[elementary upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square),
since $(s,R)=1$ excludes every prime through $P$. The sum of squared
coefficients is thus $O(\min(D,M)/(BD^2))$. The [additive large sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
multiplies this by $O(1+D^2/J)$ for the mean square. The interval in
$j$ may be translated to start at zero by changing constant phases.
Summing square roots over dyadic bands from $P$ to $4X$ proves (5).

It follows that at least half the starts in each chosen class have
the required bounds on $W(t)$. There are
$\gg J R c_1^{|\mathcal P|}\ge X\exp(-O(m/B))$ such starts.
Applying (2) proves (1).

## 6. Varying the bias on the selected primes

We prove (1a). Partition $I$ into blocks of $\lfloor X/m^3\rfloor$
consecutive integers, omitting the last incomplete block and the last
full one to keep $t+1$ in range. Sections 4 and 5 apply uniformly to
each such block with $t_0$ its left endpoint. Fix one block and one
of the positive proportion of classes modulo $U$ from Section 4.
Choose $v\bmod p$ independently and uniformly at each $p\in\mathcal P$,
and write $\mathbb P_0$ for the product measure. This specifies a
uniform class modulo $R$ among those extending our fixed class, by
the Chinese remainder theorem.

For each $l\mid L$, $l>1$, let $f_l$ be given by the same formula
as $f_p$ with modulus $l$ instead of $p$, keeping the same $a,b$.
Under $\mathbb P_0$ every $f_l$ is bounded by an absolute constant
and has mean zero, since the selected terms alternate on one class
modulo odd $l$ and $v\bmod l$ is uniform. Put
$$
             Y= -\sum_{l\mid L,\ l>1}\frac{\mu(l)}l f_l(v).
$$
This time retain all composite $l$. Freezing $z/2^m$ in the $d=1$
part of (4) as in Section 4 costs $O(m^{-3}/l)$ at each $l$, by the
same monotonicity. Thus on **each** class modulo $R$ the root mean
square of $W(t)-Y$ over that class in our block is $O(\sigma)$ by (5).

Fix either sign $s=\pm1$. For a small constant $\kappa>0$ set
$\theta=\kappa\lambda\sqrt{B/m}$. Change the probability of a
residue record by the density
$$
    Z=\prod_{p\in\mathcal P}(1+s\theta f_p(v)),\qquad
    d\mathbb P_s=Z\,d\mathbb P_0.
$$
All factors lie in $[1/2,3/2]$ if $\kappa$ is small enough. Each has
mean one, and the records stay independent under $\mathbb P_s$.
Section 4 gives $\mathbb E_0 f_p^2\asymp1$ by the Fourier coefficient
lower bound and boundedness. The prime terms of $sY$ have expectation
$$
      \theta\sum_{p\in\mathcal P}\frac{\mathbb E_0 f_p^2}{p}
                        \asymp \theta/B .
$$
For composite $l$, changing one prime distribution at a time gives
$|\mathbb E_s f_l|\ll\theta\omega(l)$, where $\omega(l)$ counts
the primes dividing $l$. Indeed each change affects the mean of
a bounded function by $O(\theta)$, and the other primes do not enter
$f_l$. Thus the composite terms cost only $O(\theta/B^2)$ in the mean,
since
$$
 \sum_{l\mid L,\ \omega(l)\ge2}\frac{\omega(l)}l
     =\sum_{p\in\mathcal P}\frac1p
            \left(\prod_{p'\in\mathcal P,\ p'\ne p}(1+1/p')-1\right)
     \ll B^{-2}.
$$
It follows that $\mathbb E_s(sY)\asymp\theta/B=\kappa\lambda\sigma$
up to absolute factors.

Changing just the record at $p$ changes $Y$ by at most
$O(\sum_{p\mid l,\ l\mid L}1/l)=O(1/p)$. Expose the independent
records one at a time. The successive changes of the conditional mean
are orthogonal and have these same bounds, giving
$$
 \operatorname{Var}_s(Y)\ll\sum_{p\in\mathcal P}p^{-2}\ll\sigma^2.
$$
For $\lambda$ above a sufficiently large absolute constant,
Chebyshev's inequality therefore places $sY$ between two positive
constant multiples of $\lambda\sigma$ with $\mathbb P_s$-probability
at least $1/2$. Call this event $\mathcal D$. Under the original
uniform measure,
$$
 \mathbb P_0(\mathcal D)
 \ge\frac{\mathbb P_s(\mathcal D)^2}{\mathbb E_0 Z^2}
 \ge\tfrac14\exp(-O(\theta^2|\mathcal P|))
 \ge\exp(-O(\lambda^2)),
$$
by Cauchy–Schwarz and independence, since each squared factor has
mean $1+O(\theta^2)$.

In every class of $\mathcal D$ at least half the actual starts have
$sW(t)$ between positive constant multiples of $\lambda\sigma$ by
the uniform root mean square estimate on $W-Y$, increasing the lower
cutoff for $\lambda$ by an absolute factor if necessary. Each class
has $J+O(1)$ starts in the block. Summing over the classes modulo
$U$ and all blocks proves this estimate for a fraction at least
$\exp(-O(\lambda^2))$ of $I$, separately for each sign.

Finally use the sign of the representative of $y$ in $[-1/2,1/2)$,
choosing either sign at zero. Since $\lambda\sigma\le1/B=o(1)$,
these starts have $\|W(t)+y\|\gg\lambda\sigma$. By (2) at least
one of $A_{M,q}(t),A_{M,q}(t+1)$ has distance $\gg\lambda\sigma$
from $y$ on the circle. This costs at most a factor of two in the count.
For smaller $\lambda\ge1$ use the estimate at the fixed lower cutoff
and enlarge $C$. This proves (1a).

## 7. Every step and every even length

A smaller count removes the restrictions on $H,q,M$. For each fixed
$\epsilon>0$, every allowed gap and $H$, every $q\ge1$ and even
$M\ge2$ with $q(M-1)\le2N$, either reference and any center $y$,
we have at all sufficiently large scales
$$
 \#\{t\in I:\|A_{M,q}(t)-y\|\ge c_\epsilon/B\}
                         \ge X^{1-\epsilon}.                    \tag{6}
$$
The successful starts may depend on these choices.

Take $\lfloor\delta m/B\rfloor$ primes $3m<p\le6m$ avoiding $qMG$,
where $\delta=\min(.005,\epsilon\ln 2/2)$. The prime number theorem
supplies them since $qM\le4N$ and $\ln(qMG)\le(1.8\ln2+o(1))m$.
Keep the notation and classes modulo $U$ from Section 4. For each
selected prime, $L_p$ is nonzero since the $M$ indices visit some
class modulo $p$ an odd number of times. Indeed the counts take two
consecutive values as $p\nmid M$, and the signs in a class alternate.
As $L_p$ has mean zero and $p\nmid h$, the integer function
$D=\Delta_h L_p$ is nonzero and takes both signs.

On the single cycle $u\mapsto u+G\bmod p$, some $u$ has
$D(u)<0\le D(u+G)$. This gives $f_p(u)\ge a\gg1$. Likewise
$D(u)>0\ge D(u+G)$ gives $f_p(u)\le-a$. Prescribe just one class
for $v$ at each prime, with the sign chosen as in Section 6.
The $d=1$ part of (4) in $W$ now has the chosen sign and magnitude
$\asymp_\epsilon 1/B$ by the same composite and freezing bounds.

For arbitrary $q$, (5) still holds. In the squared geometric sum
bound put $s'=s/(s,q)$. Since $(s,2hl)=1$, the arguments over all
$u\bmod s$ are $1/2+j/s'$ with multiplicity $s/s'$. The oddness
of $s'$ gives $O(s\min(s',M))$ for the sum of squares as in
[the alternating estimate (9)](paired-alternating.md#4-high-divisors-in-mean-square).
All other steps of Section 5 apply unchanged. Thus even on the first
block at least a constant times $UJ$ starts give the required signed
bounds on $W$. Equation (2) gives (6), since
$UJ=X/(m^3L)=X^{1-\delta/\ln2+o(1)}$.
