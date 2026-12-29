# The first active slot and one summand at the other end

On almost every row at a typical start, two terms describe
the ends of the original four-column comparison at frequency one.

* The first nonintegral totient turn occurs alone in its slot.
  This turn and a known rotation give the entire remote prefix
  modulo one.
* One actual proper-divisor summand gives the entire remote
  suffix from a later slot to the cutoff, up to a small error
  in real turns.

The leading binary words of these two terms are jointly
uniform even given their locations, the early prime scores,
and accurate approximations to the two true omissions. We
select both endpoints on the same row. Section 3 extends
[Onset](paired-intact-onset.md) to the selection of one
input among $O(\ln m)$ choices.

Sections 6–7 quantify what the actual middle must do if the
intact comparison has small gain. For example, if either gain
is at most $.001$, including the middle in a prediction of
the parity of the two leading bits raises achievable success
from $1/2+o(1)$ to above $.9169$. We also give unconditional
gain bounds with a choice between the intact list and a list
missing just one summand. **Strict separation for the intact
odd pairing remains open.**

## 1. Trial and statements

Use the [disjoint trial](paired-disjoint.md#1-the-statistic)
at integer scale $X$, with
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad
 P=m/10,\qquad \Pi=\prod_{p\le P}p,\qquad h=2p_*\Pi,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Take any legal strict gap $G$ and any legal step prime
$m^3\le p_*\le 2m^3$, so $m^{1.08}\le G\le .075X$
and $p_*\nmid G+j$ for $|j|\le3m$. The physical starts
$t=3a-3+j_0$ with $4\mid a$, $.852X\le a\le.878X$,
$0\le j_0\le11$ form a consecutive interval.
Take $r$ uniform on the integers $N\le r<2N$ and
$x=t+2rh$. The columns $b=0,h,G,G+h$ have respective
signs $\sigma_b=+1,-1,-1,+1$. In particular $X\le x+b+v\le4X$
for $1\le v\le 2m$ and $Nh=X^{.8+.1/\ln2+o(1)}=o(X^{.95})$.

Use $p,q$ for primes and $\Delta_a f(y)=f(y+a)-f(y)$.
For $z\ge P$ write
$$
 \begin{aligned}
 n_{\le z}&=\prod_{p\le z}p^{v_p(n)},&
 F_z(n)&=\prod_{p\le z,\ p\mid n}(1-1/p),\\
 V_z(n)&=\sum_{\substack{1<d<n,\ d\mid n\\ n_{\le z}\mid d}}
                                      \varphi(d),&
 C_k(y)&=\sum_{v=1}^k2^{-v}\Delta_h\Delta_G V_P(y+v) .
 \end{aligned}
$$
Thus every complementary divisor in $V_P$ is rough, meaning
its prime factors exceed $P$. At references $i=0,1$ use
the actual turn $A_i$, true omitted turn $U_i$ and signed
gain $g_i$,
$$
 \begin{aligned}
 A_i&=C_L(x)-C_m(t+ih),\\
 U_i&=A_i-C_\infty(x)+C_\infty(t+ih),\\
 g_i&=\Re\mathbb E_r(e(U_i)-e(A_i)),\qquad e(y)=\exp(2\pi\mathrm i y).
 \end{aligned}
$$
The [omitted mean](paired-poisson.md#1-statements) and
[reference bound](paired-disjoint.md#2-disjointness-and-exact-cancellation)
give $\mathbb E_r e(U_i)=\rho+o(1)$ uniformly, where
$\rho=\exp(-1/(8\ln 2))=.83498887\ldots$.
Write $\|y\|$ for distance to the nearest integer and
$[y]_w=\lfloor2^w\{y\}\rfloor$ for the leading $w$ bits
of a turn.

### The two ends of the list

Put
$$
 \beta=\sqrt{6B/\ln B},\qquad
 \alpha=2B-\beta(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)).
$$
Choose any integer word length $(\ln B)^2\le w=o(\beta)$,
for example $w=\lfloor\sqrt B/\ln B\rfloor$. Set
$H=100w$ and $R=\lfloor\sqrt B(\ln B)^{1/5}\rfloor$.
Fix any integer $k\ge0$ independent of the scale.

**Theorem.** For each gap, in every block of $m$ consecutive
starts all but $o(m)$ starts have the following properties
simultaneously for all legal steps. At each such start and
step there is an event $\mathcal E$ of row probability $1-o(1)$
specified in §§2 and 4. The exceptional starts are common
to the steps. The event on rows may depend on the step.
All limits are uniform in the stated range.

* On $\mathcal E$ there is a slot
  $s=2B-(1+o(1))\sqrt{6B\ln B}$ with one selected address
  $n=x+b+s$. For every other address $x+b'+v$ with $1\le v\le s$
  the turn $2^{-v}\varphi(x+b'+v)$ is integral. At $n$ the
  turn is nonintegral with conditional probability $1-o(1)$.
  Put $J=-\sigma_b2^{-s}\varphi(n)$. Then
  $C_s(x)$ equals $J$ plus a known rotation modulo one.
  For each fixed real $u$,
  $$
            \Pr_r(s>\alpha+\beta u\mid\mathcal E)
                                      \longrightarrow \exp(-4e^u).
  $$
* On the same event a slot $L-R\le j\le L$, column $b'$ and
  prime $q>P$ give the single proper-divisor summand
  $T=\sigma_{b'}2^{-j}\varphi((x+b'+j)/q)$ with
  $$
    \mathbb E_r[|C_L(x)-C_{j-1}(x)-T|\mid\mathcal E]
                                                  =o(2^{-4w}). \tag{1}
  $$
  This approximates the entire actual suffix in real turns.
  The term has size at most $m^{o(1)}$ wherever it is used.
* At the early address let $D=n_{\le P}$ and take the first
  $k$ distinct prime factors $p_1<\cdots<p_k$ of $n$ in
  $(m^{10},\exp(B^3)]$. The event ensures that these exist
  and $W_p=\sigma_b2^{-s}\varphi(Dp)$ at these primes are
  actual proper-divisor summands. The words
  $$
                   [J]_{2w},\quad [T]_{2w},
                    \quad ([W_{p_l}]_w)_{1\le l\le k}
  $$
  are jointly uniform up to $o(1)$ in mean conditional
  total variation given the record $\mathcal H$ in §4,
  under the row law conditioned on $\mathcal E$. Thus
  the joint law with $\mathcal H$ differs by $o(1)$ in
  total variation from the product of the record law
  and independent uniform words of the indicated lengths.
  The record gives the two selected positions, all early
  scores, and predictions $\widehat U_i$ of both true omissions
  with uniform error $o(2^{-4w})$. It leaves the exact
  infinite remote tails undisclosed.

In particular for the **actual middle**
$M=C_{j-1}(x)-C_s(x)$ and a rotation $\kappa_i(t,s)$
specified in §6, we have
$$
             \mathbb E_r[\|A_i-M-\kappa_i(t,s)-J-T\|
                                     \mid\mathcal E]=o(2^{-4w}). \tag{2}
$$
The early term $J$ represents the varying part of the
prefix after the divisibility conditions and the affine
cancellation. The terms $W_p$ lie within that same
prefix and are used as additional observations. They are
already included in (2).

Section 6 gives a parity prediction test at one start and
a simultaneous test through $w-5$ bit levels. A positive
average failure rate for the latter forces a total excess
$\gg X2^{-w}$ for all but an arbitrarily small fraction
of legal primes. Section 7 gives the same implication from
a fixed deviation from uniformity of the word of the actual
middle, conditional on an enlarged record revealing one
end of the list.

## 2. Prime records and the early winner

Write $Y=\exp(B^3)$ and $Z=X^{1/B^5}$. Use the addresses
$n_{b,v}=x+b+v$, $1\le v\le\lfloor3B\rfloor$. Define
$$
 f_{b,v}=v_2(\varphi((t+b+v,2h))),\qquad
 S_{b,v}=\sum_{Y<p\le Z,\ p\mid n_{b,v}} v_2(p-1)
$$
with prime $p$. At the first $s$ with some $f_{b,s}+S_{b,s}<s$
require a single such column $b$, with
$f_{b,s}+S_{b,s}<s-H$. Require also
$|s-\alpha|\le\beta(\ln B)^{1/3}$. This is the early event
$\mathcal A$. At all other entries through this slot the
integrality follows from the valuation lower bound
$f_{b,v}+S_{b,v}$. All decisions depend only on the odd
prime hits through $Z$ and fixed parameters.

### The residue comparison used below

For $O(B)$ inputs record prime hits at any prescribed
subsets of $P<p\le Z$ excluding $p_*$. Merge any coincident
residue classes at each prime. The resulting law is within
$\exp(-\Omega(B^3))$ in total variation of the reports
obtained by taking independent uniform residues of $r$
at these primes. The same holds in any
progression of the row variable of length at least $X^{.1}$
with step coprime to the recorded primes.

Indeed the expected hit count in the product law is $O(B^2)$.
Discard patterns with more than $D_0=\lceil B^3\rceil$
hits using factorial moments, and majorize the remaining
miss indicators by even Bonferroni through order
$D_0+O(1)$. The total product-law excess is at most
$\exp(O(B^2))(C B^2)^{D_0}/D_0!$ by summing required-hit
probabilities. The total number of progression indicators
used is at most $(O(B)Z)^{2D_0+O(1)}=X^{o(1)}$ including
the factorial estimate. Thus rounding proves the assertion.
In particular for any event $E$ depending on the reports,
and any one or two primes in $(Z,X^{.3}]$ with product $d$,
at any prescribed input
$$
 \Pr(E\cap\{d\mid n_{b,v}\})=
       \big(\Pr(E)+O(\exp(-\Omega(B^3)))\big)(1/d+O(1/N)),
                                                                 \tag{3}
$$
from applying the comparison in the progression.

### The first crossing

Uniformly at each start the $S_{b,v}$ couple to independent
variables $Z_{b,v}=\sum_{l\ge1} l N_{b,v,l}$ with independent
$N_{b,v,l}\sim\operatorname{Pois}(B 2^{-l})$, to maximum error
$O(\ln B)$ off an event of probability $o(1)$.
Indeed omit prime divisors of nonzero address differences.
This has negligible hit probability as the log product of
the differences is $O(B^2m)$ and all score primes exceed
$Y$. The addresses are distinct by legality. In the
independent residue model replace the distinct classes by
independent Poisson hits at total cost
$O(B^2\sum_{p>Y}p^{-2})$. By
[weighted prime sums](prime-poisson.md#1-weighted-prime-sums),
$$
 \sum_{l\ge1}2^{l/4}
 \left|\sum_{\substack{p\ \mathrm{kept}\\v_2(p-1)=l}}\frac1p
                              -B 2^{-l}\right|\ll\ln B .
$$
For the omitted difference-primes use $2^{v_2(p-1)/4}\le p^{1/4}$.
Couple the common parts of these intensities. The unmatched
weight has exponential moment at $2^{1/4}$ bounded by
$B^{O(1)}$, proving the coupling by a union bound.

Write $p(k),F(k)$ for the point and lower tail probabilities
of a single $Z_{b,v}$. By [Poisson Extremes (3),(5)](poisson-extremes.md),
for $l=\lfloor\alpha+u\beta\rfloor$ with fixed real $u$,
$$
 \begin{aligned}
 \sum_{v\le l}F(v-1)&=e^u+o(1),&
 \max_{v\le l} F(v-1)&=O_u(1/\beta),\\
 p(k)&\ll \beta^{-2}\exp((k-\alpha)/\beta)
                                     &&\text{for all }k .
 \end{aligned}                                                  \tag{4}
$$
Thus in the independent model the probability of no
$Z_{b,v}<v$ through $l$ tends to $\exp(-4e^u)$.
The probability of a multiple crossing at one slot through
$l$ is $O_u(1/\beta)$ by summing squares. The probability
of any score through $l$ within $H+C\ln B$ of its threshold
is $O_u((H+\ln B)/\beta)=o(1)$ by the point bound.

To include the forced shifts $f_{b,v}$, their contributions
from odd primes through $P$ depend only on the gap side and
not on the step. At any $v$ their average over $m$ consecutive
starts is $O(\ln B)$ by counting multiples and using
the weighted prime sums, since $1/p+1/m\ll1/p$. The two-part
costs $O(1)$. The contribution of $p_*$ affects at most one
slot in each column and can remove a crossing with probability
$O_u(1/\beta)$ uniformly in that prime. For the remaining
shifts, the extra probability of changing the comparisons
through $l$ is bounded by
$$
 C\beta^{-2}\sum_b\sum_{1\le v\le l}(1+f^{(P)}_{b,v})
                              \exp((v-\alpha)/\beta)
$$
up to the previous near-threshold cost. Here $f^{(P)}$
omits the step prime. This expression has average
$O_u(\ln B/\beta)=o(1)$, simultaneously for all steps.
Thus Markov gives the asserted crossing law in every block
away from $o(m)$ starts, with the exceptional sets common
to all steps. Use fixed compact $u$ intervals and then let
them increase slowly by a diagonal choice, using monotonicity
on a fine fixed grid for the distribution functions.
This also proves that $\Pr(\mathcal A)=1-o(1)$ with the
required restriction on $s$.

### The true valuation at the winner

For a site $d=(b,v)$ let $E_d$ be the event that $\mathcal A$
occurs there. The events are disjoint. The contributions
to $v_2(\varphi(n_{b,v}))-f_{b,v}-S_{b,v}$ at the selected
address are $o_{\Pr}(H)$. The two-part is $O(\ln B)$
off probability $o(1)$ even summed by a union bound at the
$O(B)$ sites. The odd hit contributions from $(P,Y]$ other
than $p_*$ have selected expectation $O(\ln B)$ by the
independent residue model, since each $E_d$ uses only
score primes and the weights are bounded by $O(B^3)$ per
prime. To transfer this expectation one may first truncate
the sum at $B^{10}$ and separately bound the tail by the
second moment at each site. The second moment is
$O((\ln B)^2)$ by one- and two-prime CRT and the weighted
prime sums, with $X^{o(1)}/N$ rounding. For primes in
$(Z,X^{.3}]$ use (3) and the weighted prime sums again to
get selected expectation $O(\ln B)$. The summed error
from $1/N$ is negligible, even with the $O(m)$ bound
on each mark. Odd primes in the forced gcd give no extra
powers of two.

For primes above $X^{.3}$ use the Brun–Titchmarsh estimate
in [Onset §2](paired-intact-onset.md) with
$T_0=\lceil 10\log_2 B\rceil$. Its bound
$O(2^{-T_0})$ for any mark exceeding $T_0$ remains uniform
as the ratio of nominal length to modulus there is
$\gg X^{.09}$ even after this polynomial loss in $B$
(the available exponent before the loss is $.1$).
Sum over $O(B)$ addresses and use that at most four such
primes occur at one address. Consequently on $\mathcal A$
except with probability $o(1)$
$$
                         s-v_2(\varphi(n))\ge H/2 .            \tag{5}
$$

## 3. Conditional angles at a data-dependent input

We need the following extension of
[Onset (2)](paired-intact-onset.md#1-the-words-and-the-observations).
In this section the parameters of that proof, such as its
reduced step $H$ and its residue factor $W$, are local to
the cited estimates. The margin $H=100w$ in the selection
rule and the bound (5) retain their meanings here.

**Selection lemma.** Select **one** of $O(B)$ early addresses at
slots $v\le3B$, or none, using only prime incidences in
$(Y,Z]$ as above. At the selected address read the leading
$2w$ bits of $\pm\varphi(n)/2^v$, giving the exact valuation,
$r\bmod 2^{\lceil4B\rceil}$, and arbitrary capped valuations
of $O(B)$ prescribed affine forms at each odd prime through
$Z$, including all reports used for selection. The sign is fixed at
each address. Then on the event $v-v_2(\varphi(n))\ge H/2$ the mean conditional
total variation from uniformity, weighted by the event and
selection, is $o(1)$. The event may have small probability.
The point is that this error applies after summing over the
addresses. Applying the qualitative fixed-address theorem
separately would give no such conclusion.

Here are details tracking the changes to that proof.
In Onset §§3–10 take the test at address $d$ to be zero
unless $E_d$ holds, writing $E_d$ here for its selection
event. All $E_d$ are disjoint. Take its free gap parameter
$s_0=\lfloor H/4\rfloor$ and no disclosed low word.
The required inequality $2w+s_0\le v-v_2(\varphi(n))$
holds on our event. The Fourier cost $\mathcal E_{\rm Onset}$ in its (8)
is at most $O(2^{-2s_0/3})$. The Fejér error, even summed
over addresses, is negligible. The odd-record budget is
$O(B^2\ln Z)=o(m)$.

### Preliminary exclusions

Keep $\eta$ in Onset §4 fixed, with $\alpha_0=\eta^2$
as its lower marked exponent. All its marked primes lie
above $Z$ eventually. For either required prime class,
the count $K_d$ of marked primes at site $d$ has the same
first two factorial moments with an inserted $\mathbf1_{E_d}$
as in the independent law times $\Pr(E_d)$, up to an error
$o(B^{-2})$, by (3). In particular if $\mu$ is the reciprocal
sum for that class then
$$
              \sum_d\mathbb E\mathbf1_{E_d}(K_d-\mu)^2
                                       \le \mu+o(1).
$$
Here $\mu\to\tfrac14\ln(1/\eta)$ as the scale grows at
fixed $\eta$, for the marked primes in
$(X^{\alpha_0},X^\eta]$ in either class $3,7\bmod8$. Thus the limsup exclusion for insufficient
marked primes is $O(1/\ln(1/\eta))$. Square factors above
$X^{\alpha_0}$ cost $o(1)$ even summed over the addresses.

The failed crossing of $X^{.25}$ by the product of primes
above $X^\eta$ costs $O(\eta)+o(1)$ on the selected rows.
Indeed for $W$ in Onset §1 the expected log of its part
through $Z$ is $O(\ln Z)$ per address by the ordinary prime
power progression counts, including rounding
$O(Zm^2/N)$. Primes dividing the reduced step never hit
$W$. Even summed over $O(B)$ addresses this is $o(\ln X)$.
For $Z<p\le X^\eta$ ignore the repeated primes off
probability $o(1)$, using the same square count at $Z$.
By (3) the sum over addresses of the expected log
contributions with $\mathbf1_{E_d}$ is at most
$(\eta+o(1))\ln X$. Markov proves the claim as in §4 there.

Choose the colorings of the large primes there on the
selected rows, using the random coloring bound on the
total mass of the disjoint events. The cost is
$O(\alpha_0^{-2}/K_0)$ for fixed color count $K_0$.
Use $T_0=\lceil10\log_2 B\rceil$ as in §2 above for both
two-adic truncations in that proof, at total cost $o(1)$.
The condition on the used valuation already implies
$v_2(f(W))\le3B$. Take the narrow interval parameter
$\xi=B^{-3}$ in its §4. The total boundary cost is
$O(B(\xi+1/N))=o(1)$ by the original counting argument.

### Retained estimates

Apart from the boundary error recorded below, the retained
sum for a single address in that proof costs at most
$$
 B^{O(1)}\left(2^{-s_0/3}+\exp(-\Omega(B^2))+X^{-c}\right)
                                                                 \tag{6}
$$
after division by $N$, with constants allowed to depend on
$\eta,K_0$. The following checks justify the uniformity
needed when parameters vary.

* In Onset §§4–7 the coloring pattern count at fixed
  $\eta,K_0$ is unchanged. The extra valuation index
  $e_0\le T_0$ costs $O(\ln B)$ and $2^{e_0}\le 2B^{10}$
  only changes the cofactor lengths by $X^{o(1)}$. The
  nominal $T_1,T_2$ are unchanged. The dependence on
  $\xi$ in its (12) comes from the number of cells and
  reciprocal center spacing, each growing by $O(1/\xi)$.
  In (13)–(16) the kernel overlap and the multiplicity
  of a fixed second factor are $O(1/\xi)$, including
  the enlarged first-factor mass summed over cells.
  Thus only powers of $B$ multiply those bounds. The
  first cofactor length still exceeds $X^{.245-o(1)}$.
  The last summation of its §7 still cancels the $O(m)$
  dyads by $1/m$, without a loss in $m$ on the leading
  term. All power-saving and record-truncation errors
  there absorb polynomial factors in $m$ by decreasing
  their constants.
* In Onset §§8–10 take the sieve cutoff
  $Z_0=X^{1/B^4}$ so $R_0=B^2$. $Z_0$ exceeds $Z$ and
  is below every marked prime for large $X$. Its (18)
  has $\Delta\asymp B^4/(m\delta)$ by Mertens. The
  roughness indicator $\mathscr S$ is now itself one
  additional odd record in its §3, giving one affine
  form per prime and increasing the observation budget
  by $O(B^2\ln Z_0)=o(m)$. Thus (21) follows directly
  from that record expansion, even with no
  $\Delta e^{-cR_0}$ term. In fact the product of the
  test and the indicator is a bounded record test.
  Its common error majorant costs $\exp(-\Omega(B^2))$
  per index plus total $X^{o(1)}$ on an interval, and
  the expansion costs $X^{o(1)}$ in rounding, including
  the dyadic modulus. This also gives the prescribed
  dyadic class count by using its own progression index.
  The residue count in (17) is unaffected since
  $K=X^{o(1)}$. The grouping by $\tilde u\bmod 2^{t_0+1}$
  costs $O(B^{10})$ in (19) and (24). The remaining
  indices $e_0,t_0$ cost $O((\ln B)^2)$, and the
  logarithmic factors $m\delta\Delta$ and the reciprocal
  rough sum in its (22) are $O(B^4)$. The lost boundaries
  in §10 cost $O(m^{-8}+m^2 X^{-.045})$, also negligible
  after summing over the addresses. In (23) the absolute
  record errors absorb every polynomial in $m$, and in
  the last displayed estimate there the two density
  factors $(m\delta)^2\Delta^2$ cost $O(B^8)$. This
  gives (6) plus the stated negligible boundary cost.

Summing over the $O(B)$ addresses still costs $o(1)$
since $w\ge(\ln B)^2$. Now let $K_0$ go to infinity at
fixed $\eta$ and then let $\eta$ decrease to zero. This
proves the extension and applies in particular to the
single winner in §2, using (5).

## 4. The terminal event and the joint record

For $0\le a\le R$ take the four addresses at slot $L-a$,
with $Y_a=m\exp(\sqrt B/4)2^a$. Examine the primes above
$P$ through $Y_a e^H$ for divisibility there. Read these
positions in increasing $a$. At the first position having
any hit, require exactly one hit over its four addresses,
and its name $q$ in the primary interval
$$
                       m e^H<q\le Y_a e^{-H}.                 \tag{7}
$$
Require such a position to exist. This determines
$j=L-a$, $b'$ and $T$. Since $Y_R e^H=m^{1+o(1)}<m^2$,
the examined primes are all below $p_*$ and far below the
early candidate range. Moreover
$2^{-j}(x+b'+j)/q\ll Y_R/m=m^{o(1)}$.

The probability of any examined hit outside (7) over all
sites is $O((1+R)H/B)=o(1)$ by prime reciprocal sums.
For the primary hits, omit all prime divisors of nonzero
address differences among all $O(B)$ reported sites
including the $O(B)$ omission addresses below. At each
site the reciprocal loss is $O(B^2m/(m e^H))$ by the log
product bound. This applies even when the gap is large.
The total probability loss is $o(1)$. At the remaining
primes all primary classes are distinct and distinct from
the other reported classes. In the independent residue
model of §2 we can then replace their hits by independent
Poisson counts of mean $1/q$ independent of all nonprimary
records. The total variation cost is
$O(B^2\sum_{q>m}q^{-2})=o(1)$ by the one-prime comparison,
since a primary class is never reported twice.

The primary mass at site $a$ is
$$
 \lambda_a=\frac{\sqrt B/4+a\ln2-2H}B+
                 O\big(1/B+a^2/B^2\big)
$$
per column by Mertens. The sum over sites tends to infinity
and $\sum_a\lambda_a^2=O((1+R)^3/B^2)=o(1)$.
Consequently with probability $1-o(1)$ there is a primary
hit and there are no multiple primary hits at any one
slot. The terminal event therefore has probability $1-o(1)$.

At the winning slot $j$ and all later slots each
contribution except $T$ has a complementary prime above
the corresponding upper cutoff, except possibly terms
whose complement is a power $q^l$, $l\ge2$. The latter
sum is bounded by $2^{-j} n'/q^2\le m^{-1+o(1)}$
with $n'=x+b'+j$, since these divisors divide $n'/q^2$
when present. For the remaining terms with a given
complementary prime $p$
bound the sum at the address $z$ by $z/p$ before
weighting. The unconditional expected cost per slot
from all large primes is
$$
           \ll Y_a((Y_a e^H)^{-1}+ B/N+p_*^{-1}).
$$
This follows by summing $1/p^2+1/(Np)$ and allowing
the fixed prime $p_*$ separately. We sum nonnegative
majorants at all the candidate slots before conditioning on
$\mathcal E$. Their expectation is
$O((1+R)e^{-H}+m^{-1+o(1)})=o(2^{-4w})$, proving (1)
once $\Pr(\mathcal E)=1-o(1)$ is established.

### The early literal terms

At the chosen early site take the first $k$ distinct
prime factors $p$ in $(m^{10},Y]$, with $k\ge0$ fixed.
Require at least $k+1$ such factors. This fails with
probability $o(1)$ by §2 since these hits are independent
of the determining score event up to total variation
$o(1)$, and have mean $2\ln B+O(1)$ with variance
$O(\ln B)$ in the model. This condition ensures all
$Dp$ used are proper. Their complements are rough.
Let $\mathcal E$ be the intersection of this successful
count, $\mathcal A$ and the terminal event. Thus
$\Pr(\mathcal E)=1-o(1)$ at the stated starts. Restricting
to this event preserves the limiting law of $s$.

### The record $\mathcal H$

Give the following information.

* Give the row modulo $2^{\lceil4B\rceil}$, the four scores
  at every early slot through $\lfloor3B\rfloor$, and the
  early winning position and column. At this winning address
  give the odd valuations through $P$ capped at
  $\lceil4B\rceil$ beyond the forced valuations.
  This determines $D$ off a negligible exceptional set.
  Give the count of early candidate primes there without
  naming them.
* Give the terminal event status, the winning position and
  column, and all prime reports in the terminal test except
  that at the winning address report just the count for
  the interval (7). No name there is reported.
* Give all prime hits through $m^4$ in the first
  $\lceil5\log_2m\rceil$ omitted slots at all four bases.
  Retain the reference omissions exactly as constants.
  In the remote omissions use $V_P-V_{m^4}$ and freeze
  the real linear factor at the row-zero address.
  The error in the resulting $\widehat U_i$ is
  $O(X2^{-L}(m/m^4+Nh/X+m^{-5}))=o(2^{-4w})$ uniformly,
  since $V_{m^4}(z)\ll z m/m^4$ for the included inputs.
  The product formula for the difference uses only
  incidences. At $p_*$ any omission reports are fixed.

We explain why the valuation reports can be included in
the product-law calculations. For the early winner $d$,
first fix the row modulo
$$
           2^{\lceil4B\rceil}
           \prod_{2<p\le m^{1-1/\sqrt B}}p^{\lceil4B\rceil},
$$
with the product over primes. Its log is
$O(Bm^{1-1/\sqrt B})=o(m)$ so §2 applies on each resulting
progression. The cap failures at these small primes and
at two cost $o(1)$ even summed over all early sites, by
direct progression counting. For
$m^{1-1/\sqrt B}<p\le P$ the first hit is forced or
impossible. The probability of any extra power **at
the selected address** is $o(1)$, since conditional on
one such extra power the §2 residue comparison still
holds on that progression. Thus for each $d$ the
probability of $E_d$ and an extra power at $p$ is
at most
$$
   (\Pr(E_d)+O(\exp(-\Omega(B^3))))(1/p+O(1/N)).
$$
Summing uses disjointness of $E_d$ and reciprocal mass
$O(1/\sqrt B)$ in this short range. Consequently the
larger valuations may use first powers alone in the
word computation, with an $o(1)$ total error.

## 5. Joint uniformity in growing words

First use the terminal proxy
$$
            T'=\sigma_{b'}2^{-j}(t+b'+j)F_P(t+b'+j)/q .
$$
We have $\mathbb E[|T-T'|\mid\mathcal E]=o(2^{-4w})$.
Indeed at each tested address $z$ put
$R_z=\sum_{p>P,\ p\mid z}1/p$. The expected square
$\mathbb E R_z^2\ll m^{-2}$ by one- and two-prime
progression counting. Indeed separate the fixed step
prime of reciprocal $O(m^{-3})$. The remaining diagonal
terms cost $\sum_{p>P}p^{-3}$, the off-diagonal terms
cost $O((\sum_{p>P}p^{-2})^2)$, and the rounding cost is
$O(B^2/N)$ by Mertens. At each prime hit $q$ the omitted
factors in the product formula for $\varphi(z/q)$ cost
at most $R_z$ relatively. Thus the total error before
freezing the prefactor at one tested address is
$\ll Y_a R_z\sum_{q>P,\ q\mid z}1/q=Y_a R_z^2$,
even summed over possible hits. The mean error summed
over all slots is $\ll\sum_a Y_a/m^2=m^{-1+o(1)}$.
The frozen prefactor costs at most
$O((Nh/X)\sum_a Y_a)=o(2^{-4w})$ as well.

The record of §3 can include all the prime names of
§4 at all candidate addresses, as well as the actual
early valuation there needed by Onset. Thus $[J]_{2w}$
is asymptotically uniform jointly with the record and
the proxy and early literal words. Indeed the proxy
and early literal words are functions of the richer
record up to $o(1)$ probability, and (5) makes the
exceptional mass negligible. One can first use §3 on
$\mathcal A$ and then restrict by the other reports.
This step uses the actual row law.

For the other words it now suffices to use the independent
residue model conditional on the small-prime progression
in §4. At the late winner the hidden name has the
reciprocal law in (7) apart from the discarded primes,
even conditional on all the remaining terminal and omission
observations, its occupied position and all hit counts,
by the independent Poisson comparison. At the early winner
the candidate prime hits are disjoint in range from all
the other records. They may also be taken as independent
Poisson counts of means $1/p$, with $o(1)$ total cost.

### The terminal name

For each $1\le |l|\le2^{4w}$ and any dyadic subinterval
of (7) on scale $V$, the reciprocal phase in $lT'$ has
coefficient $\lambda=l\sigma_{b'}2^{-j}(t+b'+j)F_P(t+b'+j)$
with
$$
 e^{.9H}\le |\lambda|/V\le e^{O(R)},\qquad
                m\le V\le m e^{O(R)} .
$$
The lower estimate uses $F_P\gg1/B$. We claim uniformly
for $V\le V'\le2V$ that
$$
             \sum_{V<q\le V'}q^{-1}e(\lambda/q)
                                      \ll e^{-.15H} .
$$

Use the von Mangoldt function $\Lambda$ and Vaughan's
identity with $U=m^{.05}$,
$$
 \Lambda=\Lambda_{\le U}+\mu_{\le U}*\log
       -\mu_{\le U}*1*\Lambda_{\le U}
       +\mu_{>U}*1*\Lambda_{>U},
$$
where $\mu$ is the Möbius function. In an integer sum
over a subinterval of $[A,2A]$, $A\gg m^{.05}$, take phase
$\nu/a$ with $e^{.4H}\le |\nu|/A\le e^{O(R)}=m^{o(1)}$.
The derivative has constant sign, is monotone, and has
absolute value between $|\nu|/(4A^2)$ and $1/2$. Thus
the first derivative estimate gives a bound
$O(A^2/|\nu|)$ for the exponential sum.

The short term in the identity vanishes. In the next two
terms the small product $b$ is at most $m^{.1}$, and
the coefficient in the convolution with $\Lambda_{\le U}$
has absolute value at most $\ln b$ by summing $\Lambda$
on divisors. For the free factor take $A=V/b$ and
$\nu=\lambda/b$, removing a logarithmic weight by partial
summation if needed. The ratio is at least $e^{.9H}$,
so these sums together cost $O(VB^{O(1)}e^{-.9H})$.

In the last term take dyadic ranges $a\asymp A,b\asymp C$
with $AC\asymp V$ and $A,C\gg m^{.05}$. Use weights
$\mu(a)$ and $\sum_{d\mid b,\ d>U}\Lambda(d)\le\ln b$.
Cauchy in $a$ followed by expansion gives an upper bound
for the squared sum of
$$
    O\left(A B^2\sum_{b,b'}\left|
               \sum_a e\left(\lambda(1/b-1/b')/a\right)
                            \right|\right),
$$
where the inner interval is the intersection of the two
product restrictions with the dyadic interval.
The pairs with $|b-b'|\le C e^{-.4H}$ number
$O(C^2(e^{-.4H}+1/C))$. All others satisfy
$|\lambda(1/b-1/b')|/A\gg e^{.5H}$, so the same integer
estimate bounds their inner sums by $O(Ae^{-.4H})$.
Taking square roots and summing the $O(B^2)$ dyadic
blocks leaves a saving of $e^{-.2H}$ up to powers of $B$.
Proper prime powers cost $O(\sqrt V(\ln V)^2)$.
Partial summation with $1/(v\ln v)$ proves the claim.

The primary reciprocal mass is $\gg1/\sqrt B$. After
summing dyadic blocks and dividing by that mass the
conditional Fourier averages cost $O(e^{-.1H})$.
Omitting the exceptional difference-primes changes
them by $O(B^{5/2} e^{-H})$. Erdős–Turán through $2^{4w}$
therefore gives arc discrepancy $O(2^{-4w})$. In
particular the $2w$-bit word of $T'$ is uniform in total
variation up to $O(2^{-2w})$. Replacing $T'$ by $T$
changes this word with probability $o(1)$ by Markov
at distance $2^{-3w}$ and the same discrepancy bound
on the $2^{2w}$ boundary arcs.

### The early names

Divide $(m^{10},Y]$ into consecutive bins by accumulating
reciprocal mass $1/B$ at a time, discarding a last partial
bin of mass $O(1/B)$. The probability of any collision
in a bin is $O((\ln B)/B)$. Given the occupied bins with
single hits, each hidden early name has its independent
reciprocal law within the bin. For any $1\le|l|\le2^{4w}$
the denominator $Q$ of $l\varphi(D)/2^s$ in lowest terms
satisfies
$$
                    2^{H/2}\le Q\le m^3
$$
off probability $o(1)$. Indeed $s-f_{b,s}>H$ by the
winning rule, and $v_2(\varphi(D))\le f_{b,s}+v_2(n)$
with $v_2(n)=O(\ln B)$ except on negligible mass.
The ordinary Vaughan estimate used in
[Single Term §5](paired-intact-single-term.md)
bounds each weighted prime sum through $V\ge m^{10}$
against $e(l\varphi(D)(p-1)/2^s)$ by
$$
                 \ll (V Q^{-1/2}+V^{4/5}+\sqrt{V Q})(\ln V)^4 .
$$
Here the weight is $\ln p$ and $V\le Y$. Thus partial
summation with $1/(p\ln p)$ and division by the bin
mass give $O(e^{-.1H})$ after polynomial factors in
$B$. The same discrepancy argument proves joint word
uniformity for the fixed number of early terms and the
late term, also given the record. Together with §3
this proves the three claims in §1.

## 6. What the intact comparison now requires

For $y>1$ the [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
is
$$
 V_z(y)=y F_z(y)-\mathbf1_{y_{\le z}=1}-\varphi(y).
$$
Indeed adding the endpoint terms gives the sum over all
divisors containing $y_{\le z}$, equal to
$\varphi(y_{\le z})y/y_{\le z}$. This also explains why the
omission approximation in §4 uses only prime incidences
and a frozen linear factor. At $z=P$, the step $h$ preserves
both $F_P$ and the indicator. The two differences therefore
give
$$
 \Delta_h\Delta_G V_P(x+v)
             = h\Delta_G F_P(t+v)-\Delta_h\Delta_G\varphi(x+v).
$$
Thus (2) follows from (1) and the early winner, with
$$
       \kappa_i(t,s)=h\sum_{v\le s}2^{-v}\Delta_G F_P(t+v)
                                             - C_m(t+ih).
$$
This rotation is known given the record. If $g_i\le.001$
then by (2), the omitted mean and $\Pr(\mathcal E)=1-o(1)$,
$$
      \Re\mathbb E[e(M+\kappa_i(t,s)+J+T)\mid\mathcal E]
                                 \ge \rho-.001-o(1).          \tag{7a}
$$
This requires a specific joint dependence.

In this section use just the first $w$ of the $2w$ bits
of each of $J,T$ from §5. Give $\mathcal F$ consisting of
$\mathcal H$, the $W_p$ words, and all but the leading bit
of each of $[J]_w,[T]_w$.
Write these remaining known lower words as $u,v$
and write the unknown bits as $a,b$. On the event,
$a,b$ are asymptotically independent fair bits given
$\mathcal F$, in mean total variation. Put
$$
            Z'=e(M+\kappa_i(t,s)+(u+v)/2^w).
$$
Truncating the words costs $O(2^{-w})$, so (7a) gives
$\Re\mathbb E[Z'(-1)^{a+b}\mid\mathcal E]\ge\rho-.001-o(1)$.
Each bounded function of $\mathcal F,a$ or of
$\mathcal F,b$ has $o(1)$ correlation with that parity.
In particular under the conditional law on $\mathcal E$,
$$
 \|Z'-\mathbb E[Z'\mid\mathcal F,a]
      -\mathbb E[Z'\mid\mathcal F,b]+\mathbb E[Z'\mid\mathcal F]\|_2
                                     \ge \rho-.001-o(1).
$$
Taking the sign of $\Re Z'-c$ at a threshold $c$ uniform
in $[-1,1]$ predicts the parity with success probability
at least $(1+\rho-.001)/2-o(1)>.9169$. Some fixed
threshold attains this lower bound.

### Simultaneous prediction and the excess

Use the full original scan $I$ and delete a fixed
fraction $\delta_0\in(0,1/2)$ of starts at each end to
obtain $I'$. At legal prime $p$ write $g_p(t)$ for
the smaller of the two intact gains there. With a fixed
$0<\sigma<\delta_0$ put
$$
 D_p=\sum_{t\in I}(g_p(t)-1/N)_+
                 +2^{-\sigma |I|}\max_{t\in I}(g_p(t))_+ .
$$
Fix $\epsilon>0$. At all but an $\epsilon$ proportion
of the legal primes $p$, for **every** legal prime $p_0$
giving the present step, [Excess (1)](paired-intact-excess.md) yields
$$
          \sum_{t\in I'}\mathbb E_r\|A_0-U_0\|\ll_\epsilon D_p .
$$
Use the set $\mathcal T$ of the good starts in $I'$
from §1, common to all legal steps by partitioning into
$m$-blocks. Thus $|\mathcal T|\asymp X$. The norm of the
residual
$$
            M+\kappa_0(t,s)+J+T-\widehat U_0
$$
on $\mathcal E$, averaged over $t\in\mathcal T$ and
conditional rows there, is
$\ll_\epsilon D_p/X+o(2^{-4w})$.

For any $1\le d\le w-5$ give the same observations as
before except that the missing bit of each $J,T$ word
is the $d$th from the leading end. Restore all the
disclosed digits and put zero at the missing digits.
Use the last display with these replacements, multiply
by $2^{d-1}$ and take the nearer of $0,1/2$ modulo one
as the parity prediction. With residual norm $\le2^{-w}$
this succeeds at **every** index, since both the scaled
residual and the two scaled rounding tails together
cost at most $3\cdot 2^{-6}<1/4$. Each individual decoder
uses only its own disclosed digits. Markov applied to the
same residual at all levels therefore gives
$$
  \mathbb E_{t\in\mathcal T}\Pr_r(
       \text{some prediction fails}\mid\mathcal E)
                 \ll_\epsilon 2^w D_p/X+o(1).                 \tag{8}
$$
Each parity remains asymptotically unpredictable without
the middle, even given either one of its missing bits.
Thus if (8)'s left side is bounded away from zero for
some $p_0$, the claimed lower bound for total excess
follows, since the discounted maximum is negligible.
The conclusion uses the intact comparison throughout.

### Unconditional alternatives at one trial

Without assumptions on the middle, consider deleting just
$T$ on $\mathcal E$ and deleting nothing elsewhere.
Call this modification $A_i'$. For arbitrary unit rotations
the modulus of the average of two unit vectors at angular
difference $2\pi(T+c)$ is $|\cos\pi(T+c)|$. Choose the
rotations realizing the moduli of the means. By §5
$$
 \frac{|\mathbb E e(A_i)|+|\mathbb E e(A_i')|}{2}
                           \le 2/\pi+o(1).
$$
When $k\ge1$ the same holds with a fixed one of the
ordered $W_p$ terms deleted on $\mathcal E$ instead.
The modulus does not depend on the reference, so in either
version one of the two options gives both gains above
$.198$ at all the stated starts. This test permits the
intact option to fail. Its late variant decides using just
the single hit and the activation records.

A sharper alternative for $k\ge1$ uses **both** literal terms.
Compare the intact turn with the two modifications that
delete just $W_p$ or just $T$ on $\mathcal E$. Then the sum of the three
moduli is at most
$$
                  \int_{\mathbb T^2}|1+e(x)+e(y)|\,dx\,dy+o(1)
                     \le\sqrt3+o(1)
$$
by the same arbitrary rotations and Cauchy. Hence one
of these options has both gains above $.257$. With a
larger fixed choice of distinct $W_p$ the same argument
gives any fixed gain below $\rho$ by choosing among
sufficiently many one-literal options, with the intact
option still present. This too leaves the exact first
harmonic question open.

## 7. A conditional law forced on the middle at full word resolution

There are two useful choices for what to disclose. The first
reveals the prime producing the late term and the second
reveals the early word. Use the record
$\mathcal H^+$ giving all odd-prime hits through $Z$ at
the $O(B)$ addresses in the argument, including the early
slots through $\lfloor3B\rfloor$, all examined terminal slots
and the omission addresses. Include the row residue, the
small-power data and the exact valuation $v_2(\varphi(n))$
of the winner. In particular the terminal prime name is now
reported. This record is permitted in §3 and predicts $T$
through $T'$ to the precision there. One may further include
arbitrary valuations, with finite caps, of $O(B)$
additional prescribed affine forms at each odd prime
through $Z$. For a
second choice of record use
$\mathcal H^-=(\mathcal H,[J]_{2w},([W_p]_w)_p)$, without
the terminal prime name. The law of $[T]_{2w}$ given
this second record is uniform to $o(1)$ in mean total
variation by §5.

For any rotation $\gamma$ measurable with respect to the
chosen record $\mathcal D=\mathcal H^+$ or $\mathcal H^-$, put
$$
 \mathcal L_t(\gamma)=
  \mathbb E\left[
   \left\|\operatorname{Law}([M+\gamma]_w\mid\mathcal D,\mathcal E)
                  -\operatorname{Unif}\{0,\ldots,2^w-1\}
   \right\|_{\rm TV}\,\middle|\,\mathcal E\right].
$$
With the primes and quantifiers of (8) we have
$$
      \mathbb E_{t\in\mathcal T}\sup_\gamma\mathcal L_t(\gamma)
           \ll_\epsilon \sqrt{2^w D_p/X}+o(1).                 \tag{9}
$$
This bound includes $\gamma=0$. In particular a fixed
deviation in mean conditional total variation for the
actual middle forces genuine intact excess.

Indeed put
$K=\widehat U_0-\kappa_0(t,s)-J-T$. Given $\mathcal H^+$,
replace $T$ by $T'$ and use §3 on $J$. Given $\mathcal H^-$,
replace $J$ by $2^{-2w}[J]_{2w}$ and use §5 on $T$.
In either case the substituted $K$ plus any disclosed
rotation has its $w$-bit word uniform to $o(1)$ in mean
total variation. In fact one may replace the uniform
$2w$-bit input by a continuous uniform by moving at
most $2^{-2w}$ in the circle. Thus the chance of lying
within $\delta 2^{-w}$ of one of the word boundaries
is $O(\delta)+o(1)$ for any fixed $\delta>0$, uniformly
in the rotation. The replacement errors are also
$o_{\Pr}(2^{-w})$. By the residual bound in §6, $M$
and $K$ differ in mean circular distance at most
$O_\epsilon(D_p/X)+o(2^{-4w})$ after averaging.
The comparison now costs at most
$O_\epsilon(\delta+2^w D_p/(X\delta))+o(1)$.
Optimize over fixed $\delta$ on subsequences with
$2^w D_p/X$ converging in $[0,\infty]$. This gives (9).

There is also a converse prediction requirement using
only **the first $w$ bits of the actual middle**. Under
$D_p=o(X2^{-w})$, given $\mathcal H^+$ and $[M]_w$,
the word $[J]_{w-l}$ must be predictable with probability
$1-o(1)$ for any $l\to\infty$, $l<w$. With $\mathcal H^-$
one analogously predicts $[T]_{w-l}$. Use the same average
over $\mathcal T$ and the conditional rows. In either case
round the rearranged relation $M=K$ by truncation, with
$M$ replaced by $2^{-w}[M]_w$ and the same substitutions
as above. This changes the recovered angle by at most
$2\cdot2^{-w}$ off probability $o(1)$, so only a boundary
probability $O(2^{-l})+o(1)$ remains. These are necessary
conditions on the real proper-divisor middle. Joint
cancellation with the two exposed summands is not excluded.
