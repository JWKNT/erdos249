# Individual divisor coefficients and the number of simultaneous gains

Use [the disjoint lists](paired-disjoint.md) over the full scan $I$,
with the same odd pairing, $N$ rows, lengths $L,m$, first harmonic
and true omissions. Use [controlled gaps](paired-gap-primes.md)
satisfying (1) there, with a common fixed implicit constant.
Write
$$
 B=\ln m,\qquad P=m/10,\qquad H=2\Pi,\qquad h_p=pH.
$$
Deleting a divisor means dropping its coefficient at **every**
eligible occurrence, including in the references.

## 1. The estimates

Fix a positive integer $k$. Use the set
$$
 \mathcal D_k=\{3u:\ u\text{ is a product of at most }k
       \text{ distinct primes in }(\sqrt m,P]\}.
$$
Include $u=1$. One may also include any fixed finite collection
of odd squarefree $d>1$, for instance $5,7,15$. Let $S,T$ be
subsets to delete. For $d=3u$ with $u>1$ from the growing
family let
$$
       \mathcal N_d=\{n\ge1:\|3\varphi(d)2^{-n}\|\ge1/4\}.
$$
For $3$ and any additional fixed $d$ use only
$\mathcal N_d=\{1+v_2(\varphi(d))\}$. Put
$w_d=|\mathcal N_d|$ and
$$
                  d(S,T)=\frac1B\sum_{d\in S\triangle T}
                                              \frac{w_d}{\varphi(d)}.
$$
At each sufficiently large scale there is a common subset $S_*$
such that for every $S$ and every controlled gap the following
estimates hold with constants $a>0$, $K<\infty$ independent of
the scale, choices and gap.

* At every legal step and for each reference separately,
  at least $aX d(S,S_*)$ starts have gain greater than $.62$.
* At all but at most $K$ legal step primes, at least
  $aX d(S,S_*)$ starts have both gains greater than $a$
  simultaneously.

The gain is the true omitted mean minus the retained actual mean.
Using the corresponding retained omissions gives the same result.
Constants may depend on $k$ and the fixed collection.

In particular, for **all but at most one individual divisor**
$d$ in this set, deleting that coefficient alone gives these
conclusions with count at least $aXw_d/(B\varphi(d))$. Indeed
unless $S_*$ contains $d$, its distance to the singleton
is at least this weight. Among its own members only one can have
weight greater than the sum of all the others. Thus either $3$
or $5$ alone suffices across all controlled gaps if both are
included. The theorem also bounds the unchanged list using
$d(\varnothing,S_*)$. We have no proof that this is positive.

## 2. Localizing a failure on congruence classes

Use $\Delta_v=E^v-1$ for ordinary translation $E$,
$Y_S(t)=\sum_{n\ge1}2^{-n}V_S(t+n)$ for the retained table
and
$$
                 L_{p,F}=\Delta_{h_p}\Delta_{2h_p}\Delta_F .
$$
Let $0<\eta\ll1$ be at least an inverse fixed power of $m$.
Suppose that at gap $F$ a selection $S$ has either of the
following properties along a sequence.

1. At some prime $p$ one reference gains more than $.62$ on
   only $o(\eta X)$ starts.
2. At a diverging number of primes the larger of the two
   actual cosine means is at least $\rho-o(1)$ outside
   $o(\eta X)$ starts per prime, uniformly on this family.

Take $t$ uniform in any interval of length $\asymp X$ inside
a fixed strict interior of $I$, restricted to any union of
classes modulo $H$ of density $\gg\eta$. In the second case
draw $p$ uniformly in the indicated family. Then
$$
                 \mathbb E_{p,t}\|L_{p,F}Y_S(t)\|=o(1).        \tag{1}
$$
The classes need not be the same at the different intervals
where we invoke this estimate. They should be independent of
the sampled prime.

At any large input the only possible deleted divisor is
the entire part supported on primes through $P$, so the
weight removed is $O_k(m^k)$ (with the fixed collection
absorbed in the constant). Scaled entering slots and omission
turns change by $O_k(m^k2^{-L})$. The doubling and sliding
properties used in [the common exception proof, §2](paired-intact-cross.md)
are unchanged. In case 1 use an intermediate threshold strictly between
$.62$ and $3\rho/4$. Any start passing that threshold passes
$.62$ for both omission conventions for large $m$. Thus (7) of
[the fixed-threshold proof](paired-intact-threshold.md)
bounds the sum on a strict interior by $o(\eta X)$ plus
an exponentially small error. This proves (1).

In case 2 use [the growing-family proof](paired-intact-diverging.md),
with one change in its limiting path argument. All translations
by $jH$ for $|j|\ll NM$, $M=m^3$, preserve the sampling law
up to total variation $o(1)$ since $NMH=o(\eta X)$.
Every fixed ordinary time translate has density ratio
$O(1/\eta)$ against the full scan. Thus the lower hypothesis
holds in probability at every such translate. Parts 1 and 2
of that proof apply unchanged at each translate, including the
mean identity (2) and the independence argument uniform in
the base.

Take a joint limit at all ordinary time translates. Use the
nonstationary argument of [Many, §8](paired-intact-many.md).
The next type is still an invertible shift of the current type
because the empirical laws record all ordinary translates,
so the conditional supports still square. The excesses $U_j,W_j$
of that proof are equal here, by translation invariance in
multiples of $H$ up to vanishing errors. Its potential inequality
therefore reads
$$
      P_{j+1}\ge P_j+(1-\lambda)W_j+R_j,\qquad \lambda<1.
$$
As there, all three sequences are nonnegative, $P_j$ is
bounded and $R_j\to0$ as $j\to+\infty$ forces the support
diameters to vanish in probability and $P_j\to0$.
Consequently $P_j=W_j=0$ throughout. The equality argument
of §3 of the growing-family proof now applies, comparing two
edges at separation $2h_p$ with the same parity coefficient.
This gives (1).

## 3. Commuting two failures

Suppose two distinct selections $S,T$ satisfy the hypotheses
of §2, possibly different cases, at gaps $F,G$ respectively,
with
$$
                       \eta=d(S,T).
$$
This parameter is $\gg_k m^{-k}/B$ and $O_k(1)$ by $w_d=O_k(B)$ and the
reciprocal prime sum over $(\sqrt m,P]$. Take $p,q$ independently
as in that section. The shifts in the commuted product below
use the gap corners
$$
                           0,\quad F,\quad G,\quad F+G .
$$
We can mark either $0$ or $F$ as the target corner $b$.
Take an interval of length $.001X$ near the left end of the
scan with both its translates by $F$ and by $G$ in a fixed
strict interior, as is the interval itself. This is possible
since $|I|=.078X+O(1)$ and $\max(F,G)\le .075X$.
Sample $t$ there in any union of classes modulo $H$ of
density $\gg\eta$, independent of $p,q$. Then
$$
             \mathbb E_{p,q,t}
        \|L_{q,G}L_{p,F}(Y_S-Y_T)(t)\|=o(1).                 \tag{2}
$$
Indeed in the term with $Y_S$ use (1) at shifts by zero
and $G$, each with additional step translations of size
$O(MH)$, and similarly for $Y_T$ after commuting. Adding
these step translations preserves the classes and changes
the interval law by $o(1)$. No invocation of (1) at the
sum of the gaps is needed.

We now construct a union of classes for which (2) is impossible.

## 4. Isolating an address

Put $R=\lceil (k+2)\log_2 m\rceil$. Every $n\in\mathcal N_d$
is at most $R$ for large $m$. For each $d\in S\triangle T$
and $n\in\mathcal N_d$ impose
$$
                 x=t+b+n,\qquad (x,H)=d.                     \tag{3}
$$
Its density modulo $H$ is $\varphi(H)/(H\varphi(d))$
since $d$ is odd and squarefree, hence $\asymp1/(B\varphi(d))$.
The only candidate at this address after any step translations
is $d$. It occurs if every prime dividing it occurs to
exponent one.

Let $C$ be a constant above all prime factors in the fixed
collection and above $3$. At every other odd address $t+b'+n'$
with corner $b'$ and $1\le n'\le R$, require a prime factor
in $(C,\sqrt m]$. These conditions are imposed on the labels
before adding step translations. If a different corner were
to give the identical target address we could not impose
this condition. The choice of $b$ below excludes this case.
All requirements persist under translation by $H$ and
preclude every deleted divisor at the other addresses. Even
addresses already preclude them by parity.

We prove that a **fixed positive fraction** of (3) survives,
uniformly in $d,n$, using one choice of $b$ throughout. This
calculation takes place in uniform residues modulo $H$.

### 4.1 Choosing the orientation

For a difference $z$ put
$$
 L(z)=\sum_{\substack{B^4<\ell\le\sqrt m\\\ell\mid z}}1/\ell,
 \qquad W=L(0)=\ln B-\ln\ln B+O(1)
$$
by Mertens. Here and throughout $\ell$ ranges over primes.
Choose $D=G+F$ or $G-F$ so that
$$
                    L(D+e)\le 3W/4
               \qquad(2\mid e,\ |e|\le R).                    \tag{4}
$$
Indeed if both choices failed there would be even $e,e'$
for which the two divisor sets intersect in mass at least
$W/2$. Such primes divide $F+(e-e')/2$, contrary to the
controlled-gap hypothesis. Take $b=0$ for the sum and $b=F$
for the difference. The relative corners are now
$0,\pm F,G,D$ with the appropriate sign on $F$. Other odd
addresses give differences $z=b'-b+n'-n$ with $n'-n$ even.
At the target corner $L(z)=0$ for $n'\ne n$. The two
single-gap corners have $L(z)=o(1)$. At the fourth corner
(4) applies, ruling out an identical address, and the
corresponding prime sets for distinct shifts are disjoint
since $B^4>2R$. In particular
$$
         \sum_{2\mid e,\ |e|\le R}(\exp L(D+e)-1)
                     \le \tfrac43(\exp(3W/4)-1).              \tag{5}
$$
Use the chord bound for the exponential on $[0,3W/4]$
and the sum bound $W$ on these $L$ values.

### 4.2 A lower bound on simultaneous exclusions

First expose the residues through $B^4$. For any such residues
the number of unwanted addresses in each column still missing
a prime in $(C,B^4]$ is $O_C(R/\ln R)=O_k(B/\ln B)$.
Indeed in the slot variable each prime excludes one residue.
For detail, use Selberg's upper sieve with squarefree support
through $R^{.1}$ and primes between $C$ and $R^{.01}$.
The denominator with factors $1/(\ell-1)$ is $\gg_C\ln R$,
by Mertens and truncation since the product-weighted mean
of the logarithm of the modulus is at most
$(.01+o(1))\ln R$. The rounding error is $R^{.2+o(1)}$
as in [the two-slot calculation, §3](paired-intact-second-slot.md).
This count is uniform in the residue choices.

For $B^4<\ell\le\sqrt m$, the residue of $x$ is independently
uniform among nonzero classes by (3). Each distinct nonzero
class requested by surviving labels has hit probability
$1/(\ell-1)$. Replace their mutually exclusive hit indicators
at each prime by independent Bernoulli indicators with these
probabilities, identifying identical requests. The total
variation error is
$$
              O\left(R^2\sum_{\ell>B^4}\ell^{-2}\right)=o(1).
$$
Indeed the multiple-hit probability and the summed changes in
the zero- and one-hit probabilities cost $O(R^2/\ell^2)$ per
prime.

In this product model the probability that a given surviving
address at difference $z$ is still missed is at most
$$
               \exp(-W+L(z)).
$$
The largest such bound is $o(1)$, and the sum is $O(1)$
by (5) and $B/\ln B\ll e^W$. The events of being hit are
increasing in independent indicators. Hence their intersection
has probability at least the product of the individual
probabilities, bounded away from zero. This correlation
inequality follows by conditioning on one coordinate at a time,
since two increasing functions on a Bernoulli coordinate have
nonnegative covariance. This proves the required positive
fraction after restoring the $o(1)$ error.

Take the union of these isolated classes over $(d,n)$.
They are disjoint since another target would either contradict
(3) at the same address or lack the required prime at a
different one. Thus the union has density $\gg\eta$ as required
in (2).

## 5. A nonzero difference on these classes

Condition on one isolated pair $(d,n)$ and fix both step
primes. The class is specified modulo $H$. Each individual
residue in it gives independent uniform extra digits at primes
dividing $d$, up to $o(1)$ total variation over the chosen
interval. Indeed the enlarged period is $Hd=X^{.1/\ln 2+o(1)}$
and endpoint rounding is negligible. For $x+jH$ the exact
exponent-one conditions at $\ell\mid d$ are
$$
                 x/\ell + j(H/\ell)\not\equiv0\bmod\ell .
$$
The indices $j$ come from the sixteen terms of the step
differences in (2), including repetitions. Use $E_j$ for unit
translation of the index.

If $d=3u$, $u>1$ from the growing family, all tests at primes
of $u$ pass at every one of these indices except with probability
$O(k/\sqrt m)+o(1)$. The test at three is a periodic sequence
$A(j)$ with two ones and a zero, with uniformly random translate.
Each pair of differences, for instance
$(E_j^p-1)(E_j^{2p}-1)$, acts on this sequence by
$A\mapsto 3A-2$ since $p$ is prime to three. The two pairs
together give $9A-6$. The chosen gap corner contributes
a sign, as does membership in $S$ or $T$. When $A(0)=1$,
an event of probability $2/3+o(1)$, the term in (2) from the target
has distance
$$
                        \|3\varphi(d)2^{-n}\|\ge1/4 .
$$

For each fixed $d$ including $3$, the eligibility sequence
is a uniformly translated indicator of the units modulo $d$
by the extra-digit description and the Chinese remainder
theorem. Its weight $\varphi(d)$ is even, so as a vector over
$\mathbb F_2$ it is nonzero with zero coordinate sum.
Each difference $E_j^v-1$, $v=p,2p,q,2q$, is invertible
on this subspace since $(v,d)=1$ and the only vectors in
its kernel are constant, with $d$ odd. The product therefore
gives odd output at index zero on probability at least
$1/d-o(1)$. At the chosen $n$ this is a half turn.

Other addresses through $R$ have no effect by isolation.
The remaining total cost in (2) is $O_k(m^k2^{-R})=o(1)$.
This contradicts (2), since each isolated class gives a
positive uniform lower bound on the expected distance.

## 6. The common choice and the size of the weights

For fixed $a,K$ define the score of $S$ to be the minimum
over controlled gaps of the following two quantities.

* Take the minimum count of starts gaining more than $.62$,
  over primes and single references.
* Take the $(K+1)$st smallest count over primes of starts
  with both gains greater than $a$.

In each count one can require the inequalities for both
versions of the omission. For some $a,K$, for every distinct
pair $S,T$, the larger score is at least $aX d(S,T)$.
Otherwise choose $a=1/j,K=j$ at arbitrarily large scales
for $j\to\infty$. Each smaller score gives one case of §2
with $\eta=d(S,T)$ along a subsequence, since the omission
means converge uniformly to $\rho$. We just proved this
impossible. Now take $S_*$ minimizing the score. This proves
the stated simultaneous bounds with one common choice.

Already among $d=3\ell$, $\sqrt m<\ell\le P$ prime, the
total weight $\sum w_d/(B\varphi(d))$ is bounded below by
a positive constant. Indeed $3\varphi(d)=6(\ell-1)$ and
each change of consecutive bits at places $n-1,n-2$ in this
integer gives $n\in\mathcal N_d$, since the fractional part
then starts with $01$ or $10$ in binary. Among integers
with at most $\lceil\log_2 m\rceil+4$ binary places, at most
$m^{1/4}$ have fewer than $.01\log_2 m$ changes for large
$m$, by summing twice the binomial coefficients up to that
index. Their reciprocal prime mass here is $o(1)$. The
full prime range has reciprocal mass $\ln 2+o(1)$, proving
the assertion.
