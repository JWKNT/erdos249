# A limitation of small-conductor tests for pairs in different classes

The [one-bin criterion](prime-bin.md) asks whether two
different prime residues occur at almost the same real tail.
Here a local Chinese remainder model can pass **all** tests on
small conductors and leave the two classes separated. This works
even after fixing the actual Euler products on a long block of
preceding indices. It also works at several separated blocks
sharing one common CRT parameter.

The [earlier transfer obstruction](transfer-limit.md) avoided
a small union of rare hits. Here the new law is supported on
an event of very small probability. We use a positive periodic
weight and invert the weighted conditional expectation on a
subspace. This is a result about replacing primes by residue
laws. It gives neither a comparison totient function nor a
counterexample on the actual integers.

## 1. The local model and the result

Fix $0<\epsilon<1$, $A\ge1$ and a positive integer $d$.
Let $X$ be a large integer and $L=\ln X$. There are constants
$$
                 0<\kappa<\alpha<\beta=\epsilon/8,\qquad c>0
$$
depending only on these parameters. Take $1\le r\le d$ endpoints
$v_i\in[2X,3X]$ and let
$$
    J=\lceil(A+6)\log_2 X\rceil,\qquad
    \lceil 2\log_2 X\rceil\le H\le X^\kappa.
$$
Require $|v_i-v_j|>H+J$ for $i\ne j$. Freeze
$\mathcal I=\bigcup_i [v_i-H,v_i]\cap\mathbb Z$.

At each prime $p\le4X$ use a translation residue $U_p\bmod p$.
Set $U_p=0$ outside $X^\alpha<p\le X^\beta$. Also set $U_p=0$
if $p$ divides any member of $\mathcal I$. At all remaining primes
choose $U_p$ independently and uniformly subject to
$$
                    p\nmid n+U_p\quad(n\in\mathcal I).
$$
Write $\mu$ for this probability law. It is the independent uniform
law at the band primes conditioned on precisely the actual records
of their hits on the frozen arguments. In particular all zero
residues are allowed. Put
$$
  a_n(U)=\frac n2\prod_{p\le4X:\ p\mid n+U_p}(1-1/p),
  \qquad Z_i(U)=\sum_{j=1}^J2^{-j}a_{v_i+j}(U).
$$
The products are over primes. At $U=0$ these are the actual
half-totients and the tails stopped at $J$. On $\mathcal I$
we have $a_n(U)=a_n=\varphi(n)/2$ for **every** allowed $U$.
Notice that the scale factor $n/2$ is frozen throughout. We
are testing the independent-residue replacement for the
Euler products.

**Theorem.** Given arbitrary $1\le M_i\le X^{1-\epsilon}$ and
real targets $b_i$, there is a probability law $\sigma$ on the
same allowed assignments for which
$$
        \operatorname{dist}(Z_i-b_i,M_i\mathbb Z)\le X^{-A}
                         \qquad (1\le i\le r)                    \tag{1}
$$
everywhere on its support. Yet the joint distribution of all
the $U_p$ in **any** set of primes of product at most $\exp(cL^2)$
is identical under $\sigma$ and $\mu$. This includes every
function of the translated residues with that squarefree
modulus. For instance if a frozen argument is prime, the
translated residue of that argument is a unit throughout the
band. All Dirichlet characters on these units of conductor
at most $\exp(cL^2)$ therefore have exactly the same means.
The theorem holds uniformly in the true frozen data and targets.

## 2. Application to the hidden prime residues

Write $P_i=\sum_{n=3}^i2^{i-n}a_n$. Take
$m=\lfloor(1-\epsilon)\log_2 X\rfloor$, $M_i=2^m$,
$b_i=-P_{v_i}$. For $0\le j\le m$ define
$$
  Z_{i,j}=2^{-j}\left(Z_i+\sum_{h=0}^{j-1} 2^h a_{v_i-h}\right).
$$
These are the earlier tails in the model, stopped at $v_i+J$.
The true recurrence across the entire block gives
$$
    \operatorname{dist}(Z_{i,j}+P_{v_i-j},2^{m-j}\mathbb Z)
                            \le 2^{-j} X^{-A}.                 \tag{2}
$$
Rounding $Z_i$ to the prescribed grid and propagating backward
gives exact integer values on all $m+1$ slots. At the true input,
the error from stopping the tail is $O(X2^{-J})=o(X^{-A})$.

In particular use a retained prime $p$ of
[the one-bin test](prime-bin.md#1-the-test-with-no-correction-terms),
with its $k,b,d_0=b-k,E$ and $v=p+k$. Then
$$
        Z\equiv -2^{k-1}(p-1)\pmod {2^b}
                 \quad\text{to within }X^{-A},
$$
since $b<m$. Any two modeled values at primes in different odd
classes modulo $2^{d_0+1}$ are separated by at least
$2^k-2X^{-A}>E$. This holds for independent draws of the
single-site laws at arbitrary primes, as well as for any fixed
number of separated sites under one common translation as above.
The smaller claim with just $M=2^b$ uses only the screened
prime residue as target data. No digits of a global sum are needed.

Thus even exact independent-reference averages up to **every
fixed polynomial cutoff** do not force the two classes to meet
in this model. The reference averages here are conditional on
the frozen records. We do not claim that actual integer
translations in a short interval realize these laws, that the affected Euler
products away from $\mathcal I$ are integral after multiplication
by their arguments, or that the laws glue across overlapping
windows. Those would be additional constraints. In particular,
an argument using the true integer factorizations after the
endpoints might escape the obstruction.

## 3. Conditional characteristic functions

We give the proof, using the reciprocal prime sum from
[the density calculation, Lemma 1](carry-density.md#2-an-exponential-sum-over-primes).
Cut the band into dyadic blocks, trimming the two endpoint
blocks. There are at most $2L$ blocks for large $X$. Put
$k_* =\lfloor\delta L\rfloor$ with $\delta>0$ sufficiently
small. We claim that, conditional on **any** allowed assignments
in at most $2k_*$ blocks,
$$
 \left|\mathbb E_\mu e\left(\sum_i h_i Z_i/M_i\right)\right|
       \ll X^{-C},\qquad C=(A+6)d+50,                         \tag{3}
$$
uniformly for integer vectors with
$0<\max_i |h_i|\le X^{A+5}$, where $e(u)=\exp(2\pi\mathrm i u)$.
The expectation in (3) denotes the specified conditional law.

Discard the conditioned blocks and all primes that are fixed
in the band or divide the difference between two distinct arguments
from the forward lists, or between a forward argument and a frozen
argument. Condition on every discarded prime. Other than the
conditioned blocks this removes
$O_d((H+1)J L+J^2 L)$ primes by size. Choose $\kappa=\alpha/3$.
The reciprocal cost of these primes is then $o(1)$. Each
conditioned block costs $O(1/(\alpha L))$ by the prime counting
upper bound. Given any required constant $C_1$, we may therefore
choose first $\alpha$ and then $\delta$ sufficiently small that
the remaining band has reciprocal sum exceeding $C_1$, by
$\sum_{X^\alpha<p\le X^\beta}1/p=\ln(\beta/\alpha)+O(1)$.
The reciprocal sum is also bounded above by a fixed constant.

At each remaining prime all $N=rJ$ forward shifts have distinct
available residues. If $s_p$ residues are forbidden by frozen
arguments, a given shift has probability $1/(p-s_p)$,
and its weight relative to a blank is
$$
                   w_p=1/(p-s_p-N),\qquad s_p\le d(H+1).
$$
Choose $i$ with $h_i\ne0$, and use the early positions
$1\le j\le J_1=\lfloor(\epsilon/4)\log_2 X\rfloor$ on this list.
For any fixed integer $l$ the probability fewer than $l$ of these
positions are hit is at most
$$
        O_l(J_1^l)\exp(-C_1(J_1-l))\ll X^{-C-1},
$$
upon choosing $C_1$ large in terms of $C,\epsilon$. Indeed,
apart from a set of at most $l$ positions every prime would
have to avoid all the others. With the same exceptional
probability the total hits at remaining primes are at most
$C_2 L$, by the exponential moment at one for a sum of
independent indicators of mean $O_{\alpha,A,d}(L)$ and
$C_2$ sufficiently large.

At a remaining prime record only the forward position hit, or
a blank. In particular the blank is a single outcome with all
its allowed residues summed together. On the good records mark
a uniformly random hitting prime
at each of the first $l$ hit early positions, independently,
then erase these $l$ marks to blanks. Fix the list of positions
and the residual assignments. Reinserting a prime at $j$
multiplies the probability and phase by
$$
       w_p e(-u_j/p),\qquad
       u_j=h_i 2^{-j}a_{v_i+j}^{\rm rest}/M_i ,
$$
where the superscript denotes the product before reinsertion.
All distinct choices among the remaining blanks work together
or none do, since the hit counts at each position after
restoration are fixed. The marking probabilities are fixed too.
No restored prime can alter any other forward term. Uniformly,
$$
        X^{3\epsilon/4}/(C_3 L)\le |u_j|\ll X^{A+6},
$$
using the prime product lower bound through $4X$.

On each dyadic block at scale $P$, $|u_j|/P$ lies between
$P$ and $P^{O_{\alpha,A}(1)}$. Thus the cited reciprocal
prime sum and partial summation give some $\xi>0$ such that
$$
            \sum_{p\text{ available}}w_p e(-u_j/p)
                             \ll X^{-\xi}.
$$
Indeed summing the complete block bounds costs $O(L)$ factors.
The omitted individual primes and the occupied primes cost
$O((H+J+1)L^2 X^{-\alpha})$, and replacing $w_p$ by $1/p$
costs $O((H+J+1) X^{-\alpha})$. Decrease $\xi$ so that
$\xi<\alpha/2$. The sum over **distinct** choices of primes
for the $l$ marks is $O_l(X^{-l\xi})$, by inclusion-exclusion
on coincidences. A coincident block of size $b\ge2$ costs at
most $\sum_p w_p^b\ll_b X^{-\alpha(b-1)}\le X^{-b\xi}$ up to
a constant. For each list the residual assignment probabilities
sum to at most one. Hence the total bound for (3) is
$O_l(X^{-C-1}+J_1^l X^{-l\xi})$, sufficient with $l\xi>C+1$.

## 4. Positivity with a prescribed small support

Fix a nonnegative smooth function $\psi$ supported in $(-1,1)$
of integral one. Put
$$
  \rho_i=X^{-A}/M_i,\qquad
  W=\prod_{i=1}^r\sum_{m\in\mathbb Z}
       \rho_i^{-1}\psi\left(\frac{(Z_i-b_i)/M_i-m}{\rho_i}\right).
$$
This is nonnegative and vanishes outside (1). Its conditional
mean after revealing any $2k_*$ or fewer blocks is
$$
                             1+O(X^{-30}).                     \tag{4}
$$
Indeed the Fourier series in the $r$ phase variables has constant
term one and coefficients bounded by
$O_{l,d}(\prod_i(1+\rho_i|h_i|)^{-l})$ for every fixed $l$,
by smoothness. They are also bounded by one. Since
$\rho_i\ge X^{-A-1}$, the sum of absolute coefficients outside
$\max|h_i|\le X^{A+5}$ is
$O_{l,d}(X^{(A+1)d} X^{-4(l-1)})$, negligible with sufficiently
large $l$. The remaining nonzero frequencies are covered by
(3), giving (4).

For a subset $S$ of the blocks let $P_S$ denote conditional
expectation keeping just those blocks. As in the
[projection argument](transfer-limit.md#3-exact-preservation-of-small-conductors)
put
$$
        \Pi=\sum_{|S|\le k_*}\sum_{U\subseteq S}
                       (-1)^{|S|-|U|}P_U .
$$
This is the orthogonal projection in $L^2(\mu)$ onto the span
$\mathcal V$ of functions depending on at most $k_*$ blocks.
Indeed in each block take an orthogonal basis consisting of the
constant function one and functions of mean zero. Each product
basis element survives precisely if it uses at most $k_*$
nonconstant factors, by independence and inclusion-exclusion.
No group structure of the allowed residue sets is needed.

For $g\in\mathcal V$ insert $g=\Pi g$ as a second expansion.
For $|U|,|V|\le k_*$ the tower property gives
$$
    P_U((W-1)P_V g)=
           P_U((P_{U\cup V}W-1)P_Vg).
$$
By (4) this has sup norm at most $O(X^{-30})\|g\|_\infty$.
There are at most $3^{2L}<X^3$ summands in each expansion.
Hence on $\mathcal V$ with the sup norm the operator
$\mathcal A g=\Pi(Wg)$ satisfies
$$
                     \|\mathcal A-I\|\ll X^{-24}.
$$
Consequently $u=\mathcal A^{-1}1$ exists by a geometric series
and is real with $u=1+O(X^{-24})$ uniformly. Define
$d\sigma/d\mu=Wu$. It is nonnegative, supported on (1), and
$\Pi(Wu)=1$. This gives total mass one and all the asserted
marginals since every set of primes in the band of product
$\le\exp(cL^2)$ uses at most $k_*$ blocks if $c<\alpha\delta/2$.
The outside residues are fixed, so adjoining any of them changes
nothing.

## 5. Conditioning and a separation of linear tests

The same proof works after prescribing *any* record of the frozen
hits that fixes at most $X^{\alpha/2}$ band primes to particular
residues. At each remaining prime prescribe absence of a hit on
the frozen block. In Section 3 the additional reciprocal loss
is $O(X^{-\alpha/2})$. The outside residues may also be prescribed
arbitrarily. Thus a conditional result can be mixed over such
records, choosing the targets separately for each record. The
application to exact local coefficients in Section 2 uses the
actual record and the actual outside residues.

One can also start with a uniform independent law on the band,
without prescribing the frozen records in advance. One may require
the translates of a fixed list of at most $d$ prime arguments
in $\mathcal I$ to be units at every band prime, by sampling uniformly
among the allowed residues at that prime. Reveal the hits on
$\mathcal I$. The number of band primes with a hit is a sum of
independent indicators of mean in total $O_d((H+1)\sum 1/p)
=O_{d,\alpha}(X^\kappa)$. The exponential moment at one shows
that the probability of more than $X^{\alpha/2}$ hits is at most
$\exp(-X^{\alpha/2}/2)$ for large $X$. On the exceptional records
leave the law unchanged. On each other record apply the theorem
as just extended. The resulting law has all the original
small-modulus marginals exactly, even conditional on the records,
and imposes (1) except with probability at most
$\exp(-X^{\alpha/2}/2)$. In the case of one prime argument $p_0$,
the original law on $p_0+U_p$ over the band is the product of
the uniform laws on units. In this case the new law still
annihilates every nonprincipal character on the band units with
conductor at most $\exp(cL^2)$.

For example if $F$ is any real linear combination of functions
of the allowed small moduli with pointwise
$F\le 1_{\text{failure of (1)}}$, then
$\mathbb E_\mu F=\mathbb E_\sigma F\le0$. This applies even
when the coefficients of the combination depend on all the
frozen data. At two different screened prime classes above it
also applies to a minorant of a close cross-class match. In
particular a transfer proof by such a positive-mean minorant
would require some additional restriction on the assignment
space or additional tests. At a forward argument even the
product of its recorded prime divisors can exceed the argument
in this model. The true divisibility and size restrictions there
are not included.
