# Small proper-divisor masks and their reciprocal cost

Use [Small Divisor Law](paired-intact-small-divisor-law.md)
at the original odd pairing. The clock for **any fixed subset**
of its critical range is $4e^{-\gamma_E}/\ln2$ times the sum
of reciprocals of the deleted indices. This also gives a joint
law for overlapping subsets, conditional on the same record.
Above the critical range, divergence of this reciprocal budget
at any rate is necessary and sufficient for the cancellation
of the deleted phase proved below.

Here a whole divisor $d$ is deleted, meaning the contribution
$\varphi(d)$ at **every occurrence** in the original lists.
We keep every $P$-smooth divisor and every prime power.
The transition is at
$$
                 d=m\exp(\Theta(\sqrt{\ln m})).
$$
Below this range even arbitrary choices of the deletions at
individual inputs have a vanishing effect on the ordinary
scan means. Above it **one fixed set of divisors** makes
both changed gains $\rho+o(1)$ at almost all starts,
simultaneously for every legal gap and step. The effect on
the true omitted angles is $X^{-1+o(1)}$ or smaller at
every individual comparison.

## 1. Statements

Use the original odd pairing and [Weighted §1](paired-intact-weighted.md).
Throughout the cell $X_0=2^{m-1}\le X<2X_0$ use
$B=\ln m$, $P=m/10$, $\Pi=\prod_{p\le P}p$,
$h=2p_*\Pi$, $H=2h$, $N=\lfloor X^{.8}\rfloor$.
Write $A_i$ for the intact phases and $U_i=A_i-Y_i$ for
the true omissions with $i=0,1$. To recall the notation,
at every site use
$$
   \begin{aligned}
   V(n)&=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
  &D_j(x)&=\Delta_h\Delta_G\sum_{a=1}^j2^{-a}V(x+a),\\
   A_i&=D_L(t+Hr)-D_m(t+ih),
  &Y_i&=D_\infty(t+Hr)-D_\infty(t+ih).
 \end{aligned}
$$
Here $\Delta_a$ is forward difference with displacement $a$,
$L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor$,
$G$ is a legal strict gap and $p_*$ a legal step prime.
Use every row $N\le r<2N$ and physical starts $t$ in the
consecutive scan $I$.

Write $V^-$ for the site sum after deletions at $d\le m e^f$,
keeping every $P$-smooth divisor, and $A_i^-,U_i^-$ for
the new angles. Let $M_i=A_i-A_i^-$, let
$M^{\rm mov}=(D_L-D_L^-)(t+Hr)$ denote its remote part and put
$e(x)=\exp(2\pi\mathrm i x)$.

For $0\le f=o(B)$ and every choice of deletions,
even separately at each input and each occurrence,
$$
   \mathbb E_t |e(A_i^-)-e(A_i)|
              \ll (1+f)^2/B                                  \tag{1}
$$
at each fixed row and trial. The average is over the
unweighted scan.

Conversely suppose $\sqrt B=o(f)$ and $f=o(B)$.
There exists a single set $\mathcal D$ of integers below
$m e^f$, containing neither prime powers nor $P$-smooth
numbers, such that deleting all $d\in\mathcal D$ everywhere
gives
$$
   \max_{F\in\{0,A_i,U_i,A_i-U_i\}}\
       \sup_{\alpha\in\mathbb R}
       \left|\mathbb E_r e(F-M_i+\alpha r)\right|=o(1).         \tag{2}
$$
This holds at all but $o(X_0)$ physical starts in the cell,
**simultaneously for every scale, legal gap and step with
that start** and both references. In fact both (1) and (2)
apply also with any fixed nonzero harmonic on the deletion
in place of one, using the same set.

Sections 6–7 prove the reciprocal budget threshold and the
joint law at the critical scale. Sections 8–10 extend to
**every fixed mask** throughout $f=o(B)$. In particular
the remote deletion has conditional first harmonic tending
to zero in mean absolute value exactly when its reciprocal
sum diverges, even given the full late divisibility report.
This conclusion for arbitrary masks concerns their own
harmonics. The existence result (2) also controls the
correlation with the intact arithmetic.

For the set in (2) both ordinary signed gains after
deletion with the true omitted angles satisfy
$$
 \mathbb E_r\Re(e(U_i)-e(A_i^-))=\rho+o(1),
 \qquad \rho=\exp(-1/(8\ln 2)),
$$
at the same good starts by [Poisson (1)](paired-poisson.md).
The mean square change of the actual units there is $2+o(1)$.
All these statements use the entire original row interval.
Also universally $|U_i-U_i^-|\ll X^{-1+o(1)}$ since
$0\le V(n)-V^-(n)\le m^{2+o(1)}$ and $2^{-L}=X^{-1+o(1)}$.
Thus using the same deletions in the omissions has a
negligible effect as well.

## 2. The lower threshold

Through $J=\lceil 6B\rceil$ slots we bound the probability
of any affected input. A deleted $d$ must be $s p$, with
$P<p\le m e^f$ prime and $s\le10e^f$, since $P^2>me^f$.
At a fixed input varying over a scan interval the event
$d\mid n$, $(n/d,\Pi)=1$ has probability
$$
           \ll\frac{1}{d B}.
$$
Indeed count multiples of $d$ with a reduced cofactor by
complete periods modulo $\Pi=X^{.1/\ln2+o(1)}$, using
Mertens. The sum of these probabilities per input is
$\ll (1+f)^2/B^2$ by harmonic summation in $s$ and
$\sum_{P<p\le m e^f}1/p\ll(1+f)/B$.
There are $O(B)$ slots in this test with a bounded number
of inputs per slot. All later slots together have effect
$O(m^{2+o(1)}2^{-J})=o(1/B)$ even without averaging.
This proves (1).

## 3. Many usable slots at the same physical starts

Set $w=f/4$, $\lambda=w/100$ and
$$
   \mathcal J=\{j\in\mathbb Z:.2B\le j\le .4B\}.
$$
At every start outside $o(X_0)$ exceptions in $[2X_0,6X_0]$
the following holds. For any legal step and all but $o(N)$
rows, at least $c w$ of the numbers
$$
          n_j=t+Hr+j,\qquad j\in\mathcal J,
$$
have even $P$-smooth part $s_j$ with $s_j\le e^w$,
for an absolute $c>0$. Here the smooth part includes all
prime powers. Moreover the information whether a given
slot qualifies, and the values $s_j$ of those qualifying,
are fixed on each row residue class modulo an integer
$D=X^{o(1)}$ independent of the start and step.

To prove it, first consider the hits modulo primes through
$P$, at which $n_j\equiv t+j$. For uniform $t$ in the interval
these can be replaced by independent prime residues, up to
$o(1)$ in total variation by the size of $\Pi$.
Condition on parity and consider only $t+j$ even. Retain
those slots not hit by any prime in $(e^\lambda,P]$.
Each has survival probability
$(1+o(1))\lambda/\ln P$ by Mertens. The survival indicators
for distinct slots have nonpositive covariance, since at
each of these primes the two hit classes are disjoint.
Thus the number $h_0$ retained is at least $.05\lambda$
with probability $1-o(1)$.

Conditional on this selection let
$$
      L_j=\sum_{p\le e^\lambda,\ p\mid t+j}\ln p .
$$
Each has mean $\lambda+O(1)$ and variance $O(\lambda^2)$ by
Mertens, using the independent smaller primes and the fixed
parity. For distinct slots the covariance is at most
$O((\ln B)^2)$, since only primes through $B$ can give
positive contributions, bounded by $(\ln p)^2/p$ apiece.
Consequently $\sum L_j$ on the retained slots is at most
$2\lambda h_0$ outside probability $o(1)$, by Chebyshev.
At least half have $L_j\le4\lambda$.

It remains to account for the prime powers above the first.
Uniformly in the step, the expected total of their extra
logarithms over the rows and the slots, summed in $j$, is
at most
$$
  C\sum_{j\in\mathcal J}\sum_{\substack{p\le P\\p\mid t+j}}
                \frac{\ln p}{p-1}+o(1).
$$
Indeed at odd $p\le P$ the frequency of $p^a\mid n_j$
for $a\ge2$ is at most $p^{1-a}+1/N$ when $p\mid t+j$.
At two use $v_2(H)=3$, costing a bounded multiple of the
stated term. Only $O(m)$ powers per prime are relevant.
The display is $O(B)$ uniformly in $t$, by counting at most
$O(B/p+1)$ slots at each prime and using Mertens.
Thus the expected number losing more than $w/2$ in extra
logarithms is $O(B/w)=o(w)$. Markov proves the assertion.
Finally take
$$
       D=\prod_{p\le e^w}p^{1+\lfloor w/\ln p\rfloor}.
$$
Its logarithm is $O(w e^w)=o(m)$, and primes above $e^w$
through $P$ have hits independent of the row. This proves
the claim about residue classes.

## 4. A large supply of independent deletion choices

Take primes in
$$
                     m e^w<p\le m e^{2w}.
$$
Select each such prime independently with probability $\theta=\sqrt B/w$.
For a selected $p$, delete **every** $d=sp$ with
$2\le s\le e^w$, $s$ even. These are legitimate composite
divisors containing at least two different primes,
$s$ is automatically $P$-smooth and $d\le m e^{3w}$.
For the input $n_j$ in §3, a selected prime contributes
if $p\mid n_j$ and $s_j$ qualifies. In that case $s_j$
is the unique possible $s$ and the deleted term is exactly
$\varphi(s_j)(p-1)$. Indeed the complementary divisor must
be coprime to $\Pi$, and $n_j>d$.

Fix a good start from §3 and a row class there with
$\ge c w$ qualifying slots. For any $1\le |k|\le m^{.01}$
and each such slot use only primes satisfying
$$
       \left\|k\varphi(s_j)(p-1)2^{-j}\right\|\ge .001 .
                                                               \tag{3}
$$
Their reciprocal sum is $\gg w/B$ uniformly. In fact after
cancelling the common power of two the remaining denominator
$Q$ lies in $[m^{.1},m^{.28}]$ since $\varphi(s_j)\le e^w$
and $.2B\le j\le .4B$. Multiplication by the remaining odd
factor sends the $Q/2$ even residues $p-1$ bijectively to
the even residues. At most a fraction $.003$ of the odd
classes $p\bmod Q$ fail (3). In each full dyad
$(Y,2Y]$ within the prime range, Brun–Titchmarsh bounds
the number per reduced class by
$2Y/(\varphi(Q)\ln(Y/Q))\le 3Y/(\varphi(Q)\ln Y)$.
Use the prime number theorem and sum over $\gg w$ dyads.

Remove also primes dividing any difference of two distinct
remote inputs through slot $J$ of §2 at the same row. There
are $O(B)$ different nonzero differences each $O(X)$ by
the shift structure and legality. Each has $O(m/B)$ prime
factors in the range. Thus the reciprocal cost is
$O(e^{-w})=o(w/B)$, and every surviving prime hit at $n_j$
affects no other remote input through $J$ at that row.

Count the remaining hits over qualifying slots on the given
row class. Every tested $p$ is coprime to $HD$, and each hit
has probability $1/p+O(D/N)$. At different slots a common
prime has disjoint hit classes since $J<p$. At distinct primes
the joint probability is $1/(p p')+O(D/N)$. There are
$m^{O(1)}$ tests and $D/N=X^{-.8+o(1)}$. The mean count
$\mu$ is $\gg w^2/B$ and the variance is at most $\mu+o(1)$.
Therefore at least $c' w^2/B$ distinct such primes occur
at all but $o(1)$ of the rows, uniformly in the qualifying
class. By §3 this also holds on the original rows.

## 5. Uniform concentration over the full cell

It suffices in (2) to use just the deleted terms in the remote
comparison through slot $J$. The reference change is a
constant rotation over rows, and the later terms cost
$O(m^{2+o(1)}2^{-J})=o(1)$ even times $m^{.01}$.
Call the resulting remote turn $M'$. For each fixed row
passing §4 the absolute expectation over the random
selection satisfies
$$
      |\mathbb E_{\mathcal D} e(-k M')|
                    \le\exp(-c''\theta w^2/B)=o(1)
$$
for an absolute $c''>0$. Indeed each of the distinct
primes counted contributes an independent factor
$1-\theta+\theta e(x)$ with $\|x\|\ge .001$ by (3),
whose squared modulus is
$1-4\theta(1-\theta)\sin^2(\pi x)$. All other factors
have modulus at most one.

For any of the fixed phases $F$ of (2), the random row mean
$\mathbb E_r e(F-k M'+\alpha r)$ therefore has expectation
$o(1)$, uniformly in all prescribed choices. Changing the
selection at one prime changes this complex mean by at
most $O(B/p)$, since only $O(B)$ slots matter and each
has a fraction at most $1/p+1/N$ of the rows hit. The sum
of squares of these bounds over all the primes is
$O(B^2/(m e^w))$. Apply the bounded differences inequality
to real and imaginary parts. The probability of deviation
exceeding $1/B$ is at most
$$
           4\exp(-\Omega(m e^w/B^4)).
$$
This beats the $X_0^{O(1)}$ choices of scale, gap, step,
start, reference, frequency $k$, fixed phase and mesh
point for $\alpha$ at spacing $N^{-2}$ modulo one.
The mesh costs $O(1/N)$ by the Lipschitz bound.
This proves simultaneous existence with probability
$1-o(1)$. In particular the selected set of primes can
be taken to have relative density $o(1)$ in the indicated
range, since $\theta=o(1)$.

The calculation works just as well against any fixed family
of $X_0^{O(1)}$ arrays of predetermined unit weights on the
trial, with the family specified before the choice of primes.
In particular this allows fixed harmonics of $F$ in addition
to the multiplier $k$ of $M_i$. None of the statements
include $k=0$ in the cancellation, and they do not show
separation at the empty deletion.

## 6. Arbitrary submasks and a sharp reciprocal cost

In this section allow **any fixed global subset**
$\mathcal D\subset[1,me^f]$ avoiding the $P$-smooth numbers,
where $0\le f=o(B)$. This includes a subset selected after
the scale, gap and step have been fixed. Define
$$
 R_s=\sum_{p>P:\,sp\in\mathcal D}1/p,\qquad
 R=\sum_{d\in\mathcal D}1/d=\sum_{s\le y} R_s/s,\quad y=10e^f,
 \qquad a=4e^{-\gamma_E}/\ln2 .
$$
Here and below $p$ denotes a prime. Uniformly when $R=O(1)$,
at every fixed nonzero integer $k$,
$$
    \mathbb E_t\left|\mathbb E_r e(kM_i)\right|
                       \ge \exp(-aR)-o(1).                       \tag{4}
$$
At the full critical scale $f=O(\sqrt B)$ the same formula
holds as an equality up to $o(1)$, even in $L^1_t$ inside
the outer mean. More precisely the *remote* deletion phase
$M^{\rm mov}$ alone satisfies
$$
    \mathbb E_t\left|\mathbb E_r e(kM^{\rm mov})
                           -\exp(-aR)\right|=o(1).               \tag{5}
$$
Thus the modulus comparison in (4) loses nothing from
the reference rotation. The statement is uniform in the
sense of bounds valid for any one such mask, with no mask
allowed to vary with $t$.

Conversely, given $f/\sqrt B\to\infty$ and *any*
$R_{\max}\to\infty$, one can impose $R\le R_{\max}$ in (2).
Indeed in §4 replace $\theta$ by
$$
      \theta=\min\{\sqrt B/w,\ \sqrt{R_{\max}}\, B/w^2\}.
$$
Then $\theta w^2/B\to\infty$ and $\mathbb E R\ll
\theta w^2/B=o(R_{\max})$. This and (4) give a necessary
and sufficient divergence threshold on a reciprocal
budget for cancellation of the deleted units.

### 6.1. Conditional row calculation

Write $n_{u,v,j}=t+Hr+uh+vG+j$, $u,v\in\{0,1\}$,
$\epsilon_{uv}=(-1)^{u+v}$, and use the full smooth part
$s(n)=\prod_{q\le P}q^{v_q(n)}$.
Use $R_s=0$ for $s>y$. Let
$$
 J_0=\lfloor\log_2 P\rfloor,\qquad
 W=\sum_{u,v}\sum_{1\le j\le J_0}R_{s(n_{u,v,j})}.
$$
We show that on disclosing the smooth valuations,
$$
   \mathbb E_{t,r}
    \left|\mathbb E_{r'\equiv r\bmod D_y}
                       e(kM^{\rm mov}(t,r'))-e^{-W(t,r)}\right|
                         =o(1),                                 \tag{6}
$$
where $D_y=\prod_{q\le y}q^{1+\lfloor\ln y/\ln q\rfloor}$
and $r'$ is uniform on the original row interval subject to
this congruence. As in §3 this disclosure fixes all needed
smooth parts, and $D_y=X^{o(1)}$.

Discard slots after $J=\lceil 6B\rceil$ as before. For each
$p$ that occurs in the mask, the residue of $r'\bmod p$
is now the only further information needed for **all**
deletions involving $p$. It selects at most $4J$ possible
hit classes, some perhaps coincident. Each individual
input with $s=s(n)\le y$ and $sp\in\mathcal D$ contributes
a pulse $k\epsilon_{uv}\varphi(s)(p-1)2^{-j}$ on its
class. The modulus $p$ is coprime to $HD_y$.

Replace all these residues by independent uniforms with
uniform error $o(1)$ in the conditional mean. To see this
directly, write the unit as a product of one factor per
prime and expand in differences from 1 up to degree
$K=\lceil B^2\rceil$. If $Z$ primes hit, the error is
at most $2\cdot 3^K\binom ZK$, since for $Z>K$ each
retained term is contained in a support of size $K$.
In the independent model the expected majorant is
$\le 2(3\sum_{P<p\le me^f}4J/p)^K/K!=o(1)$.
In the progression both the retained sum and the
majorant have total rounding error bounded by
$(K+1)(100Jme^f)^K O(D_y/N)=o(1)$ by CRT.

### 6.2. Shared hits cost little on average

A given $p$ has at most one coincident slot in each
other column for any one slot, since $J<p$.
For any pair of columns a collision requires
$p\mid \Delta+b$, with $\Delta$ a column difference and
$|b|<J$. The differences $\Delta+b$ are nonzero by legality.
For every $b$ put
$$
 Y_*=\max(y,2J),\qquad
 S_b=\sum_{\substack{Y_*<q\le P\\q\mid\Delta+b}}1/q,
 \qquad T_1=\ln\big(B/\ln Y_*\big).
$$
The total of the $S_b$ is at most $T_1+O(1)$ by
disjointness and Mertens' theorem. Since $T_1\to\infty$,
at most one offset per column pair has $S_b>.6T_1$.
For this exceptional offset all primes dividing
$\Delta+b$ have reciprocal sum $O(1/B)$ when restricted
to $p>P$, by counting prime factors. For a given slot
the probability that $s(n)\le y$ is $O((1+f)/B)$ by
complete $\Pi$-periods. Summing over $O(B)$ slots, the
expected cost of these primes, counted with $1/p$ per
eligible coincident input, is $O((1+f)/B)=o(1)$.

For the other offsets fix any first smooth part $s\le y$.
A second eligible input requires no hit at
$q\in(\max(y,2J),P]$. At each such prime the first
smooth condition already excludes one residue. Except
when $q\mid\Delta+b$, the second requires avoiding a
different residue, at conditional cost factor
$1-1/(q-1)$. Thus for each fixed $r$ under the $t$ mean
the probability that the first has smooth part $s$ and
the second qualifies is
$$
   \ll \frac1{s B}\exp(-T_1+S_b)
   \ll \frac1{s B}\exp(-.4T_1).
$$
Indeed the first condition is divisibility by $s$
and a reduced quotient modulo $\Pi$, with all counts
on periods $s\Pi=X^{.1/\ln2+o(1)}$.
For each $p$ and fixed slot there is at most one such
$b$ per other column. Weight by $1/p$ for each
$sp\in\mathcal D$ and sum over slots. The resulting
cost is $O(R e^{-.4T_1})=o(1)$.

It follows that the conditional mean in the independent
model may be evaluated by adding the single pulses
separately within each prime's expectation, with $o(1)$
error in $L^1_{t,r}$. More explicitly, for each prime
write its exact expected factor as $1+z_p$. Then
$\Re z_p\le0$, $|z_p|\le 8J/p$, and
$\sum_p |z_p|^2\ll J^2/P=o(1)$. The product differs
from $\exp(\sum_p z_p)$ by $o(1)$. Replacing $\sum z_p$
by
$$
   \sum_{u,v,j}\sum_{p:\,s(n)p\in\mathcal D,\ p>P}
       \frac{e(k\epsilon_{uv}\varphi(s(n))(p-1)2^{-j})-1}{p}
                                                               \tag{7}
$$
costs $o(1)$ in $L^1$ by the preceding collision bounds.
Both exponents have nonpositive real part.

### 6.3. Lacunary averaging for arbitrary prime selections

The terms in (7) at $j>J_0$ have expected absolute sum
$O_k((1+f)R/B)=o(1)$ by
$\sum_{j>J_0}\min(2,2\pi|k|me^f2^{-j})\ll_k1+f$
and $\Pr_t(s(n)=s)\ll1/(sB)$. At $j\le J_0$ the negative
terms give exactly $-W$. It remains to remove the units.

For a dyad $Y<p\le2Y$ with $Y\ge P$ write
$r_{s,Y}=\sum_{Y<p\le2Y:\,sp\in\mathcal D}1/p$.
Put $b_s=v_2(k\varphi(s))=O_k(1+f)$. For these primes
we have the uniform estimate
$$
 \sum_{b_s<j\le J_0}
  \left|\sum_{\substack{Y<p\le2Y\\sp\in\mathcal D}}
             \frac{e(k\varphi(s)(p-1)2^{-j})}{p}\right|
              \ll \sqrt B\, r_{s,Y}^{7/8}.                     \tag{8}
$$
To prove it choose coefficients of modulus one aligning
the inner sums. For uniform $x\bmod 2^{J_0}$,
the sum over $j$ of
$e(k\varphi(s)x2^{-j})$ with those coefficients has
eighth moment $O(B^4)$. Indeed, in increasing $j$ order
these are martingale differences under disclosure of
the low $j-b_s$ bits, as the newest bit flips the
sign. Apply the bounded-increments inequality to real
and imaginary parts and integrate. Since $2^{J_0}\le Y$,
the same upper bound holds for summing the eighth
power over *all integers* in the dyad with $x=p-1$
and weight $1/p$. Hölder gives (8).

For $j\le b_s$ use the trivial cost, giving again
$O_k((1+f)R/B)$. For (8) use one set of $O(1+f)$
dyads doubling from $P$. Summing after averaging over
$t$ gives an upper bound
$$
  \ll B^{-1/2}\sum_{s,Y}\frac{r_{s,Y}^{7/8}}{s}
  \ll B^{-1/2} R^{7/8}(1+f)^{1/4}=o(1).
$$
This proves (6). In particular
$\mathbb E_{t,r}W=(4J_0)\varphi(\Pi)R/\Pi+o(1)=aR+o(1)$
by complete periods and Mertens. Jensen's inequality
and (6) imply (4).

### 6.4. Critical concentration

Suppose $f=O(\sqrt B)$. We show
$W=aR+o_{L^1_{t,r}}(1)$. It suffices to work on one
column at fixed $r$. Replace $t$ by independent
uniform prime-power residues as needed up to $\Pi D_y$,
at total variation cost $X^{-1+.1/\ln2+o(1)}$. The
variables are bounded by $O(B)$ even before averaging.

Set $z=.2\ln B$, $Y_0=\max(y,2J_0)$. At each slot first
require no prime in $(Y_0,P]$. Its probability is
$u\ll\ln(Y_0)/B$, independent of smaller prime data.
For distinct slots the joint probability is at most
$u^2$ by disjointness at each such prime.
At primes up to $z$ truncate the valuations at
$\lfloor\ln z/\ln p\rfloor$. The probability of any
loss per slot among these variables is $O(1/\ln z)$,
by summing the next-power probabilities $\le1/z$.
As $0\le R_s\ll(1+f)/B=:v$, the expected total error
is $O(Buv/\ln z)=o(1)$.
Here a coefficient for an oversized smooth part
remains zero, and where necessary one may disclose
the truncated powers through $z$ in addition to
$\Pi D_y$, still at the same cost.

Fix these truncated small-prime data. For any two
distinct slots the joint law of their valuations at
$z<p\le Y_0$ differs from the product of marginal laws
in total variation by at most
$$
 \ll\sum_{p>z}p^{-2}
          +\sum_{\substack{p>z\\p\mid j-j'}}1/p=o(1).
$$
Indeed at a prime not dividing the difference
the two positive valuations are disjoint, costing
$O(p^{-2})$ relative to independence. Otherwise use
$O(1/p)$. The last sum is at most $\ln J_0/(z\ln z)$.
It follows by nonnegativity that the conditional
variance of the truncated column sum is at most
$O(Buv^2)+o(B^2u^2v^2)=o(1)$. Its conditional
expectation is the sum of a periodic function of the
slot, bounded by $uv$, of period
$\prod_{p\le z}p^{\lfloor\ln z/\ln p\rfloor}
=\exp((1+o(1))z)=o(B)$. Varying the initial residues
changes this sum by $o(Buv)=o(1)$ via CRT.
This proves the concentration, and (6) gives (5).

For instance at fixed $c>0$, choosing the full
nonsmooth range through $me^{c\sqrt B}$ gives
$R=c^2/2+o(1)$ by Mertens and partial summation.
Removing the prime powers changes this by $o(1)$.
Every fixed global submask of this range obeys the
same law with its own reciprocal mass, irrespective
of the distribution of its selected primes or
its preferred smooth parts. None of these estimates
uses an independence hypothesis on the intact phase.

## 7. Joint conditional law and the response of the intact phase

Take $f\le C\sqrt B$ for fixed $C$. For each mask
$\mathcal A\subset[1,me^f]$ avoiding smooth divisors
and prime powers, write $Z_{\mathcal A}=M^{\rm mov}$ for
its remote deletion and $R(\mathcal A)=\sum_{d\in\mathcal A}1/d$.
Use the record $\mathcal R$ of
[Small Divisor Law §1](paired-intact-small-divisor-law.md#1-statements),
including the late divisibilities and an arbitrary prescribed
smooth progression modulus through $X^{.7}$.
For a fixed number $l$ of masks $\mathcal A_j$ and any fixed
integers $k_j$, put
$$
      \mathcal S=\left\{d:\sum_{j:\,d\in\mathcal A_j}k_j\ne0\right\}.
$$
Uniformly in the masks, which may depend on the trial parameters
but are fixed across starts and rows, we have
$$
 \boxed{\displaystyle
 \mathbb E_{t,r}\left|
     \mathbb E\left[e\left(\sum_{j=1}^l k_j Z_{\mathcal A_j}\right)
                                      \mid t,\mathcal R\right]
                 -\exp(-aR(\mathcal S))\right|=o(1).}           \tag{9}
$$
This includes disjoint masks of arbitrarily arranged prime
selections at different smooth parts. If their reciprocal
sums converge, the limiting remote deletions for disjoint masks
are independent, each having mass $\exp(-a\lim R)$ at zero
and the remaining mass uniform on the circle. They are jointly
independent in the limit of the true omitted turns, whose
units are approximated by the record to uniform error $o(1)$.

To prove (9), use the independent early Bernoulli tests in
[Small Divisor Law §3](paired-intact-small-divisor-law.md#3-separating-early-and-late-divisibilities).
The enlarged modulus there determines each needed smooth
part through $10e^f$. Its proof in total variation already
allows an arbitrary bounded test of the late divisibilities
in addition to any function of the early indicators, so it
applies in mean absolute conditional error by duality. The
calculation uses through $\lfloor6B\rfloor$ early slots,
and any rounding difference costs $o(1)$ by the uniform
geometric tail.

Partition the union of the masks according to the integer
$\sum_{j:\,d\in\mathcal A_j} k_j$ attached to each index.
Omit its zero class. On each remaining class the exponent
in (7) has a single fixed nonzero multiplier, and the
classes use disjoint independent Bernoulli variables in
the model. Indeed each site and tested prime specify at
most one index $s(n)p$. The quadratic errors in the
logarithms cost $O(B\sum_{p>P}p^{-2})=o(1)$. Apply §§6.3–6.4
to each class and add the resulting exponents. There are
at most $2^l$ classes. This proves (9).

For the intact responses put
$$
    F_i(\mathcal A)=\mathbb E[e(A_i-Z_{\mathcal A})\mid t,\mathcal R].
$$
By (9) the conditional Gram entry of the two vectors
$e(Z_{\mathcal A}),e(Z_{\mathcal B})$ is
$\exp(-a R(\mathcal A\triangle\mathcal B))+o_{L^1}(1)$.
Here is an explicit bound for the responses to all unions
of a fixed number of disjoint masks $\mathcal A_1,\ldots,\mathcal A_l$
of reciprocal sums bounded away from zero.
Set $b_j=\exp(-aR(\mathcal A_j))$ and
$\mathcal A_J=\bigcup_{j\in J}\mathcal A_j$ for an index set $J$,
with $\mathcal A_\varnothing=\varnothing$. Then
$$
 \boxed{\displaystyle
 \mathbb E\sum_{J\subseteq\{1,\ldots,l\}}
 \frac{\left|\sum_{K\subseteq J} F_i(\mathcal A_K)
                \prod_{j\in J\setminus K}(-b_j)\right|^2}
      {\prod_{j\in J}(1-b_j^2)}
                   \le1+o(1).}                                 \tag{10}
$$
Indeed the conditional Gram matrix of
$$
     \prod_{j\in J}\frac{e(Z_{\mathcal A_j})-b_j}{\sqrt{1-b_j^2}}
$$
is the identity up to $o_{L^1}(1)$ in operator norm, by
expansion and (9). The denominators are bounded below.
Test these vectors against the intact unit $e(A_i)$ and
use the additivity of the deletion for disjoint sets.
Both (9) and (10) also hold for the central taper of
Small Divisor Law, whose normalized density is bounded.

If the intact and omitted units agree then
$F_i(\mathcal A)=e(U_i)\exp(-aR(\mathcal A))+o_{L^1}(1)$
by (9). The empty set then accounts for the entire bound
in (10). Thus these deletion estimates still allow exact
agreement at the intact first harmonic.

## 8. Arbitrary reciprocal masses in a wider range

In fact (5) holds for **every fixed global mask**
and any fixed nonzero $k$ whenever
$$
                      f=o(B/\ln\ln B),                          \tag{11}
$$
with no upper bound on $R$. In particular in this range
$R\to\infty$ already suffices for cancellation of each
fixed nonzero harmonic of the deleted phase itself,
in mean absolute row bias over starts, with no special choice
of indices. The single-mask existence result (2) additionally
controls correlation with the intact arithmetic and applies
on a common set of starts for all legal trials.

Here is a variance estimate giving this extension.
Take a uniform $x\bmod Q_0$ with $Q_0=\Pi D_y$ and set
$F(x)=R_{s(x)}$, interpreted as zero for all oversized smooth
parts. This function is invariant under multiplication by
units modulo $Q_0$. Hence its discrete Fourier coefficients
at all characters of any one order $q\mid Q_0$ are equal,
since the reduction from the units modulo $Q_0$ to the units
modulo $q$ is surjective. For $J_0=\lfloor\log_2 P\rfloor$
as before and any $q>1$,
$$
 \frac1{\varphi(q)}
    \sum_{\substack{a\bmod q\\(a,q)=1}}
       \left|\sum_{j=1}^{J_0} e(aj/q)\right|^2
                            \ll J_0\ln\ln J_0.                  \tag{12}
$$
For $q\le J_0$ the numerator is $O(q^2)$ by summing
$O(\|a/q\|^{-2})$ over nonzero residues. For
$J_0<q\le J_0^2$ it is at most $qJ_0$ by orthogonality.
Use $q/\varphi(q)\ll\ln\ln(3q)$ in both ranges.
For $q>J_0^2$ expand the square. The diagonal contributes
$J_0$ after normalization. For a nonzero difference $h'$
between slots the normalized character sum equals
$\mu(q')/\varphi(q')$ with $q'=q/(q,h')>J_0$, by reducing
the units to modulus $q'$ and using inclusion-exclusion.
Each such term is $O((\ln\ln J_0)/J_0)$, proving (12).

Parseval, grouping by character order, gives
$$
 \operatorname{Var}_x\left(\sum_{j=1}^{J_0}F(x+j)\right)
    \ll J_0\ln\ln J_0\ \mathbb E_x F(x)^2
    \ll R\,(1+f)(\ln\ln B)/B .
$$
Here $0\le F\ll(1+f)/B$ and
$\mathbb E F=R\,\varphi(\Pi)/\Pi$. Replacing a column
base by uniform $x$ again costs exponentially little.
By (11), the triangle inequality over columns and Mertens,
$$
                 W=aR+o_{L^1_{t,r}}(1+R).
$$
This also gives an alternative to §6.4 at the critical scale.

Now allow $R$ to grow in §§6.1–6.3. The independent model
has bounded-test error $o(1)$ as before. Its complex exponent
equals $-W+o_{L^1_{t,r}}(1+R)$, since the shared hits cost
$O((1+f)/B+R e^{-.4T_1})$ and the oscillating and boundary
errors cost
$$
          O_k\big((1+f)R/B+B^{-1/2}R^{7/8}(1+f)^{1/4}\big).
$$
For bounded $R$ this proves (5) immediately. For
$R\to\infty$ the real part tends to $-\infty$ in probability
and the exponential has modulus at most one, proving (5)
again. These cases suffice by subsequences.

For the slightly smaller range $f=o(B/\ln B)$ one
also gets **(9)** for any fixed number of masks and
multipliers with arbitrary reciprocal sums. Enlarge the
smooth part of the record by $D_y$, keeping the same late
tests as in §7. The progression count and independent
replacement of Small Divisor Law §3 apply unchanged apart
from the first removal there. The smooth part is at most
$y$ on $O(1+f)$ early sites in expectation, so discarding
primes through $m B^6$ costs $O((1+f)(\ln B)/B)=o(1)$.
Use the same proof as §7 with the exponent estimates above
for each multiplier class. The total error before
exponentiation is $o_{L^1}(1+R(\mathcal S))$, which suffices
also when this total reciprocal mass diverges.

The threshold concerns deletion phases. It gives no
cancellation of the intact phase at the empty mask.

## 9. All sublinear logarithmic widths and short late reports

The [divisor variance estimate §5](paired-intact-divisor-variance.md#5-small-proper-divisors-in-the-actual-lists)
gives
$$
              W=aR+o_{L^2_{t,r}}(1+R)
$$
for every $0\le f=o(B)$. Hence by the exponent calculation
in §8 the unconditional conclusion (5) holds **throughout**
this range for all fixed global masks of arbitrary reciprocal
mass. In particular $R\to\infty$ is necessary and sufficient
for cancellation of their own nonzero fixed harmonics in
mean absolute row bias over starts. We next give a version
including the true omitted turns.

Take the conditional comparison in (9) for an arbitrary fixed finite
number of masks in the range $d\le me^f$, $f=o(B)$.
That conclusion holds with the following record.

* Give $r$ modulo any prescribed $P$-smooth $D\le X^{.7}$,
  enlarged by taking the least common multiple with $D_y$
  of §6.1 for $y=10e^f$.
* Give all divisibilities through $m^6$ on the four columns
  in slots $L+1,\ldots,L+K$, where
  $3\sqrt B\le K\le\lceil10B\rceil$ and
  $K(1+f)(\ln B)/B^2=o(1)$.
* One can retain the entire $\lceil10B\rceil$ late
  report of [Small Divisor Law §1](paired-intact-small-divisor-law.md#1-statements) with just a deletion
  from that report at primes in $(P,m B^6]$ after
  the first $K$ late slots.

Here $K=\lceil3\sqrt B\rceil$ always works and suffices
to read the true omitted units to $o(1)$ in row mean at
**every** start. Thus this conditional result applies to
tests of the true omitted units, even if some entries
in the long raw list are withheld. When
$(1+f)\ln B=o(B(1+R(\mathcal S)))$, the entire raw
record works even without withholding any entries.

### Proof of the conditional result

Use the prime residue model from [Small Divisor Law §3](paired-intact-small-divisor-law.md#3-separating-early-and-late-divisibilities),
now with smooth modulus enlarged as above. All rounding
and factorial bounds persist, because $\ln D_y=o(m)$
and there are $O(B)$ tested slots in the early and late
parts together. Given the residue and $t$, the needed
smooth factors of early inputs are determined. Use the
single-pulse notation and the multiplier classes of
§§6.1,7. Only the nonzero classes
are used.

First consider a single early and late column pair.
Coincidence of an early hit with a late hit at $p>P$
requires
$$
         p\mid \Delta+L+b,\qquad |b|\le 20B
$$
where $\Delta$ is their column difference. All these
integers are nonzero by legality. There are only $O(m)$
possible primes, by counting prime factors of the product
of absolute logarithmic size $O(Bm)$. Their reciprocal
sum is $O((\ln B)/B)$ by Mertens through $m B^6$ and
direct estimation above.

Each prime through $m B^6$ has at most $K$ eligible early
slots in that column colliding with a retained late slot,
one per retained late slot since $p\gg B$. For each such
early slot the averaged probability of a needed smooth
part is $O((1+f)/B)$ by complete periods modulo $\Pi$.
Thus the total reciprocal mass of shared hit classes
on eligible early sites, in expectation over starts and
smooth residue, is
$$
    O\left(K(1+f)(\ln B)/B^2+B/B^6\right).
$$
For the stated short record this is $o(1)$, and hence
all these pulses can be dropped from the model with mean
error $o(1)$ even in the presence of a bounded test of
the report. Subsequent independent replacement of the
early hit vector relative to the late report costs
$O(B^2\sum_{p>P}p^{-2})=o(1)$ as in Small Divisor Law.
This replacement treats the early hit vector at a given
prime as one categorical variable, keeping early-early
coincidences together. All remaining steps now apply as
in §§6.1–6.3, 7–8. Replace the
shared-pulse omissions in the resulting exponent by the
same reciprocal mass estimate. The exponent is
$-aR(\mathcal S)+o_{L^1}(1+R(\mathcal S))$ as required.

For the optional long record with $R(\mathcal S)\to\infty$
the same shared mass estimate is $o(R(\mathcal S))$ under
the stated condition. Here **keep** the early coincident
pulses as a function of the late record in the independent
model, instead of dropping them. Their unit product
has no effect on the conditional modulus. Use the
independent replacement only between the remaining
early categorical variable and the entire late record,
again with error $O(B^2\sum_{p>P}p^{-2})$. Ignoring
the shared pulses in the exponent then costs
$o_{L^1}(R(\mathcal S))$, which still forces the real
part to tend to $-\infty$ in probability. This proves
the full-record claim. Bounded mass under the optional
condition is already covered by the short-record proof
with every slot retained.

### Reading the true omitted units

On the first $K$ late slots freeze the size factors and
ignore primes beyond $m^6$ as in Small Divisor Law §1.
The later slots through $L+\lceil10B\rceil$ have expected
absolute total contribution
$$
   \ll X 2^{-L-K}\left(\frac1{m B}+\frac1{p_*}
                           +m^{-5}+B/N\right)=o(1),
$$
using $V(n)\le n\sum_{p>P,\ p\mid n}1/p$ and
$\Pr_r(p\mid n)\le 1/p+1/N$ through $m^6$ off the
step prime, and counting $O(m)$ distinct prime
factors beyond $m^6$. The remote tail beyond this
and the fixed reference omissions are handled as before.
This gives the asserted uniform row-mean approximation.

## 10. The complete late report and indices it already detects

Here is an explicit formula without a restriction on the
width or masses in §9, giving **every** late hit through
$\lceil10B\rceil$ and $m^6$. The conditional mean has a known
rotation from the reported early hits. The reciprocal
budget for cancellation is still sharp.

Keep $f=o(B)$ and the masks and fixed integer multipliers
of (9). Write $k(d)=\sum_{j:\,d\in\mathcal A_j}k_j$,
$\mathcal S=\{d:k(d)\ne0\}$ and $d=sp$ as before.
Use $J=\lceil6B\rceil$, $J_0=\lfloor\log_2 P\rfloor$.
At column $\sigma=uh+vG$ and slot $1\le j\le J$
a prime $p$ is **reported** if
$$
       p\mid \sigma'-\sigma+L+\ell-j
$$
for some column $\sigma'$ and $1\le\ell\le\lceil10B\rceil$.
Use $Z_*$ for the sum of the pulses of the combined
deletion $\sum_j k_j Z_{\mathcal A_j}$ through slot $J$
at all reported prime occurrences. This is an explicit
function of $t$ and the full record. The late hit determines
the corresponding early hit, and the disclosed smooth
residue gives the required smooth factor.

For each $d=sp\in\mathcal S$ let $n(d)$ count the pairs
$(\sigma,j)$ with $p$ unreported and
$$
                   v_2(\varphi(s))<j\le\log_2 d.
$$
Define
$$
            R_*=\sum_{d\in\mathcal S}\frac{n(d)}{4J_0 d}.
$$
Then for the full record,
$$
 \boxed{\displaystyle
 \mathbb E_{t,r}\left|
 \mathbb E\left[e\left(\sum_j k_j Z_{\mathcal A_j}\right)
                         \mid t,\mathcal R\right]
                       - e(Z_*)\exp(-aR_*)\right|=o(1).}        \tag{13}
$$
In particular cancellation in mean absolute conditional
bias holds if and only if $R_*\to\infty$. Formula (13)
requires no choice of a subset of the original rows.

### Splitting the primes

As in §9 keep the reported pulses exactly and replace
the other early hit variables by a process independent
of the late report, at mean bounded-test cost $o(1)$.
Compute its exponent separately on primes $p>m B^6$
and $P<p\le m B^6$. The logarithmic quadratic error is
$o(1)$ as in §6.2.

For the larger primes let $R'$ be the reciprocal mass of
the corresponding indices in $\mathcal S$. Reported
pulses cost $o(1)$ in the exponent by the product bound
in §9. The exponent is thus $-aR'+o_{L^1}(1+R')$ by
§§6–9. The larger primes contribute
$R'+o(1+R')$ to $R_*$, since the endpoints in $n(d)$
cost $O(1+f)$ slots per column relative to $J_0$ and
the primes with any report overlap have total reciprocal
mass $O(B^{-6})$ before summing the $s$ weight.

For the remaining primes write $R''$ for their
contribution to $R_*$ and $R_0$ for their full reciprocal
mass in $\mathcal S$. We have
$$
  R_0\ll(1+f)(\ln B)/B=O(\ln B).
$$
Keep only slots in the definition of $n(d)$. The lower
discard contributes only integers, and for each $d$
the sum over $j>\log_2 d$ of the absolute individual
turns when present is $O(1)$, uniformly for the fixed
multipliers. Thus the upper discard costs $O(R_0/B)=o(1)$
in mean by $\Pr_t(s(n)=s)\ll1/(sB)$ and the $1/p$
hit probability. This step can be applied inside the
one-prime expected factor even at coincident hits.

When adding the remaining pulses individually in the
complex exponent, the proof in §6.2 works with these
slot restrictions. The exceptional offsets have cost
$O((1+f)/B)$ as before, and the other offsets have cost
$O(e^{-.4T_1}R'')$ by summing just the $n(d)$ eligible
pairs at each $d$. Thus the total coincidence error is
$o_{L^1}(1+R'')$.

### A fixed partition of the early slots

Partition $[1,J]$ into consecutive blocks $I$ of at most
$H_0=\lceil B^{.95}\rceil$ slots, with all but the last
of length $H_0$. For each $d=sp$ and column keep only
whole blocks in the conditions for $n(d)$ with the extra
restrictions
$$
 v_2(k(d)\varphi(s))<j,\qquad
                j\le\log_2 d-20\log_2 B.
$$
Per $d$ this discards $O(H_0)$ slots, since for each pair
of columns the report overlap for fixed $p$ is an interval
in $j$ as $p>J+\lceil10B\rceil$. Thus the change in the
exponent has expected modulus
$O(H_0 R_0/B)=o(1)$.

On each block and column the remaining terms are now
a fixed subset of indices for all its slots. The negative
part of (7), over all these blocks and columns, has mean
$$
     -\frac{\varphi(\Pi)}{\Pi}\,4J_0 R''+o(1).
$$
Indeed this counts the retained slots with their exact
smooth part probabilities and the expected discard bound.
Apply [Divisor Variance](paired-intact-divisor-variance.md)
on each block to its nonnegative weights
$F(s)=\sum_{p:\,sp\ {\rm kept}}1/p\ll(\ln B)/B$.
Their expected block sums are $O(\ln B)$ even by
the full reciprocal bound. With $\epsilon=1/4$ there,
the sum of standard deviations over $O(B^{.05})$ blocks
and columns tends to zero. The exponentially small
residue-model errors are harmless. By Mertens the
negative part is therefore $-aR''+o_{L^1}(1+R'')$.

### Oscillatory sum through a varying upper endpoint

Fix a multiplier class $k\ne0$, one column, a block $I$,
a smooth part $s$ and a dyad $Y<p\le 2Y$ doubling from
$P$. Write $r_{s,Y,I}$ for the reciprocal sum over the
retained primes there. Just as in (8),
$$
 \sum_{j\in I}
  \left|\sum_{p\ {\rm retained}}
    \frac{e(k\varphi(s)(p-1)2^{-j})}{p}\right|
                 \ll \sqrt B\, r_{s,Y,I}^{7/8}.                 \tag{14}
$$
For $j\le\log_2 Y$ the proof of (8) applies verbatim
with denominator through $2^{\lfloor\log_2 Y\rfloor}$.
For the larger $j$, assume the retained set is nonempty
and let $j_*$ be the last slot in the block. Put
$\xi=k\varphi(s)2^{-j_*}$. Then
$$
    Y|\xi|\gg B^{19},\qquad
    \max_{j\in I,\ j>\log_2 Y}|k|\varphi(s)2^{-j}
                                  \le m^{-1+o(1)}.
$$
The first inequality uses the upper endpoint restriction,
one retained prime $p\le 2Y$, and $\varphi(s)/s\gg1/B$
by Mertens.

For any aligning coefficients of modulus one, the
eighth power of the modulus of the sum
$\sum_{j\in I,\ j>\log_2 Y} c_j e(2^{j_*-j}\xi x)$
has derivative $O(B^8m^{-1+o(1)})$. Its normalized
sum on the integers $x=p-1$ of the entire dyad thus
differs by $o(1)$ from its normalized integral.
For uniform $\xi x\bmod1$ the integral is $O(B^4)$
by the same martingale estimate as (8), or by taking
limits of finer dyadic grids there. The integration
range covers many periods by the first inequality, so
the same upper bound holds on the dyad by nonnegativity.
Hölder proves (14) also on this part.

Finally
$$
   \sum_{s,Y,I}r_{s,Y,I}/s\ll B^{.05}\ln B,
   \qquad\sum_{s,Y,I}1/s\ll B^{1.05}\ln B .
$$
Use (14) with $\Pr_t(s(n)=s)\ll1/(sB)$ and Hölder
as in §6.3. The resulting mean absolute contribution
is $O(B^{-.325}\ln B)=o(1)$. This holds for every
column and each of the fixed multiplier classes.
Together the exponents give $-aR_*+o_{L^1}(1+R_*)$.
Exponentiating as in §8 and restoring the known unit
$e(Z_*)$ proves (13).

### A free column for nearly every prime

In fact uniformly, writing $R=R(\mathcal S)$,
$$
                      R_*\ge R/4-o(1+R).                        \tag{15}
$$
To see this, for a given $p$ draw an edge from $\sigma$ to
$\sigma'$ if that column pair gives any report overlap
through slot $J$. If each of the four columns has an
outgoing edge, a directed cycle of length $1\le k\le4$
gives
$$
                       p\mid kL+b,\qquad |b|\le 80B .
$$
All these integers are nonzero of size $O(m)$. Hence among
$p>P$ there are only $O(B)$ exceptional primes with any
such cycle. Their total reciprocal contribution even after
summing $1/s$ is $O(B(1+f)/m)=o(1)$. For each remaining
$p$ at least one entire column is unreported. On it the
count in $n(d)$ includes $J_0-O(1+f)$ slots for every
applicable $d$, proving (15).

Consequently $R\to\infty$ is necessary and sufficient
for cancellation even given the entire late report.
For a precise measure of how much is disclosed, put
$X_*=e(\sum_j k_j Z_{\mathcal A_j})$. Then
$$
       \mathbb E\left|\mathbb E(X_*\mid t,\mathcal R)
                   -\exp(-aR)\right|^2
                 =e^{-2aR_*}-e^{-2aR}+o(1).
$$
Indeed (13) evaluates the second moment of the predictor,
and §9 gives the unconditional mean of the target.
This permits clock loss from shared hits at bounded
mass, without assuming the existence of a trial with
a nonvanishing loss.

## 11. A uniform test of the intact gain

Use the central taper, $[g_i]_\omega$ and $\bar H_i$ of
[Four Advances](paired-intact-four-advances.md#1-setup).
Denote expectation over this taper and the unaltered
uniform rows by $\mathbb E_c$. For the full record in §10 let
$$
   F_i(\mathcal A)=\mathbb E[e(A_i-Z_{\mathcal A})\mid t,\mathcal R],
$$
as in §7, writing $Z_*(\mathcal A),R_*(\mathcal A)$ for the
quantities of (13) with just $\mathcal A$ and multiplier one.
Let $\mathcal P_f$ contain all indices through $me^f$ that
are neither $P$-smooth nor prime powers. For $f=o(B)$
**both intact signed gains** satisfy
$$
 \boxed{\displaystyle
 [g_i]_\omega\ge\frac{2.57}{2\pi}
     \sup_{\mathcal A\subseteq\mathcal P_f}\mathbb E_c
   \left| F_i(\mathcal A)-
           e(U_i-Z_*(\mathcal A))\exp(-aR_*(\mathcal A))\right|
                -o(1).}                                         \tag{16}
$$
Indeed replacing the intact turn in $F_i$ by $U_i$ costs
at most $2\pi\bar H_i$ in this mean, uniformly in the mask.
The unit of $U_i$ is known from the full record to $o(1)$.
Equation (13) therefore evaluates the resulting response
to error $o(1)$ in mean, uniformly over all individual
choices of the mask. The central taper has bounded density.
Use $[g_i]_\omega\ge2.57\bar H_i-o(1)$.

Consequently whenever $[g_i]_\omega=o(1)$, the family with
$\mathbb E_c|F_i(\mathcal A)|>\delta$, for any fixed
$0<\delta<1$, lies between the two sets
$$
     \left\{\mathcal A\subseteq\mathcal P_f:
       R_*(\mathcal A)<\frac{\ln(1/\delta)}a\pm o(1)\right\},
$$
using the minus sign for the inner bound and the plus sign
for the outer. This follows by the reverse triangle inequality
and continuity at $\delta$. The supremum in (16) is outside
the mean. No gain is forced by these estimates if the intact
and omitted units agree.
