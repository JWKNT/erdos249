# Two unweighted forward tails distinguish both cofactor values

Under the rationality hypothesis in
[the sparse-law construction](chen-sparse-laws.md), a single
difference of two forward tails with coefficients $+1,-1$ can recover
the **two individual unknown integers** $f(n),f(n')$. Its absolute
measurement error can grow as $\exp((\ln X)^{1/2-o(1)})$.
We need neither $\varphi(n)$ nor $\varphi(n')$ to choose the
observations or to decode them. The resulting test reads fewer
terms per tail and bounds how closely two distinct functions with
rational series can agree on the selected windows. Infinitely many
failures of the test for the actual totients remain open.

## 1. A pair of separated modular coefficients

Fix positive odd integers $n>1$ and $1\le n'\le n$. Take $X$
sufficiently large depending on $n$. Write $L=\ln X$. For $\omega=\omega(X)\to\infty$
with $\omega\le\ln L$, set
$$
 H=\left\lfloor\frac{\sqrt L}{\omega}\right\rfloor,\qquad M=2^H .
$$
Let $Q$ be any positive odd integer. There are primes $p\in[2.4X,2.5X]$,
$p'\in[2.6X,2.7X]$ satisfying the [supply conditions (5)](chen-sparse-laws.md#2-a-supply-lemma)
for $n,n'$ respectively, with disjoint auxiliary primes $b_i,b'_i$,
and with disjoint sets of rough prime factors of
$t=(p+1)/(2n)$ and $t'=(p'+1)/(2n')$.
Writing $c=\varphi(t)/2$, $c'=\varphi(t')/2$, we have
$$
 \left\|\frac{Q(cu-c'v)}M\right\| \ge \frac{\kappa}{n^2}
   \quad\left(0<\max(|u|,|v|)\le n,\quad u,v\in\mathbb Z\right),       \tag{1}
$$
where the norm denotes distance to the nearest integer and $\kappa>0$
is absolute. In fact a positive fraction of the Cartesian product of
the two supplies works, with constants independent of the fixed $n,n'$.
The supplies themselves do not depend on $Q$. The pair selected
from them can depend on $Q$.

### Building the two supplies

To obtain $2H$ distinct auxiliary primes with
$\ln b_i,\ln b'_i\asymp\sqrt L$, put $R=\lceil 3\sqrt L\rceil$.
Use one prime in each reduced class $1+2^R j$ modulo
$2^{R+\lceil\log_2(2H+2)\rceil}$ for $1\le j\le 2H+1$.
These classes are distinct, and their least positive representatives
exceed $2^R$. [Linnik's theorem](https://arxiv.org/abs/0906.2749)
gives the upper size bound. Discard the possible exceptional prime
of [the individual Chen estimate](chen-large-uniform.md) at scale
$2X$, which eventually avoids all fixed factors of $2nn'$.
Split $2H$ remaining primes between the two lists. Each prime
exceeds $2n+H+2$ and is $1\bmod 2^{H+1}$ for large $X$.

For the first list impose $p\equiv i+b_i\bmod b_i^2$ for
$1\le i\le H$ and put $m=\prod_i b_i^2$. The resulting class
$a\bmod m$ satisfies $(m,2na(a+1))=1$. Take all primes in the
first interval in this class with $p+1=2nt$ where $t$ is a
prime or a product of two distinct primes. Require every prime
factor of $t$ to exceed $X^{.09}$. Define
the primed list similarly. We will impose $v_2(\varphi(t))\le E$
for an absolute $E$ before using these supplies.

We use the proof of [the progression lemma](chen-prog.md)
with the following relaxed bounds on $m$ instead of the smaller
ones in its statement.
$$
 \ln m=o(L),\qquad \ln P^+(m)=O(\sqrt L).
$$
Indeed on either side we have
$\ln m=O(H\sqrt L)=o(L)$. The slopes $2nm,m$ (or $2n'm,m$)
are $X^{o(1)}$ with greatest prime factor below
$(2X)^{\eta/\ln\ln(2X)}$. These are the hypotheses used for the
[prime and switched discrepancy estimates](chen-large-uniform.md#2-the-distribution-estimates-in-chens-argument)
on parameter length $x\asymp X/(2nm)$, with moduli given by a
slope times $r$ as in the progression proof. All their prime factors
apart from those of $r$ are below every sieve cutoff there.
The two slopes avoid the exceptional prime and are below the
fixed power bound there. The discrepancy estimates are separate
estimates for the two slopes. Their common factor $m$ is handled
as in the progression proof, since both forms are constant units
at every prime dividing $m$. The image intervals still have
sizes comparable to $2nmx$ and $mx$ respectively. The logarithm
of each slope is $o(\ln x)$, so the same strict numerical margin
and exceptional-prime removal apply. Also $x^{1/10}>X^{.09}$
eventually. No upper cutoff on the smaller rough factor is needed.
Thus before the valuation restriction we obtain at least an
absolute constant times the quantity in
[the supply bound (6)](chen-sparse-laws.md#2-a-supply-lemma),
namely
$$
   V(n,m)=\frac{X}{2nm L^2}
   \prod_{\substack{r\mid n\\r\text{ prime}}}\frac{r-1}{r-2}
   \prod_{\substack{r\mid m\\r\text{ prime}}}\frac r{r-2}
   =X^{1-o(1)} .
$$
Alternatively, taking $\omega=(\ln L)^7$ instead of the range
above gives $\ln m=O(L/(\ln L)^7)$, so the original progression
lemma applies verbatim. This still gives $H=L^{1/2-o(1)}$.

### Upper bounds and separation

Write $t=lq$, with $l=1$ or the smaller prime. At fixed $l$,
$q$ is in one class modulo $m$ and both $q,2nlq-1$ must be prime.
Requiring a further odd class for $q$ modulo $D$, a power of two
at most $2M$, leaves a parameter interval of length
$\asymp X/(2nlm D)\gg X^{.48}$. The two-form upper sieve in
[the supply proof](chen-sparse-laws.md#2-a-supply-lemma)
therefore gives $O(V(n,m)/(Dl))$, with an absolute constant.
At odd primes the extra dyadic step does not alter any root count,
and at two it costs at most a constant factor. With $D=1$ or a
fixed large $2^e$ this excludes $t$ having any prime factor
$1\bmod 2^e$ at a cost of $O(2^{-e} V(n,m))$. Indeed, for the
restriction on $q$ take $D=2^e$ and sum over all $l$. For the
restriction on $l$ take $D=1$ and use the fixed-modulus prime
number theorem as in the linked supply proof to bound the
restricted reciprocal sum by $O(2^{-e})$. Taking $e$ large
enough gives $\gg V(n,m)$ primes with
$v_2(\varphi(t))\le E=2e$.
These retained primes form our first supply.

For each remaining $l$ and each residue of $c$ modulo $M$,
$\varphi(l)(q-1)\equiv 2c\bmod 2M$ allows at most $2^E$ classes
of $q$ modulo $2M$. Summing the upper bound just proved over
these classes and over $l$ using $\sum_l1/l=O(1)$ shows that
each residue occurs with probability at most $C/M$ in the uniform
sample, for absolute $C$. Indeed $l$ is one or a prime in
$(X^{.09},2\sqrt X]$, and the probability is normalized by the
lower bound just proved. The identical estimate holds on the other
side. For fixed $(u,v)$ in (1) condition on one sample and use
the other with a nonzero coefficient, say $u$. The probability
of norm less than $\lambda$ is at most
$C(2\lambda+\gcd(u,M)/M)$, by counting residues in an arc and
using that $Q$ is a unit. Summing over all such pairs with
$\lambda=\kappa/n^2$ gives a failure probability at most
$9C(2\kappa+n^3/M)$. This is at most $1/4$ for sufficiently
small absolute $\kappa$ and large $X$. A common rough
prime factor costs $o(1)$ by discarding at most $O(X^{.91})$
choices of the second prime after fixing the first. This proves
the claim.

## 2. The real measurement

Use the [sparse-law setting](chen-sparse-laws.md). Thus $f$ is
integer-valued, $1\le f(i)\le i$, $f(1)=f(2)=1$, $f(i)$ is even
for $i\ge3$, and $f(2u)=(1+\mathbf1_{2\mid u})f(u)$. Put
$$
  S_f=\sum_{i\ge1} 2^{-i} f(i),\quad
  a_i^f=f(i)/2\ (i\ge3),\quad P_2^f=0,\quad
  P_i^f=2P_{i-1}^f+a_i^f,\quad
  T_i^f=\sum_{j\ge0}2^{-j-1}a_{i+j}^f .
$$
Use just one equation $f(ru_r)=(r-1)f(u_r)$ per selected odd
prime $r$, with [the following choices](chen-sparse-laws.md#3-encoding-one-missing-prime-law).
Take $u_p=1$, $u_{b_i}=(p-i)/b_i$, and for $r\mid t$ use
$u_r=2n$ times the product of the smaller prime factors of $t$.
Use the same rules on the primed side. Each $u_r$ is coprime to
$r$, by the auxiliary congruences and the squarefree rough
factorizations. These primes are distinct since the auxiliary
primes are below $X^{.09}$ and the rough factors are at most
$1.36X$, with no shared factors between $t$ and $t'$.

Consequently $2^H\mid a_{p-i}^f$ for $1\le i\le H$,
$f(p)=p-1$, and $f(p+1)=\varphi(t)f(n)$ by doubling at odd
$n$ and using the equations for the factors of $t$. Thus
$P_{p-1}^f\equiv0\bmod M$, and the two recurrences give
$$
 P_{p+1}^f-P_{p'+1}^f\equiv p-p'+cf(n)-c'f(n')\pmod M .          \tag{2}
$$
Define the single measurement
$$
 D_f=T_{p+2}^f-T_{p'+2}^f .
$$
If $S_f$ is rational, $Q$ is divisible by its odd denominator
part and $p,p'$ exceed $H$ plus the dyadic denominator exponent
of $S_f-3/4$, then
$$
 \frac{Q}{M}(D_f+p-p')\equiv
               -\frac{Q}{M}(cf(n)-c'f(n'))\pmod1.                \tag{3}
$$
This follows from $P_{p+1}^f+T_{p+2}^f=2^p(S_f-3/4)$ and its
primed version. Let $\Delta$ be the minimum norm in (1).
The candidate points in (3) for all possible integer pairs
$(u,v)\in[1,n]\times[1,n']$ are separated by at least $\Delta$
on the circle, by applying (1) to their differences. Knowing
$D_f$ to within $\Delta M/(4Q)$ therefore recovers both values
uniquely by nearest point. Both $\Delta$ and the candidate points
can be computed from the prime data alone.
For example, read just the first
$$
 J=\left\lceil\log_2\frac{32QX}{\Delta M}\right\rceil
$$
summands of each tail when $\ln(Qn)=o(H)$. Each omitted part
is at most $2^{-J}(2.7X+3+J)/2$, so the two errors together
are within the allowance, since $J=O(\ln X)$. We have
$J=\log_2 X-H+O(1+\log(Qn))$ and
$\Delta M/(4Q)=\exp((\ln2+o(1))H)$ since
$\kappa/n^2\le\Delta\le1/2$.

## 3. Simultaneous consequences

Enumerate odd $n>1$ with each repeated infinitely, let
$n'=n/\ell$ for the least prime factor $\ell$ of $n$ and take
$Q$ to be the odd part of the stage number factorial.
Choose scales growing fast enough for all preceding estimates,
$\ln(Qn)=o(H)$, and for all new primes to exceed the previous
scale and every previous prime. We can ensure the total number
of earlier primes is $\le H$. As there are at most $2H+6$ new
ones and their logarithms are $\gg\sqrt L$, the full set of
prescribed primes has counting function $o(\ln x)$, as in
[the infinite-prime comparison](grid-infinite.md).

Alternatively, to meet any prescribed increasing counting bound
tending to infinity, first choose $H$ sufficiently large depending
on the stage and $n,Q$, keeping $\ln(Qn)=o(H)$ and
$n^3/2^H=o(1)$. Choose the auxiliary primes in $1\bmod 2^{H+1}$
so large that the bound at the least new prime allows the full
count through the stage. Finally take $X$ sufficiently large
[as in the sparse-law proof](chen-sparse-laws.md#3-encoding-one-missing-prime-law).
The same proof of (1) works with this fixed stage data, but this
option loses the explicit rate of $H$ in $X$.

Test whether the scaled left side lies within $\Delta/3$ on
the circle in (3) of a candidate satisfying
$u=(\ell-1+\mathbf1_{\ell\mid n'})v$. Use the truncated
measurement just described. Its error on the circle is at most
$\Delta/4$, so all incorrect candidates are at least
$3\Delta/4$ away when (3) holds. Under rationality of $S_f$ the
odd part of its denominator eventually divides $Q$. Thus the
test eventually answers exactly whether $f(n)$ and $f(n')$
satisfy that multiplicativity equation. Every odd $n>1$ occurs
infinitely often, so eventual success under rationality
characterizes $\varphi$ by induction and doubling.
In particular any unbounded sequence of failures for $\varphi$
would settle irrationality.

Moreover, any two distinct admissible functions with rational
series differ on some fixed odd $n$ and hence, along all its
sufficiently late stages, satisfy
$$
 |D_f-D_g|\ge\frac{\Delta M}{Q}\ge\frac{\kappa M}{Qn^2}.
$$
Consequently at some individual input of the two forward windows
the functions must differ by at least $\kappa M/(2Qn^2)$, by
truncation and the triangle inequality. Indeed the two discarded
errors together cost at most $\Delta M/(2Q)$ against a separation
of $\Delta M/Q$, and the sum of the absolute weights of $f(i)$
over the two windows is at most one. This conclusion allows
very large errors in the measurements. It gives no control on
whether the rare selected windows are among the exceptions in
a comparison that is only close on average.

## 4. A consequence for the actual tails with no comparison function

Fix $n=17$ and use the first supply in Section 1 with the
displayed growth range for $H$, retaining all centers before
selecting any pairs. Write $\mathcal C_X$ for that set, of size $X^{1-o(1)}$. Suppose the original series is
rational with odd denominator part $q_0$. For every arc $I$ of
$\mathbb R/\mathbb Z$, uniformly in all odd multiples $Q$ of $q_0$,
at sufficiently large scales we must have
$$
 \frac{1}{|\mathcal C_X|}\#\{p\in\mathcal C_X:
               Q T^\varphi_{p+2}/M\bmod 1\in I\}
                 \ll |I|+M^{-1}.                               \tag{4}
$$
Here the tail itself occurs without any shift depending on $p$.
Indeed write $t=lq$ as before. The actual prefix is congruent
modulo $M$ to
$$
       (34l+8\varphi(l))q-2-8\varphi(l).
$$
The slope has valuation exactly one, so each residue of the
prefix fixes at most two classes of $q$ modulo $M$ at each $l$.
The upper sieve of Section 1 gives mass $O(1/M)$ per residue.
The identity $Q T^\varphi_{p+2}\equiv-QP_{p+1}^\varphi\bmod M$
transfers the bound to the tail by permuting the residues.
An arc contains at most $M|I|+1$ points of the grid modulo one,
proving (4).

In particular for any positive $Q$ as above and $1\le R\le M/Q$,
the proportion of ordered pairs whose tail difference is within
$R$ of **some** multiple of $M/Q$ is $O(QR/M)$.
This follows by conditioning on the first prime and applying
(4) to the corresponding arc, using the trivial bound if the
arc covers the circle. A single such upper bound would be
consistent with uniformly distributed tails. We lack a reason
for excess concentration on this particular supply.
