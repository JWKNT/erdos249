# Reading one deletion at several depths

The [one-site test](paired-deletion.md) gives cancellation for each
harmonic in a range. Here we keep **one and the same integer**
$z$ deleted from both windows as the depth varies. Under avoidance,
a word computed from the other sites must carry almost $m$ bits,
even allowing a separate dictionary of possible words for every
small-prime record.

This first observation subtracts a known affine function of the
start. We also give a test **without the affine subtraction**.
It uses a longer window and forces nearly half the bits on a
positive fraction of the sample. Both statements give lower bounds
on the number of actual hits if the corresponding observations can
be compressed. We have no proof of such compression.

## 1. Two observations and their tests

Use the [sample and gap of the deletion test](paired-deletion.md#1-what-to-measure),
with $X=2^{m-1}$, $G=3g$ and $4\mid g$. Thus $\mathcal S$ is the
set of starts selected for the half-turn in the three retained bands.
Fix any allowed deletion offset $\ell_0$ there. For $n_0\in\mathcal S$
put
$$
 z=3n_0+\ell_0,\qquad
 D=\max\{d\le m:d\equiv\ell_0+3\bmod12\},\qquad
 b=12\lfloor m^{.30}/12\rfloor .
$$
In particular $m-11\le D\le m$. For
$d=D,D-b,D-2b,\ldots>0$ use
$$
                  n_d=(z+3-d)/3 .
$$
These are integers divisible by four since $4\mid n_0$.
They differ from $n_0$ by $O(m)$, so every time from $n_D$ through
$n_D+\lceil D/3\rceil+b+2$ lies inside the original scan interval
$[.85X,.88X]$, by the [choice of starts](paired-band.md#2-the-two-sets-of-congruences).
Call $n_0$ **hitting** if some time in this range has an output
$3,4$ or $5$ in the [five-weight test](five-weights.md).
For a strict gap these readings use the original two positions,
with the same odd pairing at the earlier depth. The translated
starts need not themselves satisfy the three-band prescriptions.

For $Y=m^{.70}$ decompose each argument $a$ as $D_a R_a$, with
$D_a$ its full part at primes $\le Y$. Put
$$
 L(a)=\varphi(D_a)\sum_{\substack{f\mid R_a\\1<f<R_a}}\varphi(f),
 \qquad A(a)=\varphi(D_a)(a/D_a-1).
$$
For $F=L,A$ set $F_z(z)=0$, $F_z(a)=F(a)$ when $a\ne z$, and define
$$
 \mathcal W_d(F;J)=
 \sum_{i=-2}^{J}2^{-i-3}
       \big(F_z(3n_d+G+i)-F_z(3n_d+i)\big)\pmod1.
$$
All the sums below use only proper divisors $f\le4X/Y$ of rough
cofactors. When $R_a$ is prime the $L$ term is zero. For specifying
dictionaries, take as record $\mathcal R$ the valuations at primes
$\le Y$ of all the queried arguments except $z$. This does not
include the full value of the start. Once the record is fixed,
each $\mathcal W_d(A;J)$ is affine in $z$ modulo one.

Write $[x]_q=\lfloor 2^q\{x\}\rfloor$. We use
$J_0=m+2b$ and two measurements.

* The corrected word consists of the $\lceil D/b\rceil$ entries
  $$
   \mathcal U_d=
       [\mathcal W_d(L;J_0)-\mathcal W_d(A;J_0)]_b .
  $$
  It reads at most $m+b$ bits in total.
* The uncorrected word is
  $$
                      \mathcal V=[\mathcal W_D(L;J_0+D)]_D .
  $$
  Equivalently one may read its consecutive blocks at the indicated
  depths, using the common absolute cutoffs given by $J=J_0+d$
  and $b$ bits at each depth, shortening the last block to $d$
  bits if needed. Indeed $\mathcal W_{d-b}(L;J_0+d-b)$ equals
  $2^b\mathcal W_d(L;J_0+d)$ modulo one whenever $d>b$. The
  terms passed over have become integral. In either formulation
  this version uses offsets through about $2m$.

For each record allow an arbitrary dictionary of at most $K$ words,
separately for each test. We say the dictionary covers a start when
it contains the measured word at that start. Probabilities below
refer to the uniform distribution on $\mathcal S$.

**Corrected test.** There is an absolute $c>0$ such that
$$
 \Pr(\mathcal U\text{ covered and }n_0\text{ not hitting})
       \ll e^{-c m^{.70}}+ K\,2^{-m+O(m^{.70}\ln m)}.            \tag{1}
$$

**Uncorrected test.** Fix $0<\delta<1/4$. Let $\mathcal T$
be the subset with a prime factor $P$ of $z$ satisfying
$$
                  X^{1-\delta}<P\le X^{1-\delta/2}.
$$
Then
$$
 \begin{aligned}
 \Pr(\mathcal T)&=\ln\frac{1-\delta/2}{1-\delta}+o(1),\\
 \Pr(n_0\in\mathcal T,\ \mathcal V\text{ covered and }n_0
            \text{ not hitting})
    &\le X^{-\delta/2+o(1)}+K X^{-1/2+\delta+o(1)} .           \tag{2}
 \end{aligned}
$$
Thus the exponent $1/2$ can be approached on sets of fixed positive
relative size depending on the desired loss.

If the covered proportion in the respective sample, normalized by
$|\mathcal S|$ in both cases, exceeds the corresponding upper bound
by $\epsilon>0$, there are $\gg\epsilon|\mathcal S|/m$ distinct
hitting times. Indeed each time can serve only $O(m)$ of the starts,
as $n_D$ is a fixed translate of $n_0$. For example a dictionary
of size $2^{(1-\eta)m}$ capturing a fixed positive fraction in (1),
for fixed $\eta>0$, would force hits. For (2) one can use size
$2^{(1/2-\eta)m}$ with $\delta<\eta$ and a fixed positive fraction
inside $\mathcal T$. For the [prescribed gaps](five-weights.md#1-test-on-the-same-two-positions)
hits at unbounded scales would imply irrationality.

## 2. The missing value and the corrected word

We recall two estimates from the sample construction. First,
$|\mathcal S|\ge X2^{-O(m^{.70})}$ by
[the sieve count](paired-deletion.md#2-the-sample-and-its-three-prime-factors).
Second, there are at most $2^{O(m^{.70})}$ records, by the
[maximum-valuation argument](paired-deletion.md#6-removing-the-contribution-from-small-primes-and-all-prime-cofactors).
Indeed all sites in all the windows are among $O(m)$ translates
of $z$, in two lists. For each prime $p\le Y$ a site of maximal
valuation $t$, the exponent $t$ and the unit digit modulo
$p^{t+1}$ fix all the valuations at $p$. There are $O(m^2p)$
choices per prime. Also the starts on which any queried site
has $R_a=1$ number at most $2^{o(m)}$, by enumerating the prime
exponents through $Y$ for that site, then summing over the sites.
Discard these starts throughout. We have exactly
$$
                    \varphi(a)=A(a)-L(a)
$$
at every nondeleted site, by $\sum_{f\mid R_a}\varphi(f)=R_a$.

Suppose $n_0$ is not hitting. For $S=\sum_{a\ge1}2^{-a}\varphi(a)$
write $t_n=8^{n-1}(8^g-1)S$. For any of the sampled $n=n_d$,
if $n,\ldots,n+H+2$ lie in the indicated scan, then
$$
                         \|t_n\|\le(14/1024)8^{-H}.
$$
Indeed the [three-step bound](five-weights.md#2-the-local-implication)
gives $\|2t_{n+i}\|\le28/1024$ for $0\le i\le H$. The nearest
integers multiply exactly by eight. The half-integer alternative at
$n$ would give a four at unit weight since $4\mid n,g$, as in the
[paired band argument](paired-band.md#1-result-for-the-actual-two-positions).

The coefficient of $\varphi(z)$ in $t_{n_d}$ is
$(2^G-1)2^{-d}$ modulo one. The lower offset is $d-3$ and the
upper offset $d-3-G$ contributes an integer whenever it lies
before the window. Truncating either window after $J$ costs
$O(X2^{-J})$ for the lengths in use. Thus
$$
 \mathcal W_d(L;J)-\mathcal W_d(A;J)
       \equiv 2^{-d}(2^G-1)\varphi(z)
                 +O(8^{-H}+X2^{-J})\pmod1.                    \tag{3}
$$
For the corrected word use $H=b$, $J=J_0$. The error is
$O(2^{-2b})$. Each measured block gives at most three possibilities
for the corresponding $b$ bits of the integer $(2^G-1)\varphi(z)$,
using cyclic adjacency of the bins. When $d<b$ this determines
the final $d$ bits with the same ambiguity. Together the blocks
therefore give at most $3^{\lceil D/b\rceil}$ possibilities for
that integer modulo $2^D$. Since $2^G-1$ is odd and $D\ge m-11$,
there are $O(3^{\lceil D/b\rceil})$ possibilities for $\varphi(z)$.

This uses the hypothesis of avoidance. In the
[adjacent-tail entropy estimate](middle-entropy.md#2-transferring-the-estimate-to-adjacent-tails)
a single recurrence difference exposes the totient directly.
Here the very same $z$ is absent at **every** depth, including
any second occurrence in an overlapping window. Differences
of the truncated sums do not put it back. It is the required
smallness of the full phases that gives (3).

Apply the [inverse-totient bound (2)](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient)
at scale comparable with $X$, with parameter $u=C_0m^{.70}$.
For large fixed $C_0$ the total exceptional count $O(X e^{-u})$
is $O(e^{-c m^{.70}}|\mathcal S|)$. Off this exception each
totient has multiplicity at most $2^{O(m^{.70}\ln m)}$.
Multiplying the count for one word by the number of records
and by $K$, dividing by $|\mathcal S|$, and using $D/b=O(m^{.70})$
proves (1).

## 3. Removing the affine correction

The prime defining $\mathcal T$ is unique when it exists since
$z<4X$ and $\delta<1/4$. For each prime $P$ in its range the
relative count of $P\mid z$ on $\mathcal S$ is $(1+o(1))/P$
uniformly. To check the longer range of primes in this assertion,
use the [Bonferroni expansion for the sample](paired-deletion.md#2-the-sample-and-its-three-prime-factors).
The progression primes are at most $2^{O(\sqrt m)}$, the sieve
primes at most $2^{O(h)}$, $h=\lfloor m^{1/5}\rfloor$.
Each prescription gains a factor $1/P$ in its main term since
$z=3n_0+\ell_0$ and $P$ is fresh. The absolute rounding error
$2^{O(h^2\ln m)}$ is negligible even compared with
$|\mathcal S|/P\ge X^{\delta/2-o(1)}$. The remaining relative
error tends to zero by the same factorial moment estimate.
Summing by Mertens' theorem proves the first part of (2).

For $n_0\in\mathcal T$ write $z=sP$. Then
$$
    X^{\delta/2}\le s\le4X^\delta,\qquad
    \varphi(z)=\varphi(s)(P-1).
$$
Take $d=D$, $H=\lceil D/3\rceil+b$, $J=J_0+D$ in (3).
Its error is $O(2^{-D-2b})$. Fix a record and write
$\mathcal W_D(A;J)=\alpha z+\alpha_0\bmod1$ on it. Set
$$
 \beta=(2^G-1)2^{-D},\qquad
 \gamma_s=s\alpha+\varphi(s)\beta .
$$
At every nonhitting start of this record with given $s$,
$$
      \mathcal W_D(L;J)
       \equiv \gamma_s P+\alpha_0-\varphi(s)\beta
                       +O(2^{-D-2b})\pmod1 .                  \tag{4}
$$
No restriction on the size or denominator of $\alpha$ will be used.

Call $s$ exceptional for this record if **some** word $\mathcal V$
has more than $R=C_1\sqrt X$ nonhitting starts with this $s$
and record. We take the absolute constant $C_1$ sufficiently large.
By (4), all their points $(P,k_P)$ for suitable integers $k_P$
satisfy
$$
          P\le4X/s,\qquad \gamma_sP-k_P\in I_s ,
          \qquad |I_s|\le C_2/X
$$
for a common real interval $I_s$ and an absolute $C_2$.
The $P$ are distinct since $s$ is fixed. Every triangle determinant
of these points is an integer of magnitude at most $8C_2/s<1$,
by subtracting $\gamma_s$ times the first coordinate from the
second. Thus all points lie on one line. Its primitive integral
direction $(q_s,a_s)$, oriented with $q_s>0$, satisfies
$$
       1\le q_s\le\frac{4X}{s(R-1)},\qquad
       |q_s\gamma_s-a_s|\le\frac{C_2}{X(R-1)} .               \tag{5}
$$
Indeed the two extremes differ by at least $R-1$ times the
primitive direction.

For two exceptional $s,s'$ in the same record the witnessing
words may be different. Eliminate $\alpha$ from (5) by multiplying
the first approximation by $s'q_{s'}$ and the second by $sq_s$.
This gives
$$
 \left\|q_s q_{s'}\big(s'\varphi(s)-s\varphi(s')\big)\beta\right\|
                   \le 8 C_2/(R-1)^2 < 2^{-D}.
$$
Since the numerator of $\beta$ is odd, the integer multiplying
it is divisible by $2^D$. But that integer has magnitude at most
$16X^2/(R-1)^2<2^D$, again by the choice of $C_1$ and $D\ge m-11$.
Thus all exceptional $s$ in this record have the same
$\varphi(s)/s$.

This ratio determines the set of prime factors of $s$. Indeed
the largest prime in the set survives in the reduced denominator
of the product of $(p-1)/p$ and is its largest prime factor.
Remove its factor and repeat. With support fixed, at most
$X^{o(1)}$ values $s\le4X^\delta$ are possible, uniformly.
There are $r=O(\ln X/\ln\ln X)$ distinct primes by comparison
with $r!$, and the sum of the exponents is $O(\ln X)$.
The count is bounded by $\binom{O(\ln X)+r}{r}=X^{o(1)}$.

Consequently all exceptional $s$ together, across $X^{o(1)}$
records, account for at most $X^{1-\delta/2+o(1)}$ starts,
since $P\le X^{1-\delta/2}$. The nonexceptional ones give
at most $4X^\delta K R$ covered nonhitting starts per record.
Dividing by $|\mathcal S|\ge X^{1-o(1)}$ proves (2).

The estimates place a cost on simultaneous avoidance for the
actual proper-divisor measurements. They do not show that either
measurement admits dictionaries below the indicated sizes.
