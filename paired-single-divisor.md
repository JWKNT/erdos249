# One deleted summand on the full progression

One set of divisor indices, fixed for the entire scale, gives a
positive proportion of rows where **just one summand** is deleted
in the four remote lists. On those rows the actual angle after
deletion is equidistributed, even after subtracting its omitted
angle. The omitted first harmonic on the same rows keeps its
unconditional asymptotic. The result holds at every start, even
for most individual slot numbers in the interior range in (4). The set is chosen
without using the phase values.

We also give a formula for the effect of the same deletion on
the entire population. It multiplies the original first harmonic
by an explicit Poisson probability, up to an error tending to
zero. The original harmonic is still unknown.

## 1. The indices and the conclusions

Take the [disjoint test](paired-disjoint.md#1-the-statistic) with
the original strict pair, signs, odd pairing and sieve through
$P=m/10$. Put $t=3n-3+j$, $H_0=3H$, $e(y)=\exp(2\pi i y)$.
Use either reference $i$ and either $K=L,m$. Define
$$
 \begin{aligned}
  T(r)&=D_K(2r)-D_m(i),\qquad
  U(r)=T(r)-D_\infty(2r)+D_\infty(i),\\
  x_{u,v,s}&=t+(2r+u)H_0+vG+s\qquad(u,v=0,1,\ 1\le s\le K).
 \end{aligned}
$$
In $T$ the coefficient of $V(x_{u,v,s})$ is
$(-1)^{u+v}2^{-s}$. Use uniform $r$ on any arithmetic progression
in $[N,2N)$ of $M\ge X^\gamma$ terms with positive $P$-smooth
step. Fix constants
$$
      0<\alpha<\beta<\gamma/2,\qquad \gamma<.8,\qquad c>0 .
$$
In particular this allows the entire interval and either parity.

Independently select primes in $\mathcal P=(X^\alpha,X^\beta]$
with probability $c/m$ each. Delete precisely the divisor indices
$$
       d=ap,\qquad p\text{ selected},\quad
       1\le a\le 2^{\sqrt m},\quad a\text{ is }P\text{-smooth}.   \tag{1}
$$
Use this same set at all arguments in the remote lists, finite
and infinite. Keep the reference intact. Write $T',U'$ for the
result. Deleting also in the reference would translate the
angles by constants independent of $r$.

Call a deleted summand at $x_{u,v,s}$ **active** if $2^s\le p$
and **inactive** otherwise. Write $A,B$ for the respective
numbers of deleted summands in the four finite remote lists,
counting all occurrences. Put
$$
       \lambda=4c\ln(\beta/\alpha),\qquad
       \lambda_1=4c(\beta-\alpha),\qquad \lambda_0=\lambda-\lambda_1,
       \qquad \delta_m=m^{-1/2}\ln m .
$$

**Theorem.** With probability tending to one over the choice of
(1), the following estimates hold simultaneously at all the
indicated parameters within the scale. Constants may depend on
the fixed parameters $\alpha,\beta,\gamma,c$.

* On every row $|U'-U|\le X^{\beta-1+o(1)}$. The joint count
  law of $(A,B)$ differs in total variation by $O(\delta_m)$ from
  independent Poisson laws of means $\lambda_1,\lambda_0$.
* On $\mathcal E=\{A=1,B=0\}$ we have
  $$
    \Pr(\mathcal E)=\lambda_1e^{-\lambda}+O(\delta_m).
  $$
  Given $\mathcal E$, the angles $T'$, $T'-U'$ and $T-T'$ each
  have circle discrepancy $O(\delta_m\ln m)$. On exactly this
  sample,
  $$
      \mathbb E(e(U')\mid\mathcal E)=
        \begin{cases}
         \exp(-1/(8\ln 2))+o(1)&K=L,\\
         1+o(1)&K=m .
        \end{cases}                                           \tag{2}
  $$
  For example the proportion with just one active deletion and
  no other deletion can be made arbitrarily close to $.4/e$
  on the full interval, by taking $\lambda=1$ and $\alpha,\beta$
  close to $.4$.
* On the whole progression, for $1\le |k|\le m$, $|l|,|b|\le X$
  integral and $\xi$ real, set $W=e(lT+bU+\xi r)$. Then
  $$
      \mathbb E W e(kT')= e^{-\lambda_1}\mathbb E W e(kT)
                              +O(\delta_m).                    \tag{3}
  $$
  Taking $l=0$, $b=-k$ tests the ordinary comparison against
  the omitted phase. One can replace $U$ on the left in that test
  by $U'$ within the error.

Here and below the claims about the choice of (1) are for fixed
$\alpha,\beta,\gamma,c$. In particular some **single deterministic
set** of indices works for every allowed start, pair, step, length,
reference and progression at each sufficiently large scale.

**Locating the one deletion.** Fix $u,v$ and let $\mathcal E_s$
specify $\mathcal E$ with the deletion at $x_{u,v,s}$. For every
fixed $0<\eta<\alpha/2$, among the integers
$\eta m\le s\le(\alpha-\eta)m$, all but $o(m)$ satisfy
$$
 \begin{aligned}
   \Pr(\mathcal E_s)&=(c\ln(\beta/\alpha)e^{-\lambda}+o(1))/m,\\
   \mathbb E(e(T')\mid\mathcal E_s),\
   \mathbb E(e(T'-U')\mid\mathcal E_s)&=o(1).
 \end{aligned}                                                \tag{4}
$$
Formula (2) holds on these individual samples too. The exceptional
slots can depend on the particular comparison and progression.

## 2. Possible deletions before sampling

Call the full part of $x=x_{u,v,s}$ supported on primes through
$P$ its small part $a(x)$. If $p\in\mathcal P$ divides $x$, there
is precisely one potential term in (1) with this $p$ if
$a(x)\le 2^{\sqrt m}$, and none otherwise. In fact the sieve
requires the entire small part in $d$, and $a(x)p<x$ for large
$X$. The term is
$$
     \theta_{x,p}=(-1)^{u+v}2^{-s}\varphi(a(x))(p-1)
$$
in the angle. This argument allows $p^2\mid x$. The bound for
$U'-U$ follows by geometric summation through slot $2m$ using
$d\le X^{\beta+o(1)}$ and at most $O_\alpha(1)$ possible terms
per slot. The rest costs $O(X2^{-2m})$ using $V(x)\le x$.

Write $r=r_0+qj$ for $0\le j<M$ and $D=2H_0q$. The four families
of inputs have slope $D$. The mean number of inputs with small
part exceeding $2^{\sqrt m}$ is $O(\sqrt m\ln m)$. Indeed, for
each prime $\ell\le P$, sum $\ln\ell$ for each power $\ell^k$
dividing an input. For $k\le v_\ell(D)$ each list contributes at
most $m/\ell^k+1$ such inputs. The total cost is
$O(m\ln m+\ln D)$ by the prime harmonic estimate. For higher
powers the probability at a fixed slot is at most
$\ell^{v_\ell(D)-k}+1/M$. Sum through powers at most $4X$ to
get $O(m\ln m)$ more in expectation. This proves the assertion.

Omit for now all primes dividing a nonzero difference between two
distinct remote slots among the $4K$ inputs. The differences are
nonzero by disjointness and the omitted primes in $\mathcal P$
number $O_\alpha(m^2)$. The proportion of rows with any such hit
is $O_\alpha(m^3(X^{-\alpha}+1/M))$ since $\mathcal P$ misses
the factors of $D$. Ignoring this event permits treating the
different possible hits on a row as different primes. To exclude second occurrences in the finite reference as well,
one may also omit primes dividing any reference input. There are
$O_\alpha(m)$ of these, giving the same negligible cost.

For a bounded complex weight $f(x,p)$ of modulus at most one
depending on the slot, $p$ and $a(x)$ only, put
$$
   S_f(r)=\sum_{x:a(x)\le2^{\sqrt m}}
              \sum_{\substack{p\in\mathcal P\\p\mid x}} f(x,p),
 \qquad
   J_f(r)=\sum_{x:a(x)\le2^{\sqrt m}}\sum_{p\in\mathcal P}
                                      \frac{f(x,p)}p .
$$
Sums here range over the $4K$ slots. We claim
$$
                      \mathbb E_r |S_f-J_f|^2\ll m.            \tag{5}
$$
In the square, condition separately for each pair of slots on
their two small parts. The conditions $a(x)=a,a(x')=a'$ use
at most $X^{o(1)}$ residue classes modulo an integer at most
$X^{o(1)}$ supported on primes through $P$. In fact divisibility
by each $\ell\le P$ is already fixed since $\ell\mid D$, and
when it holds the specified exact valuations are decided modulo
$a\operatorname{rad}(a)a'\operatorname{rad}(a')$. The number
of pairs $a,a'$ under the cutoff is also $X^{o(1)}$.

For distinct $p,p'$ the centered indicators of $p\mid x,p'\mid x'$
have zero product mean in the complete residue model by CRT.
For $p=p'$ and different slots the covariance is $-1/p^2$
outside the omitted primes. For identical slots it is at most
$1/p$. The sum of absolute contributions from the latter two
cases is $O(m)$ by the reciprocal prime sum. Rounding these
counts costs at most $X^{2\beta+o(1)}/M=o(1)$ in total. The
omitted primes cost $o(1)$ even on using $O(m)$ as the trivial
bound for both sums on their exceptional rows. This proves (5).

## 3. Counts and angles

Write $N_1,N_0$ for the counts of possible active and inactive
deletions. By (5), the small-part estimate and the prime number
theorem with partial summation,
$$
 \mathbb E_r|N_j-m\lambda_j/c|\ll m\delta_m\qquad (j=0,1).      \tag{6}
$$
Indeed the main term for both together is
$4K\sum_{p\in\mathcal P}1/p=4m\ln(\beta/\alpha)+O(\ln m)$,
and for active terms alone it is
$$
   4\sum_{p\in\mathcal P}\frac{\lfloor\log_2 p\rfloor}{p}
                       =4m(\beta-\alpha)+O(1).
$$

Uniformly for $1\le |k|\le m$ and arbitrary fixed complex
coefficients $z_{u,v,s}$ with modulus at most one we also have
$$
  \mathbb E_r\left|\sum_{x,p\ {\rm active\ possible}}
                   z_{u,v,s} e(k\theta_{x,p})\right|
                  \ll m\delta_m .                              \tag{7}
$$
Apply (5) with these weights and the active restriction.
Slots with $s\le 3\sqrt m$ cost $O(\sqrt m)$ in the model.
Primes with $2^s\le p\le 2^{s+\sqrt m}$ cost $O(m^{-1/2})$
per slot in reciprocal mass by the prime number theorem, since
$\ln p\gg m$. Elsewhere, after reducing the linear phase in $p$,
the denominator $Q$ satisfies
$$
               2^{\sqrt m}\le Q\le p2^{-\sqrt m}.
$$
Indeed $|k|\varphi(a)\le m2^{\sqrt m}$. The
[Vaughan bound for a rational linear phase](https://encyclopediaofmath.org/wiki/Vaughan_identity)
$$
   \left|\sum_{n\le y}\Lambda(n)e(un/Q)\right|
      \ll (y/\sqrt Q+y^{4/5}+\sqrt{yQ})\ln^4(2y),
                       \qquad (u,Q)=1
$$
and partial summation now give $O(m^{-10})$ per slot. Here
$\Lambda$ is the von Mangoldt function. Prime powers cost
$O(y^{1/2}\ln^2 y)$, and one can sum over $O(m)$ dyadic pieces,
using the bound on prefixes at their endpoints. This proves (7).

For the inactive terms,
$$
  \mathbb E_r\sum_{x,p\ {\rm inactive\ possible}}
                        |e(k\theta_{x,p})-1|\ll m\delta_m .     \tag{8}
$$
Indeed $2^{s-2\sqrt m}\le p<2^s$ costs $O(\sqrt m)$ in
expectation by the same reciprocal sum and divisibility count.
Every smaller $p$ gives $|\theta_{x,p}|\le2^{-\sqrt m}$.

## 4. A single set simultaneously for the scale

First average over the prime selections with $r$ fixed, writing
$\mathbb E_*$ for this operation and $\pi=c/m$. Outside the
collision rows, $A,B$ are independent binomials with counts
$N_1,N_0$ and success probability $\pi$. Their joint law has
mean total variation distance $O(\delta_m)$ from the claimed
Poisson law by (6). Indeed replacing independent Bernoulli laws
by Poisson laws of parameter $\pi$ costs $O(m\pi^2)$, and changing
a Poisson mean costs at most its absolute change by coupling.
This estimate allows multiplication of any count event by an
arbitrary fixed weight $W(r)$ of modulus at most one before
averaging over rows.

For the exponential tests, independence gives
$$
  \mathbb E_* e(k(T'-T))=
        \prod_{x,p\ {\rm possible}}\big(1+\pi(e(-k\theta_{x,p})-1)\big).
$$
Expanding the logarithm at one costs $O(m\pi^2)$ in total.
By (6)–(8) the resulting exponent differs in mean absolute
value from $-\lambda_1$ by $O(\delta_m)$. The exponents are
bounded, proving (3) after averaging over the masks.
On $\mathcal E$ the formula instead is
$$
  \mathbb E_* \mathbf1_{\mathcal E} e(k(T'-T))
       =\pi(1-\pi)^{N_1+N_0-1}
             \sum_{x,p\ {\rm active\ possible}} e(-k\theta_{x,p}) .
$$
Its mean absolute value is $O(\delta_m)$ by (7), also with any
one fixed coefficient $z_{u,v,s}$ on the selected slot. Thus
one may multiply by an arbitrary fixed unit weight in $r$.

To get simultaneous assertions, changing one prime selection
affects at most $4m(1/p+1/M)$ of the rows in proportion. For a
mean of any of the preceding tests the sum of squared change
bounds is
$$
               O\left(m^2\sum_{p\in\mathcal P}(1/p+1/M)^2\right)
                        \le X^{-\alpha+o(1)} .
$$
The bounded differences inequality therefore gives failure
probability $\le 2\exp(-X^{\alpha-o(1)})$ for an $m^{-10}$
deviation of either the real or imaginary part. Use all individual
count pairs, of which there are $O(m^2)$ since each slot has
$O_\alpha(1)$ prime hits. Use all the weights in (3), with an
$X^{-3}$ mesh in $\xi$ modulo one, and also the same weights
multiplied by any slot coefficients on an $m^{-10}$ mesh of
the unit disk in the one-deletion tests. Include the analogous
tests without the exponential of $T'-T$. The total number of
choices, including all progression and comparison data, is at
most $\exp(O(m\ln m))$. Interpolation on these meshes costs
$O(m^{-10})$. This proves the joint count assertion and (3)
for a common mask, as well as the one-deletion Fourier bounds.
Erdős–Turán through $m$ on $\mathcal E$ gives the stated
discrepancies, using the uniform omitted error for $T'-U'$.
For (2) the count-event estimate with weight $e(U)$ and the
[unconditional omitted law](paired-poisson.md#1-statements)
give the conclusion at $L$. At $m$ the omitted angles tend to
zero uniformly by the [size bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).

Finally, in the range of (4) all candidates are active. With
arbitrary coefficients $|z_s|\le1$ on the indicated slots of
the specified translate, (5) and the small-part estimate give
$$
 \mathbb E_r\left|\sum_s z_s
       \bigg(\sum_{p\ {\rm possible\ at}\ x_{u,v,s}}1
                         -\ln(\beta/\alpha)\bigg)\right|
                          \ll m\delta_m .
$$
In the one-deletion formula without the exponential the prefactor
can be replaced by $\pi e^{-\lambda}$ at a total cost $O(\delta_m)$
by (6) and the uniform $O(m)$ bound on the sum. Thus for
$W=1,e(U)$ the sum over $s$ of
$$
       \left|\mathbb E_r W\mathbf1_{\mathcal E_s}
           -\pi e^{-\lambda}\ln(\beta/\alpha)\mathbb E_r W\right|
$$
is $O(\delta_m)$ by optimizing the coefficients. The same
argument with (7) gives a sum of absolute values $O(\delta_m)$
for the unnormalized actual and actual-minus-omitted first
harmonics. Hence all the individual errors are
$O(\sqrt{\delta_m}/m)$ outside $O(m\sqrt{\delta_m})$ slots.
This proves (4). At no point do these tests control the joint
phase obtained by restoring the deleted term with coefficient one.

## 5. Conditioning on information from the intact lists

Fix $0<\epsilon<\alpha$. Before the prime choices, prescribe
for each discrete comparison and progression a function $Z(r)$
common to all real $\xi$, taking at most $X^{\alpha-\epsilon}$
values. It can use the complete lists, their infinite tails and
the parameter $r$. For example, choose the first
$\lfloor(\alpha-\epsilon)m/2\rfloor-1$ binary digits of each of
$\{T\},\{U\}$. One can instead retain that many arbitrarily
specified bits per angle. The same conclusion works for a family
of at most $\exp(X^{\alpha-\epsilon})$ such functions prescribed
before sampling, with the family bound applied across all real
$\xi$ together.

The conclusion on $\mathcal E$ about each of $T',T'-U',T-T'$
holds with **mean conditional discrepancy**
$$
 \sum_z\Pr(Z=z\mid\mathcal E)\sup_J
     \big|\Pr(F\bmod1\in J\mid \mathcal E,Z=z)-|J|\big|
                 \ll\delta_m\ln m ,
$$
where $J$ ranges over circle intervals and $F$ is the indicated
angle. The law of $Z$ given $\mathcal E$ differs from the original
law of $Z$ by $O(\delta_m)$ in total variation. The same estimates
apply after any rotation determined by $Z$. In (3) one may also
multiply $W$ on both sides by an arbitrary function of $Z$ of
modulus at most one.

In fact all the mean bounds before concentration in Section 4
permit such a weight. For concentration add a mesh of resolution
$m^{-10}$ in the unit disk at each possible value of $Z$.
The logarithm of the additional cost is $O(X^{\alpha-\epsilon}\ln m)$,
absorbed by the exponent $X^{\alpha-o(1)}$. Choosing the phases
of the weights separately on each fiber gives the sum of the
absolute Fourier estimates over the fibers. Apply Erdős–Turán
on each fiber and sum with its mass for the conditional
discrepancy. The count event alone with the same weights gives
the total variation assertion. This proof conditions on the
intact data, without assuming any distribution for $T-U$.

## 6. Finite check

Run [the integer check](experiments/paired_single_divisor.py) with
`python3 -B experiments/paired_single_divisor.py`. It uses the
strict pair from the [disjoint calculation](paired-disjoint.md#6-a-finite-comparison-on-518-disjoint-intervals),
$X=2^{22}$, $H=140$, $P=7$, $N=128$ and the same 60 divisor
indices at all 96 starts. The selected primes are $163,347,373$.
The program enumerates proper divisors on 66,801 distinct inputs.
It includes repeated primes, prime squares and coincidences
between remote and reference hits. Only remote terms are deleted.

Each row of the table pools 12,288 comparisons per reference.
The last two columns bound the magnitude of the first harmonic
of $T'-U'$ on $\mathcal E$.

| $K$ | count on $\mathcal E$ | maximum $\lvert U'-U\rvert$ at most | $i=0$ | $i=1$ |
|---|---:|---:|---:|---:|
| 16 | 1,897 | .05646 | .019005 | .031191 |
| 23 | 1,572 | .000442 | .016801 | .036624 |

The bounds include the infinite remainder after slot 64 and
rounding in the trigonometric evaluations. This reduced sample
tests the arithmetic. Its progression length is too short for
the asymptotic hypotheses.
