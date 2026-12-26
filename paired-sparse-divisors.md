# Sparse changes of divisor indices with uniformly small omitted tails

One common set of divisors works for the entire scale. The set
affects a bounded mean number of slots if the target is any fixed
positive upper bound for the actual first harmonic. Its omitted
contribution is then uniformly smaller than a fixed negative power
of $X$. Both the projection onto this set and the complementary,
nearly complete lists have cancellation. The intact lists could
still have large bias through dependence of the two pieces.

## 1. A selection for the entire scale

Use the [original disjoint lists](paired-disjoint.md#1-the-statistic),
keeping the odd pairing and both signs. Write $B=\ln m$, $t=3n-3+j$,
$h=6H$ and $e(x)=\exp(2\pi i x)$. Introduce the prime products
$$
 \mathcal D=\{pq:X^{.17}<p\le X^{.18},\ X^{.19}<q\le X^{.20}\},
 \qquad \lambda=\ln(.18/.17)\ln(.20/.19).
$$
Fix $1\le A\le B^2$, allowed to depend on $X$, and take
$$
 \begin{aligned}
 H_A&=\min\{B,\sqrt{A\ln(2A)}\},\\
 R&=\left\lceil\min\left\{\frac B{\ln(2B)},
                       \sqrt{\frac A{\ln(2A)}}\right\}\right\rceil,
 \qquad D=\lfloor c_0m/R\rfloor
 \end{aligned}
$$
with $c_0>0$ a sufficiently small absolute constant. Thus
$R\ln(2R)\asymp H_A$, $A/R\gg H_A$ and $D/(m/B)\to\infty$.

1. Select each $w\in\mathcal D$ independently with probability
   $\theta=A/m$.
2. For every integer $d$ in the interval
   $$
       \mathcal I=[X2^{-1.60D},\,4X2^{-.75D}]
   $$
   divisible by a selected product, color $d$ red with independent
   probability $1/2$. Color all remaining integers blue.

These are colors of the **divisor index**. Every occurrence uses the
same color, regardless of gap, step, start, side or slot. Split
$$
     V(x)=\sum_{\substack{d\mid x,\ 1<d<x\\(x/d,\Pi)=1}}\varphi(d)
         =V_R(x)+V_B(x)
$$
accordingly. For $C=R,B$ use superscripts on the corresponding $D$
lists and put, for $K=L$ or $m$ and $i=0,1$,
$$
 F_C(r)=D_K^C(2r)-D_m^C(i),\qquad
 U_C(r)=F_C(r)-D_\infty^C(2r)+D_\infty^C(i).
$$
Write $F,U$ for their respective sums over both colors. Let
$\mathcal R$ be any arithmetic progression in $[N,2N)$ with positive
$P$-smooth step and $M\ge X^{.78}$ members. This includes the full
interval and either parity. All means below are over $\mathcal R$.

**Theorem.** For this choice of $A$, with probability tending to one, the following hold
simultaneously for all allowed gaps, steps, starts, progressions,
references and both truncations. There are absolute $c,C_1,\delta>0$.

* The mean number of the $4K$ remote arguments with a red term is
  at most $(4\lambda+o(1))A$. Every $d$ outside $\mathcal I$ is
  retained in blue. In particular the red fraction of indices
  through $40X/m$ is at most $2^{-.7D}$.
* Uniformly at **every row**, $|U_R|\le 2^{-.7D}$. The blue omitted
  first harmonic therefore has the original mean, up to $o(1)$,
  namely $\exp(-1/(8\ln2))$ for $K=L$ and $1$ for $K=m$.
* For either color, all integers $1\le |a|\le 2^{D/20}$,
  $|b|,|l|\le X$, and all real $\xi$,
  $$
      \left|\mathbb E_r e(aF_C+bF+lU+\xi r)\right|
         \le \min\{1-\delta,\ C_1\exp(-cH_A)\}.                   \tag{1}
  $$
  One can further add any real linear combination of at most
  $M/m^2$ indicators of the form
  $$
   \mathbf1_{d\mid x,\ (x/d,\Pi)=1},\qquad
   x=t+hr+u\,3H+vG+k,\quad
   u,v\in\{0,1\},\quad 1\le k\le m,\quad 1\le d\le4X .
  $$
  Both the indices and the coefficients can be chosen after seeing
  the colors, separately for each test. In particular one may use
  all these indicators for $d\le M/(4m^3)$.

For $A=1$ the first selection probability is $1/m$. A sufficiently
large fixed $A$ makes the right side of (1) smaller than any prescribed
positive constant with $D\gg_A m$. For $A\to\infty$ the two actual
phases are separately equidistributed. At $A=B^2$ the bound is
$O(m^{-c})$. The frequency $aF_C+bF$ allows **different** coefficients
on the two colors. The missing diagonal, where the coefficients
coincide, includes the intact first harmonic.

## 2. Sizes, spans and the omitted tails

The selected reciprocal mass has expectation
$\theta\lambda_X$ where $\lambda_X=\sum_{w\in\mathcal D}1/w
=\lambda+o(1)$ by the prime reciprocal sum. Its variance is
$O(\theta X^{-.36})$, so the mass is $(\lambda+o(1))\theta$ with
probability tending to one. Since each product is coprime to the
combined step, for each slot the fraction of rows with any selected
product dividing its argument is at most
$$
            \sum_{w\ \mathrm{selected}}(1/w+O(1/M))
                         \le(\lambda+o(1))\theta .
$$
This proves the mean slot bound. It also bounds the mean number of
**selected product occurrences** per slot, with multiplicities.

All arguments through slot $2m$ are below $4X$. The
[divisor count](paired-sieve-span.md#4-the-actual-phase) gives
$\tau(x)\le2^{O(m/B)}=2^{o(D)}$ there, whereas every red summand
has $\varphi(d)\le4X2^{-.75D}$. Since $X2^{-L}\le
2m\exp(\sqrt B/4)$, geometric summation gives the asserted red bound
for both remote and reference tails. The part after slot $2m$
costs $O(X2^{-2m})$ by $V(x)\le x$. The red fraction through $40X/m$
follows directly from the upper endpoint of $\mathcal I$. For blue
use $U_B=U-U_R$, the [omitted prime law](paired-poisson.md#1-statements)
and the [length-$m$ tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).

We will also use the lower endpoint of $\mathcal I$. On either
side of the gap the span of **all** remote and reference arguments
through $2m$ is $O(hN+m)=X^{.8+.1/\ln2+o(1)}$. Taking $c_0$ small
makes this less than every $d\in\mathcal I$. The arguments are
[distinct](paired-disjoint.md#2-disjointness-and-exact-cancellation),
also through $2m$ by the prime exclusion through $3m$. Thus any such
$d$ divides at most one argument on each side, hence at most two
arguments altogether. Moreover, at most $X^{o(1)}$ remote rows have
any such $d$ dividing two arguments in their own row. Indeed the
$O(m^2)$ nonzero differences are independent of $r$, each has
$X^{o(1)}$ divisors, and for the given difference and $d$ at most
one row is possible. We may ignore these rows in lower bounds for
the number of useful rows.

## 3. Marking individual totients

Fix a nonzero harmonic $a$ as in (1). Take
$$
 m-2D\le k\le m-D,\quad z_k=t+hr+k,\quad
 Q_k=[2^{.75(m-k)},2^{.80(m-k)}],\quad Y=2^{5D}.
$$
All these slots lie inside $[1,L]$. All primes in $Q_k$ exceed $p_*$
and are below $Y<X^{.17}$. Let $J_k$ be the indicator that exactly
one prime $u\in Q_k$ divides $z_k$ and that
$$
      \left\|\frac{a\,2^{-k}t}{u}
         \prod_{\substack{l\le Y,\ l\mid z_k\\l\notin Q_k}}
                                      (1-1/l)\right\|\ge2\eta,   \tag{2}
$$
where $l$ runs over primes, $\|\cdot\|$ denotes distance to an
integer and $\eta>0$ is a small fixed constant. Put
$W_k=\sum_{w\in\mathcal D}\mathbf1_{w\mid z_k}$, which is $O(1)$
by the prime sizes. We will prove that for some $\kappa>0$, outside
a proportion
$$
             O\big(\exp(-c_2 R\ln(2R))+1/D\big)                 \tag{3}
$$
of rows there are at least $\kappa D$ slots with $W_kJ_k>0$.
The constant in the exponential can be made large by decreasing
$c_0$, so the exceptional proportion can always be kept below
$1/4$, even for bounded $R$.

Discard rows with $u^2\mid z_k$ for any $u\in Q_k$ over these slots.
The cost in proportion is $O(D(2^{-.75D}+2^{1.60D}/M))$
by divisibility counting. At every remaining slot with $W_kJ_k>0$,
mark
$$
                   d_k=z_k/u\in\mathcal I
$$
and designate one product $w\in\mathcal D$ dividing $z_k$, for
instance the smallest. Then $w\mid d_k$, and $\varphi(d_k)$ occurs
in $V(z_k)$ since $u>P$. The expression inside the norm in (2)
differs from $a2^{-k}\varphi(d_k)$ by
$$
           O\big(2^{2.05D}((hN+m)/X+m/Y)\big)=o(1).
$$
Indeed $u$ no longer divides $d_k$ and the omitted primes above
$Y$ change the totient ratio by at most $O(m/Y)$. Thus
$\|a2^{-k}\varphi(d_k)\|\ge\eta$.

We can require the designated products within a row to be distinct.
Any $w$ dividing two of these arguments divides a positive difference
at most $D$, impossible since $w>X^{.36}$. The marked divisor indices
are distinct within a row by Section 2.

## 4. Counting the marks

For one or two distinct slots use a model independent over primes.
At primes dividing $h$ the data are fixed. For every other prime
through $Y$ or in the two product bands take one independent uniform
residue for $r$. The $P$-smooth progression step is coprime to
every variable prime.

Let $\mu_k$ be the model mean of $J_k$. We have $\mu_k\gg1$ uniformly.
Condition on the primes through $Y$ outside $Q_k$. By the prime
reciprocal sum, the chance that exactly one prime in $Q_k$ divides
$z_k$ is bounded below, and given this event its weights are
proportional to $1/(u-1)$. The expression in (2) is now $\pm T/u$,
where
$$
       2^{m-k}/(C D)\le T\le C2^{1.05(m-k)}
$$
by Mertens' product theorem. On a dyadic piece $[V,2V)$ of $Q_k$,
put $Z=T/V$, so that $V^{.15}\le Z\le V^{.5}$ for large scales.
The primes with $\|T/u\|<2\eta$ are in $O(Z)$ intervals of length
at most $C'\eta V/Z$ by the derivative bound. Enlarge each to this
length. The [elementary sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square)
gives $O(\eta V/\ln V)$ primes in all these intervals, using sieve
level the length to the power $1/6$ and $\ln(\eta V/Z)\gg\ln V$.
Only the length enters the multiples count. Summing $1/(u-1)$ over
these primes and all dyadic pieces gives $O(\eta)$, less than half
the full weight for small enough $\eta$. This is the
[interior prime argument](paired-interior.md#3-the-phase-on-the-chosen-slots)
applied to one marked divisor.

Hits at two distinct slots at the same variable prime are mutually
exclusive since $0<|k-k'|\le D<P$. For the primes through $Y$ the
total variation distance of the joint model from independent one-slot
models is $O(\sum_{l>P}l^{-2})=O(1/P)$, by comparison at each prime.
The larger bands are independent of these data, and their model means
of $W_k,W_kW_{k'}$ are respectively $\lambda_X$ and
$\lambda_X^2+O(X^{-.17})$. Indeed only product pairs sharing a prime
must be removed from the independent sum, at cost
$O(\sum_{l>X^{.17}}l^{-2})$.

To transfer these estimates group the variable primes through $Y$
into
$$
               Y^{2^{-j-1}}<l\le Y^{2^{-j}},\qquad j\ge0.
$$
As in the [finite prime model](paired-interior.md#2-the-finite-prime-model),
the expected number of hits at the one or two slots in a group is
$O(1)$. Represent a hit of state $v$ at one prime by the point mass
$\delta_0+(\delta_v-\delta_0)$ and a miss by $\delta_0$.
Expand the tensor product in group $j$ through
$R_j=\lceil C_2(R+j)\rceil$ differences. The increase in the cutoff
with $j$ permits even a bounded $R$.

With $b$ hits in the group the error in total absolute mass is at most
$$
          E_j=3^{R_j+1}\binom b{R_j+1}.
$$
For $b>R_j$ add one for the exact mass and sum $2^i\binom bi$ through
$R_j$, using $\binom bi\le\binom b{R_j+1}\binom{R_j+1}i$. The joint
error is bounded by $\prod_j(1+E_j)-1$. Independent primes give
$\mathbb E E_j\le(C/(R_j+1))^{R_j+1}$. Thus for any prescribed
constant $C_3$ we can take $C_2$ large enough that the model
expectation of the joint error is at most
$\epsilon_R=\exp(-C_3 R\ln(2R))$.

Test the truncated tensor on $J_k$ or $J_kJ_{k'}$. This expression
and the joint error bound both expand into residue prescriptions
with sum of absolute coefficients at most
$$
  \prod_j(1+100Y^{2^{-j}})^{R_j+1}
          \le\exp(O(C_2(RD+R\ln m+(\ln m)^2)))\le X^{.005}.
$$
The product is over the $O(\ln m)$ nonempty groups, with $c_0$
chosen after $C_2$. Including $W_k$ or $W_kW_{k'}$ costs at most
a factor $X^{.76}$. Each prescription has progression frequency
within $1/M$ of its model frequency by the Chinese remainder theorem.
Inconsistent prescriptions have frequency zero in both. This also
transfers the error majorant multiplied by the nonnegative $W$
factors, whose bounded means factor out in the model. Since
$X^{.765}/M\le X^{-.015}$, this proves
$$
 \begin{aligned}
  \mathbb E_r W_kJ_k&=\lambda_X\mu_k+O(\epsilon_R),\\
  \mathbb E_r W_kJ_kW_{k'}J_{k'}&=\lambda_X^2\mu_k\mu_{k'}
                                +O(\epsilon_R+1/P)\quad(k\ne k').
 \end{aligned}
$$
The sum of $W_kJ_k$ therefore has mean $\gg D$ and variance
$O(D+D^2(\epsilon_R+1/P))$, using the pointwise bound on $W_k$.
Chebyshev's inequality gives (3), with the asserted small exceptional
fraction by taking $C_3$ sufficiently large.

## 5. Choosing the products simultaneously

Call a row good for the current test and harmonic if it has at
least $\kappa D$ marks and avoids the two discarded events in
Sections 2 and 3. These rows comprise at least half the progression,
and the exceptional proportion is $O(\exp(-c_4H_A))$ since
$1/D\ll(\ln m)/m$ and $H_A\le\ln m$.

Set $\gamma=\cos(\pi\eta)<1$. At a good row let $n_r$ be the
number of its designated products selected at the first stage.
Use the quantity
$$
         Z_0=\mathbb E_r
           \big(\mathbf1_{\rm bad}+\mathbf1_{\rm good}\gamma^{n_r}\big).
$$
For a good row, distinctness of the products gives
$\mathbb E\gamma^{n_r}\le(1-\theta(1-\gamma))^{\kappa D}$.
Since $\theta D\gg A/R\gg H_A$, the mean of $Z_0$ is both
$O(\exp(-c_5H_A))$ and at most $1-3\delta$ for some absolute
$\delta>0$, including when $A$ is bounded.

Changing the status of one product changes $Z_0$ by $O(m/w)$ by
counting rows where it divides any of the slots. The sum of squared
bounds is $O(m^2 X^{-.36})$. The bounded differences inequality gives
$$
                    \Pr(|Z_0-\mathbb E Z_0|>X^{-.001})
                              \le\exp(-X^{.355}).
$$
There are polynomially many gap, step, start, progression, truncation
and harmonic choices, so a union bound works. Fix a first selection
satisfying these conclusions and the mass estimate of Section 2.

## 6. Coloring the marked divisors

Temporarily omit the reference in $F_C$ since it multiplies the mean
by a number of modulus one independent of $r$. For each fixed test
and harmonic, let $\mathcal T$ be the union, over good rows, of the
indices $d_k$ marked at slots whose designated product was selected.
All are eligible for the second stage. The count with multiplicities
in Section 2 gives
$$
                   |\mathcal T|\le\sum_{\rm good} n_r\ll A M .
$$
Condition on every second-stage color outside $\mathcal T$.
At a good row each of its $n_r$ marked indices occurs exactly once
in its lists, by the exclusions of Section 2. Its independent fair
color contributes a factor of modulus
$$
           \left|\frac{1+e(\pm a2^{-k}\varphi(d_k))}{2}\right|
                         \le\gamma
$$
to the expected exponential. Other indices give factors of modulus
at most one by additivity of the original divisor list. Thus for
any fixed deterministic $|f(r)|\le1$ the conditional mean of
$$
                 Z=\mathbb E_r f(r)e(aD_K^C(2r))
$$
has modulus at most $Z_0$. A marked color may affect another row,
but by the span bound it affects at most two rows. Flipping it
changes $Z$ by at most $4/M$. The bounded differences inequality
on real and imaginary parts therefore gives
$$
          \Pr\{|Z|> Z_0+m^{-.1}\}
               \le 4\exp(-c_6 M m^{-.2}/A)
$$
conditionally and hence also after removing the conditioning.

Use $f$ given by the remaining terms of (1) and by the allowed
indicator phases. The full $F,U$ do not depend on the colors.
Discretize each indicator coefficient and $\xi$ modulo one at
mesh $X^{-2}$. This changes $Z$ by $O((M+N)X^{-2})$. The number
of choices, allowing arbitrary subsets of at most $M/m^2$ of the
$O(mX)$ indicators, is $\exp(O(M/m))$ including the polynomially
many extra parameters. For each $M$ this is absorbed by the last
probability estimate since $A\le B^2$. Summing over all $M$ still
costs $o(1)$ in probability. Restoring the reference proves (1),
decreasing $c,\delta$ if necessary.

For example, (1) allows deleting from the blue actual lists all
terms with $d\le M/(4m^3)$ by choosing the indicator coefficients.
It also allows either actual phase to be compared to any fixed
harmonic of the full omitted sum. Under rationality the
[exact cancellation identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
would still permit these estimates, because it would impose
$F_B-U_B\equiv -(F_R-U_R)\pmod 1$, a constraint on the missing
diagonal.
