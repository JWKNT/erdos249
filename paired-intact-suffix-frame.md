# Joint harmonics on selected sites of the actual suffix

At every physical start we select $\lfloor s/40\rfloor$
individual inputs of the last $s$ slots. On a common set
of rows of probability $1-2^{-\Omega(s)}$, **all Fourier
words** on these inputs up to order $2^{.0008s}$ satisfy
Bessel's inequality with constant $1+o(1)$. The tests
can use real twists, the prime record at all sites except
one prime at each selected input, and changes to every
unselected coefficient.

For the original, unchanged trial this gives a signed
lower bound by a sum of squared responses to changes in
the suffix. The responses include tests of the actual
complementary prefix. The lower bound can still vanish.

## 1. Statement

Use [Suffix Spectrum §1](paired-intact-suffix-spectrum.md).
Thus $m=1+\lfloor\log_2 X\rfloor$, $\ln m=o(s)$,
$s\le10^{-4}\sqrt m$, $P=m/10$, $\Pi=\prod_{q\le P}q$
over primes, and the original step is $h=2p_*\Pi$
at a legal prime $p_*$. Write $H=2h$, $N=\lfloor X^{.8}\rfloor$,
$L=\lfloor\log_2(X/(m\exp(\sqrt{\ln m}/4)))\rfloor$,
$e(u)=\exp(2\pi\mathrm i u)$,
$$
   V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
 \qquad
   D_j(y)=\Delta_h\Delta_G\sum_{l=1}^j2^{-l}V(y+l)
$$
with $\Delta_a f(y)=f(y+a)-f(y)$. At a fixed original
start $t$ take all $N\le r<2N$ uniformly. Use the sites
$$
  n_i=t+Hr+v_i+j_i,\quad v_i\in\{0,h,G,h+G\},
 \qquad m-s\le j_i\le L,\qquad x_i=2^{-j_i}V(n_i).
$$
The same assertions through §4 apply on extending these
sites through $m+s$. Alternatively fix the original row,
vary $t$ uniformly over a consecutive scan of length
$\asymp X$ and include also the four reference columns
through depth $m$. Write $z$ for the varying integer,
$r$ or $t$ respectively. All sites are distinct by
[Disjoint §2](paired-disjoint.md). More generally in
either version we only need at most $20s$ distinct
translates of the same affine variable in $[X,5X]$,
all at depths between $m-s$ and $m+s$, with at least
$.4s$ sites at depths $\le m-s+s/10$, called early here.

### The observed record

Set $Y=2^{3s}$. The full report gives all divisibilities
at these sites through $Y$. At a prime $q$ coprime to
the stride of the affine inputs, this is one hit residue
of $z\bmod q$ or a null state, merging coincidences.
At stride primes use their deterministic states.
From the primes in $[2^{.52s},2^{.60s})$ remove
those dividing the stride or any site difference,
leaving $\mathcal D$. Each prime of $\mathcal D$ can hit
at most one site. Put
$$
                     J=\lfloor s/40\rfloor .
$$
Select the first $J$ early sites with exactly one hit
in $\mathcal D$, in a fixed order of the sites.
Our common event $\mathcal G$ requires enough such sites
and imposes the caps of §2. On it give the ordered list
$S$ of selected sites and the complete report **except**
the identities of these $J$ primes. Equivalently keep
all other hits and the list $S$. Denote this record
by $\mathcal R$.

### The inequality

For each word $u\in\mathbb Z^J$ with $\max |u_i|\le2^{.0008s}$
put
$$
   T_u(z)=\sum_{i=1}^J u_i x_{S_i}
             +\sum_{i\notin S}\mu_{u,i}(\mathcal R)x_i
             +\theta_u(\mathcal R) z .
$$
Allow arbitrary real $\theta_u$, arbitrary real
$|\mu_{u,i}|\le2^{.005s}$ and arbitrary complex
$|g_u(\mathcal R)|\le1$, all functions of the record.
For every complex $F(z)$,
$$
  \boxed{\displaystyle
   \sum_u\sup_{\theta,\mu,g}
     \left|\mathbb E_z\mathbf1_{\mathcal G}
             F(z)g_u(\mathcal R)e(T_u(z))\right|^2
       \le (1+o(1))\mathbb E_z\mathbf1_{\mathcal G}|F(z)|^2 .}  \tag{1}
$$
Each supremum is separate. We prove
$\Pr(\mathcal G^c)\le2^{-\Omega(s)}$.
Section 5 gives the comparison with intact gains,
including a version for prescribed coefficient tables
independent of the selection.

## 2. A positive upper bound on exact patterns

In the model choose the residues independently uniformly
at all non-deterministic primes. Split the primes into
bands $2^{L'/2}<q\le2^{L'}$ for $L'=3s,3s/2,\ldots$
through the last $1\le L'<2$. Split off $\mathcal D$
as a separate band, from the one with $L'=.75s$.
Put $D=20000s$. Require at most $D$ hit primes
per band, ignoring deterministic primes.

The mean number per band is at most $160s$ by
[Suffix Spectrum §3](paired-intact-suffix-spectrum.md).
In the independent model the caps fail with probability
$2^{-\Omega(s)}$ by the $D$th binomial moment. The same
estimate holds for the failure of selection, by that
section. Indeed after replacing the hits in $\mathcal D$
by independent Bernoulli variables per site and prime,
at cost $O(s^2\sum_{q\in\mathcal D}q^{-2})$, each early site
has singleton probability $\lambda e^{-\lambda}+o(1)>.1$
where $\lambda=\ln(.60/.52)$. At most $O(s^2m)=2^{o(s)}$
primes were removed. Use the Chernoff bound.
The estimate transfers to actual inputs by the band
expansion there. Splitting off the extra band only changes
the base-two logarithm in (5) there to at most
$$
         (240000+40000\cdot.75+o(1))s^2 ,
$$
still giving total CRT rounding $O(X^{-.79})$ or smaller.

Use every formal good pattern $P'$ specifying all its hit
primes and one hit residue at each, whether or not realized
on the scan. At other primes it specifies misses.
Its indicator has the nonnegative upper bound
$$
   W_{P'}=\mathbf1_{\text{specified hits of }P'}
      \prod_{\mathcal B}\sum_{\substack{A\subseteq\mathcal B
                                  \setminus P'\\ |A|\le D}}
                     (-1)^{|A|}\prod_{q\in A} I_q ,
$$
where $\mathcal B$ ranges over bands and $I_q$ indicates
any hit at $q$. Indeed use even Bonferroni on the remaining
hits in each band, including impossible no-hit conditions.

For fixed $P'$ each such polynomial has independent
mean at most the exact miss probability plus
$(160s)^{D+1}/(D+1)!$. Summing $W_{P'}$ over all good $P'$
in the independent model gives at most $1+2^{-\Omega(s)}$.
To see this, drop restrictions on the sum of the upper
bounds over all hit patterns except the band caps.
In each band the main probabilities sum to at most one,
and the sum of the probabilities of the prescribed hits
without testing misses is $\le e^{160s}$, which the above
factorial error absorbs. Multiply over the $O(\ln s)$
bands.

Each expanded term tests one residue per prime after
splitting $I_q$. There are at most $2D$ such primes
per band, so every modulus $M$ and the number of terms
over all $P'$ are at most $2^{(270000+o(1))s^2}\le X^{.003}$.
Hence also $\mathbb E_z\sum_{P'} W_{P'}\le1+2^{-\Omega(s)}$.

## 3. A bound for the off-diagonal entries

Write
$$
    x_i^*(P',z)=2^{-j_i}n_i(F_P(n_i)-F_Y(n_i))_{P'},
   \qquad F_y(n)=\prod_{p\le y,\ p\mid n}(1-1/p).
$$
Only the Euler products are read from the hypothetical
pattern. Use $T_u^*(P',z)$ for the corresponding expression
in §1 with all record-dependent choices fixed by $P'$.
For coefficients $c_u$ the squared norm of
$\sum_u c_u g_u e(T_u^*)$ on $\mathcal G$, evaluated on
the true reports and normalized by the whole interval,
is at most
$$
   \mathbb E_z\sum_{P'} W_{P'}(z)
        \left|\sum_u c_u g_u(\mathcal R(P')) e(T_u^*(P',z))\right|^2 .
                                                                   \tag{2}
$$
Its diagonal entries are $\le1+o(1)$ by §2.
For two distinct words differing in $k$ coordinates we prove
the off-diagonal bound
$$
                             2^{-(.001-o(1))ks}.                \tag{3}
$$
In fact the words on selected sites can depend on $\mathcal R$
as well, as long as each coefficient is an integer of magnitude
$\le2^{.005s}$. Then (3) uses the minimum number of differing
selected coordinates over all good reports, assumed positive.

### Real twists

Expand $W_{P'}$. In each term the class is $z\equiv r_0\bmod M$.
Let $\xi$ be the difference of the two twists at this
record. There is at most one reduced rational $a/d$
of denominator $\le X^{.003}$ within $X^{-.6}$ of $\xi$.
Unless it exists and $d\mid M$, the mean on the class
(normalized by the whole interval) is $O(X^{-.2})$
by geometric summation. Indeed the additional slope
from the $x_i^*$ is at most $X^{-1+.1/\ln2+o(1)}$.
Otherwise factor out $e(ar_0/d)$ and replace the
class restriction by its probability $1/M$, integrating
the remaining phase over the whole interval. This costs
$O(X^{-.6})$ per term by partial summation since the
variation of the remaining exponential is
$O(X^{-.6})$ times the interval length. Both errors
remain negligible after all terms.

Equivalently, for each $P'$ with such a rational,
use the independent-model weight
$$
            \mathbb E_{\rm model} W_{P'} e(a Z/d)
$$
in the full interval average with twist $\xi-a/d$.
Here $Z$ has independent uniform prime residues, extended
uniformly to prime powers in $d$. Indeed each expanded
term has conditional character mean zero unless $d\mid M$,
in which case the character is fixed. In particular we
may assume $d$ squarefree. Factor the character into
local characters by CRT. In every band except $\mathcal D$
bound its weighted mean by the local mean of the nonnegative
weight, **after** the following summation over restored primes.
All these outside factors stay fixed in that summation.

### Restorations

Fix the averaging argument $z$. Erase the marked prime
at each selected site where the words differ, retaining
the ordered selected sites and all other hits. Continue
to write $k$ for this actual count. All choices depending
on $\mathcal R$ remain fixed, including $d$ and the
coefficients in both phases. Restorations are exactly
ordered choices of distinct primes in $\mathcal D$ outside
the retained hits. Indeed the sites of the restored hits
are fixed and each such prime has a unique residue for
each site. Restoring preserves the counts per site in
$\mathcal D$, the band caps and the selection rule.
For fixed retained hits there are at most $(20s)^k$
choices of the erased sites in order. Once these are given
the list $S$ is recovered by counting the hits again.

Write $H_0$ for the retained hit primes in $\mathcal D$.
At each restored site $i$ the variable factor in the
exponential is $e(A_i/q_i)$, where $q_i$ is the restored
prime and
$$
     A_i=l_i2^{-j_i}n_i F'_{Y,i},
$$
with $l_i$ the nonzero integer coefficient difference
there and $F'_{Y,i}$ computed after erasure. This follows
directly from the Euler product. A restored prime changes
no other site. By Mertens and the depth and coefficient
ranges,
$$
              2^{.89s}\le |A_i|\le2^{1.01s}.
$$
Thus the prime sum (3) in
[Suffix Spectrum §2](paired-intact-suffix-spectrum.md),
with saving $2^{-.001s}$, applies upon deleting any
$2^{o(s)}$ primes.

### The miss weights on the same band

We detail the summation with the Bonferroni cutoff, since
absolute summation of its coefficients would be too costly
for two words differing in just one coordinate.

Write $a_q=\mathbb E_{\rm model} I_q\le20s/q$ in $\mathcal D$
and put
$$
   p(H_0)=\prod_{q\in H_0}q^{-1}
                     \prod_{q\in\mathcal D\setminus H_0}(1-a_q).
$$
This is the exact probability of the retained pattern
in this band, with its specified residues. Separate the
restored indices according as $q_i\mid d$ or not.
There are $2^{o(s)}$ possible primes dividing $d$,
so each index of the first type costs at most
$2^{-(.52-o(1))s}$ in summed reciprocal weight.
Fix these primes, including their character values.
The remaining restored primes form a set $T$ in
$$
       R=\{q\in\mathcal D\setminus H_0:q\nmid d\}.
$$
Among the primes dividing $d$ outside the retained and
restored hits in $\mathcal D$, each must occur in the
supplementary Bonferroni set, since otherwise its local
character mean vanishes. Let $b$ be their number.
These forced primes contribute factors bounded by $a_q$,
including their characters, independent of $T$.
If $b>D$ the term vanishes. If $b>D/2$ their product
is at most $2^{-(.52-o(1))sD/2}$, which absorbs
absolute summation of all remaining missed-prime terms
at cost $\le e^{160s}$ and division by the miss product
in $p(H_0)$ at cost $\le e^{320s}$. The reciprocal sum
per remaining restored prime is bounded, so this case
is negligible compared with (3) times $p(H_0)$.

Otherwise the remaining miss sum is
$$
 \begin{aligned}
  &\sum_{\substack{A\subset R\setminus T\\ |A|\le D-b}}
               (-1)^{|A|}\prod_{q\in A}a_q\\
  &\quad=\sum_{U\subseteq T}(-1)^{|U|}
       \sum_{\substack{A\subset R,\ U\subseteq A\\ |A|\le D-b}}
               (-1)^{|A|}\prod_{q\in A}a_q .
 \end{aligned}
$$
Here subsets include equality. Fix which indices of $T$
are in $U$, then their primes. The inner expression
is independent of the remaining primes of $T$. In modulus
it is bounded by
$$
                  2\prod_{q\in U}a_q\prod_{q\in R}(1-a_q).
$$
Indeed after extracting the first product this is a
Bonferroni sum on $R\setminus U$ through order
$D-b-|U|\ge D/2-J$. At order $n$ its absolute error is
at most $(160s)^{n+1}/(n+1)!$ by Bonferroni, negligible
relative to the miss product $\ge e^{-320s}$.
The missing factors of $U$ cost $1+o(1)$ since
$|U|\le J$. Restoring in the bound also the missing
factors of primes dividing $d$ costs $1+o(1)$ by
their number and size. Each index in $U$ now costs at
most $\sum_{q\in\mathcal D}a_q/q\le2^{-(.52-o(1))s}$
including its hit probability.

For the still free indices sum the products of
$e(A_i/q_i)/q_i$ over distinct primes, excluding the
already chosen primes and those of $H_0$ or dividing $d$.
Expand distinctness by summing permutation signs with
equality imposed along each cycle. Indeed summing signs
within any class of repeated values gives zero. Each
singleton cycle costs at most $2^{-.001s}$ by the prime
estimate, each cycle of length $l\ge2$ at most
$\sum_{q\in\mathcal D}q^{-l}\ll2^{-.52s(l-1)}$.
All permutation and subset choices cost
$\exp(O(k\ln s))$. Consequently the bound for this band
is $p(H_0)2^{-(.001-o(1))ks}$.

Sum $p(H_0)$ over retained patterns, of total probability
at most one. In other bands sum the nonnegative model
means as in §2. The ordered site choices cost $(20s)^k$.
Summing over actual $k$ at least the prescribed minimum
proves (3).

## 4. Restoring the actual proper divisors

The absolute off-diagonal row sum in (2) is at most
$$
       \sum_{k=1}^J \binom Jk (3\cdot2^{.0008s})^k
                     2^{-(.001-o(1))ks}=o(1).
$$
Thus (2) is bounded by $(1+o(1))\sum|c_u|^2$.
The same holds for any family of record-dependent
integer words with the corresponding row sum bound.

At the true pattern,
$$
        |x_i-x_i^*|\le\epsilon_s=O(m2^{-2s}+2^{s-m})
$$
uniformly by [Disjoint §2](paired-disjoint.md).
Restoring these errors individually in each matrix entry
could be too expensive. Instead expand the exponential
of the errors in all coordinates inside the synthesis
sum before taking the norm. For each multi-index $\alpha$
the product of the corresponding coefficients divided
by $2^{.005s|\alpha|}$ is a bounded function of the
record and the word. Absorb it into $g_u$. The factor
$(x-x^*)^\alpha$ outside the sum costs at most
$\epsilon_s^{|\alpha|}$. By the Taylor series and triangle
inequality the norm bound therefore increases by a factor
at most
$$
         \exp(2\pi\cdot20s\cdot2^{.005s}\epsilon_s)=1+o(1).
$$
This gives the same operator bound with the true inputs.
Duality proves (1), since the witnesses may be chosen
separately for every word.

## 5. Comparison with the actual complementary prefix

Use the fixed start version on the original remote slots
through depth $L$. In (1) replace the test at zero
by the characters $e(-kr/N)$ for $k$ in any subset $E$ of the
row Fourier grid with $|E|=2^{o(s)}$. This is valid by
the same proof. Indeed, in (2) a combination $f$ of these
characters has complete row norm equal to its coefficient
norm, with $\|f\|_\infty^2\le |E|\|f\|_2^2$. Since
$$
  \sum_{P'}W_{P'}\ge\mathbf1_{\mathcal G},\qquad
  \mathbb E_r\left(\sum_{P'}W_{P'}-\mathbf1_{\mathcal G}\right)
                      \le2^{-\Omega(s)},
$$
its squared norm on the right of (2) is at most
$(1+o(1))\|f\|_2^2$. All cross entries with nonzero
words retain (3), so the factor $2^{o(s)}$ is harmless.
Taylor restoration is unchanged. For $|F|\le1$ the
zero block on the left now gives
$\|P_E F\|_2^2+o(1)$ by contraction of the projection
on the discarded mass.

Take the ordinary remote grid of
[Fourier Union](paired-intact-fourier-union.md) at the
reduced order in [Suffix Spectrum §6](paired-intact-suffix-spectrum.md),
so $|E|=2^{o(s)}$. For $i=0,1$ write
$$
    A_i=D_L(t+Hr)-D_m(t+ih),\qquad
    Q_i=D_{m-s-1}(t+Hr)-D_{m-s-1}(t+ih).
$$
At the original frequency one, with the same taper,
omission, signed gains and common weight as in Suffix
Spectrum, we obtain simultaneously
$$
  \boxed{\displaystyle
  [g_i]_\omega\ge .82649\,
    \overline{\sum_{u\ne0}\sup_{\theta,\mu,g}
      \left|\mathbb E_r\mathbf1_{\mathcal G}
             g_u(\mathcal R)e(A_i+T_u(r))\right|^2}
                      -o(1).}                                  \tag{4}
$$
Indeed (1) with the zero block gives the sum bounded
above by the power of $e(A_i)$ outside $E$ plus $o(1)$.
The reference is just a rotation in $r$. Apply the
Fourier Union bound.

For a direct prefix version put $y_i=\sigma_i x_i$
with the original signs $\sigma_i$ on the remote sites.
The proof is unchanged using $y$ in place of $x$
since it uses absolute coefficient bounds, integrality
and nonzero differences on the selected sites. Therefore
in (4) one can use in place of $A_i+T_u$ the turns
$$
  Q_i+\sum_{j=1}^J(1+u_j)y_{S_j}
     +\sum_{j\notin S}\alpha_{u,j}(\mathcal R)y_j
     +\theta_u(\mathcal R)r,\qquad
                |\alpha_{u,j}|\le 2^{.005s}-1.
$$
The difference from the previous formula with
$\mu_{u,j}=\alpha_{u,j}-1$ is constant in the row.
In particular the all-minus-one word includes the
literal prefix $Q_i$ and its correlations with arbitrary
tests of the observed report. The word excluded from
the sum is still zero, corresponding to keeping the
original coefficients at all selected sites.

### Coefficient tables fixed before varying the row

One can instead use any family of at most $2^{.000005s^2}$
integer vectors on all remote suffix sites with entries
bounded by $2^{.005s}$, including the zero vector, such
that any two agree on at most $s/200$ early sites.
Use each vector on the full set of sites, with its own
report weight and twist. Indeed at least $J-s/200$
selected coordinates then differ in every record.
Thus (3) gives a vanishing off-diagonal row sum even
after allowing the grid at zero. This proves (4) for
these vectors with zero omitted. The family can be chosen
separately at every start and reference. It can have
$\lfloor 2^{.000005s^2}\rfloor$ members by a greedy choice
on early sites, since each chosen vector excludes at
most a fraction $2^{O(s)-.000025s^2}$ by summing over
sets of agreeing coordinates. We may prescribe zero and
the negative of the actual signs first.

For any bounded number of tests in (4) the selection
can be dropped. For exponentially many tests we keep it
because charging exceptional rows separately in each
term need not give a vanishing total error. No positive
lower bound for the tested responses is proved here.
