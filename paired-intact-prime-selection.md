# The prime coefficient profile at individual starts

After selecting a positive fraction of the large primes,
we can remove the average over consecutive starts in
[Prime Profile](paired-intact-prime-profile.md).
The profile holds for the first actual sum on almost
every selected frequency at almost every start,
in the sense of the fixed tolerances below.
Unless both normalized signed gains are bounded below,
it is required for the other actual sum at the same
frequencies. Section 4 gives a deterministic version
with one selected prime or a small group per denominator.
Sections 6–8 retain the full prime interval. At almost
every start, at least 80 percent of its prime denominators
must each have many matching coefficients if the original
signed gains are small.
All tests use frequency one, the original odd pairing
and all the ordinary rows.

This leaves open whether the second sum fails the
predicted profile. The prime selection changes only
the partition of the actual proper divisors. It does
not affect their full sum, either true omission of
the intact comparison, or either signed gain.

## Statement

Use [Prime Profile](paired-intact-prime-profile.md). Let
$\epsilon_0>0$ be a sufficiently small fixed base width.
Take $\mathcal P'$ as in Prime Profile §2 for this base.
Select each $p\in\mathcal P'$ independently with probability
$\tau\in(0,1)$ fixed. Call the selected pool $\mathcal S$,
and define $A,C,b,g$ using exactly $\mathcal S$ in place of
the original prime pool everywhere, including the omissions.
Keep $f,w$ unchanged. Use $\mathcal F_{K_0}(\mathcal S)$
consisting of all test frequencies whose denominator was
selected.

**Theorem.** Fix $K_0>0$ and $0<\delta<1/2$.
Prime Profile (2) holds with $D=1$ on this new
pool with probability $>1-\delta$ over the thinning,
for $\epsilon_0$ sufficiently small depending on $K_0,\delta$,
then $\tau$ sufficiently small, then $X$ sufficiently large.
As there, only the second conclusion requires sufficiently
small $\mathbb E_t V_0(t)$ depending on the fixed parameters.
The variance and original signed gains are unchanged. The
profile and the omission separation are on the actual
primitive frequencies of the selected primes. The finite
rotation variant also holds.

Explicitly, put
$$
 \theta=a/p,\qquad
 \theta'=a\bar H/p\bmod1,\qquad
 \beta_\theta=-p^{-1}(1+e(\theta'h))(1+e(\theta'G))
                            \sum_{s=1}^J e(\theta's).
$$
Here $\bar H$ is inverse modulo $p$, $J=\lfloor.6m\rfloor$
and $\rho=\exp(-1/(8\ln 2))$. We use $p\in\mathcal S$,
$1\le a<p$ and $\|\theta'\|\le K_0/m$.
For the asserted selections, at all but a fraction
$\delta$ of starts and on all but a fraction $\delta$
of these frequencies at each such start, we have
$$
  \begin{aligned}
    |F_{\bar b}(t,\theta)-e(\theta't)\beta_\theta|
                                  &\le\delta/\sqrt N,\\
    |\bar\gamma_t F_g(t,\theta)-\rho e(\theta't)\beta_\theta|
                                  &\le\delta/\sqrt N
  \end{aligned}
$$
with the variance hypothesis only on the second line.
As in Prime Profile the exceptional fraction and error
tolerance can also be chosen separately, by using the
smaller one for both.

## 1. A single prime and an aligned column

Use $p$ uniformly from the base pool $\mathcal P'$,
$t$ uniformly from $I$ independently. For one column $\sigma$ put
$$
 n_s=t+Hr+\sigma+s,\quad z=n_s/p,\quad
 I_{ps}=p\mathbf1_{p\mid n_s},\qquad
 \Phi_s(z)=e(-\varepsilon_\sigma 2^{-s}\varphi(z)).
$$
Use these conventions only on the indicated hit where needed.

For $W\in\{1,w\}$ we claim
$$
 \mathbb E_{p,t}\sup_{|\alpha|\le K_0/m}
 \left|\frac1J\sum_{s\le J}e(\alpha s)
                \mathbb E_r I_{ps} W(t,r)\Phi_s(z)\right|^2
                                                        =o(1). \tag{1}
$$

Partition $I$ into complete consecutive blocks of length $H$
(lose a negligible boundary). Partition the base prime
interval into equal intervals of length
$\asymp Q(HN/X) m^{-100}=X^{.344\ldots+o(1)}$.
A nonnegative bounded quantity depending, in each pair of
blocks, only on $t$ and $p\bmod Hd$, can have its
$\mathbb E_{p,t}$ upper bounded by a constant times the
average obtained by taking these blocks uniformly, $t$ uniform
on its block, and $p$ uniform on the units modulo $Hd$.
Here $d\le m^{O(1)}$, and the uniform constant follows by
Brun–Titchmarsh and the base prime count.

On a hit, $z$ runs through an interval in one residue
$z\equiv(t+\sigma+s)\bar p\bmod H$. Replace this interval
on each pair of blocks by
$$
   \mathcal J=
   [(t_0+\sigma+HN)/p_0,\ (t_0+\sigma+2HN)/p_0),
$$
using the left endpoints. Write $R=|\mathcal J|\asymp HN/Q$.
For averages $\mathbb E_r I_{ps} U(z)$ with $|U|\le1$ this
costs $O(m^{-100})$, by counting the two end strips, with
normalization replaced by $H/R$.

First take $W=1$ and fix $\alpha$. Put
$$
   c_{s,k}=\frac1R\sum_{z\in\mathcal J}
                  \Phi_s(z)e(-kz/H),\qquad k\bmod H,
          \qquad \sum_k|c_{s,k}|^2\ll1.
$$
The squared sum follows by orthogonality since $R\gg H$.
Thus after the upper bound on prime blocks and orthogonality
over $t\bmod H$ we need to bound the average over block
pairs of
$$
  \sum_{k\bmod H}\mathbb E_{v\in(\mathbb Z/H)^\times}
       \left|\frac1J\sum_{s\le J}
                   c_{s,k} e(s(\alpha+kv/H))\right|^2 .
$$
For $d=H/(H,k)>D_0$, the additive large sieve on the
$\varphi(d)$ frequencies bounds this summand by
$$
       \frac{J+d}{J\varphi(d)}
                       \frac1J\sum_s |c_{s,k}|^2
             \ll\left(\frac1{\varphi(d)}+\frac Bm\right)
                       \frac1J\sum_s |c_{s,k}|^2.
$$
Here $H/\varphi(H)\ll B$. The sum on these $k$ tends
to zero as $D_0\to\infty$ after the scale limit.

For $d\le D_0$ each of the boundedly many sums is
controlled, by Cauchy, by the mean over $\mathcal J$ of
$$
    \sup_{\theta\in\mathbb R}\left|
            J^{-1}\sum_{s\le J}\Phi_s(z)e(s\theta)\right|^2.
$$
For fixed prime block the mean over start blocks of this
quantity is at most a constant times its mean over
$[X/Q,5X/Q]$ by interval overlap (at most $O(N)$
blocks per integer $z$). The latter mean is $o(1)$.
Indeed on a uniform $J$-bit integer in place of $\varphi(z)$
the event that the displayed supremum exceeds any fixed
positive tolerance has probability $e^{-\Omega(m)}$.
Take a mesh of spacing $O(1/J)$ depending on the tolerance,
truncate each phase to a sufficiently large fixed number
of binary digits, and apply Hoeffding on each slot class
modulo that number, where the truncated phases are independent
with mean zero after the first few slots. A union bound
suffices. Now $5X/Q\le2^J$ and the multiplicity bound
of Prime Profile §3 outside $\Omega(z)>B^2$ transfers this
to $z$, proving the claim.

This proves (1) for fixed $\alpha$ uniformly. A net of
spacing $\delta'/m$ on $[-K_0/m,K_0/m]$ has bounded size
at each fixed $\delta'>0$ and costs $O(\delta')$
in amplitude by the derivative bound. Letting
$\delta'\to0$ proves (1) for $W=1$.

## 2. The omitted multiplier

Uniformly for $s\le J$ we claim
$$
 \mathbb E_{p,t}\left|\mathbb E_r I_{ps}
                 (w-\rho)\Phi_s(z)\right|=o(1).              \tag{2}
$$
Use the active omission approximation of
[Matching Harmonics §1](paired-intact-matching-harmonics.md).
The initial approximation costs $o(1)$ in mean absolute
value under either ordinary rows or marked rows, uniformly
even in $p,t,s$, by its proof. With $Y=X2^{-L}$, the
remaining hit tests are at primes $P<q\le Y$ and labels
$t+Hr+\sigma'+L+l$, with $1\le l\le\log_2(Y/q)$.
The coefficients after freezing the size factors depend
only on $t$ since the small primes divide $H$ and step-prime
contributions are negligible. Each prime has a list of
$\nu_q=O(\sqrt B)$ labels, merging coincidences, with
$\sum_q \nu_q/q=O(1)$. Expand about all misses as in
Matching Harmonics to degree $k$ fixed large, with error
$O(C^k/k!)+o(1)$ in both row measures. The expansion sums
over at most $k$ distinct primes, one label per prime,
with coefficients bounded in terms of $k$ only.

Write each indicator as $1/q$ plus its centered version.
The total constant term equals $\rho+O(C^k/k!)+o(1)$
uniformly by CRT on ordinary rows and Poisson. In the
other terms the factors $1/q$ can be summed absolutely
at bounded total cost per fixed centered set and labels.
It suffices to handle terms of the form
$$
   \prod_{q\mid d}
    \left(\mathbf1_{pz\equiv\Delta_q\bmod q}-1/q\right),
       \qquad \Delta_q=\sigma+s-\sigma'_q-L-l_q ,
$$
where $1<d\le m^{2k}$ is a squarefree product of at most
$k$ primes. Each such product has marked mean absolute
value $O_k(1/d)$ by CRT in $r$. Thus we may drop those
with any $q\mid\Delta_q$ at cost $o(1)$ in all. Indeed
$\Delta_q$ belongs to $O(\sqrt B)$ possible nonzero differences
at fixed $s$, each with $O(m/B)$ prime divisors above $P$
and hence total reciprocal mass $O(1/B)$. Sum the other
factors using $\sum\nu_q/q=O(1)$.

For the rest use §1 with prime bins made finer by
replacing $m^{-100}$ with $m^{-100-10k}$. End strip
errors remain negligible even summed over all terms.
Fix the pair of blocks and $p\bmod H,t$. On the integer
interval $\mathcal J$ let $\Gamma$ denote the prescribed
progression modulo $H$.

By Brun–Titchmarsh as in §1, applied per absolute value
before summing and using $(d,H)=1$, it suffices to bound
the sum of marked absolute expectations averaged over
independent uniform $p\bmod d$ in the units. Thus the residues
$\Delta_q\bar p\bmod q$ are independent uniform nonzero.
Extending the average of the square to all residues costs
at most $d/\varphi(d)\le 2$ for large $m$.
By additive expansion and Parseval the mean absolute
expectation per choice of labels is bounded by
$$
   \frac{2}{d}\sqrt{E_d},\quad
   E_d=\sum_{a\bmod d}^{*}
          \left|\frac H R\sum_{z\in\Gamma}
                        \Phi_s(z)e(az/d)\right|^2 .
$$
The star means reduced numerators, since the indicators
were centered at each prime separately. Now
$\sum_d E_d\ll1$ by the large sieve on the progression,
as $R/H\asymp N/Q$ and the frequencies there remain
distinct and $m^{-4k}$-separated. With $\nu_d=\prod_{q\mid d}\nu_q$
the sum of the displayed bounds is therefore
$$
 \ll\left(\sum_{d>1}\frac{\nu_d^2}{d^2}\right)^{1/2}
 \ll_k \left(\sum_q\frac{\nu_q^2}{q^2}\right)^{1/2}=o(1).
$$
Sending $k$ to infinity proves (2). Since the marked
means are uniformly bounded, (2) and the unweighted
result imply (1) also for $W=w$.

## 3. Thinning the model and the frequencies together

Remove from the base $\mathcal F_{K_0}(\mathcal P')$
any frequency with a neighbor at distance $\le1/N$,
leaving $\mathcal H$. This costs $O_{K_0}(\epsilon_0^2 N)$
frequencies by Prime Profile (5). Use $\mu_1=1$ and $\mu_w=\rho$
for $W\in\{1,w\}$. Define
$$
   D_p=W\sum_{\sigma,\ 1\le s\le J}
               \mathbf1_{p\mid n_s}(\Phi_s(z)-1),
        \qquad D_\mathcal S=\sum_{p\in\mathcal S}D_p.
$$
At $\theta=a/p$ the phase on the hit is
$e(-\theta r)=e(\theta'(t+\sigma+s))$. By (1) and [Prime
Resonance (3)](paired-intact-prime-resonance.md) for the constant part of the mark,
$$
 \mathbb E_t\sum_{\theta=a/p\in\mathcal H}
   |F_{D_p}(t,\theta)-\mu_W e(\theta't)\beta_\theta|^2=o(1).
$$
Indeed the per-prime error in amplitude is bounded by
$O(J/p)$ times a quantity of vanishing mean square over
$p,t$, uniformly across its numerators by (1). Each prime
has $O_{K_0}(p/m)$ numerators.

For $\theta=a/p$ with $p\in\mathcal S$ the remaining
contribution is $F_{D_{\mathcal S\setminus\{p\}}}$.
Its expected squared sum over selected $\theta\in\mathcal H$,
then averaged over $t$, is
$$
 \begin{aligned}
  \tau\mathbb E_{\mathcal S,t}
    \sum_{\theta=a/p\in\mathcal H}
                 |F_{D_{\mathcal S\setminus\{p\}}}|^2
  &\ll \tau\mathbb E_{\mathcal S,t,r}|D_{\mathcal S}|^2
      +\tau^2\sum_{p\in\mathcal P'}\mathbb E_{t,r}|D_p|^2\\
  &\ll\tau^2\epsilon_0+o(1).
 \end{aligned}
$$
Here the left side follows by independence from the
inclusion of $p$. The first bound uses the row
large sieve on $\mathcal H$, writing the list in the sum
as $D_\mathcal S-\mathbf1_{p\in\mathcal S}D_p$. The
second bound uses the first two factorial moments of
the hit counts as in Prime Profile §2. Thinning multiplies
these moments by $\tau$ and $\tau^2$ respectively.

As in Prime Profile §2 the actual $W\bar b$ equals
$W+D_\mathcal S$ with squared error
$O(\tau^2\epsilon_0^2)+o(1)$ averaged over selections,
starts and rows. For $W=w$ replacing this actual list by
$\bar\gamma g$ costs $O(\mathbb E_t V_0(t))$ more
in squared error. Project these errors onto $\mathcal H$
by the row large sieve. The transform of $W$ itself has
squared sum $o(1)$ there by [Prime Resonance (3)](paired-intact-prime-resonance.md).

The final expected sum of squared errors at the selected
frequencies in $\mathcal H$ is
$O_{K_0}(\tau^2\epsilon_0)+o(1)$, plus the stated variance
cost for the second assertion. The expected number of
selected frequencies outside $\mathcal H$ is
$O_{K_0}(\tau\epsilon_0^2 N)$, and with probability $1-o(1)$
the total number selected is $\asymp_{K_0}\tau\epsilon_0 N$
by independence across primes. Markov proves the theorem
with the indicated order of the parameters. The omission
bounds remain valid since restricting the pool in the
Euler formula has no effect on the Wiener upper estimates.

## 4. Deterministic prescribed clusters

There is a different deterministic version, allowing a
different list per denominator. Prescribe arbitrarily
$$
      p\in\mathcal S_p\subseteq\mathcal P',\qquad
          |\mathcal S_p|\le N^{1/4-\nu}
$$
for any fixed $0<\nu<1/4$. In particular one may take
every $\mathcal S_p=\{p\}$. The choices may depend
arbitrarily on $t$, after inspecting the entire trial.
They are kept fixed across the rows and numerators for
a given $p,t$.
Use lists $b_p,g_p$ for the split with $\mathcal S_p$.
Then for every fixed $\delta>0$ and sufficiently small
$\epsilon_0$ the conclusions of Prime Profile (2) hold
with $D=1$ on the entire base set
$\mathcal F_{K_0}(\mathcal P')$, testing $b_p,g_p$
at the fractions with denominator $p$.
Only the second result requires sufficiently small
$\mathbb E_t V_0(t)$ depending on the fixed parameters.
The same omission bounds at $N^{-3/4}$ hold on almost
all these frequencies as well, as checked below.

To prove this, let $U_q$ be $\bar b_{\{q\}}-1$ using
the exact singleton sum through $L$ at the prime $q$,
and let $H_q$ indicate a hit at any of these $4L$ labels.
Take $W=1$ or $W=\bar\gamma_t f$ in this section. Thus
the two lists of interest are $W\bar b_p$. We have
$$
   \left|W\bar b_p-W-\sum_{q\in\mathcal S_p} W U_q\right|^2
       \ll\sum_{\substack{q,q'\in\mathcal S_p\\q\ne q'}}H_q H_{q'}.
$$

Indeed this is exact through one hit prime and trivial
otherwise. The mean right side over the rows at fixed $t$
is $O(|\mathcal S_p|^2 m^2/N)$ since there are at most
$(4L)^2$ possible rows per two primes by $q q'>N$.
Summed over $p$ this costs $o(1)$, hence
the row projection errors also cost $o(1)$ using the
large sieve in the numerators of each $p$ separately.

At fixed $t$ and distinct $p,q$ we have for every
$|W|\le1$
$$
         \sum_{a\bmod p}|F_{W U_q}(t,a/p)|^2\ll m^2/N .
$$
Indeed apply orthogonality. Each row residue modulo $p$
contains at most $4L$ rows with $H_q=1$ since $pq>N$,
and the total hit count is $O(mN/q)$. Use Cauchy on
each residue and $|U_q|\le2$. Summing the contributions
of $q\in\mathcal S_p\setminus\{p\}$ by Cauchy therefore
costs $O(|\mathcal S_p|^2 m^2/N)$ in squared norm, again
$o(1)$ summed over $p$.

For the self term $W U_p$, replace $W=\bar\gamma_t f$
by $w$ if using the second list. The sum over $p$ of
mean squared costs is bounded by
$$
       4\mathbb E_{t,r}|\bar\gamma_t f-w|^2\sum_p H_p
                           \ll_{\epsilon_0}(\mathbb E_t V_0(t))^{1/2}
$$
by Cauchy and the hit second moment. This also bounds
the projected error as above. On a simple singleton hit
through $J$, the remaining term equals $D_p$ of §3.

The hit at a later slot has amplitude $O(1/m)$,
and a square $p^2$ on any label has probability
$O(m/Q^2)$ on the joint law. These cost $o(1)$ in
total squared error over the primes. This reduces the
self term to the established estimate of §3.

The unmarked term $W$ itself projects cheaply on
$\mathcal H$ by the same argument as §3, using the
global variance bound when $W=\bar\gamma f$.
This proves the assertion by Markov and restoring the
discarded frequencies at their relative cost
$O_{K_0}(\epsilon_0)$. For the omissions note that
the one of $A$ at $\mathcal S_p$ differs from 1 in
mean absolute value at every start by at most
$$
       O(Y|\mathcal S_p|/Q^2+X^{-1})=o(N^{-3/4}).
$$
Indeed at each slot through $3m$ the Euler difference
is $O(X/Q)$ on a hit and zero otherwise, with ordinary
row hit probability $O(|\mathcal S_p|/Q)$. The later
slots cost $O(X^{-1})$. The omission of $C$ thus differs
from $w$ within the same bound. Prime Profile §1 applied
to the constant list and $w$ now suffices.

## 5. Sparse random choices of the pool

Combine §§3–4 by first partitioning $\mathcal P'$ into
blocks of at most $N^{1/4-\nu}$ primes, arbitrarily
but independently of the thinning. Select whole blocks
with probability $\tau$ using only three-wise independent
indicators. Then the theorem of §3 remains true. This allows
for example grouping by intervals or by residue classes.

Indeed the error from interactions of distinct primes
within the same block costs $o(1)$ in squared mean even
summing over all blocks, by the deterministic argument
of §4. Interactions from different blocks use just pairwise
independence for the second factorial moment in §3.
At each selected frequency, the other terms in the
same block have projected squared cost summing to $o(1)$
over all base frequencies by §4. For terms in other
blocks use the estimate of §3 with the whole current
block omitted. Its squared expression uses at most two
other block indicators after expansion, so factoring out
the probability $\tau$ still holds. To bound the omitted
block correction in the next step of §3 use the row
large sieve separately within each block and the sum of
their squared norms $O(\epsilon_0)+o(1)$ by the same hit
bounds. Finally pairwise independence suffices for the
count of selected frequencies by Chebyshev and the block
size bound.

In particular take $0<\nu<1/8$, pick a prime
$\ell\asymp N^{1/4+2\nu}$ and group by residues modulo
$\ell$. For uniform independent $a,b,c\bmod\ell$ choose
$$
  \mathcal S=\left\{p\in\mathcal P':
       (a p^2+b p+c\bmod\ell)<\lfloor\tau\ell\rfloor\right\},
$$
with least nonnegative residues. Polynomial interpolation
gives the required independence with probabilities
$\tau+o(1)$, which is sufficient. Thus a family of
$O(N^{3/4+6\nu})$ explicit pools suffices.

## 6. Averages of numerators on the full original pool

Here we keep the **entire original base interval** of primes
in the actual split and still work at individual starts.
The conclusion is now for linear averages over primitive
numerators. We allow arbitrary interval endpoints and
a modulation for each denominator at each start.

Use $p$ uniform on $\mathcal P'$ as before and
$$
   j\in\mathcal J_p=\{j\in\mathbb Z:1\le |j|\le K_0p/m\},
   \qquad \theta_j=Hj/p\bmod1 .
$$
In particular $\theta_j'=j/p\bmod1$.
For $U=\bar b$ or $\bar\gamma g$ put $c_U=1$ or $\rho$
respectively, and
$$
   E_j(U)=\sqrt N\,\big(
         e(-jt/p)F_U(t,\theta_j)-c_U\beta_{\theta_j}\big).
$$
For every fixed tolerance $\delta>0$, for sufficiently
small $\epsilon_0$ and large scale, we have
$$
 \mathbb E_{p,t}\sup_{\substack{I'\text{ interval}\\ \alpha\in\mathbb R}}
 \left|\mathbb E_{j\in\mathcal J_p}
        \mathbf1_{j\in I'}e(\alpha j) E_j(U)\right|<\delta .      \tag{3}
$$
Only the second list requires sufficiently small mean
variance depending on the fixed parameters. The conclusions
again hold with the finite rotation. This estimate gives no
pointwise error control on single numerators for this pool.

Use $W=1,w$ respectively. First,
$\mathbb E_{t,r}|U|^2\ll1$ and
$$
 \mathbb E_{t,r}|U-W\bar b|^2\ll\mathbb E_t V_0(t)
$$
in the second case with zero error in the first.
For any row list $R$, at each $t$,
$$
    \sqrt N \mathbb E_{p,j}|F_R(t,\theta_j)|
                        \ll_{K_0} \epsilon_0^{-1/2}\|R\|_2 .
                                                        \tag{4}
$$
Indeed partition the frequency circle into $N$ equal
arcs, and denote their test counts by $n_l$. Then
$\sum_l n_l^2\ll_{K_0}\epsilon_0 N$ by Prime Profile (5)
and the count of the diagonal. The sum over the arcs
of the squared supremum of $|F_R|$ is $O(\|R\|_2^2)$
by the large sieve, splitting arcs into at most three
separated families. Apply Cauchy and use that each test
has mass $O_{K_0}(1/(\epsilon_0 N))$. This proves (4),
hence we can replace $U$ by $W\bar b$ at small cost.
Moreover $W$ alone contributes $o(1)$ by Prime Profile §1.

It suffices to estimate the error after replacing $W\bar b$
by $W(\bar b-\bar b_{\{p\}})$ and deleting the predicted
term. Indeed $W(\bar b_{\{p\}}-1)$ already obeys (3), by
§§1–3 and the singleton approximation of §4. The latter
uses only the large sieve at a single denominator, so
all the $\theta_j$ are included for this assertion.

Write $R_p=W(\bar b-\bar b_{\{p\}})$. At each $p,t$
and **every** residue $a\bmod p$,
$$
         \mathbb E_r p\mathbf1_{x\equiv a\bmod p}|R_p|
                                    \ll \epsilon_0+o(1).
                                                        \tag{5}
$$
In fact this difference vanishes unless another pool
prime hits one of the $4L$ labels. Use the proof of
[Fixed Resonance §5](paired-intact-fixed-resonance.md)
starting at the first row $r_0$ of this class. For a
label $C_*=t+Hr_0+\sigma+s$ not divisible by $p$ there,
the reciprocal progression count there uses only
$p\nmid C_*$ and $C_*\asymp X$, giving a bound
$O(\epsilon_0/m)+O(X^{-.02})$ in marked probability
as before. For a label divisible by $p$ there, the
same-address estimate by Brun–Titchmarsh gives $o(1)$.
There is at most one such label by the testing exclusions,
proving (5).

For a smooth cutoff in place of $\mathbf1_{j\in I'}$,
(5) finishes the proof. More precisely take a fixed
$0<\zeta\ll K_0$ and replace the indicator of
$\mathcal J_p\cap I'$ by a smooth function $u(jm/p)$
supported on that set (on integer indices), agreeing
with the indicator except on $O(\zeta p/m+1)$ indices,
bounded by one and with two derivatives bounded by
$O_\zeta(1)$. This is possible by smoothing the two
intervals inward by width $\zeta$ at the rescaled variable.

By two summations by parts the normalized kernel satisfies
$$
   |\mathcal J_p|^{-1}
     \left|\sum_{j\in\mathbb Z}u(jm/p)e(jv)\right|
              \ll_{K_0,\zeta}(1+(p/m)\|v\|)^{-2}.
$$
At $v=\alpha-x/p$ the bound has sum over $x\bmod p$
of order $O_{K_0,\zeta}(m)$ uniformly in $\alpha$.
Thus (5) bounds the smoothed expression in (3) for the
remaining list by $O_{K_0,\zeta}(\epsilon_0)+o(1)$ since
$\sqrt N\,m/p\ll1$.

Finally the indices on which the weight has been changed
can be arbitrary, with cardinality $O(\zeta p/m+1)$ per
$p$. In (4) restricted to these entries, their total
count of ordered pairs in common arcs is
$O_{K_0}((\zeta\epsilon_0+\epsilon_0^2)N)$ by the
diagonal and the same neighbor estimate.
Consequently the right side gains a factor
$O_{K_0}(\sqrt{\zeta+\epsilon_0})$ when keeping the
same normalization. Apply this to $W(\bar b-1)$, whose
norm is $O(\sqrt{\epsilon_0})$ by the hit probability
on ordinary rows. For $W(\bar b_{\{p\}}-1)$ each entry
already costs $O(1)$ after multiplication by $\sqrt N$
since each denominator has ordinary hit probability
$O(m/p)$. Thus unsmoothing $R_p$ costs only
$O_{K_0}(\sqrt{\zeta+\epsilon_0})+o(1)$. Choose $\zeta$
first and then $\epsilon_0$ sufficiently small. This proves
(3).

## 7. A positive fraction of the predicted squared mass

We record a consequence of (3) on individual frequencies
for the original unthinned pool. Use
$\lambda=4J\sum_{p\in\mathcal P'}p^{-1}$.
For each fixed $\delta>0$ take $K_0$ sufficiently large,
$\epsilon_0>0$ sufficiently small and $\mathbb E_t V_0(t)$
sufficiently small in that order. At all but a fraction
$\delta$ of starts, on a set of primitive frequencies
$\theta=\theta_j\in\mathcal F_{K_0}(\mathcal P')$
with $\sum_\theta|\beta_\theta|^2\ge .18\lambda$, we have
$$
 \begin{gathered}
   \Re X_\theta,\ \Re Y_\theta>10^{-4},\qquad
                \Re(\overline X_\theta Y_\theta)>10^{-8},\\
   X_\theta=\frac{F_{\bar b}(t,\theta)}
                        {e(\theta't)\beta_\theta},\qquad
   Y_\theta=\frac{\bar\gamma_t F_g(t,\theta)}
                        {e(\theta't)\beta_\theta}.
 \end{gathered}                                               \tag{6}
$$
We use only frequencies with $\beta_\theta\ne0$.
All three omission estimates can be required there at both
signs, since the exceptional frequency count is $o(N)$.
For the first inequality on $\Re X_\theta$ alone the
bound on the squared mass improves to $.49\lambda$, with
no hypothesis on $\mathbb E_t V_0(t)$.

Use also a large fixed $L_1$ and remove frequencies with
another test frequency within $L_1/N$. Write $\mathcal H_1$
for the separated set. By Prime Profile (5) this costs
$O_{K_0,L_1}(\epsilon_0^2 N)$ frequencies. Also remove
frequencies violating an omission bound at either sign,
at cost $o(N)$ by Prime Profile §1.

On $\mathcal H_1$ give each nonzero profile value mass
$|\beta_\theta|^2/\lambda$. These masses sum to at most
one by Prime Profile §2 and can be made arbitrarily close
to one by taking $K_0$ large and $\epsilon_0$ small.
Indeed the full sum at each prime including all nonzero
numerators is $4J/p-(4J/p)^2$ by Parseval on the
distinct labels. The removed frequencies in the test
band cost $O_{K_0,L_1}(\epsilon_0^2)+o(1)$ in squared mass
by $|\beta_\theta|\ll N^{-1/2}$, and the tail is
$O(\lambda/K_0)$ by Prime Profile §2.
Add mass at $(X,Y)=(0,0)$ to make a probability measure
and denote expectation by $\mathbb E$.
We show that at all but a fraction $\delta$ of starts,
for $\epsilon_0$ and the variance threshold sufficiently
small,
$$
 \begin{aligned}
 \mathbb E X&\simeq 1,\qquad \mathbb E Y\simeq\rho,\\
 \mathbb E|X|^2&\le 2+o_*(1),\\
 \mathbb E|X\pm cY|^2&\le 2(1\pm2c\rho+c^2)+o_*(1),
                           \qquad c=.95 .                     \tag{7}
 \end{aligned}
$$
Here $\simeq$ and $o_*(1)$ allow arbitrarily small
absolute errors by choosing $K_0,L_1$ large and then
the other parameters as above.

For the first moments use (3) with
$\sqrt N\overline{\beta_{\theta_j}}$ as multiplier,
a sum of modulations with bounded total coefficient cost
by the formula in Prime Profile §1. The normalization
costs $O_{K_0}(1)$ since there are $O_{K_0}(\epsilon_0 N)$
frequencies and $\lambda\asymp\epsilon_0$.
The removal of nearby frequencies costs arbitrarily
little by (4) applied as in the unsmoothing step to
that set of indices, with diagonal count
$O_{K_0,L_1}(\epsilon_0^2 N)$. Here first remove the
constant and $w$ at negligible cost as in §6 and apply
the bound to $W(\bar b-1)$, handling $U-W\bar b$ by (4).
Markov gives the required exceptional fraction of starts.

For the second moments subtract the constant from
$\bar b$ and $w$ from $\bar\gamma g$, at negligible
cost by Prime Resonance (3). Write $D=\bar b-1$.
Replace $\bar\gamma g-w$ by $wD$ at arbitrarily small
cost in $L^2$ relative to $\sqrt\lambda$, by the
variance condition outside a small exceptional fraction.
For the remaining lists we have
$$
    \mathbb E_r |D|^2 \simeq 2\lambda,\qquad
    \Re\mathbb E_r |D|^2 w \simeq 2\rho\lambda
$$
where these errors are relative to $\lambda$. Indeed
use the isolated hits of Prime Profile §2, costing
$O(\epsilon_0^2)+o(1)$ in mean absolute error over starts
and rows for these bounded moments (the single-hit
expression on multiple hits costs their first moment).
The single-hit factor is $2-\Phi_s-\bar\Phi_s$.
The constant part gives the indicated main terms by
Prime Resonance (3) and the other terms vanish to
$o(1)$ in mean absolute error over starts by (1) here,
also valid with $\bar\Phi_s$ by its proof. Apply Markov.
The row large sieve on $\mathcal H_1$ has squared norm
$\le1+1/L_1$, giving (7).

The unconditional claim for the first list follows by Cauchy
and $10^{-4}+\sqrt{2\cdot.49}<1$. Let $v$ be the mass
where all three tests in (6) hold, and put
$Z=X+cY$. On the complement,
$$
     (\Re Z)_+\le |X-cY|+2\cdot10^{-4}.
$$
Indeed this is immediate if a real part is small, and
otherwise follows by squaring when the product test fails.

Suppose $v\le .18$. Let $z$ denote the second moment
of $(\Re Z)_+$ restricted to this complement. By (7),
$z\le .633$ and the full second moment is $\le6.979$,
with sufficiently small errors. Applying Cauchy on
both events gives
$$
 1+c\rho-o_*(1)\le\mathbb E\Re Z
      \le\sqrt{(1-v)z}+\sqrt{v(6.979-z)}
      \le\sqrt{.82\cdot.633}+\sqrt{.18(6.979-.633)}
      <1.791 .
$$
The middle bound uses monotonicity in $v,z$ in the
indicated ranges. But $1+c\rho>1.793$. This proves
(6).

## 8. How many denominators have matching coefficients?

Under the same assumptions as (6), at all but a fraction
$\delta$ of starts **at least 80 percent of the primes**
$p\in\mathcal P'$ each have a set satisfying (6) of
profile squared mass at least $10^{-7}(4J/p)$.
In particular each of these denominators contributes
$\gg\sqrt N$ such frequencies, by the pointwise
profile bound. The omission estimates at both signs
are again included.

Indeed assign prime $p$ probability $(4J/p)/\lambda$
and conditionally give each retained $\theta=a/p$
weight $|\beta_\theta|^2/(4J/p)$. Complete this conditional
law by zeros. The proof of the first moments in (7)
in fact gives
$$
   \mathbb E_p\left|\mathbb E[Z\mid p]-(1+c\rho)\right|
                                               =o_*(1)
$$
at all but a small fraction of starts. The supremum and
absolute value in (3) were taken before averaging in $p$,
the deletion costs were controlled in absolute value,
and the missing squared mass was arbitrarily small in
total with a nonnegative deficit at each prime.

If the primes failing this assertion have total probability
$b$, restrict the first moment to those primes and split
according to (6) as in §7. By Cauchy,
$$
  1.793b-o_*(1)\le
                     \sqrt{.633 b}+\sqrt{6.979\cdot10^{-7} b}.
$$
This implies $b<.198$ for sufficiently small errors.
Since all primes lie in the base interval of relative
width $\epsilon_0$, their unweighted exceptional proportion
is at most $(1+\epsilon_0)b<.2$ as claimed.
