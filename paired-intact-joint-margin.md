# Common rows at the starts with a discrete margin

The discrete margin compares two full cosine means for the intact
odd pairing at frequency one. We can require a row by row gain
at **both** references on the same set of at least
$N(\ln m)^{1-o(1)}/m$ rows, at every counted start. The comparison
still allows exact agreement.

The proof first bounds the sum of chord lengths after fitting a
periodic model to a narrow family of step primes.
Two coprime steps transfer this bound to every step. We then count
rows by following the signs of the two discrepancies between rare
large changes. This leaves few enough exceptional starts to use
the fixed discrete margin on the full family of tested primes.

## 1. Joint result

Use the retained strict pairs, cells with first scale $X$, scan
interval $I$, and trials at scales $x$ in the cell from
[Prime Margin §1](paired-intact-prime-margin.md#1-the-trial-and-the-bounds).
In particular $m$ is the bit length of $X$,
$B=\ln m$, $M=m^3$, $H=2\prod_{q\le m/10}q$ with the product over
primes, $h=pH$ for a legal prime $p\in[M,2M]$,
$N=\lfloor x^{.8}\rfloor$, $R=2N-1$, and
$T=MH\lfloor X^{.8}\rfloor$. We keep the whole interval of
rows $N\le r\le R$. For the gap $F$, short cutoff
$L=L_x=\lfloor\log_2(x/(m e^{\sqrt B/4}))\rfloor$ and
$\Delta_a f(t)=f(t+a)-f(t)$ write
$$
 V(z)=\sum_{\substack{1<j<z,\ j\mid z\\(z/j,H)=1}}\varphi(j),
 \qquad
 D_k(t)=\sum_{a=1}^k2^{-a}\Delta_h\Delta_F V(t+a)
                         \qquad(k=L,m,\infty).
$$
The actual and complete turns and their comparisons are
$$
 \begin{aligned}
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),\\
 g_{i,p}(t,r)&=\cos(2\pi(A_{r,i}(t)-Y_{r,i}(t)))
                       -\cos(2\pi A_{r,i}(t)),\\
 g_{i,p}(t)&=\mathbb E_r g_{i,p}(t,r),\qquad
 H_i(t)=\mathbb E_r\|Y_{r,i}(t)\| .
 \end{aligned}
$$
Here $i=0,1$, $\|\cdot\|$ is distance to the integers and the
row mean is uniform.
Use the prescriptions $\mathcal L_p(t)\subset[N,R]$ of
[Programmed §1](paired-intact-programmed.md#1-the-count), with
at most $b_0$ pairs $(t,a)$ for any one value of $t+2ah$ with
$a\in\mathcal L_p(t)$. Write $d=\lceil\log_2N\rceil$ and
$$
 \begin{aligned}
  C_p(t)&=H_0(t)+H_1(t)+\max_{a\in\mathcal L_p(t)}
                \|Y_{a,0}(t)\|+\|Y_{R,0}(t-d)\|,\\
  \chi_p(t)&=\mathbf1_{\{H_0(t)+H_1(t)>0\}},
 \end{aligned}
$$
taking the empty maximum to be zero. Use the fraction $f_m$ and
the coefficient $\Lambda_{\rm a}(t)$ of
[Row Set §1](paired-intact-row-set.md#1-statements) for this trial.

Say a prime works with margin $\lambda$ at a scale if, for
every such prescription, at least $cM/B$ starts $t\in I$ at
pairwise distances at least $H$ satisfy **both**
$$
 \boxed{\displaystyle
 g_{i,p}(t)\ge\frac{\lambda}{N}\chi_p(t)+c C_p(t)
                                  \qquad(i=0,1)}               \tag{1}
$$
and
$$
 \boxed{\displaystyle
 \#\{r:g_{i,p}(t,r)\ge c\Lambda_{\rm a}(t)\|Y_{r,i}(t)\|
                       \text{ for }i=0,1\}\ge f_m N.}          \tag{2}
$$
Starts may depend on the prime, scale and prescription, and the
set of rows in (2) may depend on the start.

**Theorem.** Fix $0<\eta,\delta,\xi<1$ and a positive integer
$b_0$. There are constants $C\ll1/\eta$ and
$c=c(\eta,\delta,\xi,b_0)>0$ such that in arbitrarily late cells
at least a $1-\delta$ proportion of the retained strict pairs
have the following properties.

* There is a set $\mathcal G$ of legal primes containing at
  least a $1-\eta$ proportion of the legal primes in **every**
  interval of length at least $\xi M$ in $[M,2M]$. Each prime
  in $\mathcal G$ works with margin $2^{-C\sqrt B}$ throughout
  the cell.
* In every interval of length at least $\xi M$ in $[M,2M]$,
  for each short cutoff attained in the cell, at least $.030$
  of the **legal primes in the interval** belong to $\mathcal G$
  and work with margin $1.101$ at every scale with that cutoff.
* In every such interval at least $.005$ of its legal primes
  belong to $\mathcal G$ and work with margin $1.101$ throughout
  the cell, including any change of cutoff.

The same $\mathcal G$ may also be required to satisfy the
conclusions of [Row Set Theorems 2 and 3](paired-intact-row-set.md#11-separated-starts-with-prescribed-variation)
throughout the cell, with possibly different sets of starts.

By the [exact identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
rationality gives $\chi_p=C_p=g_{i,p}=0$ eventually and all rows
qualify. Irrationality would give $\chi_p=1$ everywhere. The
argument does not establish that any discrepancy is nonzero.

## 2. Selecting the primes

We prove the following assertions on common cells and pairs,
temporarily allowing separate sets of primes.

1. The margin $2^{-C\sqrt B}$ works throughout the cell for
   all but at most an $\eta_0=\min(\eta/3,10^{-6})$ fraction
   of the legal primes in each interval of length at least
   $\xi M$ in $[M,2M]$.
2. The margin $1.101$ works in the two interval assertions
   with proportions $.0301$ and $.00501$, respectively, without
   a condition of membership in $\mathcal G$.
3. The conclusions of Row Set Theorems 2 and 3 hold together
   for all but at most an $\eta_0\xi$ fraction of all legal primes.

Indeed take $\mathcal G$ to be the intersection of the prime
sets in 1 and 3. By the prime number theorem and the uniform
$O(m^2/B)$ bound for illegal primes, each interval contains at
least $\xi/2$ of all legal primes for large $m$. Thus restricting
to $\mathcal G$ loses at most $3\eta_0$ of its legal primes, even
when the additional test in 2 uses only one cutoff.

### The moving test on a prime interval

For assertion 1 use [Moving §2](paired-intact-moving.md#2-a-semicircle-test-at-a-moving-prime)
with $a_0=\eta_0/10^4$ and put $C=C_0+1$ there. In any interval
of length $\ell\ge\xi M$ in $[M,2M]$ the number of exceptional primes
in Moving (2) is at most $a_0 \ell/B$, with $C_0\ll1/a_0$ independent
of $\xi$.

In fact sample the step variable with the weight $\nu$ of Moving
on the specified interval. By Moving (3) the total mass is
$\ell/G+O(D_{\rm s}^4)$, where $G\asymp B$ and
$D_{\rm s}=\lfloor m^{.05}\rfloor$ is the sieve cutoff.
The residue probabilities there have rounding error
$O(GD_{\rm s}^4/\ell)$, still $o(m^{-5/2})$, and the second
moment error $m^{2+o(1)}GD_{\rm s}^4/\ell$ is still $o(1)$.
These are the only changes in Moving (4) and in the bound for the
other input primes. The estimate in Moving (7) counts the
possible *divisors* of a label on the original dyadic bands,
independently of the step interval. The final failure probability
can therefore be made smaller than the same absolute multiple
of $a_0$. Since $\nu$ equals one at the primes and has total
mass $O(\ell/B)$ with absolute constant, this proves the stated
version.

### Failure and the common model

Suppose the conjunction of the three assertions is false. As in
[Moving §3](paired-intact-moving.md#3-failure-and-the-periodic-model),
take $c_m\downarrow0$ slowly enough that in every late cell
at least a $\delta$ fraction of pairs fail at coefficient $c_m$.
For each such pair fix one failed assertion. For assertions 1
and 2 take also a failed prime interval, and a cutoff in the
single-cutoff case. At each failed prime choose a failing scale
and prescription. For the two margin assertions select a family
$\mathcal P$ as follows.

* In assertion 1 use the common cutoff and product band selection
  in Moving §3 on the failed primes of this interval. There are
  at most two cutoffs and 120 bands of ratio $1.01$ for $pN_p$,
  with $N_p$ the chosen row count. Since the interval contains
  $(1+o(1))\ell/(3B)$ legal primes, one choice gives at least
  $2a_0 \ell/B$ failed primes.
* In assertion 2 use [Prime Margin §3](paired-intact-prime-margin.md#3-finding-a-sparse-set-of-large-changes),
  subdividing the interval into 200 equal bands. Keep all
  failed primes of a band with failed proportion at least
  $1-.0301$ or $1-.00501$, respectively. Their product ratio
  is again at most $1.01$.

Write $K_{\rm m}=\lfloor M/B\rfloor$. In either case
$|\mathcal P|\gg_{\eta,\xi} K_{\rm m}$. At each such prime mark
intervals of radius $H$ centered on a maximal $H$-separated set
of **joint** successes of (1) and (2) with the chosen data.
Their union $B_p$ covers all successes. If $k_1$ denotes the
maximum number of intervals per prime, $k_1=o(K_{\rm m})$ and
$|B_p|=O(k_1H)=o(N_p)$.

Temporarily remove the negligible exceptional family of Row Set
§8 and retain a fixed positive fraction $\mathcal Q\subset\mathcal P$
with common cutoff and $pN_p$ in a band of ratio $1+10^{-11}$.
For pairs failing assertion 3 use the selection and marking of
[Row Set §§11–12](paired-intact-row-set.md#12-programmed-counts-with-the-same-row-requirement)
itself. This gives a positive fraction of failed primes for
every chosen pair throughout the sequence of late cells.

Use the model and transport of Row Set §11 on these families.
For assertions 1 and 2 the extra term in (1) is at most
$1.101/N_p=o(1)$, so the same limiting argument applies.
In particular if both signed gains have strictly positive
limiting lower bounds, the common row count must fail off the
marks. Each translated test sees a negligible proportion of
marks by the cardinality bound above. The transport uses the
resulting model estimates for the entire sequence, allowing
the failed assertion to vary by pair. Thus all late failures
have trivial parity $\Xi=1$.

At pairs retained for assertion 3 the rest of Row Set §§11–12
now applies up to the final overlap argument. This excludes
the failure from Theorem 2 and the first count of Theorem 3.
The remaining type gives [Programmed (14)](paired-intact-programmed.md#4-locating-the-large-chords)
on the middle three fifths of the middle half of $I$. We
will obtain the same bound for assertions 1 and 2 before
using overlap.

## 3. From two primes to every step

Consider a failure of assertion 1 or 2. Use the unit field
$U$ from Row Set (15) for the family $\mathcal Q$. For
$x_p(z)=U(z+pH)/U(z)$ and $l_p=|1-x_p|$, we have
$$
 x_p(z+1)=x_p(z)^2,\qquad
 e(Y_{r,i}(t))=x_p(t+2rh)\overline{x_p(t+ih)}                 \tag{3}
$$
with $e(v)=\exp(2\pi\mathrm i v)$. These identities hold for
**every** step prime, including outside $\mathcal Q$, by the
algebraic formula in Row Set (15) with $\Xi=1$.

Apply the preliminary tile estimate and both local improvements
of [Row Set §12](paired-intact-row-set.md#the-two-local-improvements-in-the-presence-of-marks)
to $\mathcal Q$. For $D=M\max_{q\in\mathcal Q}N_q$ the density
in these estimates is
$$
 \Delta(J_0)=\sup_{t_0\in J_0}\frac1D
   \sum_{|j|\le .005D/2}\mathbb E_{q\in\mathcal Q} l_q(t_0+jH).
$$
Use as final $J_0$ the middle $9/10$ of $I$ and take the middle
$19/20$ for the outer cuts. The two $100T$ enlargements and the
preliminary tile estimates fit on this strict interior. Each
mark now meets any given residue modulo $H$ at most three times,
so its contribution to the count on that residue stays bounded.
Here the exceptional vertex set of the tile argument
is formed with $\mathcal Q$. We only need a polynomial
bound through Row Set (35), so no smallness relative to
the later count for programming is required.
The terms from the marks still cost $O(k_1)$ in the
estimate for $D\Delta$ after division by the selector density.

In Row Set (33) with the prescribed charges, the extra
$1.101/N_p$ is absorbed by $O(f_m)$, giving initial density
$O(f_m+k_1/D)=O(f_m)$ on the full enlargement. In each local
improvement use Row Set (28) on all but at most two times of
the selected window. On a surviving window the marks have
been excluded. Thus wherever (2) holds, (1) fails. The only
change on the right of Row Set (28) is an additive $O(1/N_p)$.
The allowance of two missed times, the angular
estimate with these misses and the prescribed deletions are
unchanged. More precisely, the forward count used for Row Set
(27b) still loses $O_\theta(\Delta_{\rm in}+m^{O(1)}/N_p)$
at any fixed threshold $\theta>0$, since the exceptional
vertices on a residue are polynomially many by the mark count.
This is $o(\delta_*)$ by the initial density and
$f_m=\delta_*/\ln B$, and remains so after the first step.

Summing the additive error directly over the source range
of size $O(D)$ with bounded weights, and dividing by
$\kappa=m^{-.05}$, gives in place of Row Set (35)
$$
   D\Delta_{\rm out}\ll
      D\kappa^{-1}(2^{-A}+1/\min_{q\in\mathcal Q}N_q)
                      +k_1+X^{-80}.
$$
At $A=\lfloor m^{.1}\rfloor$ this still gives exponentially
small density in $m^{.1}$, allowing the second application
with $A=3m$. Thus $D\Delta(J_0)\le m^{O(1)}$.

In particular on every progression of $H$-spaced sites
spanning at most $20T$ in the middle $7/8$ of $I$ we have
$$
             \sum_z l_p(z)\le m^{O(1)}
                   \qquad(M\le p\le 2M).                       \tag{4}
$$
First take any two different primes $q_1,q_2\in\mathcal Q$.
For each of them cover the progression, or any translate
by $O(M^2H)$, by a bounded number of the density intervals.
The cost to pass from the mean to an individual prime is
at most $2M$. For general $p$ take $p=a q_1+b q_2$ with
$|a|+|b|\le5M$ by choosing $a$ in a centered residue class
modulo $q_2$. Telescope $U(z+pH)-U(z)$ along these signed
steps and sum over $z$. All translated progressions are in
the enlarged range, proving (4).

Restore the full family $\mathcal P$, using this family
to define the exceptional vertex set in §5 afresh.
On the middle $4/5$
of $I$ we have
$$
    \mathcal A_p l_p(t):=\mathbb E_r l_p(t+2rh)
                                    \le m^{O(1)}/N_p          \tag{5}
$$
by (4), since the remote list is contained in such a
progression. In particular at every unmarked start
$$
                     \min(l_p(t),l_p(t+h))=o(1).              \tag{6}
$$
Indeed if both stayed bounded below, by (3), (5) and the
[remote omission law](paired-poisson.md#1-statements) the
signed gains would both be bounded below by positive constants.
Explicitly $g_{i,p}(t)=\rho\,l_p(t+ih)^2/2+o(1)$ with
$\rho=\exp(-1/(8\ln2))$, since the two reference tails are
$o(1)$. The atom of the omission law gives a positive fraction
of rows with remote omitted unit arbitrarily close to one,
and all but a vanishing fraction have $x_p(t+2rh)$ close
to one by (5). By continuity both individual gains would also
be bounded below on a fixed positive fraction of common rows.
This contradicts joint failure.

## 4. Counting common rows

Let $\mathcal Z_p$ consist of the sites $z$ in the middle
$7/8$ of $I$ with $l_p(z)>.01$. Covering each residue by the
progressions in (4) gives
$$
        |\mathcal Z_p|\le m^{O(1)}H(1+X/T)\le X^{.2+o(1)}.    \tag{7}
$$
Indeed $H=X^{.1/\ln2+o(1)}$ and $HX/T=X^{.2+o(1)}$.

At any start in the middle $4/5$ of $I$ for which
$[t,t+h]$ misses $\mathcal Z_p$, a fixed positive fraction
of rows give both individual gains with a fixed positive
multiplier on the distances. To prove this, write
$x_p(z)=e(\theta(z))$ in centered turns. The reference turns
are $a=\theta(t)$ and $2^h a$ by ordinary doubling without
wrapping. Along the remote list omit sites in $\mathcal Z_p$
and split between neighboring sites if the intervening
ordinary interval meets $\mathcal Z_p$. The intervening
intervals have disjoint interiors, so this uses
$O(1+|\mathcal Z_p|)$ deletions and splits. On each remaining
string $u_r=\theta(t+2rh)$ obeys $u_{r+1}=2^{2h}u_r$.
The two centered discrepancies are exactly $u_r-a$ and
$u_r-2^h a$ by (3) and the chord bound.

If $a\ne0$, at most one row per string can lie between the
reference values, including endpoints. Indeed a nonzero
$u_r$ keeps its sign and increases in modulus by $2^{2h}$
per row, whereas the ratio of reference moduli is only
$2^h$. Remove such a row and split there, also splitting
at any crossing between rows. For $a=0$ both discrepancies
already agree. On each final string they have one common
weak sign. Discard strings shorter than $X^{.3}$, losing
at most $X^{.5+o(1)}=o(N_p)$ rows in total by (7).
On every other string [Poisson §1](paired-poisson.md#1-statements)
gives a positive fraction of remote omitted turns of the
selected sign at distances $.02$ to $.03$ from zero.
This is uniform over the interval endpoints. The reference
tails are $o(1)$, so the sine identity
$2\sin(\pi y)\sin(\pi(y+2u))$ for the gain with centered
discrepancy $y$ and omitted turn $u$ gives the claim.
In particular (2) holds for all these starts.

## 5. Clipping and the last change

At an unmarked start in the preceding claim the signed
comparison must fail. In both assertions this implies
failure of (1) with $\lambda=1.101$. Apply
[Prime Margin (3)](paired-intact-prime-margin.md#clipping-before-summation)
at these starts. The witnessing reference has
$l_p(t+ih)=o(1)$ by the signed gain formula following (6).
Use the original marked term on $B_p$.
On all remaining starts in the middle $4/5$ of $I$ charge
just the nonnegative left side of that inequality as an
additional error, bounded by
$$
  \mathcal A_p\big((l_p^2/2-1.101)_+\big)(t)
                        \le\mathcal A_p l_p(t)\le m^{O(1)}/N_p .
$$
At a fixed residue modulo $H$, each $z\in\mathcal Z_p$
belongs to at most $p+1$ intervals $[t,t+h]$. By (7)
the extra cost per residue at one prime is therefore at most
$$
          (p+1)|\mathcal Z_p|\,m^{O(1)}/N_p\le X^{-.6+o(1)} .
$$
This bound also holds after summing with the geometric weights
of Prime Margin (4). Use (6) off the original marks in
the incident and active block estimates of that proof.
Those estimates do not require a further signed inequality
at individual starts. We obtain Prime
Margin (4)–(6), including the bound $o(K_{\rm m})$ on
the number of boxes of length $H$ meeting the exceptional
vertices $\mathcal B$ in the middle half $J$ of $I$.

Suppose that for some retained prime $l_p>.1$ at a site
in the middle three fifths of $J$ along a subsequence.
As in [Prime Margin §4](paired-intact-prime-margin.md#4-two-edges-at-the-last-large-change),
take the last large mean change $y$ before an interval
of length $50T$ with small changes.

* In assertion 2 use both neighboring edges and the arcs
  of Prime Margin §§4–5. The guaranteed prime proportions
  are $>.0308-o(1)$ for a single cutoff and $>.00507-o(1)$
  for the joint test. Thus both exceed the losses in our
  selection of $\mathcal P$, even after excluding
  $o(K_{\rm m})$ further primes. Prime Margin §6 gives
  $(1-o(1))K_{\rm m}$ candidate starts satisfying (1)
  for a selected prime at its failed scale and prescription.
* In assertion 1 use the common cutoff and the outgoing
  edges for all offsets through $\lceil C_0\sqrt B\rceil$,
  as in [Moving §§4–5](paired-intact-moving.md#the-common-outgoing-phases).
  The moving test on the chosen interval excludes at most
  $a_0 \ell/B$ primes, so a prime in $\mathcal P$ survives
  this and the $o(K_{\rm m})$ other exclusions. Moving (18)
  gives the same number of candidates satisfying (1) with
  the smaller margin.

In both cases the remaining candidates lie on a progression
of step $2h$. Discard a candidate if $[t,t+h]$ meets
$\mathcal B$ or $\mathcal B-h$. Each box of length $H$
touches at most one of these intervals, so this loses only
$o(K_{\rm m})$ more candidates. The intervals have padding
$2T$ in $J$. Thus every surviving interval misses
$\mathcal Z_p$ by Prime Margin (6), and §4 gives (2).
This works for either neighboring edge. We have found
$(1-o(1))K_{\rm m}$ joint successes separated by $2h$,
contradicting the chosen failure.

We have proved Programmed (14) for every remaining type
of failure. In each late cell we can therefore select
one such pair and prime with the chord bound throughout
the middle three fifths of $J$. The approximations in
[Programmed §7](paired-intact-programmed.md#7-the-last-row-and-the-two-counts)
agree across consecutive cells regardless of the type
selected. This forces rationality, in which case every
comparison holds eventually, a contradiction.
