# The full leading Fourier exponent for polynomial observations

At one of every $l+1$ consecutive starts, **all** normalized
linear combinations of $l$ fixed translates of the actual
list reach at least the leading Fourier exponent of the omission,
up to an arbitrary fractional loss, at a selectable rank.
For instance, a common start works on every frequency class
modulo $l$ when $l$ divides the number of rows. We also allow
bounded-degree Laurent polynomials of the same translates,
grouping frequencies before sorting and deleting bins.

We combine [Single Hit §2](paired-intact-single-hit.md) with
a positive weight on the actual rows. Each label receives
many prime divisors sampled independently from disjoint
pools. The sampling probabilities make the first several
moments of the prime phases vanish. After expanding the
weight, terms using few primes have negligible contribution.
The remaining terms give enough denominators to apply
[Incidence](paired-intact-incidence.md).

## 1. Result

Use the original odd pairing and legal parameters of
Incidence §1. In particular
$$
 \begin{gathered}
  m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad T=\sqrt B,
  \quad N=\lfloor X^{.8}\rfloor,\qquad
  j=\lfloor\log_2(X/(m\exp(uT)))\rfloor,\\
             Y=X2^{-j}=m\exp(uT+O(1))
 \end{gathered}
$$
for fixed $u>0$.
For any row list $g$ sort the magnitudes of its normalized
Fourier coefficients on the $N$-point grid in decreasing
order as $c_1(g),\dots,c_N(g)$ and put
$$
    E_s(g)=\sum_{a>s}c_a(g)^2,\qquad
    R_s(g)=\sum_a\min(a,s)c_a(g)^2.
$$
Use every integer
$$
    \exp(m e^{-V_0 T})\le n\le N,\qquad
    v=T^{-1}\ln(m/\ln n),\quad q=(u+v)/T,\quad Q=q\ln n
$$
for fixed $V_0>0$. Fix positive integers $l,D_*$.
Use the actual lists $f_t(r)=a_j(t,r)=e(D_j(t+2hr))$,
$N\le r<2N$. Take either set of translates
$$
 Z_t=(f_t(r+d_i))_{1\le i\le l},\qquad
 Z_t=(f_{t+\tau_i}(r))_{1\le i\le l}.
$$
In the first case $d_i$ are distinct cyclic row shifts,
in the second $\tau_i$ are distinct ordinary translates
with legal starts. Shifts are fixed through the block.

At one common start in **every** block of $l+1$ consecutive
starts and simultaneously for every Laurent polynomial
$$
    P(z)=\sum_{0<|a|_\infty\le D_*} c_a z^a,\qquad \max_a|c_a|=1,
$$
we have, for each fixed $0<\delta<1$,
$$
 \boxed{\displaystyle
      \max_{1\le s\le n}
      \left(\tfrac12\ln R_s(P(Z_t))-(1-\delta)q\ln s\right)
                         \ge c Q }                            \tag{1}
$$
for some $c=c(l,D_*,u,V_0,\delta)>0$ at large scales.
The original odd pairing is unchanged. The case $u=1/4$
uses the original cutoff $L$. The bound applies in particular to
every linear combination of the translates. Taking $l\mid N$
and all shifts by multiples of $N/l$, one common start
attains (1) on **every** residue class of frequencies
modulo $l$ by discrete Fourier inversion, up to a fixed
scaling. This does not prove a departure from the omission.

The rank attaining (1) may depend on the polynomial.
By harmonic summation one can replace $R_s$ by $s E_s$
with $s<n$, changing $c$ by an arbitrarily small fixed loss.
Indeed $R_s\le O_{l,D_*}(1)+(1+\ln n)\max_{1\le i<s}i E_i$.
Then $\ln s\gg Q$ since $E_s$ is bounded. Throughout that
range replacing $n$ by $s$ in $q$ changes it by
$O(\ln B/B)=o(q)$.

## 2. The elimination identity with bounded scalars

Assume (1) fails along a sequence. At each of the selected
$l+1$ times there is an observation $g=P(Z_t)$ of bounded
supremum norm satisfying, uniformly at $1\le s\le n$,
$$
        \tfrac12\ln R_s(g)\le (1-\delta)q\ln s+o(Q).           \tag{2}
$$
Use the edge construction of Single Hit §2 on one interval
$I$ of length $\ge N/(l+1)$ without cyclic wrap. For ordinary
translates it can be the entire interval of rows. The edge units
are $u_e=\overline{w_1(t_e)}^2$ at the fixed distinct physical
edge starts $t_e$, with $f_{t_e+1}=f_{t_e}^2 u_e$ by
integrality. On a subsequence fix the identification pattern and let
the coefficient vectors of the $l+1$ observations converge
to limits. Each limiting polynomial has a coefficient of
modulus one.

Apply Single Hit (5) using these fixed limiting polynomials and omitting zero coefficients.
All monomials in the edge units on the right have nonzero
exponent vector. In the resulting identity replace each observation
at its limit coefficients by the actual observation at that
scale. This changes the identity uniformly by $o(1)$,
since the observations differ uniformly by $o(1)$ and
only fixed polynomials on bounded inputs are involved.
In particular we do not need any estimate for a Fourier
norm of this replacement. Expanding the fixed polynomials
gives on $I$ an identity with finitely many terms
$$
            1=\sum_\nu C_\nu W_\nu A_\nu+o(1),\qquad |C_\nu|=O(1).       \tag{3}
$$
Here $A_\nu$ is a bounded product of observations and their
conjugates, including a possible empty product, and
$W_\nu$ is a fixed integral monomial with nonzero exponent in the edge units.
Merge all physical labels at the edges. They are distinct
$z_\lambda=t'_\lambda+2hr$ in $[X,5X]$ on $I$,
$1\le\lambda\le b$ for bounded $b$. We have
$$
        W_\nu=e\left((Y/X)\sum_{\lambda=1}^b
                              a_{\nu\lambda} V(z_\lambda)\right)
$$
for bounded integers $a_{\nu\lambda}$ not all zero at each $\nu$.
Indeed the earliest edge with nonzero exponent contributes
an unopposed first label since $h,G>0$.

## 3. Independent pools with prescribed first moments

Freeze $z_\lambda/X$ at one row of $I$ and put
$$
       C_\lambda^* = Y(z_\lambda/X)_{\rm frozen}
                  \prod_{p\mid 2h,\ p\mid z_\lambda}(1-1/p).
$$
The fixed factors give $Y/B\ll C_\lambda^*\ll Y$.
Put $k=\lfloor\ln n/(100 b B)\rfloor$, so $k\to\infty$.
For each label take $k$ disjoint prime pools. All $bk$ pools
are disjoint, the primes do not divide $2h$ or any difference
of distinct labels, and at label $\lambda$ each pool admits
a probability distribution on primes satisfying
$$
  C_\lambda^*/2\le p\le C_\lambda^*,\qquad
  \mathbb E e(a C_\lambda^*/p)=0\quad(1\le |a|\le A),\qquad
  \max_p\Pr(p)\le \exp(-(u+v)T+O(\ln B)),                     \tag{4}
$$
where $A=\max_{\nu,\lambda}|a_{\nu\lambda}|$.

Indeed take the real $2A$-vector of cosines and sines at
frequencies $1,\ldots,A$. Its values at the equally spaced
$2A+1$ midpoints on $[1,2]$ have zero average and are affinely
independent by discrete Fourier inversion. Thus their convex
hull contains zero in its interior. The same holds for the
averages on any nonempty subsets of sufficiently small disjoint
neighborhoods of those midpoints. Use one such neighborhood
per midpoint for $C_\lambda^*/p$. Each contains
$\gg Y/B^2$ available primes by the prime number theorem,
since the exclusions cost only $O(m)$ primes.
Reserve the same number $\asymp Y/(B^2 k)$ for every pool
and midpoint by greedy selection with sufficiently small
implied constant. Use convex combinations of their uniform
distributions. This proves (4) since
$\ln(Y/(B^2 k))=(u+v)T+O(\ln B)$.

Draw one prime per pool independently. Denote by $\mathbf p$
the vector of draws, by $D$ their product and by $\lambda(p)$
the label at a chosen prime. Write
$$
          L_{\mathbf p}(r)=\prod_{p\mid D}
                     p\,\mathbf1_{p\mid z_{\lambda(p)}} .
$$
Then $D\le n^{.02}$ and each $L_{\mathbf p}$ is $D$ times
one residue indicator modulo $D$.

## 4. Actual weighted rows

Use a nonnegative smoothing weight $\psi\le1$ supported on
$I$, of mean $\gg_l1$, total variation at most two, and
$$
       |\mathbb E_r\psi(r)e(\theta r)|\le(C_l/m)^m
                  \quad\text{when }\|\theta\|>m^2/N.
$$
Take the convolution from [Energy §3](paired-intact-wiener-energy.md)
on $I$ with short width $\lfloor |I|/(4m)\rfloor$.
Thus $\mathbb E_r\psi L_{\mathbf p}=\mathbb E_r\psi+O(D/N)$
by progression counting and partial summation.

At each fixed choice of primes, uniformly,
$$
      \mathbb E_r \psi L_{\mathbf p}
                         |W_\nu-W_\nu^*(\mathbf p)|=o(1),
 \quad W_\nu^*(\mathbf p)=e\left(c_{\nu0}-
          \sum_\lambda a_{\nu\lambda}C_\lambda^*
                   \prod_{\lambda(p)=\lambda}(1-1/p)\right)   \tag{5}
$$
for a constant $c_{\nu0}$ independent of the draws.
Indeed use the proper-divisor identity from [Wiener §2](paired-intact-wiener.md),
$V(z)=zF_P(z)-\mathbf1_{(z,\Pi)=1}-\varphi(z)$
with the usual sieve cutoff $P=m/10$, and freeze all real
affine factors at cost $O(YNh/X)=o(1)$.
The first two terms give $c_{\nu0}$. The selected primes hit
exactly their assigned labels. Other variable primes through
$U=m\exp((u+1)T)$ hit any label with total weighted mass
$O_b(\sum_{P<p\le U}1/p+UD/N)=o(1)$ by CRT and Mertens.
Primes above $U$ affect the turns by at most
$$
         O_b\left(Y\sum_{U<p\le5X}(p^{-2}+D/(Np))\right)=o(1)
$$
in weighted mean. This gives (5).

By (3), (5), and positivity of the test, some $\nu$ satisfies
$$
       \left|\mathbb E_{\mathbf p} W_\nu^*(\mathbf p)
                      \mathbb E_r\psi L_{\mathbf p} A_\nu\right|
                                                    \gg 1.     \tag{6}
$$

## 5. Low-order parts disappear

Expand
$$
 L_{\mathbf p}=\prod_{p\mid D}(1+(p\,\mathbf1_{p\mid
                     z_{\lambda(p)}}-1))
              =\sum_H L_{\mathbf p,H},
$$
where $H$ is a subset of the $bk$ pools and its term is
the product of centered factors at these pools.
We have $\mathbb E_r|L_{\mathbf p,H}|\le 2^{|H|+1}$
by expanding absolute majorants and using residue counts.
For terms with $|H|<k/2$, fix the draws in $H$.
Then
$$
             |\mathbb E(W_\nu^*\mid\mathbf p_H)|
                                  \le\exp(-\Omega(Q)).          \tag{7}
$$
Indeed choose an active label $\lambda$ for $\nu$ and condition
on every remaining draw except those at this label. At least
$k/2$ of its primes are still free. Put $c=a_{\nu\lambda}C_\lambda^*$.
Factor out $e(c/p)$ at each free prime. It has mean zero
by (4). In the residual unit replace each free $1/p$ by
$z_p/p$ both in the product and the subtracted linear term.
On the complex polydisk $|z_p|\le R=\exp(uT/8)$ its modulus
is at most $\exp(o(k))$ since the linear coefficients in
the phase are $O(k/C_\lambda^*)$, and the higher terms
cost $O(k^2 R^2/C_\lambda^*)=o(k)$ by $kR^2/C_\lambda^*=o(1)$.

Any Taylor term missing one of these variables disappears
after averaging with the removed factors, because it is
independent of that prime. Cauchy's coefficient estimates
thus bound the mean by $\exp(o(k))(R-1)^{-k/2}$.
This proves (7), as $kT\asymp Q$. Consequently all such
terms in (6) together cost $o(1)$ since $2^{O(bk)}=\exp(o(Q))$.

For some fixed $H$ with $k/2\le k'=|H|\le bk$ we must have
$$
        |\mathbb E_r\psi L_{\mathbf p,H} A_\nu|
                                             \ge\exp(-o(Q))    \tag{8}
$$
for a set of choices $\mathbf p_H$ of probability
$\ge\exp(-o(Q))$. Indeed apply the triangle inequality
and the preceding absolute upper bound $\exp(O(k))$
per choice. Put $Q_H=k'(u+v)T$, so $Q_H\asymp Q$.
By (4) and disjointness of the pools the number of
distinct products $D_H$ of these $k'$ primes satisfying
(8) is at least $\exp(Q_H-o(Q))$.

## 6. Incidence with the actual observations

Write $A_\nu$ as a product of $d$ observations or their
conjugates $g_i$, $d$ bounded. Replace them by their
top $n$ terms $F_i$ on the original Fourier grid.
As in Incidence §3 this costs at most
$n^{-1/2}\exp(O(Q))$ in normalized row $L^2$ by (2)
and Cauchy with harmonic weights. Specifically
$\|F_i\|_A\le\sqrt{(1+\ln n)R_n(g_i)}$ for the sum
of Fourier magnitudes and
$\|g_i-F_i\|_2\le\sqrt{R_n(g_i)/n}$. Telescope the
product using these bounds and the uniform bounds on $g_i$.
Since $\|L_{\mathbf p,H}\|_\infty
\le D_H\le n^{.02}$, (8) persists.
The expansion of $L_{\mathbf p,H}$ uses exactly the
primitive fractions of denominator $D_H$, all with
coefficient magnitude one. Using the Fourier decay of
$\psi$, at every retained product we therefore have
$$
     \sum_{\|\sum x_i/N-a/D_H\|\le m^2/N,\ (a,D_H)=1}
                         \prod_i|\widehat F_i(x_i)|\ge e^{-o(Q)}.
$$
The numerator $a$ is taken modulo $D_H$ in this sum.
Indeed far contributions are at most
$(C_l/m)^m D_H\exp(O(Q))$. This also rules out $d=0$.
Each tuple determines at most one fraction across all
products since their denominators are $\le N^{.02}$.

Sample such a product uniformly, then the tuple proportionally
to the displayed weights. Let $\mathcal D$ be its prime set.
All primes used lie below $C Y$ for a fixed $C$, and
$\ln(CY/k')=(u+v)T+O(\ln B)$. Consequently
$$
       H(\mathcal D)=Q_H+o(Q),\qquad
       H(\mathbf X)+\sum_i\mathbb E\ln|\widehat F_i(X_i)|
                                              \ge Q_H-o(Q).
$$
This is exactly the entropy calculation of Incidence (4),
using the uniform choice of product in the first step.
As there the total correlation $\mathcal I$ is $O(Q)$
by Jensen and $\|F_i\|_A\le\exp(O(Q))$.

Apply Incidence §4. The same argument gives
$$
                \mathcal I\ge q\sum_i H(X_i)-Q_H-o(Q).
$$
Indeed all primes have $\ln p=B+O(T)$, $k'\asymp \ln n/B$,
$k'(u+v)T=Q_H$, and the denominators are below $N^{.02}$.
Thus after $B^{1/4}$ conditional draws the common prime
intersection has expected size at least $H(X_i)/B-o(k')$,
and the predicted-set entropy calculation is unchanged.

But by (2) and the harmonic comparison for ranks in
[Full §4](paired-intact-incidence-full.md),
$$
 H(X_i)+\mathbb E\ln|\widehat F_i(X_i)|
              \le (1-\delta)q H(X_i)+o(Q).
$$
Here if $s$ is the random rank, use $s^2 c_s^2\le2R_s$ by monotonicity
and $H(X_i)\le\mathbb E\ln s+\ln(1+\ln n)$.
Summing gives
$$
       Q_H+\mathcal I
          \le (1-\delta)q\sum_i H(X_i)+o(Q)
          \le (1-\delta)(Q_H+\mathcal I)+o(Q),
$$
a contradiction since $Q_H\asymp Q$. This proves (1).

## 7. Grouped frequencies and deletions

For any fixed common integer $1\le D_1\le N/n$, (1) and
its tail version remain valid for the grouped energies of
[Frequency Bins §1](paired-intact-frequency-bins.md)
using $D_1$. The same good start works for all polynomials
and all bin offsets and allows deletion of any
$\exp(c'Q)$ whole bins for some $c'>0$. The good start
may depend on $D_1$. In particular if $n\mid N$, taking
$D_1=N/n$ gives arbitrary cosets modulo $n$.

### Local lists

Put $W=\lfloor n/(3(l+1))\rfloor$.
On each progression of the original rows
$$
             r=r_0+D_1y,\qquad 0\le y<W,
$$
lying in the no-wrap piece $I$, take the local observations
$\chi(y)P(Z_t(r))$ with the outer taper $\chi$ of Energy (6)
of length $W$. Then (1) holds for these local lists on the
$W$-point Fourier grid, with $1\le s\le W$ and using $q,Q$
as given. Indeed replacing $n$ by $W$ affects the right scale
by $o(Q)$, with at most a fixed enlargement of $V_0$.

To verify this claim use §§2–6 on this progression.
The local labels have stride $2hD_1$. Include the prime
divisors of $D_1$ in the fixed factors and omit them from
the pools as in Frequency Bins §2. The exclusions cost
$O(m)$ primes and the fixed product remains $\gg1/B$
by Mertens, because primes above $P$ dividing $D_1$ have
reciprocal sum $O(1/B)$ by $\ln D_1=O(m)$.
The drift and all pool sizes remain as before.

Take the inner weight $\psi$ in §4 supported in a fixed
subinterval of length $\gg W$ where $\chi=1$, possible
by the convolution formula in Energy (6). Thus identity (3)
is valid for the local observations on the required sample.
Use $W$ instead of $N$ in the row counts of §4. The
estimates persist since the selected product $D\le W^{.02}$
and $m^{O(1)}=W^{o(1)}$. This also permits the same
separation and smoothing in §6. Thus the proof applies
unchanged with these modifications.

### Transfer to the grouped energies

Each block has a proportion $\gg_l1$ of cyclic origins
$r_0\bmod N$ for which the progression lies in $I$, since
$D_1 W\le N/(3(l+1))$. Choose any polynomial and bin
offset per time in the block. At each such origin some
time satisfies the local assertion. Round the rank up
to the next power of two capped at $W$, losing $O(1)$.
One common time and rank thus work on a fraction
$\gg_l1/\ln W$ of cyclic origins. Apply Frequency Bins (3)
with no deletion. Its proof uses $W\asymp_l n$ and bounded
observations, both valid here, so the right side has at most
polynomial losses in $m$. This proves the grouped claim
before deletion by $O(\ln m)=o(Q)$. Since the choices at each
time were arbitrary, this also gives one common time for
all of them by contradiction.

Finally deleting $M$ bins reduces the grouped $R_s$ by at
most $M\|g\|_2^2$, by writing $R_s$ as a sum of tails and
noting that the new $E_i$ is at least the old $E_{i+M}$.
This permits the stated number of deletions after decreasing
the constant. The tail conclusion follows as in §1.

## 8. All but a bounded number of starts

In any fixed block of $H_0\ge l+1$ starts, (1) and the
conclusions of §7 hold at **all but at most $l$ starts**,
with the positive constants now allowed to depend on $H_0$.
One may also require each good start to work simultaneously
in §7 for every admissible integer stride
$$
            D_1=D_0 a/b,\qquad 1\le a,b\le n^{o(1)}
$$
with $a,b$ integers, for one prescribed base stride $D_0$.
The upper bounds use any specified subpower rate.

Indeed choose any $l+1$ putative exceptional times in
the block. In Single Hit §2 use paths of length $H_0-1$
and just the chosen times. The same proof of (5) there
applies. In each component $c$ a position is still available
at most $l_c$ times, where $l_c$ translates belong to the
component. Thus positions chosen one per component could
meet at most $\sum_c l_c=l$ rows of the matrix there,
giving the same strict rank inequality. All patterns and
numbers of labels remain bounded, so §§2–7 apply.

For the simultaneous choice take one failing measurement
per exceptional time and put $D'$ equal to the least common
multiple of their strides. Then $R=\max D'/D_1=n^{o(1)}$,
since $D_0$ times the product of the chosen numerators
is a common multiple. Use §7 with common stride $D'$ and
baseline $n'=\lfloor n/R\rfloor$, for which $D'n'\le N$.
The new $q'$ is at least $q$ and $Q'=(1-o(1))Q$.
Each original bin in $D_1 s/N$ maps to an arc of length
at most $R/n\le1/n'$ in $D's/N$, all that the proof of
Frequency Bins (3) needs. Thus the same averaging proves
the conclusion, first before deletion and then with deletion
as at the end of §7.
