# Intact signed lists at a change of prime cutoff

We bound a first harmonic with **every offset on both sides**
of the [original strict pair](paired-disjoint.md#1-the-statistic).
The mean here is over all consecutive starts, before the extra
difference between two progression indices. There is a choice
between two adjacent scales. The bound is compatible with rationality.

## 1. Result

Let $p$ tend to infinity through primes, put $m=10p$,
$X=2^{m-1}$ and take the two scales
$$
           X_-=X-1,\qquad X_+=X,\qquad m_-=m-1,\quad m_+=m .
$$
Use the original cutoff $P_s=m_s/10$ for $s\in\{-,+\}$ and
the corresponding proper-divisor sum $V_s$, length $L_s$ and
interval $I_s$ of consecutive starts $a=3n-3+j$. Write
$e(x)=\exp(2\pi i x)$. Put
$$
 Z_{s,k,G}(a)=\sum_{h=1}^k2^{-h}
               \big(V_s(a+G+h)-V_s(a+h)\big).
$$
For either scale use the groups from
[the controlled-gap construction](paired-gap-primes.md),
grouping active and inactive centers separately. Keep all pairs
of distinct centers within each group, larger center first, with
their original two unit signs and odd pairing. There are at least
$Xm^{-O(1)}$ such pairs at each scale.

**Theorem.** There are numbers $b_-,b_+\in[0,1]$ with
$$
                    b_-+b_+\le 1+O(m^{-1/24})
$$
such that for $s=-,+$, except for at most $X\exp(-m^{.01})$ pairs
at scale $X_s$, simultaneously for every $L_s\le k\le m_s$,
$$
       \left|\frac1{|I_s|}\sum_{a\in I_s}e(Z_{s,k,G}(a))\right|
                            \le b_s.                            \tag{1}
$$
In particular at one scale the upper bound is
$1/2+O(m^{-1/24})$ throughout, including every pair of almost
every group. All the original progression indices can replace
the initial index, by translating the interval at cost
$O(X^{-.2+.1/\ln 2+o(1)})$. The theorem also holds with a
common nonzero integer harmonic $|v|\le\exp(m^{.1})$ in (1), with
$b_s$ allowed to depend on $v$.

Here are additional weights allowed in (1). At each scale prescribe
in advance up to $\exp(m^{.005})$ functions of the form
$$
 F_s(a)=e\left(v\sum_{h=1}^{m_s}2^{-h}V_s(a+h)+\xi a+
                    \sum_{j=1}^r\beta_j V_s(a+w_j)\right),
 \quad r\le m^{.1},\quad X|\beta_j|\le\exp(2m^{.1}).              \tag{2}
$$
Here $\xi,\beta_j$ are real and the integer shifts have arguments
in $[X/2,5X]$ on the intervals used. Each prescribed family uses
the same $v$ as the other scale. We can replace the summand in
(1) by
$$
                    F_{s,1}(a+G)\overline{F_{s,2}(a)}           \tag{3}
$$
simultaneously for all choices from these families. Taking the
last terms of (2) to cancel the unwanted offsets gives (1).
For fixed $v$ these terms also allow omitted phases on either
side with prescribed shifts, including the exact infinite-list
comparison by geometric truncation. Indeed retaining
$\lceil m^{.09}\rceil$ more slots suffices with error smaller
than any power of $1/m$.

The proof restricts the spectrum of a large collection of gap
correlations to sums of few frequencies and small rational arcs.
The quotient of the two intact phases changes only at multiples
of $p$ apart from high offsets. Its slopes on different residue
classes modulo $p$ cannot belong to such a spectrum on more
than a small fraction of the starts.

Section 7 gives an anti-concentration consequence with adaptive
sets of arcs. For an individual gap common to both scales, Section 8
allows a union of $X^\eta$ arcs of radius $X^{-4\eta}$ for some
fixed $\eta>0$, with the preferred scale allowed to depend on $G$.

## 2. A consequence of the strict-gap construction

Use the cyclic group of order $M=|I_+|\asymp X$ with representatives
on the consecutive interval $I=I_+$. Give functions the normalized
inner product on the group, and write
$\widehat f(j)=\mathbb E_{a\in I} f(a)e(-ja/M)$.
Put $T=\exp(m^{.15})$ and
$$
 \mathcal A=\{j\bmod M:\ \|qj/M\|\le 4T/X
                        \text{ for some integer }1\le q\le T\}.
$$
This set contains zero and has $O(T^2)$ elements.

At either scale there is a positive measure $\lambda$ on the
group with mass $m^{O(1)}$, giving each gap at least its
multiplicity divided by $X$, and satisfying
$$
        \left|\sum_G\lambda(G)e(jG/M)\right|
                       \le m^{O(1)} T^{-1/2}\quad(j\notin\mathcal A).
                                                                  \tag{4}
$$
Use [the gap majorant](paired-gap-correlation.md#3-a-majorant-for-strict-gaps).
Here are the small adaptations. Append the activity bit to the keys
before forming groups in [the count of remainders](paired-one.md#3-paying-for-the-larger-gap-divisor),
losing at most a factor two in that error estimate. The construction
then uses only matches with both slots active or both inactive.
Cover all such matches on the lines of equal weighted sum instead
of selecting one pair per group. The mass argument uses the sum
of the lengths of the entire lines, each parameter point specifying
a single pair of centers. This covers all occurrences at the same
cost. The proof of the Fourier bound uses only $M\asymp X$ in
counting the exceptional frequencies, and its exceptional set
at $T$ is contained in the displayed $\mathcal A$ at both scales.
Increasing the mass by a constant covers the harmless change
from $X_-$ to $X$ in normalization.

For any subset of at least $X\exp(-2m^{.01})$ pairs, write $\nu$
for the probability distribution of its gaps with multiplicities.
Put $\delta=m^{-.05}$. There are $l\le m^{.12}$ frequencies $q_i$
such that
$$
 \left\{j:\left|\sum_G\nu(G)e(jG/M)\right|\ge\delta\right\}
 \ \subset\ \Lambda=\mathcal A+
             \left\{\sum_{i=1}^l\epsilon_i q_i:
                        \epsilon_i\in\{-1,0,1\}\right\}.          \tag{5}
$$
Indeed greedily choose frequencies from the left side with no
nontrivial signed sum in $\mathcal A$. Maximality gives (5)
since $\mathcal A$ is symmetric. If we could choose
$l=\lfloor m^{.12}\rfloor$, choose unit complex numbers $z_i$
making each corresponding mean positive real and put
$$
 R(G)=\prod_{i=1}^l(1+(\delta/2)\operatorname{Re}(z_i e(q_iG/M))).
$$
Jensen's inequality and $\ln(1+x)\ge x-x^2$ for $|x|\le1/2$
give $\mathbb E_\nu R\ge\exp(l\delta^2/4)$. Yet
$\nu\le\exp(2m^{.01})\lambda$ and all nonconstant terms of the
product have frequencies outside $\mathcal A$. By (4),
$$
 \mathbb E_\nu R\le \exp(2m^{.01})m^{O(1)}
                   \big(1+T^{-1/2}(1+\delta/2)^l\big).
$$
This contradicts the lower bound, since $l\delta^2\asymp m^{.02}$.

## 3. Large gap correlations force concentration

Use the same interval $I$ at both scales, replacing (3) by the
cyclic correlation
$$
         C_G=\mathbb E_{a\in I}F_{s,1}(a+G)\overline{F_{s,2}(a)}.
$$
The change is $O(m^{-1/24})$ since the interval endpoints differ
by $O(1)$ and $G\ll X/m^{1/24}$ in the groups. The functions on
the cyclic group are given by (2) on representatives in $I$.

Suppose more than $X\exp(-m^{.01})$ pairs have $|C_G|\ge b$
for some choices of (3). By pigeonholing the two functions and
the argument of $C_G$ in $\lceil m\rceil$ equal sectors, we obtain
a subset as in (5) with the functions fixed and
$|\mathbb E_\nu C_G|\ge b-O(m^{-2})$. By Fourier expansion,
$$
 \mathbb E_\nu C_G=\sum_j\widehat F_{s,1}(j)
         \overline{\widehat F_{s,2}(j)}
                   \sum_G\nu(G)e(jG/M).
$$
The contribution outside $\Lambda$ has modulus at most $\delta$
by (5) and Parseval. Cauchy–Schwarz on $\Lambda$ implies that
some $F_s$ of the two satisfies
$$
          \sum_{j\in\Lambda}|\widehat F_s(j)|^2
                                  \ge b-O(\delta).              \tag{6}
$$
The size of $\Lambda$ is at most $\exp(O(m^{.15}))$.

We next prove that for **any** two choices of (2), one per scale,
and **any** two sets of the form (5), the corresponding left sides
of (6) have sum at most $1+O(m^{-.1})$.

## 4. The quotient on residue classes

Let $W(a)=F_+(a)\overline{F_-(a)}$, $\xi=\xi_+-\xi_-$.
For $p\mid z$ one has
$$
             V_+(z)-V_-(z)=-(z/p) F_{P_-}(z)+\chi_-(z),
$$
where $F_P(z)=\prod_{l\le P,\ l\mid z}(1-1/l)$ over primes
and $\chi_-(z)$ indicates no prime through $P_-$ divides $z$.
This follows from the [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
For $p\nmid z$ the difference vanishes.

Write $1\le r\le p$ for the least positive offset with $p\mid a+r$.
In the common positions through $m-1$ the difference of the two
lists is supported on $h=r+jp$, $0\le j\le9$, omitting $h=m$
if it occurs. The extra final position at $m$ belongs with the
small coefficients of (2). For the first five common positions
the coefficient of $a$ in the angle, when divisibilities are
held fixed, is
$$
       A_r=-\frac{v}{p}\sum_{j=0}^4 2^{-r-jp} f_j,\qquad
                       f_j=F_{P_-}(a+r+jp).                      \tag{7}
$$
We give details of the approximation so that small errors remain
small after summing over both spectra.

Set $Y=\exp(m^{.20})$ and $K=\lceil m^{.20}\rceil$.
For each $r$, record all prime divisibility hits through $Y$ at
the common positions $r+jp$ and at all the arguments of the
extra terms in (2) and position $m$. There are $O(m^{.1})$ labels.
The data at $p$ are fixed in this class. For a term of small
coefficient use
$$
                  V_s(z)=z(F_{P_s}(z)-F_Y(z))-\chi_s(z)
                                      +O(Xm/Y).
$$
This follows by counting prime factors above $Y$. The replacement
in $W$ costs $O(\exp(-.9m^{.20}))$ uniformly for large $m$.
The remaining weight is a function of the record, an affine
phase in the real variable $a$ on each record.

Expand the point mass at the realized record through $K$
nonblank prime states, with $p$ held fixed. Specifically each
prime state contributes the point mass at blank plus the
difference to its actual point mass, and we keep products with
at most $K$ differences. For $u$ nonblank primes the total absolute
error is at most $3^{K+1}\binom{u}{K+1}$, by summing
$1+\sum_{j\le K}2^j\binom uj$ when $u>K$. In independent uniform
prime residues the mean count is $O(m^{.1}\ln m)$ by Mertens, so
the expected error is $\exp(-\Omega(m^{.20}\ln m))$ by the
factorial moment bound. Both the expansion and this error
majorant use single residue prescriptions with sum of absolute
coefficients at most $(1+O(m^{.1})Y)^{K+1}\le\exp(m^{.41})$.
Each modulus, including $p$, is also at most $\exp(m^{.41})$.
These claims follow since each prime has at most $O(m^{.1})$
nonblank states specifying one residue apiece, and the total
absolute mass of a difference is at most two. On the class for $r$
the frequency of each prescription differs from the independent
frequency by $O(p/X)$ by the Chinese remainder theorem. Thus
the same expansion works with mean absolute error
$O(\exp(-.8m^{.20}))$ on this class.

In every formal record appearing in the expansion,
the $f_j$ are positive rationals with numerators and denominators
at most $\exp(m^{.41})$, using the product formulas on that record.
The phase on its supporting class of some modulus $d\le\exp(m^{.41})$
has slope $\xi+A_r+E_r$ where
$$
                         |E_r|\le\exp(m^{.11})2^{-r-5p}.          \tag{8}
$$
Indeed all remaining common positions have offset at least $r+5p$,
and the other terms have total coefficient magnitude
$\ll m^{.1}\exp(2m^{.1})/X$. The denominator of $A_r$ divides
$2^{r+4p}D_r$ for some integer $D_r\le\exp(m^{.42})$.
Moreover, using the two-adic valuation on nonzero rationals,
$$
                        v_2(A_r)=-(r+4p)+O(m^{.42}).             \tag{9}
$$
All five summands in (7) are nonzero, and their valuations are
separated by $p-O(m^{.41})$. Thus the last one fixes the valuation.

## 5. Few classes can meet either difference spectrum

Let $\Lambda_+,\Lambda_-$ be the two sets from (5). Declare
$r$ exceptional if for some choices $j_\pm\in\Lambda_\pm$, some
$A_r$ allowed in (7) with the stated height bounds and some
$d\le\exp(m^{.41})$ one has
$$
         \left\|d\left(\xi+(j_--j_+)/M+A_r\right)\right\|
                                  \le 2^{-r-4.5p}.              \tag{10}
$$
There are $O(m^{.60})$ exceptional $r$.

To prove this, split $[1,p]$ into four intervals of length at most
$p/4+1$. In each one take a maximal selection of exceptional $r$
separated by at least $m^{.45}$. Suppose one selection contains
$n=\lceil m^{.15}\rceil$ members $r_i$, fixing witnesses to (10).
Each relation can be written
$$
       A_{r_i}+\xi+\sum_{h=1}^{l}c_{ih}\alpha_h
                 =R_i+O(2^{-r_i-4.5p}),                        \tag{11}
$$
where $l\le2m^{.12}$, the $\alpha_h$ are the generating frequencies
of the two signed spans divided by $M$, the integers $c_{ih}$ have
absolute value at most one, and each $R_i$ is rational of denominator
at most $\exp(m^{.42})$. Indeed the two terms in $\mathcal A$
give rationals of denominators at most $T$ up to $O(T/X)$ per
term, and (10) gives one rational of denominator at most $d$.
The resulting error is covered in (11).

There are $2^n>(2n+1)^{l+1}$ subsets of these indices for large $m$.
Pigeonhole their sums of vectors $(1,c_{i1},\ldots,c_{il})$.
Subtracting gives a nontrivial signed combination of (11) in
which $\xi$ and all generators cancel. Let $r_{\min},r_{\max}$
be the extreme offsets actually used. Its left side, the signed
sum of the $A_{r_i}$, has valuation $-r_{\max}-4p+O(m^{.42})$
by (9) and the separation. The signed sum of the $R_i$ has
denominator at most $\exp(O(m^{.57}))$. These rationals cannot
coincide. Clearing denominators, their distance is at least
$$
              2^{-r_{\max}-4p}\exp(-O(m^{.57})).
$$
Here the dyadic factors of the denominators in (7) use only
$2^{r_{\max}+4p}$ in common. The error in (11) is at most
$O(n2^{-r_{\min}-4.5p})$, strictly smaller by the interval width.
This contradiction bounds each separated selection by $n$, which
proves the exceptional count by maximality.

Write $\mathcal G\subset I$ for the complement of these classes.
For every $j_\pm\in\Lambda_\pm$,
$$
 \left|\mathbb E_{a\in I}\mathbf1_{\mathcal G}(a)
                  W(a)e((j_--j_+)a/M)\right|
                           \ll \exp(-.7m^{.20}).                \tag{12}
$$
Indeed on every retained class the shift of the slope in (8)
times the modulus is $o(2^{-r-4.5p})$. Apply the geometric sum
bound on each prescription. After normalization each term costs
$O(2^{r+4.5p}/X)$ before its coefficient. Summing the costs
$\exp(m^{.41})$ over all $p$ classes still gives exponential
decay in $m$ since $r+4.5p\le5.5p=.55m$. Restore the mean
approximation errors to get (12).

## 6. Adding the concentrated masses

Let $H_s$ be the orthogonal projection of $F_s$ onto $\Lambda_s$
and $E_s=\|H_s\|_2^2$. Then $E_s=\langle H_s,F_s\rangle$.
By (12), the inner product of $H_+$ and $W H_-$ restricted to
$\mathcal G$ is $o(m^{-1})$, by expansion and the bounds
$\|\widehat H_s\|_1\le\sqrt{|\Lambda_s|}\le\exp(O(m^{.15}))$.
Also $W F_-=F_+$, and the exceptional classes have proportion
$O(m^{-.40})$. Cauchy–Schwarz therefore gives
$$
 \begin{aligned}
 E_++E_-&=\langle H_++W H_-, F_+\rangle\\
 &\le\|\mathbf1_{\mathcal G}(H_++W H_-)\|_2+O(m^{-.20})\\
 &\le\sqrt{E_++E_-+o(m^{-1})}+O(m^{-.20}).
 \end{aligned}
$$
In particular $E_++E_-\le1+O(m^{-.20})$.

At each scale take the $(1+\lfloor X\exp(-m^{.01})\rfloor)$-th
largest value of the maximum modulus of the cyclic correlations
over the two prescribed functions. These ranks exist by the
supply estimate. Apply (6) at both scales, giving a sum of the
two ranked values at most $1+O(\delta)$. Restoring the interval
endpoints as in Section 3 proves (1) and (3).

The comparison uses the prime dividing the **change** of the
cutoff. It does not remove the affine contribution to $Z_{s,k,G}$
along the progression. In particular the argument does not
give the same cancellation after taking the additional difference
in $D_k$, or prove separation from the rational prediction.

## 7. Adaptive unions of short arcs

At one of the two scales, outside at most $X\exp(-m^{.01}/2)$
strict pairs, the fraction of starts $a\in I_s$ with
$$
                 Z_{s,k,G}(a)\bmod1\in\mathcal J
$$
is at most $1/2+O(m^{-1/24})$, for **every** $L_s\le k\le m_s$
and every union $\mathcal J$ of at most $\lfloor m^{.008}\rfloor$
circle arcs of radius $\exp(-m^{.009})$. The choice of lengths
and arcs may depend on the gap. This holds also for $k=\infty$.

Apply the theorem for each $1\le v\le \exp(m^{.009}/2)$. For the
infinite-list means truncate at $m_s+\lceil m^{.09}\rceil$,
absorbing these extra terms in (2). The error is smaller than
any power of $1/m$ even after multiplying by $v$. Remove the union
of all exceptional pairs, which costs at most the stated number
at each scale. Take any one remaining pair at each scale, with
its choices of length and arcs. Write $\mu_s$ for the resulting
probability measures on the circle before restricting to the arcs,
and $u_s$ for their masses on the chosen unions. Then
$$
         |\widehat\mu_+(v)|+|\widehat\mu_-(v)|
                      \le 1+O(m^{-1/24})
$$
throughout this frequency range.

Simultaneous approximation to the at most $2m^{.008}$ centers gives
$1\le q\le m^{6m^{.008}}$ with $\|q x\|\le m^{-3}$ at each
center $x$, by pigeonholing into boxes of side $m^{-3}$.
On every chosen arc the norm is then at most $2m^{-3}$, and
$mq\le\exp(m^{.009}/2)$ eventually. Use the nonnegative kernel
$$
                    K(x)=\left|\frac1m\sum_{j=0}^{m-1}
                                           e(j q x)\right|^2.
$$
It is at least $1-O(m^{-2})$ throughout the arcs, its Fourier
coefficients are nonnegative and sum to one, and its constant
coefficient is $1/m$. Consequently
$$
 (1-O(m^{-2}))(u_-+u_+)
       \le \int K\,d(\mu_-+\mu_+)
       \le 2/m+(1-1/m)(1+O(m^{-1/24})).
$$
The choices at the two scales were independent, so taking suprema
separately proves the assertion.

## 8. An individual common gap

There is a different conclusion if the preferred scale can depend
on the gap. Take any single $G$ from the controlled groups at $X_+$,
using the **same** integer $G$ in the formulas at both scales. In
fact the only gap conditions needed are $3m<G\le .075X$ and the
[prime exclusions](paired-gap-primes.md#1-lines-of-equal-weighted-sums)
in (1) of that note. Put $B=\ln m$, $d=\lfloor c\sqrt m\rfloor$
with a sufficiently small absolute $c>0$, and
$$
               \zeta_G=\mathbf1_{p\mid G}
                                        (\ln B/B)^{16}.
$$
At one of the two scales, uniformly for $L_s\le k\le m_s$
or $k=\infty$, the fraction of starts on which
$Z_{s,k,G}(a)$ lies modulo one in any union of at most
$\exp(d/4)$ arcs of radius $\exp(-d)$ is at most
$$
                       1/2+O(\zeta_G+\exp(-d/2)).             \tag{13}
$$
One may keep the same strict pair and depth at both scales
for $Xm^{-O(1)}$ pairs. In the groups constructed at $X_+$,
discard the groups meeting the $O(1)$ centers outside the center
interval at $X_-$. Use a common depth in the intersection of the
two depth ranges, which costs only $O(1)$ choices out of the
$\gg X/\ln X$ given by [the odd-position construction](strict-rectangles.md#2-prescribing-the-gap-divisor-and-the-odd-position).
The strict return and odd pairing concern the same positions and
depths. The smaller scale requires a divisor of the larger scale's
prescribed gap divisor, and the size bound $G=o(X)$ suffices at both.

In more detail, let $Z_s^*(a)$ denote $Z_{s,m_s,G}(a)$ plus at
most $10d$ terms $\beta V_s(a+w)$ with real $X|\beta|\le\exp(d)$
and arguments in $[X/2,5X]$. Choices may depend on $G$. There
is a set $\mathcal U\subset I$ independent of these corrections
and with relative complement $O(\zeta_G)$ such that
$$
 \left|\mathbb E_{a\in I}\mathbf1_{\mathcal U}(a)
                  e(v(Z_+^*(a)-Z_-^*(a)))\right|\ll\exp(-2d),
                  \qquad 1\le |v|\le\exp(d),                    \tag{14}
$$
for integer $v$. This covers all the finite lengths in (13),
and the infinite ones to the same accuracy by truncating at
$m_s+\lfloor4.9d\rfloor$, for error $O(\exp(-2d))$ within the
same number of terms.

### A sufficient set of starts

As in Section 4 write $r\in[1,p]$ for the least positive offset
at the lower endpoint. Choose $b\in[-p/2,p/2]$ with $p\mid G+b$.
Then in the common range of offsets through $m-1$, the change
of the cutoff is supported at the two sets
$$
         h=r+jp,\qquad h'=r+b+jp ,
$$
respectively, taking every integer $j$ giving an offset in range.
In particular both offsets occur at each $j=1,\ldots,8$.
If $b\ne0$, set $\mathcal U=I$. Otherwise, on the class for
$r$ consider the 16 arguments
$$
             a+r+jp,\quad a+G+r+b+jp,\qquad 1\le j\le8 .
$$
Take the primes $B^4<l\le P_-$ excluding all those dividing a
difference of these arguments. On the same side no prime in
range is excluded for large $m$, and across the sides the excluded
reciprocal sum is $O(B^{-3})$ by the gap condition for
$G+e$, $|e|\le m$. The surviving primes have reciprocal sum
$\ln\ln P_- -\ln\ln(B^4)+O(1)$. Require for $\mathcal U$ at
least one hit at these primes among the 16 arguments.

At each surviving prime all 16 residues are distinct and $l\ne p$.
Thus the independent probability of no hits is at most
$$
                       \prod_l(1-16/l)\ll(\ln B/B)^{16}.
$$
The expansion below also proves the same estimate in actual mean
on the class for $r$.

### Controlling the slopes

Use the record expansion as in Section 4 but with $Y=\exp(5d)$
on all arguments contributing to either change of the cutoff,
all the small-coefficient positions, and the two extra final
positions with $h=m$. There are at most $30d$ labels for large
$m$. Split each class further by $a\bmod2$, keeping both
$p$ and two fixed throughout the expansion. The
small-coefficient positions use $F_Y$, giving error
$O(md\exp(-3d))$ even after multiplication by $v$.

For clarity on the cost, group primes into
$Y^{2^{-h-1}}<l\le Y^{2^{-h}}$ down to two and keep up to
$K=\lceil C d\rceil$ differences per group for a sufficiently
large absolute $C$. The [grouped record bound](paired-gap-correlation.md#keeping-the-late-offsets)
gives independent expected error $O(\exp(-4d))$ since the expected
count in each group is $O(d)$ by Mertens. The sum of absolute
coefficients for the expansion and error bound, and each modulus
including $2p$, are at most
$$
              2p\prod_h(1+100d\,Y^{2^{-h}})^{K+1}
                                       \le\exp(C_0d^2)
$$
with fixed $C_0$. Thus the actual mean error on the class for $r$
is $O(\exp(-4d)+(p/X)\exp(C_0d^2))$. Applying the expansion
to just the no-hit event also justifies the independent comparison
above by the same counting of prescriptions. All these bounds
allow the indicator of $\mathcal U$ on formal records.

For a formal record write $f_j,f'_j$ for the two products
$F_{P_-}$ on the corresponding arguments. For $j=1,\ldots,8$
the slope contribution from the cutoff change on this pair is
$$
                       \frac{v}{p}
                          (2^{-r-jp}f_j-2^{-r-b-jp}f'_j).
$$
It vanishes only if $f'_j/f_j=2^b$. Equality to a power of two
forces the two sets of odd prime factors in these products to
coincide. Indeed the largest differing odd prime would have
nonzero valuation in the ratio, since all larger factors cancel.
The remaining ratio belongs to $\{1/2,1,2\}$. Thus for $|b|\ge2$
every displayed pair is nonzero. If $b=1$, equality requires an
even argument on the lower side and an odd one on the upper side.
For $b=-1$ it requires the opposite. The parity of $a+r+jp$
alternates with $j$, so neither pattern can hold throughout the
eight pairs, even on formal records since two is held fixed.
For $b=0$ the defining condition for $\mathcal U$ forces at least one nonzero pair,
since a surviving prime hits just one argument.

Choose the last nonzero pair among $j=1,\ldots,8$ and let $H$
be its larger offset. Then $p\le H\le9.5p$.
All its products are positive rationals with numerators and
denominators at most $\exp(C_0d^2)$ after enlarging $C_0$.
The nonzero pair has two-adic valuation $-H+O(C_0d^2)$.
Indeed if $|b|$ exceeds a sufficiently large constant times
$C_0d^2$, the term at the larger offset has strictly lower
valuation. Otherwise clearing denominators after factoring
$2^{-H}$ gives a nonzero rational with numerator and denominator
of size $\exp(O(C_0d^2))$. All earlier offsets are at most
$H-p/2$. Hence the slope $A$ from all these positions up to
and including the chosen pair still has valuation
$-H+O(C_0d^2)$ for $c$ small. Its denominator divides $2^H$
times an integer of size $\exp(O(C_0d^2))$ since only a bounded
number of positions enter here.

On a prescription of modulus $D\le\exp(C_0d^2)$ it follows that
$\|D A\|\ge2^{-H}\exp(-O(C_0d^2))$. All later cutoff slopes
through $j=8$ cancel in pairs and any further offsets are at least
$H+p/2$. The total change to $D A$ from the remaining terms is
$$
            \ll D\left(\exp(d)2^{-H-p/2}
                              +d\exp(2d)/X\right),
$$
negligible relative to this lower bound. The geometric sum bound
now costs $O(2^H\exp(O(C_0d^2))/X)$ per prescription in the
normalized sum. Summing also over all classes and coefficients
still gives exponential decay in $m$ since $H\le.95m$ and $c$
can be fixed sufficiently small. Restoring the errors proves (14).

### Transfer to the two distributions

By Erdős–Turán, the distribution of the difference on $\mathcal U$,
with normalization by $|I|$, has discrepancy $O(\exp(-d))$
from its mass times uniform measure. Simultaneous membership
of the two angles in the two prescribed unions puts their
difference in a union of at most $\exp(d/2)$ arcs of radius
$2\exp(-d)$. Its probability is $O(\zeta_G+\exp(-d/2))$ after
restoring the complement of $\mathcal U$. The sum of the two
membership probabilities is therefore at most
$1+O(\zeta_G+\exp(-d/2))$. Taking suprema separately proves
(13), since changing from $I$ to $I_-$ costs $O(1/X)$.

### A power of the scale for all finite lengths

For some absolute $\eta>0$, the conclusion for an individual
common gap strengthens as follows. At one of the two scales,
simultaneously for **all finite lengths** $L_s\le k\le m_s$,
every union of at most $X^\eta$ arcs of radius $X^{-4\eta}$
contains a fraction at most
$$
                         1/2+O(\zeta_G+X^{-\eta})              \tag{15}
$$
of the actual angles. The same bound holds for $k=\infty$ at
one of the two scales, possibly a different one.

First take one common length $K=\min(L_-,L_+)$ at the two scales.
We claim that for an absolute $\epsilon_0>0$,
$$
 \left|\mathbb E_{a\in I}\mathbf1_{\mathcal U}(a)
                  e(v(Z_{+,K,G}(a)-Z_{-,K,G}(a)))\right|
       \le X^{-\epsilon_0},\qquad 1\le|v|\le X^{\epsilon_0}.     \tag{16}
$$
As before condition on $a\bmod 2p$, including its parity.
All the paired positions for $1\le j\le8$ still occur since
$K=m-O(\ln m)$. This time every term of the quotient comes
from a change of the cutoff. Only the primes through $P_-$
at $O(1)$ positions are needed, with no approximation to $V_s$.
Use the one-group record expansion as in Section 4, through
$\lfloor c_1m/\ln m\rfloor$ differences. The mean number
of nonblank primes is $O(\ln B)$ by Mertens, so the independent
mean error from the factorial bound is $\exp(-\Omega(c_1m))$.
Both the coefficient costs and the moduli are at most
$\exp(O(c_1m))$, including $p$ for large $m$. The error in
passing to the true mean is $O((p/X)\exp(O(c_1m)))$.

In the slope argument above, replace every $O(C_0d^2)$ height
exponent by $O(c_1m+\epsilon_0m)$, allowing for the larger
$|v|$. There are no small-coefficient terms, and the later
slopes of the cutoff change are bounded by
$O(X^{\epsilon_0}2^{-H-p/2})$. The same two-adic separation
and geometric sum estimates work because $p=m/10$ and
$H\le.95m$. First choose $c_1$ sufficiently small, then choose
$\epsilon_0$ sufficiently small compared with $c_1$. This
proves (16).

For the different lengths at the two scales use the exact identity
$$
        2^{k-K} Z_{s,k,G}(a)
             \equiv Z_{s,K,G}(a+k-K)\pmod1 .                   \tag{17}
$$
The dropped terms have integer coefficients. Thus a union of
$X^\eta$ arcs as in (15) for length $k$ maps to at most as many
arcs of radius at most $X^{-3\eta}$ at the common length, since
$2^{k-K}\le m^{1+o(1)}$. Replacing the translated
interval by $I$ costs $O(m/X)$ in probability. By Erdős–Turán,
(16) gives discrepancy $O(X^{-\epsilon_0/2})$ on $\mathcal U$
with the same mass convention as before. The difference of
the two unions has at most $X^{2\eta}$ arcs of radius
$2X^{-3\eta}$. Take $\eta<\epsilon_0/10$ and argue as for (13).

For two infinite lists take instead $K=m+\lfloor m/50\rfloor$.
The same proof of (16) applies, since any additional cutoff
positions are later than the eight paired ones and there are
still $O(1)$ of them. The truncation costs $O(X2^{-K})$ in
the angle. Decrease $\eta$ if needed so this is $O(X^{-4\eta})$
and apply the same difference-of-unions bound. The proof of
(15) uses a common truncation in each comparison. The more
flexible estimate (13) allows one infinite and one finite list.


## 9. What the change of cutoff can detect

All these estimates remain true after adding
$(2^G-1)2^a\alpha$ to every signed angle, with the same arbitrary
real $\alpha$ at both scales. Indeed in Sections 3–6 the extra
one-sided factor $e(v2^a\alpha)$ cancels in $W$. The cyclic
approximation still loses only the endpoints. In Section 8 the
common addition cancels in the difference, and (17) holds for it
exactly. Under rationality the contribution involving $S$ in the
infinite lists vanishes modulo one for all sufficiently large
allowed gaps. The estimates thus leave the original rationality
question open.
