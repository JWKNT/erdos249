# Comparing two different counts of the original rows

Use the [original odd pairing](paired-disjoint.md) at frequency one
with the actual $N=\lfloor X^{.8}\rfloor$ and the original cutoffs
$L,m$. Let
$$
 Y=2^{m-1},\qquad n=\lfloor Y^{.8}\rfloor,\qquad
 \gamma=.1/\ln2,\qquad f=.2-\gamma .                 \tag{1}
$$
Fix one gap $G=G_m$ for the bit length. Consider the integer
scales $Y\le X<2Y$ where this gap is legal.

**Theorem.** Outside at most $Y^{1-f+o(1)}$ scales, one common
alternative holds on the full scan for a proportion $1-o(1)$
of the legal primes $p$.

* More than $X^{.10381}$ starts per prime have
  $g_p=\min_{i=0,1}(C_i^{o,p}-C_i^p)>1/N$.
* More than $X^{.90383}$ starts per prime have
  $0\le g_p<1/N$, with the lower inequality strict if $S$
  is irrational.

The second count retains both relative bounds below. The
exceptional set can depend on the gap, with the size bound
uniform in that choice. A union bound allows simultaneous use at
up to $Y^{f-\zeta}$ prescribed gaps, for any fixed $\zeta>0$,
with at most $Y^{1-\zeta+o(1)}$ exceptional scales.

More generally take exponents strictly below $f+k,1-2k$
respectively, where $.048\le k<\gamma/3$. Here $k=.04808$
gives $f+k=.10381049\ldots$ and $1-2k=.90384$.
For fixed failure tolerance $\eta>0$ in the prime proportion
and $0<e<f$, the exceptional scales lie in $O_\eta(1)$
intervals of length $O(Y^{1-e})$ each.

The argument compares the two possible real targets in
[the drift proof](paired-intact-drift.md). The same physical
array supports tests at two lengths. The nonzero target scales
with length, while the signed sums satisfy an exact four-window
identity. The resulting bound on changes of the sums makes
the signed derivative too small after two averages.

## 1. A tile common to the scales

Partition the bit range into a bounded number of subintervals of width at most
$.001Y$, also splitting to fix $L$ and keeping only legal scales.
On each there is a common interval of $\gg Y$ physical starts
inside every scan. The step family, all site functions, $L,m$
and the two references are the same at these scales. The
different integers $N$ lie in $[n,2n]$. Each has
$O(Y^{.2})$ scales over it by the mean value theorem.
Use disjoint tiles $I$ of $m^4 n M h_0$ consecutive starts
inside the common interval. As in the moments theorem put $M=m^3$, $h_0=2\Pi$ and
$T=NMh_0$. Write $D_0=h_0$,
take the middle half of the tile for each scale's two
discrepancies, and use (2) of
[the moments theorem](paired-intact-moments.md). A weak success
means both bounds there and $g_p<1/N$.

Fix $0<\eta<1$, $0<e<f$ and $\ell>2k$ sufficiently close to
$2k$. A strong start has $g_p>1/N$. On a given tile suppose
some length has at least an $\eta/10$ proportion of the primes
with at most $Y^k$ strong starts each. At this one length use
§§1–4 of [the angular theorem](paired-intact-angular.md).
The length of $I$ differs by at most a factor two
from $m^4 T$ at this length, so the same plateau and boundary
estimates apply. There is one exact model and on the middle
$19/20$ at most $Y^{k+o(1)}$ events $|1-x_p(t)|>.1$ per
prime, uniformly over **all** legal primes. The model concerns
$z(t)$, its translations by $h_0$ and the common parity factor
$\Xi(t)$. Its identities hold for every length used below.
In particular $x_p(t)$ and its lifts can be chosen independent
of the tested $N$. This uses neither a comparison of models
constructed separately nor a uniform direction estimate on
the other lengths.

At each length screen the primes for the imaginary estimate as
in §1 of the drift proof, losing less than an $\eta/20$
proportion. Use one sufficiently small fixed screen constant
throughout. Two primes without an event in the middle $9/10$
give $\gg nD_0$ weak successes at **every** length by §5
of the moments proof. Indeed the two primes give the same
Bézout reduction and the late interval is available throughout.
Otherwise ignore at most one event-free prime.

We show that, at **one fixed prime with an event**, there cannot
be two screened lengths $N,B\in[n,2n]$, both with at most
$nD_0Y^{-\ell}$ weak successes, such that
$$
                       |N-B|\ge nY^{-e}.                     \tag{2}
$$
Here $B$ is a second integer length. Write $d\in\{N,B\}$.
Use a common event $y$ with $h=ph_0$, and the arrays of
§1 of the drift proof, taking $|i|\le Cn$ with $C$ any sufficiently
large fixed constant depending on the strict margins.
These still fit since $m^4\to\infty$.

## 2. The common shift and the signed derivative

Choose a small fixed $\epsilon>0$ such that
$100\epsilon<\min(\gamma-3k,\ell-2k,f-e,f-k)$.
Use the common backward interval with
$$
       H_*=\lfloor Y^q\rfloor,\qquad q=(\gamma+k)/2,
                 \qquad 2k<q<\gamma-k.
$$
Use §1 of the drift proof on these arrays with the event
exponent $k$, offset exponent $\gamma$, and only the global
exclusions at $w\in[-D_0/4,0]$. They cost $o(D_0)$ since
$k+q<\gamma$ and the forward excluded lengths total
$Y^{\gamma-\epsilon+o(1)}$. Use packets of $\lfloor dY^{-.2}\rfloor$
windows at each length $d$ and put $\psi_{j,d}$ equal to the
irregular indicator plus the harmonic sum of the fractions of
weak successes as in (2) there. Use a fixed enlargement of
the index range to accommodate the windows, sources, and
packets. The irregular indices cost $O(nY^{k-.2+o(1)})$.
The harmonic sums cost $nY^{-\ell+o(1)}$ on average over $w$
at each length, including the logarithmic factor, by packet
multiplicity within that length. Thus we can fix one $w$ with
$$
   \sum_j\psi_{j,d}\le nY^{-\ell+o(1)}\qquad(d=N,B).             \tag{3}
$$
For each window the exceptional fractions in the backward
and forward sign tests (4), (6) there are $O(\psi_{j,d})$.
The forward shifts can depend on the window.

Put $z=y+w$, $z_i=z+2ih$. Take the centered lifts $a_i$ in
turns of $x_p(z_i)$, setting magnitudes below $2^{-.75D_0}$
to zero. On $[j,j+d)$ put
$$
 A_{j,d}=\sum_i |a_i|,\qquad S_{j,d}=\sum_i a_i,\qquad
 P_{j,d}=\sum_i \frac{i-j-(d-1)/2}{d}\,a_i .
$$
For the common backward shifts $H_*\le s\le2H_*$ put
$$
 F_{j,d}(s)=\sum_i a_i w_p(z_i-s),\qquad
 W_{j,d}(s)=d^{-1}\sum_i w_p(z_i-s)
$$
on this same window, where $w_p$ is the remote omitted
exponential of [the power estimate](paired-intact-power.md).
All $W_{j,d}=\rho+o(1)$ by the omitted law. The values of
$n2^s\arg\Xi(z-s)/(2\pi)$ of magnitude $\le100Y^{.05}$
are identical by exact doubling without wrap between two such
shifts. Write $u$ for that value, or zero if absent.
By doubling to $y$ and counting the events forced by the retained lifts,
$|a_0|\gg 2^{-D_0/4}$, $A\le Y^{k+o(1)}$,
and the two real targets are $0,(d/n)u$. Put
$$
 s_0=Y^{-2k-10\epsilon},\qquad e_*=2^{-.38D_0},
 \qquad T_{j,d}=-b_* (2hd/Y) P_{j,d}.
$$
As in §3 of the drift proof, $b_*$ is the unweighted signed derivative,
and $|b_*|2hd/Y\le Y^{-f+o(1)}$. The fallback test gives
$$
       T_{j,d}\ge (s_0-E_{j,d})A_{j,d}-e_*,
         \qquad \sum_j E_{j,d}\le nY^{-\ell+o(1)} .          \tag{4}
$$
We include the backward exceptions in $E$, which is nonnegative.
Use the test of that section with $v_*$ equal to the advanced rank exponent and with the
coefficient **before** the common power rescaling. In that
estimate the derivative has the factor $\mathbb E_*\Phi\in[1,2]$.
Divide by this factor to keep exactly the unweighted coefficient
in (4). The strict transfer margins use $3k<\gamma$ and $k<f$.
For $Y^\delta$ retained marks at the advanced
position the forward length $H$ has
$\log_Y H\ge\gamma-k+\delta-2\epsilon>3\delta+20\epsilon$,
since $\delta\le k+o(1)$. Thus the transfer error in (7) of
the drift proof is negligible against the signal
$Y^{-2\delta-\epsilon-o(1)}$. The Taylor remainder
$Y^{-2f+o(1)}$ and derivative probe deletion cost
$Y^{-f-\delta+o(1)}$ are negligible as well. Throughout use
the normalization by $Y$, common prefactor $Y2^{-L}$, and
the same truncations at $\lfloor .2m\rfloor$ slots and primes
through $Y^{.2}$. The frozen bases are $z+v'G$, $v'=0,1$.
Advancing translates the uniform residues, so the unweighted
derivative and constant term are the same at the two lengths.
The contraction back to the original lifts uses (5) in the
drift proof. The weight is bounded, so a sufficiently large
constant times $\psi_{j,d}$ suffices for $E_{j,d}$, even at
irregular windows.

## 3. A binary label on the full complex sum

For each backward shift $s$ choose
$\chi_{j,d}(s)\in\{0,1\}$ according to which real target is
closer to $\Re(F_{j,d}/W_{j,d})$. Break ties toward zero.
Set
$$
  D'_{j,d}=\mathbb E_s
      |F_{j,d}-(d/n)u\chi_{j,d} W_{j,d}|.
$$
For a label equal to one we have $|u|\ll A_{j,d}$ since
$|W|\gg1$. Uniformly,
$$
  D'_{j,d}\ll Y^{o(1)}
       \big(|T_{j,d}|+(Y^{-q}+E_{j,d})A_{j,d}+e_*\big).      \tag{5}
$$
Indeed write $V=\Im(F\bar W)$ and let $D_s$ be the real
distance to the two targets. Outside the exceptional shifts
the backward test gives
$$
       V+\tau |W|^2D_s\le Y^{-.12} A+2^{-.4D_0},
                       \qquad \tau=Y^{-o(1)} .
$$
If the actual second target was too large, allowing the common
one can only lower this minimum since the zero target suffices.
On exceptions both $|V|$ and $D_s$ are $O(A)$.
Use $|V|=2V_+-V$ and the same bound on $V_+$.
By the unweighted derivative calculation in §3 of the drift proof,
$$
       \mathbb E_s V=-T_{j,d}+O(Y^{-q+o(1)}A).
$$
This holds because $2f>q$ and the unweighted transfer costs
$Y^{o(1)}/H_*$. It proves (5), including at irregular windows.

The real-part calculation with the same expansion gives
$$
 c_* S_{j,d}=(d/n)u\,\mathbb E_s(\chi_{j,d}|W_{j,d}|^2)
         +O(D'_{j,d}+Y^{-f+o(1)}A_{j,d}),\quad c_*\gg1.       \tag{6}
$$
For later use there is a common $W_*(s)$ of modulus $\gg1$
such that for every interval of indices of length $L'\ge
nY^{-.06}$ in the array, its mean $W'$ of $w_p(z_i-s)$ obeys
$$
                       W'=W_*(s)+O(Y^{-f+o(1)}).               \tag{6a}
$$
For fixed $s$ freeze the linear prefactors at $z+v'G$,
$v'=0,1$. This costs $O(Y^{-f+o(1)})$ since the array has
$O(n)$ indices. At primes dividing $2h$ the site records
are fixed independently of $i$. At all other primes the
coefficient $2h$ is a unit. Thus the conditional independent
model mean of the frozen exponential is common. For precision
use the same mixed differences as §3 of the moments proof with
only these latter primes variable and no probe. There are no
middle prime selections. The sum of majorants times selected
product is $Y^{o(1)}$ by the high-prime bound there. The cost
of counting each progression is its modulus divided by $L'$
relative to its uniform mass. Stopping after the product first
passes $Y^{.2}$ and truncating slots and primes at $.2m$ and
$Y^{.2}$ therefore cost $Y^{o(1)}(Y^{-.2}+1/L')$. This proves
(6a), and the usual length-$N$ mean bounds $|W_*|$ below.

Now for every $j,s$ there is the exact identity
$$
      F_{j,N}+F_{j+N,B}=F_{j,B}+F_{j+B,N}.
$$
All four terms concern the same lifted sequence and the same
shift. If $\chi_{j+N,B}\ne\chi_{j,B}$, then
$$
 \left| (N/n)(\chi_{j,N}-\chi_{j+B,N})
       +(B/n)(\chi_{j+N,B}-\chi_{j,B})\right|\ge Y^{-e}.
$$
Indeed the second difference is $\pm1$ and the first lies
in $\{-1,0,1\}$. Replacing the four $W$'s in the **targets**
by $W_*$ costs $O(Y^{-f+o(1)}|u|)=o(Y^{-e}|u|)$.
Therefore, with $\mathcal R(j)$ the four indicated windows,
$$
 |u|\Pr_s(\chi_{j+N,B}\ne\chi_{j,B})
              \ll Y^e\sum_{v\in\mathcal R(j)} D'_v .
$$
Even if $u=0$ this inequality is true. Inserting it into (6)
gives
$$
  |S_{j+N,B}-S_{j,B}|\ll
      \sum_{v\in\mathcal R(j)}
         (Y^eD'_v+Y^{-f+o(1)} A_v).                            \tag{7}
$$
For equal labels the change in the squared modulus contributes
only $O(Y^{-f+o(1)}A_v)$, since a nonzero label forces
$A_v\gg|u|$. Interchanging $N,B$ gives the companion bound.
Keeping the complex error in (5) avoids multiplying the
$Y^{-f}A$ term in (7) by $Y^e$.

## 4. Summing the signed drift twice

In this calculation $L$ denotes a fixed range parameter in units
of $n$. The remote cutoff stays fixed. Let
$$
 Z_L=\sum_{d\in\{N,B\}}\sum_{|j|\le Ln}
                     (|T_{j,d}|+s_0A_{j,d}).
$$
First, for either length,
$$
 \sum_{|j|\le Ln} E_{j,d} A_{j,d}
            \le Y^{-\ell+o(1)} s_0^{-1} Z_{L+2}.              \tag{8}
$$
Open the masses $|a_i|$. Each costs at most $nY^{-\ell+o(1)}$
by (4), and each occurs at least $n$ times in the enlarged
sum of $A$. Thus (5), $q>2k+10\epsilon$ and
$\ell>2k+10\epsilon$ give
$$
      \sum_{d,|j|\le Ln}D'_{j,d}\ll Y^{o(1)}(Z_{L+2}+ne_*).
                                                                    \tag{9}
$$

Write $q_i=(i-(N-1)/2)/N$ for $0\le i<N$. For any base $x$,
$$
 \begin{aligned}
 \sum_{0\le a<N,\ 0\le t<B} P_{x+a+t,N}
  &=\sum_{i<N}q_i\sum_{a<N} S_{x+a+i,B}\\
  &=\sum_{i<N}q_i\sum_{0\le a<i}
                   (S_{x+a+N,B}-S_{x+a,B}).                 \tag{10}
 \end{aligned}
$$
The second equality subtracts the $i=0$ inner sum using
$\sum_i q_i=0$. Hence, summing over $|x|\le(L+4)n$ and
dividing by $NB$, the sum of absolute values of the left
side is bounded by a constant times the sum of the differences
in (7) over $|j|\le(L+6)n$. The same holds interchanging
the two lengths.

By (4) we have the pointwise inequality
$$
       |T|+s_0A\le 2T+3EA+3e_*.
$$
Average over both translations $a,t$ as in (10), sum over
$|x|\le(L+4)n$, and add the two lengths. On the left each
term of $Z_L$ has weight one. On the right the signed term
is handled by (10), (7), (9), with its multiplier at most
$Y^{-f+o(1)}$. The nonnegative errors have weight at most
one and (8) applies. This gives
$$
 Z_L\ll Y^{o(1)}
     (Y^{-f+e}+Y^{-2f}s_0^{-1}+Y^{-\ell}s_0^{-1}) Z_{L+12}
                                  +O(n2^{-.36D_0}).           \tag{11}
$$
All three powers are strictly negative. The $Y^{-f+e}$
term uses the bound on $D'$ by **the drift itself** in
(5). Replacing this prematurely by an absolute-mass estimate
would give a weaker separation condition on the lengths.

## 5. Interior bounds and conclusion

For completeness the starting and ending bounds needed in
(11) follow from the one-length argument in §4 of the drift proof. Write $r=Y^{-.041}$.
For each $d$ separately select blocks $J$ of $d$ window
origins with both endpoints clean for $E$, meaning that any
incident interval of length at most $d$ has mean at most
$s_0/20$. All but $o(n)$ endpoints are clean by (4) and
the maximal inequality. Then
$\sum_J EA\le(s_0/20)\sum_J A$ by intersecting each
mass support with the block. The one-length commutation
$|\sum_J P|\le\sum_J |S|$ yields by (4)
$$
      s_0\sum_J A\ll Y^{-f+o(1)}\sum_J|S|+ne_* .
$$
By (6), (5) and $|T|\le Y^{-f+o(1)} A$,
$$
 \sum_J |S|\ll |u|\#\{j\in J:A_{j,d}\gg |u|\}
              +Y^{-f+o(1)}\sum_J A + ne_*Y^{o(1)}.
$$
Here $s_0=o(Y^{-f})$ and $q>f$. Since
$Y^{-2f+o(1)}=o(s_0)$ and $2k+10\epsilon-f<.041$,
$$
        r\sum_J A\ll |u|\#\{j\in J:A_{j,d}\gg |u|\}
                          + n2^{-.35D_0}.
$$
Every interior window can be in the middle half of such a
block, and half its mass persists for $\gg n$ windows within
that block in one direction. Hence all interior windows have
$A\ll r^{-1}(|u|+2^{-.35D_0})$. At the central lift
$|a_0|\gg2^{-D_0/4}$ we deduce $|u|\gg r2^{-D_0/4}$ and
some central window with $A\gg |u|$. Persistence gives
$$
          Z_{10}\gg ns_0 |u|,\qquad
          Z_L\ll_L n r^{-1}|u|
$$
on every fixed interior enlargement. Iterate (11) a sufficiently
large **fixed** number of times depending on the three margins,
choosing $C$ large enough initially. The resulting power saving
beats $r^{-1}s_0^{-1}$ and the exponential errors are negligible.
This contradicts (2).

## 6. Returning to the scan

Within each of the boundedly many common subintervals in §1, fix $0<\eta<1$ and call a tile strong if **every** length has fewer than $\eta/10$ of its primes failing the strong count. If at least half the tiles are strong, the usual averaging gives the strong conclusion simultaneously at each scale, counting primes that pass on at least half of these tiles.

Otherwise take the other tiles, each with a length permitting the angular argument. At each length, on each of these tiles, at most $\eta/10$ of the primes need be excluded in the screen and the no-event case. For every fixed tile and prime the remaining weak failures are contained in an interval of length $nY^{-e}$ by (2), allowing the empty set. At any length where the average over these tiles of the prime failure proportion is at most $\eta/2$, at least $1-\eta$ of primes pass on at least half the tiles. This gives the weak full-scan conclusion. At each remaining length more than $\eta/4$ of the tile-prime pairs have their failure intervals covering the length. Thus there are fewer than $4/\eta$ such lengths at pairwise distances greater than $nY^{-e}$. A maximal separated set covers them by that many intervals of radius $nY^{-e}$. Pull back to $X$ under $N=\lfloor X^{.8}\rfloor$. This gives the stated intervals by the mean value theorem.

The number of complete tiles is $Y^{f+o(1)}$. Thus the
exponents before taking slack are $f+k$ and $.8+\gamma-\ell+f
=1-\ell$. Choose $\ell$ sufficiently close to $2k$. Taking
$e\uparrow f$ and $\eta\downarrow0$ sufficiently slowly by
diagonalization gives the theorem. There is no separation of
two lengths when $N$ is unchanged, and the argument leaves
open both a prescribed exceptional scale and exact agreement.
