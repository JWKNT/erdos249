# Fourier ranks at individual denominators in the critical layer

The omitted phase at frequency one has two different scales
of Fourier concentration at each prime. Their energies are
asymptotically equal in the aggregate. At products of $n$
distinct primes these choices give a **binomial law for the
energy in successive ranks**, with summed absolute errors
over individual denominators. For example, at prime denominators
$p$ the largest $\lfloor p/B^{1/4}\rfloor$ entries in each
denominator's frequency windows together carry half of the
total prime energy, up to $o(1)$.

This also resolves the second-order shift in the number of
frequencies needed to capture the omission. Sections 1–5
prove the shift relative to the actual prime measure. Sections
6–7 bound the arithmetic correction due to collisions.
Section 8 tests frequencies just outside a prescribed
denominator cutoff. The binomial law (17) in §9 requires
only §§1–3. Its unweighted and weighted comparisons (21)
in §10 use uninterrupted actual prefixes and the original
intact signed gains. No deviation from the predicted ranks
has been proved for those actual lists.

Use [Critical Spectrum](paired-intact-critical-spectrum.md)
on the original rows $N\le r<2N$ of the odd pairing, with
any legal step $h$, strict gap $G$ and scan start $t$.
Write $m=1+\lfloor\log_2 X\rfloor$, $P=m/10$, $B=\ln m$,
$b=\ln2$, $R=\sqrt B$, $x=t+2rh$ and $e(v)=\exp(2\pi i v)$.
For fixed $u>0$ let
$$
 j_0=j(u)=\left\lfloor\log_2(X/(m e^{uR}))\right\rfloor,\qquad
 a_u=e(D_{j_0}(x)),\qquad w_u=e(D_{j_0}(x)-D_\infty(x)).
$$
All estimates also allow bounded rounding changes to $j_0$.
At $u=1/4$ without a rounding change we have $j_0=L$.
In this case $w_u$ agrees with each true omission $e(U_i)$
up to a constant rotation. The notation $A_i,Y_i,U_i,g_i$
is that of Critical Spectrum. Write $[\,\cdot\,]$ for the
ordinary scan average, $\langle\,\cdot\,\rangle$ for the
normalized central tapered average and
$\langle\,\cdot\,\rangle_\omega$ for that average with
the additional weight from
[Cosine Loss](paired-intact-cosine-loss.md).
The normalized row transform
is $\widehat f(s)=\mathbb E_r f(r)e(-sr/N)$, and
$\mathcal L_S(f)^2$ is the sum of its $S$ largest squared
magnitudes.

### The second-order transition

Put $f=w_u$ and $S=\lfloor m^{2n}\exp(2zR)R^\alpha\rfloor$
for fixed integer $n\ge1$ and real $z,\alpha$. We have
$$
 \mathcal L_S(f)^2=
     \Pr_\tau(K<n)+\Pr_\tau(K=n,\textstyle\sum y\le z)
                +O\left(\frac{\ln R}R\right),                  \tag{1}
$$
where the points $y$ form a Poisson process with density
$\tau(y)=8(u-y)\mathbf1_{0\le y\le u}/b$, count $K$,
and mean $\lambda=4u^2/b$.

The following sharper law resolves the action of the top-$S$
projection itself, separating it from possible arithmetic
corrections due to colliding prime classes. For $z>0$,
$$
 \begin{split}
 \mathcal L_S(f)^2
 &=\Pr_{\mu_X}(K<n)+\Pr_{\mu_X}(K=n,\textstyle\sum y\le z)\\
 &\quad+\left(\frac{3n+2}4+\frac\alpha2\right)
        \frac{\ln R}R\,\frac{e^{-\lambda}}{n!}\tau^{*n}(z)
                         +o\left(\frac{\ln R}R\right),          \tag{2}
 \end{split}
$$
where $\mu_X$ is the explicit discrete prime measure in §1
below and $*n$ denotes additive convolution. For $z<0$, or
$z=0$ and $n\ge2$, the sharper formula holds with the entire
second line replaced by zero. For $n=0$ the projection mass is
$e^{-\mu_X(\mathbb R)}+o(1/R)$ if $S\ge1$, and zero otherwise.
All estimates are uniform over starts, steps, gaps and choices
of $j_0$ under the given bounded rounding error.

The two spectral pieces per prime contributing to the coefficient
$(3n+2)/4$ have equal asymptotic energy but different effective
numbers of frequencies. One comes from a Dirichlet kernel of
length comparable to $R$. The other comes from oscillatory
coefficients on the same interval.

## 1. The actual prime coefficients

Up to a constant rotation the unit is the exponential of
$D_{j_0}(x)-D_\infty(x)$. Use [Poisson §§2–3](paired-poisson.md)
with $j_0$ in place of $L$ and fixed larger bounds depending on $u$.
Explicitly take $H=\lceil(u+2)R/b\rceil$, $U=m e^{(u+2)R}$,
and labels $a=(v,w,l)$ with $v,w\in\{0,1\}$ and $1\le l\le H$.
Write
$$
 n_a=t+2hr+vh+wG+j_0+l,\quad
 t_a=-(-1)^{v+w}2^{-j_0-l}n_a^0 F_P(n_a)
$$
where $n_a^0$ denotes the first row. Then
$|t_a|\asymp m e^{uR-bl}c_a$ with
$c_a=n_a^0 F_P(n_a)/X$, so $1/B\ll c_a\ll1$.
Here $F_P(n_a)=\prod_{p\mid n_a,\,p\le P}(1-1/p)$
is fixed on the rows.
For each prime $P<p\le U$, let $r_a\bmod p$ be the unique row
class on which $p\mid n_a$. Define
$$
 g_p(r)=e\left(\frac1p\sum_{a:r_a=r}t_a\right),\quad
 b_p(k)=\frac1p\sum_{r\bmod p}g_p(r)e(-kr/p),\quad
 a_p=1-|b_p(0)|^2,\qquad
 \mu_X=\sum_{P<p\le U} a_p\,\delta_{\ln(p/m)/R}.
$$
Use the merged classes in this definition, even when some
contributions almost cancel.

By Poisson (4)–(5) and the geometric tail,
$f=\mathrm{const}\cdot\prod_p g_p$ up to $O(e^{-cR})$
in row $L^2$ for fixed $c>0$. Indeed linearization and
freezing cost $m^{-1+o(1)}$ in row $L^1$, and truncation at
$U,H$ costs $O(e^{-R})$ there. Pass from $L^1$ to $L^2$
using bounded units. No prime in this product divides the stride.

The squared masses at reduced rational frequencies select primes
independently with probabilities $a_p$. Each nontrivial local
character $k$ has unconditional weight $|b_p(k)|^2$.
Put $i=\lfloor\ln(p/m)\rfloor$ and $M_i=m e^i$. Then
$$
 a_p\ll R/p,\quad |b_p(k)|\ll R/p\ (k\ne0),\quad
 \sum_{p\text{ in bin }i} a_p\ll1/R,\quad
 \sum_p a_p\ll1,\quad \sum_pa_p^2\ll m^{-1+o(1)}.             \tag{3}
$$
Thus for events depending just on selected prime locations the
Poisson process of intensity $\mu_X$ changes probabilities by
$m^{-1+o(1)}$, by the individual Bernoulli–Poisson couplings.

## 2. Transferring individual coefficients

The transfer error below is $o(R^{-A})$ for every fixed $A$.
Retain degrees strictly below $J=\lceil B\rceil$ in the expansion
in $g_p-1$. A row with $D$ hit primes has absolute remainder at most
$2^J\binom DJ$ by stopping at degree $J$ as in Poisson §3.
The second moment of this bound is $o(R^{-A})$ under
either law. Indeed expand pairs of $J$-subsets by union size
$j\in[J,2J]$, bounding their multiplicity by $3^{2J}$. The
expected number of $j$-subsets of hits is at most $C^j/j!$
under the independent law since $\sum_p 4H/p=O(1)$.
The total CRT rounding error is at most
$\exp(O(B^2))/N$ after including every label, choice of primes
and combinatorial factor.

The polynomial just obtained has rational frequencies of
denominator at most $U^J=N^{o(1)}$ and hence at most $N^{o(1)}$
distinct frequencies. In the independent law keep instead the
actual Fourier coefficients of $\prod g_p$ on degrees $<J$.
Their squared difference from the polynomial coefficients is
$o(R^{-A})$ by contraction and Parseval, and the discarded higher
degrees have that same negligible total mass. Distinct reduced
frequencies are spaced by $N^{-o(1)}$, so row orthogonality with
off-diagonal error $N^{-1+o(1)}$ also transfers this change to rows.

Each retained reduced mode $\theta$ has a DFT cluster at the
nearest integer to $N\theta$ modulo $N$. In windows of radius
$N^{1/4}$ the clusters are disjoint. The omitted squared mass
outside each window for a unit mode is $O(N^{-1/4})$ by geometric
summation, so summing by the triangle inequality is harmless.
Thus we can work with disjoint clusters, each of the original
rational mass $w$ up to negligible errors. An individual DFT entry
in the cluster has squared size at most $w$, and keeping the nearest
$O(V)$ entries costs at most $O(w/V)$ in missed energy for
$1\le V\le N^{1/4}$. The zero mode is exactly on the grid.

## 3. The two frequency scales at an individual prime

Call $i\le 20\ln R$ low. By (3) these bins cost
$O(\ln R/R)$ total selected mass. Above this range we can
discard every prime with a collision between two labels at
cost $O(R^{-18})$ by Poisson §3, since $O(R)$ distinct
nonzero differences have a product of absolute values
with logarithm $O(mR)$.
This cost refers to the squared spectral mass. We discard
the corresponding modes directly after §2. We may restore
the discarded primes in bin estimates of positive sums
bounded by $O(R/p)$ per prime, at the same error.

For a nonzero character $k$ define the bin
$$
 d=\lfloor\ln\max(1,R\|q/p\|)\rfloor,\qquad
 q\equiv k(2h)^{-1}\pmod p.
$$
For a high bin $i$ and no collision, $p b_p(k)$ is the sum
of four column polynomials, each rotated separately. The polynomial in one column is
$$
   \sum_{1\le l\le H}\big(e(t_a/p)-1\big)e(ql/p).
$$
Put $J_i=\max(0,\lfloor(uR-i)/b\rfloor)$. For $l>J_i$
the sum is $O(1)$ by geometric decay. Through $J_i$ separate
the two parts $U_p(q)=\sum e(t_a/p)e(ql/p)$ and
$V_p(q)=\sum e(ql/p)$, suppressing the column index.
The latter satisfies $|V_p(q)|\ll Re^{-d}$.
The former satisfies the fourth moment estimate
$$
   \sum_{p\text{ in bin }i}\sum_{q\bmod p}|U_p(q)|^4
       \ll (\ln R)^C R^2 M_i\frac{M_i}{B}                     \tag{4}
$$
for some fixed $C$.

To prove (4), remove the final $O(\ln R)$ terms at trivial
cost by the fourth power triangle inequality, so every
remaining $|t_a|\ge R^{20}M_i$. Split the remaining shifts
into residue classes modulo $\lceil 20\ln R\rceil$ so within
each the successive magnitudes decrease by a factor at least
ten by $c_a\gg 1/B$. The loss by Hölder is polylogarithmic.
In the fourth moment of each piece, summation over $q$ requires
$l_1+l_2=l_3+l_4$ since $p>2H$. The $O(R^2)$ matched unordered
pairs meet the bound. For every unmatched quadruple the phase
is $T/p$ with $R^{19}M_i\le |T|\ll m e^{uR}$. By the
prime-counting estimate of Poisson §4 and partial summation,
$\sum_{p\text{ in bin }i}p\,e(T/p)\ll R^{-15}M_i^2/B$.
Indeed for the integral use one integration by parts, and
the prime-counting error still saves every logarithm since
$|T|/M_i\ll e^{uR}$ and $(\ln M_i)^{.55}\gg R^{1.1}$.
This proves (4).

At each high bin with noncolliding primes we consequently have
$$
 \sum_{p,k\text{ in }i,d}|b_p(k)|^4
         \ll(\ln R)^C R e^{-d}/M_i^2.                          \tag{5}
$$
Indeed for $U_p$ use (4) and $e^d\le R$, while for $V_p$
use $O(p e^d/R)$ characters per prime in the bin. There are
in total $O(M_i^2 e^d/R^3)$ possible modes at $(i,d)$.

Call $d\le C_1\ln\ln R$ narrow and $d\ge\ln R-C_1\ln\ln R$
broad for a sufficiently large fixed $C_1$. In a high bin
each piece has squared mass
$$
 \sum_{p,k\text{ in piece}} |b_p(k)|^2
                  =\frac{\tau(i/R)}{2R}+o(1/R),                \tag{6}
$$
uniformly in $i$, with intermediate mass $o(1/R)$.
For the four rotated $V_p$ together, Parseval over all $k$
gives energy $4J_i/p$ after dividing by $p^2$, since the
residue labels are distinct. Omitting $k=0$ costs $O(R^2/p^2)$.
The same holds for the four rotated $U_p$. The $V_p$ energy
outside narrow bins is $O(R/((\ln R)^{C_1}p))$ per prime
by summing $e^{-d}$. By (4) and Cauchy the $U_p$ energy outside
broad bins sums to $O((\ln R)^{(C-C_1)/2}/R)$ on bin $i$.
The $O(1)$ tail after $J_i$ has squared mass $O(1/B)$ in
the bin. Thus all cross errors are $o(1/R)$, and (6)
follows by $\sum_{p\text{ in bin }i}1/p=(1+O(1/R))/B$
for complete high bins, with the final partial bin having
$J_i=0$.

To obtain the quantitative version of (1), use instead
the full nonzero character sum per bin without splitting.
It gives
$$
 \sum_{p\text{ in bin }i}a_p=\tau(i/R)/R+O(\ln R/R^2)
                                                        \tag{7}
$$
for all high bins. In fact Parseval gives
$p^{-1}\sum_a |e(t_a/p)-1|^2+O(R^2/p^2)$ per noncolliding
prime. Terms beyond $J_i$ contribute $O(1/p)$ and the final
$O(\ln R)$ terms through $J_i$ cost $O(\ln R/p)$. For the
remaining labels use the same prime sum with weight $1/p$
as in the proof of (4). This yields (7).

## 4. Locating the projection threshold

Write $I=\sum i$ and $D=\sum d$ for the bins of an individual
mode of degree $n$. Degree below $n$ is captured up to
$o(1/R)$ error by keeping the nearest $O(R^2)$ DFT entries
per mode. These require $o(S)$ places as there are at most
$U^{2(n-1)}$ such modes. Higher degrees contribute $o(1/R)$
in any $S$ places by $S(CR/P)^{2(n+1)}=m^{-2+o(1)}$ and
(3). These arguments also prove the assertion for $n=0$.

For degree $n$ we first give coarse thresholds. Put
$W_0=10(n+|\alpha|+1)\ln R$. A mode with $I>zR+W_0$ has
mass $\ll R^{2n}m^{-2n} e^{-2I}$, so all such modes together
give $o(1/R)$ in the best $S$ DFT places. Those with
$I<zR-W_0$ can all be captured to $o(1/R)$ error and cost
$o(S)$ places, by counting $O(M_i^2)$ modes per bin, allowing
$O(R^n)$ bin combinations and again $O(R^2)$ entries per mode.
By (3) the mass in the intervening band is $O(\ln R/R)$. With $n-1$ bins fixed, sum over $O(\ln R)$ choices for the last.
Changing the sum $I$ to $\sum\ln(p/m)$ alters it by at most
$n$. We thus have (1) with $\mu_X$ in place of $\tau$.
To replace this intensity first discard low bins, then use
(7) and a Riemann sum on the remaining bins. The error
is $O(\ln R/R)$ since the fixed-dimensional boundary strip
has volume $O(1/R)$.

For (2) we must resolve the projection within the intervening
band. When $z<0$ the band is empty eventually, and at $z=0$
with $n\ge2$ it has mass $O((\ln R/R)^n)$ by (3). For
$z>0$ any modes in the band containing a low bin have total
mass $O((\ln R/R)^2)$. If $n=1$ they are absent. Otherwise
use (3) on this bin and the condition on one other. Thus for
the finer calculation we need only high bins.

For high bins the threshold to within $o(\ln R/R)$ in mass is
$$
                I\le I_*(D)=zR+
                       \frac{(2n+1+\alpha)\ln R-D}{2}.          \tag{8}
$$
Specifically for $I\le I_*(D)-C_2\ln\ln R$ keep the nearest
$O(\exp(I_*(D)-C_2\ln\ln R-I))$ entries of each cluster
in the intervening band. These cost $o(S)$ places in total.
For fixed $d$-tuple and fixed $I$ the count bound following
(5), summed over $O(R^{n-1})$ choices of $i$-tuple, is
$$
     O\left(m^{2n} e^{2I+D} R^{-2n-1}\right).
$$
The loss from all $d$-tuples is $O((\ln R)^n)$, covered by
taking $C_2$ sufficiently large and summing geometrically
in $I$. The captured mass will be estimated below.

For $I\ge I_*(D)+C_2\ln\ln R$ the modes of mass below
$1/(SR)$ can together supply at most $1/R$ in the best
$S$ places. For all the others the total mass is bounded
by $SR$ times the sum of the squared masses. At fixed
$d$-tuple and $I$, (5) and $O(R^{n-1})$ choices of
$i$-tuple give the bound
$$
 SR\cdot O\left(
 \frac{(\ln R)^{Cn}R^{2n-1}e^{-D}}{m^{2n}e^{2I}}
 \right)
 \ll (\ln R)^{Cn} R^{-1}\exp(-2(I-I_*(D))).
$$
Sum again geometrically and over the $d$-tuples to get
$o(1/R)$ by enlarging $C_2$.

We can ignore all intermediate $d$ bins in the intervening
band at cost $o(\ln R/R)$ by (6) and the same count using (3).
Assign each of the $n$ primes one of its two types in (6).
If there are $r$ narrow types then
$D=(n-r)\ln R+O_n(\ln\ln R)$ and (8) becomes
$$
               I\le zR+\frac{n+1+r+\alpha}2\ln R.             \tag{9}
$$
For each assignment of types, an additional strip of width
$O_n((C_1+C_2)\ln\ln R)$ at (9) costs $O_n((C_1+C_2)\ln\ln R/R)$
by (3). Removing a sufficiently wide such strip also ensures
that the retained clusters from the lower bound contain at
least $\ln R$ DFT entries. By §2 their aggregate loss in the
intervening band is $O(1/R)$. This proves the claim on the
threshold.

## 5. Evaluating the shift

At degree $n$ use ordered choices divided by $n!$. On summing
masses for a specified set of modes we may include repeated
primes at cost $O_n(\sum a_p^2)$ and replace all remaining
constant factors by $\prod_p(1-a_p)=e^{-\lambda}+o(1)$, since
$\max_pa_p=m^{-1+o(1)}$ and (7) holds. Use this last
replacement only for masses in the intervening band.
Relative to the actual marked baseline in (2), the gain for
a specified assignment of types is the signed mass from
$I=zR$ to the shifted threshold in (9), to $o(\ln R/R)$.
Replacing $\sum\ln(p/m)$ by $I$ again costs $O(1/R)$.
By (6) the signed mass is
$$
 \frac{e^{-\lambda}}{2^n n!}\frac{n+1+r+\alpha}2
            \frac{\ln R}{R}\tau^{*n}(z)+o(\ln R/R).
$$
Indeed each bin mass has absolute error $o(1/R)$, uniformly
over $O_n(R^{n-1}\ln R)$ tuples. Restoring the continuum
integrals costs only $O_n(1/R)$ by the piecewise linear
density and the boundary strip. The convolution is continuous
at all $z>0$, also for $n=1$. Summing over assignments replaces
$r$ by its mean $n/2$ and gives (2).

No bound here forces the actual and omitted phases to separate.
In particular (2) keeps the discrete intensity $\mu_X$
in the baseline. Discarding all colliding test classes by
their absolute prime weight alone is not precise enough to
replace it by $\tau$ at this order.

## 6. A universal lower shift at the second order

For each prime put
$$
 \widetilde a_p=\frac1p\sum_a|e(t_a/p)-1|^2,\qquad
 \Delta_X=\sum_{P<p\le mR}(\widetilde a_p-a_p),\qquad
 \delta=\frac{\ln R}R .
$$
Then
$$
  -o(\delta)\le\Delta_X
     \le \tau(0)\delta+o(\delta).                              \tag{10}
$$
For $z>0$ write $F_n(z)$ for the leading term of (1). We have
$$
\begin{split}
 \mathcal L_S(f)^2={}& F_n(z)
 +\Delta_X e^{-\lambda}\left(
    \frac{\int_{(z,\infty)}\tau^{*(n-1)}}{(n-1)!}
    +\frac{\int_{[0,z]}\tau^{*n}}{n!}\right)\\
 &+\left(\frac{3n+2}4+\frac\alpha2\right)
        \delta\,\frac{e^{-\lambda}}{n!}\tau^{*n}(z)+o(\delta).
                                                               \tag{11}
\end{split}
$$
Here $\tau^{*0}$ means unit mass at zero. In particular the
correction from colliding classes can only *increase* the
projection asymptotically to this order. For $\alpha=0$
and $0<z<nu$ the strict positive second-order increase over
$F_n(z)$ is unconditional.

### Individual crossover errors

Use $\widetilde\mu_X=\sum\widetilde a_p\delta_{\ln(p/m)/R}$.
Uniformly over all real intervals $J$,
$$
       \widetilde\mu_X(J)=\int_J\tau(y)\,dy+O(1/R).             \tag{12}
$$
To see this, for one label compare its sum over the prime
interval to the reciprocal sum with weight
$2\mathbf1_{p\le |t_a|}$. Below the cutoff the oscillatory
error is $O(1/B)$ by the integral of Poisson §4, now with
lower endpoint at least one. Above the cutoff use
$|e(t_a/p)-1|^2\ll |t_a/p|^2$ to get the same error.
Changing the cutoff to $m e^{uR-bl}$ costs
$O((1+|\ln c_a|)/B)$, uniformly in $J$. The sum of these
costs is $O(1/R)$. Indeed for each column of consecutive physical
labels,
$$
  \sum_l -\ln F_P(n_a)
       \ll\sum_{p\le P}\frac1p(H/p+1)=O(R+\ln B)=O(R).
$$
Freezing the size of the physical arguments in $[X,5X]$
introduces only bounded logarithms. In the remaining
reciprocal sums write $y=\ln(p/m)/R$. Uniform Mertens
estimates give density $1/(R+y)=1/R+O(1/R^2)$ per label
up to $O(1/B)$ interval error. The range from $P$ to $m$
costs $O(1/R)$ in total. For $y\ge0$ the number of labels
through the cutoff is $4R(u-y)_+/b+O(1)$. This proves (12),
and the upper bound in (10) follows immediately.

### Collisions

Outside $p\le mR$, the sum of $|\widetilde a_p-a_p|$ is
$O(1/R)$. Indeed for noncolliding classes the only difference
is the square of the mean increment, $O(R^2/p^2)$.
For collisions, the logarithm of the product of the
$O(R)$ nonzero label differences is $O(mR)$, so the sum
of $1/p$ over colliding primes above $mR$ is $O(1/B)$.

At $p\le mR$ truncate active labels in each column to
$1\le l\le J_i-C_3\ln R$ for fixed large $C_3$ (round
down). The removed phases have total absolute increment
$O(\ln R)$ per prime using the geometric tail as in §3.
This changes either variance by $O(\ln R/p)$, since
$||e(v)-1|^2-|e(w)-1|^2|\le 4|e(v)-e(w)|$ and we can
telescope over removed factors even in a merged class.
The total effect here is $O((\ln R)^2/R^2)=o(\delta)$.

Each merged class of $j\ge2$ retained labels contributes
at most $4/p\le2j/p$ to the uncentered variance. The
individual labels contribute $2j/p$ up to the oscillatory
sum of their real parts times $-2/p$. The affected shifts
in any one column are the union of at most three intervals.
For each other column the congruence fixes their shift
difference uniquely if possible since $p>2H$. It therefore
suffices to show, for each column and each low prime bin,
$$
 \sum_{p\text{ in bin }i}\frac1p
     \max_{J'\subset[1,J_i-C_3\ln R]}
       \left|\sum_{l\in J'}e(t_a/p)\right|=o(1/R),              \tag{13}
$$
where $J'$ ranges over intervals.

As in (4), split shifts modulo $\lceil20\ln R\rceil$.
Within one piece of $s$ terms, every contiguous block of
length $k$ has second moment against the prime weights
$1/p$ at most $O(k/B)$ by expanding pairs. Every distinct
pair has phase difference in magnitude between $R^{19}M_i$
and $O(m e^{uR})$, so the prime integral estimate applies.
For the maximum over intervals, pad to a power of two,
partition an interval into at most two dyadic blocks per
level, and use Cauchy. The squared maximum is bounded by
$O(\ln R)$ times the sum of squared sums on all dyadic blocks.
At each level the total length of the blocks is $O(s)$.
Summing the resulting estimates and using Cauchy over the
residue pieces gives an integral of the squared maximum
over the whole column of $O(R(\ln R)^3/B)$. Cauchy against
$\sum1/p=O(1/B)$ proves (13), with room to spare.
Summing over the $O(\ln R)$ bins gives the lower bound in (10).

### Effect of deleting near-zero points

Put
$$
 \sigma_X=\sum_{P<p\le mR}(\widetilde a_p-a_p)\delta_{\ln(p/m)/R}.
$$
Its total variation is $O(\delta)$ by
(3) and (12), its total mass is $\Delta_X$, and its support
is $[-O(1/R),\delta]$ or smaller. Thus $\mu_X$ equals
$\widetilde\mu_X-\sigma_X$ up to total variation $O(1/R)$.
For any finite measure $\nu$ the Poisson baseline is
$$
 F(\nu)=e^{-\nu(\mathbb R)}
 \left(\sum_{k=0}^{n-1}\frac{\nu(\mathbb R)^k}{k!}
          +\frac{\nu^{*n}((-\infty,z])}{n!}\right).
$$
By (12) we can replace $\widetilde\mu_X$ by $\tau(y)dy$
in this expression even with $-\sigma_X$ present, with
error $O(1/R)$. Indeed telescope one factor at a time,
conditioning on all other locations. Terms containing
two copies of $\sigma_X$ cost $O(\delta^2)$, and in the
linear term its argument can be set to zero at error
$o(\delta)$ by the bounded density of $\tau^{*(n-1)}$
for $n>1$. For $n=1$ use $z>0$. Expanding the scalar
factor as well yields the first line of (11). Combining
with (2) proves (11). For $z<0$, or $z=0$ and $n\ge2$,
the same reasoning gives
$F_n(z)+\Delta_X e^{-\lambda}\lambda^{n-1}/(n-1)!+o(\delta)$.

## 7. The first jump at $n=1,z=0$

For $\alpha\ge0$ the expansion at this boundary takes the form
$$
 \mathcal L_S(f)^2=e^{-\lambda}
      \big(1+(5/4+\alpha/2)\tau(0)\delta\big)+o(\delta).       \tag{14}
$$
There is no $\Delta_X$ correction here. Indeed all nontrivial
modes at $p\le mR/(\ln R)^3$ can be captured, taking
$\lceil\ln R\rceil$ DFT places each, at cost
$O(m^2/(\ln R)^5)=o(S)$ by prime counting. The aggregate
cluster loss there is $O(1/R)$ since these modes have mass
$O(\delta)$. The strip up to $i=\lceil\ln R\rceil$ costs
$O(\ln\ln R/R)$ in mass. Thus the degree zero mass and
these degree one modes together contribute
$$
 e^{-\lambda+\Delta_X+O(1/R)}
 \left(1+\tau(0)\delta-\Delta_X+O(\ln\ln R/R)\right)
              = e^{-\lambda}(1+\tau(0)\delta)+o(\delta)
$$
by (12), §6 and (3).

For $i\ge\lceil\ln R\rceil$ use the high-bin proof of
§§3–4 directly. The larger collision exclusion now costs
$O(1/R)$ in aggregate as in §6. In (6) one can simply
incur the additional $O(\sum R/p)$ over colliding primes
in each bin, whose sum is $O(1/R)$. The two thresholds
in (9) are $(1+\alpha/2)\ln R$ and $(3/2+\alpha/2)\ln R$.
Thus the remaining broad and narrow modes contribute
$e^{-\lambda}\tau(0)(1/4+\alpha/2)\delta+o(\delta)$
in total, by (6) and continuity from the right. This
proves (14). The case $\alpha<0$ at this first jump is
not covered by this sharper argument.

## 8. A projection outside the denominator cutoff, without arithmetic corrections

Use the [Critical Spectrum](paired-intact-critical-spectrum.md)
grid projections $P_Q$, with $W=\lceil e^{B^{1/3}}\rceil$ there.
Fix $0<z<nu$ and take
$$
     Q=m^n e^{zR},\quad S=\lfloor Q^2\rfloor,\qquad
     T_z(f)=\mathcal L_S((1-P_Q)f),\quad
     H_n(z)=\frac{3n+2}4\frac{e^{-\lambda}}{n!}\tau^{*n}(z).
$$
Then for $w_u$ of Critical Spectrum we have
$$
                 T_z(w_u)^2=H_n(z)\delta+o(\delta).            \tag{15}
$$
There is no $\Delta_X$ in this estimate. It follows directly
from §§1–5. All estimates are uniform on a compact subinterval
of $(0,nu)$ and the same result holds for any fixed $u>0$.
It also holds if $1-P_Q$ is replaced by
$$
                     P_{QR^{n+2}}-P_Q .                        \tag{16}
$$

Indeed for either projection we may restrict to the rational
modes of §2 with reduced denominators in its specified range.
The error in squared norm before taking the best $S$ places
is $O(1/W)$ from discarded tails and $o(R^{-A})$ for every
fixed $A$ from the earlier approximations. Other rational
modes cannot meet the windows in §2 by spacing. The argument
of §§4–5 now applies unchanged after the lower restriction
$\sum\ln(p/m)>zR$ at degree $n$. The lower degrees have been
removed and higher degrees remain negligible. Only the
positive shift in (9) contributes, always less than $(n+2)\ln R$
for $\alpha=0$. Thus the entire leading answer is the last
term in (2), giving (15).

This projection test has a direct consequence for the
intact comparison. At the same physical starts put
$a_u=e(D_{j(u)}(t+2rh))$ as in Critical Spectrum, and use
$V_i$ of [Cosine Loss](paired-intact-cosine-loss.md).
By choosing the reference rotation,
$$
 \|a_u-e(D_\infty(t+ih))w_u\|_2^2=2V_i .
$$
Hence
$$
          V_i\ge\tfrac12\big(T_z(a_u)-T_z(w_u)\big)^2 .
$$
A fixed relative deviation on intervals of positive tapered
mass therefore forces weighted signed gain of order
$\delta=\ln R/R$ by Cosine Loss (1).

### Summing many disjoint tests

There is an order-one version. Take a fixed compact interval
$[z_0,z_1]\subset(0,nu)$ and grid
$$
      z_\ell=z_0+\ell(n+2)\delta,\qquad z_\ell<z_1,\quad \ell\ge0.
$$
Write $T_\ell$ for the test using (16) at $z_\ell$. The
projections (16) are pairwise orthogonal. Each test is a
contraction of norm differences on its own projection space,
since $\mathcal L_S$ is the maximum of norms of orthogonal
projections. Thus
$$
  2V_i\ \ge\ \sum_\ell(T_\ell(a_u)-T_\ell(w_u))^2
   = \sum_\ell (T_\ell(a_u)-\sqrt{\delta H_n(z_\ell)})^2+o(1).
$$
The last equality holds uniformly by (15), since the vector
of norm errors is $o(1)$ in $\ell^2$ and all three vectors
of scores are bounded there. In particular
$$
 \left\langle (g_0+g_1)/2\right\rangle_\omega
    \ \ge\ .242275\left\langle
         \sum_\ell(T_\ell(a_u)-\sqrt{\delta H_n(z_\ell)})^2
                  \right\rangle-o(1).
$$
The expected sum of tested squared scores for $w_u$ tends
to $(n+2)^{-1}\int_{z_0}^{z_1}H_n(z)\,dz>0$. The spectral
counts concern the true omitted list and a finite prefix,
and no discrepancy between them has yet been established.

## 9. Sorting the frequencies at every individual denominator

There is a more local rank law which does not need the
second-order arithmetic correction or moving shell thresholds.
Use $W$ of §8. Fix a degree $n\ge1$ and let $\mathcal D_n$
consist of products $D$ of $n$ distinct primes in $(m,U]$.
For each such $D$ use the grid set
$$
  E_D=\{0\le s<N:\ \|s/N-a/D\|\le W/N
                       \text{ for some }(a,D)=1\}.
$$
These sets are disjoint as $U^{2n}W=o(N)$. Sort the absolute
values of $\widehat f(s)$ for $s\in E_D$ nonincreasingly,
padding with zeros. Put
$$
   S_r(D)=\lfloor D R^{-r+1/2}\rfloor\quad(0\le r\le n),
   \qquad S_{n+1}(D)=0 ,
$$
and let $C_{D,r}(f)$ be the Euclidean norm at ranks
$S_{r+1}(D)+1$ through $S_r(D)$. Define
$$
   \pi_p=\frac8p\max\left(0,
                \left\lfloor\frac{uR-\lfloor\ln(p/m)\rfloor}b
                                                \right\rfloor\right),
   \quad w_D=e^{-\lambda}\prod_{p\mid D}\pi_p,\qquad
   B_{n,r}=2^{-n}\binom nr .
$$
The rank law on this grid is
$$
 \boxed{\displaystyle
    \sum_{D\in\mathcal D_n}\sum_{r=0}^n
       |C_{D,r}(w_u)^2-w_D B_{n,r}|=o(1).}                      \tag{17}
$$
In particular $w_D$ depends only on the degree, prime
locations, scale and $u$. Neither the step nor the arithmetic
of the physical trial enters the predicted vector. Summing
over $D$ gives $e^{-\lambda}\lambda^n/n!+o(1)$ for the total
mass at degree $n$.

Here are details of the additional uniformity in (17).
In §3 let $M_p^{\rm N}$ and $M_p^{\rm B}$ be the masses of
nontrivial narrow and broad local characters at $p$.
The proof of (6) also gives
$$
   \sum_{m<p\le U}
       (|M_p^{\rm N}-\pi_p/2|+|M_p^{\rm B}-\pi_p/2|)=o(1).
                                                               \tag{18}
$$
Indeed the Parseval norms of the two separated pieces
at each unmerged prime are exactly $4J_i/p$ before removal
of $k=0$. All errors are summed in absolute value by the
same Cauchy estimates used for (6). The low bins, omitted
collision primes, all intermediate characters and $k=0$
terms of the separated pieces cost $o(1)$ in total.
Also the omitted primes $P<p\le m$ have selected mass $o(1)$.
Thus, summably over all $D$, the mass of rational modes
of denominator $D$ having exactly $j$ narrow factors and
$n-j$ broad ones is $w_D B_{n,j}$ up to $o(1)$ summed
absolute errors. This follows by telescoping the product
using (18), bounded total prime masses and
$\prod_{p\nmid D}(1-a_p)=e^{-\lambda}+o(1)$ uniformly for
fixed $n$.

For each $r$ the largest $S_r(D)$ grid entries on $E_D$
can recover at least all the masses with $j\ge r$ up to
summably small errors. There are at most
$O_n(D R^{-r}(\ln R)^{C_1 n})$ such rational modes by
counting local narrow characters. Allow $R^{1/4}$ nearest
grid points per mode. These fit both in $E_D$ and within
the rank budget, and their missed tails cost $O(R^{-1/4})$
in total by §2. One may work with disjoint grid clusters
of radius $W$ for *all* rational modes in §2, since their
total missed energy in the disjoint larger windows is
$O(1/W)$ and the aggregate error is $o(1)$ in row norm.

Conversely (5) implies on the high noncolliding primes
$$
 \begin{split}
 \sum_p\left(p\sum_{k\text{ narrow}}|b_p(k)|^4\right)^{1/2}
                                      &\ll R^{1/2}(\ln R)^{C'},\\
 \sum_p\left(p\sum_{k\text{ broad}}|b_p(k)|^4\right)^{1/2}
                                      &\ll (\ln R)^{C'} .
 \end{split}                                                  \tag{19}
$$
Indeed on bin $i$ the fourth-power sums over primes and
characters for the narrow and broad pieces respectively are
$O((\ln R)^{C'}R/M_i^2)$ and $O((\ln R)^{C'}/M_i^2)$ by
(5). Apply Cauchy over the $O(M_i/R^2)$ primes with
$p\ll M_i$ and sum over $O(R)$ bins.

Fix any choice of at most $S_r(D)$ places per $D$.
For rational modes $\theta$ with denominator $D$ and
$j<r$ narrow factors let $w_\theta$ denote their individual
squared masses. A cluster has sum of fourth powers at most
$w_\theta^2$. Thus the total energy at the chosen places
from this type is at most
$$
  \sum_{D\in\mathcal D_n}
      \left(S_r(D)\sum_{\theta:D,j} w_\theta^2\right)^{1/2}
               \ll_n R^{-r/2+1/4+j/2}(\ln R)^{C'n}=o(1).
$$
To see the inequality, separate the finitely many assignments of
the $j$ narrow factors before taking the square roots. The
remaining expression is a product over primes, bounded after
summing by the right sides of (19) times $R^{-r/2+1/4}$.
Together with the count lower bound this proves the cumulative
rank law, with summed absolute errors since the omitted
nonnegative error bounds also sum to $o(1)$. Taking differences
proves (17).

### A finite-list comparison

Allow a finite list of positive $u$, and degrees $1\le n\le n_0$
for fixed $n_0$. For each $u$ put
$$
 E_u(t)=\sum_{n=1}^{n_0}\sum_{D\in\mathcal D_n}\sum_{r=0}^n
          \big(C_{D,r}(a_u)-\sqrt{w_D B_{n,r}}\big)^2 .
$$
One may add the remaining block after all these rank bands
with predicted squared norm
$1-\sum_{n=1}^{n_0}\sum_{D\in\mathcal D_n}w_D$.
This is positive for large $X$ by the degree masses above.
One may also separate the constant coefficient itself
with predicted squared norm $e^{-\lambda}$ and reduce the
remaining prediction accordingly. Then
$$
 \boxed{\displaystyle
 \left\langle (g_0+g_1)/2\right\rangle_\omega
       \ \ge\ .242275\left\langle\max_u E_u(t)\right\rangle-o(1).}
                                                               \tag{20}
$$
Indeed taking moduli, sorting independently in each $E_D$
and taking the Euclidean norms on any disjoint rank blocks
is a contraction from the row norm to the Euclidean norm
of the reported vector. Sorting contracts by the rearrangement
inequality, and the other steps are Parseval and the reverse
triangle inequality. The omitted vector has $o(1)$ total
squared error by (17) and $(\sqrt x-\sqrt y)^2\le|x-y|$.
Apply this contraction to the rotated lists as in §8 and
then Cosine Loss (1). This proves (20). Every observed
statistic on the right is computed from actual finite
prefixes without any chosen input deletion.

## 10. The unweighted comparison with the full rank vector

Take $E_u(t)$ with the remaining block as in §9, including
the constant coefficient in that block. With this choice the
two vectors compared have norm one. Write $E_*=\max_u E_u$ as
in (20), and take $x_0^2=[\|P_1 a_{1/4}\|_2^2]$ on the
original intact phase at the unmodified $L$, independent of
this list. Then
$$
 \begin{split}
  \big|[\mathbb E_r e(A_i)]\big|
         &\le x_0\,[ (1-E_*/2)^2]^{1/2}+o(1),\\
  \left\langle(g_0+g_1)/2\right\rangle_\omega
         &\ge .48455\langle E_*-E_*^2/4\rangle-o(1).            \tag{21}
 \end{split}
$$

Indeed §9 works equally for $v w_u$ in place of $w_u$,
uniformly over all unit row vectors $v$ in the space of
functions constant on $J$ equal consecutive blocks of rows
and zero on the unused rows as in Critical Spectrum §4,
for each fixed $J$. Combine the zero frequency and its
window in the remaining block. The only transfer change
is in §2. Multiplying by $v$ preserves the error there
since $\|v\|_\infty=O_J(1)$, and each cluster has norm one
before applying its rational coefficient, with loss
$O_J(1/V)$ of squared mass outside the nearest $O(V)$ entries
by the geometric sum on the blocks. In particular the same
upper and lower bounds of §9 apply, including the inequality
on the sum of fourth powers within a cluster.

Since $\mathcal Z=a_u\overline{w_u}$ for the complete remote unit
$\mathcal Z=e(D_\infty(x))$, the modulus of the inner product
of $\mathcal Z$ with $v$ is the modulus for $a_u$ with $v w_u$.
It is bounded by the inner product of their nonnegative
rank vectors by rearrangement and Cauchy on each block.
Therefore
$$
           \|\operatorname{pr}_V \mathcal Z\|_2\le1-E_*/2+o_J(1)
$$
for the block space $V$. Here are details of the averaging,
using [Critical Spectrum §4](paired-intact-critical-spectrum.md#4-the-unweighted-comparison)
and [Hankel §6](paired-intact-hankel.md#6-using-the-squared-loss-directly).

Write $R_0=\lfloor N/J\rfloor$ and define
$$
 M(t)=\mathbb E_r e(D_L(t+2rh)),\qquad
 Z(t)=R_0^{-1}\sum_{s=0}^{R_0-1} e(D_\infty(t+2sh)).
$$
Averaging $|Z(t)|^2$ over the scan gives the average of
$\|\operatorname{pr}_V \mathcal Z\|_2^2$ up to $o_J(1)$,
where $\mathcal Z=e(D_\infty(t+2rh))$. Indeed each block
corresponds to translating $Z$ by $O(Nh)=o(X)$ and the unused
fraction of rows tends to zero. This works for both the ordinary
and the central tapered average, since the taper has bounded
variation and mass $\gg X$.

The reference unit is within $o(1)$ of $e(D_\infty(t+ih))$
by [Disjoint (5)](paired-disjoint.md). Average the intact
correlation over simultaneous translations by $2sh$ with
$0\le s<R_0$. Since $|M(t+2sh)-M(t)|\le 2s/N$ this gives
$$
 \left|[\mathbb E_r e(A_i)]\right|
 \le [|M|^2]^{1/2}[|Z|^2]^{1/2}+O(1/J)+o_J(1).
$$
Use $[|M|^2]^{1/2}\le x_0$ and the projection estimate above.

For the tapered average apply the same argument with
$M$ replaced by $M_\infty(t)=\mathbb E_r e(D_\infty(t+2rh))$.
We have $M_\infty(t)=\mathbb E_r Z(t+2rh)+O(1/J)$ by
translating the row interval. Jensen's inequality and
translation therefore give
$$
 \left|\left\langle\mathbb E_r e(Y_i)\right\rangle\right|
   \le \langle|Z|^2\rangle+O(1/J)+o_J(1)
   \le \left\langle(1-E_*/2)^2\right\rangle+O(1/J)+o_J(1).
$$
Send $J$ to infinity after the scale. Apply Cosine Loss (1)
to obtain the second inequality in (21). It improves (20)
with the remaining block included since $0\le E_*\le2$.
