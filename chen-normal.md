# Normal binary phases on dense matchings of strict pairs

The [frequency bound](chen-frequency.md#5-how-many-binary-digits-are-tested)
gives a strict dimension loss for a fixed sequence of matchings.
Two limitations remain even when tests are imposed at **every**
sufficiently large integer scale.

* A normal binary phase can pass every test in a full sequence
  of such matchings. A modified coefficient sequence realizing
  this phase has $2^R\mid J$ on **every** pair satisfying the
  conditions of the frequency theorem, where $J$ is the nearest
  integer to the modified tail difference.
* For each $0<\rho<1$ there is a sequence of genuine matchings
  for which the passing phases have Hausdorff dimension at least
  $1-\rho$, even among normal numbers. The matchings are fixed
  independently of the phase to be tested. The constant in their
  size lower bound depends on $\rho$. This does not give dimension
  one for any one sequence of matchings with a fixed positive
  size constant.

Sections 5 and 6 give a matching linear dependence of the
dimension loss on the matching size constant, for a fixed
sufficiently wide valuation band.

The examples retain many strict pairs common to the actual
totients and the modified data. Neither construction retains
full multiplicativity. A normal modified phase is irrational,
so its tail difference at distinct sites can never equal an
integer exactly. The examples concern the rounding congruences.

## 1. The statements in detail

Fix the parameters of [the frequency theorem](chen-frequency.md#1-the-result)
with $0<\kappa<1$ and $D,\alpha,\beta,\gamma>0$. Put
$$
  L=\ln X,\quad B=\ln L,\quad b=\sqrt{6B/\ln B},\quad
  a=2B-b\left(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\right),
$$
and use $h=\lfloor\alpha b\rfloor$ and $R=\lfloor\kappa B\ln B/\ln2\rfloor$.
For a pair $2.4X\le v<n\le2.7X$ put
$$
       Z_\theta=(2^{n-2}-2^{v-2})\theta,\qquad
       K=\lfloor X/L^4\rfloor,\qquad E=\lfloor L/B^3\rfloor .
$$
We will use $K$ as a digit precision, unrelated to the physical
depth of the two sites. For $a_i=\varphi(i)/2$ let $P,T$ be
[the entering prefix and tail differences](chen-rounding.md#1-one-pair).
Thus $Z_{S-3/4}=P+T$. Use tildes for the corresponding quantities
of a modified sequence, with $\widetilde S-3/4=\sum_{i\ge3}2^{1-i}\widetilde a_i$.
Phases are taken in $[0,1]$. We number binary digits starting
at one after the point.

In **each** construction there is a matching of true pairs at
each sufficiently large integer $X$, with all the conclusions of
the frequency theorem. For every phase $\theta$ in the specified
set and every pair of this matching,
$$
               \operatorname{dist}(Z_\theta,2^K\mathbb Z)
                          \le 2^{-K}.                         \tag{1}
$$
In particular [the orbit inequality (6)](chen-frequency.md#5-how-many-binary-digits-are-tested)
holds, since $K\ge\max(R,\beta b)$ eventually. Every such phase
is realizable up to a dyadic additive constant as
$\widetilde S-3/4$. The same pairs give all the conclusions of
the frequency theorem for the modified sequence. Moreover
$$
    |\widetilde T-J|\le2^{-K},\qquad
    2^K\mid\widetilde P+J,\qquad
    v_2(J)=v_2(\widetilde P)                                  \tag{2}
$$
with $J$ the nearest integer to $\widetilde T$. Here the entering
levels and rounded integers on the two sequences need not be equal.

**Construction A** gives one normal phase with this extra property.
At *every* pair, selected or not, with
$$
       v_2(\varphi(n)),\ v_2(\varphi(v))\le3B,                 \tag{3}
$$
if $2^R\mid\widetilde P$ and
$|\widetilde T-J|\le 2^{-\beta b}$ for an integer $J$, then
$$
            2^E\mid\widetilde P+J,\qquad
                |\widetilde T-J|\le2^{-E}.                    \tag{4}
$$
In particular $2^R\mid J$ since $R<E$. Conditions (3) hold
on the entire class of pairs in the statement of the frequency
theorem. Thus a split of the rounded residues modulo $2^R$ at
a repeated gap is impossible on this class for the modified
sequence. We do not claim the valuation equality in (2) from
(4) alone when both valuations are at least $E$.

**Construction B** gives the dimension lower bound above for
phases satisfying (1) and (2) on the chosen matchings, without
the extra assertion on unselected pairs. In both cases the
sequence $\widetilde a_i$ has linear growth, preserves every
coefficient valuation and agrees exactly with $a_i$ on all
prime powers and on a set of density one. It can preserve
multiplicativity for coprime dilations supported on any prescribed
finite set of primes, as specified in
[the phase realization](chen-markers.md#realizing-the-phase).

## 2. A normal phase using periodic pieces

For large dyadic $Y$ let $E_Y$ and $b_Y$ be $E$ and $b$ with
$X$ replaced by $Y$. Choose an integer $N_Y\in[Y,1.1Y]$
such that
$$
                v_2(\varphi(N_Y+i))>5\ln\ln Y
                       \qquad (|i|\le10E_Y).                 \tag{5}
$$
As in [the protected windows](chen-blind.md#also-excluding-all-small-individual-valuations),
allocate $\lceil 10\ln\ln Y\rceil$ different primes between
$(\ln Y)^2$ and $2(\ln Y)^2$ to each offset, all primes distinct.
The prime number theorem supplies enough. The log of their product
is $O(\ln Y/\ln\ln Y)$, so the simultaneous CRT conditions
that each $N_Y+i$ be divisible by its primes have a solution
in the required interval. This choice is independent of the phases.

On the digit indices $[N_Y,N_{2Y})$, counted from one after the
binary point, repeat the string formed by concatenating all binary
words of length $r_Y=\lfloor(\log_2 b_Y)/4\rfloor$ in lexicographic
order. Its period $q_Y=r_Y2^{r_Y}$ satisfies $q_Y=o(b_Y)$.
The finitely many initial digits are arbitrary. Call this phase
$\theta_0$. It is normal in base two. Indeed for a fixed word of
length $j$, the frequency over a complete period is
$2^{-j}+O(j/r_Y)$ by counting starts inside each length-$r_Y$
word and bounding the boundary starts. The discrepancy over any
subinterval of length $s$ in this piece is
$O(sj/r_Y+q_Y+j)$, including its final boundary. Summing over
pieces through any digit $x$ gives $o(x)$.

If the digit indices $[i-2-F,i+F]$ lie in one piece, for a positive
integer $F$, then
$$
            2^{i-2}\theta_0\equiv 2^F z_i+\varepsilon_i\pmod{2^F},
            \qquad |\varepsilon_i|\le 2^{-F-2},              \tag{6}
$$
where $z_i$ is the fraction formed by continuing the periodic
digits starting at $i-1-F$ forever. Its denominator divides
$2^{q_Y}-1$. The error bound follows by keeping the digits through
$i+F$. For two sites in the same piece in the same residue class
modulo $q_Y$, the fractions $z_i$ are identical for common $F$.

At any site satisfying (3), the interval in (6) with $F=E$
is inside one piece by (5), since any nearby boundary has
$Y\asymp X$, $E_Y\sim E$ and $\ln\ln Y=B+o(1)$. On subtraction,
the main term is $2^E(z_n-z_v)$ where $z_n,z_v$ may come from
different pieces. Their denominators are odd with product at most
$2^{o(b)}$. If the main term is within $2^{-\beta b}+2^{-E-1}$
of an integer it must therefore **be** an integer, hence a
multiple of $2^E$. After realization $Z_{\theta_0}\equiv\widetilde P+\widetilde T\bmod 2^E$.
Thus $\widetilde P+J$ is within $2^{-\beta b}+2^{-E-1}<1/2$ of a
multiple of $2^E$, so it is that multiple and (4) follows. In fact the same
argument only needs $|\widetilde T-J|\le1/2$ if $2^h\mid J$,
since $2^h\mid\widetilde P$ as well. If the main term is outside
$2^h\mathbb Z$, its distance to that lattice is at least
$2^{h-o(b)}$. If it belongs to that lattice, it is already a
multiple of $2^E$ by the odd denominators. The integer
$\widetilde P+J$ is then within $1/2+2^{-E-1}<1$ of a multiple
of $2^E$, which again proves (4).

## 3. One fixed sequence of matchings

Use the [phase realization](chen-markers.md#realizing-the-phase)
with a common choice of the initial root, the progression of
roots and the finite set of dilation primes, independently of
the target phase. The greedy changes depend on the phase but
the set of **possible** changes does not. We record that this
set has size $o(X/b^2)$ in $[X,4X]$. Put $U=L/\sqrt B$. Roots up to $4X$ have count
$O(X/U)$ by their spacing, except for those following a
high-valuation root, whose count is $O(Xe^{-cU})$ as in the
linked proof. Uniformly for $\sqrt X\le y\le4X$, the same argument
gives $O(y/U)$ roots through $y$. Indeed roots below $\sqrt y$
cost at most $\sqrt y$, while on $[\sqrt y,y]$ the spacing
parameter of the linked proof is comparable to $U$. Thus copies with
multiplier $t\le\sqrt X$ cost $O(X/U)$ in total by
$\sum_t1/t<\infty$. Larger multipliers cost $O(X^{3/4})$ by
$\sum_t1/\sqrt t<\infty$. The linked bound on the exceptional
positions where changes can exceed $\exp(O(U))$ or fail
divisibility by $2^{\lfloor U/2\rfloor}$ likewise applies
uniformly on a common exceptional set of size $O(Xe^{-cU})$.

Run the [gcd matching proof](chen-dense.md#5-matching-and-size)
with [the frequency refinements](chen-frequency.md#3-recovering-the-line-estimates)
on the actual coefficients. Adjoin to the key the piece containing
the center and its residue modulo that piece's $q_Y$. This costs
$B^{O(1)}$ since the center range meets $O(1)$ pieces.
The key surplus still tends to infinity uniformly and both
exceptional ratios tend to zero. Indeed the first has a fixed
exponential saving in $b$ and the second in $B^2$. Strengthen
the real lower bound to $4|T|>2Xe^{-B^2}$, permitted by the
[same arbitrary-line estimate](chen-edges.md#2-a-real-window-on-a-prime-line)
with $\Lambda=B^2-\ln 2$. The upper bound from the matching bins
is $|T|\le X2^{-2Db}$ where $D>0$ is the fixed size parameter
in the gcd construction. Use the usual disjoint matching and
visibility deletions on the true pairs, deferring the removal of
gaps of low multiplicity.

Delete pairs with a possible edit at either center or its
successor, or an exceptional position within $100L$ of either
center. The cost is $o(X/b^2)$ by disjointness. On all survivors,
simultaneously for all targets, the increments on both sites
and their successors are unchanged, and
$$
   \widetilde P_{i-1}\equiv P_{i-1}\pmod{2^R},\qquad
   |\widetilde T_i-T_i|\le X^{o(1)}\qquad (i=n,v) .
$$
The first estimate uses $R=o(U)$ and the second uses linear
growth for the tail beyond $100L$. These preserve the prefix
match, the individual low valuations, the middle level, the
exact two-step return and both real size bounds by the margins
above. Current parities are unchanged.

Also exclude centers within $2K$ of a piece boundary. This
costs $O(K)=o(X/b^2)$. Then (6) with $F=K$ gives (1) for
$\theta_0$, by the two additional entries of the key.
For all phases agreeing with $\theta_0$ on the two digit
intervals in (6), the same argument gives (1). As $K=o(X)$,
any fixed dyadic addition to the phase disappears modulo $2^K$
on these sites for large $X$. In the realization one may
use a **common** dyadic denominator by choosing its reciprocal
smaller than the first mesh, whose size is independent of
the target. Consequently (1) puts $\widetilde T$ within $2^{-K}$
of an integer $J\equiv-\widetilde P\pmod{2^K}$. The real size
bounds give $0<|J|=O(X)<2^K$ and hence the valuation equality
in (2). Also $2^h\mid J$ since $h<R$. The modified entering level
is $O(\log X)$ and is visible. Finally, when all deletions are
complete, removing gaps of multiplicity below $2^{Db}$ costs
$O(X2^{-Db})=o(X/b^2)$ by the gap bound $X2^{-2Db}$.
This proves the first assertion. The second construction makes
one more selection before that final gap deletion.

## 4. Passing sets of positive dimension for predetermined matchings

Fix $0<\rho<1$. On each $[Y,2Y)$ for large dyadic $Y$, partition
the digit indices into $\lceil(\ln Y)^3\rceil$ consecutive
blocks of as equal lengths as possible. Select each block
independently with probability $\rho$. We show that there is a
**single** deterministic choice with the following properties.

1. The union of selected blocks has natural density $\rho$.
2. At every sufficiently large integer $X$, a proportion at least
   $\rho^2/2$ of the pairs from Section 3, after the next boundary
   deletion and before discarding gaps, have both digit intervals
   $[i-2-K,i+K]$ wholly in selected blocks.

Indeed for each $X$ delete centers within $2K$ of any block
endpoint. This costs $O(L^3 K)=O(X/L)=o(X/b^2)$, and thereafter
each required digit interval lies within one block. The expected
number of pairs with both blocks selected is at least $\rho^2$
times the remaining count, including pairs in a single block.
Changing one block selection changes this number by at most
$O(X/L^3)$, by disjointness of the pairs. There are $O(L^3)$
relevant blocks. The bounded differences inequality therefore
bounds the probability of failure of property 2 by
$$
                      2\exp(-c_\rho L^3/b^4),
$$
which is summable over integer $X$. Here the constant also
depends on the fixed lower bound for the matching size.
For property 1 apply the same inequality to the selected length
up through each integer $x$. The sum of squared change bounds
is $O(x^2/(\ln x)^3)$ by summing the squared block lengths on
dyadic intervals. Hence for any fixed $\epsilon>0$ the
probability of a discrepancy $>\epsilon x$ is summable in $x$.
For both estimates, revealing the independent choices one at a
time gives a martingale whose successive conditional ranges have
length at most the change bounds, so the usual exponential bound
is $2\exp(-2u^2/\sum c_i^2)$ for deviation $u$ and change bounds
$c_i$. Applying Borel–Cantelli, with $\epsilon$ tending to zero
through reciprocals of integers, proves both properties.

Freeze such a choice. Retain the pairs in property 2 and perform
the last gap deletion of Section 3, before choosing any new
digits. This leaves $\gg_\rho X/b^2$ pairs with all the required
properties. Keep the digits of $\theta_0$ on the selected blocks
and fill the rest independently with fair bits. This preserves
(1) and (2) on the fixed matchings.

Almost every resulting phase is normal. For any fixed word of
length $j$, occurrences crossing a block or piece boundary cost
$o(x)$ through position $x$, since there are $O((\ln x)^4)$
such boundaries. On selected blocks the period discrepancy
estimate of Section 2 gives frequency $2^{-j}$ up to total
error $o(x)$ in the count, since the sum of the period lengths
over these block pieces is at most a power of $\ln x$. On the
other blocks the strong law gives the same frequency by counting
starts in each residue class modulo $j$ separately, omitting the
boundaries. A cylinder of length $m$ has probability at most
$2^{-(1-\rho)m+o(m)}$ by property 1. Covering intervals by
adjacent dyadic intervals gives a mass bound $O_s(|I|^s)$
for each $s<1-\rho$. The full-probability normal set therefore
has dimension at least $1-\rho$. The same holds after the
dyadic shifts of realization by countable stability of dimension.

Thus zero entropy cannot be inferred from the frequency lower
bound and the unshifted inequalities on an arbitrary predetermined
sequence of these matchings. The dimension gap in the upper
bound depends on the fixed parameters and matching size constant.
The large dimension assertion here does not apply to an intersection
over **all possible** matchings, or to a matching chosen separately
for each tested phase.

## 5. Optional strengthening to a fixed fraction of the scale

A deterministic variant of Section 4 gives a matching size
$\gg \rho X/b^2$ and precision $K=\lfloor c_\rho X\rfloor$
in (1) and (2), where $c_\rho\gg\rho$. Here the implicit
constants in the two lower bounds are independent of $\rho$.
The threshold on $X$ can depend on $\rho$. This version too has
dimension at least $1-\rho$ among normal phases. It only concerns
the fixed matchings, as in B.

Use mesh scales $Z_j=\lfloor1.01^j\rfloor$ and construct one
matching at $Z=Z_j$ to serve **every** integer
$Z_{j-1}<X\le Z_j$. Write $B_Z,b_Z,a_Z,R_Z$ for the parameters
at $Z$, where $a$ is the location in the frequency theorem.
Keep $\kappa$ fixed but increase each of $D,\alpha,\beta,\gamma$
by one in the matching proof at $Z$, using primes on letters for
these increased constants. In Section 3 above take
$4|T|>3Ze^{-B_Z^2}$, using $\Lambda=B_Z^2-\ln3$ instead.
Use either $[2.41Z,2.46Z]$ or $[2.58Z,2.63Z]$, choosing one
whose enlargement on each side by $.01Z$ lies in one periodic
piece of Section 2. This is possible since successive boundaries
have ratio at least $2/1.1$ and the enlarged intervals are disjoint.
The proof at either interval has the same order of magnitude.
Indeed the [fixed proportional interval estimate](chen-large-uniform.md)
with the [larger prime factors allowed in the multipliers](chen-short.md#2-large-primes-in-the-chen-multipliers)
gives the required lower bound at each surviving multiplier pair.
Use scale $2Z$ and take the constants for the more restrictive
of the two interval estimates. The predecessor estimates use progressions of the same
length up to fixed constants, the upper bounds on bad pairs
can use the whole scale, and the key count only decreases.
The two choices therefore admit a common fixed positive lower
constant, also independent of $\rho$. As in Section 3, adjoin
the residue of the center modulo its piece's period.

Put $m_*=\lceil100/\rho\rceil$ and partition the chosen interval
into $m_*$ equal cells. After the possible-edit and true visibility
deletions, discard pairs meeting two cells. They cost at most
$O(m_* Z 2^{-2D'b_Z})=o(Z/b_Z^2)$ by the gap bound and disjointness.
Keep a most numerous cell and perform the last deletion for gaps
occurring fewer than $2^{D'b_Z}$ times among its pairs. It costs
$O(Z2^{-D'b_Z})=o(Z/(m_*b_Z^2))$. The result has
$\gg Z/(m_*b_Z^2)$ pairs, with the implicit constant independent
of $m_*$. Freeze to $\theta_0$ all the digits in this cell
enlarged by $.003Z/m_*$ at each end. The enlargement lies
in the same periodic piece. With $c_\rho=.001/m_*$, both digit
intervals in (6) at $F=\lfloor c_\rho X\rfloor$ lie in the
enlargement throughout the mesh range. Equations (1) and (2)
follow as before, since also $i-2-F\to\infty$ at both sites.
The modified lower real bound is $4|\widetilde T|>2Ze^{-B_Z^2}$
and the modified upper bound is at most $2Z2^{-2D'b_Z}$ for
$|\widetilde T|$, by the same error estimates.

Here are the other transfers explicitly. For all large $j$,
$1\le Z/X<1.011$, so both candidate intervals are contained
in $[2.4X,2.7X]$. We have $B_Z-B=O(1/L)$, whence
$B_Z^2-B^2=o(1)$, $b_Z-b=o(1)$ and $a_Z-a=o(1)$.
Since $B\ln B$ is increasing and changes by $o(1)$,
$0\le R_Z-R\le1$. Thus the matched prefixes at the mesh
scale give the required prefix match at $X$ and
$r\le R_Z-\gamma'b_Z\le R-\gamma b$ eventually. The low
individual valuation bounds transfer with fixed implied constants.
The increased $\alpha',\beta'$ suffice for both rounding
requirements on the original data since $b_Z\ge b$ eventually.
The modified data satisfy them by (2). The lower real bound follows
from $Ze^{-B_Z^2}\ge(1-o(1))Xe^{-B^2}$. The upper bounds on the
gap, increment, entering and return levels and absolute real
difference transfer since $Z2^{-D'b_Z}=o(X2^{-Db})$.
Repetition at least $2^{D'b_Z}$ suffices at the new scale.
For current parity use the [translated-prime estimate](two-unit-return.md#6-returning-to-the-two-columns)
afresh at $X$, which uses only the centers in the indicated
interval and has the same conclusion for both sequences.

For the frozen digit set, a mesh interval touching $[1,x]$
has $Z\le x/2$. Since
$\sum_{j:Z_j\le x/2} Z_j\le 52x$ eventually, its upper density
is at most $52\cdot.056/m_*<\rho$. There are only $O(\ln x)$
intervals to consider. Fill the complement with independent
fair bits. The normality and dimension arguments of Section 4
still apply, since the frozen segments have only $O(\ln x)$
boundaries and the upper density bound suffices for dimension.

## 6. A matching linear dependence in the dimension upper bound

Here is also a quantitative refinement for the original problem.
Fix constants $C,\sigma>0$. At each integer scale take any
**predetermined** disjoint matching of pairs as in the frequency
theorem, with $v_2(\varphi(n)),v_2(\varphi(n+1))\le a+Cb$
at the larger center $n$.
Consider phases for which at least $\sigma X/b^2$ pairs pass
[the original orbit inequality (6)](chen-frequency.md#5-how-many-binary-digits-are-tested).
At $N=\lceil 2.7X\rceil$, those phases occupy at most
$$
                 2^{N-(\sigma e^{-2C}-o(1))X}                 \tag{7}
$$
binary cylinders of length $N$. Thus the set passing this often
at infinitely many integer scales has Hausdorff dimension at
most $1-\sigma e^{-2C}/2.7$ whenever nonempty. For phases
passing at **every** sufficiently large integer scale, the
denominator $2.7$ can be replaced by $.3$. In light of Section 5 the order
of the loss in $\sigma$ cannot be improved in general, with $C$
a sufficiently large fixed constant. In that construction the
band constant $C$ is chosen before $\rho$. Only the size of the
retained cell and the sufficiently large scale depend on $\rho$.

### The load of the larger set of candidate centers

For this purpose use the upper envelope obtained by truncating
the valuations, as in [the count of low sites](chen-frequency.md#4-counting-sites-with-two-low-valuations).
Write
$$
 F(x)=\sum_{\substack{\exp((\ln B)^2)<p\le X^{1/B^6}\\p\mid x}}
                        v_2(p-1).
$$
For uniform integer $x\in[2X,3X]$ and $r\le4$ distinct offsets
$0\le j_1,\ldots,j_r\le R+3$, one has the two-sided estimate
$$
       \Pr\big(F(x+j_k)\le a+Cb\ (1\le k\le r)\big)
                           =(1+o(1))(e^C/b)^r                 \tag{8}
$$
uniformly. Here it is important that no roughness conditions
are imposed on $x$. To see this, in
[the record comparison](chen-typical.md#1-a-typical-set-for-individual-centers)
use only the primes defining $F$, and take **both** consecutive
Bonferroni truncations on the unrecorded primes, at orders
$\lceil B^3\rceil$ and $\lceil B^3\rceil-1$. The offsets are
distinct modulo every such prime. The expected number of nonempty
primes in the independent model is $O(B)$. For patterns of at
most $m=\lceil B^3\rceil$ nonempty primes the summed model error
is at most $e^{O(B)}(O(B))^m/m!$, by the same factorial moment
bound as there. Overflow is controlled by the order-$m$ moment
in both models. Each expanded modulus is at most
$X^{2m/B^6}=X^{o(1)}$ with at most $(2r)^{2m}=X^{o(1)}$
terms per modulus, so the normalized counting error is
$X^{-1+o(1)}$. This gives an additive $o(B^{-4})$ comparison.

By [the weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
and the coupling in the low-site count, the independent records
couple to independent compound Poisson sums with parameter $B$
and mark masses $2^{-j}$, with errors $O((\ln B)^2)=o(b)$
outside probability $O(B^{-4})$. Sandwich at these two shifted
thresholds and use [the distribution asymptotic (3)](poisson-extremes.md#1-a-single-exponential-tilt)
for each sum. Both additive errors are $o(b^{-4})$, proving (8).

For each digit $i$ let $w_i$ count **all** integers $n$ for
which $F(n),F(n+1)\le a+Cb$ and
$i\in[n-1-R,n-2]$. These are $R$ possible starts
$n\in[i+2,i+R+1]$. On uniform $i\in[2X,3X]$, put
$\mu=R e^{2C}/b^2\to\infty$. Formula (8) gives
$$
  \mathbb E w_i=(1+o(1))\mu,\qquad
  \mathbb E w_i^2=(1+o(1))\mu^2+O(R/b^2+R/b^3).
$$
Indeed distinct nonadjacent starts use four offsets and adjacent
starts use three. Hence $\sum_i|w_i-\mu|=o(X\mu)$ on this
range, by Cauchy–Schwarz. For any subset of at least
$\sigma X/b^2$ passing pairs let $U$ be the union of the
blocks $[n-1-R,n-2]$ at their larger centers. Then
$$
        \sigma XR/b^2\le\sum_{i\in U} w_i\le |U|\mu+o(X\mu)
$$
since $F\le v_2(\varphi)$ and the larger centers are distinct.
Thus $|U|\ge(\sigma e^{-2C}-o(1))X$ uniformly. In particular
$\sigma e^{-2C}\le .3$ is necessary for infinitely many successful
scales, since $U\subset[2.4X-1-R,2.7X]$.

### Reading all overlapping blocks

It suffices to specify the passing subset using $O(X/b^2)$
flags by the site count. Record all digits outside $U$ literally,
then process every passing block in increasing order of its start.
At the block starting at $k+1=n-1-R$, the digits through $k$
have all been recorded or recovered, even if part of the new
block has also been recovered. Thus $m=\lfloor2^k\theta\rfloor$
is known. By the original orbit inequality the fractional part
$x=\{2^k\theta\}$ must satisfy
$$
              \|(1-2^{v-n})(m+x)\|\le2^{-R-\beta b}.
$$
As in the [frequency encoding argument](chen-frequency.md#5-how-many-binary-digits-are-tested),
only a bounded number of length-$R$ words is possible, since
the slope is in $[1/2,1)$. Keep the words consistent with digits
already known, and specify the correct one using $O(1)$ bits.
This recovers the entire union using $O(X/b^2)=o(X)$ additional
bits. Taking terminating expansions and treating the endpoint one
separately gives (7). Summing powers of the cylinder lengths
over integer scales gives the stated dimension bound.

### Passing at every sufficiently large scale

Fix $d>2.7/2.4$ and use $X_j=\lfloor d^j\rfloor$. For all large
$j$ the digit ranges $[2.4X_j-1-R_j,2.7X_j]$ are disjoint,
where $R_j$ is $R$ at scale $X_j$. If the required number of
pairs pass at each scale from some fixed $j_0$ on, the same
encoding at length $\lceil2.7X_J\rceil$ saves at least
$$
    (\sigma e^{-2C}-o(1))\sum_{j=j_0}^J X_j
       =\left(\sigma e^{-2C}\frac{d}{d-1}-o(1)\right)X_J
$$
bits. Indeed the extra costs sum to $o(X_J)$ and decoding
proceeds in digit order. Take the countable union over initial
indices $j_0$, then let $d$ decrease to $2.7/2.4$. This gives
the dimension bound $1-\sigma e^{-2C}/.3$ for the set passing
at all sufficiently large integer scales whenever it is nonempty.
