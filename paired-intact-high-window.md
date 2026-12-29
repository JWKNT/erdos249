# The late slots through the true omission window

On each fixed original row we give an exact asymptotic
for the first harmonic of **any bounded integer combination**
of positions in the last $c\sqrt m$ slots, including
the genuine omissions. The mean is over the ordinary
consecutive starts. Section 7 gives the formula, valid
uniformly even when adding a real linear twist.
For a full suffix it passes from the omitted mean
to zero as the cutoff moves earlier. For any common
bounded weight only boundedly many well-separated masks
can have large correlations. Section 8 gives an exponential
mean-square estimate using all binary masks.

Use [Disjoint](paired-disjoint.md) and
[Fourier Union §1](paired-intact-fourier-union.md). Thus
$m=1+\lfloor\log_2 X\rfloor$, $P=m/10$,
$\Pi=\prod_{q\le P}q$ over primes, $e(z)=\exp(2\pi\mathrm i z)$ and
$$
       V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}
                                        \varphi(d).
$$
Each original trial uses four remote and four reference
columns with the signs of the odd pairing. The remote
depth is $L=\lfloor\log_2(X/(m\exp(\sqrt{\ln m}/4)))\rfloor$
and the reference depth is $m$. Use one reference at a time.

Take any fixed number of distinct translates $n_i=t+b_i$,
$X\le n_i\le5X$ on the ordinary start interval of length
$\asymp X$. One may fix an original row, both references,
gap and step and use addresses anywhere in the original
columns, after merging duplicates.
Use slot depths $j_i=m-s_i$ with
$$
          \ln m=o(\min_i s_i),\qquad \max_i s_i=o(m).
$$
Then for arbitrary real $\theta$, uniformly in all these
choices and for each fixed nonzero integer vector $l$,
$$
      \mathbb E_t e\left(\theta t+\sum_i l_i V(n_i)/2^{j_i}\right)=o(1).
                                                                 \tag{1}
$$
Thus the actual slots have joint limiting Haar law, with no
depth average or residual smooth-factor loss. The intact
comparison remains open.

## 1. An affine phase on short records

Ignore indices with $l_i=0$, write $s=\max s_i$,
$Y=2^{2s}$, and let the record give the divisibilities
at primes through $Y$ for every remaining translate.
Put $a_i=F_P(n_i)-F_Y(n_i)$, where $P=m/10$ and
$F_z(n)=\prod_{p\le z,p\mid n}(1-1/p)$.
Then $V(n_i)=n_i a_i+O(1+Xm/Y)$ uniformly.
Up to $o(1)$ in (1) we therefore have the phase
$$
   \mathrm{constant}(\mathcal R)
     +(\theta+2^{-m+s} A(\mathcal R))t,\qquad
   A=\sum_i l_i 2^{s_i-s}a_i .
$$
In particular $|A|\ll1$.

Apply [Interior Pair §9](paired-intact-interior-pair.md#9-the-record-expansion)
to this record. This works on the ordinary interval
with $N\asymp X$, and gives total variation $o(1)$
to the independent prime-residue model by expanding
bounded tests under both measures, as the CRT rounding
cost is $X^{-1+o(1)}$. For any bounded table with
further free argument $t$ the expansion terms specify
a candidate record and a class of $t$ modulo
$D_\nu=X^{o(1)}$, with error $o(1)$ in mean absolute
value. Furthermore their absolute coefficients satisfy
$$
         \sum_\nu |c_\nu|/D_\nu\le m^{O(1)} .                  \tag{2}
$$
Indeed at primes at most $100$ the partition into
residues costs exactly one after taking reciprocal weights.
All other primes need only first-level indicators.
An active prime in a difference term costs at most
$2h/q$ counting its residue choices, where $h$ is
the fixed number of labels. Thus lifting the support
caps gives the upper bound $\prod_{q\le Y}(1+2h/q)$.
The truncations and choice of moduli here are independent
of the values of the bounded table.

## 2. Avoiding a specified coefficient

For any real $A_*$ we have on true rows
$$
                     \Pr(|A-A_*|<2^{-s/2})=o(1).               \tag{3}
$$
Prove this in the independent model.
Fix an index $i$ with $s_i=s$.
Remove from the primes in $(m^2,2^{s/5}]$ all primes
dividing a nonzero difference of the translates.
This costs $O_h(1/m)$ in reciprocal weight, while
the total reciprocal weight tends to infinity by
Mertens. Thus with probability $1-o(1)$ one remaining
prime hits the chosen translate, necessarily hitting
none of the others.

On this event erase the least such hit, changing its
local state to no hit at any translate. Given the resulting
record, let $A',F'$ be its coefficient and $F_Y(n_i)$
respectively. A possible original coefficient is
$A'+l_i F'/q$ for some erased prime $q$, with
$F'\gg1/\ln Y$ by Mertens. These values are separated
by $\gg 2^{-2s/5}/\ln Y>2\cdot2^{-s/2}$. Thus on the
event in (3) the erasure map is injective. Each original
probability is at most $2/q$ times the new probability,
so the exceptional fraction with a hit is $O(m^{-2})$.
This proves (3).

## 3. Geometric sums in the start

Reduce $\theta$ modulo one. At most one rational
$\theta_*$ of denominator at most $\max_\nu D_\nu$
lies within $X^{-1/2}$ of $\theta$ by rational spacing.
If present, on the original bounded test discard the
exception in (3) with $A_*=2^{m-s}(\theta_*-\theta)$,
then use the short expansion of §1. At all remaining
candidate records
$$
    \left\|D_\nu(\theta+2^{-m+s}A)\right\|
                               \gg D_\nu X^{-1}2^{s/2}.
$$
Indeed take the nearest multiple of $1/D_\nu$ to the
coefficient. If it is $\theta_*$ use the cutoff just made.
Otherwise its distance to $\theta$ exceeds $X^{-1/2}$
and $2^{-m+s}|A|\ll X^{-1+o(1)}$.
Geometric summation over each class now bounds the sum
normalized by the interval length by $O(2^{-s/2}/D_\nu)$.
By (2) the combined cost is $o(1)$, proving (1).

## 4. Entire suffix in every column

Take all mobile and reference slots from a prescribed
depth $j_0=m-s$ through the original cutoffs, with
the original signs, appending the true omissions if
desired. Assume
$$
                    \ln m=o(s),\qquad s=o(\sqrt m).
$$
For any fixed row, real $\theta$ and fixed nonzero harmonic,
$$
    \mathbb E_t e\left(\theta t+
       \sum_i l_i V(t+b_i)/2^{j_i}\right)=o(1),                 \tag{4}
$$
where the distinct labels are the indicated positions
and $l_i$ the signs times that harmonic. More generally
allow any $O(s)$ distinct translates with $j_i\ge m-s$,
bounded integral coefficients and some nonzero at $m-s$.
One can include a bounded test of the full record of
divisibilities at these labels through $Y=2^{2s}$.

Truncate infinite tails after depth $m+s$, a uniform
$O(2^{-s})$ cost. Use §1 with all labels, incurring
error $O(sm2^{-s})=o(1)$ in turns. The full record
costs $O(s\ln Y)=O(s^2)=o(m)$ in the logarithmic budget.
Now $A=O(s)$. Apply §2 with marks in $(m^5,2^{s/5}]$.
Removed primes cost $O(s^2m/m^5)=o(1)$ in reciprocal
sum, each hit on the chosen label is unique to it, and
the erasure ratio is still at most $2/q$ since
$O(s)=o(m)$. Thus (3) holds in the independent model.

Choose $a/d$ with $d\le X^{.3}$,
$|\theta-a/d|\le 2/(d X^{.3})$. Partition the starts
into consecutive blocks of length $d\lfloor X^{.15}\rfloor$,
ignoring a negligible remainder. On each block the factor
$$
                e((\theta-a/d+2^{-m+s}A)t)
$$
varies by $o(1)$ at fixed records.
For each residue modulo $d$ the report at primes dividing
$d$ is fixed. The other primes have independent uniform
residue law up to $o(1)$ in total variation by Interior
Pair §9 applied to the block progression, of length
$\lfloor X^{.15}\rfloor$ per residue. This is uniform
in the block and residue, allowing arbitrary bounded tests.

Thus on every block up to $o(1)$ use the same law of
the residue $r_0\bmod d$ and the record. Its record
marginal is precisely the independent prime model.
The factor $e(a r_0/d)$ is of modulus one. Averaging
over blocks and restoring the slowly varying factor
gives an upper bound in modulus
$$
    o(1)+\mathbb E_{\mathcal R}
       \left|\mathbb E_t e((\theta-a/d+2^{-m+s}A)t)\right|.
$$
By (3) with $A_*=2^{m-s}(a/d-\theta)$, outside $o(1)$
mass this is a geometric sum with slope of absolute
value between $2^{-m+s/2}$ and $o(1)$. Hence the upper
bound is $o(1)$. This proves (4).

## 5. A fixed multiple of the square-root length

Equation (4) holds for arbitrary $\theta$ with
$\ln m=o(s)$, $s\le c\sqrt m$ and any fixed
$c<1/\sqrt{12}$ for the eight columns, even after
appending the actual omitted terms. For just the four
mobile columns use $c<1/\sqrt6$. Write $h=8$ or $4$.
At each depth take at most $h$ distinct translates,
keeping some nonzero coefficient at depth $m-s$.
Truncate tails at $m+\lceil10\ln m\rceil$, and at each
depth $j_i$ record primes through
$$
                 Y_i=2^{\max(m-j_i,0)}m^{10}.
$$
Allow the test of §4 to see all these records including
those of sites of coefficient zero. Both truncation errors
are $o(1)$ and $\ln m=o(s)$ still guarantees the marks
in §4 at the tested site. By Mertens the record has
budget
$$
   \sum_q h_q (\ln q)/q\le \big(h c^2/2+o(1)\big)\ln X ,
$$
where $h_q$ counts sites testing that prime.

Give full residues at $q\le m/\sqrt{\ln m}$, a subpower
modulus. Above that threshold use the positive weights
of [Affine Budget §4](paired-intact-affine-budget.md), without the
transfer to a short record. Fix $\delta,\lambda$ with
$hc^2/2<\delta$, $3\delta<1-4\lambda$, $0<\lambda<.1$.
Use $L=X^\delta$. For $d$ any fixed integer and each
progression of stride $d$ with $\gg X^{1-3\lambda}$
terms, reports at primes dividing $d$ are fixed.
At the other primes the full CRT rounding error is
$O(X^{3\delta-1+3\lambda+o(1)})=o(1)$. Thus all bounded
tests on that progression have the independent mean
up to $o(1)$ uniformly, with the given residues held
fixed. The estimate is uniform for varying $d$.

For the real twist proceed as follows. Choose coprime $a,d$ with
$$
     d\le X^{1-2\lambda},\qquad
     |\theta-a/d|\le2/(d X^{1-2\lambda}).
$$
If $d\le X^\lambda$, take start blocks of length
$d\lfloor X^{1-3\lambda}\rfloor$. The extra exponential
with $\theta-a/d+2^{-m+s}A$ as slope varies negligibly
on each such block at fixed records. Average as in §4,
using the preceding total variation bound in each
residue, and apply (3) in the independent model.

Suppose $d>X^\lambda$. Expand the positive weights and
the full small-prime classes on the entire start interval.
The terms have fixed records, and moduli $D\le X^{3\delta+o(1)}$
with total absolute cost $\sum |c_\nu|/D_\nu=X^{o(1)}$.
Discard terms having at least $m^{.7}$ active large
primes. Their contribution is at most
$$
 O\left(\sum_{k\ge m^{.7}}\frac{(\sum_q 4h_q/q)^k}{k!}\right)=o(1)
$$
by (4) of Affine Budget and $\sum_q h_q/q\ll\sqrt m\ln m$.
Among the remaining terms the total absolute cost at
a fixed $D$ **before** division by $D$ is $X^{o(1)}$.
Indeed there are at most $(O(\sqrt m))^{m^{.7}}$
choices of classes and allocations at the large primes,
with coefficients at most one, and subpower many
small-prime classes.

Unless $\|D\theta\|\le D X^{-1+\lambda}$, geometric
summation costs $O(X^{-\lambda}/D)$ since the record
changes the slope by only $X^{-1+o(1)}$. For exceptional
$D$ in a dyad $[T,2T)$ we have
$$
            \|Da/d\|\ll T X^{-1+\lambda}.
$$
There are none for $T<X^{\lambda/2}$ by rational spacing.
Otherwise counting residues modulo $d$ gives at most
$$
       O((1+T/d)(1+dT X^{-1+\lambda}))
$$
exceptions. Dividing by $T$ gives a fixed power saving
by $X^\lambda<d\le X^{1-2\lambda}$ and
$T\le X^{3\delta+o(1)}$. This absorbs all multiplicities
and dyads, proving (4) with arbitrary twist.

## 6. Boundedly many exceptional deletions

Fix all sites and prime records as in §5, even where the
tested coefficient is zero. Choose a family of bounded
integer tables $b$ on these sites, with the property
that every two distinct tables differ at some depth
$j\le m-s_{\min}$, where $s_{\min}/\ln m\to\infty$.
The tables may be chosen at will before varying $t$.
Write $Z_b$ for the corresponding linear combination
of the actual $V/2^j$. For **any** common complex function
$F(t)$ of modulus at most one and fixed $\eta>0$,
$$
 \#\left\{b:\sup_{\theta,\ |g|\le1}
    \left|\mathbb E_t F(t)g(\mathcal R)e(Z_b+\theta t)\right|
                   >\eta\right\}\le\lfloor\eta^{-2}\rfloor     \tag{5}
$$
eventually. Here $g$ can depend arbitrarily on the record
through all $Y_i$. To see this, choose a fixed number
$\lfloor\eta^{-2}\rfloor+1$ of purported exceptions
with their witnesses. Their test vectors have diagonal
squared norms at most one and pairwise inner products
$o(1)$ by §5 applied at the earliest nonzero coefficient
of their difference. The full record still has the
same budget and can be retained. The Gram operator
therefore has norm $\le1+o(1)$, a contradiction by Bessel.

With $F(t,r)$ arbitrary of modulus at most one, the same
holds on averaging the tested moduli in $r$, with
$\theta,g$ separately optimized at each row, provided
the tables satisfy the pairwise distinction at every row.
Indeed absorb each aligning phase in $g$ and apply Bessel
in the product space. If the distinguishing property
holds after discarding a common $o(1)$ fraction of rows,
the conclusion still holds by the fixed numerical gap
in the last argument. Ordinary scan endpoints can
likewise be replaced by the central taper.

For example take $F=e(A_i)$ at either reference and
$b$ to delete a subset of literal slots from any of the
eight columns in this window. One may take all subsets
at once, or all prefix cutoffs in this range. All except
boundedly many choices have first harmonic bounded by
$\eta$, while the true omission mean is $\rho+o(1)$.
One can insert the conjugate omission as well, by changing
the common $F$. This controls the **modified** tests, and
does not exclude the empty mask among the exceptions.

For single-slot deletions or any fixed number of slots per
mask, the same assertion holds even for arbitrary
$s=o(m)$, $s_{\min}/\ln m\to\infty$, without extra record
weights or with the union of the tested slots' records.
Use (1) on each pair, and for record weights use §4's
short-block argument at the corresponding $o(m)$ total
budget. More generally any preassigned common family of
additional prime reports of sublinear budget is permitted
there provided the least marked prime may still be erased
from the tested terms as in §2.

## 7. A formula continuing through the true omission scale

Keep the bounded integer coefficients and distinct sites
of §5, with the same cap $c\sqrt m$ but now no lower
restriction on $s$. Write $b_0=\ln2$, $B=\ln m$,
$d_i=(m-j_i)b_0$. Let $\mathcal E$ be the event that
no tested site of nonzero coefficient has any prime divisor
$q$ in its own interval $(P,e^{d_i}]$. Let
$$
   I=\sum_{i:\ l_i\ne0}\ln\big(\max(1,d_i/B)\big),\qquad
   Z=\sum_i l_i 2^{-j_i}V(t+b_i).
$$
Then uniformly for all real twists and bounded record
tests $|g|\le1$ as in §5,
$$
   \mathbb E_t g(\mathcal R)e(\theta t)
                     \big(e(Z)-\mathbf1_{\mathcal E}\big)=o(1),
    \qquad
   \Pr_t(\mathcal E)=e^{-I}+o(1).                               \tag{6}
$$
The first estimate is in signed mean. On $\mathcal E$ the
phase itself tends to zero in mean circular distance after
multiplying by the event indicator. In particular the
untwisted first harmonic is $e^{-I}+o(1)$. For a fixed
number of labels these assertions extend through $s=o(m)$
using §4 with sublinear record budget.

The large case $\max_{l_i\ne0}d_i/B\to\infty$ follows
from §§4–5, since $\Pr(\mathcal E)=o(1)$ by the single
marked site and total variation. It remains by subsequences
to consider $\max_{l_i\ne0} d_i=O(B)$. The zero coefficients
may still range over all §5 sites. There are $O(B)$ active
sites, meaning those with nonzero coefficients.
If $k$ of them have $d_i>B$, then $k^2\ll B(1+I)$, since
at most $h$ occur per depth, and $\ln(d_i/B)\gg (d_i-B)/B$
in this range.

In the independent model call a prime at an active site
a mark if
$$
       mB^8<q\le e^{d_i}/B^{12},
$$
excluding all primes dividing a nonzero difference between
active sites. The deleted difference primes have reciprocal
sum $O(B^2m/(mB^8))=O(B^{-6})$. Let $\mathcal E_0$ be
the event of no mark, so $\mathcal E\subseteq\mathcal E_0$.
Each prime can mark at most one active site. By Mertens
the expected count is
$$
         I+O(k\ln B/B+B^{-5}) .
$$
Indeed the changes of logarithmic endpoints at each site
cost $O(\ln B/B)$, even when its mark interval is empty.
Summed squared probabilities are $o(1)$ by
$\sum_{q>mB^8}O(B^2/q^2)=o(1)$. Thus
$\Pr(\mathcal E_0)=e^{-I}+o(1)$, also when $I$ diverges
since $k\ln B/B=o(1+I)$. If $I$ stays bounded, the omitted
prime ranges down to $P$ cost $O((k+1)\ln B/B+B^{-5})=o(1)$
in hit probability, including $d_i\in(\ln P,B]$ at only
boundedly many sites. Consequently in all cases
$\Pr(\mathcal E_0\setminus\mathcal E)=o(1)$. The same
conclusions hold for actual starts by total variation.

On $\mathcal E$ use $V(n)\le n\sum_{q>P,\ q\mid n}1/q$
over primes. For each active site its expected contribution
in absolute value with the event indicator is
$$
  \ll e^{d_i}
    \sum_{q>\max(P,e^{d_i}),\ q\le5X}\frac{1/q+O(1/X)}q
  \ll \frac{\min(1,e^{d_i}/m)}{B}+X^{-1+o(1)}.
$$
Sum geometrically through $d_i\le B$ and use $k=O(\sqrt B)$
if $I$ stays bounded. When $I\to\infty$ direct probability
suffices for the circular distance.

It remains to cancel on the event of at least one mark.
Write $A^*=\sum l_i e^{d_i}(F_P-F_{Y_i})(t+b_i)$.
For every real target $a_*$ in the independent model,
$$
       \Pr\big(\mathcal E_0^c,\ |A^*-a_*|\le B^2\big)=o(1).       \tag{7}
$$
Erase the least mark as in §2, replacing its prime state
by no hit. It hits only one active site. Given the image,
a possible preimage has coefficient
$A^{*\prime}+l_i e^{d_i}F'_i/q$ with $F'_i\gg 1/B$,
by Mertens and $\ln Y_i=O(B)$ at active sites.
On each dyad $T\le q<2T$ at site $i$ at most
$O(1+B^3T^2 e^{-d_i})$ integers can satisfy (7), by spacing.
Each costs probability at most $2/T$ relative to the image,
since even the full record uses only $O(\sqrt m)$ sites.
Summing geometrically over the dyads costs
$O(1/(mB^8)+B^{-9})$ per site. Summing over sites proves
(7). Apply the block argument in §§4–5 including
$\mathbf1_{\mathcal E_0^c}$ in the record test and using
(7) at $a_*=2^m(a/d-\theta)$. Outside this exception the
geometric sum now saves a factor $O(B^{-2})$. The large
denominator argument of §5 is unchanged. This proves (6).

In the absence of the record weight, the right side prediction
is $e^{-I}\mathbb E_t e(\theta t)+o(1)$. Indeed one may
replace $\mathcal E$ by $\mathcal E_0$. If $d\le X^\lambda$
the primes dividing $d$ have total mark probability
$O(B\log X/(mB^8))=o(1)$ in the independent marginal.
All others are independent of $t\bmod d$ there.
Use §5's block comparison and restore the slow factor.
For larger $d$ use the same exceptional-modulus estimate
as §5, applied also with the phase identically zero.

For instance a contiguous block in $h$ columns from depth
$m-s$ ending at $m$ or later, with all coefficients nonzero
and $s b_0=B+C\sqrt B+o(\sqrt B)$ for fixed $C\ge0$, has
$$
                    I\to h C^2/(2 b_0).
$$
This follows by the first-order expansion of the logarithm
and summing a triangle. At $h=4$, $C=1/4$ this gives exactly
the omission mean $\rho$. If $(s b_0-B)/\sqrt B\to\infty$
then this block has vanishing first harmonic. For arbitrary
subsets it is the sum $I$ that gives the estimate.
In particular (5) holds whenever the minimum $I$ over
pairwise differences tends to infinity, by (6).

## 8. An exponential mean-square estimate over all binary masks

Suppose $\ln m=o(s)$, $s\le10^{-4}\sqrt m$. Use every position
from $m-s$ through the original cutoffs in $h=4$ or $8$
columns, randomized independently for inclusion with
probability $1/2$ each. At each included site use any fixed
nonzero bounded integer coefficient, such as the original
sign or its negative. Let $Z_a$ be this turn at mask $a$.
Allow the full divisibility record $\mathcal R$ at all these
sites through $Y=2^{3s}$. Then at every fixed row and for
any common weight $|F(t)|\le1$,
$$
 \boxed{\displaystyle
   \mathbb E_a \sup_{\theta,\ |g|\le1}
       |\mathbb E_t F(t)g(\mathcal R)e(Z_a+\theta t)|^2
                 \le 2^{-s+o(s)}.}                             \tag{8}
$$
The bound also holds averaging in rows, including a common
$F(t,r)$ and row-dependent suprema. In particular the mean
square is exponentially small for the actual first harmonics
after randomized deletions, taking $F=e(A_i)$ and the
negative signs. This does not rule out the empty mask.

### Reduction to a short interval probability

Choose $\theta_a,g_a$ independently for every $a$, and
form the Gram matrix of $g_a e(Z_a+\theta_a t)$ with
uniform mask probability. We bound its maximum absolute
row sum. For a fixed mask $a$ and variable mask $a'$ the
difference coefficients $l_i$ at the sites are nonzero
independently with probability $1/2$. Their values when
nonzero are fixed given $a$. In the notation of §1 take
$$
   A=\sum_i l_i 2^{-k_i}(F_P-F_Y)(t+b_i),\qquad
                      k_i=j_i-(m-s).
$$
Then $A=O(1)$ and $Z_a-Z_{a'}$ is a report-dependent
constant plus $2^{-m+s}At$ up to $O(2^{-s})$ uniformly.

Use the blocks of §4 with $\theta=\theta_a-\theta_{a'}$.
The total variation error for the record on each block
residue is now $O(2^{-3s})$. Indeed fixed primes dividing
the stride are deterministic. Apply
[Suffix Spectrum §3](paired-intact-suffix-spectrum.md)
to the rest, with $O(s)$ active classes per prime and
block progression length $\lfloor X^{.15}\rfloor$ in
place of $X^{.8+o(1)}$. The band expansion still has CRT
rounding at most $X^{-.14}$ since
$(240000+o(1))s^2\le .003m$. All errors
from restoring slowly varying factors and the incomplete
block save a fixed power of $X$. The absolute Gram entry
is thus bounded by
$$
    O(2^{-s})+\mathbb E_{\mathcal R}\min
             \{1,C2^{-s}/|A-A_*(a')|\},
$$
where $\mathcal R$ here uses independent primes, the target
is fixed given $a'$ and the center may vary arbitrarily
with that mask.

### Averaging the coverage cost

Fix a small $\eta>0$ with integer reciprocal and
put $\delta=\sqrt\eta$. Take half-open square cells
$[l,l+\eta)\times[b,b+\eta)$ of the grid of mesh $\eta$
on $[0,1]^2$ with $l\ge\delta$, $b+\eta\le1-\delta$.
Associate to each cell the interval
$$
             [l+b+2\eta,2l+b]\cap[0,1].
$$
Let $U_*$ be the union for occupied cells and put
$w=1-|U_*|$. Use primes with $\lambda=\log_2 q/s$
and depth variable $\beta=k_i/s$. Discard primes dividing
any nonzero difference of sites. Their lost reciprocal sum
is $o(1)$ since $\lambda\ge\delta$ and $\ln m=o(s)$.
Each remaining prime hits at most one site. A cell is
occupied when one such prime hits a site of **nonzero**
coefficient in the cell. Every depth used by the cells
has all $h$ sites, since $\beta\le1-\delta$.

Given a specific pattern of occupied cells, consider the
probability that the prescribed empty cells are empty,
without enforcing any positive hits. For a row of cells
at depth variable $\beta$, set
$$
      u(\beta)=\sum_{\text{empty in row}}
                             \ln((l+\eta)/l),
$$
where $l$ is the lower edge in $\lambda$. Conditional on
the mask, avoiding these hits costs at most
$\exp(-\sum_{i:l_i\ne0}u(k_i/s)+o_\eta(s))$ by independence
at primes and Mertens, with $u$ zero off the grid rows.
On averaging the mask the bound becomes
$$
  \exp\left(-hs\int_0^1
         -\ln\frac{1+e^{-u(\beta)}}2\,d\beta+o_\eta(s)\right).
$$
For $u\ge0$ the negative logarithm is at least
$.3\min(u,\ln5)$ by concavity up to $\ln5$ and monotonicity
thereafter. For each uncovered $t\in[8\delta,1]$ the points
$$
         t/4\le\lambda\le t/2,\qquad \beta=t-3\lambda/2
$$
belong to empty cells. Indeed $\lambda\ge2\delta$,
$2\delta\le\beta\le5/8$ and the endpoints before mesh
rounding are $t-\lambda/2,t+\lambda/2$, leaving margins
larger than $3\eta$.
At fixed $\beta$ these points have
$2\beta/5\le\lambda\le2\beta$, hence logarithmic length
at most $\ln5$. Integrating $d\lambda\,dt/\lambda$ gives
$$
   \int_0^1\min(u(\beta),\ln5)\,d\beta
                     \ge(\ln2)(w-8\delta)_+ .
$$
The probability in question after averaging masks is at
most $2^{-.3hs(w-8\delta)_++o_\eta(s)}$.

### Restoring several hits

Fix the mask and the occupied cells, and test
$|A-A_*(a')|\le2^{-ts}$ for $0\le t\le1$.
Take a minimal subfamily of the intervals covering
$U_*$ up to finitely many points. In increasing order
of the left endpoints $u_i+2\eta$, with $u_i=l_i'+b_i'$
using lower cell coordinates $l_i',b_i'$, the right
endpoints $\min(v_i,1)$, $v_i=2l_i'+b_i'$, are strictly
increasing. Otherwise one interval is redundant. No point
is interior to three such intervals since then the middle
one is redundant. At most one interval is truncated at
one, and the others have length at least $\delta-2\eta$.
Thus the number $J$ selected is $O(1/\delta)$.

Erase the least hit at an active site in each selected
cell. The primes erased are distinct since each hits
at most one site. Relative to the erased probability
each restoration at prime $q$ costs a factor at most
$2/q$. Fix the ordered labels, in at most $O(s)^J$ ways.
Restore in the above order. At stage $i$ the change in
$A$ is $a_i'/q$, with $a_i'$ fixed once the earlier
restorations are fixed. This holds even for repeated
labels since their current Euler products include
the primes already restored. By Mertens
$$
         2^{-(b_i'+\eta)s}/s\ll |a_i'|\ll 2^{-b_i's}.
$$
Each later insertion changes $A$ by at most
$O(2^{-u_{i+1}s})$. A viable value after stage $i$
is thus within $O_\eta(2^{-h_i s})$ of the target,
where $h_i=\min(t,u_{i+1})$, $u_{J+1}=+\infty$.
The values from different primes are separated by
$\gg 2^{-(v_i+3\eta)s}/s$. The sum of the weights $2/q$
of viable primes at this stage is bounded by
$$
      O_\eta(s)\min(1,2^{-l_i's}+2^{-(h_i-u_i-3\eta)s}).
$$
Here the trivial bound uses harmonic summation.
The exponent saved, up to $o_\eta(1)$, is at least
$$
        (\min(v_i,t,u_{i+1}+2\eta)-u_i-2\eta)_+-3\eta .
$$
The positive parts sum to $|U_*\cap[0,t]|$ by assigning
each point to the last interval covering it. Since
$J\eta=O(\delta)$, the restoration weight including label
choices is at most
$2^{-s(|U_*\cap[0,t]|-O(\delta))+o_\eta(s)}$.
This includes the trivial case $J=0$.

The erased states are still subject
to every prescribed empty cell. Apply the preceding
averaged probability bound to these states. Since
$.3h\ge1$ and $|U_*\cap[0,t]|\ge t-w$, summing over
the bounded number of patterns proves
$$
   \Pr_{a',\mathcal R}\big(|A-A_*(a')|\le 2^{-ts}\big)
                        \le 2^{-s(t-O(\delta))+o_\eta(s)}.
$$
Sum over the $O(s)$ dyads in the absolute Gram bound,
then let $\eta\downarrow0$. This proves the row sum
bound $2^{-s+o(s)}$. The Gram matrix is Hermitian, so
its operator norm has the same upper bound. Applying
the analysis operator to $\bar F$ gives (8).
