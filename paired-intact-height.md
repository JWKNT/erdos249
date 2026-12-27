# How large must one weight be in a constant product?

For a single strict gap, consider products of the ordinary first
harmonics of [the original trial](paired-disjoint.md#1-the-statistic).
We keep the odd pairing, the original signs and every term of each
comparison. By the [classification of products](paired-intact-identities.md),
the product of the actual phases is constant on the common scan
exactly when its coefficient polynomial $P$ is zero modulo
$q=2^{m-1}$. If $P=0$ over the integers, the actual and omitted
products both equal one.

Here we minimize the **largest individual weight** required to
get past that obstruction, allowing arbitrarily many factors.
For every fixed gap the answer is $X^{.2+o(1)}$, even with all
admissible steps. Thus products using each trial at most once
with a sign cannot separate the two phases by exact constancy
on the whole scan. The exact answer changes by a factor of two
in addition to the number of steps once two or more are available.
We do not prove a separation at the threshold.

Fix $s=1$ or $2$ permitted references, a common gap, and a nonempty
set of $J$ distinct legal steps $h=p h_0$, $h_0=2\Pi$.
Use both lengths $K=L,m$, all $N$ rows, and all shifts
$0\le d\le16Nh$ for each step. Count a trial only once, with its combined integer
weight for each $(h,K,r,i,d)$. Put $B=2^{m-L}$, $b=m-L$, $C=sN(B+3)$.

For all sufficiently large scales the least possible
$\max|w|$ giving a constant product and $P\ne0$ is
$$
 \boxed{\displaystyle
   \begin{cases}
      \lceil q/C\rceil,&J=1,\\[2mm]
      \lceil q/(2JC)\rceil,&J\ge2 .
   \end{cases}}                                               \tag{1}
$$
In both cases one can insist on $P(2)\ne0$. The constructions
work even with the common shift bound $16N\min h$.

## 1. Capacity

Write $P=\sum_h(x^h-1)Q_h$. In $Q_h$ a trial with reference
$i$, row $r$, $k=2r-i$ and $v=m+ih+d$ contributes its weight
times
$$
         x^{v+kh}-x^v\quad\text{or}\quad
         B x^{v+kh-b}-x^v .                                   \tag{2}
$$
At each vertex there is at most one instance for each fixed
$i,r$, length and orientation. Thus $\|Q_h\|_\infty\le CM$
when $M=\max|w|$. With one step, divisibility of $P$ by $q$ implies
the same for $Q_h$ by monic division. With multiple steps use
$\|P\|_\infty\le2JCM$. These give the lower bounds by the
product classification. Since $16N\max h=X^{.8+.1/\ln 2+o(1)}$, the
scan has only $o(X)$ starts removed on the right, as required.

## 2. Realizing demands on one step

Here and below polynomially many means $m^{O(1)}$. Put
$h_*=\min h$, $a=m+\lfloor8.5N\rfloor h_*$. Use a polynomial
number of target vertices in $a+[-m^{O(1)},m^{O(1)}]h_0$.
In particular their diameter is $o(Nh_*)$. Each target has
all incident trials in (2) available with shifts below
$16Nh_*$. Indeed all reference bases $v$ used at targets
are within $m+[.4N,8.6N]h_*$ at large scales, because
$h\le2h_*$. This also suffices for the paths below.

Suppose target coefficients have the form
$$
                \alpha e_z+f_z,\qquad e_z,f_z\in\{0,1,-1\},
                \qquad e_z f_z\ge0 ,
$$
with both signed lists summing to zero in each residue class
modulo $2h$. Assume $\alpha$ is an integer in $[0,CM]$, with $\alpha<CM$
if any $f_z\ne0$. Here $M$ is the corresponding integer of (1),
so $B\ll M$ and $B=m^{1+o(1)}$.

At each nonzero $e_z$ use the same pattern of incident edges,
reversing signs for a negative target. Fill the incoming short
edges to total weight $\min(sNM,\lfloor\alpha/B\rfloor)$ and
the remaining contribution from the three kinds of unit incident
edges (incoming and outgoing long, outgoing short). Each of the
two lists is filled in blocks ordered by type, reference and
then consecutive row, with all entries $M$ before at most one
partial entry and all later entries zero. The remaining unit
contribution fits since it is either below $B$ or at most
$3sNM$. If $\alpha<CM$, some fixed unit edge has spare capacity.
Use this same edge for all $f_z$ with the correct sign, even
at targets with $e_z=0$. No edge joins two target vertices.

Pair opposite $e_z$ separately in each class modulo $2h$,
and do the same for $f_z$. All residual coefficients away
from targets can be written as polynomially many opposite
pairs, each of size at most $BM$. Indeed take one paired
target difference $2th$ with $|t|\le m^{O(1)}$. For one
edge type and reference the other endpoints are translates
by $2th$ of the same row progression of step $2h$ or $-2h$.
The filled blocks cancel except at $O(1+|t|)$ rows on their
ends and at the partial entries. The extra single edges
also give pairs directly. Pair the remaining opposite units
of weight within this type, splitting amounts if needed.
Each residual pair lies entirely on the same side of the
target interval, at distances between $(2N-o(N))h$ and
$(4N+o(N))h$ from $a$, and the two vertices differ by $2lh$
with $0\le l\le N+m^{O(1)}$. The offsets $\pm b$ cancel.

Route each residual pair by unused long edges. Split the
amount into at most $B$ pieces of size at most $M$. From the
lower of its two vertices move in increments $2l'h$ with
$l'=\lfloor l/2\rfloor,\lceil l/2\rceil$, skipping zero.
The intermediate vertex between these moves stays on the
same side. For each move use two edges of a fixed permitted
reference with lengths $(2r-i)h,(2(r+l')-i)h$. Go toward
$a$ and then back, using the shorter edge first on the
right side and the longer first on the left. There are
$N-l'\gg N$ choices. The intermediate vertex inside the
move lies within $(2N+o(N))h$ of $a$. Avoid all target
vertices there, and all previously used routing edges.
Each exclusion removes at most a bounded number of choices,
and the number of exclusions is polynomial in $m$. The
initial edges all touched a target, so none can now be reused.
All the reference bases of these long edges are their lower
endpoints. They lie between $a-(4N+o(N))h$ and
$a+(2N+o(N))h$, hence give shifts in $[0,16Nh_*]$.
Choose signs along each path to cancel its residual pair.
This proves the realization.

For $J=1$ take $\alpha=q$, $f=0$ and the two targets $a,a+2h$
with opposite $e$. This constructs
$P=q x^a(x^h-1)(1-x^{2h})$.

## 3. A mixed-step flow with unit capacities

Suppose $J\ge2$. Use a temporary variable $y$ for units of
$h_0$. An edge from $v$ to $v+p$ contributes
$(y^p-1)y^v$ with the sign of traversal, and $p$ runs over
the $J$ distinct auxiliary primes. Write $D_p=y^p-1$.
We will construct two Laurent lists $e_p,f_p$ at each step
with entries $0,\pm1$, signs agreeing on overlaps, supported
in a polynomial interval about zero, such that each list is
zero modulo $y^{2p}-1$ and
$$
 \sum_p D_p e_p=2J F,\qquad
 \sum_p D_p f_p=u F,\qquad
          F=(y-1)(1-y^A),                                    \tag{3}
$$
where $q=2J\alpha+u$, $0\le u<2J$, and $A>0$ is polynomially
bounded. If $u=0$ take $f=0$.

First find $2J$ edge-disjoint paths from $0$ to $1$ in the
undirected graph of these steps, on a polynomial interval
$[-L_*,L_*]$. To see this let $M_*=\max p$ and take
$L_*=100 J M_*$. If a cut separating the vertices has fewer
than $2J$ crossing edges, on either side of the origin there
is a full band of $3M_*$ consecutive vertices with no endpoint
of a crossing edge, by pigeonholing disjoint bands. Each such
band is monochromatic. Indeed any two coprime generators $p,l$
connect a band of this length. The $p$-edges connect each
residue and the $l$-edges connect the residues since every
class has an $l$-edge starting there. Extend the cut outside
these two bands by their constant colors. No new crossing
arises. If the two colors agree, a nonempty finite set has at
least two crossing edges for each step, by its least and
greatest elements. If they differ there is a crossing in every
residue modulo each step, again at least two per step. Either
case contradicts the cut size. The integer max-flow min-cut
theorem gives the paths.

Use all paths for the first list, the first $u$ for the second.
Duplicate with opposite signs translated by $A=4L_*$.
This proves (3), and each list for each $p$ has sum zero.
Signs agree on overlaps. It remains to force the separate
residue sums modulo $2p$ without changing (3).

## 4. Adjusting the residues by disjoint four-cycles

Treat either list separately, writing $g_p$ for its current
values. The operations below use fresh locations outside
both path lists and all previous operations. They add
$$
          D_l H\text{ to }g_p,\qquad -D_p H\text{ to }g_l.
                                                               \tag{4}
$$
This preserves (3). Each unit monomial of $H$ is a four-cycle.
We may lift its exponent independently by multiples of $2pl$,
preserving its effects modulo $y^{2p}-1,y^{2l}-1$. Use a fresh
disjoint interval of length $2pl+4M_*+1$ for every unit copy.
Hence all new entries have magnitude one and the two lists
remain compatible as long as only polynomially many copies
are required.

Reserve two primes $p,l$. For each other prime $r$, clear
$g_r$ modulo $y^{2r}-1$ by adding $D_p H_r$ and subtracting
$D_r H_r$ at $p$. This is possible since translation by $p$
is a single cycle modulo $2r$ and $g_r(1)=0$. One can take
partial sums on that cycle, giving a representative of
$\ell^1$ norm at most $2r\|g_r\|_1$. Each such step uses the
original $g_r$ so the total number of unit copies is polynomial.

At the last two primes solve
$$
        D_l H_p\equiv-g_p\pmod{y^{2p}-1},\qquad
        D_p H_l\equiv g_l\pmod{y^{2l}-1}
$$
by the same cycle argument. Both evaluations at $-1$ agree,
since (3) at $-1$ gives $g_p(-1)+g_l(-1)=0$ and $A$ is even.
In particular their evaluations at $1$ have the same parity.
Adding constant vectors on the two cycles changes these sums
by multiples of $2p,2l$ without changing the evaluations at
$-1$. By coprimality make the sums equal using coefficients
of polynomial size. Now the two prescribed residue arrays
have matching even and odd totals separately.

There is an integer array $H$ modulo $2pl$ with these two
marginals. Indeed within each parity consider the $p$ rows
and $l$ columns of compatible residues, whose intersections
are single cells by CRT. Realize arbitrary signed row and
column sums of equal total by using one row and one column
and adjusting their common cell. The resulting absolute sum
is polynomial. Apply (4) with this $H$, splitting and moving
its unit monomials as above. This finishes (3).

## 5. Returning to the trials

Put $M=\lceil q/(2JC)\rceil$. We have $\alpha\le CM$, with
strict inequality if $u>0$. For each $p$ use Section 2
with $Q_h=x^a(\alpha e_p(x^{h_0})+f_p(x^{h_0}))$.
All targets lie in the permitted central interval since the
constructions have polynomial support in units of $h_0$.
The different steps use distinct trials. Equation (3) gives
$$
             P(x)=q x^a F(x^{h_0}),
$$
so the product is constant by the classification, and
$P(2)\ne0$. This proves (1).

## 6. Imposing minimum total weight as well

For **one step**, suppose we impose the minimum total absolute
weight $2^L$ and still require $P\ne0$. Then the least possible
maximum weight becomes
$$
                        \left\lceil\frac{q}{B(sN-1)}\right\rceil .
$$
In fact the [equality description](paired-intact-identities.md#6-which-products-can-survive-at-the-threshold)
forces every trial to use $K=L$, with all reference coefficients
canceling and no remote cancellation. After dividing by $x^h-1$,
the remote targets are $q(x^u-x^v)$ with $u\ne v$. For any one
reference base to contribute it must be able to reach both
targets. For a fixed target $z$ the possible bases lie in
$$
                 \{z+b-(2r-i)h:N\le r<2N,\ i\text{ allowed}\}.
$$
This is a progression of $sN$ elements and step $2h/s$.
The two progressions have at most $sN-1$ points in common.
Each common base admits only one trial to either target and
must use opposite equal weights on the two. The absolute
weights reaching $u$ must sum to $q/B$, proving the lower bound.

Take $u=a$, $v=a+2h/s$ to realize the full overlap and distribute
$q/B$ as evenly as possible on those bases. All these shifts
are legal by Section 2. This proves the formula with $P(2)\ne0$.

## 7. Arithmetic checks

The [integer checks](experiments/paired_intact_height.py) use
reduced parameters to test the polynomial constructions, independently
of the availability of any strict pair. The single-step test fills
all edges at two targets, removes excess in pairs of long
edges with a common source and checks each signed residual
by routing it to a shared remote endpoint in two stages.
It does this at nine parameter and reference choices. The
script does not test the mixed flow in Sections 3–5. It checks the
[two-step equality example](paired-intact-identities.md#an-equality-case-with-two-different-steps)
for six ordered pairs of primes.
