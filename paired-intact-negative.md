# Negative individual cosines in the full cube

Use [the crossing theorem](paired-intact-cross.md), with all its
legal gaps, steps, masks including the initial band option, starts
and both original lengths. For sufficiently small fixed $c>0$ in
$J=\lfloor c\sqrt m\rfloor$, there are constants $a,d>0$ such that
at every sufficiently large scale, **apart from at most one mask
in the entire cube**, every legal gap and step has at least $aX$
starts for each reference separately with
$$
                              C_i(t)\le -d/N.                    \tag{1}
$$
The means are the actual finite ones on all $N$ rows at frequency one.
The empty mask may still be the exception. The argument also excludes two
failures for any prescribed choice of sign for each failed reference,
since reversing a projection leaves the counting proof unchanged. [Section 7](#7-both-reference-directions-on-one-short-path) puts both signs for both references on one bounded path, with a relative margin in every direction.

The key is to condition on the continuous component at *every* raw
omission vertex of a large fixed grid. This costs a positive constant
in the limiting law. Vanishing remote sums then pay for their
own surplus of allowed signs by linear relations on the finite edges.

## 1. Two trials and a fixed grid

Write $Y_{S,k}(t)=\sum_{a=1}^k2^{-a}V_S(t+a)$ and $Y_S=Y_{S,\infty}$
for the raw columns, $\Delta_h f(t)=f(t+h)-f(t)$,
$\rho=\exp(-1/(8\ln2))$ and $M=m^3$.

Suppose two different masks fail (1) along a sequence with
$a,d\to0$, with gaps $G_1,G_2$, steps $h_1,h_2$ and references
$i_1,i_2$. In each trial only $o(X)$ starts satisfy (1).
Write $S_s$ for their masks and $Y_s=Y_{S_s}$. Set
$$
              f_s=\Delta_{h_s}\Delta_{G_s}Y_s,\qquad
              e(x)=\exp(2\pi\mathrm i x).
$$
Let $h^{(1)},\ldots,h^{(r)}$ list the distinct steps, $r=1,2$.
Take large fixed positive integers $D,b$ and use grid offsets
$$
 x=\sum_{\alpha=1}^r(2N j_\alpha+v_\alpha)h^{(\alpha)},\quad
          0\le j_\alpha<D,\quad 0\le v_\alpha\le 2b+1 .
$$
There are $n=[D(2b+2)]^r$ distinct positions. Indeed, after dividing
by $2\Pi$, the terms with $N$ must cancel separately since $N\gg M$,
and two different large step primes admit no nontrivial relation
with bounded coefficients. Distinct positions are separated by at
least $2\Pi$. Let the central grid restrict $1\le v_\alpha\le2b$
and have size $n_0=(2bD)^r$. Choose $c$ small after fixing these
absolute dimensions.

Take an ordinary base $t$ uniform on $[2.557X,2.558X]$. For trial
$s$ take both patches $y=t$ and $y=t+G_{3-s}$. For each grid
position use the following variables at the start $y+x$.

* $U_x=e(f_s(y+x))$ is the complete unit edge.
* $A_x$ uses length $L$ in that edge, and $W_x=A_x/U_x$.
* $B_x$ is the sum of the $N$ remote length-$L$ unit edges,
  without dividing by $N$. Compactify as $B_x/(1+|B_x|)$, with
  a boundary point representing infinity and its direction.

Take a subsequential joint weak limit with all integral ordinary
time translates $t\mapsto t+u$. Include the raw omitted unit
variables $O_z=e((Y_{\varnothing,L}-Y_\varnothing)(t+z))$ at
all offsets $z$ forming the four corners of the $W_x$ in these
arrays. Identify identical physical labels and fix the coincidence
pattern by subsequence. The patch margins are positive, and all
grid shifts and remote offsets are $o(X)$. This law is stationary
in ordinary time. Each $U,A,W,O$ squares at the next time, exactly
for $U$ by integrality and in the limit for the others by the
vanishing mean circular distance of an entering term from zero as in
[the crossing proof §2](paired-intact-cross.md). Deleting bands
costs $O(2^{4J-L})=o(1)$ in an omitted phase, so $W$ is the
multiplicative four-corner difference of the corresponding $O$'s.

## 2. Conditioning the limit

Two facts at time zero are needed.

1. The distinct $O_z$ are independent, each with law
   $\rho^{1/4}\delta_1+(1-\rho^{1/4})\mathrm{Haar}$.
   To see this apply [the Poisson computation §§2–4](paired-poisson.md)
   to a fixed Fourier vector on these raw labels. As in
   [the vertex law §1](paired-intact-many.md), insert an
   independent uniform translate of length $\lfloor X^{.2}\rfloor$
   along $2\Pi$ at negligible boundary cost. The small-prime
   products are then fixed and the prefactor drift is
   $O(X^{.2}2\Pi/X)$ before weights. The terms in $\chi$ cost
   $O(2^{-L})$ individually. The labels for distinct vertices do
   not overlap in the active $O(\sqrt{\ln m})$ slots. Indeed
   all raw offsets are multiples of the product of primes through
   $\sqrt{\ln\ln X}$, by the legal gap condition, and this product
   exceeds every fixed power of $\ln m$ eventually. For $K$ slots
   there are still only $O_{D,b}(K)$ nonzero differences of size
   $O(X)$ in the discarded-prime calculation. Each nonzero fixed
   coefficient thus contributes exactly one quarter of the
   four-label exponent in the limit. This proves the joint law.
2. The $n_0$ units
   $$
        Z_x=e\big(\Delta_{h_1}\Delta_{G_1}
             \Delta_{h_2}\Delta_{G_2}(Y_1-Y_2)(t+x)\big)
                                                                \tag{2}
   $$
   on the central grid have product Haar law independent of all
   $O_z$. Indeed test any fixed nonzero integral Fourier vector.
   The least active $x$ is unique and its earliest column has
   nonzero coefficient. All later offsets are separated from this
   column by more than $20J$, since all increments are positive,
   the gaps exceed $20J$ and the grid spacing exceeds $20J$.
   Apply [the signed-band proof §4](paired-intact-cross.md)
   in the ordinary start variable, including the incoming records
   for all the raw omissions. For precision about the numerical
   prefactors one can insert an independent uniform shift
   $0\le k<X^{.2}$ of the ordinary start and freeze at the
   unshifted start plus the individual column offset. This costs
   $O(2^{-L}(X^{.2}+m))$ in addition to the truncations of §5
   there. The row coupling in $k$ uses stride one with
   $O_{D,b}(J)$ labels. The compulsory part estimate holds on
   averaging the unshifted base. This is a fixed number of columns,
   so sufficiently small $c$ works. All overlaps away from the
   least active column, including repetitions among the incoming
   labels, are harmless. This gives the desired joint law by
   Fourier testing.

In this limiting probability space condition on every $O_z$ being
different from $1$. This event has positive probability independent
of the scale and is invariant modulo null sets under ordinary
advance, since the Haar component has no atom at $-1$. Thus
stationarity persists. Now $O$ has iid Haar entries, and (2)
retains product Haar law independent of $O$. In **each single
array** $W$ has $n$ independent Haar entries. Indeed any nonzero
Fourier test has a unique least active corner with nonzero
coefficient, by positivity of the two increments. No independence
between arrays is needed.

## 3. Zero sums and half-plane constraints

Fix one of the four arrays, writing $h=h_s$, $i=i_s$. Hold all
indices for the other step fixed if present, and abbreviate the
indices for $h$ as $j,v$. For each $0\le j<D-2$ and parity
$\epsilon=0,1$ use one line
$$
                    v=2l+\epsilon,\qquad 0\le l<b .
$$
The total line count is $R=2(D-2)[D(2b+2)]^{r-1}$ and the number
of tested references is $m_0=bR$. They are distinct. In the
limit, simultaneously on all lines at all times,
$$
 \begin{split}
      B_{j,v+2}-B_{j,v}&=A_{j+2,v}-A_{j+1,v},\\
      \Re(B_{j,v}\overline{U_{j,v+i}})&\ge0.
 \end{split}                                                \tag{3}
$$
The first identity is exact sliding. Infinite values stay infinite
with common direction along a line and in the second inequality
use that direction at infinity. For this inequality divide the
original comparison by $1+|B|$ after multiplying by $N$. Replacing
the finite reference by the complete one now costs only $o(1)$.
The contrary hypothesis and finite translates give the inequality
almost surely before conditioning, hence also afterward.

Write $Z$ for the number of zero $B$'s among these $m_0$ sites
at time zero. We use entropy rate $h(\cdot)$ in bits per ordinary
advance, always in the conditioned law.

## 4. Entropy facts

For any finite vector of doubling unit variables, record the first
binary digit of each angle in turns, using terminating expansions.
Let $\mathcal R$ denote shift-stable conditioning information such
as the entire trajectory of another vector. The rate is the limit
of conditional block entropy divided by block length, equivalently
the conditional entropy of the present symbols given $\mathcal R$
and all future symbols. In particular this future specifies the
squared unit variables. The chain rule is
$$
 h(Q,Y\mid\mathcal R)=h(Y\mid\mathcal R)+
                           h(Q\mid\mathcal R,Y_{\mathbb Z}).
$$
Indeed apply the finite-block chain rule and bound the final
conditional term from below by conditioning on all $Y$ and from
above by retaining a fixed window of $Y$ about each interior
symbol and a fixed future of $Q$, then let the windows grow.
We abbreviate trajectory conditioning by $h(Q\mid Y)$.

We use the following elementary rule for counting coordinates.
Let $k$ be the algebraic closure in $\mathbb C$ of the field
generated by the rationals and a countable family of conditioned
unit variables including all their times. It is countable and
closed under conjugation. For a vector $Q$, let $D_Q$ be the
indices of a lexicographically first maximal algebraically
independent subset over $k$ at time zero. This is a measurable
finite partition, invariant under ordinary advance since squaring
preserves independence and the field is unchanged. Giving it costs
zero rate. It suffices to count the rate on this subset. Indeed
after conditioning on its trajectory and the field generators,
the remaining time-zero values have only countably many choices
as they are algebraic over the generated field. These choices
can be enumerated measurably via polynomials and roots. They
determine all future symbols, so cost zero rate by first truncating
the enumeration to a finite list of probability $1-\eta$, then
charging the full symbol count on the remainder and letting
$\eta\downarrow0$. Apply the chain rule. In particular
$h(Q\mid\mathcal R)\le\mathbb E|D_Q|$.

## 5. The two costs cancel

First,
$$
                        h(A)\le n-\mathbb E Z+R.              \tag{4}
$$
On a line with $z$ zero sites, consecutive pairs of zero sites
give $\max(z-1,0)$ linear equations with integer coefficients
on $A$, by summing (3) on the intervening half-open intervals.
All the equations so obtained are linearly independent. For a
nonzero combination consider the least $j$ used. Its terms from
row $j+1$ have disjoint nonempty supports over intervals, parities
and other-step indices. No later $j$ contributes on this row.
Thus there are at least $Z-R$ independent relations. Apply §4
over the algebraic numbers. There is **no entropy charge for the
zero pattern**. It only upper bounds the size of an invariant
independent subset, pointwise at the present time.

Second, for some absolute $C$,
$$
 h(W\mid A)\le n-m_0+\mathbb E Z+C R\log_2(b+2).               \tag{5}
$$
Apply §4 to $W$ over the field generated by all times of $A$.
Given this field's generators, the invariant subset, and the
future of its coordinates, each present coordinate of that subset
has two antipodal possibilities. On each line all finite
projecting vectors $B_{j,v}$ are one unknown complex number plus
known offsets in the field, by (3). Hence the sign patterns
for projections onto one of the two possible units
$U_{j,v+i}=A_{j,v+i}/W_{j,v+i}$ at each tested coordinate
in the independent subset are given by an arrangement of
$O(b)$ real lines in the plane. Add horizontal and vertical lines through
each possible zero of a projecting vector. The $O((b+1)^2)$
faces of all dimensions distinguish all sign and zero patterns.
For infinite lines the common direction has just $O(b+1)$
patterns. The conditional cost of specifying the realized faces
is $O(R\log_2(b+2))$ bits.

For a fixed face the signs in the independent subset are forced
by (3), except at zero vectors and exact perpendiculars. At most
two of the latter with nonzero projecting vector can occur on
one line. Indeed algebraically independent $W$ coordinates give algebraically
independent $U$ coordinates over the field, so the first two
perpendicularity equations are nonparallel and determine the
unknown common number algebraically from those two $U$'s.
For a third perpendicular with nonzero vector $B$ one has
$U^2=-B/\overline B$, contradicting independence. Here complex
conjugation of a unit is just inversion. At infinity even two
would be parallel. Thus the remaining signs cost at most $Z+2R$
bits, besides the at most $n-m_0$ untested indices. This proves
(5).

Since $h(W)=n$, the chain rule and $U=A/W$ give
$$
 h(U\mid W)\le h(A\mid W)
        =h(A)+h(W\mid A)-n
        \le n-m_0+R(1+C\log_2(b+2)).                          \tag{6}
$$
The right side is $o(n)$ as $D,b\to\infty$.

## 6. Contradiction

The shell units (2) are products of the four arrays of complete
edges with shifts of at most one step in the grid. Indeed the
corresponding turn is $\Delta_{h_2}\Delta_{G_2} f_1-
\Delta_{h_1}\Delta_{G_1} f_2$. Thus $h((Z_x)_x\mid O)=n_0$
is at most the sum of the four bounds (6), since each $W$
is determined by $O$. For these entropy comparisons, a fixed
integer combination of angles given to $T$ binary places has
uncertainty $O(2^{-T})$ in each output angle, costing only a
bounded number of bits per coordinate, hence zero rate. The
conditional Haar rate follows from §2 also for all past and
future omission digits by stationarity and squaring from the
earliest queried time.

Choose $D,b$ sufficiently large that four times (6) is less
than $n_0$. This contradiction proves (1) after fixing $c$
for that one grid. Neither a growing-dimensional coupling nor
an interchange of weak limits and entropy rates is used.

For the opposite signed conclusion $C_i\ge d/N$, reverse the
second inequality of (3), which leaves (5) unchanged. In
particular the same one possible exception works for both
signed assertions on possibly different starts.

## 7. Both reference directions on one short path

A bounded number of consecutive step translates suffices to see both signs for **both** references, with a margin in every direction. Write $M(z)$ for the complex finite remote mean and $R_i(z)$ for the length-$m$ reference unit, so $C_i(z)=\Re(M(z)\overline{R_i(z)})$ for the indicated mask. Put
$$
                  P_i(z)=\frac{M(z)\overline{R_i(z)}}
                                      {N^{-1}+|M(z)|}.
$$
There are absolute $b<\infty$, $a_0,d_0>0$ such that outside one possible mask at the scale, for every legal gap and step $h$, at least $a_0X$ starts $t$ have **both**
$$
   \operatorname{conv}\{P_i(t+vh):0\le v<2b\}
                    \ \supseteq\ \{z:|z|\le d_0\},\qquad i=0,1.  \tag{7}
$$
Use only paths contained in the scan. Within each such path and for each $i$, some start $z$ satisfies
$$
                  C_i(z)\le-d_0(N^{-1}+|M(z)|)
$$
and some start has the opposite bound. Each such start can occur in at most $2b$ paths, so this implies (1) with a common exception. Even on a successful path the two negative values can occur at different starts.

Suppose there are two failing masks as before, now with $a_0,d_0\to0$ for fixed $b$ sufficiently large. On every pair of parity lines at fixed layer and other indices, consider the path of length $2b$ starting at $v=0$. Outside a vanishing exceptional set one of its two hulls fails (7). By separation from a point of the disk there is a unit $\kappa$ for which all its points satisfy $\Re(\kappa P_i)>-d_0$. Compactness gives in the limit
$$
           \Re(\kappa B_{j,v}\overline{U_{j,v+i}})\ge0
                           \quad(0\le v<2b)
$$
with the direction convention at infinity. This uses the same reference approximation as (3). The choices of $i,\kappa$ can depend on the path and time, and are common to the two parity lines of a path.

The bound (4) is unchanged. For (5) give $i$ at cost one bit per path. Within the path the $2b$ tested indices $v+i$ are still distinct, and the other grid indices distinguish different paths. On each finite line the projecting vectors now have the form $z+\kappa c_v$ with $c_v$ known from $A$ and $z$ the rotated base. For the two antipodal options of a tested coordinate in the independent subset, vanishing of the projection is a real linear equation in the four real coordinates of $z,\kappa$. Add the equations for each real and imaginary part of $z+\kappa c_v$ to vanish. The arrangement has $O((b+1)^4)$ faces of all dimensions, by the usual hyperplane count. Indeed in dimension $p$ the number of regions for $L$ hyperplanes is at most $\sum_{j=0}^p\binom{L}{j}$ by insertion. For lower dimensional faces first choose independent defining equalities of their affine spans and apply the same bound there.

At most three independent tested coordinates on the line can be perpendicular to nonzero vectors. Each such coordinate satisfies
$$
          U_{j,v+i}^2=-\frac{z+\kappa c_v}
                             {\overline z+\kappa^{-1}\overline{c_v}},
$$
so is algebraic over the field of §5 extended by $z,\overline z,\kappa$. This extension has transcendence degree at most three. Infinite lines use just the rotated common direction as before. Thus (5) still holds with an absolute constant, and §6 proves (7).

### A positive fraction on the same path

The conclusion survives deleting any $\lfloor .0416\cdot 2b\rfloor$ points from each hull in (7), possibly using different deletions. In particular at least $4.16\%$ of the sites on each successful path give the negative bound for each fixed rotation and each reference separately, and likewise for the positive bound. Indeed failure now permits at most $\lfloor .0416\cdot 2b\rfloor$ violations of the rotated inequality per path. In the sign count of (5) specify the subset of independent tested coordinates with **strictly negative** projected sign. At every coordinate whose projection cannot vanish on the specified face this determines the choice of root. The zero vectors and perpendiculars are still charged as in §7. Thus no separate description of a deletion set is needed.

For $H_2(p)=-p\log_2p-(1-p)\log_2(1-p)$ the extra cost per path is at most
$$
 \log_2\sum_{l\le .0416\cdot 2b}\binom{2b}{l}
       \le 2b H_2(.0416)< .24959\cdot 2b .
$$
The first inequality follows by bounding each binomial weight $p^l(1-p)^{2b-l}$ from below by $2^{-2bH_2(p)}$ at $p=.0416$ on this range. The arithmetic can be checked by raising $p^p(1-p)^{1-p}>2^{-.24959}$ to the power $100000$ and comparing integers. The increase in (6) is at most $.24959m_0$ per array. As $4\cdot.24959<1$ and $n_0/n\to1$, the contradiction persists on taking $D,b$ sufficiently large before choosing $c$.

The possible exception in (7) has not been identified with the one for the [simultaneous $.8319$ estimate](paired-intact-every.md).
