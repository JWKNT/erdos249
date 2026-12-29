# How one extra prime affects the intact first harmonic

At one of every two consecutive starts, **every nonidentity
cyclic shift** of the actual list has correlation modulus
below $1-c/\sqrt{\ln m}$. At one start in every sufficiently
long fixed block the Fourier energy outside **any proper
union of a bounded number of cosets** of a common subgroup
is $\gg1/\sqrt{\ln m}$. Both conclusions use the complete
row interval. For up to $c(\ln m)^{1/4}$ cosets of a subgroup
of sufficiently large index, §8 gives the energy bound at
one of every two starts.

There are related bounds on the least eigenvalue of the
Gram matrix of translates, even for arbitrary overlaps in
physical space. We give a polynomial version with adaptive
linear phases. Its proof uses a finite identity on the
entering slots of the original odd pairing. All the estimates
remain compatible with agreement with the true omission.

## 1. Statements

Use [Wiener §1](paired-intact-wiener.md#1-statement-and-intact-consequences)
at any legal step $h=2p_*\Pi$, strict gap $G$ and physical
start $t$. Thus
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,
 \quad \Pi=\prod_{p\le P}p,\quad N=\lfloor X^{.8}\rfloor,\\
 e(y)=\exp(2\pi\mathrm i y),\quad
 j=\left\lfloor\log_2\frac{X}{m\exp(u\sqrt B)}\right\rfloor,
 \quad Y=X2^{-j},\quad u>0 \text{ fixed},\\
 D_j(x)=\sum_{a=1}^j2^{-a}\Delta_h\Delta_G V(x+a),
 \qquad f_t(r)=e(D_j(t+2hr)),\qquad N\le r<2N .
 \end{gathered}
$$
The row $r$ is uniform. Here $V$ is the true
[proper-divisor sum](paired-disjoint.md#1-the-statistic),
$\Delta_d V(x)=V(x+d)-V(x)$ and $j=L$ at $u=1/4$.
The two original references give constant rotations of
$f_t$. Such rotations preserve the results below by
absorbing them into the scalar coefficients. We always
work on legal blocks, with the same step and gap throughout.

Fix $k\ge1$ and use either family of translates
$$
   Z_t=(f_t(r+d_i))_{1\le i\le k},
                \qquad Z_t=(f_{t+\tau_i}(r))_{1\le i\le k}.
$$
The $d_i$ are distinct cyclic shifts of the rows modulo $N$,
or the $\tau_i$ are distinct integer translations of the
physical start with all starts legal. The translations
are fixed through the block and otherwise arbitrary.

**Polynomials.** Fix $D_0\ge1$. At one common start
of every $k+1$ consecutive starts, simultaneously for all
Laurent polynomials $P_0(z)=\sum_{|a|_\infty\le D_0} c_a z^a$
including the constant term,
$$
             \mathbb E |P_0(Z_t)|^2
                       \gg_{k,D_0,u} B^{-k^2/2}\sum_a|c_a|^2.   \tag{1}
$$
Section 4 allows a bounded menu of such polynomials chosen
from residue and frequency data, even with the best member
of the menu selected separately on each row.

**Linear combinations.** At one common start of every
$L(k)$ consecutive starts, for some finite $L(k)$,
$$
        \mathbb E\left|c_0+\sum_{i=1}^k c_i Z_{t,i}\right|^2
                        \gg_{k,u} B^{-1/2}\sum_{i=0}^k|c_i|^2    \tag{2}
$$
for all complex coefficients. This implies the same lower
eigenvalue bound for the covariance matrix of the translates
after centering, by choosing $c_0$ to subtract the mean.

**Frequency classes.** Use $\widehat f_t(b)=\mathbb E_r
f_t(r)e(-br/N)$. For each fixed $p\ge1$ there is a finite
$L_p$ such that at one start in every $L_p$ consecutive
starts,
$$
                  \sum_{b\notin S}|\widehat f_t(b)|^2
                                      \gg_{p,u} B^{-1/2}         \tag{3}
$$
for every proper set $S$ consisting of at most $p$ cosets
of a common subgroup of $\mathbb Z/N$. The subgroup itself
may be chosen after seeing the start.

For $p=1$ one can take $L_p=2$. More precisely, at one
of every two consecutive starts
$$
     1-|\mathbb E_r f_t(r+d)\overline{f_t(r)}|
          \ge \frac{8u(1-3/\pi)-o(1)}{\sqrt B}
                     \quad\text{for every }0\ne d\bmod N.       \tag{4}
$$
At $j=L$ the numerator constant is $2-6/\pi>.09014$.
Thus (3) holds for $p=1$ with half the bound in (4).
Indeed choose a nonzero $d$ annihilating the subgroup,
so $e(bd/N)$ is constant on the coset. By Parseval the
real part of the correlation rotated to cancel this
constant is at least one minus twice the outside mass.

## 2. Algebraic elimination on a block

At times $0\le s\le k$ use a finite set of directed
paths. For cyclic translates take $k$ disjoint paths of
length $k$, one for each translate. Time $s$ uses position
$s$ on each path. For ordinary translates take the union
of the integer paths
$$
                   \tau_i,\tau_i+1,\ldots,\tau_i+k
$$
identifying equal positions and repeated edges. Time $s$
uses positions $\tau_i+s$. In either case write $k_c$ for
the number of original translates in component $c$, so
$\sum_c k_c=k$. Each position in component $c$ is used
at most $k_c$ times.

Put a variable $z_x$ at each position, with recurrence
$z_y=z_x^2 u_e$ on the edge $e:x\to y$. The initial
variable on each path and the edge variables are independent
indeterminates. Denote the vector of $k$ variables used
at time $s$ by $z(s)$. Fix a complex Laurent
polynomial $P_s$ with a nonconstant term for each time.
Put
$$
      G_s^+=P_s(z(s)),\qquad
      G_s^-=\overline{P_s}(z(s)^{-1}),
$$
where the bar conjugates the coefficients.

**Elimination lemma.** There is an integer vector $a$ on
the edges and a finite identity
$$
              1=\sum_{\nu:\ a\cdot\nu<0} u^\nu
                             Q_\nu(G^+,G^-)                    \tag{5}
$$
with ordinary polynomials $Q_\nu$ over $\mathbb C$ and
integral edge exponents of either sign.

Here are the linear constraints determining $a$. Write
the additive form of the recurrence as
$$
                 d=B_0d^{\rm init}+B_1 b,
$$
where $d$ has one entry per position and the edge
increments are $b_e=d_y-2d_x$. The integer matrix
$[B_0,B_1]$ is invertible. Each row of $B_0$ has a
single nonzero entry, in the column for its component.

Consider any matrix $L$ with $k+1$ rows as follows. At
time $s$ the row is either a nonzero exponent vector
of $P_s$ or a difference of distinct exponent vectors,
placed on the positions available then. Thus each row
is nonzero. We claim
$$
                         \operatorname{rank}(L B_0)
                                  <\operatorname{rank} L .
$$
Otherwise let this common rank be $r$, and expand a nonzero
$r$-rowed minor of $L B_0$ by Cauchy–Binet. There is a set
of $r$ positions on which the columns of $L$ and rows of
$B_0$ both have full rank. Thus at most one position of
each component is selected. Restriction to those positions
is injective on the row space of $L$, so every one of its
$k+1$ nonzero rows must use some selected position.
But the selected positions are available at a total of
at most $\sum_c k_c=k$ times. This proves the claim.

For each of the finitely many matrices $L$ choose an
integer row $b'$ satisfying $b' L B_0=0$, $b' L\ne0$.
Then $b' L B_1\ne0$. Choose a primitive integer vector
$a$ off all the proper hyperplanes $b' L B_1 a=0$.

In the field of rational functions in the independent
variables take the subring over $\mathbb C$ generated by
the $G_s^\pm$ and all $u^\nu$ with $a\cdot\nu\le0$.
If (5) were impossible, the monomials with strict inequality
would generate a proper ideal. Localize at a maximal ideal
containing it and take a valuation ring of the field
dominating this local ring.

For completeness, take a maximal local overring with
maximal ideal contracting to the given maximal ideal,
using the partial order of domination and unions along
chains. For this maximal ring $R$ with maximal ideal
$\mathfrak m$, if $x$ is outside it then $\mathfrak m R[x]=R[x]$.
Otherwise localization at a maximal ideal containing that
ideal would give a larger dominating ring. Thus
$1=\sum_{i=0}^l a_i x^i$ with $a_i\in\mathfrak m$, so
$x^{-1}$ is integral over $R$ since $1-a_0$ is a unit.
Every integral element belongs to $R$, since a finite
module extension $W$ cannot satisfy $\mathfrak mW=W$ and
so, if larger, gives another dominating ring by localization.
Indeed writing module generators in terms of themselves
with coefficients in $\mathfrak m$ would yield a matrix
congruent to the identity modulo $\mathfrak m$ killing
their vector. Thus either $x$ or $x^{-1}$ belongs to $R$
for every nonzero field element, as required.

Use its additive valuation $v$, with values in the ordered
group of field units modulo $R^\times$, nonnegative on $R$.
Every nonzero constant has value zero. There is a strictly
positive value $\tau$ with $v(u_e)=-a_e\tau$, since
monomials with $a\cdot\nu=0$ are units and one with
$a\cdot\nu=-1$ has strictly positive value by domination.

Put $d_x=v(z_x)$. At every time choose one nonconstant
term of $P_s$. If the valuation of this term is zero,
its exponent gives a row as above killing $d$. Otherwise
one of $G_s^\pm$ has a term of negative valuation. The
minimum valuation among its terms must occur at least
twice, since $v(G_s^\pm)\ge0$. The difference of those
exponents again gives an allowed row killing $d$.
Consequently $Ld=0$ for one of the prescribed matrices.
But $d=B_0d^{\rm init}-\tau B_1a$ implies
$\tau b'LB_1a=0$, impossible in a torsion-free ordered
group. This proves (5) by expanding the ideal identity
that expresses one.

**Consequence.** When the $u_e$ are independent Haar
units, almost surely no choice of initial units makes
all $P_s$ vanish simultaneously. Indeed on the unit
torus $G_s^-=\overline{G_s^+}$. Set all $G_s^\pm$ to
zero in (5). This gives a Laurent equation on the $u_e$
with nonzero constant coefficient, whose zero set is
Haar null by induction on the number of variables.
The same conclusion holds if one polynomial is purely
constant and nonzero, in which case it is immediate.

## 3. Simultaneous prime hits

For the cyclic translates partition the row interval at
the wrap points. Fix a piece $I$ of length $\ge N/(k+1)$
on which every translate is an ordinary row translation.
For ordinary physical translates take the entire row
interval. Use the recurrence of §2 with the actual
units. By integrality of $V$ the edge from one physical
start $t_e$ to the next uses
$$
          f_{t_e+1}=f_{t_e}^2 u_e,\qquad
 u_e=e(W_e),\qquad W_e=\sum_{d,v=0}^1(-1)^{d+v}
                       \frac YX V(t_e+2hr+dh+vG+j+1).        \tag{6}
$$
Here a cyclic shift unwrapped as a row translation by
$d'$ contributes $2hd'$ to $t_e$. The $E\le k^2$ distinct
edges have distinct physical starts since $2h>k$.
We claim that on an event of probability
$\gg_{k,u} B^{-E/2}$ on $I$, the conditional law of the
edge units tends to product Haar measure along sequences
with fixed identification pattern.

To deduce (1), suppose on a sequence of trials each time
had a coefficient vector of Euclidean norm one giving a
left side $o(B^{-k^2/2})$. Pass to a subsequence fixing
the pattern and converging coefficient vectors at each
time. The conditional means of the squares on the event
are all $o(1)$ because $E\le k^2$ and $|I|\gg_k N$.
Pass further to a weak limit of the joint conditional
laws of the initial units and the edge units. The edge
marginal is product Haar, the recurrence is continuous,
and every limiting polynomial is nonzero. Thus all the
limiting polynomials vanish almost surely, contradicting
the consequence of §2. This gives the uniform positive
constant in (1).

### Marking the inputs

Use the argument of [Poisson §§2–4](paired-poisson.md).
Merge identical physical labels
across the edge list, leaving at most $4E$ distinct labels.
Use as designated labels those at $d=v=0$ for each edge.
These $E$ labels are distinct. The matrix sending their
contributions to the edge vector is unimodular. Indeed
for cyclic shifts it is the identity by
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation). For ordinary translates
sort edge starts in increasing order. Then the matrix has
diagonal ones and is triangular since $h,G>0$.

Let $0<\alpha<\beta<u$ be fixed and use primes in
$$
    \mathcal P=\{m e^{\alpha\sqrt B}<p\le m e^{\beta\sqrt B}\}
$$
after removing divisors of any nonzero difference of
the distinct labels. The removed reciprocal sum is
$O_k(e^{-\alpha\sqrt B})$ by the $O_k(m)$ total logarithm
of these differences. Thus
$$
         \Lambda=\sum_{p\in\mathcal P}1/p
               =(\beta-\alpha+o(1))/\sqrt B
$$
by Mertens. At these primes the labels are disjoint
residue classes, since $p_*$ exceeds
$U=m e^{(u+1)\sqrt B}$ eventually.

Require at each designated label exactly one prime hit
from $\mathcal P$ and no other hits at any distinct label
by any prime in $(P,U]$. This event has probability
$(1+o(1))\Lambda^E$ on $I$. Moreover, conditionally,
the $E$ marked primes have total variation distance
$o(1)$ from independent draws proportional to $1/p$
in $\mathcal P$. To see this first sum over distinct
assignments with just the required hits. Each probability
differs from the product of the reciprocals by $O_k(1/N)$
by CRT, and there are at most $U^E$ assignments. Removing
repeats in the independent law costs $o(1)$ in variation.
For additional hits at any new prime the union bound costs
$$
       O_k\left(\Lambda^E\sum_{P<p\le U}1/p+U^{E+1}/N\right)
                      =o(\Lambda^E).
$$
No additional hit at a required prime is possible.
These estimates count total error over all assignments.

Write $F_P(n)=\prod_{p\le P,\ p\mid n}(1-1/p)$ and use
$V(n)=n F_P(n)(1-\prod_{p>P,p\mid n}(1-1/p))
-\mathbf1_{(n,\Pi)=1}$. The indicator is fixed on the
progression. The error on deleting primes above $U$ in
all the turns (6) has mean on $I$ at most
$$
   O_k\left(Y\left(\frac1{U\ln U}+\frac B N+\frac1{p_*}\right)\right)
                           =o(B^{-E/2})
$$
by (4) of Poisson. Hence it is negligible even after
conditioning. Freeze the factors $n/X$ at one fixed row
in $I$ at uniform error $O_k(YNh/X)=o(1)$. On the event
the only remaining variable terms in the edge vector are
the aforementioned unimodular image of the marked turns
$$
                            Y b_\alpha/p_\alpha,\qquad
                     1/B\ll b_\alpha\ll1
$$
by Mertens at each designated label, with subscript
$\alpha$ here denoting a label and $p_\alpha$ its prime.
Exact coincidences have the same frozen coefficients.

Each such turn tends to uniform modulo one. For any fixed
nonzero harmonic, partial summation as in Poisson §4
replaces the prime sum with reciprocal weights by its
integral with error $o(1/\sqrt B)$, since the error
$\exp(-B^{.55})$ there absorbs $\exp(O_u(\sqrt B))$.
Deletion of the collision primes also costs
$o(1/\sqrt B)$. On substituting $z=Y b_\alpha/p$,
the lower endpoint is $\gg e^{(u-\beta)\sqrt B}/B$
and the weight $1/(z\ln(Y b_\alpha/z))$ is decreasing
and $o(1/\sqrt B)$ throughout. The oscillatory integral
is therefore $o(1/\sqrt B)$, as needed before normalization
by $\Lambda$. Independence in the conditional approximation
and the unimodular map give the asserted product Haar limit.
This completes the proof of (1).

We will also mark just **one** label among any bounded
number of distinct physical inputs from (6). Exactly
the same proof gives probability $(1+o(1))\Lambda$
when that label is marked and all other hits through $U$
are forbidden. Its own contribution to (6) tends
conditionally to uniform modulo one. Every other
distinct contribution tends conditionally to zero modulo
one since the indicator costs $O(Y/X)$ and the prime
$p_*>U$ was covered by the tail bound. Repeated physical
inputs receive the same contribution before applying
their signs. These statements hold also on any subinterval
of $I$ of length at least $N/m$, since the rounding
errors acquire a factor at most $m$.

## 4. Adaptive data

Let $E=k^2$ for cyclic translates, or the actual number
of edges in §2 for ordinary translates. Fix positive
integers $m_0,J$ and $\epsilon>0$. At any time one may

* disclose $r\bmod D$ for an arbitrary modulus $D\le
  N^{(1-\epsilon)/(k+1)}$ fixed before observing the row,
* choose from that residue $J$ arbitrary real frequencies
  $\theta_1,\ldots,\theta_J$ and form the phases
  $y=(e(\theta_j r))_{j\le J}$,
* use up to $m_0$ predictions, each a polynomial
  $P(Z_t,y)$ of bounded Laurent degree and coefficients
  of modulus at most a fixed constant, depending arbitrarily
  on the residue,
* choose the prediction on each row with full knowledge of
  the row, including the actual phases.

Require for each prediction and every $y$ on the unit torus
that its coefficient vector as a polynomial in $Z_t$ have
Euclidean norm at least a fixed positive constant. Then
at **one common start in every $k+1$ consecutive starts**,
simultaneously for all these choices,
$$
                  \mathbb E_r \min_P |P(Z_t,y)|^2
                                  \gg B^{-E/2}.                \tag{7}
$$
The constant depends on the fixed bounds and parameters.
One may use any preassigned family of $D$ such that the lcm
of every $k+1$ members is at most $N^{1-\epsilon}$, instead
of the displayed bound. Thus with $N$ dyadic all divisors
$D\le N^{1-\epsilon}$ are available simultaneously.

For instance consider the original intact first harmonic,
with $k=1$. At one of **every two consecutive starts**, for
every frequency set $S$ consisting of a bounded number
of cosets of the subgroup of size $D\mid N$ with
$D\le N^{(1-\epsilon)/2}$,
$$
            \sum_{b\notin S}|\widehat f_t(b)|^2
                                           \gg B^{-1/2}.      \tag{8}
$$
Indeed each coset is all frequencies $b+jN/D\bmod N$
for some $b$. Projection onto it is
$e(br/N)F_b(r\bmod D)$ with $|F_b|\le1$, by conditional
averaging. Subtract their sum from $Z_t$ in (7) and
use Parseval. With the same reasoning, (8) holds for
the list obtained from any bounded-degree polynomial of
the $k$ translates with bounded coefficients and normalized
nonconstant coefficient vector, at the corresponding
exponent $B^{-E/2}$ and the corresponding bound on $D$.
Indeed the coefficient of each projected character
is bounded by the supremum of the list.

### Proof

Suppose the estimate fails at all $k+1$ times along a
sequence. At each time take one offending choice.
Take the lcm $D_*$ of the selected moduli. As in §3
choose a piece $I$ of length at least $N/(k+1)$.
Averaging the sum of the squared errors over residue
classes modulo $D_*$, choose one class on $I$ on which
the sum of mean squared errors is still $o(B^{-E/2})$.
Work on this progression, of length $M\gg_k N^\epsilon$,
writing $r=r_0+D_* b$. All prediction families are now
fixed. Collect their frequencies across the times into
one bounded-dimensional phase vector.

Repeat §3 on this progression, treating every prime
dividing $2hD_*$ as fixed. For $q>P$ dividing this
stride, the additional Euler factors at a given label
are fixed and have reciprocal sum $O(1/B)$ since
$\ln(2hD_*)=O(m)$. Absorb them into the frozen factor
of that label. Its lower bound $\gg1/B$ is unchanged
and this also leaves an additive constant in its turn.
Removing the divisors of $D_*$ from the candidate primes
costs $O(e^{-\alpha\sqrt B})$ in reciprocal mass.
Variable hits at all other primes still use invertible
stride. All CRT errors and the rounding error for
discarding primes now use $M$ in place of $N$ and remain
negligible. Thus the event and conditional limits of
§3 hold, with possible additional constant rotations.

The limiting vector of row phases is independent of the
limiting edge vector on this event. In fact every fixed
character of the former is a constant unit times $e(\theta b)$
for some real $\theta$ depending on the progression and
scale. Its mean on a prescribed tuple of marked hits,
temporarily ignoring the exclusion of all other hits, is
its full-progression mean plus $o(1)$ except for a set
of marked tuples of conditional probability $o(1)$.

To verify this, write $Q$ for the product of the $E$
assigned primes, so $Q\le U^E=m^{E+o(1)}$. Expanding
$Q\mathbf1_{b=b_0\bmod Q}$ expresses the mean, up to
$O(Q/M)$ from normalization, as the full mean plus terms
at shifts $a/Q$, $1\le a<Q$. If all shifted frequencies
are farther than $M^{-1/2}$ from integers, the additional
terms sum to $O(Q M^{-1/2})$. Across all possible tuples
there is at most one nonzero reduced fraction near
$-\theta$ since $2M^{-1/2}<U^{-2E}$. For a tuple to use
that fraction it must include a specified prime from
its denominator. In the approximating independent draws
this costs at most $E/(\Lambda m e^{\alpha\sqrt B})=o(1)$.
The total errors reinstating the other exclusions remain
$o(1)$ after conditioning by §3. This proves independence
by the joint character criterion, since the approximated
edge units are functions only of the marked primes.

Take a subsequential limit of the joint conditional laws
as in §3, including these phases. Pass to limits of the
finite coefficient families. Each limiting polynomial
specializes to a nonzero polynomial in the available units
for every value of the additional phase vector by the
normalization. For each fixed vector and any fixed selection
of one polynomial per time, §2 rules out simultaneous zeros
for almost every edge vector, irrespective of the initial
values. Use the finite union over selections, independence
and integration over the phase vector. This contradicts
the vanishing conditional errors at all times, proving (7).

One can in fact allow every $D_*\le N/m^{C_k}$ with
$C_k=10(k^2+2)$. Indeed $M\gg_k m^{C_k}$ suffices for
$2M^{-1/2}<U^{-2E}$, for $U^E M^{-1/2}=o(1)$ and for the
CRT and tail errors of §3 with this new progression
length. In particular, for $k=1$ and dyadic $N$ the
estimate (8) applies simultaneously to all divisors
$D\le N/m^{30}$.

## 5. Linear combinations on a longer block

Suppose for some fixed length $l$ that (2)
fails by a little-oh factor at all its starts along
a sequence. Pass to a limiting array of normalized
coefficients $c_{si}$ at times $0\le s<l$. Every row of
this array has nonempty nonconstant support, since the
constant polynomials with norm one have squared mean one.
Suppose there is a subsequence of times
$s_1<\cdots<s_d$ with common nonconstant support $J$.
Form the polynomials
$$
        H_b(z)=c_{s_b,0}+
                \sum_{i\in J} c_{s_b,i}z_i^{2^{s_b}}
                        \quad(1\le b\le d).
$$
For each $b\ge2$ the zero set in $(\mathbb C^\times)^k$
of $H_1,\ldots,H_b$ is a **strict** subset of the
preceding zero set.

To prove this use the conditional argument of §3.
Among the translates in $J$ take the physically last
on the chosen piece with no wrap. For ordinary translates
use the largest $\tau_i$. On each relevant trajectory
follow the recurrence from time zero through time $s_b$.
Among the physical labels of all these edges the strictly
last one is the $d=v=1$ label of the last translate at
edge time $s_b-1$. This follows just by addition and
$h,G>0$, regardless of coincidences elsewhere. Use one
prime at this label and require all other hits missed
as in §3. This event has probability
$\gg_{k,l,u}1/\sqrt B$, the chosen edge is conditionally
Haar in the limit, and every other edge in these
trajectories tends conditionally to 1. Indeed the constant
indicator in (6) costs $O(Y/X)$ and the Euler product
has no further fixed contribution except the negligible
$p_*$ term.

Pass to a further subsequence with a joint limit of
initial and edge units on this event and a fixed last
index. The limiting observations all vanish by the assumed
squared means. At every earlier selected time they equal
the baseline polynomials $H_a$ on the initial units.
At $s_b$ the limiting observation differs from $H_b$ by
a unit times the corresponding nonzero coefficient times
$(U-1)$ for a Haar unit $U$. Thus $H_b$ is nonzero almost
surely. This proves the claimed strict inclusion.

If no uniform length $L(k)$ sufficed, take such limiting
arrays for arbitrarily long initial time intervals.
By a diagonal subsequence the supports at each fixed
time stabilize, giving an infinite sequence of supports.
Choose one support $J$ occurring infinitely often in
this sequence. In every finite prefix take the selected
times to be all occurrences of $J$ in it.

The complex coefficients may still vary between prefixes.
For each $b\ge2$ in the prefix, $H_b$ is outside the
polynomial ideal generated by its predecessors by the
strict inclusion. In a fixed graded monomial order
reduce it by that ideal. Its nonzero remainder has a
leading monomial of degree at most $2^{s_b}$, outside
the preceding leading monomial ideal. Indeed subtract
multiples of elements of the ideal to cancel any
reducible leading term, decreasing the term at each
subtraction, until one cannot continue. Degree never
increases. The resulting monomial belongs to the enlarged
leading monomial ideal, so no later selected monomial
is divisible by it.

At every fixed selected time only finitely many monomials
of the indicated degree are possible. A further diagonal
subsequence produces an infinite sequence of monomials
in $k$ variables, no later one divisible by any earlier
one. This contradicts the elementary fact that any
infinite sequence in $\mathbb N^k$ has an infinite
coordinatewise nondecreasing subsequence. Apply
successively the one-coordinate fact, which follows by
splitting into a repeated value or unbounded values.
This proves (2).

## 6. Bounded unions with unspecified subgroup

Suppose (3) fails by a little-oh factor along a sequence
at every start of a fixed block. Take an offending union
$S_t$ with subgroup index $q_t$ at each time, so its cosets
are classes modulo $q_t$. Put $l=p^2+1$, $Q_0=2l^2$ and
$Q=\operatorname{lcm}(1,\ldots,Q_0)$.

When two consecutive indices $q_t,q_{t+1}$ exceed $Q_0$,
take $l$ shifts $a_i$ from the subgroup of row shifts
of order $q_t$ and $l$ shifts $b_j$ from the corresponding
one of order $q_{t+1}$, with all $l^2$ sums distinct.
Take consecutive multiples of the first subgroup's generator
for the $a_i$, so there are at most $2l-1$ differences.
Choose the $b_j$ greedily, avoiding differences $a_i-a_{i'}$
from the earlier choices.

Put $F=\mathcal P_{S_t}f_t$, $G'=\mathcal P_{S_{t+1}}f_{t+1}$
for the two Fourier projections, of supremum at most $p$
by §4. The vectors indexed
by $i$ arising from $F^2(r+a_i+b_j)$ lie in a fixed
space of dimension at most $p^2$, spanned by characters
from sums of the at most $p$ frequency classes. Likewise
the vectors indexed by $j$ arising from $G'(r+a_i+b_j)$
lie in a fixed space of dimension at most $p$. Choose
complex vectors $c,d$ of Euclidean norm one respectively
annihilating these two spaces under bilinear pairing. Thus
$$
       \sum_{i,j} c_i d_j (F^2-G')(r+a_i+b_j)=0 .
$$
If both tails were $o(B^{-1/2})$, replacing $F,G'$ by
$f_t,f_{t+1}$ would give a left side of squared mean
$o(B^{-1/2})$, since the projections are uniformly bounded.
But $f_t^2-f_{t+1}=f_{t+1}(U-1)$ with $U=f_t^2\overline{f_{t+1}}$, the conjugate
of the edge unit of (6).
At the translate where $|c_i d_j|\ge1/l$, use a single
marked label and forbid all other hits among these
$l^2$ translates on one piece without wrap
of length at least $N/(l^2+1)$. On this event of probability
$\gg_{p,u}B^{-1/2}$ the corresponding $U$ tends to
Haar, and all the others tend to 1, by §3. Thus the
conditional squared mean is at least $2/l^2-o(1)$.
This is a contradiction.

In the remaining case at least half the times have
indices at most $Q_0$ (take an even block length).
Take their least common multiple $Q'\le Q$
dividing $N$, and at each such time choose the projection
onto one class modulo $Q'$ outside its offending union.
These have the form used in (2), each using the same
$Q'$ translates with all coefficients of modulus $1/Q'$.
The argument of (2) works unchanged on a subset of times
meeting each consecutive pair, as here. Indeed the
diagonal argument for the supports simply includes a
blank symbol for unselected times, which cannot occur
twice in succession. Thus some fixed finite length
depending only on $Q$ suffices, proving (3).

## 7. An explicit bound for every nonzero shift

Write $f=f_t$, $g=f_{t+1}$ and $U=f^2\bar g$.
Write $T_d$ for cyclic translation by $d$.
Choose **arbitrary** nonzero cyclic shifts $d_0,d_1$,
which can differ. Consider
$$
       V=U (T_{d_0+d_1} U)\overline{(T_{d_0}U)(T_{d_1}U)} .
$$
It is a signed product of between two and four distinct
translates of $U$ after merging, with exponents $\pm1,\pm2$.
Indeed the multiset of shifts $\{0,d_0+d_1\}$ is disjoint
from $\{d_0,d_1\}$. Write $r_0$ for the number of distinct
translates.

For a unit $z$ let $L(z)=1-\Re z$ in this section only.
Put $H(e(y))=1-\cos(2\pi\|y\|/6)$. Then
$$
     \mathbb E_r H(V)
        \ \ge\ \frac{4r_0 u}{\sqrt B}(1-3/\pi)-o(B^{-1/2}).
                                                                  \tag{9}
$$
To see this split at the wrap points, discarding intervals
of length smaller than $N/m$. On every other piece the
$r_0$ translates use $4r_0$ distinct physical labels in
the single entering slot. Use §3 with **one** selected
label among these, hit by a prime from $\mathcal P$
there, all others missed through $U$ of that section.
This gives $4r_0$ disjoint events each of probability
$(\beta-\alpha+o(1))/\sqrt B$ on this piece. On each
the turn of $V$ tends to uniform conditionally by the
same calculation. Indeed the coefficient at that label
is multiplied by a nonzero integer of modulus at most two,
which preserves the limiting uniform distribution.
The Haar mean of $H$ is $1-3/\pi$. The other rows can
be discarded by nonnegativity. Let $\alpha$ decrease
to zero and $\beta$ increase to $u$ after taking limits.
This proves (9).

For any unit phases $\lambda_0,\lambda_1$ put
$$
       A=\bar\lambda_0 (T_{d_0}f)\bar f,\qquad
       B'=\bar\lambda_1 (T_{d_1}g)\bar g .
$$
Then $V=(T_{d_1}A)^2\bar A^2 B'\overline{T_{d_0} B'}$.
For a product of six units, $H$ of the product is at most
the mean of $L$ on the six factors.
Indeed take absolute argument angles $x_i\in[0,\pi]$, so
their mean is at least the absolute argument of the
product divided by six, denoted $x\le\pi/6$. The tangent
to $1-\cos y$ at $x$ is a global lower supporting line on
$[0,\pi]$. This follows by convexity through $\pi/2$,
then concavity and the endpoint inequality
$1-\cos x+(\pi-x)\sin x\le 1-\sqrt3/2+5\pi/12<2$.
Its slope is nonnegative. Averaging this line gives the claim.

Thus
$$
             \tfrac23\mathbb E L(A)+\tfrac13\mathbb E L(B')
                  \ \ge\ \mathbb E H(V).
$$
Choose the two $\lambda_i$ to align the respective
correlations. Minimize separately over the two nonzero
shifts and use $r_0\ge2$ in (9). At least one minimum
satisfies (4).

## 8. Growing collections of cosets at large indices

There is a uniform two-start version of (3) when the subgroup
index is sufficiently large. For some constants $c_u,C_u>0$,
fix $1\le p\le c_u B^{1/4}$. At one of every two
consecutive starts the following holds simultaneously for all
$$
      q\mid N,\qquad q\ge C_u p^2.
$$
Every union $S$ of at most $p$ classes modulo $q$ satisfies
$$
                 \sum_{b\notin S}|\widehat f_t(b)|^2
                                            \gg_u B^{-1/2}.    \tag{10}
$$
When comparing the two starts, the index $q$ may be
chosen independently and the bound $p$ is common.

Write $f=f_t$, $g=f_{t+1}$, $W=f^2-g$ and $U=f^2\bar g$.
Then $|W|=|U-1|$. Put $\eta=B^{-1/2}$. Uniformly over
nonzero cyclic shifts $d$,
$$
       \|W\|_2^2\asymp_u\eta,\qquad
                  \mathbb E_r |W(r) W(r+d)|\ll_u \eta^2.       \tag{11}
$$
The lower bound is the single hit estimate of §3.
For the upper bounds let $A$ be the event of at least
one hit at the four labels by a prime in
$(P,m\exp((u+1)\sqrt B)]$. Then
$\mathbb E|W|\mathbf1_{A^c}=o(\eta^2)$ by the indicator
and tail bounds of §3, and $\Pr(A)\ll_u\eta$ by Mertens.
Thus it suffices to bound $\Pr(A\cap T_d A)$.

Split at the wrap point. The eight labels on each piece
are distinct by disjointness. Two different primes give
$O_u(\eta^2)$ by summing CRT probabilities, including
a rounding cost $m^{2+o(1)}/N$ on the original grid.
A common prime must divide a nonzero label difference.
The reciprocal sum of such primes beyond $P$ is $O(1/B)$,
since their logarithms sum to $O(m)$ and each prime
exceeds $m/10$. This proves (11).

For each index $q\mid N$ write
$$
       R_q(r)=q^{-1}\sum_{a=0}^{q-1}|W(r+aN/q)|.
$$
Then $\mathbb E R_q^2\ll_u\eta/q+\eta^2$ by (11).
For any $|W'|\le|W|$, projection of $W'$ to one
frequency class modulo $q$ has modulus at most $R_q$
by averaging shifts with character weights. By Parseval
the squared norm of the projection to a union of $l$
such classes is at most $l\,\mathbb E R_q^2$.

Take two allowed unions $S_f,S_g$ of indices $q_f,q_g$.
Write $\mathcal P_1,\mathcal P_2$ for the Fourier projections
onto $S_f+S_f,S_g$ respectively. The former uses at most
$p^2$ classes and the latter at most $p$. Choose a small
$\epsilon=\epsilon(u)>0$, then $C_u$ large and $c_u$
small so that
$$
       p^2\mathbb E R_{q_i}^2\le\epsilon^2\eta\qquad(i=f,g).
$$
This is possible since $p^2\eta\le c_u^2$.
Take $W'=W\mathbf1_{R_{q_f}\le1/p^2}$. Then
$$
  \|W-W'\|_2^2\le 2\mathbb E R_{q_f}\mathbf1_{R_{q_f}>1/p^2}
                       \le 2p^2\mathbb E R_{q_f}^2
                       \le 2\epsilon^2\eta
$$
by averaging over the classes defining $R_{q_f}$.
Put $Z=(1-\mathcal P_1)W'$. Since
$|\mathcal P_1 W'|\le1$ on the retained classes and is
zero on the others, and the projections commute,
$$
    \|Z\|_\infty\le3,\qquad
    \|Z-W\|_2\le3\epsilon\sqrt\eta,\qquad
    \|\mathcal P_2 Z\|_2\le\|\mathcal P_2W'\|_2
                              \le\epsilon\sqrt{\eta/p}.
$$

Write $F=\mathcal P_{S_f}f$, $G'=\mathcal P_2g$.
On each row progression modulo $N/q_f$, $F$ retains
at most $p$ Fourier terms of a unit list. Thus
$\|F\|_\infty\le\sqrt p$ by Cauchy and Parseval.
Suppose $\|F-f\|_2+\|G'-g\|_2\le\epsilon\sqrt\eta$.
Then $A'=F^2-G'$ is supported in frequency on
$(S_f+S_f)\cup S_g$, and
$$
 \|A'\|_2\le \|W\|_2 + (1+\sqrt p)\epsilon\sqrt\eta .
$$
Since $\mathcal P_1 Z=0$,
$$
      |\langle Z,A'\rangle|=|\langle\mathcal P_2 Z,A'\rangle|
                                     \ll_u\epsilon\eta .
$$
On the other hand
$$
 |\langle Z,W-A'\rangle|
    \le (2\|F-f\|_2+\|G'-g\|_2)\|Z\|_2+
                             3\|F-f\|_2^2
    \ll_u\epsilon\eta
$$
by expanding $F^2$ about $f$ and using the supremum
bound on $Z$ on the quadratic error. Together these
contradict (11) since $|\langle Z,W\rangle-\|W\|_2^2|
\ll_u\epsilon\eta$. This proves (10) by Parseval.
