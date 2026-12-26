# Joint bounds on exceptional rows, gaps and auxiliary primes

For each legal strict gap at every sufficiently large scale,
all but $O(m/\ln m)$ auxiliary primes give a first-harmonic bound
below **$.84967$ on every remote row** after averaging over starts.
Only $O(m/\ln m)$ triples of prime, row and reference can exceed
$.84972$ in total for that gap. The estimates retain both
progression differences at the original lengths $L,m$ and the
original odd pairing. The twists can be chosen independently
on each residue class and for each triple. When gaps vary too,
a bounded list of linear conditions covers all exceptional
triples of gap, step and displacement.

The proof uses the independent single-site omitted labels and the
[weighted doubling inequality](paired-grid-doubling.md#3-certificate-for-the-weighted-maximum).
It does not assume independence of the original integer labels.
The constants still exceed the rational prediction
$p=\exp(-1/(8\ln 2))$.

## 1. Statements

Use the original scale, $m,L,N,V$ and consecutive starts of
[the disjoint lists](paired-disjoint.md#1-the-statistic).
Let $I$ be the whole interval of starts, or a subinterval of length
$T\ge X^{.95}$. Take a legal test $j$ with parameters
$$
        G_j,\quad h_j=3H_j,\quad i_j\in\{0,1\},\quad
        N\le r_j<2N,\qquad b_j=(2r_j-i_j)h_j .
$$
For a fixed degree $d$ and nonzero fixed integer $k$, write
$$
 B_j=\sup_f\left|\mathbb E_{t\in I}
       e\left(k(D_{j,L}(t+2r_j h_j)-D_{j,m}(t+i_jh_j))+f(t)\right)
                      \right|.
$$
Here $D_{j,a}$ is the four-site signed list of length $a$ in the
[grid estimate](paired-grid-rank.md#1-the-bound). On each residue modulo $h_j$, $f$ is an arbitrary
real polynomial of degree at most $d$. In particular $B_j$ bounds
the mean of the absolute values of the residue-class averages. A
bound on a single prescribed class is not asserted.

For $a=2,4,8$ set $q_a=p^{2/a}$ and
$$
 C_a=\frac{1+p^2+.0081\,a q_a^{a-1}(1-q_a)}{2}.
$$
Then $C_2<.84972$, $C_4<.84967$ and $C_8<.84965$. In each assertion
the implicit bound on rows, lines or planes depends only on
$d,k,\epsilon$ and the fixed constant in the interval condition
below. Take any $\epsilon>0$.

* With fixed gap and auxiliary prime there are only boundedly many
  distinct rows with $B_j>C_2+\epsilon$.
* With fixed auxiliary prime and gaps allowed to vary, all pairs
  with $B_j>C_4+\epsilon$ lie on boundedly many lines
  $$
               G=c,\qquad b=c,\qquad G+b=c,\qquad G-b=c.       \tag{1}
  $$
  The vertical lines $G=c$ are unnecessary at threshold
  $C_2+\epsilon$. With a fixed gap and variable auxiliary prime the
  same statement at threshold $C_4+\epsilon$ holds with $h$ in
  place of $G$ in (1).
* With all three parameters allowed to vary, all triples with
  $B_j>C_8+\epsilon$ lie in boundedly many planes
  $$
           uG+vh+wb=c,\qquad
              (u,v,w)\in\{-1,0,1\}^3\setminus\{(0,0,0)\}.      \tag{2}
  $$
  The constants $c$ in the lists of lines or planes may vary with
  the scale and the interval.

For variable gaps on a shorter interval assume that
$|\bigcup_j(I+G_j+[0,T])|=O(T)$. On the full interval this is
automatic even for gaps of order $X$. For fixed gaps there is no
extra condition on a shorter interval. All choices can depend on
$X$. Finite unions allow a bounded set of nonzero harmonics.

**Counting exceptional auxiliary primes.** For fixed $G$ the four
possible exceptional lines have forms $h=c$, $b=c$ and
$b\pm h=c$, absorbing signs into the constants. Each positive
integer $c$ occurring in this way is $O(Nh)$ for some permitted
$h$. It is divisible by the auxiliary prime $p_*\in[m^3,2m^3]$,
so each line permits only $O(m/\ln m)$ primes. This proves the
opening estimate at $.84967$, taking a fixed sufficiently small
$\epsilon$. For a prescribed $r,i$ each line permits at most
one prime. Among all rows at threshold $.84972$ the first
assertion also leaves only $O(1)$ exceptions per prime. Thus
there are $O(m/\ln m)$ exceptions altogether at that threshold.
The fraction of permitted primes lost at either threshold is
$O(m^{-2})$ by the prime number theorem and
[the admissibility count](paired-disjoint.md#2-disjointness-and-exact-cancellation).

**An adaptive gap.** For fixed $h$ select a gap $G(r)$ separately at
each row, allowing dependence on all the data at the scale. If no
value of $G(r)+b(r)$ or $G(r)-b(r)$ occurs on a positive fraction
of the selected rows, then the mean of $B_j$ on any growing such
family is at most $C_2+o(1)$. If $G(r)$ itself also has no atom of
positive limiting size, $C_4+o(1)$ suffices. These conclusions use
the indicated conditions with maximal atom tending to zero.

## 2. A finite translated system

We prove the following common assertion. Fix $a$ as above. Leave
just the varying directions in the following list and group the
other directions inside each vertex.

| Fixed parameters | Varying directions | Number $a$ of vertices |
| --- | --- | --- |
| $G,h$ | $b$ | 2 |
| $h$ | $G,b$ | 4 |
| $G$ | $h,b$ | 4 |
| none | $G,h,b$ | 8 |

Take $n$ tests such that for each nonzero signed linear combination
of the varying directions with coefficients in $\{-1,0,1\}$, the
$n$ corresponding values are distinct. We prove
$$
              \frac1n\sum_j B_j\le C_a+o_{n\to\infty}(1)+o_X(1),
                                                                  \tag{3}
$$
where $X$ tends to infinity first. This yields the lines and planes
by greedy selection. A maximal subfamily of tests above threshold
with the distinctness property has bounded size. Every other such
test repeats a signed linear value of one of the chosen tests. For
(1) at threshold $C_2+\epsilon$, each exceptional fixed gap has only
boundedly many exceptional rows by the first assertion. Cover these
remaining points by lines $b=c$.

Translate the average by $i_jh_j$ to put the reference at $t$.
This costs $o(1)$ and preserves the polynomial class. Define
$$
    W_s(t)=\sum_{v=1}^s2^{-v}V(t+v),\qquad
    D_{j,s}=(1-E_{G_j})(1-E_{h_j})W_s
$$
with $E_z$ denoting translation by $z$. Let $P$ here stand for
the product of the fixed operators $1-E_z$, using the empty
product when appropriate. Set
$$
        x(t)=e(k P W_m(t)),\quad y(t)=e(k P W_L(t)),\quad
        Z(t)=y(t)\overline{x(t)}.
$$
At each base point $t$ test $j$ is, up to its twist, a product of
unit phases on $a$ sites $t+u$, $u\in U_j$. These offsets are all
subset sums of its varying directions. Half the vertices use $x$
and half use $y$, allowing conjugation. Each $x$ position is paired
with a $y$ position $b_j$ further. All eight underlying sites in
one test are distinct by admissibility. For any two distinct sites
of the translated system there are at most $a(a-1)$ translated
test edges containing both. Indeed each ordered pair of slots
specifies a nonzero signed linear combination, hence at most one
$j$ and then at most one translation. This bounded multiplicity
will control the amount of information needed for factorization.

Let $S_l$ consist of sums of at most $l$ elements of $\bigcup_j U_j$,
with repetitions permitted and the empty sum included. For some
$l\ge l_0$ bounded in terms of $n,l_0$ we have
$$
         S=S_l,\quad V_0=S_{l+1},\qquad
         |V_0|\le (1+l^{-1/2})|S|.
$$
This follows from $|S_l|\le(l+1)^{an}$ by multiplying successive
growth ratios. Use an integer base $t_0$ and the active starts
$$
         A=\{w\in S:t_0+w\in I\},\qquad
         V_A=\bigcup_j(A+U_j).
$$
Partition the possible $t_0$ into $O(|S|)$ intervals of constant
nonempty $A$. Summing over bases counts $|S|T$ active starts
exactly. Also
$$
        \sum_{t_0}|V_A|\ll |S|T,\qquad
        \sum_{t_0}|(A+b_j)\mathbin\triangle A|
            \le 2|S|T(l^{-1/2}+b_j/T).                            \tag{4}
$$
For the first bound each $v\in V_0$ is active only if $t_0+v$
lies in $\bigcup_j(I+U_j)$ of total length $O(T)$ by the interval
condition and $b_j+h_j=o(T)$. For the second count the starts
$w\in A$ for which $w+b_j\notin A$. Either $w+b_j\notin S$, with
at most $|V_0|-|S|$ possibilities, or $t_0+w$ is within $b_j$ of
the right boundary. In particular the number $R_j(A)$ of residues
of $A$ modulo $h_j$ satisfies
$$
        \sum_{t_0} R_j(A)\le |S|T(l^{-1/2}+b_j/T),               \tag{5}
$$
by taking the largest element in each nonempty residue.

Intervals of constancy of length below $X^{.94}$ may be dropped at
total normalized cost $o_X(1)$ for fixed $n,l$. On each remaining
interval use uniform $t_0$. Averages over these intervals are
combined below with weights equal to their lengths divided by
$|S|T$. Thus averages of $|V_A|$ and $|A|$ with these weights
are $O(1)$ and $1+o(1)$ respectively. The normalization of edge
sums includes a further factor $1/n$.

## 3. Omitted labels, doubling and the twist record

For each active interval the joint law of $Z(t_0+v)$, $v\in V_A$,
is approximated in continuous tests by the product formula
$$
       Z_v^*=\prod_{u\in U_{\rm fix}} g_{v+u}^{\sigma_u},
       \qquad
       g_s\ \text{independent},\quad
       g_s\sim p^{1/4}\delta_1+(1-p^{1/4})\,d\theta .           \tag{6}
$$
Here $U_{\rm fix}$ consists of the $8/a$ subset sums of the
fixed directions, with signs $\sigma_u$ from $P$, and $d\theta$
is normalized circular measure. Every marginal is
$\mu_{q_a}=q_a\delta_1+(1-q_a)d\theta$. The vertices split into
at most $(8/a)^2+1$ classes in each of which the $Z_v^*$ are
independent, by greedy coloring of the graph of overlapping
endpoint sets.

To check (6), every offset is divisible by the product of primes
through $\lfloor\sqrt{\ln\ln X}\rfloor$, by the prescribed divisor
of every gap and the form of every $h_j$. This product is much
larger than $\sqrt{\ln m}$. Hence distinct endpoints, including
endpoints at different gaps, cannot identify two different retained
slots. At identical endpoints combine their characters before
applying the prime calculation. For fixed $n,l$ all physical
arguments stay between fixed positive multiples of $X$, inside
the original test range. On an interval of length at least
$X^{.94}$ subdivide into pieces of length $\asymp X^{.94}$ and
fix the base modulo the small-prime product $\prod_{p\le m/10}p$.
There are $X^{.94-.1/\ln2+o(1)}$ samples per class on a piece.
Freeze the linear coefficient separately at each endpoint at
the representative of that piece. The cost is
$O_{n,l,k}(X^{-.06}m^{1+o(1)})$. For each fixed joint character,
[the prime calculation](paired-poisson.md#2-reduction-to-individual-large-primes)
now applies with one label per retained slot and endpoint. The
uncancelled $\chi$ terms cost $O_{n,l,k}(2^{-L})$. There are
$O_{n,l}(\sqrt{\ln m})$ distinct nonzero differences of retained
labels with logarithms $O(m)$. Thus the same collision estimate
and stopped expansion apply. Each nonzero endpoint frequency
contributes one quarter of the four-label exponent, proving (6).
In particular the actual vector can be coupled with (6) with
mean maximum distance $o_X(1)$. This follows from partition into
arbitrarily small continuity boxes and matching box masses.
There are only finitely many overlap patterns at fixed $n,l$.

Use the twelve weights $w_c=(12-c)^2/650$, $0\le c<12$, of the
doubling inequality. Translate the whole average in $t$ by $c$
and take this convex combination. Every $x,y$ in a translated
product can be replaced by its $2^c$ power at the original site,
with total mean error $o_X(1)$. Indeed the entering term at $m$
costs $O(1/\ln m)$ uniformly. At $L$ the chance of a prime
$m/10<p\le m\exp(\sqrt{\ln m})$ dividing a given entering
argument is $O(1/\sqrt{\ln m})$. Larger primes cost $o(1)$ in
mean phase by the reciprocal-square estimate in the prime
calculation. There are only a fixed number of shifts.
The twists themselves are evaluated at $t+c$.

Choose the twists to witness $B_j$ up to arbitrarily small error
and rotate each for positive real part. On each active interval
record the coefficients needed to approximate all of
$e(f_j(t_0+w+c))$, $w\in A$, within $\delta$, for fixed small
$\delta>0$. For a fixed representation of each $w$ as a sum of
generators with multiplicities in $[0,l]$, the exponent is a
polynomial in these multiplicities, separately for each residue
of $w$ modulo $h_j$ and shift $c$. There are at most
$D=\binom{an+d}{d}$ monomials. Round each coefficient modulo one
to within $\delta/(10D(l+1)^d)$. The entropy of the record $F_0$
is at most
$$
          12D\ln(C D(l+1)^d/\delta)\sum_j R_j(A).               \tag{7}
$$
By (5), the weighted sum of these entropies tends to zero as
$l_0\to\infty$ with $n,d,\delta$ fixed and $X$ sufficiently large.
This bound includes all information about the actual residue of
$t_0$ needed in the twists.

## 4. Low entropy factorization on a translated grid

At each vertex $v\in V_A$ round $x(t_0+v),y(t_0+v)$ to a fixed
sufficiently fine circular mesh. Denote the pair by $D_v$, with
alphabet size $M=M(\delta)$ such that taking any of the twelve
powers costs at most $\delta$ in phase value. Retain the coupling
of §3. Write $H$ for entropy in nats and $I$ for mutual information
in this section. Fix $0<\eta<1/4$. A deterministic subset $S'$
of vertices can be chosen on each active interval, with
$F=(F_0,(D_v)_{v\in S'})$, such that
$$
 \begin{aligned}
 H(F)&\le H(F_0)+8\eta |V_A|\ln M,\\
 \sum_e\sum_{v\in e}I(D_v;D_{e\setminus v}\mid F)
       &\ll_a |V_A|\ln M/\eta^{a-1}.                            \tag{8}
 \end{aligned}
$$
Here $e$ runs over the $n|A|$ translated edges, counting multiplicity.

For a proof, choose $s$ uniform in $[\eta,2\eta]$ and a random
subset with inclusion probability $s$, independently of all
labels. For each $v$ let
$$
        h_v(s)=\mathbb E_S H(D_v\mid F_0,D_S),\qquad
                  S\subset V_A\setminus\{v\}.
$$
Differentiating the product probabilities gives
$$
        -h_v'(s)=\sum_{u\ne v}\mathbb E_S
             I(D_v;D_u\mid F_0,D_S),\quad S\subset V_A\setminus\{v,u\}.
$$
In the chain expansion of $I(D_v;D_{e\setminus v}\mid F)$
the summand for $u$ conditions additionally on the preceding at
most $a-2$ other vertices. When $v$ or $u$ has already been
sampled the summand vanishes. Otherwise its expectation is at
most $s^{-(a-2)}$ times the corresponding summand of $-h_v'$,
by restricting that latter expectation to the event that all
preceding vertices were included. Nonnegativity and the bounded
pair multiplicity therefore give the second estimate in expectation
by integrating and using $0\le h_v\le\ln M$. Since the expected
subset size is at most $2\eta |V_A|$, Markov's inequality proves
the simultaneous choice (8).

By the entropy chain rule the mean relative entropy of each
conditional edge law from the product of its conditional marginals
is at most the sum over its vertices in (8). Pinsker's inequality
and Cauchy–Schwarz show that replacing conditional expectation of
every edge product by the product of the conditional expectations
costs in the normalized average at most
$$
                 O_a\left(\sqrt{\ln M/(n\eta^{a-1})}\right).
                                                                  \tag{9}
$$
This uses (4) in summing the errors. The rounded twists are already
fixed by $F$. Undo rounding in the conditional one-vertex means at
cost $O_a(\delta)$.

By coloring in (6), independence within each color and the entropy
chain rule give
$$
                \sum_{v\in V_A}I(Z_v^*;F)\ll_a H(F).
$$
Indeed for independent variables the sum of their mutual
informations with $F$ is at most the mutual information of their
whole vector with $F$. Thus averaged over the vertices, in the
weighted normalization of §2, the expected total variation cost
of restoring the marginal $\mu_{q_a}$ conditional on $F$ is
$$
                  O_a(\sqrt{\eta\ln M})+o_{l_0\to\infty}(1)+o_X(1).
                                                                  \tag{10}
$$
This follows by Pinsker, (7) and (8). Only the model omitted
marginals have been restored. The full phase may have any
dependence on its omitted label.

## 5. Bounding the conditional means

For any coupled circle variables $x,y$ with $y/x$ of law
$\mu_{q_a}$, set
$$
        A_c=|\mathbb E x^{2^c}|,\qquad B_c=|\mathbb E y^{2^c}|.
$$
Then
$$
              \sum_{c<12}w_c(A_c^a+B_c^a)/2\le C_a.             \tag{11}
$$
Take $a$ independent copies and multiply the first $a/2$ copies
of $x$ and the conjugates of the rest, and similarly for $y$.
Their cosine expectations after powering are $A_c^a,B_c^a$.
If every ratio is from the atom, the sum of the two weighted
cosines is at most 2. If exactly one is uniform, the ratio of
the products is uniform. The weighted sum is then bounded in
expectation by
$$
 \int_0^1\max_u\{g(u)+g(u+v)\}\,dv\le1.0081,\qquad
 g(u)=\sum_{c<12} w_c\cos(2\pi 2^c u),
$$
using the [integer certificate](paired-grid-doubling.md#3-certificate-for-the-weighted-maximum).
If two or more ratios are from their uniform components, the
conditional sum is at most 1 for each $c$. In fact on the uniform
component the two unit variables $x^{2^c},y^{2^c}$ are orthogonal,
so the squared moduli of their means sum to at most 1 by Bessel.
Use two such factors in the product and bound the remaining ones
by one. The respective probabilities for zero and one uniform
components are $q_a^a=p^2$ and $a q_a^{a-1}(1-q_a)$, proving (11).

Apply (11) at each vertex conditional on $F$. The cost incurred
by replacing $y$ by $xZ_v^*$ is $o_X(1)$ in mean by the coupling.
For a conditional marginal of $Z_v^*$ differing from $\mu_{q_a}$,
couple it to the correct law at its total variation cost and keep
$x$ unchanged. Thus (10) bounds the extra error.

Finally take absolute values of the conditional products from §4.
By arithmetic-geometric means each is bounded by the mean of the
$a$th powers of the relevant one-site moduli. At a vertex these
powers may be averaged equally between the $x$ and $y$ versions,
at total cost $O(l^{-1/2})+o_X(1)$ by (4). Indeed for each $j$
the $x$ and $y$ occurrence sets at paired slots are translates
of $A$ and $A+b_j$. The total incidence of any vertex is at
most $an$, so the weighted error in (10) still suffices after
multiplying by incidence and dividing by $an$. This proves (3)
by taking $\delta$ small, $\eta$ small in terms of $M$, $n$
large in (9), $l_0$ large in (7), then $X$ large. The argument
keeps each chosen polynomial and rotation through all twelve
translations before taking the absolute values.

The proof is compatible with the rational model. An exceptional
plane in (2) can have many rows, and the use of consecutive starts
in the doubling inequality is essential for these constants.

## 6. The associated bound for low rank projections

There is a direct projection statement on the same endpoint sets.
Take any $v_0$ distinct translated vertices at which (6) holds with
the fixed operators in §2. Use the normalized Hilbert norm on
$\mathbb C^{v_0}$. For each $0\le c<12$ and each of $x,y$, choose
an orthogonal projection $P_{c,x},P_{c,y}$ of rank at most
$r=o(v_0)$ from a deterministic family of at most $\exp(o(v_0))$
possibilities. The choices may depend on the actual phases.
In the iterated limit $X\to\infty$ then $v_0\to\infty$,
$$
  \mathbb E\sum_{c<12}\frac{w_c}2
       \left(\|P_{c,x} x^{2^c}\|_2^a+
             \|P_{c,y} y^{2^c}\|_2^a\right)\le C_a+o(1).
$$
Here the powers are entrywise, and the proof only needs (6)
for each fixed dimension. In particular one can use spans of
selected low frequencies or singular vectors of the rounded
matrices in the grid estimate.

Indeed, record the projections and round each projected vector
in a $\delta$-net of the unit ball of its range. At fixed
$\delta>0$ the record $F$ has entropy at most
$o(v_0)+48r\ln(1+2/\delta)=o(v_0)$. Conditional on the record,
each projected vector differs from the projection of its
conditional mean by at most $2\delta$ in normalized norm. This
latter projection has norm at most that of the conditional mean.
The $a$th power of that norm is bounded by the average of the
$a$th powers of the one-coordinate conditional moduli by Jensen.
The coloring argument of §4 restores the omitted marginals at
mean cost $o(1)$, and (11) applies. Let $\delta$ tend to zero.
