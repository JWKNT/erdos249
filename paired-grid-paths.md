# A common list of exceptional displacements across all strict pairs

The signed coincidences in the [joint entropy estimate](paired-grid-joint.md)
can be retained in the argument. The main point is to group
vertices whose differences stay fixed across a family of tests,
then use a product of the grouped observables at **one site**.
The full phases cancel in this product. Even if several of the
grouped observables use both lengths, the product is a nonempty
signed omitted sum.

This gives a bounded list of exceptional displacements common
to **every** gap, row and auxiliary prime at a scale. The bound
on the original first harmonic is below $.882184$ outside this
list. For a fixed gap or a fixed step the bound is below
$.861791$. In fact outside the common displacement list there
are at most $O(m/\ln m)$ individual parameter tuples exceeding
$.861791$. Almost every controlled strict pair also has the
$.849472$ bound outside three common lists. In all cases we can optimize polynomial
twists on arbitrary residue classes, even choosing the modulus
separately for each test. Section 6 gives simultaneous bounds
for all dyadic powers throughout the transition range.

## 1. Statements

Use the [original disjoint lists](paired-disjoint.md#1-the-statistic),
every slot at the original lengths $L,m$, both unit signs and
the original odd pairing. Write
$$
 d_0=12\prod_{5\le p\le m/10}p,\qquad
 q=p_*,\quad h=qd_0,\quad b=(2r-i)h,
 \qquad i\in\{0,1\},\quad N\le r<2N.
$$
Here $q$ is any standard auxiliary prime admissible for the strict
gap $G$. Let $I$ be the full consecutive start interval of length
$T=.078X+O(1)$, let $d$ be a fixed nonnegative integer and
$k$ a fixed nonzero integer. With $e(x)=\exp(2\pi i x)$ put
$$
 \begin{aligned}
    W_a(t)&=\sum_{j=1}^a2^{-j}V(t+j),\\
    D_a(t)&=(1-E_G)(1-E_h)W_a(t),\qquad E_u W(t)=W(t+u),\\
    Y(t)&=D_L(t+2rh)-D_m(t+ih).
 \end{aligned}
$$
Take any $Q=o(T)$ with $Q/\sqrt{\ln m}\to\infty$. Permit
partitions $\mathcal I$ into $J$ consecutive intervals and
positive integer moduli $D$ with $J(D+\sqrt{\ln m})\le Q$.
Write $\mathcal R(t)$ for the interval and residue of $t$
modulo $D$, and put
$$
 B(G,q,r,i)=\max_{D,\mathcal I}
      \sup_{f}\left|\mathbb E_{t\in I} e(kY(t)+f(t))\right|.
$$
On every value of $\mathcal R$ use a separate real polynomial $f$
of degree at most $d$. Rotating via its constant term shows that
this includes taking absolute values separately before averaging
the conditional biases. The partition and modulus may be chosen
inside each test. In particular any $D=o(T)$ is allowed on the
whole scan by choosing $Q$ accordingly. One can also use $D=h$
and intervals of length $h$ times any quantity tending to infinity.

At every sufficiently large scale there are sets of integers
$\mathcal B,\mathcal C$ of bounded size, independent of the
test parameters and all the chosen moduli, with the following
properties.

1. For **all** $G,q,r,i$ with $b\notin\mathcal B$,
   $$
                         B(G,q,r,i)<.882184 .                       \tag{1}
   $$
2. With $b\notin\mathcal B$, we have $B(G,q,r,i)<.861791$
   except possibly where **both**
   $$
           h+u b\in\mathcal C,\qquad G+v b\in\mathcal C
           \quad\text{for some }u,v\in\{-2,-1,1,2\}.            \tag{1a}
   $$
   For (1a) one can restrict $(|u|,|v|)$ to $(1,1),(2,1),(1,2)$.
   The threshold $.872572$ holds with just $(2,1),(1,2)$
   allowed in the exceptions, still assuming $b\notin\mathcal B$.
   We have $B(G,q,r,i)<.849472$ whenever $b,b-h,b+h$ all
   avoid $\mathcal B$ and
   $$
           G+u h+v b\notin\mathcal C
            \qquad (u\in\{-1,0,1\},\ v\in\{-1,1\}).           \tag{1b}
   $$
3. With any one of $G,q$ prescribed, a bounded list
   $\mathcal B'$ depending on that prescription suffices for
   $$
                  b\notin\mathcal B'\quad\Longrightarrow\quad
                                 B(G,q,r,i)<.861791 .             \tag{2}
   $$
   In particular for a prescribed step there are boundedly many
   exceptional rows even after taking the supremum over all gaps
   admissible at that step. For a prescribed gap the same bounded
   list of displacements works simultaneously for all steps.

The sizes depend only on $k,d$ for the displayed thresholds,
and the threshold for sufficiently large $X$ can depend on $Q$.
Any fixed finite list of nonzero harmonics is allowed by unions.
The statements hold also on a shorter common interval $T\ge X^{.95}$
if the union of its gap translates thickened by $[0,T]$ has
length $O(T)$, with constants allowed to depend on this bound.
This condition is automatic when the gap is fixed.

### Counting consequences for a single scale

* A prescribed row index $r$, even one depending on $X$, has
  (1) for **every** strict gap at every admissible $q$ except
  $O(1)$ primes. In the opposite order, a prescribed $q$ has (1)
  outside $O(1)$ rows, uniformly over all gaps. For **every** row
  and gap at once, (1) holds outside $O(m/\ln m)$ primes.
  Indeed $b/d_0=(2r-i)q$ and an integer $O(Nm^3)$ has that many
  prime divisors of auxiliary size. Each prime and displacement
  specify at most one row per reference.
* Only $O(m/\ln m)$ tuples $(G,q,r,i)$ can satisfy (1a), counting
  distinct gaps. Indeed $q\mid(h+ub)/d_0$, the latter integer
  is nonzero since $b>h$, and it has magnitude $O(Nm^3)$.
  For each pair of constants and each possible $q$ the two
  equalities determine $b,G$. Thus removing just $O(m/\ln m)$
  distinct gaps in the entire scale suffices for $.861791$
  outside the common $\mathcal B$. No distribution hypothesis
  on the gaps is needed for this conclusion.
* For the [controlled family](paired-gap-intact.md#1-result)
  of $\ge Xm^{-O(1)}$ strict pairs, all except $O(X^{1-\delta})$
  pairs for some $\delta>0$ avoid (1a) and satisfy (1b)
  **simultaneously for all** $q,r,i$.
  Thus with this one exceptional set of pairs, every $q$ has
  the $.849472$ estimate outside $O(1)$ rows, and the same
  $O(m/\ln m)$ exceptional primes suffice to obtain $.849472$
  for all rows on every retained pair. At $.861791$ the only
  exceptional labels needed on this family are the common
  $b$ values, even if $b+h$ or $b-h$ repeats arbitrarily often.

For the latter claim it suffices to discard $O(1)$ intervals
of gaps of radius $X^{.945}$, since $2|b|+h=X^{.8+.1/\ln2+o(1)}$.
On the [covering progressions](paired-gap-correlation.md#3-a-majorant-for-strict-gaps)
write $Z_0$ for the product of the two dyadic scales of
$\ell,\ell'$, taking one for an inactive slot. Both slots have
the same activity. At fixed multipliers, gcd and dyadic ranges
there are $O(Z_0)$ progressions. Each nonzero step has magnitude
at least $Z_0 m^{-O(1)}$. This is immediate for the inactive
case. In the active case the numerator of the step is
$A\ell\ell'+C\ell+E\ell'$ with $A\ne0$ integral,
$|C|,|E|\le m^{O(1)}$ and both primes $\ge X^{.09}$.
Hence an interval of length $W$ has at most
$m^{O(1)}(W+X^{1-2\delta_0})$ occurrences after summing the
polynomially many choices, where $\ell,\ell'\le X^{1/2-\delta_0}$.
This proves the power saving including multiplicities.

### Choosing a reference and a nearby row

Outside **boundedly many** auxiliary primes, at every row one
of the two references works simultaneously for all admissible
gaps at $.882184$. It works at $.861791$ simultaneously outside
the $O(m/\ln m)$ distinct gaps just removed. Indeed the two
displacements for a row differ by $h$, so both can belong to
$\mathcal B$ only for boundedly many values of $h$.
For a single prescribed gap there is no gap exclusion at
$.861791$, by applying the same argument to $\mathcal B'$.

There is a two-choice statement with **no gap exclusion** at
$.861791$. At every $r$ with $r+1<2N$, at least one of
$(r,1)$ and $(r+1,0)$ works at $.861791$ simultaneously for
all admissible gaps, outside boundedly many primes common to
every such $r$. At $.849472$ the same holds on all retained
controlled pairs. Indeed a failure at either indicated threshold
requires
$$
                     b=c+\lambda h,
          \qquad \lambda\in\{0,\pm1,\pm1/2\},
$$
for $c$ on a bounded list. For $.861791$ use (1a) and for
$.849472$ use the exclusions on $b,b\pm h$ after (1b).
The two displacements differ by $3h$, while two slopes differ
by at most two. Subtraction leaves only boundedly many possible
$h$. The same conclusion holds with one prescribed reference
by trying $r$ and $r+2$ where both are legal.

## 2. Turning signed coincidences into paths

Take a large fixed number $n$ of tests with distinct $b_j$.
We can start with a larger bounded number of tests and pass
to a subfamily of size $n$ in which the values of each of
$$
                uG_j+v h_j+w b_j,
        \qquad u,v,w\in\{-1,0,1\}
$$
are either constant or pairwise distinct. For one list of
values, $n^2$ entries suffice to get $n$ of one type or the
other. Iterate this argument through the finite list.
If some values are already pairwise distinct this persists.

Translate the start by $i_j h_j$ to put the reference at $t$,
changing the interval at cost $o(1)$ since $h_j=o(T)$.
The test is now a product on eight positions with
$$
 x(t)=e(kW_m(t)),\quad y(t)=e(kW_L(t)),\quad Z(t)=y(t)/x(t).
$$
For each of the four labels $\gamma=0,h,G,h+G$ use an arrow
from the position $\gamma$ to $\gamma+b$. Its factors are
$x(t+\gamma)^{\sigma_\gamma}$ and
$y(t+\gamma+b)^{-\sigma_\gamma}$ for appropriate signs
$\sigma_\gamma=\pm1$. Here and below $\gamma$ denotes a label
varying with the test.

Identify two positions if their difference is constant across
the family. The equivalence classes are the nodes of a directed
graph with these four arrows. Two arrows with the same initial
node have the same terminal node, and conversely, since both
use the increment $b_j$. After merging parallel arrows, each
component is a **path**. A cycle of length $s$ would make
$s b_j$ constant, contrary to distinctness.

For a path choose one initial arrow at its first node and call
its initial position $\tau_j$. Number the nodes $0,1,\ldots,m'-1$
in order. At node $r$ all positions are
$$
                    \tau_j+r b_j+c
$$
for constants $c$ independent of $j$. This follows by induction
along the path. Each arrow has the same constant $c_\gamma$
at both ends. Within the path these constants are distinct since
equality would make two distinct initial positions differ by
an integral multiple of $b_j$. A difference involving $G_j$
is impossible since $q_j\nmid G_j$ and $q_j\mid h_j,b_j$.
The only remaining difference up to sign is $h_j<b_j$.

For each node $r$ define a unit field $O_r(t)$ on integer sites,
multiplying its incident factors of $x(t+c_\gamma)$ on outgoing
arrows and $y(t+c_\gamma)$ on incoming arrows with their given
signs. Keep the path index implicit. These fields are common
to every test. The path contribution in test $j$ is
$\prod_r O_r(t+\tau_j+r b_j)$. At a **common** site we have
the identity
$$
               \prod_{r=0}^{m'-1}O_r(t)
                  =\prod_{\gamma\text{ in path}}
                                Z(t+c_\gamma)^{-\sigma_\gamma}.  \tag{3}
$$
In particular a node using both $x$ and $y$ is kept intact.
The right side has as many distinct omitted labels as there
are arrows, including the parallel arrows.

Every two different nodes of the whole system have representative
positions whose differences are pairwise distinct across the
tests. Indeed each representative differs from an actual
position by a constant, and we have already thinned the
signed lists. This gives the bounded pair multiplicity needed
in the entropy argument.

## 3. Reduction by entropy, including arbitrary moduli

We give details of the changes to the
[translated grid argument](paired-grid-joint.md#2-a-finite-translated-system).
Throughout, $X$ tends to infinity with $n$ and the other finite
grid parameters fixed. Choose a modulus $D_j\le Q$ and
polynomial twists attaining each test to a negligible error.
By including a constant rotation on each class, their total
real mean approximates the mean of $B_j$.

Use the representatives of the nodes for each test as generators,
along with every $b_j$ and one positive multiple $a_j$ of each
$D_j$ to be specified below. There are at most $10n$ generators.
Write $S_l$ for all sums of at most $l$ generators with repetition
and including zero. For any fixed $l_0$ some $l\in[l_0,L_0]$
satisfies
$$
         S=S_l,\quad V_0=S_{l+1},\qquad
         |V_0|\le(1+l^{-1/2})|S|.
$$
Here $L_0=L_0(n,l_0)$ can be fixed in advance by
$|S_l|\le(l+1)^{10n}$. Write $P_0=\lceil C\sqrt{\ln m}\rceil$, with $C$ large
enough that $P_0$ exceeds the retained slot width in the omitted-prime
calculation, also for the powers in Section 6 when used.
We choose $a_j=O_{n,L_0}(D_j+P_0)$ so that all distinct shifts in
$$
          S_{L_0+1}+\{0,c_\gamma:\text{all paths}\}
$$
are separated by at least $P_0$. The original generators
and constants are multiples of the product of primes through
$\lfloor\sqrt{\ln\ln X}\rfloor$ by the prescribed gap
divisibility. This product exceeds $P_0$ eventually.
For each $j$ successively take the least positive multiple
$A_j$ of $D_j$ exceeding $2P_0$, and choose $a_j=s_j A_j$.
Consider all formal differences of the indicated sums using
the generators so far. Each with nonzero coefficient of $a_j$
rules out at most one integer $s_j$. There are only boundedly
many formal differences, so a bounded positive integer choice
suffices. In particular $J_j a_j=o(T)$, with $J_j$ the
number of intervals in test $j$.

At a base $t_0$ use $A=\{w\in S:t_0+w\in I\}$ and take vertices
$V_A$ to be all translates of $A$ by the node representatives.
For each path and test these positions are $A+\tau_j+r b_j$.
When comparing different nodes of that path we shall replace
these sets by $A+\tau_j$. The normalized cost is
$O(l^{-1/2})+o_X(1)$, since for $r\le4$
$$
      \sum_{t_0}|(A+r b_j)\mathbin\triangle A|
           \le 2r|S|T(l^{-1/2}+b_j/T).
$$
For $r=1$ count failures in $S$ and at the boundary of $I$
separately, as in (4) of the linked argument. The rest follows
by addition. For each of the sixteen translations $j'$ used below,
let $R_j(t_0,j')$ count occupied pairs of interval and
residue modulo $D_j$ among $t_0+w+j'$ for $w\in A$. Here
the partition has already been translated to put the reference
at $t$. Extend the first and last polynomials past the endpoints
with their original residue conventions. Then
$$
 \sum_{t_0}R_j(t_0,j')\le |S|T(l^{-1/2}+J_j a_j/T).             \tag{4}
$$
Indeed from the largest $w$ in each pair the shift by $a_j$
must leave $S$, overshoot $I$ or cross an interval boundary
in the translated partition. For each fixed $w$ the last two
possibilities concern at most $J_j a_j$ bases in total.
The normalization divides sums over bases by $|S|T$.
The normalized sums of $|A|$ and $|V_A|$ are one and $O(1)$
respectively, by the interval hypothesis since each node
representative has the form $0$ or $G_j$ plus $O(b_j+h_j)$.

Partition the bases into $O(|S|)$ intervals of constant nonempty
$A$, dropping those shorter than $X^{.94}$ at total cost
$o_X(1)$. On each remaining interval the vector of $Z(t_0+v+c)$
over all required vertices and constants can be coupled, in
mean maximum distance $o_X(1)$, to independent variables of law
$$
             \mu_\alpha=\alpha\delta_1+(1-\alpha)d\theta,
        \qquad \alpha=p^{1/4},\quad p=\exp(-1/(8\ln2)),         \tag{5}
$$
using the same variable at equal shifts. Here $d\theta$ is Haar
probability on the unit circle. This is the
[single-site calculation](paired-grid-joint.md#3-omitted-labels-doubling-and-the-twist-record)
there. All sites $t_0+v+c$ stay between fixed positive multiples
of $X$ inside $(X,4X)$ since $G_j\le.075X$, each $c$ is the
difference of two gap positions up to $O(b_j+h_j)$, and $v$ is
active. Separation by $P_0$ rules out all coincidences of distinct
retained slots. Separation suffices even for new generators lacking the
original divisibility.

Translate the averages by $0\le j'<16$ with the weights
$w_{j'}$ given by the following numerators divided by $987009$,
in order starting at zero,
$$
 \begin{aligned}
 &145310,170212,170810,145303,123775,85463,59291,36021,\\
 &22181,13323,7650,4050,1938,984,517,181.
 \end{aligned}
$$
Replace each $O_r(t+j')$ by
$O_r(t)^{2^{j'}}$ at cost $o_X(1)$ in mean, by the
[entering-slot estimate](paired-grid-joint.md#3-omitted-labels-doubling-and-the-twist-record).
Record the corresponding twist values to accuracy $\delta$ using
rounded polynomial coefficients in the generator multiplicities,
one polynomial per shift, test and occupied pair. Along each
residue the intervals give consecutive runs in the ordered
list of $w$. Record each run by its last element in $S$
and the polynomial for it. This suffices because the order
and classes of the $w$ are known on the active interval.
Round each coefficient modulo one to within
$\delta/(10D_*(l+1)^d)$ as in the linked proof.
The number of monomials is at most $D_*=\binom{10n+d}{d}$.
A run and its rounded coefficients use at most
$O(\ln(2|S|)+D_*\ln(C D_*(l+1)^d/\delta))$ nats with a
fixed-width code including a termination flag. By (4), the
normalized entropy of the record is bounded by
$$
 O\left((\ln(2|S|)+D_*\ln(C D_*(l+1)^d/\delta))
                  \sum_j(l^{-1/2}+J_j a_j/T)\right).
$$

This tends to zero for fixed $n,d,\delta$ on first making
$l_0$ large, then taking $X$ sufficiently large.

At each vertex round the vector of **all** node fields there
to a fine finite mesh, of alphabet size $M=M(\delta)$, so each
of the sixteen powers changes by at most $\delta$. There are at
most eight fields. Every two vertices occur in at most $8\cdot7$
translated edges by the last paragraph of Section 2. Consequently
the [sampling and entropy bounds (8)–(10)](paired-grid-joint.md#4-low-entropy-factorization-on-a-translated-grid)
apply with this alphabet and the new twist record. More explicitly,
add to that record the rounded data on at most $8\eta|V_A|$
sampled vertices. Conditional on the resulting record $F$,
replace each expected edge product by the product of its
conditional one-node means. The cost in the normalized average is
$$
           O\left(\delta+\sqrt{\ln M/(n\eta^7)}\right).
$$
For each path, restore the conditional law of the right side of
(3) to $\mu_{\alpha^e}$, where $e$ is the number of arrows on
the path. Indeed the model products can be colored with at most
$1+e^2$ colors of vertices with independence within each color.
The sum of their mutual informations with $F$ is bounded by
$(1+e^2)H(F)$. The mean cost of this restoration, by Pinsker
and the coupling, is $O(\sqrt{\eta\ln M})+o_{l_0}(1)+o_X(1)$.
At a given path and vertex one can keep all but one of the node
fields unchanged, adjusting the last to enforce the corrected
product. This uses the coupling error in mean distance and then
the total variation error for the model product. We apply this
only to estimates involving that one path. The bound on incidence
is $8n$ so the same costs suffice after normalizing the edge sums.

Taking absolute values of the conditional products, the remaining
task is to bound products of moduli of the conditional node means.
Below we use arithmetic-geometric means to make the bound additive
over nodes, then apply the translation estimate preceding (4) to
put all nodes of any one path at the same vertex. The first node
of the path belongs to $V_A$, so no additional vertices are
needed. The parameters can be chosen in order $\delta$ small,
$\eta$ small in terms of $M$, $n$ large, $l_0$ large, then
$X$ sufficiently large.

## 4. An inequality for a path

Use the function
$$
 g(x)=\sum_{j=0}^{15}w_j\cos(2\pi 2^j x)
$$
and the following bounds verified below.
$$
 \int_0^1\max_{x_1+\cdots+x_s=v\bmod1}
                    \sum_{i=1}^s g(x_i)\,dv\le s-1+\epsilon_s,
 \qquad
 (\epsilon_2,\epsilon_3,\epsilon_4,\epsilon_5)
                      =(.006303,.007688,.008149,.008469).                \tag{6}
$$
Give each path of $e$ arrows and $s$ nodes weight $e/4$.
In particular $2\le s\le e+1\le5$. Write $a_r$ for the
modulus of the conditional mean of the powered field at node
$r$. The arithmetic-geometric mean inequality first over paths
and then within a path gives
$$
     \prod_{\text{all nodes}} a_r
        \le \sum_{\text{paths}}\frac e4
                \left(\prod_{r\text{ in path}}a_r\right)^{4/e}
        \le \sum_{\text{paths}}\frac e4\cdot
                 \frac1s\sum_{r\text{ in path}} a_r^{4s/e} .    \tag{7}
$$
As justified at the end of Section 3, after summation over
translates we now evaluate the last powers for a path at a
single common site.

Here is a useful inequality for **real** exponents. Suppose
$O_1,\ldots,O_s$ are arbitrary unit variables whose product
has law $\mu_z=z\delta_1+(1-z)d\theta$. For every real $L'\ge2$,
$$
  \sum_j w_j\frac1s\sum_{r=1}^s |\mathbb E O_r^{2^j}|^{L'}
       \le 1-(1-\epsilon_s)\frac{1-z^{L'}}s .                   \tag{8}
$$
To see this, split off the atom of the product. It suffices to
consider a deterministic vector of node variables on this atom.
Indeed average over such vectors with the actual conditional
law, leaving the uniform component unchanged, and use convexity.
Divide each variable by its fixed value on the atom, preserving
the product and every modulus. Write $u_{r,j}$ for the resulting
mean of the $2^j$-th power on the uniform component. Then
$$
      \sum_{r,j} w_j\Re u_{r,j}\le s-1+\epsilon_s,\qquad
      \sum_{r,j} w_j|u_{r,j}|^2\le s-1+\epsilon_s.
$$
For the first use (6) on the uniform component. For the second
use it on the componentwise quotient of two independent copies
from that component. The product is uniform in each application.

For $|u|\le1$ we have
$$
 |z+(1-z)u|^{L'}
     \le z^{L'}+L'z^{L'-1}(1-z)\Re u
      +\left(1-z^{L'}-L'z^{L'-1}(1-z)\right)|u|^2 .
$$
Taylor's formula with integral remainder gives this since the
second derivative of $|z+t u|^{L'}$ is bounded above by
$L'(L'-1)(z+t)^{L'-2}|u|^2$ for $0\le t\le1-z$.
The last coefficient is nonnegative. The two mean inequalities
therefore prove (8).

Apply this to (7) with $z=\alpha^e$ by (3) and $L'=4s/e\ge2$.
Then $z^{L'}=p^s$ independently of the number of parallel arrows.

For $s=2$, on the uniform component the two unit variables
$O_1^{2^j}$ and $\overline{O_2^{2^j}}$ are orthogonal.
Applying Bessel to the constant function gives the upper bound
one in place of $1+\epsilon_2$ for the second mean inequality.
Thus in (8) the factor $1-p^2$ multiplying $\epsilon_2$ can
be replaced by $L'(\alpha^e)^{L'-1}(1-\alpha^e)$.

Write $C_s$ for the right side of (8) at $z^{L'}=p^s$.
Using $p<.834989$ gives
$$
        C_2^{\rm improved}<.849472,\quad
        C_3<.861791,\quad C_4<.872572,\quad C_5<.882184 .
$$
For the first inequality, the correction $L'p^2(p^{-2/L'}-1)$
decreases with $L'$, by convexity of the exponential.
Thus $L'=2$ gives the largest bound, increasing with $p$.
The gaps to the thresholds permit all errors of Section 3.

### Finite verification of (6)

Use the [common rounding of partial sums](paired-grid-adjacent.md#5-constants)
and $M=131072$. The [integer certificate](experiments/paired_grid_paths.py)
uses the same grid upper bound on $g$ and repeatedly convolves
with that upper bound by maximization at a fixed sum. Evenness
allows one half of the output grid to be reflected. The grid
numerators with denominator $987009\cdot10^6 M$ are

| Nodes | Grid numerator | Excess above $s-1$ below, including rounding |
|---:|---:|---:|
| 2 | 130149735490576578 | $.006303$ |
| 3 | 259680735666991052 | $.007688$ |
| 4 | 389092166641971258 | $.008149$ |
| 5 | 518485372903561822 | $.008469$ |

The rounding cost is $s\pi^2\sum_j4^jw_j/(2M^2)$. The certificate
checks all these bounds and the four thresholds by rational
arithmetic.

## 5. Extracting a common set of exceptions

Any family of tests with distinct $b$ values has, after the
fixed thinning in Section 2, paths of at most five nodes.
If a sufficiently large such family violated (1), its thinned
subfamily would have mean at least $.882184$, contradicting (7)–(8)
and Section 3. Thus all violating tests have boundedly many
distinct $b$ values.

For $.861791$, a path with at least four nodes must include
arrows from three distinct initial nodes in succession. The
corresponding three labels in $\{0,h,G,h+G\}$ include two
differing by $h$ and two differing by $G$. Their positions
along the path differ by one or two steps. Consequently both
$h+u b$ and $G+v b$ are constant across the thinned family
for some $u,v\in\{-2,-1,1,2\}$. In the vector space of columns modulo constant columns,
write $B_0$ for the nonzero class of $b$. Up to translation
the four initial classes are the multiset
$$
              0,\ |u|B_0,\ |v|B_0,\ (|u|+|v|)B_0 .
$$
Consecutive positions on a path differ by $B_0$. The choice
$(2,2)$ therefore gives no path with four nodes. The choice
$(1,1)$ gives at most four nodes, since there are just three
distinct initial classes. The choices $(2,1),(1,2)$ permit five.

Take a maximal family of violations of the threshold $.861791$
with distinct $b$ values and distinct ordered pairs within
each of the columns $(h+ub,G+vb)$ just listed, including both
possible signs for each coefficient. If this family is large,
thin as in Section 2. A path with four or more nodes would force
one pair column to be constant. Thus the bound $C_3$ suffices,
contradicting the choice of family. Repeat for $.872572$ omitting
$(1,1)$ and using $C_4$. Every violation repeats a $b$ value
or an ordered pair from its maximal family, so add the boundedly
many $b$ values to $\mathcal B$ and the pair coordinates to
$\mathcal C$. With $h$ prescribed,
the first equality in (1a) gives only boundedly many $b$.
With $G$ prescribed use the second. This proves (2).

For $.849472$, take a maximal family of violations with distinct
values within each of the columns $b,b-h,b+h$ and the six
columns in (1b). After thinning, no node can contain both
an initial and a terminal position. Indeed such a coincidence
would make one of the required columns constant. Every path
therefore has two nodes and the improved $C_2$ applies.
Hence the maximal family is bounded. Add the values from
the first three columns to $\mathcal B$ and the others to
$\mathcal C$. This proves all assertions simultaneously.

## 6. Simultaneous dyadic depths

Keep $B=\ln m$ in this section only. For fixed $A>0$, let
$0\le u\le A\sqrt B$ be integral. Use all the tests of Section 1
with the same arbitrary period choices, replacing $k$ by
$2^u k$. Put
$$
  p_u=\exp\left(-\frac2{\ln2}
        \left(\frac14+\frac{u\ln2}{\sqrt B}\right)^2\right).
$$
For each fixed $\varepsilon>0$ we obtain the **same conclusions**
with the following threshold substitutions.
$$
 \begin{array}{c|c}
  .849472 & (1+p_u^2)/2+.006303 p_u(1-p_u)+\varepsilon\\
  .861791 & 1-(1-.007688)(1-p_u^3)/3+\varepsilon\\
  .872572 & 1-(1-.008149)(1-p_u^4)/4+\varepsilon\\
  .882184 & 1-(1-.008469)(1-p_u^5)/5+\varepsilon
 \end{array}
$$
The bounded exceptional lists are now common to every $u$,
as well as the original parameters, with sizes allowed to
depend also on $A,\varepsilon$. In particular the original
numerical thresholds of Section 1 hold without change for
the whole band, by the strict numerical margins at $u=0$.
For $u\ge .45\sqrt B$ the first threshold in the table is
below $.60$ for $\varepsilon$ sufficiently small.

The same lists work, allowing an arbitrarily small further
tolerance, for ordinary harmonic $k$ with remote length $L-u$
and reference length $m$. Indeed shifting the base by $u$
gives exactly
$$
        2^u D_L(t)\equiv D_{L-u}(t+u)\pmod1
$$
and similarly for $m$. The mean absolute cost of changing
$m-u$ back to $m$ is $O(2^u/(m\ln m))=o(1)$ by the
[bound on $V$](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and counting divisibilities on $I$. More explicitly, at each
slot of size $O(X)$ the average of $V$ over a consecutive
interval of length $T'$ is
$O(X/(m\ln m)+X\ln m/T')$, by summing $1/p^2+1/(pT')$
over $m/10<p\le4X$. The translation of the interval costs
$O(u/T)$ and preserves the allowed modulus and degree.

For the proof first allow one prescribed $u=u(X)$ common to
all tests. The coupling (5) holds with $p_u$ in place of $p$.
In the [omitted-prime calculation](paired-poisson.md#1-statements)
every nonzero frequency at a distinct endpoint of a fixed
joint character is $2^u k$ times a fixed nonzero integer.
The calculation is uniform in this range and changing this
fixed factor changes the exponent by $O_{A,k}(1/\sqrt B)$
for a fixed character. The single raw list contributes
one quarter of the four-site exponent as before. The $m$
endpoint in the ratio can be replaced by infinity in mean
by the preceding estimate on the active interval of length
$\ge X^{.94}$, using the geometric tail after $m$ further
slots. All new errors in continuous tests are $o(1)$, also
seen by passing to a subsequence on which $p_u$ converges.
The sixteen entering-slot estimates follow from the next
argument. Thus (8) applies with $p_u$. For $s=2$ the improved
bound with $L'=2$ dominates those with $L'=4,8$, since
$L' p_u^2(p_u^{-2/L'}-1)$ decreases with $L'$.
The thresholds for increasing $s$ are ordered because
$(1-z^s)/s$ decreases with $s$ for $0\le z\le1$.

To make this simultaneous, compare the tests at $u$ and $u+v$
where $0\le v\le\eta\sqrt B+16$ and $0<\eta<1$.
Translate by $v$ and use the doubling identity. At each of
the $O(v)$ entering sites the chance of any prime divisor in
$$
            (m/10,\ m\exp((A+4)\sqrt B)]
$$
is $O_A(1/\sqrt B)$ by prime counting on dyadic intervals.
On the complement the total angle error is $o(1)$ in mean
even after multiplication by $2^{u+v}|k|$. Indeed sum the
reciprocal squares above the band and the rounding costs
as before, with $X2^{-L}\ll m\exp(\sqrt B/4)$.
The proof works on the active intervals as well. Hence the
suprema at the two harmonics differ by
$O_{A,k}(\eta)+o(1)$ uniformly in all parameters. The same
bound holds for the proposed thresholds by continuity with
bounded derivative in $u/\sqrt B$. Apply the preceding proof
with tolerance $\varepsilon/2$ on a mesh of spacing
$\lfloor\eta\sqrt B\rfloor$, using $O_A(1/\eta)$ lists,
and choose $\eta$ sufficiently small. Their union proves
the claim.

## 7. What happens for one common displacement

There really is a difference between repeating $b$ and repeating
$b\pm h$. For any one common $b$ the entropy and doubling
information is compatible with the mean tending to **one**
simultaneously for all the corresponding gaps and strides.
This still holds with the genuine omitted values and only
one free doubling parameter.

To see it, multiply both $x(t),y(t)$ of Section 2 by
$e(2^t\beta)$. This leaves every omitted ratio unchanged and
respects the doubling recurrences. Put
$$
                      U(t)=\overline{x(t)}y(t+b).
$$
Its change from $U(t)^2$ to $U(t+1)$ tends to zero in mean
absolute value on $[2X,3X]$ by the entering-slot calculation.
One can choose $\beta$ so that
$$
                 U(t)e(2^t(2^b-1)\beta)=1+o(1)
$$
in mean absolute error on that whole interval. Indeed write
$e(\theta_t)=\overline{U(t)}$. Starting with the last angle
choose exact halving preimages backwards, always nearest to
$\theta_t$. The distance to the target is bounded by half
the next distance plus $\|2\theta_t-\theta_{t+1}\|/2$.
Summation gives mean distance $o(1)$. The first chosen angle
can be realized by $2^{2X}(2^b-1)\beta$ modulo one. Every
test with this displacement consists of the four translated
factors $U(t+i h+\gamma)$ with signs, so the full-interval
conclusion follows uniformly. This is a relaxation of the
actual full series.

A common $b$ can occur at $\gg m/\ln m$ auxiliary primes
for a single strict pair. Choose that many admissible primes
in $[m^3,1.5m^3]$ with the implicit constant small, so their
product $P'$ is at most $X^{.5}$. The original exclusion of
divisors of $\prod_{|a|\le3m}(G+a)$ leaves enough primes
by the prime number theorem. Take $b/d_0$ to be a multiple of
$2P'$ in $[3.1Nm^3,3.9Nm^3]$. Then $r=b/(2qd_0)$ is a legal
integer row for every selected $q$ with $i=0$.
The bounded list of $b$ values thus addresses all other signed
coincidences while leaving this obstruction intact. No separation
from the rational prediction $p$ follows.
