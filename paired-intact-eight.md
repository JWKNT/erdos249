# Eight possible exceptions for simultaneous negative cosines

The [Fibonacci count](paired-intact-fibonacci.md) gives simultaneous
negative values at more than $.0035b$ sites of each successful
path, with at most 32 exceptional masks across all gaps and steps.
Here we prove a second bound. With the smaller target of **more
than $.00005b$ sites**, at most **eight masks** can be exceptional.
The empty mask may still be one of them.

The proof counts how much independent information survives when
different masks fail at different gaps. We first express the
entropy bound as a rank inequality on the full interval of
physical starts. Once each failure is marked with one failing
trial, a square of four differences shows that at most one gap
can occur on three or more marks. To rule out nine exceptions
we use the affine geometry of binary masks and divisibility
by the gap polynomials.

## 1. The trial and the conclusion

Use the original odd pairing and the legal gaps and steps of
[the disjoint trial](paired-disjoint.md#1-the-statistic). For
integer $X$ set
$$
 m=\lfloor\log_2 X\rfloor+1,\quad
 P=m/10,\quad \Pi=\prod_{p\le P}p,\quad
 N=\lfloor X^{.8}\rfloor,\quad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor .
$$
The gap $G=3g$ satisfies $G\le .075X$, $G\ge m^{1.08}$,
$4\mid g$ and $\operatorname{lcm}(1,\ldots,\lfloor
\sqrt{\ln\ln X}\rfloor)\mid g$. The physical step is
$h=2p_*\Pi$, where $p_*\in[m^3,2m^3]$ is prime and divides
no $G+j$ for $|j|\le3m$. The interval $I$ consists of all
$t=3n-3+j$ with $4\mid n$, $.852X\le n\le .878X$ and
$0\le j\le11$. These are consecutive integers.

Let $J=\lfloor c\sqrt m\rfloor$ for a sufficiently small
fixed $c>0$. A mask $S$ chooses any subset of the bands
$$
        (1,2^{J-1}],\qquad (2^{j-1},2^j]\quad(J\le j\le2J).
$$
Write $D_S$ for their union. Use the same mask at both lengths.
For $e(y)=\exp(2\pi\mathrm i y)$ and
$\Delta_u f(t)=f(t+u)-f(t)$ put
$$
\begin{aligned}
 V_S(a)&=\sum_{\substack{d\mid a,\ 1<d<a,\ d\notin D_S\\
                        (a/d,\Pi)=1}}\varphi(d),&
 Y_{S,k}(t)&=\sum_{j=1}^k2^{-j}V_S(t+j),\\
 A_k(t)&=e(\Delta_h\Delta_G Y_{S,k}(t)),&
 M(t)&=\frac1N\sum_{r=N}^{2N-1}A_L(t+2rh),\\
 R_i(t)&=A_m(t+ih),&
 P_i(t)&=\frac{M(t)\overline{R_i(t)}}{N^{-1}+|M(t)|},
                      \qquad i=0,1 .
\end{aligned}
$$

**Theorem.** There are $a,d>0$ and a fixed positive integer
$b$ such that the following holds at every sufficiently large
scale. Apart from at most eight masks, for **every** legal gap
and step there are at least $aX$ starts $t$ such that the path
$t+vh$, $0\le v<b$, lies in $I$ and has this property. For
every pair of unit complex numbers $\kappa_0,\kappa_1$ there
are more than $\delta b$ indices $v$ with
$$
          \Re(\kappa_i P_i(t+vh))\le-d\quad(i=0,1),
                \qquad \delta=.00005.                          \tag{1}
$$
Both inequalities must hold at the same index. The exceptional
set is common to all gaps and steps at the given scale.

In particular, take both rotations equal to one. Each site is
in at most $b$ paths, so at least $\delta aX$ distinct starts
$z$ satisfy
$$
         \max_{i=0,1}\Re(M(z)\overline{R_i(z)})
                   \le-d(N^{-1}+|M(z)|).
$$
The means here are the actual finite means on all $N$ rows at
frequency one. We also use the convergent complete columns
$Y_{S,\infty}$ and their edges $A_\infty$ in the proof.

## 2. A necessary rank inequality

Suppose nine distinct masks $S_s$ fail along a sequence with
$a,d\to0$. Mark each mask with one failing gap $G_s$ and step
$h_s$. Thus only $o(X)$ starts succeed in (1) in each marked
trial. The path length $b$ will be fixed large, followed by a
small grid error $\epsilon>0$, then a sufficiently small $c$
in the band definition. These choices all precede the scale
limit.

Use the integer interval $[2.55605X,2.63395X]$, dropping its
last point if needed to make its length $W$ even. Write $t_0$
for its left endpoint. Thus $W=.0779X+O(1)$ and
$G_s<.963W$ for large $X$. Let $v_s=(1,\mathbf1_{S_s})$
be the augmented mask vector. All ranks below are over
$\mathbb Q$, except where binary linear forms are used
explicitly.

For each trial choose a set $I_s\subset[0,W)$ of integer
positions, a union of at most two intervals, possibly empty.
For $x\in I_s$ form the vector and scalar polynomials
$$
         v_s z^x(1-z^{G_s}),\qquad z^x(1-z^{G_s}).             \tag{2}
$$
Let $\mathcal R$ and $\mathcal R_0$ be their respective ranks
over all the chosen rows. Positions refer to actual integer
exponents, with all coincidences identified.

**Rank inequality.** For $\mathcal R\ge W/200$, failure requires
$$
              \beta\mathcal R\le\mathcal R_0,
                        \qquad \beta=.305,                     \tag{3}
$$
eventually on the contrary sequence. This applies also to
choices of the intervals varying with the scale.

We prove (3) using the joint law and path estimate of
[the Fibonacci proof, §§3–5](paired-intact-fibonacci.md#3-the-conditional-law-on-this-set).
The transfer from a fixed number of columns to the full physical
ranks is given next.

### 2.1. Selecting independent rows

Take the greedy basis $B$ of the vector rows in (2), ordered
by trial and then by position. Its elements are indexed by
$(s,x)$. Translating all positions by $f$ translates the
basis, since multiplication by $z^f$ preserves independence.
When deleting a row, every other previously selected row stays
selected, so the basis changes by at most two elements in
symmetric difference. The same bound holds for insertion.
Passing through the common list of a set and its translate gives
$$
                   |B\triangle(B+f)|=O(|f|).
$$
Here the number of intervals and trials is bounded absolutely.

Put $H_s=2Nh_s=o(X)$. Retain just the members $(s,x)\in B$
with $(s,x+h_s)\in B$, writing $B_s'$ for their positions
in trial $s$. This loses $o(X)$ members, and each retained
set has symmetric difference $o(X)$ with each of its translates
by $h_s,H_s,2H_s$. The vector rows on the retained sets after
multiplication by $1-z^{h_s}$ are independent. They are
differences of members of $B$, triangular by least position
in each trial. The corresponding scalar rows with this extra
factor lie in the original scalar span of dimension
$\mathcal R_0$.

### 2.2. A bounded set of translates

Let $D_k$ consist of the distinct sums of the 27 generators
$h_s,H_s,G_s$ with integer coefficients in $[0,k)$. Some
positive integer $k$ bounded in terms of $\epsilon$ satisfies
$$
                   |D_{k+2}|\le(1+\epsilon^2)|D_k|,
$$
since otherwise iteration would contradict $|D_k|\le k^{27}$.
At most $\epsilon^2|D_k|$ members leave $D_k$ under any
one of $h_s,H_s,2H_s$ by injectivity into $D_{k+2}$.

For each integer $y$ let $E_{s,y}$ consist of the $x\in D_k$
with $y+x\in B_s'$. Let $F_{s,y}$ be those members missing
one of their successors at $h_s,H_s,2H_s$ in $E_{s,y}$. Then
$$
 \begin{aligned}
    \sum_{s,y}|E_{s,y}|&=(\mathcal R-o(X))|D_k|,\\
    \sum_{s,y}|F_{s,y}|&\le (3\epsilon^2\mathcal R+o(X))|D_k|.
 \end{aligned}
$$
The second estimate counts exits from $D_k$, then uses the
translation bounds on $B_s'$.

Let $r_y$ be the scalar rank on these bases, using both factors
$1-z^{G_s}$ and $1-z^{h_s}$. To sum it over $y$, let $T$
be the set of possible least exponents of nonzero polynomials
in the original scalar span. By elimination $|T|=\mathcal R_0$.
After multiplying by $z^y$, the scalar span on the chosen
bases is a subspace of that original span and has support in
$y+D_{k+2}$. Hence
$$
          r_y\le |T\cap(y+D_{k+2})|,\qquad
          \sum_y r_y\le\mathcal R_0|D_{k+2}|.
$$
Choose $y$ by averaging. Write $E_s=E_{s,y}$, $F_s=F_{s,y}$,
$n_s=|E_s|$ and $n=\sum_s n_s$. We can arrange $n>0$ and
$$
       \frac{r_y+\epsilon^{-1}\sum_s|F_s|}{n}
                \le\frac{\mathcal R_0}{\mathcal R}
                           +O(\epsilon)+o(1).                 \tag{4}
$$
We used $\mathcal R_0\le\mathcal R$ by projection onto the
constant coordinate and $\mathcal R\ge W/200$.

### 2.3. Conditional entropy on the chosen bases

Sample $t=t_0+y+u$ with $u$ uniform on the integers in
$[0,.00001X]$. Every $t+x$ for $x\in E_s$ is in $I$ with
fixed positive relative slack. At each base take the complete
unit $U_{s,x}=A_\infty(t+x)$, the finite unit $A_L(t+x)$
and the sum $NM(t+x)$ in that trial, compactifying the sum by
$z\mapsto z/(1+|z|)$. Take the union of the vertices
$x,x+h_s,x+G_s,x+h_s+G_s$ across all trials and bases,
identifying equal positions. At every vertex $v$ include
the raw complete units for every mask and the raw omission
$$
      Q_{s,v}=e(Y_{S_s,\infty}(t+v)),\qquad
      O_v=e\big((Y_{\varnothing,L}-Y_{\varnothing,\infty})
                    (t+v)\big).
$$

Take a joint weak limit including all ordinary time shifts of
$t$, after fixing the finite incidences on a subsequence.
In the stationary law the complete, finite and omitted units
square at each ordinary advance. As in
[the Fibonacci proof §3](paired-intact-fibonacci.md#3-the-conditional-law-on-this-set),
the distinct raw omissions are independent, with common law
$\rho^{1/4}\delta_1+(1-\rho^{1/4})\mathrm{Haar}$ for
$\rho=\exp(-1/(8\ln2))$. Condition on $O_v\ne1$ at all
vertices, an invariant event of positive probability. The $O_v$
are then independent Haar units. The ratio of the finite edge
to the complete edge is the four-corner multiplicative
difference of $O$.
The deleted part of the omitted turn is uniformly
$O(2^{4J-L})=o(1)$. All vertices are multiples of the product
of primes through $\sqrt{\ln\ln X}$, which eventually exceeds
$(\ln m)^4$, and all $t+v\asymp X$. Thus the
[nearby-offset law](paired-intact-nearby.md#1-conditional-haar-law)
and its [joint omission version](paired-intact-nearby.md#6-extra-omissions)
apply to the complete raw ratios from any affinely independent
list of masks.

We use entropy rates in bits per ordinary advance, with
conditioning on entire trajectories. For each separate trial,
$$
 \mathsf h(U_s\mid O)\le
       \lambda n_s+O\big(b|F_s|+n_s\log_2(b+2)/b\big),
 \qquad
 \lambda=\log_2\mu-\delta\log_2 q,\qquad
 \mu=\frac{1+q+\sqrt{(1-q)^2+4}}2 .                         \tag{5}
$$
Here $q=.0003$ and $\lambda<.695$. For exact checks,
$u_*=1.61812$ satisfies $(u_*-1)(u_*-q)>1$ and
$u_*^{20000}<2^{13900}q$.

We detail how [the weighted count](paired-intact-fibonacci.md#5-the-weighted-fibonacci-bound)
gives (5) on these possibly different base sets. In each
trial divide the maximal $h_s$-runs of $E_s\setminus F_s$
into paths of $b$ sites. There are at most $|F_s|$ runs since
each has a distinct next member in $F_s$. Ignoring incomplete
paths and $F_s$ loses at most $b|F_s|$ sites. The three
successors required by the sliding identity are present on
all selected paths. There are only boundedly many such paths,
and each sees $o(1)$ probability of success. Thus in the
limit each admits the two rotations of the failed-path
constraint, at every ordinary time, with at most $\delta b$
violations. The length-$m$ references may be replaced by
the complete ones by the uniform tail bound. In particular,
with $B_x=NM(t+x)$, there are rotations such that
$$
      \max_{i=0,1}\Re(\kappa_i B_x\overline{U_{s,x+ih_s}})\ge0
$$
except at those violations, using the direction of $B_x$ at
infinity. This follows by compactness of the rotations and
the finite choice of exceptional sites, after normalizing
$B_x$ by $1+|B_x|$.

In the notation of
[the Fibonacci proof §§4–5](paired-intact-fibonacci.md#4-what-a-failing-path-permits),
let $A$ be the finite array in this trial, $W'=A/U_s$, $p$
the path count and $Z$ the number of zero sums on those paths.
The least active corner gives $\mathsf h(W')=n_s$. On each
finite parity line of a path, sliding gives
$$
          B_{x+2h_s}-B_x=A_{x+2H_s}-A_{x+H_s}.
$$
Consecutive zeros impose relations of distinct least terms
on $A$, giving $\mathsf h(A)\le n_s-\mathbb E Z+2p$.
The weighted sign count there bounds $\mathsf h(W'\mid A)$
by $\lambda n_s+(\log_2\mu)\mathbb E Z+
O(b|F_s|+p\log_2(b+2))$. It counts only an algebraically
independent subset of $W'$ over $A$ and needs no independence
across trials. Combining these bounds gives (5) since
$$
 \mathsf h(U_s\mid O)\le\mathsf h(A\mid W')
      =\mathsf h(A)+\mathsf h(W'\mid A)-n_s,
       \qquad \log_2\mu<1.
$$

A joint lower bound goes in the other direction. We have
$$
                n-r_y\le\sum_s\mathsf h(U_s\mid O).            \tag{6}
$$
Indeed, the $n$ vector rows with both difference factors are
independent by §2.1. Eliminating their scalar first coordinates
leaves $n-r_y$ independent combinations. Choose a basis of the
augmented mask vectors, say $v_1,\ldots,v_j$ after reordering.
At each vertex the remaining vector belongs to the span of
$v_i-v_1$, $2\le i\le j$, since its first coordinate is zero.
Use rational coefficients and clear all denominators. The
corresponding products of complete edges are integer products
of the raw ratios $Q_{i,v}/Q_{1,v}$ for these basis masks. This follows exactly
from linearity in the deleted band indicators. All coefficients
can be fixed on a subsequence, since there are only finitely
many incidence patterns and at most $2^9$ distinct types of
mask columns. Repeating a column does not affect any relation.

The raw ratios at the vertices are independent Haar units
independent of $O$, by the joint law above. The $n-r_y$
products have the same property, since a nonzero Fourier test
yields a nonzero coefficient array on the raw ratios. Time-zero
independence suffices for independence of trajectories by
stationarity and squaring from the earliest queried time. Thus
the products have conditional rate $n-r_y$. As functions of
the complete arrays they give (6).

If (3) failed infinitely often, take this subsequence for the
argument. Equations (4)–(6) would give
$$
          1-\lambda\le\beta+
              O\big(b\epsilon+\log_2(b+2)/b\big).
$$
Since $1-\lambda>\beta$, choose $b$ sufficiently large, then
$\epsilon$ sufficiently small, to make this impossible. The
resulting bounds on the column counts precede the choice of the
band parameter $c$. This proves (3).

## 3. Computing ranks from the gaps

Here are the rank calculations used below. In a decomposition
of the mask vector space we can first count rows in a subspace,
then add any lower bound on the rank in the quotient. Vectors
projecting to nonzero multiples of a single vector contribute
their scalar rank there. At a common gap with identical position
sets we may freely change basis in the span of its mask vectors.

### 3.1. A common right endpoint

For an integer $0\le u\le W$ use a cap $u$, meaning that trial
$s$ receives the initial interval of width
$$
             w_s=W-(G_s-u)_+ .
$$
Thus the right endpoints of its edges lie below $W+u$.
For any nonempty subfamily let $A,g,d$ be the maximum,
minimum and gcd of its gaps and put $V=W+\min(A,u)$.
Its scalar rank is at most $V-d$, since all rows are divisible
by $1-z^d$ and have degree below $V$. The following cases
will suffice.

* The rank is exactly $V-d$ if $A+g\le V$, in particular
  if $g\le u$ or all widths are full.
* For two distinct gaps $A>b$ the exact rank is
  $V-A+\min(V-b,A-\gcd(A,b))$.

For a proof, identify $z^x$ with the coordinate at vertex
$x\in[0,V)$. Each row is an edge difference. Contracting
connected components amounts to taking the quotient by the
span of their edge differences. All links of gap $A$ are
present, giving rank $V-A$ and leaving the residues modulo
$A$. For gap $b<A$ the available links on these residues are
$x\to x+b$ for $0\le x<K=\min(A,V-b)$, since $W\ge A$.
The translation has $d_b=\gcd(A,b)$ cycles. Exactly
$(K-A+d_b)_+$ full cycles occur, as each is a residue class
modulo $d_b$. Thus these links have rank
$\min(K,A-d_b)$, proving the two-gap formula. If $A+g\le V$,
all residue starts are available for $g$, leaving just the
classes modulo $\gcd(A,g)$. Every other gap has at least
$V-A\ge g$ starts, enough to contract to the joint gcd. The
single-gap formula also follows directly from the first
contraction.

### 3.2. One dependence among mask vectors

A circuit means a minimally dependent set of augmented mask
vectors. Suppose a basis and one further vector have a unique
circuit $C$. For any dependence of the polynomial rows, write
$P_s=\sum_x a_{s,x}z^x$ for the coefficients of trial $s$.
The polynomials $(1-z^{G_s})P_s$ are coefficientwise
proportional to the unique dependence of the mask vectors.
The common polynomial is therefore divisible by
$$
                \operatorname{lcm}_{s\in C}(1-z^{G_s}).
$$
If nonzero its degree minus its least exponent is at least
the degree of this lcm, since the lcm has nonzero constant
term. In particular two gaps $A>g$ in $C$ give lcm degree at
least $A+g-\gcd(A,g)$ by counting their common roots.
Using the trial at $g$ as the extra vector, its first
$A-\gcd(A,g)$ rows are independent of the basis rows,
provided those positions are available. Indeed any nonzero
polynomial from those rows would have smaller degree than
the lcm. This remains true when basis widths are shortened.

### 3.3. Several independent projections

Choose a basis of mask vectors. Mark some of its coordinates
whose gaps $A_s$ are at least $F$. Suppose additional vectors
at gaps $g_i<F$ project independently onto these marked
coordinates, with coefficient matrix $(c_{si})$. Beyond the
chosen basis rows we can simultaneously add rows for each
additional vector at all available positions in
$$
              \begin{cases}
              [0,F-g_i) & g_i\le F/2,\\
              [F-g_i,F) & g_i>F/2 .
              \end{cases}                                    \tag{7}
$$
Indeed any dependence gives on each marked coordinate
$$
        \sum_i c_{si}(1-z^{g_i})P_i=0\pmod{1-z^{A_s}}.
$$
For $g_i>F/2$ replace $g_i$ in the factor by $g_i-A_s$.
All terms now have exponents in $[F-A_s,F)$, so the
congruence is an identity of Laurent polynomials. This new
matrix has full column rank over $\mathbb Q(z)$. Divide
the columns with $g_i\le F/2$ by $1-z^{g_i}$ and let
$z\to+\infty$, recovering $(c_{si})$. Thus each $P_i=0$
and the remaining basis rows are independent.

With full widths, each addition gains at least $F/2$ in
rank. If the marked gaps all equal $F$ one can instead gain
$F-\gcd(F,g_i)$ separately for each $i$. Use a left inverse
of $(c_{si})$ in the original congruences to see that
$1-z^F$ divides each $(1-z^{g_i})P_i$, and take the initial
$F-\gcd(F,g_i)$ positions.

In particular let $H$ be the span of the vectors at gaps
at least $F$, and $B$ the span of those at smaller gaps.
With full widths and $k=\dim(H+B)$,
$$
                \mathcal R\ge kW+\dim(H\cap B)F/2 .           \tag{8}
$$
Choose a basis of $H$, complete to a basis of $H+B$ with
lower vectors and then extend those lower vectors to a basis
of $B$. The new vectors have independent projections onto
the $H$ coordinates. These proofs apply unchanged to vector
spaces obtained by projection or by taking combinations at
one common gap.

### 3.4. Units for the rest of the proof

Henceforth divide all gaps, widths and polynomial ranks by $W$,
writing $R=\mathcal R/W$ and $R_0=\mathcal R_0/W$. A gcd of
normalized gaps means the integer gcd divided by the same
normalizing factor. The dimensions of mask spans are unchanged.
We have the bounds
$$
   G_s/W<.963,\qquad \beta R\le R_0\le1+u
                     \quad\text{at normalized cap }u.         \tag{9}
$$
All caps used below are gaps, full width, or $1/2$, with
$W$ even. There is no rounding loss. Every application of
(3) has $R\ge1/200$. Lowercase $c$ from here on denotes
a local cap or gap ratio, independent of the fixed constant
in the definition of the bands.

For $0\le u\le.963$, a contradiction to (9) follows as soon
as we can show either of the bounds
$$
               R\ge 5+2.5u-.963
         \quad\text{or}\quad R\ge 3.5555+3u .                \tag{10}
$$
Indeed either right side times $.305$ exceeds $1+u$ by at
least $.0025725$, the minimum occurring at $u=.963$.

## 4. Reduction to rank five

The mask rank is the dimension of the span of the $v_s$.
A rank-$j$ subspace contains at most $2^{j-1}$ distinct
augmented binary points. On the affine span before augmentation
one can choose $j-1$ coordinate projections giving an injective
map, by choosing independent rows of a basis matrix for the
direction space. Also any three distinct binary points are
affinely independent.

The nine masks therefore have rank at least five. They have
rank at most six by (9), since seven independent masks give
$R\ge7$ at full widths. At a single gap, even rank four
is impossible since $R_0=1$ and $4\beta>1$. Thus each gap
has at most four masks.

Suppose the rank is six. There must be a circuit involving
more than one gap. Otherwise the gap groups are in direct sum,
by taking the union of bases within the groups. Each has rank
$j\le3$ and size $\le2^{j-1}\le4j/3$, allowing at most eight
masks in total.

Choose such a circuit whose largest gap $M$ is maximal.
The groups above $M$ are direct summands by the same basis
argument. Their total rank is at most two. Indeed the remaining
rank is at least three because of the circuit, and two rank-three
summands allow at most eight masks. Extend the circuit minus one
vector of smaller gap to a basis of six. At cap $M$ at most two
basis widths are shortened, and §3.2 adds at least $M/2$ from
the omitted vector. Hence
$$
         R\ge6-2(.963-M)+M/2>5+2.5M-.963 ,
$$
contradicting (10). The rank is five.

## 5. Only one gap can carry three or more masks

Suppose two distinct gaps $A,B$ each carry at least three
masks. Their spans $U_A,U_B$ have dimension three. They
cannot coincide since six binary points do not fit in rank
three. Thus $t=\dim(U_A\cap U_B)\le2$.

For this paragraph use integer lengths before normalization.
For every $x\in J_0=[0,\lfloor .01W\rfloor)$ use the square
with vertices $x,x+A,x+B,x+A+B$. Take all trial edges of gap
$A$ starting at $J_0\cup(J_0+B)$ and of gap $B$ starting at
$J_0\cup(J_0+A)$. All the starts are in $[0,W)$.

Write $e_A,e_B$ for the numbers of distinct edges of the two
gaps and $l=e_A+e_B$. The scalar ranks within the two gaps
are $e_A,e_B$ by their least terms. Their combined scalar
rank $q$ satisfies
$$
                  q\le l-|J_0|\le3l/4.
$$
In fact the square identities are independent by the least
$B$-edge start in a nontrivial combination, and $l\le4|J_0|$.
This holds even if the squares overlap. Decompose the vector
spaces into their common part and disjoint complements. Since
all vectors at a gap use the same edge set,
$$
        \mathcal R=tq+(3-t)l\ge2q+l\ge(10/3)q.
$$
As $q\ge|J_0|$, this contradicts (3) with $\mathcal R_0=q$.

## 6. No eight masks lie in a rank-four space

Suppose eight masks lie in a rank-four space, with the ninth
outside. Projecting to three mask coordinates realizes the
eight as the full binary cube. This projection is an affine
isomorphism on the affine span. Color each vertex by its gap.

### 6.1. A partition of the cube

We claim one can partition the cube into two complementary
affine planes, each of four points with at least three colors,
so the two largest gaps counted with multiplicity occur on
opposite sides. Use the six cuts by nonzero linear forms
of weight one or two over $\mathbb F_2$. Each side is a real
affine plane in the cube, given by fixing a coordinate or
requiring two coordinates to agree or disagree.

Every four coplanar vertices form one of these sides. Indeed
projection to two independent coordinates realizes the four
as a square. The third coordinate is a binary-valued affine
function there, hence is constant or a coordinate or its
complement, as seen by checking the opposite-corner sums.

If a color occurs four times, it fills a plane by the rank
bound of §4. Every other color occurs at most twice by §5.
Pair up the four vertices on the other plane into unlike
colors. If the two largest gaps both occur on that plane,
choose a pairing separating their vertices. Of the two
pairings separating the specified vertices, at least one
works, since otherwise some vertex would have two others
of its color. The pairing is given by a nonconstant binary
affine form on that plane, since these realize all three
partitions into pairs. Of its two extensions up to an additive
constant at least one has weight one or two. This splits
the first color two and two as well. Thus the claim also
holds when one or both largest gaps are that color.

Otherwise fix two vertices of largest gaps, breaking ties
arbitrarily. At least three of the six cuts separate them,
since four of the seven nonzero forms do. Call a cut bad if
one side has fewer than three colors. Three separating cuts
cannot all vanish on the same nonzero binary direction.
Imposing value zero there and value one on the difference of
the fixed vertices leaves at most two forms.

* If every color occurs at most twice, a bad side consists
  of two monochromatic pairs with the same binary difference.
  There are at most four monochromatic pairs. Unless at
  least three share one difference, there are at most two
  ways to choose two pairs with equal difference, each
  specifying at most one cut. Otherwise all bad cuts vanish
  on the common difference.
* If one color occurs three times, at most one cut keeps
  the triple together. A bad split must place two vertices
  of the triple and a monochromatic pair of another color on
  the same side. The pair prescribes which two vertices of
  the triple occur there, since the four vertices sum to zero
  over $\mathbb F_2$ and the three differences from the triple
  are distinct. Thus three bad cuts would require two other
  monochromatic pairs, both giving bad splits. Their differences
  must agree. Indeed if their differences were $a+b,a+c$ for
  the triple $a,b,c$, the eighth vertex would have to be $a$,
  since the eight vertices sum to zero. All bad cuts then
  vanish on that common difference, including the cut keeping
  the triple together.

In either case some separating cut is good.

### 6.2. Rank on the two planes

Let $A\ge B$ be the two plane maxima and $C$ the outside
gap. Within the cube only one vertex can be strictly above
$B$. For a plane
of maximum $M$ write
$$
       d_M=\gcd(\text{all four gaps}),\qquad
       e_M=\min_g\gcd(M,g)
$$
over its four gaps. The subscripts distinguish the planes
even when $A=B$. Since each has at least two distinct smaller
gaps, $e_M\le M/3$.

Take cap $B$. Either plane, counted first, contributes
at least $3+B-e_M$. Indeed its four vertices form a circuit.
Use a basis including a largest gap and omitting a gap $g$
attaining the minimum gcd. The basis contributes
$3-(M-B)$ and §3.2 adds $M-e_M$ from the omitted vertex.
Modulo the span of this plane, the other four vertices all
project to nonzero multiples of one vector. By §3.1 their
scalar rank is $1+B-d_{M'}$ for the other maximum $M'$.
The ninth mask adds $1-(C-B)_+$ independently. Using both
orders and (9) therefore gives
$$
   \min(e_A+d_B,d_A+e_B)
        \ge 5-1/\beta-(1/\beta-2)B-(C-B)_+
        >.487>.963/2.                                        \tag{11}
$$
For the last bound first put $C=.963$, then $B=.963$,
since $1/\beta>3$.

Each plane now has $d_M>.963/6$. Hence $M/d_M$ is $3,4$
or $5$, since there are at least three distinct gaps. Each
possibility is a prime power, so $e_M=d_M$. Indeed after
dividing all four gaps by $d_M$, at least one is coprime to
the prime dividing $M/d_M$. By (11) some plane has
$M/d_M=3$. It has the gaps $M,M/3,2M/3$, possibly with
repeats. Use that plane first. The lcm degree in §3.2
is at least $4M/3$ from $M$ and $2M/3$. Leaving out a
vertex of gap $M/3$, we can therefore add its first $M$
rows in normalized units. This gives $3+B$ on that plane
with no $e_M$ loss. Now the other plane's $d$ alone would
have to exceed $.487$, contradicting $d\le.963/3$.

We have proved that every eight of the nine vectors span
rank five. It remains to consider the three possibilities for
the largest gaps. Section 7 treats three or more tied for
first, §8 treats two masks strictly above the rest, and §9
treats a single largest gap followed by a tie for second.
The two cases left by §§8–9 share a common geometry handled
in §10.

## 7. At least three masks tied for largest gap

Write $F$ for the largest gap, $t=3$ or $4$ for its
multiplicity, $H$ for the span of these highest vectors
and $B$ for the span of the lower ones. We have
$\dim H=3$ and $\dim B\ge4$ since there are at least
five lower masks. If $\dim B=5$, (8) gives $R\ge5+1.5F$
at full widths. This violates (10) at cap $F$ because
$F<.963$. Thus $\dim B=4$ and $D=B\cap H$ has dimension
two. It contains at most $4-t$ lower masks since $H$ has
rank three.

For a lower pair $p,q$ write $P'=\langle p,q\rangle$.
Call the pair usable if two other lower vectors complete
both $D$ and $P'$ to bases of $B$. Taking the two completing
vectors together with a basis of $H$ gives a basis of
the whole space. The projections of $p,q$ on its $H$
coordinates are independent. Therefore §3.3 with equal
marked gaps gives, for $k_i=F/\gcd(F,g_i)$ at lower gap $g_i$,
$$
                 R\ge 5+F(2-1/k_p-1/k_q).                    \tag{12}
$$

At most one pair is unusable. To see this, map the lower
vectors outside $D\cup P'$ to directions in the planes
$B/D$ and $B/P'$.
There are at least three such vectors. If no two differ
in both directions, one direction is common throughout
in one quotient. Indeed two distinct first directions
force a common second direction to which every third point
must also conform. If the direction modulo $P'$ were
constant, all lower points would be in the union of $D$
and a rank-three space, allowing only $4-t+4$ of them.
Thus an unusable pair leaves all the other lower points
in a rank-three space $J$ containing $D$. Then $H+J$
has rank four and contains the other seven masks.
Two different unusable pairs would give the same $J$,
since distinct such spaces intersect in $D$ but would
share at least $9-t-4>4-t$ lower masks. This would put
at least eight masks in $H+J$, excluded by §6.

Take a lower point of largest denominator $k$ and a usable
partner among the next two largest denominators, say of
denominator $j$. Since §5 allows at most two masks of
gap $F/2$, we have $j\ge3$. If $1/k+1/j\le1/2$, (12)
gives the same impossible $5+1.5F$. Otherwise $j=3$,
$k\in\{3,4,5\}$ and at most one other denominator exceeds
three. The following bounds use (12) and the joint gcd
of all gaps, which is $F$ divided by the lcm of the lower
denominators.

| $k$ | Lower bound on $R$ | Upper bound on $R_0$ |
|---|---|---|
| 3 | $5+4F/3$ | $1+5F/6$ |
| 4 | $5+17F/12$ | $1+11F/12$ |
| 5 | $5+22F/15$ | $1+59F/60$ |

In each row $.305$ times the lower bound exceeds the upper
bound even at $F=.963$, the worst endpoint. This rules out
three or more masks at the largest gap.

## 8. Two highest masks strictly above the other seven

Let the two highest gaps be $A\ge B$, with all seven others
strictly below $B$. Write $L$ for the lower span.

### 8.1. Lower rank five

Start with the two highest vectors. Add lower vectors in
increasing gap order whenever they increase rank, until a
basis is obtained. Let $u,v,w$ be the three added vectors
in order, $c_0$ the gap of $w$, $H$ the span of the highest
pair with $u,v$, and $T=\langle u,v,w\rangle$.

We can ensure that some lower vector of gap at least $c_0$
lies outside $T$. Indeed by §6 at least two vectors lie
outside $H$, all lower and of gap at least $c_0$. If all
lower vectors of gap at least $c_0$ belong to $T$, exactly
two lie outside $H$ since $T$ already contains $u,v$ and
allows at most four masks. Write those two as $w,w'$.
The five lower vectors in $H$ then all have gap at most
$c_0$, and they span $H$.

Take the unique scalar $a$ with $w'-aw\in H$. Replace $u,v$
by two of the five lower vectors still completing the highest
pair to a basis of $H$ and satisfying
$w'-aw\notin\langle u,v\rangle$. Such a pair exists. Modulo
the highest pair all five have nonzero image, by independence
of every triple, and these images span a plane. Thus two
eligible pairs share a vector, by choosing two different
directions and pairing a third vector with one of them.
Their spans intersect only in the line through the shared
vector. This line cannot contain $w'-aw$, again by independence
of every triple. For the new $T$ we have $w'\notin T$, as
claimed.

Use cap $c=\max(.5,c_0)$. The three chosen lower vectors
have full width. The two highest have widths $1+c-A,1+c-B$,
since $B>.5$ by (9) applied to five independent lower
vectors. Select two lower vectors projecting independently
modulo $T$, one having gap at least $c_0$. This is possible
by the claim and $\dim L=5$. For a selected gap $g$,
(7) with $F=B$ adds at least
$$
               \min\big(\max(g,B-g),1+c-B\big).
$$
Indeed intersect the interval in (7) with the available
width $\min(1,1+c-g)$. The first case of (7) needs no
trimming and the second gives the stated minimum.
Each addition contributes at least $B/2$, since
$1+c\ge1.5>1.5B$. If $c>.5$, one adds at least $c$.

For $c=.5$ this gives $R\ge5+2c-A\ge5.037$, contradicting
$.305R\le1.5$. For $c>.5$ it gives
$R\ge5+3c-A-B/2\ge3.5555+3c$, contrary to (10).

### 8.2. Lower rank four

Both highest vectors are outside $L$ by §6. If $A>B$ use
cap $C$, the largest lower gap. The lower vectors at $C$
and the remaining lower vectors have spans meeting in
positive dimension. Otherwise their ranks would sum to
four, allowing at most $4+1=5$ masks. Both groups are
nonempty by §4. Hence (8) gives at least $4+C/2$ from $L$.
Modulo $L$ the two highest vectors add scalar rank at least
$$
          1+C-A+\min(B,1+C-B)\ge1+2C-A
$$
by §3.1, since $\gcd(A,B)\le A-B$. This violates (10).
Thus the only remaining possibility here is $A=B$, with
seven lower points of rank four.

## 9. A single largest gap and a tie for second

Write $T$ for the largest gap, $v$ for its vector, and $F<T$
for the gap shared by two to four masks in second place.
Let $H$ be the span at $F$ and $B$ the span below $F$.
By §6 the eight masks other than $v$ span rank five, so
$H+B$ has rank five. Use cap $F$. We show that apart from
one case
$$
                        R\ge5+2.5F-T,
$$
which contradicts (10).

* If $\dim(B\cap(H+\mathbb Qv))\ge3$, apply (8) at the
  split $F$ with full widths, then lose at most $T-F$ by
  trimming the largest trial.
* Suppose $v\in H$. The line of $v$ carries both $T$ and
  $F$, by taking combinations in the group at $F$. It
  contributes $1+F-\gcd(F,T)\ge1+2F-T$ by §3.1. Modulo
  this line the images of $B,H$ span rank four and have
  intersection of dimension at least one. Indeed $H$ has
  dimension three by independence of triples, and $B$ has
  dimension at least four since at most three of the masks
  at $F$ can fit alongside $v$ in $H$. Thus (8) in the
  quotient gives at least $4+F/2$.
* Suppose $v\notin B$. Inside $B$ count the lower vectors
  and the directions $H\cap B$ at gap $F$. In the quotient
  count the remaining directions from $H$ and the nonzero
  image of $v$. If $r=\dim B$, the intersection $H\cap B$
  has dimension at least one. For $r\ge4$ this follows from
  $\dim H\ge2$, and for $r=3$ there are four masks in each
  group so $\dim H=3$. Formula (8) gives $r+F/2$ inside.
  Modulo $B$ the image of $H$ has dimension $5-r$ and
  contains the image of $v$, so §3.1 gives at least
  $5-r+F-\gcd(F,T)\ge5-r+2F-T$.

It remains that $v\in B$, $v\notin H$ and
$\dim(B\cap(H+\mathbb Qv))\le2$. Since the five or more
points in $B$ including $v$ require rank at least four, this
forces $\dim B=4$ and $\dim H=2$. Thus exactly two masks
have gap $F$. Both are outside $B$ by §6.

## 10. Seven vertices of a cube and two masks outside

Both remaining cases have the same form. Seven vectors span
a rank-four space $H$. The other two lie outside $H$ and have
the same gap $F$. Six gaps in $H$ are strictly below $F$, and
the seventh is either strictly below or strictly above it.
Write $P'$ for the line where $H$ meets the span of the two
outside vectors. This line carries rows at gap $F$ and contains
none of the seven vectors, by independence of triples.

### 10.1. Two suitable planes

Project the seven points onto three mask coordinates preserving
rank, and complement coordinates to put the missing cube vertex
at $000$. Consider the six four-point planes given by $x_i=1$
or $x_i+x_j=1$, $i<j$. Call a plane active if its augmented
span does not contain $P'$.

At least three are active. In fact their corresponding linear
forms span the binary dual space. Otherwise let a nonzero binary
triple $r$ be annihilated by all active forms. For a generator
$(p_0,p_1,p_2,p_3)$ of the projected line, inactivity of the
coordinate form at $r_i=1$ gives $p_i=p_0$. For any $j$ with
$r_j=0$ the sum form on $i,j$ must also be inactive, giving
$p_j=0$. This makes the line that of $(1,r)$, impossible
since $r$ is one of the seven points.

Call a plane suitable if its four gaps include at least two
distinct values, the three exterior gaps among the seven
also include at least two distinct values, and the smallest
exterior gap is at most the largest interior gap. Among the
active planes at least two are suitable. Indeed any two planes
have two common vertices and one common exterior vertex.
Any side of one cut meets both sides of the other. Two
monochromatic sides on different cuts are impossible, since
they would have union of size at least five. A strict separation
with all exterior gaps larger is also incompatible with a
monochromatic side on another cut. Two such strict separations
contradict one another on the two set differences. Thus at
most one cut fails suitability.

### 10.2. The inequality for a suitable active plane

Keep polynomial ranks in units of $W$. For the rest of the
proof write $f=F$ for the common gap in units of $W$ and
call each gap divided by $f$ its **label**. Thus the outside
pair has label one. Let $T$ be the largest label among all
nine, so $fT<.963$. At most one of the seven labels exceeds
one and none equals it.

For a suitable active plane $K$ let $a$ be its largest
label and $c=\min(1,a)$. In label units set
$$
 \begin{aligned}
 e&=\min_{g\text{ in }K}\gcd(a,g),\\
 d&=\gcd(1,\text{three exterior labels}),\\
 D&=\gcd(1,\text{all seven labels}).
 \end{aligned}
$$
Use cap $cf$. The plane contributes at least $3+f(c-e)$ by
the circuit argument in §6.2. Only its largest gap can need
trimming. Modulo the plane the three exterior vectors and
$P'$ project onto the same line, all nonzero. Their rank is
$1+f(c-d)$ by §3.1, since the smallest of their gaps is at
most $cf$. The outside pair also supplies one independent
direction of width $1-f(1-c)$. The scalar rank for all trials
is at most $1+f(c-D)$. In particular
$$
  \beta\big(5+f(3c-1-e-d)\big)\le 1+f(c-D),
$$
and therefore
$$
 \begin{aligned}
   1.787T &< (5-1/\beta)/f\\
          &\le 1+(1/\beta-3)c+e+d-D/\beta\\
          &\le 1+.279c+e+d-D/\beta .
 \end{aligned}                                                \tag{13}
$$
Here $(5-1/\beta)/.963>1.787$.

Choose two suitable active planes $K,J$. If $T>1$, the
exceptional vertex must belong to both. If exterior to either
plane it would give $d\le T-1$ and $e\le c/2$, making the
right side of (13) at most $T+.779$. Thus for each chosen cut
the three exterior labels are strictly below one and include
at least two distinct values. It follows that $d=1/q$ for
an integer $q\ge3$.

### 10.3. Restricting the denominators

Call a plane simple if its labels are $a,a/2$ only, equivalently
$e=a/2$. Otherwise $e\le a/3$. Both planes cannot be simple.
If $T>1$ this would require at least five occurrences of
$T/2$. For $T=1$ both maxima exceed $.58$ by (13), since
$.787<1/3+.779a$. Thus a shared label forces identical
maxima $a$. The label of a vertex of $J$ outside $K$ is both
a multiple of $d$ and one of $a,a/2$. Then $a$ is a multiple of
$d$ and $D\ge d/2$. This contradicts (13), since
$1+.779a<1.787$.

Take $K$ nonsimple and keep its notation $a,c,e,d,q$.
By (13) and $e\le T/3$ we have
$$
           1/q>1.787T-1-.279-T/3>1/6,
             \qquad q\in\{3,4,5\}.
$$
Also $e/a>.508-1/q$, by dividing (13) by $T$ and using
$a\le T$. Thus each ratio $g/a$ inside $K$ has reduced
denominator at most five when $q=3$ and at most three when
$q=4,5$.

If $J$ is nonsimple it has the same $q$, since the exteriors
share a label strictly between zero and one and the three
possible denominators are pairwise coprime. Taking a vertex
of $K$ outside $J$ gives an interior label $g=j/q$ with
$1\le j<q$. If $J$ is simple with maximum $a'$, then $a'$
is a multiple of $1/q$, since a vertex of $J$ outside $K$
has label $a'$ or $a'/2$. In this case take a shared vertex
as the interior label $g$, so $g=a'$ or $a'/2$.

### 10.4. Excluding the possibilities

**When $T>1$**, we have $a=T$ and by (13)
$$
                 T<\frac{1.279+1/3}{1.787-1/3}<1.11.
$$
If $J$ is simple this contradicts $a'=T$ being a multiple
of $1/q$. Otherwise $g=j/q$. For $q=3$ the largest fractions
strictly below $1/3,2/3$ of denominator at most five are
$1/4,3/5$, respectively. Thus $g/T$ is too large to be such
a fraction. For $q=4,5$ the only ratios below one available
are $1/3,1/2,2/3$. None lies in $(g/1.11,g)$ for
$g=j/q$, $1\le j<q$.

**When $T=1$**, we have $c=a<1$ and (13) forces
$$
        a>\frac{.787-1/q}{.279+1/3}
         >\begin{cases}
              .740 & q=3,\\
              .876 & q=4,\\
              .958 & q=5 .
           \end{cases}
$$
If $J$ is simple then $a'>.58$ as above. Thus the possibilities
for $g$ are given in the table.

| $q$ | $J$ nonsimple | $J$ simple |
|---|---|---|
| 3 | $1/3,2/3$ | $1/3,2/3$ |
| 4 | $1/4,1/2,3/4$ | $3/8,3/4$ |
| 5 | $1/5,2/5,3/5,4/5$ | $3/10,2/5,3/5,4/5$ |

For $q=4,5$ none admits $g/a\in\{1/3,1/2,2/3,1\}$ with
the stated lower bounds and $a<1$. For $q=3$ the denominator
bound of five gives $a=5/6$ or $8/9$. The first requires
$e\le a/5$, impossible since $1/3+.479(5/6)<.787$. The second
requires $e\le a/4$, and any ratio of denominator five would
again be impossible by $1/3+.479(8/9)<.787$. The denominators
of all ratios to $a$ inside $K$ therefore divide 12. Since
its exterior labels have denominator three and $a=8/9$, we
have $D\ge1/108$. Now (13) fails by
$$
                1/3+.529(8/9)-1/(108\beta)<.787 .
$$

This excludes the last case of nine failures. The contradiction
with a sequence of vanishing $a,d$ in §2 gives fixed positive
constants in (1). The result applies to the whole mask cube,
with a single set of at most eight exceptions at each scale.
