# A common prime in adjacent positions after a logarithmic block

We can keep a single prime **immediately after one block and
one step later after the other** in [power-sized classes of exact
collisions](power-block-collisions.md). The signed pairs have
equal incoming totients and odd pairing. We can also keep the
delayed tail differences away from zero and vary them over many
separated intervals while fixing this prime.

The prime placements here are on the two sides of each signed
pair. The [shorter construction](short-marker-collisions.md)
varies a prime between different pairs. We still need a change
of the later real difference **within** one class of equal
earlier fractions, or a discrepancy from the prescribed integer
in just one pair.

## 1. The result

Let $L=\ln X$, $h=\lfloor\kappa\sqrt L\rfloor$ with a sufficiently
small absolute $\kappa>0$, $A=2^h$ and $D_0=\lceil\log_2(8X)\rceil$.
Take
$$
  a_n=\varphi(n)/2,\qquad P_2=0,\qquad P_n=2P_{n-1}+a_n\quad(n\ge3),
  \qquad s_v=\sum_{j\ge1}2^{-j}a_{v+j}.
$$
We may also take any integer base delay
$\lceil\log_2(1.4X)\rceil-h\le D_0\le\lceil\log_2(8X)\rceil$.
At every sufficiently large scale $X$ we can choose
$$
  D_0\le D<D_0+20h,\qquad e^{500h}<p\le e^{2000h}\text{ prime},
  \qquad .15h<m\le h .
$$
At each of $\gg X/L$ common depths $K\in[X,1.03X]$ we have
at least $e^h$ lists, each of at least $X^{1/20}$ disjoint
ordered pairs $(n,n')$ in $[2.4X,2.7X]$. Orient the pairs
by the prime placement, allowing either numerical order.
Throughout,
$$
 \begin{aligned}
    &\varphi(n)=\varphi(n'),\qquad n-1,\ n'-1\text{ prime},\\
    &v_2(n-n')=m,\qquad v_2(P_{n-1}-P_{n'-1})=m-1,\\
    &a_{n-1-K}\text{ odd},\qquad a_{n'-1-K}\text{ even},\\
    &|n-n'|,\ |s_n-s_{n'}|\le XA^{-.10},\\
    &p\mid n+D+1,\qquad p\mid n'+D+2 .                          \tag{1}
 \end{aligned}
$$
The prime misses every argument in the two blocks
$[n,n+D],[n',n'+D]$ since $p>D+2$. Each gap is divisible
by $\operatorname{lcm}(1,\ldots,\lfloor\ln h\rfloor)$.
Signs $+1,-1$ give first splits at levels $m,m+1$ at depths
$K,K+1$ with exact doubling as in the power-sized construction.

Write
$$
 V_D=\sum_{j=0}^D2^{-j-1}(a_{n+j}-a_{n'+j}),\qquad
 H_D=s_{n+D}-s_{n'+D},\qquad B=2^{D+1+h}.
$$
The two individual residues $P_{n-1},P_{n'-1}\bmod A$ are common
even across lists. Within each list the residue
$$
         r=P_{n+D}-P_{n'+D}\bmod B,\qquad -B/2\le r<B/2          \tag{2}
$$
is common. Consequently so are the fractions $\{-V_D/2^b\}$
for every $0\le b\le h$ by the exact recurrence. For some absolute
constant $C$ every $H_D$ is at distance at least $Xe^{-Ch}$
from zero and from every $H_D$ in **any other list** at the
same depth.

If $S=\sum_{n\ge1}\varphi(n)2^{-n}$ is rational then eventually
$$
                             H_D=-r                              \tag{3}
$$
throughout, by [the logarithmic-delay argument](power-block-collisions.md#1-the-theorem).
The choice of base delay ensures that $|H_D|<1.4X\le B/2$
even at the shortest permitted delay.
Thus rationality would force different lists to have separated
integer targets and every member of a list to attain its own
target exactly. It suffices to find any failure of (3) at
unbounded scales. The construction does not establish a failure.
In a [finite test with the prime 37](experiments/adjacent/prime_37.md)
two pairs agree through bit 26 and split on bit 27. Six later
entries per center separate their real differences.
[Localizing the construction](narrow-prime-collisions.md) gives
an equivalence by reading a sublinear number of earlier bits.

## 2. A set of multipliers with a uniform sieve bound

We need to allow the excluded residues to depend on the entire
list of multipliers and later on the observed prefix labels.
Put
$$
                \mathcal P=\{p\text{ prime}:e^{500h}<p\le e^{2000h}\}.
$$
We construct the set $C'$ and modulus $M$ of
[the prime predecessor argument](prime-fiber-levels.md#2-keeping-many-residues-after-an-odd-congruence)
with this extra property. Write $N'=|C'|$. For **every** choice
of sets $R_p$ of at most $10h$ nonzero residues modulo $p$,
$$
  \frac1{N'}\#\{c\in C': c\bmod p\notin R_p\text{ for all }p\in\mathcal P\}
      \le\prod_{p\in\mathcal P}
                 \left(1-\frac{|R_p|}{p-1}\right)+O(e^{-10h}).   \tag{4}
$$

**Two independent products.** Use two disjoint copies of
[the product construction](prime-fiber-levels.md#1-a-product-with-a-flexible-length).
Each starts with $w_0=\ln A$, uses $W_i=1.05^i w_0$ and
$w_i=W_i-W_{i-1}$ for $i>0$, and ends at the largest $b$ with
$W_b\le .20L$. Use disjoint prime pools across both copies.
There are $O(\ln L)$ blocks and the smallest budget is
$\gg_\kappa\sqrt L$, so splitting the pools as in that proof
still leaves $y_i^{1-o(1)}$ admissible primes per block,
$y_i=w_i^{3.25}$, by [Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1).
Omit the same bounded set of exceptional prime divisors as in
that construction. Each block has a class of equal totients
of size at least $\exp(.68w_i)$. Using all products across both
chains gives a set $C$ of odd integers of size
$$
 N\ge\exp(2\cdot .68 W_b)\ge X^{.259},\qquad c\le X^{.4}.
$$
The totient is constant on $C$, the products are unique, and
$\sum_{p\mid c}1/p\ll_\kappa L^{-1.125}=o(1/L)$.

For a character $\psi\bmod A$ use
$S(\chi,\psi)=N^{-1}\sum_{c\in C}\chi(c)\psi(c)$.
For $e^{9h}\le Q\le X^{.08}$ we claim
$$
       \sum_{d\le Q}^{\rm sf}\ \sum_{\chi\bmod d}^{*}
                    |S(\chi,\psi)|\ll Q^{.672}.                 \tag{5}
$$
The outer sum uses squarefree moduli and the inner primitive
characters. In each chain take the shortest prefix with budget
at least $2\ln Q$. Its product bound $T$ lies between $Q^2$ and
$Q^{2.10}$ since $W_b>.20L/1.05$. Its size is at least $T^{.68}$.
By [the multiplicative large sieve, equation (3)](prime-fiber-levels.md#2-keeping-many-residues-after-an-odd-congruence),
the squared normalized character sums on each prefix have sum
$\ll(T+Q^2)T^{-.68}\ll Q^{.672}$. The full average factors.
Bound the remaining factors by one and use Cauchy–Schwarz on
the two prefixes. This proves the absolute first moment (5).

**A random modulus.** As in the same proof, take a pool of at
least $R^{.92}$ primes in $[R,2R]$, $R=e^{10h}$, congruent
to $1\bmod 2A$ and avoiding the exceptional divisors. Sample
$h$ of them without replacement and take their product $M$.
Then $M\le X^{.004+o(1)}$ and for every product $s$ of pool primes
$$
                   \Pr(s\mid M)\le s^{-.91}                    \tag{6}
$$
for large $X$, including $s=1$. Indeed for $j$ prime factors
the probability is at most $(h/R^{.92})^j$.
All $c$ are units at these primes and at $\mathcal P$.

For a fixed $\psi$, (5)–(6) bound the expected sum of
$|S(\chi,\psi)|$ over nonprincipal characters modulo $M$ by
$O(e^{-2.38h})$, summing dyadically over conductors
$s\ge e^{10h}$. A primitive character induces only one character
on $M$ when its conductor divides $M$. Summing over the at most
$A$ twists $\psi$ gives $O(e^{-1.68h})$. We can therefore require
this total to be at most $e^{-h}$ with probability $1-o(1)$.
By Fourier inversion every unit class $c_0\bmod M$ then has
$$
 \begin{aligned}
 C'&=\{c\in C:c\equiv c_0\bmod M\},\qquad
 N'=(1+O(e^{-h}))N/\varphi(M),\\
 \max_{b'\bmod A}|\{c\in C':c\equiv b'\bmod A\}|
                      &\ll N'A^{-.68}.                         \tag{7}
 \end{aligned}
$$
For the second line the principal component at $M$ simply gives
the marginal at $A$ divided by $\varphi(M)$. That marginal has
maximum mass $A^{-.68}$ on $C$ by the distinct first-block
products in one chain, each at most $A$ and multiplied by a
unit once all other blocks are held fixed.

**Sieve on the extra band.** Truncate inclusion-exclusion for
avoidance in (4) at even order $200h$. The independent model
uses uniform units and has total hit mass at most
$(10\ln4+o(1))h<15h$ by Mertens' theorem. Its upper truncation
differs from the product by at most $(15h)^{200h}/(200h)!<
e^{-300h}$, using the preceding lower truncation.
Every selected squarefree product $l$ of band primes has
$\ln l\le400000 h^2$. Take $\kappa$ so small that $2Ml\le X^{.08}$
throughout.

Expand the class modulo $M$ and the selected classes modulo $l$
by multiplicative characters. The principal component at $l$
gives the exact count $N'$ times the model weight. For the
error normalize by $N/\varphi(M)$. A nonprincipal component at
$l$ has conductor $d\mid l$, $d>1$, and the component at $M$
has conductor $s\mid M$. The primitive product has conductor
$sd$. Bounding the number of selected class choices by
$\prod_{p\mid l}|R_p|$ and summing first over the possible
extra factors $l/d$ gives a uniform error bound
$$
 e^{15h}\sum_{s\mid M}\sum_{\substack{d>1,\ p\mid d\Rightarrow p\in\mathcal P\\
                   d\ {\rm squarefree},\ \omega(d)\le200h}}
       \frac{(10h)^{\omega(d)}}{\varphi(d)}
                   \sum_{\chi\bmod sd}^*|S(\chi,1)|.            \tag{8}
$$
Indeed the extra factors cost at most
$\prod_p(1+|R_p|/(p-1))\le e^{15h}$. The bound uses no particular
choice of residues or of $c_0$.

The weight at $d$ is at most $d^{-.99}$. By (6) the expected
joint weight is at most $(sd)^{-.91}$. The product determines
$s,d$ uniquely and $sd>e^{500h}$. Applying (5) in dyadic intervals
bounds the expectation of (8) by
$O(e^{15h-500(.91-.672)h})=O(e^{-104h})$. Thus we may also
require (8) to be below $e^{-20h}$ for our choice of $M$.
Together with (7) this proves (4).

## 3. Finding a simultaneous pair of adjacent slots

Here is the combinatorial use of (4). Fix a positive integer
$u\le3X$ and a set $\mathcal V\subset C'$ of at least
$N'e^{-.4h}$ vertices. Each vertex has a label $b\bmod A$,
no single label occurring on more than $o(|\mathcal V|)$
vertices. Give each vertex **an arbitrary binary color for
each** $0\le j<10h$. The colors may vary with $j$.

For some $j$, some $p\in\mathcal P$ not dividing $u$,
one color at $j$, and distinct labels $b,b'$, there are at
least $N'e^{-3000h}$ vertices of each of the following types:
$$
 \begin{array}{c|c|c}
 &\text{label}&\text{divisibility}\\ \hline
  \text{first type}&b&p\mid cu+D_0+2j+1\\
  \text{second type}&b'&p\mid cu+D_0+2j+2 .
 \end{array}                                                     \tag{9}
$$
Both types have that same color. These divisibilities require
two distinct nonzero residues of $c$ since $p>D_0+20h$.

To prove the assertion, for each prime not dividing $u$, slot
pair $j$, color and side, call a label popular if at least
$N'e^{-3000h}$ vertices with that label and color hit that
side. Remove every vertex with a nonpopular hit. This loses
at most $40h A e^{2000h}N'e^{-3000h}=o(|\mathcal V|)$.
Popularity stays defined by the counts before removal.

Suppose (9) fails. For each prime, slot pair and color, either
one side has no popular label or the two sides have the same
single popular label. In the latter case charge $1/(p-1)$ to
that label. The total charges, including both colors, are
at most $(20\ln4+o(1))h$. Discard labels charged at least $h$.
There are boundedly many, costing $o(|\mathcal V|)$ vertices.

Fix a remaining label and an entire color vector. At each
prime and slot pair we can forbid at least one of the two
residues unless the label itself received a charge for that
prime, slot pair and selected color. Use exactly one forbidden
residue where possible. Distinct slot pairs give distinct
residues at the same prime. The total forbidden mass is at least
$$
    10h\sum_{p\in\mathcal P,\ p\nmid u}\frac1{p-1}-h
                 =(10\ln4-1+o(1))h .
$$
The omitted primes dividing $u$ have reciprocal sum
$O(Le^{-500h})$. By (4) at most $O(N'e^{-10h})$ vertices
can have this label and vector. Summing over $A\,2^{10h}$
choices gives $o(N'e^{-.4h})$, a contradiction. This proves (9).

## 4. Avoiding prescribed values of the delayed differences

We record a uniform estimate to use before selecting the labels.
Choose a sufficiently small absolute $\gamma>0$, write
$w=\lfloor\gamma\sqrt L\rfloor$ and take $\kappa$ so small
that $w\ge 10^6 h$ for large $X$. Put $\epsilon=e^{-100w}$.
Take $C''\subset C'$ in $[Z,2Z)$ of size $\gg N'/L$ as in
[the multiplier count](power-block-collisions.md#2-many-large-sets-with-a-common-multiplier-inside-each-set).
Write $U=X/(MZ)\ge X^{.596-o(1)}$. Use the progression of $u$
modulo $4M$ there. For each choice of distinct $c,c'\in C''$,
$D_0\le D<D_0+20h$ and real $y$,
$$
 \#\{u:cu,c'u\in[2.4X,2.7X],\
          |s_{cu+D}-s_{c'u+D}-y|\le X\epsilon\}
                                 \ll U e^{-w/3}.              \tag{10}
$$
The estimate is over the whole progression, before requiring
prime predecessors.

Here are details adapting the [affine estimate](affine-pairs.md#1-truncation-on-a-line).
The variable is the progression parameter $v$ in $u=u_0+4Mv$.
The arguments on the two sides are
$$
        cu+D+l,\quad c'u+D+l,\qquad 1\le l\le J=180w.
$$
Their slopes need not be coprime. All rational roots are distinct.
Indeed a cross equality would require
$c'(D+l)=c(D+l')$. Every prime of $cc'$ exceeds $D+J$ for
large $X$, since the smallest prime pool starts at
$\gg_\kappa L^{3.25/2}$, so this forces $c=c'$.

Partition the parameter interval into $O(e^{110w})$ subintervals
of length at most $U e^{-110w}$. Those with fewer than
$X^{.55}$ integers have negligible total size compared to
$U e^{-w}$. On the others freeze $cu/X,c'u/X$ at the left
endpoint, truncate the tails at $J$ and the Euler products
at $Y_1=e^{128w}$. In the difference divided by $X$ the total
error is $O(e^{-110w}+L/Y_1+2^{-J})=o(\epsilon)$.
For each prime record the residue of $v$ if it hits any of
the nonconstant arguments, and a blank otherwise, taking full
residues through $2J$. Constant arguments modulo the prime
are already determined there. A prime with no variable roots
can be omitted.

Apply [the upper comparison for these records](affine-pairs.md#2-independent-residues-and-isolated-shifts).
It bounds any event on a subinterval of length $N_0\ge X^{.55}$
by a constant times the independent probability plus $O(e^{-w})$
as a proportion. The proof only requires at most $2J$ variable
roots per prime and $2J\ln Y_1\le a\ln N_0$ with a small
absolute $a$, and $\ln N_0/(8\ln Y_1)\ge w$. Both follow on
choosing $\gamma$ small. In particular the common factors of
the slopes do not enter the rounding error.

In the band $e^{8w}<q\le e^{16w}$ discard prime divisors of
the slopes and the nonzero cross determinants. There are
$O(J^2 L)$ discarded primes since all coefficients are
polynomially bounded. The remaining reciprocal sum is
$\ln2+o(1)$. Choose the first $w$ positions on the left.
The independent probability that none is hit in this band is
$\le e^{-w/2}$. Otherwise remove one hit, temporarily assigning
a blank at that prime. Given the position and the residual
record, reinserting a possible prime changes the frozen sum by
$-\beta/q$ with $|\beta|\gg 2^{-w}/w$ by Mertens' bound.
Distinct insertions are separated by $\gg 2^{-w}e^{-32w}/w$.
Thus at most one can put the result within $2\epsilon$ of
the prescribed $y/X$. Its probability relative to the blank
is at most $2e^{-8w}$. Summing over the chosen positions and
all residual records gives $O(w e^{-8w})$ by overcounting.
This proves (10), uniformly in the real target.

Consequently for any prescribed set of at most $e^{5000h}$
real targets we may discard $o(U/L)$ multipliers $u$ so that
each remaining $u$ has at most
$$
                           (N')^2 e^{-20000h}                  \tag{11}
$$
bad ordered pairs in $C''$ at **any** of our delays, counting
a pair as bad if it comes within $X\epsilon$ of any target.
This follows by summing (10) over the targets, delays and both
multipliers $c,c'$ and using Markov's inequality.

## 5. Matching in the two colors

Fix up to $e^{5000h}$ targets as in Section 4, including zero.
Apply [the multiplier count and grouping](power-block-collisions.md#2-many-large-sets-with-a-common-multiplier-inside-each-set)
with the $C',M,h$ of Section 2. Its inputs hold here. The
modulus $4Mc<X^{.41}$ still avoids the exceptional moduli,
(7) is stronger than the required second moment, and each
of the two chains has the same reciprocal bound for its prime
divisors. In particular the class of $u\bmod 4M$ imposes
$u\equiv2\bmod4$ and $c_0u\equiv j\bmod\ell_j$ for the
$h$ primes $\ell_j$ of $M$, $2\le j\le h+1$.
This gives $P_{cu-2}\equiv0\bmod A$. The label at a retained
prime predecessor is
$$
                  b=P_{cu-1}\equiv (u/2)c-1\pmod A .
$$

There are $\gg U/L$ multipliers $u$ with $\gg N'/L^2$
eligible $c\in C''$ each, still so after (11). At fixed $u$
we keep a group binned by the center, a truncation of $s_{cu}$,
the residue of $cu$ modulo the prescribed least common multiple,
and the first $\lceil.15h\rceil$ low bits of $b$, exactly as
in the cited argument. There are $A^{.35+o(1)}$ possible groups.
A largest one has size at least $N'e^{-.4h}$ and (7) makes
every single $b$ occupy a vanishing fraction of it. In particular
any two distinct labels give the stated early level, spacing
and initial real bound. The conditions $(c,u)=1$ and $cu-1$
prime were imposed at the counting step. This yields the
incoming equality by multiplicativity and the formula for
$m$ by subtraction of the two labels.

In this group put $B_*=\lceil X^{.053}\rceil$.
For each $0\le j<10h$ form the late labels
$$
         x_j(c)=P_{cu+D_0+2j}\bmod 2^{D_0+2j+1+h}.
$$
Color each vertex heavy at $j$ if its late label has at least
$B_*$ occurrences in this group, and light otherwise. Apply (9)
to get two sets $\mathcal A,\mathcal B$ of size at least
$N'e^{-3000h}$, with different fixed early labels but the same
color for the chosen $j$. Use $n=cu$ from the first set and
$n'=c'u$ from the second. Put $D=D_0+2j$.
By (11) only $o(|\mathcal A||\mathcal B|)$ of these cross pairs
are bad. All labels and colors can be computed from finite data.

**A heavy selection for some $u$.** In either set there are
at most $N'/B_*$ late labels. Removing classes with fewer than
$B_*e^{-4000h}$ members within their respective set loses a
fraction $o(1)$. Some two remaining classes, one per set, have
at least half the cross pairs good by weighted averaging.
A maximal matching of good edges between these two classes
has size at least one quarter the smaller class size, by
counting all edges incident at the matched endpoints.
This gives $X^{.053-o(1)}$ disjoint good pairs with (1) apart
from the depth, and with common $r$ in (2).

**Only light selections.** Sum the good cross pairs over all
remaining $u$. By $U\ge X^{.596-o(1)}$ and $N'\ge X^{.255-o(1)}$
there are at least $X^{1.106-o(1)}$ occurrences. Fix the data
$j,p,b,b'$ and the signed difference of late labels by pigeonholing.
This costs at most $X^{1+o(1)}$ choices since $p\le e^{2000h}$
and $2^{D+1+h}=X^{1+o(1)}$. Each center belongs to at most
$X^{o(1)}$ different multipliers $u$ by the divisor bound, and
per multiplier has at most $2B_*$ possible partners by the
light color and fixed signed difference. Greedy matching again
gives $X^{.053-o(1)}$ disjoint good pairs with the required data.

## 6. Many lists at the same prime and delay

In either case we can retain $X^{.053-o(1)}$ pairs with their
$H_D$ in an interval of length at most $X\epsilon/8$. Indeed
$|H_D|\le1.4X$ and the number of such bins is $X^{o(1)}$.
One can use finite data by approximating each $H_D$ within
$X\epsilon/100$ using $\lceil 200w\rceil$ terms, keeping a
slightly smaller bin. For finite selection in Section 5 reject
a pair if its approximation comes within $3X\epsilon/4$ of
a target. Rejected pairs are covered by (11), and all retained
values have distance at least $X\epsilon/2$ from every target.

Start with target zero. After producing each list add the center
of its interval to the targets and repeat until there are
$\lfloor e^{5000h}\rfloor$ lists. All estimates were uniform in
the targets. Values in two different lists are now separated by
at least $X\epsilon/4$. There are at most
$10h\, e^{2000h} A^2$ choices of $j,p,b,b'$. Fixing them
retains at least $e^{2900h}$ lists with the same delay, prime,
early residues and level. The signed late residue $r$ may vary
between lists.

Finally, for each list use the [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
with the specified first endpoint prime $3\bmod4$ at the current
position. The same upper sieve applies to either sign of the
nonzero gap. Each pair gives $\gg X/L$ depths, so at $\gg X/L$
depths there are at least $X^{1/20}$ surviving pairs in that
list. Counting list-depth incidences gives $\gg X/L$ common
depths with at least $e^h$ such lists. Since $w=O(h)$, this
proves the stated separation with an absolute $C$.

The exact comparison (3) now requires at least $e^h$ distinct
integers $-r$ even with the prime and the early labels fixed.
The counting proof permits the integers to vary this way.
To settle irrationality one needs a stronger conclusion, such as
two separated later differences with **the same** $r$ on
unbounded scales.
