# A power saving in the comparison length with prime predecessors

We shorten the [prescribed interval test](narrow-prime-collisions.md)
to length $X^{.9999}$ while keeping the two prime predecessors,
the common prime in adjacent slots after the blocks, and a growing
first split. The level here has order $\ln\ln X$.

The construction uses two applications of Maynard's theorem.
The first produces close multipliers of equal totient. We arrange
a different marker prime for **each possible pair** before we know
which forms will be prime. A family of products with one common
totient then enlarges each group. The second application gives
prime predecessors in at least three groups. Two of those groups
have the same color in the matching argument.

## 1. The comparison

Write
$$
 \begin{gathered}
  L=\ln X,\quad h=\lfloor\log_2 L\rfloor,\quad A=2^h,\qquad
  N=\lfloor 2.5 X\rfloor,\quad Y=\lfloor X^{.9999}\rfloor,\\
  D=\lceil\log_2(8X)\rceil,\qquad d=D+1+h,\qquad
  T=Y+\lceil10\log_2 X\rceil .
 \end{gathered}
$$
Use $a_n=\varphi(n)/2$, $P_2=0$, $P_j=2P_{j-1}+a_j$ for $j\ge3$,
$s_j=\sum_{i\ge1}2^{-i}a_{j+i}$, and for an ordered pair $(n,n')$
put
$$
                 R=P_{n+D}-P_{n'+D},\qquad H_D=s_{n+D}-s_{n'+D}.
$$

At every sufficiently large integer $X$ there are a prime
$L^3<p<L^{O(1)}$, a level $m=h/2+O(1)$ and two fixed early
labels modulo $A$ with the following properties. At each of
$\gg X/L$ common depths $K\in[X,1.03X]$ there are at least
$\exp(c\sqrt L)$ lists for an absolute $c>0$,
each of at least $X^{.00008}$ disjoint ordered pairs in
$[N,N+Y]$. Throughout these lists,
$$
 \begin{aligned}
 &\varphi(n)=\varphi(n'),\qquad n-1,\ n'-1\text{ prime},\\
 &v_2(n-n')=m,\qquad v_2(P_{n-1}-P_{n'-1})=m-1,\\
 &a_{n-1-K}\text{ odd},\qquad a_{n'-1-K}\text{ even},\\
 &|s_n-s_{n'}|\le XA^{-.10},\qquad
                p\mid n+D+1,\quad p\mid n'+D+2 .
 \end{aligned}                                                   \tag{1}
$$
The early labels are $P_{n-1},P_{n'-1}\bmod A$. Each gap is
eventually divisible by every fixed integer. As in
[the adjacent prime test](adjacent-prime-collisions.md#1-the-result),
the same signed positions give first splits at $m,m+1$ with
exact doubling. Within each list $R\bmod2^d$ is constant.
The later differences $H_D$ stay at distance at least
$Xe^{-C\sqrt L}$ from zero and from those in any other list at
the same depth, for some absolute $C$.

**The series is irrational if and only if at unbounded scales
some list contains two pairs with different $R\bmod2^T$.**
This follows from [the successive-scale argument](narrow-prime-collisions.md#1-an-exact-test)
without any other changes. Indeed $Y$ still changes by $O(1)$
per step, $h\to\infty$, $T=o(X)$ and $D\le2\log_2 X-2$
eventually. In the irrational case, at unbounded scales every
two pairs in each list split by $T$. We have no proof of such
a split at unbounded scales. In particular, separation of $H_D$
across lists gives no separation inside one list.

## 2. Prime tuples in a shrinking interval

Fix $k$ large enough for at least three hits in
[Maynard's Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2)
with coefficient exponent two, $\theta=1/500$ and normalized
density $1/2$. Take $H=1000k^2$, $J=10H$. We use the conductor
list in [the progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
with the height cutoff in the definition enlarged to $X^{.1}$.
Thus $\mathcal D$ consists of conductors at most $X^{.01}$ with
a primitive zero satisfying
$$
              (1-\Re\rho)L\le J\ln L,\qquad |\Im\rho|\le X^{.1}.
$$
As there, $|\mathcal D|\ll L^{.30J}$. Among conductors through
$\exp(L^{2/3})$ there is at most one, denoted by $d_*$. Indeed
the [Vinogradov–Korobov region, Thorner and Zaman (2.4)](https://arxiv.org/pdf/2108.10878v2#page=5)
at the lcm of any two such conductors has width
$\gg L^{-2/3}(\ln L)^{-1/3}$ up to this height, apart from a
possible single real zero. The conductor $d_*$ is primitive real
and exceeds every fixed power of $L$ eventually by Siegel's bound.

Consider $k$ distinct admissible linear forms $av+b$ with positive
coefficients, $(a,b)=1$ and $a\le X^{.003}$, on $x\le v<2x$
for $X^{.99}\le x\le X$. Assume each prime interval lies in
$[2X,3X]$ with $ax\asymp Y$, and
$$
                 d'/(d',a)>L^J\qquad(d'\in\mathcal D).          \tag{2}
$$
Then $\gg x/L^k$ parameters give at least three primes and all
forms free of prime factors through $X^{\rho_0}$ for a fixed
$\rho_0>0$.

Here is the required uniformity check. Use the proof of (3)–(4)
in the linked progression estimate, scaling the Mellin variable
by $X$ and smoothing the interval for each form at width
$\Delta=X^{-1/20}$ in this variable. Its length in this
variable is $\asymp\tau=Y/X$. Including the divisor $\ln(Xu)$
in the weight as there, the Mellin bound on the same strip is
$$
                 \ll (\tau/L)(1+\Delta|\Im s|)^{-4}.
$$
This follows from the integral bound and four integrations by
parts, since the fourth derivative has integral norm
$O(\Delta^{-3}/L)$. After division by $X\tau$, smoothing, prime
powers, the new line, residues at zero, low real parts and
heights above $X^{.1}$ all still give power savings. Indeed
one can use the original Mellin bound there as well, since
the integral norms of derivatives of positive order have the same
bounds as before. The normalization costs only the extra factor
$\tau^{-1}\ll X^{.0001}$.
For the remaining zeros the normalized strip sum is
$O(L^{-1}\sum_{j\ge0}e^{.30(j+1)-j})$ by the same log-free
density estimate. Off the list it starts at $j>J\ln L-1$.
This proves both primitive bounds (4) there with size parameter
$ax\asymp Y$. The orthogonality step is unchanged since
$a x^\theta<X^{.01}$. It gives summed progression error
$O_H(xL^{-H})$ and hence Maynard's prime hypothesis, including
the replacement of the integral main term by the actual count
at modulus one. The normalized density is at least $1/2$
since $\ln x\ge .99L$. The integer conditions are immediate.
To obtain roughness together with the prime hits retain the
positive summands in [Maynard (6.2)–(6.10)](https://arxiv.org/pdf/1405.2593#page=8)
as in [the rough tuple argument](local-equal-clusters.md#2-choosing-the-multipliers).
Their total weight is $\gg xL^k$ by admissibility and the
singular series lower bound, and each contributes $O_k(L^{2k})$.

If $d_*$ exists, reserve a set $\mathcal R$ of its odd prime
factors exceeding $\ln L$ of product greater than $L^J$, stopping
at the first crossing as in
[the conductor avoidance argument](gain-scale.md#3-choosing-the-core-progression).
Otherwise take the empty set. The product $R_s$ of its primes
at most $\sqrt L$ is at most $L^{J+1/2}$. We keep all primes
of $\mathcal R$ out of the slopes, fixing common residues at
those dividing $R_s$.

## 3. A close tuple that encodes a prime for every pair

Take a fixed $k'$ large enough to give $k$ prime hits by the
same theorem with three replaced by $k$. Use scale
$X_0=X^{.0002}$ and the original list $\mathcal D_0$ of
[the progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
at that scale with $H_0=1000(k')^2$, $J_0=10H_0$.
When choosing the auxiliary primes $b_i,p_{ii'},\ell_{il}$,
avoid every prime divisor of
any member of $\mathcal D$ or $\mathcal D_0$. This removes
$O(L^{.30J+.30J_0+2})$ primes. Put $E=100(J+J_0)$,
$F=\exp(L^{.05})$, $j=\lfloor h/2\rfloor$ and fix
$r_0$ with $2^{r_0}>k'$. Choose primes $b_i$ for $1\le i\le k'$
with
$$
 \begin{gathered}
     2i F<b_i<(2i+1/4)F,\qquad
     b_i\equiv1\bmod R_s,\qquad
     b_i\equiv1+i2^j\bmod2^{j+r_0}.
 \end{gathered}
$$
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
applies since $2^{j+r_0}R_s\le(\ln F)^{O(1)}$.

Let $Q=\prod_i b_i$. For each $i<i'$ choose a distinct prime
$p_{ii'}\in[L^E,2L^E]$ and put
$$
 z_{ii'}=(D+1)b_{i'}-(D+2)b_i .
$$
Require that $p_{ii'}$ divide none of
$$
             z_{ii'}+b_l,\qquad z_{ii'}+b_l+b_{i'}-b_i
                     \qquad(1\le l\le k').
$$
These integers are positive for large $X$ because
$b_{i'}-b_i\gg F$, and the extra exclusions cost only $O_{k'}(L)$
primes. The prime number theorem suffices.

Impose $2Qt\equiv z_{ii'}\bmod p_{ii'}$ simultaneously for
every pair. Write $t=t_0+Pv$ with $P=\prod_{i<i'}p_{ii'}$ and
$0\le t_0<P$. On $x_0\le v<2x_0$, $x_0=\lceil X_0/P\rceil$,
apply Maynard to the forms
$$
                        f_i=2Qt/b_i+1.
$$
At primes dividing $P$ they are units by the first exclusions.
Elsewhere the class $t=0$ avoids all roots. The coefficients
are $X_0^{o(1)}$. Their slopes have prime factors only among
$2$, the $b_i$ and the $p_{ii'}$. Their gcd with any member
of $\mathcal D_0$ is at most two by the exclusions. This
suffices for the original conductor condition since every
listed conductor exceeds $(\ln X_0)^{J_0+1}$ eventually.
Thus the original progression estimate applies with $\theta=1/500$.
This gives $\gg x_0/(\ln x_0)^{k'}$ parameters with at least
$k$ prime hits. Omit parameters where any hitting prime divides
a listed conductor. This costs $L^{O(1)}$ parameters at most.

Fix one parameter and keep $k$ hits in their original order,
using $i$ for the retained indices. Define
$$
                     B_i=Q(2Qt+b_i)=Q b_i f_i .
$$
They are odd and all have totient $\varphi(Q)2Qt$, since
$b_i\mid Q$ and $f_i$ is prime larger than $Q$. We have
$$
 \begin{gathered}
 B_i=X^{.0002+o(1)},\qquad B_i/B_l=1+O(X^{-.0002}),\\
 j\le v_2(B_i-B_l)<j+r_0\quad(i\ne l),\qquad
 B_i\equiv B_l\bmod R_s .
 \end{gathered}
$$
The crucial congruences for $p=p_{ii'}$ are
$$
   \frac{B_{i'}}{B_i}\equiv\frac{D+2}{D+1},\qquad
             (D+1)B_l+B_i\not\equiv0\pmod p
                     \quad\text{for all retained }l .           \tag{4}
$$
Indeed $(2Qt+b_i)\equiv(D+1)(b_{i'}-b_i)$, and the second
exclusions give the nonvanishing. Thus putting the prime just
after the block at $i$ places it one step later at $i'$ and
keeps all prime predecessors available.

## 4. Enlarging every group

For each retained $i$ and $2\le l\le h+1$ choose a distinct
prime $\ell_{il}\in[L^{2E},2L^{2E}]$, equal to one modulo $2A$,
avoiding the listed conductors and all $lB_b-B_i$ with $b$
retained. These differences are nonzero by the ratio bounds
and cost $O_k(L)$ prime divisors apiece. The
[prime-power progression estimate](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
at scale $L^{2E}$ gives enough choices since $2A$ is a power
of two below $(L^{2E})^{1/3}$.
Write $M$ for the product of the chosen $\ell_{il}$ and put
$$
 W=4MP\prod_{\substack{2<q\le\sqrt L\\q\notin\mathcal R}}
                     q^{\lfloor\ln(\sqrt L)/\ln q\rfloor} ,
$$
using primes $q$. Then $\ln W=O(\sqrt L+(\ln L)^2)$.

We next construct odd products $z\le X^{.002}$ whose primes
lie between $y=L^{3.25}$ and $2y$, have $y^{.30}$-smooth
predecessors, and avoid $\mathcal R$. By
[Lichtman, Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
there are $y^{1-o(1)}$ such primes. The loss to $\mathcal R$
is negligible since it has at most $O_J(\ln L)$ members.
We thin the pool so that (2) holds for every $a=W B_i z$,
uniformly in the squarefree products from the thinned pool.

Indeed the reserved factors handle $d_*$, and for any remaining
$d'\in\mathcal D$ we have
$\ln d'>L^{2/3}$ and
$\ln\gcd(d',WB_i)=O(\sqrt L)$, by the individual exclusions.
If the product of distinct pool primes dividing $d'$ has
logarithm below $L^{2/3}/2$, (2) holds already. For the other
$d'$ delete each pool prime independently with probability
$1/2$. Each such $d'$ has $\gg L^{2/3}/\ln L$ distinct pool
divisors. The chance of deleting fewer than a quarter of them
is $\exp(-\Omega(L^{2/3}/\ln L))$ by the binomial bound.
Thus we can keep at least a third of the pool, simultaneously
missing a product greater than $L^J$ from each such $d'$.

Form all squarefree products of $\lfloor .002L/\ln(2y)\rfloor$
primes from this pool. As in
[the multiplier count](prime-fiber-levels.md#1-a-product-with-a-flexible-length),
their number is at least
$X^{.002(1-1/3.25)-o(1)}$, their sizes are $X^{.002+o(1)}$,
and their totients have only $X^{o(1)}$ possible values because
they are supported on primes through $L^{.975}$. Keep one
common totient, one residue $z_0$ modulo $AMP R_s$, and one
interval for $\ln z$ of width $X^{-.0001}/100$. The common
residue is a unit, and the number of possible intervals is
$X^{.0001+o(1)}$. This gives a set $\mathcal Z$ with
$$
                Z=|\mathcal Z|\ge X^{.00126}                    \tag{5}
$$
since $.002(1-1/3.25)-.0001>.00126$.

Group $i$ uses the multipliers $c_i=B_i z$, $z\in\mathcal Z$.
They are all distinct across and within groups by the separate
prime supports. They have one totient, and all their prime
factors exceed $L^2$. For $c_*$ the smallest of all these
multipliers,
$$
 c_*=X^{.0022+o(1)},\qquad
        1\le c_i/c_*\le1+X^{-.0001}/50 .
$$

## 5. Prime predecessors with the marker and early levels

Choose $u$ in one class modulo $W$ as follows.

* Set $u\equiv2\bmod4$ and $u\equiv0$ modulo each odd
  prime power through $\sqrt L$ with base outside $\mathcal R$.
* At $\ell_{il}$ require $uB_i z_0\equiv l$. All the numbers
  $uB_b z_0-1$ are units there by the exclusions of Section 4.
* At $p_{ii'}$ for retained $i<i'$ impose
  $uB_i z_0\equiv-D-1$. By (4),
  $uB_{i'}z_0\equiv-D-2$ and all the $uB_b z_0-1$ are units.
  At unused marker primes set $u\equiv0$.

Let $u_0$ be a representative within $W$ of $(N+Y/4)/c_*$.
Use
$$
 u=u_0+Wv,\qquad x\le v<2x,\qquad
 x=\left\lfloor\frac{Y}{8Wc_*}\right\rfloor=X^{.9977+o(1)} .
$$
All centers $n_i=c_i u$ lie in $[N,N+Y]$ by the ratio bound.
For any tuple choosing one $z$ independently in each group
the $k$ forms $c_i u-1$ satisfy Section 2. Admissibility at
primes dividing $W$ follows from the unit conditions. All
other primes exceed $k$ and each form forbids at most one
residue there. The slopes are at most $X^{.003}$, the
interval lengths $c_iWx$ are $\asymp Y$, and (2) was verified
for every choice. Thus $\gg x/L^k$ parameters give at least
three prime predecessors with all forms rough.

We may require $(u,c_i)=1$ for every selected multiplier.
For each prime $q\mid c_i$ the condition $q\mid u$ restricts
$v$ to one class modulo $q$, since $(q,W)=1$. Apply the
[upper sieve in one progression](odd-valuations.md#11-a-sieve-in-one-progression)
to the $k$ roots at primes up to a sufficiently small
$X^\xi$, $\xi<\rho_0$, outside the divisors of
$$
             q W\prod_b c_b\prod_{b<l}|c_b-c_l|.
$$
There are exactly $k$ distinct roots there. The displayed
integer has size $X^{O_k(1)}$, so the omitted local factors
cost $(\ln L)^{O_k(1)}$ by Mertens through $L$ and the
$O_k(L)$ possible divisors above it. The upper bound is
$$
        \ll_k \frac{x(\ln L)^{O_k(1)}}{qL^k}+O(X^{.06}).
$$
Here the elementary sieve proof uses $k$ forbidden residues
in place of two, starting above $2k$ and choosing $\xi$
small enough that the mean log divisor is below $.005L$.
The rounding estimate is unchanged since the number of
classes modulo a sieve divisor is at most that divisor.
Summing costs $o(x/L^k)$ since each $c_i$ has $O(L)$ prime
divisors and all exceed $L^2$. Multiplicativity now gives the
same $\varphi(n_i)$ for all selected centers.

At each hitting center we have
$$
 P_{n_i-2}\equiv0\bmod A,\qquad
 b_i^*=P_{n_i-1}\bmod A\equiv (u/2)B_i z_0-1\bmod A .
$$
Indeed $\ell_{il}\mid n_i-l$ makes $a_{n_i-l}$ divisible by
$A$ for $2\le l\le h+1$, and $n_i-1$ is prime. Thus the label
$b_i^*$ depends only on $u$ and the group. For distinct
hitting indices $i,i'$ we have
$$
     v_2(n_i-n_{i'})=1+v_2(B_i-B_{i'})=m\in[j+1,j+r_0].
$$
Here $z\equiv z_0\bmod A$ suffices since $j+r_0<h$. This
gives the exact split $m$ at the preceding positions and
doubling at the next step. Every fixed odd prime power divides
$u$ eventually, since $\mathcal R$ uses only primes above $\ln L$.
Together with $m\to\infty$ this gives the gap assertion.

## 6. Real comparisons before selecting pairs

We may keep all the initial tails $s_{n_i}$ in an interval of
width $XA^{-.10}$ for each tuple and parameter. The small
prime divisibilities at $n_i+l$ through $\sqrt L$ are common
to all groups since the centers agree there. At reserved
primes this uses both $B_i\bmod R_s$ and $z_0\bmod R_s$.

For completeness, over the whole interval in $v$ fix a tuple,
an index $i$ and $1\le l\le \lceil 2\log_2 L\rceil$. The
$r$-th moment of
$$
             \sum_{\sqrt L<q\le L^2,\ q\mid n_i+l}1/q
$$
is $O_r(L^{-r/2})$ for any fixed integer $r\ge1$. Indeed the
slope is invertible at these primes. Expand the power, using
one class per product of distinct primes and a rounding error
in proportion of $O(1/x)$ per class. The total rounding error
is $O_r(L^{2r}/x)$. A prime repeated $b$ times contributes a
sum bounded by $\sum_{q>\sqrt L}q^{-b-1}\ll L^{-b/2}$.
Thus only $o(x/L^k)$ parameters have any such sum above
$L^{-1/4}$, by taking $r>4k+8$. Larger prime factors cost
$O(1/L)$ in reciprocal sum by their number. Replacing the
numerators of the half-totients by $N/2$, using only the
common factors through $\sqrt L$ and truncating at the stated
length costs $O(Y+XL^{-1/4})=o(XA^{-.10})$ in each tail.

Put $w=\lfloor\gamma\sqrt L\rfloor$ for a sufficiently small
absolute $\gamma>0$ and $\epsilon=e^{-100w}$. Fix any set
of at most $e^{w/10}$ real targets, including zero. For every
fixed tuple we may exclude all $v$ for which any ordered
difference $s_{n_i+D}-s_{n_{i'}+D}$ with $i\ne i'$ lies within
$X\epsilon$ of any target. This costs
$O_k(e^{w/10}xe^{-w/3})=o(x/L^k)$ by
[the affine estimate (10)](adjacent-prime-collisions.md#4-avoiding-prescribed-values-of-the-delayed-differences)
with $x$ in place of $U$. In detail, the progression slopes are
$Wc_i$, polynomially bounded, with $Wc_i x\asymp Y\le X$.
The common factor $W$ cancels in the rational root comparison.
Every prime factor of $c_i$ is larger than $D+180w$, so
$c_{i'}(D+l)=c_i(D+l')$ is impossible for distinct indices
and $1\le l,l'\le180w$. The intervals of parameter length
$x e^{-110w}$ still exceed $X^{.55}$ and freezing the arguments
on them costs $O(Xe^{-110w})$. These are precisely the length,
variation and root conditions used in that proof.

## 7. Matching and common data

Give every vertex $n=c_i u$ its late label
$P_{n+D}\bmod2^d$. At fixed $u$ and within its own group $i$,
color a vertex heavy if that label occurs on at least
$B_*=\lceil X^{.00010}\rceil$ of the $Z$ vertices. Color it
light otherwise. No prime condition is needed for coloring.

There are $\gg x Z^k/L^k$ choices of the tuple and parameter
surviving Sections 5–6. Among at least three prime hits two
have the same color. Select those two in order $i<i'$,
pigeonhole on the indices and color, and forget the other
$k-2$ entries. This leaves
$$
          \gg x Z^2/L^k\ge X^{1.00022-o(1)}
$$
distinct occurrences $(u,z_i,z_{i'})$. Each one gives (1)
apart from depth, with prime $p_{ii'}$ common throughout and
$H_D$ outside the prescribed neighborhoods.

If the color is heavy, at some $u$ the good occurrences
occupy a proportion $\gg L^{-k}$ of the $Z^2$ possible pairs.
Partition both sides by their late labels. By weighted
averaging some rectangle of two heavy classes has good density
$\gg L^{-k}$, counting all members of the classes in the
denominator. A greedy matching there has size $\gg B_*L^{-k}$,
since each edge removes at most the sum of the two class sizes.
The difference $R\bmod 2^d$ is fixed in the rectangle.

In the light case fix $R\bmod2^d$ at cost at most $X^{1+o(1)}$.
For a given vertex at a given $u$ and orientation, its partner
label is prescribed, yielding at most $B_*$ choices. Every
integer center belongs to at most $X^{o(1)}$ choices of $u$
by the divisor bound. Thus a greedy matching leaves at least
$X^{.00012-o(1)}$ disjoint pairs. In either case retain the
same two early labels by pigeonholing at cost $A^2$, leaving
$X^{.00010-o(1)}$ pairs or more. This also fixes $m$.

Finally use [the successive target and depth argument](adjacent-prime-collisions.md#6-many-lists-at-the-same-prime-and-delay).
Bin $H_D$ to width $X\epsilon/8$, losing a factor $X^{o(1)}$.
Add the center of the chosen bin to the targets and repeat,
starting with target zero, until there are $\lfloor e^{w/10}\rfloor$
lists. For a finite test one can approximate each difference
by $\lceil200w\rceil$ terms and use the margins in the cited
proof. The lists have distances at least $X\epsilon/4$ from
one another and zero. There are $O_k(A^2)$ choices of the index
pair and early labels, as the marker primes were fixed once
in Section 3. Keep $\gg_k e^{w/10}/L^2$ lists with the same data.

Each pair admits $\gg X/L$ depths in $[X,1.03X]$ with the
required parity by [the translated prime sieve](pair-split.md#4-obtaining-the-odd-pairing).
Counting incidences per list, then between lists and depths,
gives $\gg X/L$ common depths with at least $e^{w/20}$ lists each
and at least $X^{.00008}$ disjoint pairs per list. The weighted
columns at the legal positions $n-1-K,n'-1-K$ read the prefixes
modulo $2^K$. This finishes (1) and the comparison in Section 1.
