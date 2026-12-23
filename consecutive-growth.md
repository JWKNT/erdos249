# A power gain from proportional totients at consecutive integers

Let $a_n=\varphi(n)/2$ for $n\ge3$. For an integer $X$ and a dyadic
$M=2^m$ put
$$
     A_i=\sum_{j=0}^{m-1}2^j a_{i-j}\pmod M.
$$
We use the relation $A_i-2A_{i-1}=a_i\bmod M$. The proof works
for **any** labels satisfying this relation, even with an arbitrary
initial condition. We obtain a strict improvement over the exponents
$1/2$ for the number of labels, $3/4$ for differences and $2/3$ for sums of two labels.

**Theorem.** There are absolute constants $\eta>0$ and $C>1$.
For every sufficiently large $X$ there is an integer $Y\in[X,CX]$
such that, for the labels in $[2.4Y,2.7Y]$ and **every** dyadic
$Y\le M\le 2^Y$, their set $A$ satisfies
$$
 |A|\ge Y^{1/2+\eta},\qquad
       |A-A|\ge Y^{3/4+\eta/2},\qquad |A+A|\ge Y^{2/3+2\eta/3}.                 \tag{1}
$$
One may insist on distinct positions in either two-term count,
after decreasing $\eta$ if necessary. One may also delete up to
$Y/(\ln Y)^{C_0}$ endpoints first, for an absolute $C_0$.

The scale $Y$ can be selected before the modulus or the deletions
are specified. The constants from this argument can be extremely
poor. The theorem does not give (1) at every prescribed $Y$.
The final section transfers the result to pairs of columns
with odd current pairing.

## 1. A supply of consecutive integers

Use [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
with two prime hits and $\epsilon=1/10$. Let $k$ be the resulting
fixed tuple size. We first construct positive integers
$b_1<\cdots<b_k$ such that
$$
            b_j-b_i\mid b_i\qquad(i<j).
$$
Start with the singleton $1$. From a list of size $j$ choose
a common multiple $D$ of its entries and replace the list by
$D,D+b_1,\ldots,D+b_j$. Old differences divide $D$ and the
corresponding old entries, and each new difference from $D$
is a divisor of $D$. This proves the induction.

Let $F$ be the least common multiple of the final list times
the product of primes $\le k$. The forms
$$
                       (F/b_i)t+1
$$
are pairwise nonproportional and admissible. At primes $\le k$
all are one, and larger primes have at most $k$ forbidden
classes. Their coefficients are fixed. Hence for each large
$X$ at least $\gg X/(\ln X)^k$ integers $t\in[4X,4.04X]$
give two primes. Choose a pair $i<j$ responsible for at least
a fixed fraction and put
$$
 g=b_j-b_i,\qquad u=b_i/g,\qquad n=(F/g)t+u.
$$
For the selected $t$,
$$
       n=u\big((F/b_i)t+1\big),\qquad
       n+1=(u+1)\big((F/b_j)t+1\big).
$$
Both prime factors exceed all the fixed multipliers. Thus
$$
 a_n=\frac{\varphi(u)F}{2b_i}\,t,\qquad
 a_{n+1}=\frac{\varphi(u+1)F}{2b_j}\,t.
$$
In particular $a_n$ is injective, and for fixed coprime positive
integers $r,s$ depending only on the selected pair,
$$
             \frac{a_{n+1}}{a_n}=\frac rs
                   =\frac{u\,\varphi(u+1)}{(u+1)\varphi(u)}. \tag{2}
$$
Take $Y=\lfloor1.6(F/g)X\rfloor$. All $n-2,n-1,n,n+1$
are in $[2.4Y,2.7Y]$ for large $X$. Only finitely many fixed
ratios of scales and coefficients in (2) can occur. We have
$\gg Y/(\ln Y)^k$ centers. Deletions with $C_0=k+2$ affect
at most four times the number of deleted positions.

## 2. A finite projection bound

Here is the additive argument, including a quantitative exponent.
Work in a finite cyclic group. Suppose a bipartite graph has
vertex sets $U,V$ of size at most $N$, and a set of $P$ edges
$(x,y)$. Suppose the values of $x+y$ on edges number at most
$N$, while $a x+b y$ is injective on edges, for fixed positive
integers $a,b$. Write
$$
 \ell(c)=1+\lfloor\log_2 c\rfloor,\qquad
 \nu=\frac1{2+64(\ell(a)+\ell(b))}.
$$
Then
$$
                         P\ll_{a,b} N^{2-\nu}.               \tag{3}
$$
We give a direct proof to account for possible noninvertible
multipliers.

### Dense subgraph with small full sumset

Assume $P>0$, write $\delta=P/N^2$, and remove vertices on the
left of degree less than $\delta N/2$. At least $\delta N^2/2$
edges remain. Choose a uniform right vertex, padding to $N$
by isolated vertices, and let $S$ be its neighborhood. With
probability at least $\delta/4$ we have $|S|\ge\delta N/4$.
Call an ordered pair of left vertices bad if it has fewer than
$\theta N$ common neighbors, where $\theta=\delta^5/2^{16}$.
The expected number of bad pairs in $S$ is at most $\theta N^2$.
Thus we may take such a large $S$ with at most
$4\theta N^2/\delta\le\delta^2|S|^2/1024$ bad pairs.

Keep the vertices $U'\subseteq S$ with at most $\delta|S|/16$
bad partners in $S$. We retain at least half. Let $V'$ consist
of right vertices having at least $\delta|U'|/4$ neighbors in
$U'$. There are at least $\delta |U'|N/4\ge\delta^2 N^2/32$
edges between these parts, and $|V'|\ge\delta N/4$.
For each $x\in U'$ and $y\in V'$ there are at least
$\delta|S|/16$ neighbors $x'$ of $y$ in $U'$ good with $x$.
Each gives at least $\theta N$ choices of common neighbor $y'$
of $x,x'$. Hence each $x+y$ has at least $\delta^7N^2/2^{22}$
ordered representations
$$
                 (x+y')-(x'+y')+(x'+y)
$$
by three edge sums. Fix a pair $x,y$ for each output. Its first
and last sums recover $y',x'$, and different outputs use disjoint
lists of triples. Thus
$$
                      |U'+V'|\le 2^{22}N\delta^{-7}.
$$

### Dilates

Use $E=U'\cup(-V')$ and $R=|E-E|/|E|$. The
[triangle inequality for sumsets](six.md#2-an-upper-bound-for-translates-by-kt)
bounds $|U'-U'|$ by $|U'+V'|^2/|V'|$, and likewise with the
roles exchanged. Counting the two cross terms as well gives
$R\le2^{52}\delta^{-16}$. The same linked elementary argument
gives $|iE-jE|\le R^{i+j}|E|$ for nonnegative $i,j$, where
$iE$ denotes an iterated sumset.

Write $c\cdot E$ for individual multiples and put
$f(c)=|c\cdot E-E|/|E|$. For $d\in\{0,1\}$ and $l\ge1$,
$$
 f(2l+d)\le 2R^4 f(l).
$$
Indeed $(2l+d)\cdot E-E\subseteq(2l)\cdot E+dE-E$.
Use the triangle inequality with intermediate set $2\cdot E$.
The first difference $(2l)\cdot E-2\cdot E$ has size at most
$f(l)|E|$. The other set $2\cdot E+dE-E$ has size at most
$R^4|E|$, while $|2\cdot E|\ge |E|/2$ by cyclicity. As
$f(1)=R$, this proves $f(c)\le(2R^4)^{\ell(c)}$.
The edge outputs on the remaining graph are contained in
$a\cdot E-b\cdot E$. One more triangle inequality gives
$$
  \delta^2 N^2/32
     \le |a\cdot E-b\cdot E|
     \le f(a)f(b)|E|
     \le 2N(2R^4)^{\ell(a)+\ell(b)} .
$$
Substituting the bound for $R$ proves (3).

## 3. Applying the projection bound

Take any subset of the surviving centers. Write
$L_n=A_{n-1}$, $B_n=A_n$, $R_n=A_{n+1}$. Equation (2) gives
$$
         s R_n=(2s+r) B_n-2r L_n\pmod M .
$$
Use left vertex $x=(2s+r) B_n$ and right vertex $y=-2r L_n$.
Their sum is $sR_n$, whereas
$$
             r x+(2s+r)y=r(2s+r)a_n\pmod M .
$$
The latter values have multiplicity $O_{r,s}(1)$ on the entire
list because the $a_n$ are distinct positive integers below $2Y$
and $M\ge Y$. Keep one edge per output. Thus if $N$ is the
number of different labels among these three positions over
the chosen subset (before thinning), its number of centers is
$$
                     \ll N^{2-\nu}                          \tag{4}
$$
by (3) with $a=r,\ b=2s+r$. We may take the smallest $\nu>0$
from the finite list of possible pairs in Section 1.
Taking all centers gives the first bound in (1) with room to
spare whenever
$$
              0<\eta<\frac1{2-\nu}-\frac12 .
$$

## 4. Pair sums and differences

We need a little uniformity in (4). First thin the centers so
that all three $a_{n-1},a_n,a_{n+1}$ are individually injective
as functions of the center, keeping $Y^{1-o(1)}$ centers.
Only the first one needs attention. Apply the
[inverse totient estimate](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient)
at the next dyadic scale $Z\in[Y,2Y)$ with parameter
$(k+5)\ln\ln Z$. The exceptional count is
$O(Y/(\ln Y)^{k+5})$ and the remaining multiplicity is
$\exp(O_k((\ln\ln Y)^2\ln\ln\ln Y))=Y^{o(1)}$.
Keep a single center per value $a_{n-1}$.

For each of the slots $L_n,B_n,R_n$ count the multiplicity of
each label in that slot on this thinned list. Sort the centers
by the dyadic ranges of their three multiplicities, and retain
a largest class. It still contains $P'=Y^{1-o(1)}$ centers.
By (4) one slot takes
$$
                    j\ge Y^{1/(2-\nu)-o(1)}
$$
distinct values on this class. Call its set of values $T$.
If the multiplicities for that slot were in $[d,2d)$ on
the original thinned list, then $d\ge P'/(2j)$.

For **every** nonempty subset $T'\subseteq T$ we have
$$
                      |T'-A-A|\ge d |T'|/3.                 \tag{5}
$$
Indeed use all positions of the chosen slot on the original
thinned list whose label belongs to $T'$. For each such position
$i$ we get $A_i-2A_{i-1}=a_i$ with both endpoints retained.
There are at least $d|T'|$ positions, their $a_i$ are distinct
integers, and any residue can occur at most three times.

Put $D_-=|A-A|$. By the [minimal growth argument](six.md#2-an-upper-bound-for-translates-by-kt)
there is a nonempty $T'\subseteq T$ with
$|T'-A-A|\le(D_-/j)^2 |T'|$. Hence
$$
                    D_-^2\ge d j^2/3\ge P' j/6 .
$$
For $D_+=|A+A|$ the same argument gives a nonempty $E\subseteq T$
with $|E+A+A|\le(D_+/j)^2 |E|$. The triangle inequality with
intermediate set $-E$ yields
$$
             |T-A-A|\le
              |T+E|\,|E+A+A|/|E|\le D_+^3/j^2.
$$
Taking $T'=T$ in (5) gives $D_+^3\ge P'j^2/6$. These are the
claimed exponents. Excluding repeated positions from the sums
loses at most $|A|$ outputs and one may always form $|A|-1$
different sums with one fixed endpoint. Thus at least a constant
fraction remains. Only zero can be lost from the differences.

## 5. Current parity on the original columns

Take the smallest dyadic $M_0\ge Y$. For either choice of
sign, pick one pair of distinct endpoint positions per output
in (1) at this modulus. For an integer depth $Y\le K\le1.05Y$
each pair gives two allowed positions $i-K,j-K$, and the
weighted sums on them reduce to the chosen labels modulo $M_0$.
For each pair there are $\gg Y/\ln Y$ depths where $i-K$ is a
prime $3\bmod4$ and $a_{j-K}$ is even by the
[fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector).
Here the sign on the first position is positive. Summing over
pairs and bounding the count at each depth by the size of the
list shows that $\gg Y/\ln Y$ depths realize at least a constant
times $1/\ln Y$ of the list. At each such depth the outputs stay
distinct at every dyadic $K\le M\le 2^K$, since $M_0\le M$.

Consequently, for some absolute $\epsilon>0$, at unbounded
depths and all those moduli the number of odd-pairing differences
is at least $K^{3/4+\epsilon}$. The corresponding statement
for two positive terms has exponent $2/3+\epsilon$, possibly
at different depths. In particular both coefficients have
absolute value exactly one. The difference estimate at
[every sufficiently large depth](experiments/support/counts.md)
still has the lower exponent $3/4$ up to logarithmic factors.
These are sublinear lower bounds and do not prove irrationality.
