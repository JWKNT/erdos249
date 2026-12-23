# Height one for a small nonzero current pairing

Set $B=K+3$, $a_n=\varphi(n)/2$ and
$$
 F_j(y)=\sum_n y_n a_{n+j}.
$$
We want the $K$ separate equalities $F_1=\cdots=F_K=0$ with
$F_0$ odd. The [earlier bound](bounded-gap.md) guaranteed a
nonzero $F_0=O(K\log K)$ at height $\exp(O(\sqrt K\log K))$.
Here the **same size of pairing is possible at height one**, on
much shorter support. We still cannot guarantee oddness.

## 1. Statement

Fix $\epsilon>0$. For all sufficiently large $K$ there are
$2^{\Omega_\epsilon(K\log K)}$ distinct ternary vectors $y$
supported on
$$
 K+3\le n\le(4+\epsilon)K\log_2 K
$$
satisfying
$$
 1\le F_0(y)\ll_\epsilon K\log K,\qquad
 F_1(y)=\cdots=F_K(y)=0 .
 \tag{1}
$$
In fact each vector fits in a translated block of length at most
$(1+\epsilon)K\log_2 K$. For some $r\ge0$ with all occupied
indices at least $B+r$, we also have
$$
 |F_{-i}(y)|\ll_\epsilon K\log K\quad(0\le i\le r),
 \qquad F_{-r}(y)\ \text{odd}.
 \tag{2}
$$
One can fix the value $F_0$, the block location and $r$ and still
have exponentially many choices, since these parameters have only
polynomially many possibilities. The vectors include
$\Omega_\epsilon(K\log K)$ independent directions modulo two
as shown below.

The proof compresses the values on a long sequence of rows to
intervals of length $O_\epsilon(K\log K)$ while retaining exact
values on the final $K$ rows. Ordinary pigeonholing on the exact
rows alone gives a weaker bound of order $(K\log K)^2$ on the
nonzero value. We use parity only to certify that the initial
sequence of rows distinguishes different binary inputs.

## 2. Counting images of boxes

Take $m\ge K$, $m=O(K\log K)$ and a matrix $A$ of $l$ distinct
shifts on $m$ consecutive columns, with $l\ll m$ and all
arguments between $3$ and $O(m)$. Let $u\ge1$ be integral.
For $D>0$ the number of points in $A[0,u]^m$ with pairwise
distance in the maximum norm at least $D$ is at most
$$
 \sum_{t=0}^{\min(l,m)}
    \binom lt\binom mt^{1/2}
    \left(\frac{C u m^{3/2}}{D\sqrt t}\right)^t ,
 \tag{3}
$$
where the $t=0$ term is one. Indeed the half-open cubes of side
$D$ centered on the points are disjoint. Their union lies in the
sum of $A[0,u]^m$ and a cube of that side. Expand its volume by
the [zonotope formula](parity.md#1-counting-parity-conditions-by-coefficient-size)
and divide by $D^l$. Choosing $t$ columns from $A$ and $l-t$
coordinate vectors leaves a $t$-row minor. For each fixed selection
of $t$ rows the sum of the absolute values of the minors over
the $t$ columns is at most $\binom mt^{1/2}$ times the row volume,
by Cauchy–Schwarz and Cauchy–Binet. The volume is at most
$(C m^{3/2}/\sqrt t)^t$ by [the singular value estimate](determinants.md#1-singular-values-and-row-volume).
This proves (3).

We use two consequences. First for $l=K$ and $D=1$, the number
of distinct images of integer points is at most
$$
 \left(\frac{C_1 u m^2}{K}\right)^K .
 \tag{4}
$$
Indeed $\binom Kt\le 2^K$ and $\binom mt\le(em/t)^t$. The
remaining bound $(C' u m^2/t)^t$ is increasing up to
$t=K$ for large $K$, by logarithmic differentiation.
Absorb $K+1$ and $2^K$ in the constant.

Second, for every $\eta>0$ there is $C_\eta$ such that for
$D=C_\eta um$, the entire image admits a cover by at most
$2^{\eta m}$ cubes of radius $D$ in the maximum norm. Choose a
maximal separated set. By (3) and the binomial estimate above,
the $t$-th summand for $t\ge1$ is at most
$$
 \left(\frac{C_2}{C_\eta}(m/t)^2\right)^t .
$$
Its logarithm is at most $O(m C_\eta^{-1/2})$ by maximizing over
positive real $t$. Taking $C_\eta$ sufficiently large and absorbing
the number of terms proves the covering bound. The constants may
depend on the fixed bounds for $l/m$ and the arguments divided by $m$.

## 3. Reading backwards to the first discrepancy

Use $u=1$,
$$
 m=\lceil(1+\delta)K\log_2 K\rceil,\qquad J=3m,
$$
with $0<\delta<\epsilon/4$. For binary inputs $z$ of length $m$
write
$$
 A_t(z)=\sum_{i=0}^{m-1}z_i a_{B+t+i}.
$$
Record the exact integer values for $J\le t<J+K$ and the index
of a covering cube for the block $0\le t<J$. Assign ties by any
fixed rule. By (4) and the covering estimate the number of records
is at most
$$
 2^{K\log_2 K+O(K\log\log K)+\eta m}.
$$
Choose $\eta<\delta/(2(1+\delta))$. Thus some record has
$2^{\Omega_\epsilon(m)}$ inputs, choosing $\delta$ in terms of
$\epsilon$. Subtract one fixed input in this record from all
the others. Each resulting nonzero ternary vector $w$ has
$$
 A_t(w)=0\quad(J\le t<J+K),\qquad
 |A_t(w)|\le 2C_\eta m\quad(0\le t<J).
 \tag{5}
$$

The map to $(A_t)_{0\le t<J}$ is injective modulo two by
[the binary rank bound](binary-rank.md). Apply its general
inequality (1) with starting point $B$, shift degree $m-1$ and
right endpoint $B+J-1$, then transpose the matrix. Indeed
$B+J-1\ge2B+m-1+\lceil2(m-1)/3\rceil$ for large $K$.
Thus some $A_t(w)$ in (5) is odd.

Let $t_*$ be the **largest** $t<J$ with $A_t(w)\ne0$, and $t_o$
the largest one with $A_t(w)$ odd. Put
$$
 y_{B+t_*+i}=\operatorname{sgn}(A_{t_*}(w))w_i
 \quad(0\le i<m)
$$
and use zero elsewhere. Then (5) proves (1), since the next $K$
entries after $t_*$ are all zero. The indices end before
$B+4m\le(4+\epsilon)K\log_2 K$. Taking $r=t_*-t_o$ proves (2).
For a fixed $t_*$ the reductions of the outputs modulo two
remain pairwise distinct. Indeed the input differences relative
to a fixed binary vector are distinct modulo two, and a sign
change has no effect there. Fixing $t_*,F_0,r$ costs a polynomial
factor. A binary space of dimension $d$ has only $2^d$ points,
proving the dimension assertion too.

In particular rationality of $S$ would force $t_o<t_*$ **for
every pair of inputs with the same exact record** at large $K$,
even without asking for the covering cube. Otherwise the translated
vector has odd $F_0$ and polynomial weighted cost, contrary to
[the rational obstruction](parity.md#3-why-this-stops-short-of-irrationality).
Conversely a pair with $t_o=t_*$ at unbounded $K$ would suffice for
irrationality. The proof does not establish that equality.

## 4. A primitive block

One may keep the ternary conclusion but ask for the stronger
property
$$
 \gcd(F_0,F_{-1},\ldots,F_{-t_*})=1
 \tag{6}
$$
by changing $J$ to $32m$ and replacing $4+\epsilon$ in the support
bound by $33+\epsilon$, taking $0<\delta<\epsilon/33$. In fact
[integer interpolation](interpolation.md#5-linear-support-and-uniform-cost)
now gives surjectivity of the transpose of the earlier matrix over
the integers as $B+J-1\ge\max(2B+5m,32m)$. Thus the gcd of the
entries $A_t(w)$ for $0\le t<J$ equals the gcd of the entries of
$w$, which is one. All later entries through $J-1$ after $t_*$
vanish. The rest of the argument is unchanged.

This gives a primitive block before the zeros. Taking a Bézout
combination of translations through this block could destroy the
zeros at the far end. Section 6 uses a different construction to
keep them.

## 5. A short nonzero vector as an integer adjustment

For any fixed $a>0$ we can also take $m=\lceil(1+1/a+\delta)K\rceil$
with fixed $\delta>0$ and $u=\lceil K^a\rceil$, using integer
inputs from $[0,u]^m$. Use $J=3m$ as in Section 3. The earlier
rows are injective over the reals by binary rank. The number of
records has logarithm at most $(1+a)K\log K+O_{a,\delta}(K)$,
whereas the number of inputs has logarithm at least
$(1+a+a\delta)K\log K$. Thus we obtain support ending at
$B+4m-2$, peak at most $u$, all $K$ future zeros and
$1\le F_0\ll_{a,\delta} K^{1+a}$. Here we use just real
injectivity. We need no assertion on the parity of this vector.

Here is why having even a single nonzero small value is useful.
Use any fixed set of homogeneous integer constraints, with an
integer functional $F_0$ on the solutions. Suppose a vector $v$
satisfying them has $F_0(v)=t>0$. Suppose other solutions $w$
of peak at most $H$ have $|F_0(w)|\le M$, and let $d$ be the gcd
of all these values together with $t$. Then every multiple $m'$
of $d$ is realized by an integral solution of peak at most
$$
 (t/d-1)H+\left(\frac{|m'|}{t}+\frac M d\right)\|v\|_\infty .
 \tag{7}
$$
Indeed, in the group modulo $t$ the residues of $\pm F_0(w)$
generate the subgroup of order $t/d$. Reach $m'$ modulo $t$
using at most $t/d-1$ signed summands by taking a shortest path,
which cannot repeat a residue. Add an integral multiple of $v$
to make the equality exact. Its multiplier has magnitude at
most $|m'|/t+M/d$, proving (7).

For instance, on the support of Section 1 let $d(H)$ be the gcd
of the current pairings of all vectors satisfying the future zeros
with peak at most $H\ge1$. Then $d(H)\mid t\ll_\epsilon K\log K$
for one fixed ternary value $t$. For $H'\ge H$ we have
$d(H')\mid d(H)$. In particular, over the **entire** range of
heights the divisor can change only $O(\log K)$ times. By (7)
one can realize $d(H)$ itself at peak $O_\epsilon(H(K\log K)^2)$,
since $M\ll_\epsilon H(K\log K)^2$. The divisor is odd exactly
when there is an odd pairing at peak at most $H$. This observation
does not locate the transition to odd values.

## 6. A unit at the cost of the parity count

Let $0\le g\le K$, $k=K+g$. There are absolute constants $C,C'$
such that on $B\le n\le 100K$ one can achieve
$$
 F_0(y)=1,\qquad F_{g+1}(y)=\cdots=F_{g+K}(y)=0,\qquad
 \|y\|_\infty\le C' K^{11/10}(Ck)^{k/(g+1)}
 \tag{8}
$$
for all sufficiently large $K$. The first $g$ future shifts are
left free. For $g\asymp K$ the peak is polynomial. For
$g=\lceil\log_2 K\rceil+C_0$ with a sufficiently large absolute
$C_0$, it is $2^{K-\Omega(K/\log K)}$. This improves the
[parity count](parity.md#2-translating-the-test-while-keeping-one-fixed-matrix)
to an exact unit with only polynomial loss. It does not prescribe
the binary residue of the gap.

Take columns $B,\ldots,R$ with $R=32(K+2g+1)$, numbering
$m_0=R-B+1$ columns. Use the matrix $A$ of the $k$ rows
$F_{g+1},\ldots,F_{K+2g}$. By
[integer interpolation](interpolation.md#5-linear-support-and-uniform-cost),
these rows with the $g+1$ earlier rows $F_0,\ldots,F_g$ have
full rank over every prime field. By (4), with $K,m$ there
replaced by $k,m_0$ and $m_0=O(k)$, the integer inputs
$[0,H]^{m_0}$ have at most $(C_3 Hk)^k$ different images under $A$.
Also record the index of one covering cube of radius $O(Hk)$
for $F_0,\ldots,F_g$, as in Section 2. This costs at most
$2^{O(m_0)}$ possibilities, absorbed by increasing $C_3$.
Set $H=\lceil(Ck)^{k/(g+1)}\rceil$ with $C>C_3$. Some fiber has
size at least
$$
 \frac{(H+1)^{m_0}}{(C_3 Hk)^k}>(H+1)^{m_0-k-g-1}.
$$

Fix any prime $p$. The reductions of **all** peak-$\le H$
integer vectors in $\ker A$ whose first $g+1$ values are at most
twice this radius in magnitude span a space $V$ over $\mathbb F_p$
of dimension $d_p$. Projection onto some $d_p$ coordinates is
injective on $V$. The same projection, over the integers, is
injective on the fiber. Otherwise a nonzero difference, divided
by the largest power of $p$ common to its coordinates, still
belongs to $\ker A$, meets both bounds, and violates injectivity
on $V$. Consequently the fiber has size at most $(H+1)^{d_p}$.
Thus $d_p>m_0-k-g-1$ for **every** prime $p$, without needing
$H$ to be a prime power.

It follows that the gcd of all $F_i(w)$ over $0\le i\le g$
and all such short vectors $w$ is one. Any common prime would
put $V$ inside the full kernel of dimension $m_0-k-g-1$.
For each $w,i$ translate the column indices forward by $i$.
Its current value becomes $F_i(w)$ and the required $K$ future
zeros of (8) persist. The support ends at $R+g\le100K$ and
$|F_i(w)|\ll HK$. For the adjustment $v$ in (7) use Section 5
at depth $k$, with $a=1/10$, $\delta=1/8$. The construction there
starts at $k+3\ge B$, ends before $100K$, and gives $t\ll K^{11/10}$,
$\|v\|_\infty\ll K^{1/10}$, with every future pairing through $k$ zero.
Now (7) gives (8) with $d=m'=1$. Replacing $1/10$ by any
smaller fixed $a>0$ gives a prefactor $O_a(K^{1+a})$ if the
support endpoint is allowed to be $O_a(K)$.

The unresolved case of interest is $g=0$ with a peak small
compared with $2^K$ after accounting for weighted cost. In (8)
the exponential bound is useful only when a gap is allowed.
