# Sparse strict returns at prescribed precision and exponential accuracy

Put $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$
and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. At depth $K$ a sign on
center $i$ has physical position $i-1-K$. Write
$$
 P(y)=\sum_i y_i P_{i-1},\quad T(y)=\sum_i y_i s_{i-1},\quad
 F_j(y)=\sum_i y_i a_{i-1-K+j},\quad A_j(y)=\sum_i y_i a_{i+j}.
$$
Use integer scales $X$, centers in $[2.4X,2.7X]$ and depths
$K\in[X,1.03X]$. All output vectors have distinct positions,
coefficients in $\{0,1,-1\}$ and total mass zero.

## 1. Result

Fix an integer $D\ge0$ and $0<\rho<1$. There is a constant $c>0$.
Write
$$
 N=\lfloor X/\ln X\rfloor,\quad
 H=m+t+\lceil\log_2 X\rceil,\qquad
 k=\left\lceil\frac{H}{1+\ln(N/H)}\right\rceil .
$$
Use **all** integers $m\ge2$, $t\ge1$ with $H\le cN$.
For every large $X$ one can choose a set of at least a fraction
$1-\rho$ of the depths, independently of these parameters.

**Unconditional integer correction.** At each chosen depth we
can prescribe the current values $F_0,\ldots,F_D$, the two
increments $A_0,A_1$, and an integer $b$, each of absolute
value at most $kX$, and obtain
$$
      P(y)\equiv-b\pmod {2^m},\qquad
      |T(y)-b|\le 2^{-t},\qquad
      |\operatorname{supp}y|\ll_{D,\rho} k.                   \tag{1}
$$
Either weak sign of $T(y)-b$ is possible. In the rational case
this error vanishes when $t$ is large enough. The integer
correction alone makes no claim of a small nonzero normalized
error at a visible split.

**Half a modulus further.** If $S=\sum_{i\ge1}2^{-i}\varphi(i)$
is irrational, at unbounded $X$ the same conclusion holds for
all the above data simultaneously with
$$
   P(y)\equiv 2^{m-1}-b\pmod {2^m},\qquad
             2^{-t}/16\le |T(y)-b|\le 2^{-t}                  \tag{2}
$$
and either strict sign. Simultaneity allows different vectors
for different data. Under irrationality one can also keep the
residue $-b$ in (1) and attain this two-sided error interval.

In particular take $b=0$, $F_0=1$, $F_1=\cdots=F_D=0$,
$A_0=-1$ and $A_1=2$. With the same signed positions throughout,
the three consecutive labels and real errors are
$$
          (P,2P-1,4P),\qquad (T,2T+1,4T).
$$
By (2) the levels are **exactly $m,1,m+2$**, all visible, and
the normalized errors at both ends agree and have magnitude at
most $2^{-m-t}$. The current pairing is exactly one.

A single such strict midpoint success at unbounded scales with
$m+t\to\infty$ would prove irrationality. Indeed
$$
              P_{i-1}+s_{i-1}=2^{i-2}(S-3/4).                \tag{3}
$$
For rational $S$ of odd denominator part $q$, this forces
$q(P(y)+T(y))\in2^m\mathbb Z$ here for large $X$. Hence (2)
would imply $|T(y)-b|\ge 2^{m-1}/q$. We have not shown that
the midpoint successes occur unconditionally.

For example if $m+t\le X^{1-\epsilon}$ the support is
$O_{\epsilon,D,\rho}(1+(m+t)/\ln X)$. At $m=t=\lfloor\sqrt X\rfloor$
this gives $O(\sqrt X/\ln X)$ positions. At any fixed multiple
of logarithmic precision and accuracy it gives bounded support.
These estimates extend the [fixed-support result](strict-midpoint.md#8-backward-translation-gives-vanishing-errors-under-irrationality).
The key is to switch many copies of a bounded correction together.
Replacing each coefficient separately at the requested precision
would multiply the costs of the initial signs and the correction.

## 2. A supply of disjoint switches

Use the [balanced integer interpolation lemma](strict-midpoint.md#4-balanced-interpolation-at-the-two-sets-of-shifts)
with the fixed shift list
$$
        \mathcal J=\{-K-1,\ldots,-K+D\}\cup\{0,1,2\}.
$$
This gives the asserted depth set. At each depth every integer
list indexed by $\mathcal J$ of size $O_D(X)$ per entry is
represented by a balanced bounded sum of columns
$(a_{i+j})_{j\in\mathcal J}$ with $i\in[2.42X,2.58X]$.
We can exclude a sufficiently small constant times $N$ indices
in advance. Constants may also depend on a fixed multiplier
for the allowed list size.

We can make this representation ternary on nonconsecutive
sites, enlarging the interval to $[2.41X,2.59X]$. In the latter
interval, with the exclusions and their neighbors removed, label
a site by its integer list and a final coordinate one. Let
$l>2|\mathcal J|$ be a fixed integer. Outside $O(X^{1/2})$
sites each label can be replaced by at most $2l-1$ signed labels
on other nonconsecutive sites, even after blocking any fixed
bounded number of additional sites. Indeed for every exception
fix a witnessing block. Color the exceptions with a bounded
number of colors so that no two in one color block each other
or are consecutive. This is possible since every induced graph
has bounded average degree. In one color all $l$-subset sums of
labels are distinct, by cancelling a collision and solving for
one remaining site. There are $O_l(X^{|\mathcal J|})$ possible
sums, giving the claimed bound.

Avoid these exceptions in the original integer interpolation.
Replace each signed copy, blocking all other original sites and
all previous replacements with their neighbors. The required
blocking bound is fixed by the original coefficient bound and
$l$. This preserves the mass and the whole list. Decrease the
exclusion allowance by a fixed factor to pay for neighbors.
In particular we can repeat the construction a small fixed
multiple of $N$ times so that all the sites and their immediate
successors are disjoint.

Let $E[i]=[i+1]$ on formal sites. Start with the balanced
ternary vector $u$ just obtained, then allow the change
$$
                u\longmapsto (E-1)u,\qquad
                   \text{difference } (E-2)u.
$$
Both choices are balanced and ternary. Writing
$B_j=\sum_i u_i a_{i+j}$, the changes are
$$
 \begin{aligned}
     \Delta T&=-B_0,\qquad \Delta P=B_0,\\
     \Delta A_j&=B_{j+1}-2B_j\qquad (j=0,1),\\
     \Delta F_j&=B_{-K+j}-2B_{-K-1+j}\qquad(0\le j\le D).
 \end{aligned}                                                   \tag{4}
$$
Thus we can prescribe any changes of size $O(X)$ in
$(T,A_0,A_1,F_0,\ldots,F_D)$ with integer entries. Set
$B_0=-\Delta T$, $B_{-K-1}=0$ and solve forward in each list.
Every such change has $\Delta P=-\Delta T$ exactly.

## 3. Many copies of one correction

We prove (1) even with $CkX$ in place of $kX$ in all target
bounds for any fixed $C$, and tolerance $2^{-t-8}$. We may
exclude any sufficiently small constant times $N$ sites.
Here $c$ and the implied support constant may depend on $C$.

Let $v$ be the integer target in the coordinates of (4),
with first component $b$. Write $v=kv_1+v_2$ by rounding
componentwise, so $|v_1|_\infty\le CX+1$ and
$|v_2|_\infty\le k$. Use $R=\lfloor c_1 N\rfloor$ disjoint
blocks, each containing two disjoint switches from Section 2,
one for $v_1$ and the other for $v_2$. Here $c_1>0$ is a
sufficiently small constant. Start all switches in their
initial state. A block is thus a bounded balanced ternary vector.

Consider sums over $l_0=Jk$ distinct blocks, $J$ a large fixed
integer. Record the $D+3$ exact $F,A$ coordinates, $P\bmod 2^m$
and the bin of the real number $T$ at width $2^{-t-8}$.
All integer coordinates and $T$ are $O(l_0 X)$, so the number
of records is
$$
          O((1+l_0 X)^{D+4}2^{m+t+8})\le \exp(C_D H)
$$
for large $X$, with $C_D$ independent of $J$ and $c_1$.

Some two subsets have equal records and at least $k$ blocks
on each side of their difference. Indeed otherwise each record
has at most
$$
          \sum_{j<k}\binom{l_0}{j}\binom{R-l_0}{j}
                 \le 2^{l_0}(eR/k)^k
$$
representations, by comparing with one fixed subset for that
record. But $\binom{R}{l_0}\ge(R/l_0)^{l_0}$. The logarithm of
the ratio of this lower bound to the displayed upper bound is
at least
$$
 k\big((J-1)\ln(R/k)-J\ln(2J)-1\big)>C_D H .                \tag{5}
$$
For clarity $k\le 2H$ and $k(1+\ln(N/H))\ge H$. First take
$J>4C_D+10$. Then take $c$ sufficiently small that
$\ln(N/H)\ge\ln(1/c)$ absorbs the fixed constants in (5),
using $R/k\ge c_1 N/(4H)$ and ensuring $l_0<R/2$.

Subtract the two subsets, cancelling common blocks. This gives
zero $F,A$ coordinates, $P\equiv0$ and an error of magnitude at
most $2^{-t-8}$ in $T$. Orient the subtraction for the desired
weak sign. On the positive side activate $k$ switches of type
one and one of type two. They occupy disjoint sites, including
when both types are used in one block. By (4) the change is
exactly $v$, with $P$ changing by $-b$. This proves (1) at
the stated cost. It also shows why a factor of $k$ in the allowed
size of the targets costs only a constant factor in support.

## 4. Two small signed sums under irrationality

Put $U=\lfloor X/100\rfloor$, $i_0=\lfloor2.61X\rfloor$,
$Q=2^U$, and
$$
        \alpha=2^{i_0-2-\lfloor U/4\rfloor}(S-3/4).
$$
If $S$ is irrational there are unbounded integer $X$ with
$$
       \|u\alpha\|_{\mathbb R/\mathbb Z}\ge 1/(64Q)
                           \qquad(1\le u<Q).                   \tag{6}
$$
Indeed if this fails for all large $X$, take witnesses $u,u'$
and nearest integers $p,p'$ at consecutive scales. There
$\alpha'=a\alpha$ with $a=2,4$ or $8$, and $Q\le Q'\le2Q$.
Then $|apu'-p'u|\le (16+1)/64<1$. Dividing $p/u$ by the
defining power of two would give the same rational at all
large scales, converging to $S-3/4$, a contradiction.

Fix such a scale. From (3), a signed combination on the sites
$i_0,\ldots,i_0+\lfloor U/2\rfloor-1$ has
$$
       (P+T)/2^m=u\,2^{\lfloor U/4\rfloor-m}\alpha,
       \qquad u=\sum_i y_i 2^{i-i_0}.
$$
For any nonzero ternary combination $0<|u|<2^{U/2}$, and
$m\le\lfloor U/4\rfloor$ eventually. Thus (6) bounds its
circular distance from an integer below by $1/(64Q)$.
On shifting any combination one step forward, its $P+T$
doubles exactly.

In this initial interval or any translate, use just the sites
with even offset from the start. Among subsets of a common size
$J_0 k$ we can subtract two to get a nonzero balanced combination
whose $P+T$ is within $2^{-t-10}$ of zero modulo $2^m$.
Indeed $\binom{\lfloor U/4\rfloor}{J_0 k}>2^{m+t+10}$ for
a sufficiently large absolute $J_0$, by the binomial lower
bound used in (5) and $N=o(U)$. Pigeonhole on the circle.
This choice of $J_0$ is independent of the constants in
Sections 2 and 3.

First do this in the translate by $2U$ and shift backward a
step at a time. Each step either halves the signed displacement
from zero modulo $2^m$ or puts the value within half the previous
distance of $2^{m-1}$. If the latter never occurs in $2U$
steps, at the initial interval the circular distance after
division by $2^m$ is below $2^{-2U}$, contradicting (6).
Stop the first time we are near $2^{m-1}$. Call the result
$z_1$. Its sites all have the same parity.

Independently do the subtraction in the initial interval and
shift **forward**, using a first shift of zero or one to
give the opposite site parity to $z_1$. Continue by two steps
at a time. The absolute displacement from zero grows by a
factor of four until it first reaches $2^{-t}/8$, so it ends
between $2^{-t}/8$ and $2^{-t}/2$ with no wraparound.
This happens within $2U$ steps by (6), since the original
absolute displacement was at least $2^m/(64Q)$. Orient the
answer $z_2$ in the desired direction. The two parities make
the supports disjoint even if the intervals overlap.

All these sites lie in $[2.6X,2.65X]$. The sum $z=z_1+z_2$
has $O(k)$ signs and
$$
     P(z)+T(z)\equiv 2^{m-1}+e\pmod {2^m},\qquad
              2^{-t}/9\le |e|\le 3\cdot2^{-t}/4 .             \tag{7}
$$
For the version near zero simply use $z_2$.

## 5. Final correction and finite test

At every allowed depth subtract the $F,A$ values of $z$ from
the prescribed ones. For the $T$ target in Section 3 use
$$
                     b'=b-T(z)+e .
$$
This is an integer by (7), and all these targets have magnitude
$O_D(kX)$, with a constant depending only on $D,J_0$. Choose
the constants in Section 3 with this allowance. Its output $w$
is supported below $2.6X$. Adding gives
$$
 \begin{aligned}
  P(z+w)&\equiv P(z)-b'\equiv 2^{m-1}-b\pmod {2^m},\\
  T(z+w)&=b+e+O(2^{-t-8}),
 \end{aligned}
$$
with implied constant one, giving (2) with the desired sign.
All current values and increments are exact. The version with
$z_2$ alone works identically with the midpoint replaced by zero.

To make the strict test finite use $b=0$ and the other special
targets in Section 1. Truncate each $s_{i-1}$ after
$J=t+3\lceil\log_2 X\rceil$ entries. For a vector of the
asserted size the total error is
$O(k(X+J)2^{-J})=o(2^{-t})$ uniformly. Use the finite window
$$
            2^{-t}/32\le |\widehat T|\le 2^{1-t}.
$$
Equation (2) passes this test and any success has true
normalized error $O(2^{-m-t})$. Checking one proposed vector
uses $O(k(m+t+\log X))$ totient entries, including the $m$
preceding entries per center. This count concerns verification
and gives no bound on how quickly one can find the vector.
