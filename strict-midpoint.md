# Visible strict returns at normalized error one half

The [replacement construction](strict-replacements.md) gives
small absolute errors but leaves open whether the outer levels
are visible. We obtain **visible** levels and an unconditional
normalized bound of $1/2$ on all three errors, at the cost of
more signs. The signs have bounded support. The key point is to
make each replacement err in a prescribed direction.

Write
$$
 a_i=\varphi(i)/2\quad(i\ge3),\qquad
 P_2=0,\quad P_i=2P_{i-1}+a_i,\quad
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\quad
 S=\sum_{i\ge1}\varphi(i)2^{-i}.
$$
For signed positions $n\in[K+3,2K+2]$ at depth $K$ put
$$
 F_j(y)=\sum_n y_n a_{n+j},\quad
 L_j(y)=\sum_n y_n P_{n+K+j},\quad
 T_j(y)=\sum_n y_n s_{n+K+j}.
$$
The level at depth $K+j$ is $m_j=1+v_2(L_j(y))$, with
signed normalized error $T_j(y)/2^{m_j}$. When $m_j\le K+j$,
the label modulo $2^{m_j}$ is the actual truncated column sum
modulo the same power, since the omitted prefix has factor $2^{K+j}$.

[Section 8](#8-backward-translation-gives-vanishing-errors-under-irrationality)
gives a bounded-support criterion with vanishing absolute errors.
See also the [exact rational minimum](strict-denominator.md).

## 1. Three depths

Fix $A>0$, an integer $D\ge0$, and $0<\rho<1$. At every large
integer scale $X$, for at least a fraction $1-\rho$ of all integer
depths $K\in[X,1.03X]$, the following holds simultaneously for
**every** $2\le m\le\lfloor\log_2 X\rfloor$. There are
$\gg X/\ln X$ vectors with pairwise disjoint supports for each $m$,
balanced unit signs, and at most $O_{A,D,\rho}(1)$ terms, with
$$
 \begin{gathered}
 F_0=1,\qquad F_1=\cdots=F_D=0,\qquad
 F_{K+1}=2^m-1,\qquad F_{K+2}=-2(2^m-1),\\
 (m_0,m_1,m_2)=(m,1,m+2),\\
 (T_0,T_1,T_2)=(2^{m-1},1,2^{m+1})-\varepsilon(1,2,4),
              \qquad 0\le\varepsilon\le X^{-A}.
 \end{gathered}                                                   \tag{1}
$$
The constants in the count may also depend on $A,D,\rho$.
For each vector the signed positions remain fixed across the three depths. In particular there is
a strict drop and exact recovery, $L_2=4L_0$, $T_2=4T_0$. At
$m=2$ the absolute entering error is at most two and the middle
error at most one. The normalized errors are positive and at most
$1/2$ in all cases. We may alternatively arrange
$-X^{-A}\le\varepsilon\le0$.

If $S$ is irrational, every vector in the first version has all
normalized errors strictly below $1/2$. If $S$ is rational,
every such vector at every sufficiently large scale has
$\varepsilon=0$. This is an exact boundary for (1). The
unconditional inequalities leave irrationality open. Section 7 gives
an equivalent test with a gap of at least $X^{-A}/4$ from equality.

## 2. Prescribed integer errors

More generally fix $d\ge1$ and $C_0\ge1$, and prescribe arbitrary
integers $|t_j|\le C_0 X$ for $0\le j\le d$. Write
$h=\lceil\log_2(C_0 X+1)\rceil$. With the same conclusions on
depths, support, balance and $F_0,\ldots,F_D$, we can require
$$
 \begin{aligned}
 F_{K+j+1}(y)&=2t_j-t_{j+1} &&(0\le j<d),\\
 L_j(y)&\equiv-t_j\pmod{2^{h+j}} &&(0\le j\le d),\\
 T_j(y)&=t_j-2^j\varepsilon &&(0\le j\le d),
               \qquad 0\le\varepsilon\le X^{-A}.
 \end{aligned}                                                     \tag{2}
$$
Constants may now also depend on $d,C_0$. Either direction of the
error is available, with a separate vector for each choice.
Every nonzero $t_j$ gives the exact visible level $1+v_2(t_j)$.
In particular (1) follows with $d=2$, $C_0=2$.

## 3. One-sided replacements

Suppose a finite set of indices has labels $x_i$ in an abelian group
and real values $r_i$. Sums of $k$ labels at distinct indices have
at most $V$ possibilities. Allow a blocking set of at most $b$
other indices. Except for at most
$$
                        2(2b+1)kV^{1/k}                         \tag{3}
$$
indices $i$, both of the following replacements are possible
after **any** such block. Express $x_i$ as a signed sum of at
most $2k-1$ labels at distinct indices outside the block and
different from $i$, with sum of coefficients one, and corresponding
signed real sum either at most $r_i$ or at least $r_i$, as requested.

Indeed treat each direction separately. On the indices failing
that direction choose one witnessing block apiece, drawing an edge
to each other failing index in the chosen block. Each induced
subgraph has average undirected degree at most $2b$, so $2b+1$
colors suffice by greedy deletion and reinsertion. In one color
all $k$-subset sums must differ. Otherwise cancel common indices
and **orient** the equality so the side with larger real sum
is on the left for a downward replacement. Solving for any index
on that side gives the desired replacement. For upward replacements
use the smaller side. Hence each color has size at most $kV^{1/k}$
by the binomial bound. This proves (3), a one-sided version of
[the replacement lemma](sparse-interpolation.md#1-a-replacement-lemma).

## 4. Balanced interpolation at the two sets of shifts

For the fixed shift list
$$
      \mathcal J=\{-K-1,-K,\ldots,-K+D\}\cup\{0,1,\ldots,d\}
$$
we use the [fixed-list interpolation argument](gap-lift.md#2-choosing-the-shifts-and-obtaining-integer-corrections).
We detail the uniformity in $K$ and the two modifications needed here.
For at least a fraction $1-\rho$ of depths we can realize every
integer target list of size $O_{C_0}(X)$ on this list by
$$
            \sum_i u_i(a_{i+j})_{j\in\mathcal J},
       \qquad \sum_i u_i=0,\qquad \sum_i |u_i|\le U,
          \qquad 2.42X\le i\le2.58X                             \tag{4}
$$
with integer coefficients. Both $U$ and $c_*>0$ are fixed, and
we can forbid any $c_* X/\ln X$ indices.

To see this, let $l=|\mathcal J|$ and $N=2^l$. Use a fixed
progression of primes $e_x=E+rx$ for $0\le x<N$, with
$E>10^5Nr$ arbitrarily large, by taking the last terms of a
longer progression from
[Green–Tao, Theorem 1.1](https://arxiv.org/pdf/math/0404188#page=2).
For the moment require all shifts distinct modulo each $e_x$.
The projection and prime isolation in the linked argument use
only this condition, $|j|\le2X$ and $i+j\asymp X$.
With $N$ replacing $2^{24}$, the binary projection works by
toggling the bit for the chosen shift, and the number of forbidden
classes at each other prime is at most $l+1$. The prime
progression has a fixed modulus, with interval and scale
comparable to $X$. Each forbidden index removes at most $N$
parameters, since each of the $N$ maps is injective. Thus the
isolation still provides $\gg X/\ln X$ primes when $c_*$ is
sufficiently small, uniformly in the reduced class.

[The prime difference calculation](sparse-interpolation.md#4-many-different-prime-differences)
then supplies all multiples up to $O_{C_0,l}(X)$ of a
bounded step size in each coordinate. Here the cost is bounded
in total absolute coefficient sum, and the mass is zero since
each step subtracts two representations with identical coefficients.
The possible least common multiples $L_0$ of the step sizes form
a fixed finite set, independently of $K$ and of the exclusions.

For each possible $L_0$ fix $l$ sufficiently large distinct
auxiliary primes $1\bmod 2L_0$, and impose distinctness of
the shifts modulo these primes as well. As in
[the residue correction](sparse-interpolation.md#5-getting-the-residues-right),
each coordinate can then be isolated modulo $L_0$ with value
$z$ provided $(1+2z,2L_0)=1$, by a single prime hit at that
coordinate. Take a **difference** of two such columns to give
any target residue and mass zero. At each odd prime dividing
$L_0$, at most two residues for the first $z$ are forbidden,
and the prime two poses no restriction. The auxiliary moduli are fixed,
so the prime number theorem in fixed progressions provides
$\gg X/\ln X$ choices for each hit. Decrease $c_*$ once to
allow all exclusions. The remaining target is handled by the
bounded steps, proving (4).

All primes used to enforce distinctness can be chosen so large that the sum of
$l^2/p$ over them is below $\rho/2$, first choosing the
progression, then bounding the steps, then choosing the auxiliary
primes. Each cross difference of shifts is $K+O_{D,d}(1)$ up to
sign, excluding just one residue per prime. Differences within a
block are fixed and smaller than every chosen prime. The union
bound therefore loses at most a fraction $\rho$ for large $X$.

## 5. Constructing the signs

Use as replacement indices $2.4X\le i\le2.6X$ and distinguish
a formal column $[i]$ from the physical position $n=i-1-K$.
All these positions stay legal through depth $K+d$. Let
$E[i]=[i+1]$. In (4) prescribe the values $t_j$ at $0\le j\le d$.
At $j=-K-1+r$, $0\le r\le D+1$, prescribe $b_r$ with
$b_0=0$, $2b_r-b_{r+1}=1_{r=0}$ for $0\le r\le D$.
These are bounded in terms of $D$. Consider the formal vector
$$
                 Y=(2-E)\sum_i u_i[i].
$$
It has mass zero and at most $3U$ signed copies with multiplicity.
It gives the required current values and increments, and the
prefix and tail recurrences give $L_j(Y)=-t_j$, $T_j(Y)=t_j$
exactly. The problem is its repeated coefficients.

Fix an integer $k>D+d+3+A$. Put $\Delta=X^{-A}/(6kU)$ and take
the labels on replacement indices
$$
 x_i=\left((a_{i-1-K+r})_{0\le r\le D},
         (a_{i+j})_{0\le j<d},
         P_{i-1}\bmod2^h,\ \lfloor s_{i-1}/\Delta\rfloor\right),
 \qquad r_i=s_{i-1}.
$$
For fixed $k$, the number of $k$-subset sums is
$O_k(X^{D+d+3+A})$. Indeed the two lists have $D+1+d$ integer
coordinates of size $O_k(X)$, the prefix has $O(X)$ possibilities
and the bin sum has $O_k(X^{1+A})$. Take $b=\lceil 10k(U+1)\rceil$.
Equation (3) excludes
$O(X^{1-\delta})$ indices for some fixed $\delta>0$.

In (4) avoid starting indices for which either $i$ or $i+1$
is excluded. All copies of $Y$ are now good. Replace each
positive copy downward and each negative copy upward, blocking
all original indices and all previously used indices apart from
the index being replaced. The blocking allowance suffices since
there are at most $3U$ copies. This gives distinct unit signs and
preserves the total mass, the two integer lists and the prefix
congruence. The bin coordinate bounds the absolute change per
copy by $2k\Delta$, hence the total by $X^{-A}$. The change has the
requested sign. The two recurrences now give (2) for every $j$. For upward error reverse
the directions.

After each successful construction exclude the used indices
from the replacement pool, recompute the exceptional list in
(3) on the remaining pool, and in (4) also avoid the used
indices and their predecessors. The exceptional bound is still
$O(X^{1-\delta})$ and each step costs only a bounded number of
new exclusions. This gives $\gg X/\ln X$ disjoint supports.

## 6. Equality versus strict inequality

We have
$$
       L_0(y)+T_0(y)
          = (S-3/4)\sum_n y_n 2^{n+K-1}.
$$
The multiplier is a nonzero integer by domination of the largest
power of two over the smaller ones, since the signs are distinct
and $F_0=1$. Thus for irrational $S$, the error $T_0(y)$
cannot equal the integer $t_0$. For rational $S$, all these errors
lie in a fixed lattice $q^{-1}\mathbb Z$ for some fixed positive
integer $q$. The bound $|T_0(y)-t_0|\le X^{-A}$ forces equality
eventually. Thus a strict inequality $\varepsilon>0$ within (1) on unbounded
scales would prove irrationality.

## 7. A polynomial separation detectable in a logarithmic window

There is a quantitative converse. If $S$ is irrational then on
unbounded integer scales $X$, at the same fraction of depths
and with bounded support, every target in (2) can be attained
with
$$
              X^{-A}/4\le\varepsilon\le X^{-A}.                 \tag{5}
$$
The opposite direction is also possible. For this assertion we
claim one vector for each target and direction. In particular
with $m=2$ in (1), the difference between the unconditional
upper bound and the irrationality test can be detected by reading
$O_A(\ln X)$ future values per position.

The idea is to get a signed sum very close to zero on a circle,
then translate the indices together to **double the displacement**
until it reaches the desired size. We do the integer corrections
after translation.

Put $H=\lceil\sqrt X\rceil$, $i_0=\lfloor2.45X\rfloor$,
$Q=2^H$ and $\alpha_X=2^{i_0-2-h}(S-3/4)$. At unbounded scales,
$$
    \|u\alpha_X\|_{\mathbb R/\mathbb Z}\ge1/(64Q)
                \qquad (1\le u<Q).                              \tag{6}
$$
Otherwise for all large $X$ choose $0<u<Q$ and an integer $p$
violating this inequality. At successive scales
$\alpha_{X+1}=c\alpha_X$, with $c\in\{2,4,8\}$ since $h$
increases by zero or one. Also $Q\le Q'\le2Q$.
Thus $|cp u'-p'u|<(8\cdot2+1)/64<1$. The rationals
$p/(2^{i_0-2-h}u)$ must eventually be identical, and converge
to $S-3/4$, a contradiction.

At such a scale choose a fixed integer $l>2(A+1)$ and consider
all $l$-subsets of the formal indices $[i]$ with
$i_0\le i<i_0+H$. Take the sums of $P_{i-1}+s_{i-1}$ modulo
$2^h$. These are distinct, since a difference is
$2^h u\alpha_X$ with $0<|u|<Q$ by binary uniqueness.
Two consecutive points in cyclic order have distance at most
$2^h/\binom Hl=o(X^{-A})$. Orient their difference so that
the signed sum is $-e$ modulo $2^h$, with
$$
             2^h/(64Q)\le e<X^{-A}/4.
$$
The difference is a balanced ternary vector of at most $2l$
terms. Translating every index forward by one doubles the sum
exactly before reduction. Stop at the first translate with
$X^{-A}/4\le 2^r e<X^{-A}/2$. Since $r\le H+O(1)$, this
vector $z$ still uses the allowed interval. Put $e_0=2^r e$.
It satisfies
$$
                 L_0(z)+T_0(z)\equiv-e_0\pmod {2^h}.
$$
In particular $b_j=T_j(z)+2^j e_0$ is an integer for all
$0\le j\le d$ by the recurrence. All $b_j$ are $O_{d,l}(X)$.

Use (4) and Section 5 to construct a correction on fresh indices.
Replace the targets $t_j$ by $t_j-b_j$, keeping the original
modulus $2^h$. Replace the prescribed current list by
$1_{r=0}-F_r(z)$ for $0\le r\le D$, solving the same triangular
recursion. All interpolation targets stay $O(X)$ since $D,d,l$
are fixed. Block the support of $z$ in the replacement pool and
avoid it and its predecessors in (4). Make the correction error
downward of size at most $X^{-A}/4$ by decreasing $\Delta$ by
a factor four. Upon adding $z$, the entering label is
$-t_0+b_0+L_0(z)\equiv-t_0\bmod 2^h$ and the increments are
correct because $2b_j-b_{j+1}=F_{K+j+1}(z)$. The resulting
vector satisfies (2) and (5). Reversing the initial orientation
and the replacement directions proves the other assertion.

For example, truncate $T_0$ after
$J=\lceil(A+2)\log_2 X\rceil$ terms per position. The resulting
$\widehat T_0$ differs from $T_0$ by
$O((X+J)2^{-J})=o(X^{-A})$. Thus an equivalent finite test asks
for the arithmetic conditions of (1) at $m=2$ and
$$
           X^{-A}/8\le 2-\widehat T_0\le 2X^{-A}
$$
at unbounded scales with a fixed bound on support. Under
rationality the lattice argument of Section 6 rules this out.
To check the three levels in (1) it suffices to read the last
four prefix terms at each endpoint. The test concerns a strict
improvement **near** the integer value two. It does not assert
that moving below one half by an arbitrary amount would exclude
all rational odd denominators.

## 8. Backward translation gives vanishing errors under irrationality

Under irrationality we can also target the midpoint with **vanishing**
absolute errors at the two outer depths. At the same scales (6)
with $C_0=2$, at least a fraction $1-\rho$ of depths $K$ work
simultaneously for every $2\le m\le\lfloor\log_2 X\rfloor$.
For each such $m$ we have a balanced ternary vector of bounded
support with
$$
 \begin{gathered}
 F_0=1,\qquad F_1=\cdots=F_D=0,\qquad
 F_{K+1}=-1,\qquad F_{K+2}=2,\\
 (m_0,m_1,m_2)=(m,1,m+2),\qquad
 (T_0,T_1,T_2)=(0,1,0)-\varepsilon(1,2,4),
                \qquad 0<\varepsilon\le X^{-A}.
 \end{gathered}                                                   \tag{7}
$$
The other direction is available as well. In particular **one**
such success on unbounded scales is equivalent to irrationality,
since rationality forces $T_0=0$ eventually by the lattice
argument, which is incompatible with the visible level. Indeed
when $S$ is rational, multiplying $L_0+T_0$ by a fixed integer
clearing the denominator of $S-3/4$ gives a multiple of $2^K$
by Section 6.

To prove the assertion, fix $m$ and take $l>2(A+1)$ as in
Section 7. Take all $l$-subsets of $\lfloor H/2\rfloor$ consecutive
formal indices starting at $i_0+2H$. Comparing the sums of
$P_{i-1}+s_{i-1}$ **modulo $2^m$** gives a difference of two
distinct subsets at circular distance at most $X^{-A}/4$ from
zero for large $X$. Translate this signed vector backwards one
unit at a time. Each step halves the displacement from zero
or gives a point that close to the midpoint, because the
previous point is a preimage under doubling.

If there were no such midpoint in $2H$ steps, the final distance
from zero, divided by $2^m$, would be at most $2^{-2H}$. However
the final sum divided by $2^m$ has the form
$$
                    u2^{h-m}\alpha_X,\qquad
               0<|u|<2^{\lfloor H/2\rfloor}.
$$
Since $0\le h-m=O(\ln X)$, this contradicts (6). At the
midpoint step orient the resulting balanced vector $z$ so that
$$
         L_0(z)+T_0(z)\equiv2^{m-1}-e_0\pmod{2^m},
                     \qquad 0<e_0\le X^{-A}/4.
$$
Irrationality excludes exact equality with the midpoint.

Use the correction of Section 7, now with
$(t_0,t_1,t_2)=(0,1,0)$ and $b_j=T_j(z)+2^j e_0$.
These $b_j$ are still integers since the midpoint is integral.
The correction has entering label $b_0$ modulo $2^h$. Thus
the combined label is $2^{m-1}$ modulo $2^m$, the prescribed
increments give $L_1=2L_0-1$ and $L_2=4L_0$, and the
downward error gives (7). This uses the same depth choices as
in Section 4, since changing the targets by bounded multiples
of $X$ affects only the cost of the final integer combinations.

As a finite test one may replace the last line of (7) by the
three stated levels and $|\widehat T_0|\le2X^{-A}$, using the
truncation of Section 7. This needs $O_A(\ln X)$ entries per
position, including those needed to check the levels. The
unconditional construction of Section 1 stays at the larger
error, near the integer $2^{m-1}$.
