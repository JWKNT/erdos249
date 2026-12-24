# Close pairs and exact copies of binary digits

Write
$$
 \begin{aligned}
 S&=\sum_{n\ge1}2^{-n}\varphi(n),\\
 a_n&=\varphi(n)/2,\qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 P_i=\sum_{v=3}^i 2^{i-v}a_v,\qquad A_b(i)=P_i\bmod 2^b.
 \end{aligned}
$$
For large integer $X$ use
$$
 \begin{gathered}
 J=[2.4X,2.7X]\cap\mathbb Z,\quad L=\ln X,\quad B=\ln L,
 \quad k=\lfloor2B\rfloor,\quad E=2^k/B,\\
 h=\lfloor c\sqrt L\rfloor,\qquad T=\lfloor e^{h/4}\rfloor,
 \qquad N=\lceil XB/2^k\rceil ,
 \end{gathered}
$$
with the small absolute constant $c$ of the
[affine estimate](affine-pairs.md).
Join different $i,j\in J$ when $A_k(i)=A_k(j)=0$ and
$|s_i-s_j|<E$. For $i<j$ put
$$
 U(i,j)=\frac{P_j-2^{j-i}P_i}{2^{j-i}-1},
 \qquad Q(i,j)=\operatorname{den} U(i,j)
$$
in lowest terms. A gap $g$ counts if some edge of length $g$
has $Q>1$ and $\operatorname{ord}_{Q}(2)=g$.

**Dichotomy.** If at most $T$ different gaps count, then both
conclusions below hold.

1. After removing $O(N)$ vertices, every connected component
   with an edge is a clique. Its edges have a single value of
   $U$. Every remaining edge satisfies
   $$
          A_{k+T+1}(i)=A_{k+T+1}(j),\qquad
          |s_i-s_j|<\frac{2E}{2^{T+1}-1}.                    \tag{1}
   $$
   This applies to all edges at the original tolerance $E$,
   including those crossing a bin boundary.
2. The binary digits of $S$ at positions in $J$, numbered after
   the binary point starting with one, can be written using
   $O(X/T)$ copy instructions and
   $X L^{-2\ln2+o(1)}$ literal digits at most. A copy instruction
   specifies an interval and a positive distance $r$. At each
   position in the interval it copies the digit $r$ places
   earlier, working from left to right. Including all instructions,
   the entire description costs at most
   $$
                          X L^{-2\ln2+o(1)}\quad\text{bits}.    \tag{2}
   $$
   No digit from outside $J$ is needed. Use the terminating
   expansion for dyadic rationals.

This is an unconditional implication at each large scale.
More than $T$ different full-order gaps at unbounded scales
would imply irrationality by the
[two-gap test](large-odd-pairs.md#6-a-concrete-target-using-two-gaps).
Under rationality the close tails are eventually identical
on each edge. Indeed for the odd part $q$ of the denominator,
$qs_i$ is eventually integral and $qs_i\equiv-qP_i\pmod{2^k}$
throughout $J$. Since $qE<2^k$, the difference vanishes.
Then $U(i,j)=s_i$ has reduced denominator $q$ and at most
one gap counts. We do not know how to rule out (1) or (2)
for the actual sequence.

## 1. Removing exceptional gaps

For any fixed gap $g>0$, at most $O(Xe^{-h/2})$ pairs in $J$
at that gap have $|s_i-s_j|<E$, uniformly in $g$. Use the
[single-line bound](forward-windows.md#2-proof-by-separating-the-possible-gaps)
since $E<Xe^{-100h}$ for large $X$. Delete both endpoints
of all edges at any of those full-order gaps and at every gap
$1\le g\le T$. The bound is uniform, so the gap list may be
selected from the data. Under the hypothesis at most
$$
                     O(TXe^{-h/2})=O(Xe^{-h/4})=o(N)
$$
vertices are lost. Keep this graph for the arguments below.
All its edges have gap at least $T+1$ and fail full order.

Partition the remaining vertices with $A_k=0$ by
$\lfloor s_i/E\rfloor$. There are $O(N)$ bins since
$s_i\le(i+2)/2$. Each bin is a clique. By the
[triangle theorem](three-close.md#1-the-triangle-theorem),
the points $(2^v,P_v)$ of a bin of size at least three lie on
one line. Indeed every additional point is collinear with the
first two, since $E<2^k$. For a bin of size at least two write
the line as
$$
                     P_v+U=\gamma 2^v .                       \tag{3}
$$
All edges in it have this $U$. In particular $U$ has odd
denominator, and
$$
            s_v-U=2^v(S/2-3/8-\gamma)
$$
because $P_v+s_v=2^v(S/2-3/8)$.

## 2. Sharpening every surviving edge

In each bin remove its earliest and latest vertices. By (3)
the tails in a bin are monotone in the index, so those two
vertices also realize the minimum and maximum tail values.
These extra deletions cost $O(N)$. To prove the claims about
survivors we can still use all the vertices of the bins as
witnesses in the graph of Section 1.

For each remaining $v$ with $A_k(v)=0$, let $u<v<w$ be the original earliest
and latest vertices of its bin. Equations (3) and
$$
            P_u+U=\frac{P_v-P_u}{2^{v-u}-1}
$$
give $P_v+U\equiv0\pmod{2^{k+T+1}}$, using divisibility
of $P_v-P_u$ by $2^k$ and $v-u\ge T+1$. Congruences of
rationals here use inverses of odd denominators. Also
$$
             |s_v-U|=\frac{|s_v-s_w|}{2^{w-v}-1}
                      <\frac{E}{2^{T+1}-1}.                   \tag{4}
$$

Suppose a remaining edge joins vertices in different bins.
Order its endpoints by tail value, say $s_x<s_y$. A removed
maximum in the lower bin has tail in $[s_x,s_y]$, so it
forms a triangle with $x,y$ in the graph of Section 1. Thus
the edge has the lower bin's $U$. The removed minimum in
the upper bin gives the same conclusion there. Moreover both
lines coincide since the edge and either bin share a point
and have the same intercept. This argument includes ties at
an extremum since a survivor is distinct from the removed
witness.

Consequently (3) holds with a single line along each component
with an edge. The congruence and (4) give (1) for **any** two
of its vertices. Their distance in tail value is below $E$,
so the component is complete. The same proof of (1) works
on any one fixed class of $A_k$ in place of zero, with the
same bound on full-order gaps and deletion cost in that class.

## 3. Exact copies from one bin

Use the bins of Section 1, before the extra deletions of
Section 2. For the digit argument discard indices below
$\min J+k+1$ before forming the bins. This costs only $k+1$
vertices. Consider a bin with at least three vertices, first
$i$ and last $j$. Put $g=j-i$. Let $Q$ be the reduced
denominator of its common $U$. Set $r=1$ if $Q=1$ and
$r=\operatorname{ord}_Q(2)$ otherwise. Every gap in this
bin is a multiple of $r$ and at least $2r$, since none has
full order and all gaps exceed $T$. In particular $g\ge4r$.

The reduced denominator of $(P_i+U)/2^k$ is still $Q$.
Indeed $P_i+U=(P_j-P_i)/(2^g-1)$ and $2^k\mid P_j-P_i$.
Thus this denominator divides $2^r-1$. Dividing out the
common label precision makes the next binary calculation
exact, including possible carries.

Set $b=i-k-1$ and
$$
       V=2^bS,\qquad W=\frac{P_i+U}{2^k}+3\cdot2^{i-k-3}.
$$
The second term of $W$ is integral. We have
$$
 |V-W|=\frac{|s_i-U|}{2^k}
       =\frac{|s_i-s_j|}{2^k(2^g-1)}
       <\frac{1}{B(2^g-1)} .
$$
For $m=g-r$ this gives $2^m|V-W|<1/(2^r-1)$.
If $W$ is nonintegral then $2^m W$ is at distance at least
$1/(2^r-1)$ from every integer. Therefore
$\lfloor2^m V\rfloor=\lfloor2^m W\rfloor$. Reducing these
integers modulo $2^m$ gives equal first $m$ fractional bits.
Those of $W$ repeat with period dividing $r$. If $W$ is
integral, the first $m$ fractional bits of $V$ are all zero
or all one, according to the sign of $V-W$, using zeros
when the difference vanishes.

Thus positions $b+1$ through $b+g-r$ of $S$ repeat with
period $r$. This gives the copy instruction
$$
          [b+r+1,b+g-r]\quad\text{at distance }r .              \tag{5}
$$
Its length $g-2r$ is at least $2r$. Its source starts at
$b+1\in J$. For every vertex $v$ of this bin other than
the first and last, the position $v-k-1$ belongs to (5),
since $2r\le v-i\le g-2r$.

## 4. Coverage and encoding

Write $\mathcal I$ for the intervals (5). Their number is
$O(N)$. Among all $v\in J$ with $A_k(v)=0$, at most $O(N)$
have $v-k-1$ outside their union, by Section 1 and the loss
of at most two vertices per bin.

Use the [gap estimate](jump-predictions.md#3-how-many-entries-are-needed)
with exactly the same $k$. For $G=L^{o(1)}$ as there, all but
$O(X/L^5)$ indices $z\in J$ have $A_k(z-u)=0$ for some
$1\le u\le G$. For a digit position $t\in J$, set
$z=t+k+1$, omitting $O(G+k)$ positions at the ends so
that $z,z-u\in J$. Outside the exceptional set take
$v=z-u$. Then $v-k-1=t-u$. If this position is uncovered,
charge $t$ to one of the $O(N)$ missed vertices, with at
most $G$ charges each. If $t-u$ is covered but $t$ is not,
$t$ lies within $G$ places after a right endpoint of an
interval (5). Hence the number of uncovered positions is
$$
          O(GN+X/L^5+G+k)=X L^{-2\ln2+o(1)}
          \quad\text{as an upper bound}.                      \tag{6}
$$

Take an inclusion-minimal subfamily with the same union.
No interval contains another, so left and right endpoints
increase in the same order. No position belongs to three
intervals, since the middle one would be covered by the
other two. With $a$ intervals and $n=|J|$, the sum of their
lengths is at most $2n$, so their copy distances also sum
to at most $2n$. Each length is at least $g/2>T$ because its
bin has at least three vertices, separated by more than $T$.
Thus $a\le 2n/T$.

Given $X$, record $a$ in $O(\log X)$ bits. Each ordered
endpoint list has at most $\binom{n}{a}$ choices. The list
of positive distances has at most $\binom{2n}{a}$ choices
by taking successive partial sums. Ranking these lists costs
$$
            O\big(a\log_2(2\mathrm e n/a)+\log X\big)
                   = O(NB+\log X)
$$
bits, omitting the first term if $a=0$. Store the uncovered
digits in order. To decode, move left to right, copying from
any selected interval containing the current position and
using the next literal digit otherwise. Every source is an
earlier position in $J$. This proves (2).

The restriction concerns an explicit form of repetition.
It permits arbitrary literal values at the uncovered places.
Even though it leaves at most $2^{X L^{-2\ln2+o(1)}}$ possible
words on $J$, it does not by itself exclude an irrational
binary expansion.

## 5. Long exact repetitions around most digits

There is also a consequence independent of the encoding.
For any positive integer $w$, apart from
$$
                 O(wGN+X/L^5+G+k)
$$
positions $t$ in $J$, some integer $p\ge T$ makes the word
on $[t-wp+1,t+wp]\subseteq J$ consist of $2w$ exact copies
of one word of length $p$. In particular one may take
$w=\lfloor 2^k/(GB^2)\rfloor=L^{2\ln2-o(1)}$
with only $o(X)$ exceptions.

To see this, discard the first and last $2w+4$ vertices
in each bin of Section 3 for purposes of choosing $v$,
retaining the original periodic word. Its period $r$ can
be replaced by the multiple $p=r\lceil T/r\rceil$.
Each gap in that bin is at least $\max(T,2r)\ge p/2$,
so $v-i,j-v\ge(w+2)p$. For $t=v-k-1+u$ with $1\le u\le G$
the claimed interval lies inside $[b+1,b+g-r]$. Indeed
$G+r\le 2p$ since $G\le T$ for large $X$ and $r\le p$.
The gap estimate from Section 4 supplies such a $v$ except
for the stated cost, charging at most $G$ positions to each
discarded vertex.
