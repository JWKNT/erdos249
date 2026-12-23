# Counting all the common neighbors

Use the graph in [the adjacent prime factor argument](joint-edges.md#1-a-dense-graph-at-every-scale).
There are $N$ edges and at most $H$ values of each of $u,v,w$,
all in $A$ modulo $M$. Put $\delta=N/H^2$, $D_\pm=|A\pm A|$.
Then
$$
       D_-\ge N\delta^6,\qquad D_+\ge N\delta^8.                \tag{1}
$$
In the [previous proof](popular-edges.md), we selected a single
neighborhood and counted representations of differences inside it.
Here we use the differences of the third projection $w$ as weights
and sum over the neighborhoods of every $v$.

Use the real representatives of the labels in $[0,M)$. Denote
the three projection sets by $U,V,W$, each of size at most $H$.
An edge $(u,v)$ has $w=rv+su+t$ in $W$, with $rs\ne0$, and
$x=v-2u$ is different modulo $M$ on all edges. Discard left
vertices of degree below $\delta H/2$, retaining at least $N/2$
edges, and write $U$ for the remaining left set. For real sets
use $r_B(d)=\#\{(b,b')\in B^2:b-b'=d\}$, $p_B(d)$ the analogous
sum count, and $E(B)=\sum r_B^2=\sum p_B^2$.

## 1. Keeping all neighborhoods

Define a nonnegative, finitely supported weight on the reals by
$$
        F(y)=\sum_{a\in U} r_W(s(y-a)),\qquad
        h(z)=\sum_{u\in U}F(2u-z).
$$
We have $\sum_y F(y)\le H^3$. The point is that for any subset
$R\subset U$ supporting $n$ edges, and $T_R=\sum_{z\in R}h(z)$,
$$
               T_R\ge n^6/H^8,\qquad
               T_R E(R)\ge n^8/H^9.                          \tag{2}
$$

To prove this let $C_v$ be the neighbors of $v$ lying in $R$.
For $u,u'\in R$ the number of common neighbors is at most
$r_W(s(u-u'))$, since each gives a different pair of edge
labels of the indicated difference. Using $2u-z-a=u-u'$
when $z+a=u+u'$ gives
$$
 \begin{aligned}
 T_R
 &\ge \sum_{u,u'\in R}p_R(u+u')\, r_W(s(u-u'))\\
 &\ge \sum_v\sum_{u,u'\in C_v} p_R(u+u')
 \ge \sum_v E(C_v).
 \end{aligned}
$$
Put $M_d=\sum_v r_{C_v}(d)$. Therefore
$$
 \sum_d M_d^2\le H T_R,\qquad
 \sum_d M_d=\sum_v |C_v|^2\ge n^2/H,\qquad
 M_d\le r_R(d)r_W(sd).
$$
In particular $\sum_d\sqrt{M_d}\le H^2$ by Cauchy–Schwarz.
Hölder gives
$$
 (\sum_d M_d)^3\le(\sum_d M_d^2)(\sum_d\sqrt{M_d})^2
                  \le H^5 T_R.
$$
A second application, using $M_d\le M_d^{1/2}r_R(d)^{1/2}
r_W(sd)^{1/2}$, gives
$$
 (\sum_d M_d)^4\le(\sum_d M_d^2) E(R)(\sum_d r_W(sd))^2
                  \le H^5 T_R E(R).
$$
This proves (2).

## 2. Injective encodings

For the difference count encode each edge and $z\in U$ by
$$
             (v-z\bmod M,\ 2u-z)
$$
where the second coordinate is an ordinary integer. The difference modulo $M$
recovers $x$, hence the edge and then $z$. Give this encoding
weight $F(2u-z)$. Its total weight is at most $D_- H^3$
and at least $(\delta H/2)T_U$. This proves the first bound in (1) up to an absolute constant.

For sums fix an integer $q$ and require $q-z\in U$ for $z\in U$. Instead encode
$$
             (v+q-z\bmod M,\ 2u-z).
$$
For fixed $q$ this is still injective, and the total weight is
at most $D_+ H^3$. Multiply by $p_U(q)$ and sum over $q$.
This gives
$$
 D_+H^5\ge (\delta H/2)\sum_{z\in U}h(z)e(z),\qquad
            e(z)=\sum_{z'\in U}p_U(z+z').
$$
The integers $h(z)$ are between $1$ and $H^3$ since $u=a=z$
works in the definition of $F$. By dyadic pigeonholing choose
a set $R$ supporting $n\gg N/\log(2H)$ edges on which $h$
varies by a factor at most two. Then
$$
 \sum_{z\in U}h(z)e(z)\ge \frac{T_R}{2|R|} E(R)
                 \ge\frac{n^8}{2H^{10}}
$$
by (2), giving $D_+\gg N\delta^8/\log^8(2H)$. Here $N$ always denotes the edge count before discarding low degrees.

## 3. Removing the losses

Finally apply the entire argument to the $m$-fold Cartesian power
of the original graph, with real lifts in $[0,M)^m$ and reduction
in $(\mathbb Z/M\mathbb Z)^m$. All the preceding calculations
hold for vector differences and sums with the same constants.
We have parameters $N^m,H^m,\delta^m,D_\pm^m$ and the new
logarithmic loss is at most $O((m\log(2H))^8)$. Taking $m$th
roots and sending $m$ to infinity gives exactly (1).

## 4. What this gives for the columns

Use $N=X^{1-o(1)}$ as in the [joint Dickman sample](joint-edges.md#1-a-dense-graph-at-every-scale)
and let $R_0=|A|$. Then
$$
 \begin{aligned}
 D_-&\ge X^{-o(1)}\max\{X^{19/25},X^7/R_0^{12}\},\\
 D_+&\ge X^{-o(1)}\max\{X^{17/25},X^9/R_0^{16}\}.              \tag{3}
 \end{aligned}
$$
For the terms depending on $R_0$ set $H=R_0$. For the
remaining terms use the [frequency estimates](joint-edges.md#3-forcing-small-projections-if-ordinary-differences-are-scarce).
Retain a positive fraction of the edges with the three
projections each of size $O(D_-^2/N)$ in the first case,
$O((D_+^3/N)^{1/2})$ in the second. Thus (1) gives
$$
 D_-\gg N(N^3/D_-^4)^6,\qquad D_+\gg N(N^2/D_+^3)^8.
$$
These are the two exponents in (3). The [transfer to current parity](joint-edges.md#4-sums-and-the-odd-pairing)
gives the same exponents with distinct positions, one at a prime
$3\bmod4$ and the other having even current entry, at
$\gg X/\ln X$ depths per scale for each sign. The bounds involving
$R_0$ also lower the precision of the [three-position test](three-growth.md).
