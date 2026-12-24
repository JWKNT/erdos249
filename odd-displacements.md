# A common period for walks through close tails

Use $S=\sum_{n\ge1}2^{-n}\varphi(n)$ and
$$
 a_i=\varphi(i)/2,\qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 A_m(i)=\sum_{v=0}^{m-1}2^va_{i-v}\pmod{2^m}.
$$
A step forward in the index multiplies a carry by two modulo
every odd divisor of the next half-totient. We use many odd
primes together. This forces one common period on almost all
components of a graph under rationality. A finite version also
gives a condition for finding a two-position midpoint using only
$O((\ln X)^2)$ bits.

## 1. The graph and the results

Take large integer $X$ and put
$$
 I=[2.4X,2.7X]\cap\mathbb Z,\quad L=\ln X,\quad B=\ln L .
$$
Fix $0<\alpha<b<2\ln 2$, $E=L^\alpha$ and $k=\lfloor b\log_2 L\rfloor$.
Join distinct indices $i,j\in I$ by a **close edge** if
$$
                  A_k(i)=A_k(j),\qquad |s_i-s_j|\le E.
$$
Use every such edge. Collapse each connected component of these
edges to a vertex, writing $v(i)$ for the vertex containing $i$.
Count a vertex with weight equal to the number of original indices
it contains.

For the primes $3\le p\le\sqrt B$ define
$$
 \begin{aligned}
 \mu_p&=B/(p-1),& e_p&=\lfloor\mu_p-\sqrt{\mu_p}\ln B\rfloor,\\
 T&=\lceil B^{1/3}\rceil,&
 h_p&=e_p-T-\lfloor p/\ln p\rfloor,\\
 M&=\prod_{3\le p\le\sqrt B}p^{e_p},&
 D&=\prod_{3\le p\le\sqrt B}p^{h_p}.
 \end{aligned}
$$
All $h_p$ are positive eventually. Retain a directed step
$v(i-1)\to v(i)$ for $i-1,i\in I$ when $M\mid a_i$.
Keep loops and parallel steps. A walk can traverse a retained
step in either direction, adding $+1$ to its level when going
forward and $-1$ in reverse. Start at level zero. The final
level is the **displacement** and the maximum level minus the
minimum is the **range**. A closed walk returns to its starting
vertex, possibly at a different level. Components of the step
graph use undirected connectivity.

For every fixed $A>0$ the number of steps omitted is
$O_A(X/B^A)$, and
$$
               \ln D=\tfrac12 B\ln B+O(B).                   \tag{1}
$$
In particular $D$ exceeds every fixed power of $\ln X$.

**Under rationality.** Except for whole components of total
weight $O_A(X/B^A)$, each component admits a coloring $c$ by
$\mathbb Z/D\mathbb Z$ such that
$$
                    c(v(i))=c(v(i-1))+1                       \tag{2}
$$
on every retained step. Equivalently, the displacement of every
closed walk in that component is divisible by $D$. There is no
length or range limit.

**Finite test.** Take any integer $\sqrt L\le R\le X^{1/3}$ and put
$$
                m_*=3R+\lceil\log_2(16X^2(R+1))\rceil .
$$
Mark every vertex supporting a closed walk **based there** of
range at most $R$ with displacement not divisible by $D$.
There is no length limit. Unless some close edge $e,f$ satisfies
$$
 \begin{gathered}
 k<m\le m_*,\qquad A_m(e)-A_m(f)\equiv 2^{m-1}\pmod{2^m},\\
                    |s_e-s_f|/2^m\le L^{\alpha-b},             \tag{3}
 \end{gathered}
$$
the total marked weight is $O_A(X/B^A)$, uniformly in $R$.
For $R<D$ this counts **every nonzero displacement** within
the range limit.

Section 5 gives a further consequence at $R=\lceil L^2\rceil$.
Unless (3) holds, one can discard $O_A(X/B^A)$ of the original
consecutive steps and satisfy (2) in **integers** on all the rest,
with $|c|\le R$. This permits a test without finding individual walks.

The [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ legal depths $K\in[X,1.05X]$ for any pair
in (3), with $e-K$ prime $3\bmod4$ and $a_{f-K}$ even.
Both positions are in $[K+3,2K+2]$ and $m<K$, so the weighted
columns reduce modulo $2^m$ to the indicated labels. The two
coefficients $+1,-1$ give odd current pairing. Obtaining (3)
at unbounded scales proves irrationality by the tail congruence
in Section 3. We have no proof that the graph violates the
coloring or marked-weight bounds at unbounded scales.

## 2. Divisibility estimates

Since $\mu_p\ge\sqrt B$ and $p/\ln p\ll\sqrt B/\ln B$, the
claimed positivity is uniform. The
[prime sums used for the common divisor](prime-collisions.md#1-a-common-divisor-on-a-short-block)
give
$$
 \sum_{3\le p\le\sqrt B}\mu_p\ln p=\tfrac12 B\ln B+O(B),
 \qquad
 \sum_{3\le p\le\sqrt B}\sqrt{\mu_p}\ln p\ll B^{3/4}.
$$
The remaining losses cost
$O((T+1)\sqrt B+\sum_{p\le\sqrt B}p)=O(B)$, proving (1).

For clarity we record the loss from omitting steps, including
the change of threshold from the
[common divisor bound](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed).
Use also $\mu_2=2B$, $e_2=\lfloor\mu_2-\sqrt{\mu_2}\ln B\rfloor$
for this estimate only. For any $p$ under consideration, including
two, the number of indices in $I$ for which
$v_p(\varphi(i))<e_p$ is
$$
                       O(Xe^{-c_0(\ln B)^2})                   \tag{4}
$$
for an absolute $c_0>0$. Here and below $v_p(0)=+\infty$.

Indeed take the least even integer $J\ge100B$,
$Y=X^{1/(4J)}$, $Z=\exp(B^2)$. At each prime $Z<\ell\le Y$
use weight $w_\ell=\mathbf1_{\ell\equiv1\bmod p}$ for odd $p$,
and $w_\ell=\min(v_2(\ell-1),\lfloor\log_2 B\rfloor)$ for two.
Their sum over $\ell\mid i$ is at most $v_p(\varphi(i))$.
Equations (4)–(5) of the linked common divisor proof give
$$
  W_1=\sum w_\ell/\ell\ge\mu_p(1-O(\ln B/B)),\qquad
  W_2=\sum w_\ell^2/\ell\le4\mu_p .
$$
For $\lambda=\ln B/(4\sqrt{\mu_p})$ the upper Bonferroni
estimate there, without a primality condition, gives
$$
 \sum_{i\in I}\exp\left(-\lambda\sum_{\ell\mid i}w_\ell\right)
 \le |I|\prod_\ell\left(1-\frac{1-e^{-\lambda w_\ell}}\ell\right)
        +O(Xe^{-10B}).
$$
Only the selected primes occur in the sums and product. Indeed
through order $J$ the total rounding error in counting multiples
is $O((J+1)Y^J)$ and the next model term is bounded by
$|I|(2B)^{J+1}/(J+1)!$. Multiplying by $e^{\lambda e_p}$
gives (4), since $\lambda e_p=o(B)$ and
$$
        \lambda(e_p-W_1)+\lambda^2 W_2/2
             \le(-1/8+o(1))(\ln B)^2 .
$$
Summing over the odd primes proves the omitted-step bound.
Also $e_2\ge k+1$ eventually. Applying (4) at $k$ consecutive
indices, and allowing $O(k)$ boundary indices, gives
$$
                   \#\{i\in I:A_k(i)\ne0\}\ll_A X/B^A .        \tag{5}
$$

We need one further input, the
[uniform valuation moments, equation (13)](valuation-moments.md#6-uniformity-and-the-loss-in-the-odd-pairing).
For any one of our odd primes consider a $p$-integral trajectory
on $(2X,4X]$ satisfying
$$
 C_i=2C_{i-1}-u_i\varphi(i),\qquad v_p(u_i)=0,
$$
apart from $O(X/\sqrt L)$ steps at which arbitrary values
in $\mathbb Z_p$ are allowed. For every fixed positive integer $j$,
$$
             \#\{i\in I:v_p(C_i)>T\}
                \ll_j X(T^{-j}+\mu_p^{-j/2})
                \ll_j XB^{-j/4}.                             \tag{6}
$$
The constant may depend on the constant in the defect bound.
Indeed the scale of that result is $2X$, the primes here are
eventually below $\ln\ln(2X)/(2000\ln\ln\ln(2X))$, and the
permitted defect count is a constant times
$2X\exp(-\ln\ln(2X)/(p-1))\gg X/\sqrt L$. Taking $j>4A+4$
allows a union bound over all the primes, even with a different
trajectory at each prime.

For nonzero $d$ we will use
$$
           v_p(2^d-1)\le\lfloor p/\ln p\rfloor+v_p(d).         \tag{7}
$$
The sign of $d$ makes no difference. If the order of two modulo
$p$ divides $|d|$, factoring successive powers gives
$v_p(2^{|d|}-1)=v_p(2^{p-1}-1)+v_p(d)$. Indeed raising a unit
congruent to one modulo $p$ to the $p$th power adds one to
the valuation of its difference from one by binomial expansion,
and raising it to an exponent prime to $p$ preserves the valuation.
Now use $2^{p-1}-1<2^p$. If the order does not divide $|d|$ the
left side of (7) is zero.

## 3. Coloring under rationality

Let $q$ be the odd part of the denominator of rational $S$.
For all large $X$ the values $C_i=q s_i$ are integers on
$[2X,4X]$, since $s_i\equiv2^{i-1}S\pmod1$. Moreover
$$
 C_i\equiv-q A_m(i)\pmod{2^m}\quad(i\in I,\ 1\le m\le m_*),
$$
by iteration of $C_i=2C_{i-1}-q a_i$. The same holds at
$m=k$. Thus close pairs have identical tails, because
$qE<2^k$, and (3) is impossible.

For $p\nmid q$ the trajectory satisfies (6) with $u_i=q/2$.
For $p\mid q$ all $C_i$ are units at $p$ because $s_i$ has
reduced denominator $q$. Hence except for $O_A(X/B^A)$ indices,
$v_p(C_i)\le T$ simultaneously for all the odd primes used.

Now each vertex has a well-defined carry modulo $M$. On a
retained step this residue doubles, and on a reverse step it
is multiplied by the inverse of two. A closed walk based at
$v(i)$ with displacement $d\ne0$ therefore gives
$$
                       (2^d-1) C_i\equiv0\pmod M .
$$
At an index satisfying all the valuation bounds, (7) gives
$v_p(d)\ge h_p$ for every $p\mid M$. Thus $D\mid d$.
One such index suffices for a whole component, since one may
transport a closed walk to it along a path and its reverse.
The remaining components have at most the exceptional weight.
In each good component choose a root and give each vertex the
displacement modulo $D$ of a path from the root to it. Reversal
of a second path proves well-definedness. Conversely, summing
the coloring differences in (2) gives divisibility of the
displacement around every closed walk.

## 4. The finite test

Assume (3) fails. Then $A_{m_*}$ is constant along every close
edge by the first differing bit, and therefore on each vertex.
Write $Z_{v(i)}=-A_{m_*}(i)$ modulo $2^{m_*}$. On each step
$$
                   2Z_{v(i-1)}-Z_{v(i)}\equiv a_i\pmod{2^{m_*}}.
$$
Only this constancy and the step identities are needed below.
In particular the argument works for any contraction with
constant labels at precision $m_*$.

Take a marked vertex and a witnessing walk of range at most $R$.
Repeated occurrences of the same vertex at the same level can
be removed between their two visits without changing the
endpoints or displacement. Thus we can require at most
$X(R+1)$ steps, since $|I|\le X$. Let $U$ be the maximum
level and $d$ the displacement. As in the
[bounded-range walk argument](sparse-links.md#walks-through-several-levels),
use the potential $2^{U-t}Z_v$ at level $t$ and vertex $v$.
Sum initial minus final values over the steps. This gives an
integer $z$ and a nonzero integer $c$ with
$$
 \begin{gathered}
 c=2^U-2^{U-d},\qquad |c|\le2^R,\qquad
 M\mid z,\qquad z\equiv c Z_v\pmod{2^{m_*}},\\
                        |z|\le 2X^2(R+1)2^R .
 \end{gathered}                                                \tag{8}
$$
Here a step between levels $t,t'$ corresponding to $a_i$ contributes
$2^{U-\max(t,t')}a_i$ with its direction sign. In (8) the vertex
$v$ is the starting vertex, and $a_i\le2X$ supplies the size bound.

Choose one witness for each marked vertex and use it for each
index $i$ in that vertex. Write $z_i,c_i$ for its data and
$y_i=z_i/c_i$. Because $D\nmid d$, at least one $p\mid M$
satisfies $v_p(d)<h_p$. For this prime (7) gives
$$
       v_p(c_i)=v_p(2^d-1)<e_p-T,\qquad v_p(y_i)>T .            \tag{9}
$$
Assign the index to any one such prime. In particular $y_i$
is $p$-integral for its assigned prime even if it is not integral
at other primes.

For two marked indices $i<j=i+h$ with $h\le R$ put
$W_h(i)=\sum_{t=1}^h2^{h-t}a_{i+t}$. Iterating the label
recurrence and using (8) shows that
$$
                 2^h c_j z_i-c_i z_j-c_i c_j W_h(i)
$$
is an integer multiple of $2^{m_*}$. This uses the label
recurrence even at steps omitted from the graph. Its magnitude
is at most
$$
       (2^R+1)2^R\cdot 2X^2(R+1)2^R+2^{2R}\cdot 2X2^R
                      <2^{m_*}.
$$
It therefore vanishes, and
$$
                           y_j=2^h y_i-W_h(i).                 \tag{10}
$$

For each $p$ separately put the indices assigned to it in
increasing order. Construct a trajectory as in (6) starting
at zero at $2X$, following $C_i=2C_{i-1}-a_i$ except when
resetting to $y_i$ at the first assigned index or after a gap
between successive assigned indices greater than $R$.
Equation (10) makes the trajectory agree at every assigned index,
and (9) ensures integrality at $p$. There are at most
$1+X/R=O(X/\sqrt L)$ resets. Apply (6) with $u_i=1/2$
and sum over the primes. This proves the marked-weight bound.

## 5. An integer coloring after few step deletions

Take $R=\lceil L^2\rceil$, so $R<D$ eventually.
Assume (3) fails. We show that one can assign an integer
$c(v)\in[-R,R]$ to each vertex so that (2) holds, now as an
integer equality, for all but $O_A(X/B^A)$ consecutive steps.
This counts even the steps originally omitted for failing
$M\mid a_i$.

Partition the retained multigraph into connected pieces of
radius at most $r=\lfloor(R-1)/4\rfloor$ while cutting
$O(XL/r)$ steps. Here are details to include multiplicities.
In the remaining graph take any vertex of positive degree,
and let $V_t$ be the sum of current degrees in the undirected
ball of radius $t$ about it. Loops count twice.
We have $V_0\ge1$ and $V_r\le2X$, so some $0\le t<r$ has
$$
                 V_{t+1}-V_t\le ((2X)^{1/r}-1)V_t .
$$
Cut out the ball of radius $t$ as one piece. The number of
edges leaving it is bounded by $V_{t+1}-V_t$, since each has
an endpoint in the new layer. The removed volumes sum to at
most $2X$ over the process. Isolated vertices can be singletons.
This proves the cutting bound, which is $O_A(X/B^A)$.

Inside each piece use a tree of shortest paths from its center.
Set $c(v)$ to the signed displacement on the tree path to $v$.
If some internal step fails (2), the two tree paths and this
step give a closed walk at the center with nonzero displacement
and length at most $2r+1$. Transporting this walk to any other
vertex of the piece gives a walk of the same displacement and
length at most $4r+1\le R$. The range is at most the length
and the displacement cannot be a nonzero multiple of $D$.
Thus every vertex in this piece is marked. There are at most
twice the total marked weight in steps incident with such pieces,
since each original index touches at most two consecutive steps.
Discarding these steps completes the coloring.

In particular, after ignoring $O_A(X/B^A)$ exceptional indices,
the colors can be read from the **real tails alone**. By (5)
all remaining indices have $A_k=0$. Sort their tails and group
them into runs by joining successive values at distance at most
$E$. Every run lies in a single vertex and has constant color.
There are $O(1+X/E)$ runs since $0<s_i\le2X$. Thus a step
function of the real tail with this many intervals and integer
values of magnitude at most $R$ increases by one along all but
$O_A(X/B^A)$ consecutive index steps. The possible failure of
this condition is a further sufficient test for (3).

### A finite test with two colors

For an explicit version needing no comparisons of infinite sums, put
$$
    E_0=2^{\lfloor\log_2 E\rfloor},\quad
    t=\lceil\log_2(16X/E_0)\rceil,\quad
    b_i=\left\lfloor\frac2{E_0}\sum_{j=1}^t2^{-j}a_{i+j}\right\rfloor.
$$
The omitted part is $2^{-t}s_{i+t}<E_0/8$ for large $X$.
Make an undirected multigraph on the bins $b_i$ with one edge
between $b_{i-1}$ and $b_i$ for each consecutive step. This
uses every step, with no divisibility or label test. Unless
(3) holds, there is a cut missing at most $O_A(X/B^A)$ edges
for every fixed $A$. Indeed all indices with $A_k=0$ in the
same bin belong to the same vertex $v$, so give their bin the
parity of $c(v)$. Color other bins arbitrarily. Every step
satisfying the integer coloring equation with both endpoint
labels zero crosses the cut. Equation (5) and the step
deletion bound prove the assertion. Thus even an upper bound
on the maximum cut can force a genuine two-position split.
