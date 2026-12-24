# What the counts alone can force

The power in the [two-coordinate argument](double-fiber.md#2-the-two-possible-splits)
is sharp up to $X^{o(1)}$ given only the number of distinct
neighbor values, the middle injectivity and the two recurrences.
This remains true for **normalized** errors and integer sequences
with positive coefficients of at most the same linear size as
half-totients. The example concerns comparisons starting on the
two specified sides of a sample. It makes no assertion about the
actual totient sequence.

## 1. Statement

Fix $\alpha,\beta\ge0$ with $\lambda=1-\alpha-\beta>0$.
We construct a single sequence $1\le a_j\le j/2$ of integers
for $j\ge3$, with $\sum_{j\ge3}2^{-j}a_j$ rational. Define
$P_2=0$, $P_j=2P_{j-1}+a_j$ and $s_j=\sum_{k\ge1}2^{-k}a_{j+k}$.

At unbounded scales $X$ there are $X^{1-o(1)}$ centers
$n\in[2.4X,2.7X]$ with $a_n$ all distinct, $X^{\alpha+o(1)}$
different values of $a_{n-1}$ and $X^{\beta+o(1)}$ of $a_{n+1}$.
Every pair of neighbor values occurs equally often.
Take **any** two centers $n,n'$ and either slot $i=-2,0$
with $a_{n+i+1}=a_{n'+i+1}$. If their prefixes at $n+i,n'+i$
split at any level $m\le X$ then
$$
           \frac{|s_{n+i}-s_{n'+i}|}{2^m}
                  \ge X^{1-\lambda/2-o(1)}.                    \tag{1}
$$
The same score holds at the next depth. There are examples
attaining this exponent with both neighbor values fixed, with
odd pairing, even for a range of growing levels.

The choices $(\alpha,\beta)=(3/8,0)$ and $(39/64,3/8)$ give
$11/16$ and $127/128$ respectively. Thus improving these
exponents requires additional information beyond those counts
or a different choice of comparisons.

## 2. A rectangular set of integer tails

Use scales $X=4^j$ for all sufficiently large $j$. Put
$$
 U=\lfloor X^\alpha\rfloor,\quad V=\lfloor X^\beta\rfloor,
 \quad G=UV,\quad B=\lfloor X^{\lambda/2}/(\ln X)^2\rfloor,
 \quad H=10BG+1,\quad H'=H+4G,\quad T=X/2 .
$$
Index the centers by $1\le u\le U$, $0\le v<V$ and
$0\le x,y<B$. There are $GB^2$ centers, so assign them
distinct integers $n\in[2.48X,2.52X]$ spaced by at least
$\lceil(\ln X)^3\rceil$. Prescribe integer tails $t_i$ by
$$
 \begin{aligned}
 t_{n-2}&=T+Hx,                 &t_{n-1}&=T+2Hx-u,\\
 t_n&=T+H'y+2Uv,                &t_{n+1}&=T+2H'y+4Uv+v+1.
 \end{aligned}
$$
These values are $T+o(X)$. Define $a_i=2t_{i-1}-t_i$.
This gives
$$
 a_{n-1}=T+u,\qquad
 a_n=T+4Hx-H'y-2(u+Uv),\qquad
 a_{n+1}=T-v-1 .
$$
If two middle values agree then, writing $g=u+Uv$,
$$
          H(4\Delta x-\Delta y)=4G\Delta y+2\Delta g .
$$
The right side has magnitude less than $H$, so both sides
vanish. Since $|\Delta g|<G$, first $\Delta y=\Delta g=0$
and then $\Delta x=0$. This proves injectivity.

For the pairing take depth $K=X$. At each of the two indices
$n-2-K,n-K$ prescribe $t_i$ to be $\lfloor i/4\rfloor$
or $\lfloor i/4\rfloor+1$ so that $t_i\equiv x+y\pmod 2$.
At all remaining $i\ge8$ use $t_i=\lceil i/4\rceil$.
For $2\le i<8$ use $t_i=1+2^{i-8}$ so that $a_3,\ldots,a_8$
are all one. All prescriptions are disjoint within and across
scales. Away from them $1\le2t_{i-1}-t_i\le i/2$ follows
by inspection modulo four. At the modified current positions
and their successors this quantity is $i/4+O(1)$. At and
just after the four central positions it lies between
$0.3X$ and $0.8X$ for large $X$, including the transitions
to and from the default tails. Thus the same bounds hold
throughout. Telescoping gives $s_i=t_i$ for $i\ge2$ and
$\sum_{j\ge3}2^{-j}a_j=t_2/4$.

## 3. Reading the split

We have $P_i+t_i=2^{i-2}t_2=65\cdot2^{i-8}$, so at the slots under
consideration the prefixes are $-t_i$ modulo $2^{X+1}$.
Equality of left incoming values fixes $u$. On the left a
split requires $\Delta x\ne0$ and has $m=1+v_2(\Delta x)$
because $H$ is odd. Its score is
$$
                 \frac H2\frac{|\Delta x|}{2^{v_2(\Delta x)}} .
$$
On the right, equality fixes $v$ and the same argument uses
$H'$ and $\Delta y$. Both scores satisfy (1).

For $1\le m\le\lfloor\log_2 B\rfloor$, fix $u,v$ and
compare $(x,y)=(0,0)$ with $(2^{m-1},0)$ for $m=1$ and
with $(2^{m-1},1)$ for $m>1$. The left score is exactly
$H/2$. The parity of $a_{n-2-K}$ is $x+y\bmod2$, so pairing
is odd. Interchanging $x$ and $y$ gives the right score $H'/2$
with odd pairing. These positions are legal at $K,K+1$.

The [arithmetic checker](experiments/adjacent/check_double_parameters.py)
verifies the exponent margins of the double fiber proof and
enumerates twelve finite versions of the rectangle, including
the parity assignments and both score bounds.
