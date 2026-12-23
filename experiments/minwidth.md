# Exact minimum widths for the binary-weighted cancellation

Fix $K\ge1$, put $B=K+3$ and in this note use the local indices
$$
 a_i=\frac{\varphi(B+i)}2,\qquad
 F_j(y)=\sum_{i=0}^{m-1}y_i a_{i+j},\qquad
 W(y)=\sum_{j=1}^{K}2^{K-j} F_j(y).
$$
Define $m_*(K)$ to be the least $m$ for which
$$
 y\in\{-1,0,1\}^m,\qquad F_0(y)\text{ odd},\qquad W(y)=0.
 \tag{1}
$$
Width counts all columns starting at $B$, including any zero entries. The single weighted equality allows the individual $F_j$ to be nonzero. Compare the [separate cancellations](README.md) and the [weighted criterion](../parity.md#4-one-free-shift-for-a-weighted-future-sum).

## 1. Results and reproduction

The finite checks give these exact minima. The last column counts pairs $(U,r)$ requiring the signed-digit test at width $m_*(K)-1$.

| $K$ | $m_*(K)$ | $K-m_*(K)$ | Pairs tested |
|---:|---:|---:|---:|
| 128 | 117 | 11 | 0 |
| 256 | 241 | 15 | 0 |
| 512 | 500 | 12 | 1 |
| 1024 | 1010 | 14 | 5 |
| 2048 | 2031 | 17 | 0 |
| 4096 | 4077 | 19 | 1 |
| 8192 | 8172 | 20 | 4 |
| 16384 | 16358 | 26 | 0 |
| 32768 | 32743 | 25 | 3 |
| 65536 | 65508 | 28 | 0 |

From the repository directory containing `certificate.py`, the independent check uses Python 3 and its standard library.

```sh
python3 -B experiments/minwidth.py --self-test
```

[The verifier](minwidth.py) checks each [saved vector](scalar/) and excludes all solutions at one fewer column. That excludes every smaller width by padding with trailing zeros. The optional self-test compares the lattice enumeration and optimization with direct enumeration at 56 small parameter pairs, covering 68,880 ternary vectors. The self-test is separate from the proof of the ten minima.

To regenerate the witnesses with [the search script](scalar.py), run

```sh
python3 -B experiments/scalar.py 128 256 512 1024 2048 4096 8192 16384 32768 65536
```

The search is heuristic. The upper and lower checks use exact integers and are independent of the search choices.

## 2. A necessary approximation on a finite interval

To rule out width $m$, take exactly $L=m+K$ values $a_0,\ldots,a_{L-1}$. Define
$$
 s_i=\sum_{h=1}^{L-1-i}2^{-h}a_{i+h},\quad
 D=2^{L-1},\quad Q=\sum_{i=0}^{L-1}2^{L-1-i}a_i.
$$
These tails are finite, with $s_{L-1}=0$. In particular $Q/D=a_0+s_0$. For $0\le i<m$,
$$
 2^i Q/D\equiv a_i+s_i\pmod{2},\qquad
 2^K s_i-s_{i+K}=\sum_{j=1}^K 2^{K-j}a_{i+j}.
 \tag{2}
$$
In the congruence the difference is an even integer, since all earlier terms carry positive powers of two.

For a witness, the binary moment $U=\sum_i2^iy_i$ is nonzero. The highest nonzero digit dominates the sum of the lower magnitudes. Negate the vector if needed so $1\le U\le 2^m-1$. By (1) and (2) there is an odd integer $p$ with
$$
 r=UQ-pD,\qquad
 \sum_i y_i s_i=\frac rD,\qquad
 \sum_i y_i s_{i+K}=\frac{2^K r}{D}.
 \tag{3}
$$
Thus two different real sums are fixed by the same residual.

We use the linear combination with coefficients $8,-13$, chosen experimentally and kept the same for all ten depths. To avoid long dyadic fractions take $g=32$ and set
$$
 t_i=\lfloor2^g s_i\rfloor,\qquad
 d_i=8t_{i+K}-13t_i,\qquad
 T=(8\cdot2^K-13)2^g .
$$
The recurrence $t_{L-1}=0$, $t_i=\lfloor(2^g a_{i+1}+t_{i+1})/2\rfloor$ is exact because the discarded fractional part of $2^g s_{i+1}$ is less than one. Put $\epsilon=1$ for $r\ge0$, $\epsilon=-1$ otherwise. Each signed digit contributes at most $8+13$ in rounding error. Equation (3) implies
$$
 T|r|\le D\left(\epsilon\sum_i y_i d_i+21m\right)
 \le D\left(\sum_i |d_i|+21m\right).
 \tag{4}
$$
In particular every witness gives a point in the rectangle
$$
 1\le U\le H=2^m-1,\qquad |r|\le R=
 \left\lfloor\frac{D(\sum_i|d_i|+21m)}{T}\right\rfloor.
 \tag{5}
$$

## 3. Enumerating the rectangle exhaustively

The lattice $\{(U,r)\in\mathbb Z^2:r\equiv UQ\bmod D\}$ has index $D$, since $(U,r)\mapsto r-UQ$ maps onto $\mathbb Z/D\mathbb Z$. The function `transform` in [the earlier certificate](../certificate.py) suggests two short basis vectors $(b,x),(d,y)$ by a batched Euclidean algorithm. The verifier checks
$$
 x\equiv bQ,\quad y\equiv dQ\pmod D,\qquad |by-dx|=D.
$$
These checks alone prove that the two vectors span the whole lattice. No accuracy or speed property of the Euclidean algorithm is part of the certificate.

Any lattice point in (5) equals $i(b,x)+j(d,y)$ with **integer** coordinates satisfying
$$
 |i|\le\left\lfloor\frac{H|y|+R|d|}D\right\rfloor,\qquad
 |j|\le\left\lfloor\frac{H|x|+R|b|}D\right\rfloor,
$$
by the inverse of the two-by-two matrix. The verifier tests all these $i,j$, discards points outside (5), and keeps just the odd quotients $(UQ-r)/D$. The quotient parity is the bit of $UQ-r$ at place $D$, since $D$ is a power of two.

## 4. Testing all signed expansions at once

For a surviving $U$, write $U=\sum_{i=0}^{m-1}2^i b_i$ with $b_i\in\{0,1\}$. Every signed expansion of this same number has the form
$$
 y_i=b_i+c_{i-1}-2c_i,\qquad
 c_{-1}=c_{m-1}=0,\qquad c_i\in\{0,1\}.
 \tag{6}
$$
Indeed $c_i=2^{-i-1}\sum_{j=0}^i2^j(b_j-y_j)$ is an integer because the full sum is zero. The partial sum is strictly between $-2^{i+1}$ and $2^{i+2}$, leaving only $0$ and $1$ for $c_i$. Conversely (6) telescopes and gives the desired moment whenever all digits lie in $\{-1,0,1\}$.

For each possible incoming carry keep the largest score $\epsilon\sum y_j d_j$ so far. Start with $(v_0,v_1)=(0,-\infty)$. For $w=\epsilon d_i$ the updates for the two possible bits are
$$
\begin{aligned}
 b_i=0\quad&\Longrightarrow\quad
 (v_0,v_1)\gets(\max(v_0,v_1+w),\,v_1-w),\\
 b_i=1\quad&\Longrightarrow\quad
 (v_0,v_1)\gets(v_0+w,\,\max(v_0-w,v_1)).
\end{aligned}
$$
These are precisely the transitions in (6) giving legal digits. The implementation substitutes $-2\sum_i |d_i|-1$ for $-\infty$, so a path starting there scores strictly less than any valid path. After all $m$ updates $v_0$ is the maximum for the required final carry zero.

In each of the ten computations every surviving point satisfies
$$
 T|r|>D(v_0+21m),
$$
contradicting the first inequality of (4). With no surviving point the contradiction follows from (5) alone. This proves the claimed lower bounds.

## 5. Constructing and checking the upper bounds

The search uses a longer finite truncation when proposing moments. It looks for $U$ with $UQ/D$ close to an odd integer $p$ using continued fractions. Write $\delta=2^K(UQ/D-p)$. For **any** signed representation of $U$, (2) gives integer correction targets
$$
 x=\delta/2^K-\sum_i y_i s_i,\qquad
 z=\delta-\sum_i y_i s_{i+K}=W(y)+2^K x,
 \qquad x\equiv F_0(y)-1\pmod2 .
$$
The search estimates these targets at fixed binary precision. For small residuals it chooses signed digits greedily to keep $x,z$ small. For larger ones it uses the two-state optimization from Section 4 with a variable slope in place of $13/8$, aiming to keep the first sum near zero while maximizing the second in the required direction.

When $s=\pm1$ and $t\in\{0,-s\}$, switching adjacent digits $(s,t)$ to $(-s,t+s)$ preserves the binary moment. On disjoint pairs this adds $2u-\operatorname{shift}(u)$ to the vector, where $u_i=-s$ for each switched pair beginning at $i$, and the shift moves indices up by one. The changes in $F_0$ and $W$ are
$$
 2F_0(u)-F_1(u),\qquad 2^K F_1(u)-F_{K+1}(u).
$$
Matching $(F_1(u),F_{K+1}(u))=(x,z)$ suffices for (1). The search tries individual switches decreasing the squared distance to this target and then matches small subsets of switches by a table of pair or triple sums.

The verifier recomputes $\varphi$ using $\sum_{d\mid n}\varphi(d)=n$ and checks each saved vector directly. In particular it calculates $W=\sum_{n=0}^{m+K-1}a_n h_n$ using
$$
 h_n=\sum_{j=1}^K 2^{K-j} y_{n-j},\qquad
 h_0=0,\quad h_{n+1}=(h_n-y_{n-K})/2+2^{K-1}y_n,
$$
where digits outside the window are zero. Every division here is exact. It also checks the ternary alphabet, the odd pairing and the recorded cost $\sum_i|y_i|(B+i+K+2)$.

These computations are finite. For the irrationality argument it would suffice to obtain such witnesses with $m\le K$ for unbounded $K$, since their cost would be $O(K^2)$. The searches and lower certificates do not establish this.
