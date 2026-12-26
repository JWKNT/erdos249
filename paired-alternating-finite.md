# Two finite alternating sums on disjoint lists

The [integer verifier](experiments/paired_alternating.py) checks the
[alternating sum](paired-alternating.md) using $m$ slots per list.
Its upper bound under avoidance uses **no evaluations of the omitted
proper-divisor sums**. The bound comes from counting possible
complementary divisors, keeping the signs on an odd progression.

Use the [disjoint-list notation](paired-disjoint.md#1-the-statistic)
and the same strict pair at $X=2^{22}$, $m=23$, $G=3684$, $K=4194314$.
Take $P=7$, $\Pi=210$, $H=140$, $j=5$, and $N=M$. Here $M$ is even.
With $[y]$ the representative modulo one in $[-1/2,1/2)$ put
$$
 A=\sum_{r=N}^{N+M-1}(-1)^r [D_m(2r)-D_m(i)] .
$$
Each row is one selected example. The upper bound assumes the five
weights avoid $3,4,5$ from $x_\ell$ to $x_\ell+8$ for every **remote**
start $2N\le\ell<2(N+M)$. It requires no avoidance at the reference.

| $n$ | $i$ | $M$ | Disjoint lists | $A$ | Avoidance upper bound on $\lvert A\rvert$ |
|---:|---:|---:|---:|---:|---:|
| 3666612 | 1 | 24 | 100 | $12576831/2097152>5.997$ | $5.536$ |
| 3579548 | 0 | 140 | 564 | $31015213/2097152>14.789$ | $5.556$ |

The minimum spacing of all the interval starts, including both sides
of the reference, is 96 in each row. Direct full readings give a hit
in every remote pair in both examples. For the second row the first
remote pair already gives a five at weight $-8$ on its first start
and a four at weight $-2$ on its second. These are finite separations
only.

## Removing the centering

Put $U=2^m$, $t=3n-3+j$, $a_\ell=t+3H\ell$, and
$$
 f(z)=\sum_{h\ge1}2^{-h}F_P(z+h),\qquad
 \beta=3H(f(t+G)-f(t)),\qquad F=f(t+m)+f(t+G+m).
$$
The period $\Pi$ evaluates $f$ exactly. By
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$D_\infty(2r)$ differs modulo one from $\beta$ by at most
$2^{j+1}(14/1024)8^{-6}$ under the stated avoidance, since
$4\mid x_\ell,g$. Write $T=a_{2(N+M)-1}+G+48$, and define
$$
 \epsilon=2^{j+1}\frac{14}{1024}8^{-6}+4(T+2)2^{-48},\qquad
 \rho=1-\prod_{p\in\{11,13,17,19,23\}}(1-1/p).
$$
The second part of $\epsilon$ bounds the four tails after slot 48
by $V(z)\le z$. For $z\le T$ at most five distinct primes above
seven divide $z$, since $11\cdot13\cdot17\cdot19\cdot23\cdot29>T$.
Thus $0\le V(z)\le T F_P(z)\rho$. In each difference with step
$3H$ the factor $F_P$ agrees, so **one** such upper bound suffices
for its absolute value. In particular
$$
 \lvert D_m(2r)-D_{48}(2r)\rvert\le TF\rho/U.
$$
The verifier bounds $\lvert[D_m(i)-\beta]\rvert+TF\rho/U+\epsilon$
by $.421$ and $.417$, respectively. Both are strictly below $1/2$,
so no wrap occurs in
$$
 [D_m(2r)-D_m(i)]
  =D_m(2r)-D_{48}(2r)-[D_m(i)-\beta]+\delta_r,
 \qquad |\delta_r|\le\epsilon .
$$
The fixed reference term disappears in $A$.

## Counting the divisors

Use the exact formula
$$
 V(z)=-\mathbf1_{(z,\Pi)=1}
       - z F_P(z)\sum_{\substack{d\mid z,\ d>1\\(d,\Pi)=1}}
                                      \frac{\mu(d)}d.
$$
The first term cancels on translating by $3H$. At one fixed slot and
side, write the arguments as $z_\ell=z_0+3H\ell$. The factor $F_P(z_\ell)$
is fixed. For $\ell=2r$ or $2r+1$ separately, $d\mid z_\ell$
selects a single class of $r$ modulo odd $d$, since $3H=2\Pi$.
The alternating sum of the increasing positive arguments on that
class has absolute value at most $T$. This gives $2T$ for the two
parities together. When $d\ge 2M$ the entire interval of $2M$
consecutive $\ell$ has at most one occurrence, giving $T$ instead.
Hence the exact bound used in the table, before upward rounding, is
$$
 |A|\le M\epsilon+\frac{TF}{U}
     \sum_{\substack{1<d\le T\\(d,\Pi)=1}}
          (1+\mathbf1_{d<2M})\frac1d .
$$
Run `python3 -B experiments/paired_alternating.py`. Each reciprocal
is rounded upward to a multiple of $2^{-32}$. The script checks
the initial odd pairing, the scan and depth ranges, the disjoint
proper-divisor lists, both inequalities and the direct readings.
