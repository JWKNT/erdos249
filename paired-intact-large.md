# A 34-bit scan with the prescribed step and both prescribed cutoffs

At frequency one, the actual and omitted cosine means differ
at **all 1,183,068 consecutive starts** below, for both lengths
and both references. The sign can change. At the full length
the modulus of the actual mean is always below $.188$ and the
modulus of the omitted mean is always above $.764$.

This is a finite result on the original odd pair. Relative to
[the asymptotic test](paired-disjoint.md#1-the-statistic) the
one parameter reduced is the number of rows. We take the largest
$N$ for which a scan fits with this step and eight further
times. The count $\lfloor X^{.8}\rfloor$ would not fit. The
sieve, auxiliary prime and both cutoffs meet their prescribed
conditions. See also the [smaller scan](paired-intact-scan.md).

## 1. The pair and observations

Use $X=2^{33}$, $m=34$, centers $21990971246,21990914798$,
original depth $K_0=X+7$, and $G=56448=3g$. For centers $I>J$
the two positions are $+(I-1-K_0)$ and $-(J-1-K_0)$. The two
half-totients there are $3350259161,3257813088$. The common
key $2a_z+a_{z+1}$ is $17277073062$ with $a_z=\varphi(z)/2$,
and the three prefix levels are $(8,6,10)$. The
[strict-return check](experiments/adjacent/returns/partners.py)
also verifies the nonzero outgoing tail by an integer bound.

Take $P=3.4$, $\Pi=6$, $p_*=39313$, $H=157252$ and $h=3H$.
Here $2^{v_2(G)}=128>m^{1.08}$, $4Q_X\mid g$ and
$p_*\nmid G+e$ for $|e|\le3m$. Since
$\log_2(X/(m\exp(\sqrt{\ln m}/4)))$ lies between $27.23$
and $27.24$, $L=27$.

Use $N=382$, $N\le r<2N$, $i=0,1$ and $t=3n-3+j$ at
$$
 7318624276\le n\le7319018628,\qquad 4\mid n,\qquad 0\le j\le11.
$$
The endpoints are determined by $n\ge.852X$ and
$n+(4N-1)H+8\le.88X$. Even the first such $n$ fails
the latter constraint with $N+1$. The 1,534 intervals at
each start have spacing at least $G>88$. Both signs and all
slots of every comparison are retained. Put
$$
 \begin{aligned}
 A_K(t,r,i)&=D_K^t(2r)-D_m^t(i),\\
 U_K(t,r,i)&=A_K(t,r,i)-D_\infty^t(2r)+D_\infty^t(i),\\
 a&=\mathbb E_r e(A_K),\qquad u=\mathbb E_r e(U_K),
       \qquad e(x)=\exp(2\pi i x).
 \end{aligned}
$$

The following strict bounds hold at **every** $t,i$.

| $K$ | Upper bound on $\lvert a\rvert$ | Lower bound on $\big\lvert\lvert u\rvert-\lvert a\rvert\big\rvert$ | Lower bound on $\lvert\Re(u-a)\rvert$ |
|---:|---:|---:|---:|
| 27 | .189 | $1.49\cdot10^{-8}$ | $5.0\cdot10^{-8}$ |
| 34 | .188 | .576 | $2.2\cdot10^{-6}$ |

The next counts show why the distinction between the cosine
and modulus tests matters. The last column is a certified
lower bound. The other counts are exact.

| $K$ | $\lvert u\rvert<\lvert a\rvert$ | $\Re u<\Re a$ at $i=0$ | at $i=1$ | at both | $\Re(u-a)>.05$ at both |
|---:|---:|---:|---:|---:|---:|
| 27 | 592,791 | 591,958 | 591,034 | 376,758 | 73,682 |
| 34 | 0 | 1,018 | 997 | 2 | 1,179,539 |

Moreover for **all 903,863,952 triples** $(t,r,i)$, at
either length, the distance in turns satisfies
$$
           \|A_K(t,r,i)-U_K(t,r,i)\|>4.67\cdot10^{-10}.
$$
For each $n$, all 767 physical starts $x=n+\ell H$ for
$\ell=0,1,2$ or $2N\le\ell<4N$ give a
[five-weight hit](five-weights.md#1-test-on-the-same-two-positions)
at one of $x,\ldots,x+8$. The window of nine times is sharp
for this scan.

## 2. Reproducing the scan

Run [the Python verifier](experiments/paired_intact_large.py)
with `python3 -B experiments/paired_intact_large.py`. It compiles
[the scan](experiments/paired_intact_large.cpp) in a temporary
directory with a C++17 compiler supporting 128-bit integers.
It uses integer arithmetic throughout.

For the proper-divisor sum $V$ we use
$$
 V(y+G)-V(y)=G F_P(y)+\varphi(y)-\varphi(y+G).
$$
Indeed $6\mid G$. The first term cancels exactly at step $h$,
since $6\mid h$. Thus the code can sieve the last two terms
directly. The Python check independently restores the first
term and endpoint indicator for the closest comparison.

The sieve uses overlapping blocks to get every needed slot.
The C++ constant $H$ denotes $h$ in the formulas here. For a
remote row it holds consecutive blocks of $2h$ columns, starting
at $t_0+2rh$ and $t_0+(2r+2)h$, with $t_0=3\cdot7318624276-3$.
These suffice because the number of starts plus $h$ is at
most $4h$. It separately computes the references through
the last start plus $2h$. For each cutoff $k$ a column
numerator advances by doubling and adding the new terminal
slot, exactly modulo $2^k$. All wrapping in this calculation
is unsigned at width 64 or 128, sufficient for $k=27,34,88$.

The distance between the two phases uses only the infinite
comparison, approximated at $k=88$. Every single remaining
tail costs less than $3X$ grid units by $\varphi(y)\le y$
and the bound on the largest argument. The minimum before
subtracting $24X$ units for all eight tails is
$$
  144812225980699140\cdot2^{-88}
  \quad\text{at}\quad(t-t_0,r,i)=(1135639,667,0).
$$

## 3. Cosine and modulus certification

For each remote or reference factor, split the first 45
fractional bits of the angle into three 15-bit indices.
For index $j$ in block $k=1,2,3$, tabulate sine and cosine
at $2\pi j/2^{15k}$, using the centered index for $k=1$.
Use $\pi_*=3.141592653589793$ with error below
$3\cdot10^{-16}$ by the alternating series through degree
23 for $16\arctan(1/5)-4\arctan(1/239)$. Use the Taylor
polynomials through degrees $32,4,2$ respectively.

The absolute arguments are bounded by $\pi_*,2\cdot10^{-4},
6\cdot10^{-9}$, so the next-degree Taylor error bound
is below $10^{-17}$ in each case. Round each component down
in units $2^{-47}$. The complex error per table entry is
below $a_*=1.1\cdot10^{-14}$. Multiply the three factors,
truncating both components after each multiplication at
the same precision, at cost at most $b_*=\sqrt2\cdot2^{-47}$
per multiplication. The combined error per factor, including
the tail and angular mesh, is below
$$
 (1+a_*)^3-1+b_*(2+a_*)+
       2\pi(2^{-45}+12X2^{-88})<10^{-12}.
$$
The same error holds for each remote mean. Moduli ignore the
reference rotation. The cosine means are dot products of
the remote and reference vectors. The errors for differences
of cosine means or squared norms are below $5\cdot10^{-12}$.
All signed products fit in 128 bits, since even the squared
norm of a coordinate sum is bounded by $2(2N2^{47})^2$.

For the absolute modulus gap the code tests the absolute
difference of squared norms against $15\cdot10^{-9}$ times
an upper bound for the sum of the two norms, using the sum
of absolute coordinates. This allows the stated margin
in the table. The last column of counts uses $.050001$
as the threshold before rounding errors.

## 4. The last of the nine times

At $j=0$ the columns before taking step differences also give
the negative of the truncated single phase
$2^{3x-3}(2^G-1)S$ modulo one. The code tests every offset from $t_0$ divisible
by 12 in the reference and remote ranges, including all
the required $x$ since $4\mid H$. It subtracts $6X$ grid
units for the two tails.

By the [nine-time bound](paired-disjoint.md#4-what-avoidance-requires),
avoidance for all nine times implies distance at most
$(14/1024)8^{-6}$ for this phase. The only start not ruled
out is
$$
            x=7548175748=7318624276+1458H+834168/3 .
$$
Here the distance numerator on the 88-bit grid is
$13652752463527549372$. The verifier uses the original
integer weights and the Möbius correction at this start.
There is no hit for the first eight times. At the ninth
the five readings in order $-8,-2,1,2,3$ are $7,4,2,4,6$.

The finite separation and the sharp window leave open
whether any such separation holds at unbounded scales.
