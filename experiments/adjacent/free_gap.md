# Unit coefficients at the first differing bit

At $X=2^j$, $11\le j\le25$, the [scan](free_gap.tsv) takes all
integer endpoints
$$
  2.4X\le f=e-g<e\le2.7X,\qquad 1\le g\le G.
$$
It minimizes the relative error of the signed pair $+1,-1$,
$$
 R=\frac{|s_e-s_f|}{2^m},\qquad
 a_n=\varphi(n)/2,\quad s_n=\sum_{u\ge1}2^{-u}a_{n+u}.
$$
Here $m$ is the **first differing bit** of the labels
$A_t(n)=\sum_{v=0}^{t-1}2^v a_{n-v}\bmod 2^t$. This is the unique
precision with $A_m(e)-A_m(f)\equiv 2^{m-1}\bmod 2^m$.
We impose three caps on $m$. The scan checked that every pair split
by bit 64, with maximum observed $m=36$, so cap 64 includes all pairs.
The one-bit cap requires opposite half-totient parities. Both
orientations are allowed, with no primality requirement on the endpoints.

## Results

With gaps through $j$ and precision through $j$, every scale had
$R<0.00456$. Allowing gaps through $j^2$ gave $R<0.000604$ at
all scales under the same precision cap. The table summarizes the
15 winners per setting. Medians are rounded. The last column counts
the rows whose recorded odd current position is $e-K$.

| $G$ | Cap on $m$ | Median $R$ | Median gap | Median $m$ | $R<1/j$ | Odd on right |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 10.9 | 1 | 1 | 0 | 3 |
| 1 | $j$ | 0.0267 | 1 | 11 | 11 | 2 |
| 1 | 64 | 0.0242 | 1 | 13 | 12 | 3 |
| $j$ | 1 | 0.179 | 12 | 1 | 5 | 5 |
| $j$ | $j$ | 0.00105 | 12 | 12 | 15 | 3 |
| $j$ | 64 | 0.000411 | 8 | 15 | 15 | 2 |
| $j^2$ | 1 | 0.00664 | 92 | 1 | 15 | 5 |
| $j^2$ | $j$ | 0.0000172 | 142 | 9 | 15 | 9 |
| $j^2$ | 64 | 0.0000135 | 120 | 18 | 15 | 9 |

Among winners with no effective precision cap, $m>j$ occurred
4, 5 and 6 times for gap caps $1,j,j^2$, respectively. The best
cases can also occur well below $j$. At $j=25$ the winner for
$G=625$ uses $g=560$ and $m=9$, with $R<0.000004443$ even when
all higher bits are allowed.

### Examples and orientation

Each row supplies the first $K\in[X,1.05X]$ for which one current
position is prime $3\bmod4$ and the other has even half-totient.
Both are in $[K+3,2K+2]$ and the current pairing is odd. The
column `prime` identifies which position was odd. The choice of
$K$ follows the minimization, so the side counts depend on that rule.

| $j$ | $e$ | $g$ | $m$ | $K$ | Odd position | $R$ below |
|---:|---:|---:|---:|---:|---:|---:|
| 14 | 44,143 | 56 | 1 | 16,392 | $e-K$ | 0.00001031 |
| 16 | 167,391 | 186 | 30 | 65,542 | $f-K$ | 0.000001987 |
| 19 | 1,333,371 | 1 | 12 | 524,307 | $f-K$ | 0.004101 |
| 20 | 2,559,039 | 1 | 1 | 1,048,611 | $f-K$ | 0.128430 |
| 21 | 5,378,665 | 436 | 18 | 2,097,158 | $e-K$ | 0.000002913 |
| 25 | 84,987,451 | 560 | 9 | 33,554,460 | $f-K$ | 0.000004443 |

The $j=14$ pair has absolute difference below $0.00002062$ by
direct 96-term summation. The prime endpoint $44,087$ is on the
left. The [small-height scan](close_one.md) required the right
endpoint to be prime $3\bmod4$.

For adjacent endpoints, $s_e-s_{e-1}=s_{e-1}-a_e$ and
$A_m(e)-A_m(e-1)\equiv A_m(e-1)+a_e\bmod 2^m$. In 14 of 15
one-bit winners we found $e-1=2p$ with $p$ prime $3\bmod4$ and
$3\mid e$. The exception at $j=13$ had $e=2p$. With $m\le j$,
the right endpoint was again an odd multiple of three at all scales
except $j=11$. These patterns are empirical.

For rational $S=\sum_n 2^{-n}\varphi(n)$ with odd denominator part
$q$, eventually $qs_i\equiv-qA_m(i)\bmod 2^m$ whenever $i-m$
is sufficiently large. Therefore $R\ge1/(2q)$ for an exact split.
The experiment does not establish $R\to0$ at unbounded scales.

## Verification

The [scanner](free_gap.cpp) computes each block with 64 extra
positions before the earliest left endpoint and 96 after the
latest right endpoint. The label recurrence uses unsigned arithmetic
modulo $2^{64}$. The first set bit of the XOR gives $m$.
For each precision and disjoint gap range it retains the two
smallest values of
$$
  d=|U_e-U_f|,\qquad U_n=\left\lfloor
        2^{32}\sum_{1\le u\le b-n}2^{-u}a_{n+u}\right\rfloor ,
$$
where $b$ is the common right cutoff of that block. Backward integer
halving computes this floor exactly. Since $s_b\le(b+2)/2<2^{26}$,
the omitted scaled tail is less than one. Both endpoint errors
$2^{32}s_n-U_n$ lie in $[0,2)$, so
$$
             (d-2)2^{-32-m}<R<(d+2)2^{-32-m}.
$$
The minimum of the competing lower bounds is determined by the
best remaining candidate in each group. In all 135 rows the winning
upper bound is strictly smaller than this lower bound. The columns
`delta32`, `rival32` and `rival_m` record the comparison.
The $j=14$ one-bit example above uses the tighter direct bounds.

Run in this directory with C++17 and Python 3.

~~~sh
c++ -O3 -Wall -Wextra -std=c++17 free_gap.cpp -o /tmp/free_gap
/tmp/free_gap > /tmp/free_gap.tsv
cmp free_gap.tsv /tmp/free_gap.tsv
python3 -B check_free_gap.py
~~~

The [checker](check_free_gap.py) verifies the reported margins,
current positions, labels and 96-term tail sums by trial division
using [shared routines](check_close_one.py). It independently
enumerates the minima and counts through $j=15$. At larger scales
the exhaustiveness of the search relies on the scanner.
