# Three positive entries with a prime anchor

Use the $K$ columns indexed by $K+3\le n\le 2K+2$, with
$$
       a_n=\varphi(n)/2,\quad
       W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j},\quad
       M=K^2,\quad K=2^\ell.
$$
Require one positive prime index $p\equiv3\bmod4$ and two
distinct even entries, meaning $a_u,a_v$ are both even.
For each sign $s$ separately count the residues of
$$
                     W_K(p)+sW_K(u)+sW_K(v)\pmod M.
$$
Thus the current pairing is odd. With $s=+1$ the whole coefficient
vector belongs to $\{0,1\}^K$ and has weight exactly three.

**Every residue occurs for each sign separately at every tested
power of two from 1,024 through 32,768.** Both signs have misses
at every smaller tested power from 16 through 512. At $K=512$,
for example, there were 18 misses with $s=+1$ and 23 with
$s=-1$. See the [complete table](fixed_signs.tsv). This strengthens
the [earlier finite coverage test](coverage.md) on these six depths.
The counts in the table below stop at the first successful prefix
of the prime indices in increasing order.

| $K$ | Residues | First primes needed for $+,+,+$ | First primes needed for $+,-,-$ |
|---:|---:|---:|---:|
| 1,024 | 1,048,576 | 67 | 66 |
| 2,048 | 4,194,304 | 81 | 77 |
| 4,096 | 16,777,216 | 79 | 85 |
| 8,192 | 67,108,864 | 93 | 87 |
| 16,384 | 268,435,456 | 97 | 96 |
| 32,768 | 1,073,741,824 | 128 | 120 |

Even without any parity or prime conditions, at most two
positive entries cover at most $1+K+\binom K2<K^2$ residues
for $K>2$. So three is optimal for **full coverage** on the
six successful depths. One particular target can of course be
easier.

## The same prime for every midpoint at 32,768

The [list of 30 triples](positive.tsv) uses $p=32887$ throughout,
with $s=+1$ and separate $u,v$ for each $1\le m\le30$.
The last row gives
$$
 \begin{aligned}
   (p,u,v)&=(32887,45664,48924),\\
   (a_p,a_u,a_v)&=(16443,11408,8100),\\
   (W_K(p),W_K(u),W_K(v))&\equiv
       (148520424,1056304376,405787936)\pmod{2^{30}}.
 \end{aligned}
$$
The current pairing is $35951$ and the weighted sum is
$536870912\bmod 1073741824$. For just that last midpoint,
[the two-position witness](../halfway.md) at $46751,63856$
already works with both signs positive and current pairing $38063$.

## Reproduction

From this directory run

~~~sh
c++ -O3 -std=c++17 fixed_signs.cpp -o /tmp/erdos249-fixed
/tmp/erdos249-fixed 4 15 > fixed_signs.tsv
python3 -B fixed_signs.py
~~~

The [scanner](fixed_signs.cpp) forms a bitmap of all two-even
sums on distinct indices. It uses [cyclic shifts](residue_bits.hpp)
by $sW_K(p)$ for successive primes. For $s=-1$ this counts the
negatives of the desired labels, preserving the number reached
at every precision. The `two` column of the table counts
$W_K(p)+sW_K(u)$, `three` counts exactly three positions, and
`full_bits` is the largest fully covered precision for the triples.
At the largest depth each bitmap takes 128 MiB.

The [Python check](fixed_signs.py) recounts totients by gcd and
enumerates triples directly through 512. It searches for the
first prime working at all midpoints at 32,768, then verifies the
30 witnesses by trial division and direct calculation of the final
$m$ summands of each column. The complete large bitmaps are from
the C++ scan. These are finite results. Extending even the midpoint
claim to unbounded powers of two would prove irrationality.
