# Which part supplies the next bit?

We tested the two disjoint pairs of the
[prime 37 example](prime_37.md) on a wider search.
In 438 of 859 comparisons the next bit differs. On a subset
of 739 comparisons the test reduces to **one bit of the
difference of the gaps versus one bit from the two blocks**.
Both directions of disagreement occur.

## Exact decomposition

Write $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
For an ordered pair $(n,v)$ set
$$
 \begin{aligned}
 U(n,v)&=\sum_{j=0}^D 2^{D-j}(a_{n+j}-a_{v+j}),\\
 R(n,v)&=P_{n+D}-P_{v+D}
       =2^{D+1}(P_{n-1}-P_{v-1})+U(n,v),\\
 H(n,v)&=s_{n+D}-s_{v+D}.
 \end{aligned}
$$
Take disjoint pairs $(n,v)$ and $(y,z)$. Each pair has
equal incoming totients, so the $j=0$ summand vanishes.
Use $d=D+1+h$, $B=2^d$. Require identical individual labels
$P_{n-1}\equiv P_{y-1}$ and $P_{v-1}\equiv P_{z-1}$ modulo
$2^h$, and identical $R\bmod B$. Then $U$ also agrees
modulo $B$.

Suppose for all four centers $w$ we have $w-1$ prime and
$P_{w-2}\equiv0\bmod 2^h$. The latter is a condition of
[the prime predecessor construction](../../short-dyadic-collisions.md#5-prime-predecessors-with-the-marker-and-early-levels).
Then $P_{w-1}\equiv w/2-1\bmod 2^{h+1}$ and both quotients below
are integral:
$$
    G=\frac{n-v-y+z}{2^{h+1}},\qquad
    V=\frac{U(n,v)-U(y,z)}{B}.
$$
Consequently
$$
   \frac{R(n,v)-R(y,z)}{B}\equiv G+V\pmod 2 .                 \tag{1}
$$
A split at the first extra bit is exactly disagreement of
$G$ and $V$ modulo two. This uses only the four indices and
the totients at offsets $1,\ldots,D$ once the stated conditions
have been checked.

In the infinite construction, rationality forces agreement for
all sufficiently large scales. In fact if $q$ is the odd part of
the denominator and $E,F$ are the differences between the rows
of $R,H$, then $q(E+F)$ is divisible by $2B$ eventually.
This follows from $P_j+s_j=2^{j-1}(S-3/4)$, since
$d=O(\log X)$ and the centers are comparable to $X$. With
$B/X\to\infty$, we have $|qF|<B$, so $B\mid E$ implies
$F=0$ and $2B\mid E$. It would suffice to force either
off-diagonal cell of the following table at unbounded scales
under those conditions.

## Observations

| $G\bmod2$ | $V\bmod2=0$ | $V\bmod2=1$ |
|---:|---:|---:|
| 0 | 167 | **189** |
| 1 | **198** | 185 |

Each entry counts one comparison of two ordered pairs.
The table includes the 739 comparisons with all four
$P_{w-2}\equiv0\bmod 2^h$. In the 189 upper-right cases the
gap difference contributes zero to (1), so the new bit comes
entirely from the block. In the 198 lower-left cases the
two blocks still agree modulo $2B$.

Across all 859 comparisons the first additional bit where
$R$ differs, numbering the next bit as one, was distributed
as follows.

| Bit | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Count | 438 | 197 | 111 | 55 | 29 | 15 | 2 | 4 | 4 | 2 | 2 |

* For the 52 comparisons with $B>\max(n,v,y,z)+D+2$ the
  entire possible range of $H$ has length less than $B$.
  Of those, 26 split immediately and 23 have opposite signs
  of $H$.
* The actual tails in all 859 comparisons are separated by
  disjoint intervals using 48 later terms per center. For
  523 comparisons both intervals lie strictly inside
  $(-B/2,B/2)$. Of those, 254 have opposite signs and 136
  have both opposite signs and an immediate split.
* The sample is dominated by $m=1$. Only 64 comparisons have
  $m\ge2$, of which 35 split immediately. Only seven have
  both $m\ge2$ and the full range condition above.

These are counts on selected finite matches. Centers may recur
in different comparisons and the figures do not establish
independence or a limiting probability.

## Reproduction

For $19\le j\le24$ use even centers $2^{j+1}+32\le w\le2^{j+2}$
with prime predecessor and delays $j-4\le D\le j+2$.
Group by $\varphi(w)$ and consider both orientations of
each distinct pair in a group. Require
$m=v_2(n-v)=1+v_2(P_{n-1}-P_{v-1})\le10$ and set $h=m$.
Factor $\gcd(n+D+1,v+D+2)$ and index the pair by each prime
$p>D+2$ in that gcd, the two early labels modulo $2^h$,
$m$ and $R\bmod B$. Compare all disjoint pairs with the same
key. The equal totient can differ between the two rows.

For each match search up to 10,000 above the least legal depth
$K\ge2^j$ with $K+4\le w-1-K\le2K+2$ for all centers,
stopping at the upper legal limit. Keep the first depth making
$n-1-K,y-1-K$ prime $3\bmod4$ and the other two current
half-totients even. Thus the two positions in each row have
odd pairing and exact doubling at consecutive depths.
The varying widths and small levels differ from the asymptotic
construction.

The [search](lift_scan.cpp) uses unsigned arithmetic modulo
$2^{64}$ for prefixes. The [verifier](check_lift_scan.py)
checks the [saved rows](lift_scan.tsv) using prime trial
division and integer arithmetic. It bounds the 48-term
remainder in each $H$ by $(\max(n,v)+D+50)/2^{49}$.
From this directory run

```sh
clang++ -std=c++20 -O3 lift_scan.cpp -o /tmp/lift_scan
/tmp/lift_scan > /tmp/lift_scan.tsv
cmp /tmp/lift_scan.tsv lift_scan.tsv
python3 -B check_lift_scan.py
```
