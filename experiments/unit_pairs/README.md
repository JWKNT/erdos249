# Two signed columns at consecutive depths

There are **21 depths** $4\le K\le2^{22}=4{,}194{,}304$ admitting
a ternary vector on $K+3\le n\le2K+2$ with at most two nonzero
coefficients and
$$
 F_0=\sum_n y_na_n=1,\qquad
 \sum_n y_n W_K(n)\equiv M/2\pmod M,
$$
where $a_n=\varphi(n)/2$, $M=2^{\lfloor 2\log_2 K\rfloor}$ and
$W_K(n)=\sum_{j=1}^K 2^{K-j}a_{n+j}$.
Each of these depths has exactly one such vector. None also has
$F_1=\sum_n y_na_{n+1}=0$. The three solutions beyond $K=2048$
occur at $3835,43578,61670$. The finite search gives no information
about an eventual last solution.

[All solutions](pairs.txt) list $K,M$, the two endpoints $e<f$,
and the signs at columns $e-K,f-K$, in that order.
[Counts by modulus](bands.txt) show 177 endpoint pairs that
meet the weighted condition at some allowed depth. Together
they give 9,258,594 candidate combinations of a pair and a
depth before the unit condition. Of these, 9,113,493 come from
the 62 endpoint pairs at $K\ge65536$. None of those gives a unit.

## Depth gaps

Across all solutions the gaps between successive depths are
$$
 2,1,7,5,3,8,1,2,3,19,19,259,174,29,24,112,33,3124,39743,18092.
$$
The 21 solutions use 16 distinct endpoint pairs. These are all
pairs that work at more than one depth. The sign column gives
the coefficient at $e-K$ at the listed depths. The last column
includes every pairwise depth gap within the row.

| Endpoints | Depths | Signs | Gaps |
|---|---|---|---|
| 66, 68 | 25, 28 | −, + | 3 |
| 85, 91 | 36, 37, 39 | +, −, − | 1, 2, 3 |
| 1396, 1492 | 513, 678 | +, − | 165 |
| 1404, 1408 | 542, 566 | −, − | 24 |

For instance the last row uses twice the twin primes $(431,433)$
at depth 542 and twice $(419,421)$ at depth 566. In each case
$\varphi(2p)=p-1$ gives the required unit after taking the
larger column minus the smaller one.

More generally let $y'$ be the vector at the larger depth $K'$
for a repeated pair, and let $s,s'$ be the listed signs at
$K,K'$. Then $F_{K'-K}(y')=s's$ by translating both columns.
Thus the six repeated-endpoint gaps give exact signed units
also at a nonzero shift, with the sign determined by the table.

## How the enumeration works

Since $a_n\ge2$ for $n\ge7$, a unit with at most two terms must
use opposite signs. For $K\ge4$ we have $2^K\ge K^2\ge M$.
Put $m=\log_2 M$. Each endpoint has a label
$$
 A_e=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod M .
$$
It satisfies $W_K(e-K)\equiv A_e\pmod M$ for every depth in
the same modulus range. Opposite signed terms give the target
exactly when the two labels coincide modulo $M/2$ and have
different top bits. An endpoint pair cannot qualify at two
different moduli. The larger modulus would require equality
at the smaller one.

For a maximal range $B\le K\le C$ with constant $M$, generate
all endpoint labels on $[2B+3,3C+2]$ from the recurrence
$A_{e+1}\equiv2A_e+a_{e+1}$. Sort by label and match lower
and upper halves by two pointers, including all collisions of
equal labels. For each candidate $e<f$ the complete range to test is
$$
 \max(B,\lfloor f/3\rfloor)\le K\le
 \min(C,\lfloor(e-3)/2\rfloor).
$$
Indeed $f\le3K+2$ is equivalent to $\lfloor f/3\rfloor\le K$,
and the other endpoint requires $e\ge2K+3$. Check
$|a_{e-K}-a_{f-K}|=1$ at each such depth. This last check
determines the signs.

## Reproduction

Run in this directory.

```sh
c++ -O3 -std=c++17 pairs.cpp -o pairs
./pairs 4194304 | cmp - pairs.txt
c++ -O3 -std=c++17 verify.cpp -o verify
./verify | cmp - bands.txt
```

The first program takes an inclusive last depth, up to $2^{22}$.
The second independently enumerates the full range with a linear
totient sieve, direct $m$-term sums, hash buckets instead of sorting
and explicit endpoint membership tests. It checks all signed
solutions against `pairs.txt` and prints the counts.
Peak resident sizes were 272 MB and 147 MB respectively on the
test machine.
