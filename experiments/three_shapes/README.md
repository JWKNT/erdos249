# A three-column unit at the quadratic modulus

We exhaust one family of [three-column pairings](../prime_frames/three.md)
for $4\le K<2^{19}$, at $m=\lfloor 2\log_2 K\rfloor$. Put
$a_n=\varphi(n)/2$, $F_j=\sum_n y_n a_{n+j}$. The target is
$$
     F_0=1,\qquad \sum_{j=1}^K2^{K-j}F_j\equiv 2^{m-1}\pmod{2^m}.
$$

**Results.** There are 581 solutions in the family, at 581 different
depths. Of 41 endpoint patterns passing the midpoint and depth
conditions, 21 have a prime translation. The two signs give 319
and 262 solutions respectively. None also has $F_1=0$.
The first and last hits are

| $K$ | $m$ | Signed columns | $F_1$ |
|---:|---:|:---|---:|
| 39 | 10 | $-[46]-[74]+[61]$ | −28 |
| 523,319 | 37 | $[621022]+[757138]-[689077]$ | 488,304 |

A single pattern at 37 bits accounts for **275 depths**. It has
endpoints $1{,}144{,}341$, $1{,}280{,}457$, $1{,}212{,}396$.
The pattern counts show why it matters to distinguish a new
midpoint from another prime translation of an old one.

## Family and exhaustive search

Choose $b=3$ or $-1$ and $s=(b-1)/2$. Use
$$
 y=s\big([2v]+[2v+2a]-[2v+a-b]\big)
$$
for $a>0$ and primes $v,v+a,2v+a-b$. Require three distinct
columns in $[K+3,2K+2]$. Then $F_0=s(b-1)/2=1$.
These conditions force $v\ge5$ and $a$ even.

Over the entire precision band $B\le K\le C$, compute
$A_e=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod{2^m}$ by the doubling
recurrence. Enumerate $e=K+2v$ and even $a\ge2$, with endpoints
$e,f=e+2a,g=e+a-b$ in $[2B+3,3C+2]$. Since $2K+3\le e$
and $f\le3K+2$, one must have $e\ge4a+5$. The third endpoint
can precede the first when $a=2,b=3$. In all cases $f$ is largest.
Keep precisely the patterns satisfying
$$
       A_e+A_f-A_g\equiv 2^{m-1}\pmod{2^m}
$$
with a legal depth $K\equiv e-2\bmod4$. Check primality at every
such depth. The low-word prefilter in the [scanner](scan.cpp)
is followed by full modular equality.

## Reproduction

Run in this directory with C++17 and Python 3.9 or newer.

```sh
c++ -std=c++17 -O3 -march=native -Wall -Wextra scan.cpp -o scan
./scan 19 > bands.tsv
python3 -B audit.py
```

[Band counts](bands.tsv), [patterns](hits.tsv) and [all solutions](units.tsv)
use the order $e,f,g$. The [audit](audit.py) recomputes the labels
by trial division for every pattern and checks all its legal depths.
Through $K=255$ it also exhausts the family independently, computing
totients by counting coprime integers and using the full weighted sums.
The proof of existence at unbounded depths currently applies only
at the lower precision in the linked theorem.
