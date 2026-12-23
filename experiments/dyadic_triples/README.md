# Powers of two in the three-column unit

In the [translated triple classification](../prime_frames/multipliers.md)
let both multipliers be powers of two. For odd primes $v,u,p$,
integers $k,l\ge0$ and $s=\pm1$ use
$$
 x=2^{k+1}v,\qquad y=2^{l+1}u,\qquad x<y,\qquad
 b=2^k+2^l+2s-1,\qquad p=(x+y)/2-b.
$$
Take the three distinct columns $x,y,p$ with signs $s,s,-s$ in
$[K+3,2K+2]$. Write
$$
 F_j=s(\varphi(x+j)+\varphi(y+j)-\varphi(p+j))/2.
$$
Then $F_0=1$ identically. Require the weighted sum
$\sum_{j=1}^K 2^{K-j} F_j$ to be $2^{m-1}\bmod 2^m$ at
$m=\lfloor2\log_2 K\rfloor$.

## Results for all depths from 4 through 131,071

There are **780 solutions at 778 depths**. Two depths have two
solutions apiece. Every precision band $m=19,\ldots,33$ contains
a solution. There are 306 solutions for $s=1$ and 474 for $s=-1$.
The [earlier family](../three_shapes/README.md) with $k=l=0$
supplies 108 of these. The largest counts by multiplier pair are

| $2^{k+1}$ | $2^{l+1}$ | Solutions |
|---:|---:|---:|
| 2 | 2 | 108 |
| 4 | 2 | 106 |
| 2 | 4 | 98 |
| 4 | 4 | 59 |
| 2 | 8 | 57 |
| 8 | 2 | 52 |

The scan finds 1,003 patterns of endpoints, exponents and sign
at 528 distinct endpoint triples, counting across bands. Of
those, 234 patterns on 160 triples admit a prime translation.
At 33 bits the endpoints $247181,326051,286616$ alone give 73
depths. None of the 780 solutions has $F_1=0$.

## Why the next odd shifts do not vanish in this range

Let $P=\prod_{3\le q\le79,\ q\ {\rm prime}}q
=1608822383670336453949542277065$. For any positive odd
shift $j$ with $y+j<P$ we have **$sF_j>0$**, whether or not
the weighted residue works.

Indeed every odd $3\le N<P$ satisfies $\varphi(N)>(N+1)/4$.
Such an $N$ has at most as many distinct prime factors as
there are odd primes through 73. Choosing those smallest primes
minimizes the product of the factors $1-1/q$, giving
$$
        \frac{\varphi(N)}N\ge\prod_{3\le q\le73,\ q\ {\rm prime}}
                     (1-1/q)>0.252 .
$$
This suffices for $N\ge125$. Below 125 at most three odd
prime factors occur and the ratio is at least $16/35$.
Now $p+j$ is even and $b\ge-1$. Therefore
$$
 \varphi(x+j)+\varphi(y+j)>
        (x+y+2j+2)/4\ge(p+j)/2\ge\varphi(p+j).
$$
The threshold is finite. At much larger indices the
[shift construction](../prime_frames/profiles.md) permits arbitrary
signs on any finite list at lower midpoint precision.

## Exhaustion and audit

Let $e=K+x,f=K+y,g=K+p$ and $a=(y-x)/2$. Enumerate $e,a$
by band as in the [earlier scan](../three_shapes/README.md#family-and-exhaustive-search),
with $f=e+2a$, $g=e+a-b$. We always have $g<f$ since
$b=-1$ forces $k=l=0$ and even $a$. The two odd prime parts
require $v_2(a)=\min(k,l)$ for $k\ne l$ and $v_2(a)>k$ for
$k=l$. Also $6\max(2^k,2^l)\le 2K+2$. For each surviving
endpoint triple the two valuations prescribe a depth class
modulo $4\max(2^k,2^l)$. Test all its legal depths for primality.

Run [the scanner](scan.cpp) and [the audit](audit.py) in this directory.

```sh
c++ -std=c++17 -O3 -march=native -Wall -Wextra scan.cpp -o scan
./scan 17 > bands.tsv
python3 -B audit.py
```

The audit checks every [pattern](hits.tsv), [solution](units.tsv)
and [band count](bands.tsv) by recomputing labels with trial division
and enumerating all compatible depths for each pattern. It separately
exhausts the family through $K=255$ using the full weighted integers,
recovering all 11 small solutions.
