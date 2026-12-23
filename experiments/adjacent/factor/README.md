# Can the prescribed bit survive a smaller coefficient budget?

Use $X=2^j$, $11\le j\le25$, and all primes $p\in[2.46X,2.51X]$
with $1\le m=v_2(p-1)\le6$, a prime factor $q>p^{0.61}$ of
$p-1$, and
$$
   2^m\mid a_{p+1},\qquad 2^m\mid a_{p-i}\quad(1\le i\le m),
   \qquad a_n=\varphi(n)/2 .
$$
The [large-factor theorem](../../../adjacent-shifted.md) allows a
choice of bit at small height. This experiment insists on the
original bit $m$, with coefficients $+A,-B$ on $p,p+\sigma$ for
$\sigma=-1$ (left) or $+1$ (right). Put
$N=\lfloor p^{0.61}\rfloor$. Require positive coprime $A,B<N$
and $A$ odd. This gives the midpoint at exactly $m$ because
the labels at $p-1,p,p+1$ are $0,2^{m-1},0$ modulo $2^m$.

For $s_t=\sum_{r\ge1}2^{-r}a_{t+r}$ use two strict thresholds.

* The first test asks for $|A s_p-B s_{p+\sigma}|< a_p/N$.
* The tight test asks for $|A s_p-B s_{p+\sigma}|<2^m/j$.
  A hit at arbitrarily large scales in this test would prove
  irrationality by the [tail identity](../../../adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase).

## Counts

| Test | Left only | Right only | Both | Neither |
|:--|--:|--:|--:|--:|
| First | 7,520 | 9,515 | 43,446 | 1,693 |
| Tight | 21 | 18 | 0 | 62,135 |

All counts use the same 62,174 primes. Thus the smaller budget
works at the prescribed bit for 60,481 of them under the first
threshold. The failures preclude a uniform claim at **these finite
parameters**. The [data](scan.tsv) use disjoint counts in each
group of three columns. In each row with tight successes the
last seven columns give the least tight height, the prime,
the side, the two weights, a legal depth with odd current
pairing and the signed tight error. Ties are broken by
$(p,\sigma,A,B)$, and zeros indicate no tight success.

There were 18 successful rows across 9 scales. The lowest
height was 67 at $p=164357$, with weights $+67,-45$ on $p,p-1$.
All 18 reported minima put the larger coefficient on the prime.
For the left pair $s_{p-1}-s_p\gg p$ as $p$ grows, by the
[prime endpoint bound](../../../prime-odd.md#1-the-obstruction-at-nine),
so the orientation is necessary for a small error. On the right
the recurrence instead gives the condition $A<2B$ for fixed
weights with a sufficiently large power saving. The
[ratio result](../../../factor-ratios.md) explains the two sides
and gives infinitely many occurrences with a weaker error.

## Checks

[The integer scan](scan.py) sieves the totients and finds any
prime factor above the cutoff by removing all primes through
the square root of the largest argument. That square root is
below $p^{0.61}$ on these intervals. The cap is certified by
raising integers to the hundredth power. The scaled tails
use the backward recurrence with scale $2^{80}$ and 128
extra terms, giving intervals of width two as in the
[scaled prime scan](../scaled/README.md#independent-checks).
Two Euclidean floor sums test each height cap, with the
threshold relaxed and tightened to allow for the entire
interval error. Removing any gcd preserves oddness of $A$
and decreases the error, so existence testing can ignore
coprimality. Bisection gives the least successful height.
The final witnesses are checked by trial division and direct
128-term sums, including the current pairing.

[The second implementation](check.cpp) enumerates odd $A$
directly with the nearest integer $B$. It uses a separate
segmented sieve, trial factorization and direct 75-term sums
with a rigorous remainder bound. It agrees on all 90 rows,
including counts and minimum coefficient pairs.

Run from this directory with assertions enabled.

```sh
python3 -B scan.py > scan.tsv
c++ -std=c++17 -O3 check.cpp -o /tmp/factor_check
/tmp/factor_check < scan.tsv
```

## Minimum repairs

For the 1,693 primes that failed the first test on both sides,
[the exact formula](../../../first-repair.md) gives two options.
Keep the strict error $<a_p/N$ throughout.

* At **exactly** $m$, the median minimum height divided by $N$
  was $1.3668$ to four decimals. Of the 1,693 cases, 1,356 needed
  less than $2N$, and 1,614 needed less than $4N$. The worst
  was $p=84042877$, $m=2$, $N=68225$. The least height was
  $1199661$ on the right with $B=1085954$, about $17.584N$.
* At height **below** $N$, the counts by minimum extra bits
  were as follows. The determinant bound was exact 1,125 times.

| Extra bits | 1 | 2 | 3 | 4 | 5 |
|:--|--:|--:|--:|--:|--:|
| Primes | 1,266 | 331 | 82 | 11 | 3 |

These are finite maxima. The [full table](repair.tsv) records
the unique primitive approximant $(u,v)$ on each side at the
original height and the first acceptable weights $(A,B)$ at the
original bit. The columns `kL,kR` are the first working bits of
the primitive approximants, `det` is the signed integer $D$ in
the proof, and `H,k` are the smaller heights and bits respectively.
They can come from different sides.

Run `python3 -B repair.py > repair.tsv`. The [script](repair.py)
checks the first scan against its saved output. It bounds the
quotient in the minimum-height formula from both sides with
integers, verifies each height and its predecessor separately
by floor sums, and computes the higher labels by trial division.
