# Consecutive odd weights on adjacent positions

This finite test of [consecutive odd weights](../../../consecutive-odd.md)
requires the endpoints to be just one apart. For $X=2^j$, $11\le j\le25$,
take all adjacent pairs in $[2.4X,2.7X]$. With $a_u=\varphi(u)/2$ write
$$
 s_i=\sum_{r\ge1}2^{-r}a_{i+r},\qquad
 A_m(i)=\sum_{r=0}^{m-1}2^r a_{i-r}\bmod 2^m .
$$
Order each pair as $i,f$ with $s_i<s_f$. For odd $n\ge3$ we seek
$$
 n A_m(i)-(n-2)A_m(f)\equiv 2^{m-1}\pmod{2^m},\qquad
 |n s_i-(n-2)s_f|<2^m/j.                               \tag{1}
$$

* **Matched** requires the two labels to have a common valuation
  $v$ and the same odd part modulo four. Take $m=v+2$. The
  congruence holds automatically since the difference reduces
  to $2A_m(f)$. The search covers every odd height.
* **Free** drops the label restriction and takes odd $n\le255$
  and $1\le m\le\lceil3\ln\ln X\rceil+3$. For any given $n$
  only the first differing bit of the weighted labels can work.

## Results

The matched test succeeded for **13 of 1,365,729 eligible pairs**
across 8 scales. The free test succeeded for **79 of 20,132,030
pairs** across all 15 scales. Each count includes each adjacent pair
at most once in its own test. The two tests have different height
and precision ranges.

| $j$ | Matched hits | Minimum $n$ | Free hits | Minimum $n$ |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 0 | — | 3 | 11 |
| 12 | 2 | 15 | 5 | 15 |
| 13 | 0 | — | 2 | 25 |
| 14 | 0 | — | 2 | 7 |
| 15 | 1 | 63 | 10 | 7 |
| 16 | 0 | — | 7 | 9 |
| 17 | 0 | — | 6 | 7 |
| 18 | 1 | 61 | 5 | 21 |
| 19 | 3 | 9 | 6 | 7 |
| 20 | 0 | — | 3 | 17 |
| 21 | 2 | 27 | 5 | 7 |
| 22 | 2 | 7 | 9 | 7 |
| 23 | 1 | 15 | 5 | 9 |
| 24 | 0 | — | 5 | 7 |
| 25 | 1 | 41,345 | 6 | 11 |

For example at $j=25$ the sole matched success has
$(i,f)=(82965182,82965183)$, $m=4$, and $n=41345$.
Its signed error is about $0.38237136$, below $16/25$.
At the same scale the free minimum is $n=11$ with $m=5$.

[The output](scan.tsv) gives the smallest successful $n$ per
scale and test, breaking ties by the smaller left endpoint.
The fields `smaller_at` and `larger_at` mean $i,f$ in tail order.
The field `max_m` is the greatest eligible precision in the matched
sample or the stated cap in the free test. Zeroes from `n` onward
indicate no success. The final two fields approximate the signed
error in (1) and its absolute value divided by $2^m/j$.

Each reported witness has a depth $X\le K\le1.05X$ with
$u=i-K$, $w=f-K$ in $[K+3,2K+2]$. The scan requires $u$ prime
and $3\bmod4$ and $a_w$ even. Thus $n a_u-(n-2)a_w$ is odd.
Because $m\le K$, the last $m$ digits of
$W_K(u)=\sum_{t=1}^K2^{K-t}a_{u+t}$ give $A_m(i)$, and similarly
for $w$. The counts measure (1) alone. We find and check $K$
for the displayed winners.

Either test succeeding at unbounded $j$ would prove irrationality.
Indeed, for rational $S=\sum_{r\ge1}2^{-r}\varphi(r)$ with odd
denominator part $q$, the [tail identity](../../../consecutive-odd.md#3-transferring-to-and-from-irrationality)
gives $qA_m(i)\equiv-qs_i\pmod{2^m}$ eventually, and similarly
at $f$. The valuation defining the matched precision satisfies
$v=v_2(a_{\max(i,f)})$ by the adjacent label recurrence, so even
in that test $m=O(\ln X)$. The midpoint would force the absolute
error to be at least $2^{m-1}/q$, contradicting (1) once $j>2q$.
The finite scans leave that infinite occurrence open.

## Exhaustiveness

[The C++ scan](scan.cpp) uses the [segmented sieve](../gap_segment.hpp).
It processes blocks of at most $2^{19}$ left endpoints, including the
next endpoint to cover the boundary. It computes labels modulo $2^{64}$
using $A(i+1)=2A(i)+a_{i+1}$, with 64 preceding indices available.
The program checks that all required valuations are determined within
these bits. All weighted label arithmetic is unsigned modulo $2^{64}$.

For $Q=2^{54}$ it cuts the real series off 112 indices beyond the
last endpoint of each block. The backward recurrence floors the
scaled truncated tails exactly, since
$\lfloor(\lfloor z\rfloor+c)/2\rfloor=\lfloor(z+c)/2\rfloor$
for an integer $c$. The omitted scaled tail is below
$Q2^{-112}2^{26}<1$ by $s_t\le(t+2)/2$. Thus for the computed
integers $l,h$ we have
$$
              Qs_i\in[l,l+2),\qquad Qs_f\in[h,h+2).
$$
The scan checks $g=h-l>2$ for every pair, certifying the ordering.
For the precision ceiling $M$ on this pair put $C=Q2^M$. Since
the signed error equals $2s_f-n(s_f-s_i)$, any hit must satisfy
$$
         nj(g+2)>2jh-C,\qquad nj(g-2)<2j(h+2)+C .
$$
The first inequality supplies the starting odd height. The second
supplies a stopping bound. On each eligible matched pair the code
also checks that $n=2^{42}$ is already above that bound.
It tests odd heights in increasing order until the first success.

For a candidate with midpoint at $m$, put $e=2h-ng$.
The true signed error times $jQ$ lies between
$j(e-2(n-2))$ and $j(e+2n)$. The scan compares this entire
interval with $(-Q2^m,Q2^m)$ using signed 128-bit integers and
stops on any ambiguous comparison. No ambiguity occurred.
Only the two approximate output fields use rounded residuals.

## Reproduction

From this directory, keeping assertions enabled, run

```sh
clang++ -std=c++17 -O3 scan.cpp -o /tmp/odd_weights
/tmp/odd_weights > scan.tsv
python3 -B verify.py
```

[The Python verifier](verify.py) uses trial division and direct
112-term sums on each displayed witness, with a separate integer
bound for the remainder. It checks the legal depth, parity and
weighted columns, and independently enumerates the full two tests
at $j=11,12,13,14$. For the larger scales the minimum and count
claims depend on the exhaustive C++ scan.
