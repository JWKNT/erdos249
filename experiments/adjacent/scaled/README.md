# Adjacent positions at scaled primes

For $X=2^j$, $11\le j\le25$, $1\le m\le6$, let $F=2^m$.
Take $t=Fp\in[2.46X,2.51X]$ with $p\equiv3\bmod8$ prime and
all prime factors of $(p-1)/2$ greater than $X^{1/5}$. Using the
[scaled prime notation](../../../scaled-anchors.md), require
$A_m(t-1)=0$. Then $A_m(t)=a_t\bmod F=F/2$. The **label** sample
uses exactly these conditions. The **block** subsample also
requires $F\mid a_{t-k}$ for every $1\le k\le m$.

The [scan](scan.cpp) minimizes $\max(A,B)$ over each sample
for each $(j,m)$, requiring positive coprime weights with
$$
   A\text{ odd},\quad \max(A,B)\le 2X/F,\qquad
                     |A s_t-B s_{t-1}|<F/j .                   \tag{1}
$$
This forces the exact midpoint. Each reported example has a
checked legal depth $K$ and odd current pairing. If (1) persisted
at unbounded $j$ this would prove irrationality since the
normalized error is below $1/j$. The [multiplicative construction](../../../scaled-ratios.md)
recovers every displayed pair of coefficients at the same bit
with a weaker bound on the real error.

## Results

The [output](scan.tsv) gives one minimum per successful row.
A height of zero means no success within the cap. The signed
error is given as a decimal for readability.

| Bit | Block anchors | Successful scales | Label anchors | Successful scales |
|---:|---:|---:|---:|---:|
|1|5,329|10|5,329|10|
|2|2,153|9|2,430|9|
|3|274|5|854|7|
|4|40|3|196|6|
|5|0|0|71|3|
|6|0|0|14|0|

All 62 reported minima, representing 39 distinct examples, have
$B>A$. At $X=2^{25}$ and $m=3$, replacing block divisibility by
the exact label reduces the minimum height from $611{,}894$
to $145{,}069$. At $m=5$ the label sample gives the example
$t=83{,}802{,}976$, $A=410{,}743$, $B=483{,}839$ with
error about $-0.47365$. There are no block anchors at that bit
on these scales.

## Independent checks

The C++ scan uses [segmented totients](../gap_segment.hpp) and the
backward recurrence with scale $Q=2^{54}$ and 112 extra terms.
Integer halving gives the exact floor of the scaled truncated sum.
The omitted tail is below one scaled unit since
$s_i\le(i+2)/2<2^{26}$ at the truncation point. Thus the scaled
tails lie in $[x,x+2)$ and $[y,y+2)$ for the integers used by the
scan. Only the nearest integer to $Ax/y$ can work for $B$, since
$jy>2QF+8j(2X/F)$, which the scan checks. This nearest integer
is nondecreasing with $A$. The scan tracks it by additions,
testing odd $A$ until the height cannot improve the current
minimum or the cap is exceeded. Bounds on $Ax-By$ decide each
candidate with its full rounding allowance.

[The Python check](verify.py) independently counts eligible anchors
and checks all witnesses using direct 112-term integer sums.
It excludes all smaller heights, or the entire cap for unsuccessful
rows, without iterating through the coefficients. For a cap $C$,
let $x,y$ now be the direct truncated sums multiplied by $j2^{112}$,
and $e=2^{112}F+2jC\,2^{26}$. Every possible success must satisfy
$|Ax-By|\le e$. For odd $A\le\min(C,\lfloor(Cy+e)/x\rfloor)$,
the number of possible $B$ is
$$
        \left\lfloor\frac{Ax+e}{y}\right\rfloor
           -\left\lfloor\frac{Ax-e-1}{y}\right\rfloor .
$$
Indeed $x>e$ and $y>2e$ ensure the counted integers lie in
$[1,C]$. The verifier sums both floors by Euclidean recursion
and checks that their difference is zero. Even the relaxed test
without coprimality has no smaller solution.

Run from this directory with assertions enabled.

```sh
c++ -O3 -std=c++17 scan.cpp -o /tmp/scaled_scan
/tmp/scaled_scan > scan.tsv
python3 verify.py
python3 ratios.py
```
