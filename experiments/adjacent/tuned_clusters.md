# Checking the shortened comparison with two measured tails

The [two-window proof](../../tuned-clusters.md#6-a-shorter-comparison-at-the-first-split)
uses a small tail difference at a later position to shorten a comparison
at the initial split. Here we measure both tails directly in the
[four-gap search](cluster_depths.md). We reproduce the algebra with
finite integer thresholds. These pairs were found by enumeration.

For $X=2^j$, $16\le j\le24$, use the 4,566 pairs $n,n+d$
from that search with equal totients, ordered levels
$3\le m<h\le6$ and a legal depth $K$ making the left current
position prime $3\bmod4$ and the right half-totient even.
Put $t_a=s_{n+a}-s_{n+d+a}$. For each integer $1\le b<j-m$
set $A=j-m-b$ and require
$$
              |t_0|\le 2^{-b}X,\qquad |t_A|\le 2^{-b-3}X .
$$
We use the first 64 terms at each position and add
$(n+d+a+66)/2^{65}$ to the absolute value to bound the remainder.
Then for
$$
  V_A=\sum_{i=0}^{A}2^{-i-1}(a_{n+i}-a_{n+d+i}),\qquad
  a_n=\varphi(n)/2,
$$
the identity and bound are
$$
   \frac{t_0}{2^{m+1}}=\frac{V_A}{2^m}+\frac{t_A}{2^{A+1+m}},
                    \qquad \frac{|t_A|}{2^{A+1+m}}\le\frac1{16}.
$$
The second tail bound alone certifies the shortened comparison.
We require the first as well to check both windows simultaneously.
The resulting sum has $A+1$ terms per endpoint including the
initial zero, a saving of $b+4$ over
[the original comparison](../../local-equal-clusters.md#7-a-sufficient-test-at-the-initial-split).
Certifying the shorter sum by direct measurement takes additional
data beyond it.

| $b$ | Terms saved | Both bounds certified | Outside the midpoint interval |
|---:|---:|---:|---:|
| 1 | 5 | 3,256 | 2,859 |
| 2 | 6 | 2,041 | 1,799 |
| 3 | 7 | 912 | 802 |
| 4 | 8 | 362 | 319 |
| 5 | 9 | 112 | 104 |
| 6 | 10 | 40 | 32 |
| 7 | 11 | 10 | 9 |
| 8 | 12 | 3 | 2 |
| 9 | 13 | 0 | 0 |
| 10 | 14 | 2 | 2 |

For higher $b$ none passed both bounds. Changing $b$ changes the
second position, so the sets need not be nested. The last column
requires $\|V_A/2^m-1/2\|>1/16$.

## One example with 14 terms saved

Take $X=2^{22}$, $K=X$, $n=10{,}535{,}208$, $d=84$.
Both center totients are 3,511,728. The current positions are
6,340,903 and 6,340,987 with totients 6,340,902 and 6,275,520.
The levels before the centers are 3 and 4. The signed difference
therefore splits at $m=3$, then at 4 after the equal incoming terms.

At $b=10$ we use $A=9$. The ten half-totient differences are
$$
 (0,-52246,-169656,702320,-4984,-381930,-54666,-1363932,
      521088,-252768).
$$
They give $V_A/2^m=-23695/128$ with fractional part $113/128$.
The actual tails satisfy $t_0\approx-2961.475$ and
$t_9\approx204.977$, within the respective bounds 4096 and 512.
The missing correction is about $0.02502$, so the fractional part
stays far from $1/2$. The normalized **absolute** error at the
split is about 185.09. The finite result tests a fractional part.

These fixed gaps cannot absorb an arbitrary rational denominator.
Even for a compatible odd part the integrality argument requires
the exponent to have absorbed the denominator's power of two.
The scan gives no asymptotic exclusion.

## Reproduction

From the repository root run

~~~sh
mkdir -p scratch
c++ -O3 -std=c++17 experiments/adjacent/block_totients.cpp -o scratch/block_totients
scratch/block_totients | python3 -B experiments/adjacent/check_tuned_clusters.py > scratch/tuned_clusters.tsv
diff -u experiments/adjacent/tuned_clusters.tsv scratch/tuned_clusters.tsv
~~~

The [checker](check_tuned_clusters.py) uses exact integers for the
thresholds, rechecks the recurrence at a common end cutoff, and
records the first outside example at each $(j,b)$ in the
[table](tuned_clusters.tsv). The last two columns are the certified
upper bounds multiplied by $2^{65}$. Zero example columns mean no
outside example was found at that setting.
