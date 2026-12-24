# Short block residues on the equal-neighbor pairs

We ran the [two-position block test](../../short-block-pairs.md)
on the [earlier scan](double_fiber.md) with $X=2^j$, $10\le j\le25$.
The original scan uses the whole dyadic interval. This lies within
the range of the rational obstruction in Section 1 of the test
for the endpoints here. The smaller interval there is needed for
the converse with a preselected pair. We did not restrict the
experiment to that interval.

For each record $n<p$ with verified depth $K$ set $e=n-2$,
$f=p-2$, $u=e-K$, $v=f-K$. The test asks whether
$$
 \left\|\frac1M\sum_{i=1}^{L}2^{L-i}
       \big(\varphi(f+t+i)-\varphi(e+t+i)\big)\right\|\ge1/8.
$$
Throughout the scan $g=6$, $L=6\lceil(j+12)/6\rceil$ and
$M=(2^L-1)/63$. We used the same two positions $u,v$ at every
offset and both tested depths $K+t,K+t+L$. We checked the odd
pairing and legality throughout.

## Counts

The [table](short_blocks.tsv) has 45,775 eligible pairs.
The left and right starts $t=0,2$ are precisely the depths at
which we know the incoming totients agree. Every offset uses
the same sign convention. The first four offsets are $0,1,2,3$.

| Offsets with a hit | Pairs |
|---|---:|
| Left | 34,427 |
| Right | 34,280 |
| Both left and right | 25,741 |
| At least one of left and right | 42,966 |
| At least one of the first four | 44,398 |
| At least one of the first thirteen | 45,771 |

Only four pairs missed at all offsets through 12. For these,
the last five columns give $n,p,K$, the first hitting offset
and the nonnegative residue at that offset. They are zero in
the other rows. The four first hits were at $13,17,14,14$
in order of increasing scale.

The longest delay occurred at $n=4366371$, $p=4391151$,
$K=1463762$, with positions $2902607,2927387$. The residue at
offset 17 was $896739329\bmod1090785345$.

The offsets are dependent. For example, if an idealized uniform
point on the circle were doubled repeatedly, the chance of missing
the threshold on offsets $0,\ldots,h$ would be $2^{-h}/4$.
Indeed the initial signed distance would have to be less than
$2^{-h}/8$. This gives about $2.8$ runs of thirteen misses in a
sample of this size under that marginal model. The actual test
has an additional tail correction, and we have no uniformity
theorem for the starting points. A hit at a finite scale does
not rule out denominators whose odd part fails to divide $63$.

## Reproduction

From the repository root run

~~~sh
mkdir -p scratch
c++ -O3 -std=c++17 experiments/adjacent/double_fiber.cpp -o scratch/double_fiber
scratch/double_fiber | python3 -B experiments/adjacent/check_short_blocks.py > scratch/short_blocks.tsv
diff -u experiments/adjacent/short_blocks.tsv scratch/short_blocks.tsv
~~~

The [checker](check_short_blocks.py) uses integer arithmetic and
trial division. It rolls the residue by doubling, subtracting the
old first totient difference and adding the new last one. This
uses $2^L\equiv1\bmod M$. It also computes the block from scratch
at offsets $0,2,12$ and at every additional offset for the four
remaining pairs.

## Four choices of the order parameter

We repeated the scan for $g=6,24,120,720$ separately, using the
same formula $L=g\lceil(j+g+6)/g\rceil$ and $M=(2^L-1)/(2^g-1)$.
Here $g$ is the parameter in the multiplier $2^g-1$, not the
order of two modulo $M$. We require both positions to be legal
for every offset $0$ through $64$ including the end of the block.
For $g=720$ the block length is $1440$ and this drops 98 pairs.
The joint test asks for **one offset for the same pair** passing
all four tests.

| $g$ | Eligible | Hit at $0$ or $2$ | Hit by $12$ | Hit by $64$ | Latest first hit |
|---|---:|---:|---:|---:|---:|
| 6 | 45,775 | 42,966 | 45,771 | 45,775 | 17 |
| 24 | 45,773 | 42,965 | 45,771 | 45,773 | 14 |
| 120 | 45,759 | 42,861 | 45,756 | 45,759 | 14 |
| 720 | 45,677 | 42,805 | 45,671 | 45,677 | 19 |
| Joint | 45,677 | 24,387 | 44,537 | 45,677 | 36 |

The [per-scale counts](growing_blocks.tsv) include $g=6$ as a
cross-check. The larger values of $g$ test more possible odd
denominators, since $6\mid24\mid120\mid720$. This finite list
cannot catch every possible order. For the [asymptotic version](../../short-block-pairs.md#4-testing-a-growing-set-of-small-orders)
the set of orders grows and offsets may be chosen separately.

Run from the repository root after building the earlier enumerator.

~~~sh
scratch/double_fiber > scratch/block-scan.tsv
c++ -O3 -std=c++17 experiments/adjacent/block_totients.cpp -o scratch/block_totients
scratch/block_totients | python3 -B experiments/adjacent/check_growing_blocks.py scratch/block-scan.tsv > scratch/growing_blocks.tsv
diff -u experiments/adjacent/growing_blocks.tsv scratch/growing_blocks.tsv
~~~

The [totient sieve](block_totients.cpp) streams native 32-bit
unsigned integers to the [checker](check_growing_blocks.py).
The checker sums the first block by two methods and uses exact
integers for every subsequent shift. It prints the delayed joint
hits from offset 30 onward to standard error.

For example the latest first joint hit uses $n=37142431$,
$p=37494271$, $K=12498102$ and positions $24644327,24996167$.
At $t=36$ the four distances to the nearest integer, in increasing
order of $g$, are approximately
$0.4122464,0.3496796,0.2042761,0.4681508$.
At every earlier offset at least one distance is below $1/8$.
Trial division and direct block summation independently verified
all 11 cases with first joint hit at offset 30 or later.
