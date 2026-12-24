# Changing the multipliers to recover blocked depths

At $X=2^{24}$, using gaps 12 and 24, **377,418 of 503,317** depths
admitted either choice of the odd position. Adding gaps 84 and 120
raised that to **477,413**. The two explicit multiplicative families
below accounted for 97,264 of the 99,928 recovered depths in the
previously blocked classes.

This is an exploratory check of [the depth result](../../every-depth-clusters.md).
We chose the added gaps after examining residue counts. We enumerate
equal totients directly, with small fixed gaps and a fixed range of
levels. These finite conditions differ from the asymptotic ones.

## What counts

For each $X=2^j$, $16\le j\le24$, take all integer depths
$X\le K\le1.03X$. Search for $n,n+d$ in
$[5X/2,5X/2+2^{\lfloor9j/10\rfloor}]$ with
$$
 \varphi(n)=\varphi(n+d),\qquad
 3\le m=1+v_2(P_{n-1})<h=1+v_2(P_{n+d-1})\le6.
$$
For fixed $(d,m,h)$ we require **two** such starts at the same $K$.

* At one start $u=n-1-K$ is prime $3\bmod4$ and $\varphi(u+d)/2$ is even.
* At the other $u+d$ is prime $3\bmod4$ and $\varphi(u)/2$ is even.

The starts differ because the roles are incompatible. The pairs are
disjoint since a shared center would have to have two different levels.
Each pair gives coefficients $+1,-1$ with odd pairing at the current
positions. The same positions give first splits $m,m+1$ at depths
$K,K+1$. The incoming equal totients double both differences.

## Why the first two gaps missed a quarter of the depths

For all four gaps we need $n\equiv K\bmod4$ and
$n\not\equiv K+1\bmod3$ for either role. For each $K\bmod12$, first
ask only if two starts with one common $(d,m,h)$ pass these conditions.
At $j=24$, gaps 12 and 24 alone ruled out **every** depth
$K\equiv2,5,11\bmod12$ in this search. This accounts for 125,829
of the 125,899 missed depths. The test is a necessary condition,
so it certifies this obstruction without any probabilistic model.

The following choices give further equal totients by multiplicativity.

| $d$ | $n$ | $n+d$ | Common totient |
|---:|---|---|---:|
| 84 | $14(7t+1)$ | $98(t+1)$ | $42t$ |
| 120 | $5(25t+1)$ | $125(t+1)$ | $100t$ |

In each row require both parenthesized factors to be prime and
larger than the constant multipliers. Both slopes 7 and 25 are
$1\bmod3$, so on these rows neither center can be a multiple of
three. The first row gives centers $2\bmod4$ and the second gives
odd centers. For the count 97,264 we require both starts to come
from the same row. The asymptotic proof uses many candidate forms
to avoid assuming either row produces infinitely many prime pairs.

## One recovered depth

At $K=16{,}777{,}217\equiv5\bmod12$, take $d=120$ and $(m,h)=(3,4)$.
Both starts belong to the second row.

| Odd side | $n$ | $t$ | $u$ | $u+120$ | Common center totient |
|---|---:|---:|---:|---:|---:|
| Left | 42,066,005 | 336,528 | 25,288,787 | 25,288,907 | 33,652,800 |
| Right | 42,702,005 | 341,616 | 25,924,787 | 25,924,907 | 34,161,600 |

For [test (7)](../../local-equal-clusters.md#7-a-sufficient-test-at-the-initial-split),
the residues of $V/2^m$ written over $2^{29}$ have numerators
155,048,032 and 197,034,336. Both lie outside the required
neighborhood of the midpoint. At this scale 473,607 depths
allow both roles with this extra test. A fixed finite list of gaps
cannot absorb an arbitrary hypothetical denominator. These counts
give no proof of recurrence at the growing gaps of the theorem.

## Reproduction

Run from the repository root.

~~~sh
mkdir -p scratch
c++ -O3 -std=c++17 experiments/adjacent/block_totients.cpp -o scratch/block_totients
scratch/block_totients | python3 -B experiments/adjacent/check_cluster_depths.py > scratch/cluster_depths.tsv
diff -u experiments/adjacent/cluster_depths.tsv scratch/cluster_depths.tsv
~~~

The [checker](check_cluster_depths.py) uses exact integer bit masks
over depths for each rank, then intersects the two masks at a common
gap and levels. In the [table](cluster_depths.tsv), columns with
`base_` use 12 and 24, as do the four counts by $K\bmod4$ and the
list of possible classes modulo 12. The full search counts equal
pairs, pairs with ordered levels and pairs also outside (7).
`both` and `both_outside` count depths, with the latter requiring
both witnesses outside (7). The next three columns count depths
blocked by the modulo-12 check, recovered in the full search, and
recovered by the two displayed families alone. The final six columns
give one example outside (7) for both roles, preferring a recovered
class when possible.
