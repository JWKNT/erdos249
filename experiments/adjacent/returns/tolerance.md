# Splits at shrinking rounding tolerances

This extends [the finite frequency experiment](../../../chen-frequency.md#6-three-observed-returns-on-one-fixed-pair).
There are two different ways to shrink the tolerance. Requiring
both copies to round individually can leave no repeated gaps.
Requiring their **difference** to round well still gives examples
on two translated copies of the same two positions.

## Design

Use the same notation $X=2^j$, $a_i=\varphi(i)/2$,
$P_i=2P_{i-1}+a_i$, $P_2=0$, $T_i=\sum_{k\ge0}2^{-k-1}a_{i+k}$.
For $n>v$ write
$$
 P=P_{n-1}-P_{v-1},\quad A=a_n-a_v,\quad
 T=T_n-T_v=J+e
$$
with $J$ the nearest integer. Take $4\mid n-v$,
$2A+a_{n+1}-a_{v+1}=0$, $A,J\ne0$, equal individual
prefix valuations below 64 and
$v_2(A)<R\le v_2(P)\le61$, for $R=3,4,5,6$.
Each pair has a strict middle drop and exact recovery.

* The core run takes $j=23$ on $[2.4X,2.7X]$ in the original
  wide mode. The broad runs take $j=24,25$ on $[2.5X,2.99X]$.
  The extra width gives more possible copies while retaining
  legal positions across the observed translations.
* In wide mode require $J$ even, individual prefix valuations
  1 through 10, and $v_2(a_i)<10$ at all four sites
  $i=n,n+1,v,v+1$. Open mode drops just these extra restrictions.

For each parameter row start with fresh, unused centers.

1. **both** takes $|e|\le2^{-d}$ per pair. Process $n$ in
   increasing order, taking the largest eligible unused $v$
   and removing both. Count rows (pairs), nonzero $J\bmod 2^R$,
   repeated gaps, all copies at those gaps, and repeated gaps
   having two different residues. There is no extra condition
   on the difference of the two increments here.
2. **diff** starts again from the full eligible pool. In order
   of increasing gap, then increasing upper center, pair each
   later copy $y$ with the latest admissible earlier copy $x$.
   Require four distinct unused centers, $J_y-J_x$ even and
   nonzero, $|e_y-e_x|\le2^{-d}$, and
   $v_2(A_y-A_x)<R\le v_2(P_y-P_x)\le61$.
   Remove all four centers after a match. This gives a strict
   four-position comparison in addition to the two individual
   strict returns. Count rows (comparisons), nonzero
   $(J_y-J_x)\bmod 2^R$, represented gaps, copies used
   (twice the rows), and gaps with at least one nonzero residue.

Neither matching selects on the residue being tested. Parity is
imposed as indicated. For both runs each repeated gap uses fixed
signed positions $n_0-1-K,v_0-1-K$ with odd current pairing,
where the first copy has depth $K\in[X,1.005X]$ and a later
one depth $K+n-n_0$. In the diff run this check is per comparison,
and a separate common depth $K_4$ gives odd pairing on all four
sites together. The scan checks the legal range $[K+5,2K+2]$
at the corresponding depths. For inputs above four, $a_i$ is
odd exactly at odd prime powers with prime $3\bmod4$ and their
doubles.

## Counts and sensitivity

Results in [the table](tolerance.tsv) include these wide, broad
counts at $j=25,R=5$. Each fraction gives successes over trials.

| $d$ | both, single nonzero | both, split gaps | diff, nonzero comparisons |
|---:|---:|---:|---:|
| 3 | 31810/33951 | 281/311 | 876/930 |
| 4 | 15944/17040 | 70/74 | 456/487 |
| 5 | 7927/8457 | 19/21 | 248/264 |
| 6 | 3969/4252 | 8/9 | 139/147 |
| 7 | 1950/2089 | 1/1 | 74/75 |
| 8 | 955/1013 | 1/1 | 39/39 |
| 9 | 471/502 | 0/0 | 17/17 |
| 10 | 231/245 | 0/0 | 7/7 |
| 11 | 119/126 | 0/0 | 4/4 |
| 12 | 64/67 | 0/0 | 2/2 |
| 13 | 33/35 | 0/0 | 1/1 |
| 14 | 12/14 | 0/0 | 0/0 |
| 15 | 5/6 | 0/0 | 0/0 |

Here 0/0 means no trials. In wide mode, at $d=10$, the
single-pair fraction 231/245 is near the benchmark $15/16$
for a uniform even residue. Diff gives only seven trials.
At $j=24$ the corresponding numbers are 141/152 and 3/3.
Opening the restrictions at $j=25$ gives 578/594 single hits
(the benchmark changes to $31/32$) and 22/22 diff hits.
At $R=4$ the open run even yields a repeated gap at
$d=10$ in the both test, with a split. The scales, tolerances
and modes overlap in their data. None of these proportions
estimates a limiting frequency or proves irrationality.

For the sole wide diff comparison at $j=25,R=5,d=13$ the copies
are $(95600418,89924258)$ and $(97128359,91452199)$.
The first depth is $33554443$, the second is $35082384$,
and $K_4=33554432$. Their rounded difference is
$1069844-(-218934)=1288778\equiv10\pmod{32}$ and
$|e_y-e_x|<393119/2^{32}<2^{-13}$.

## Reproduction and exact checks

Run in this directory with assertions enabled.

```sh
c++ -std=c++17 -O3 tolerance.cpp -o tolerance
./tolerance > tolerance.tsv 2> tolerance-witness.tsv
python3 tolerance_check.py
```

The [scan](tolerance.cpp) uses a segmented totient sieve and sorts
by $(2a_i+a_{i+1},i\bmod4,P_{i-1}\bmod8)$ to enumerate
candidates. Integer recursion computes the exact floor of the
truncated tail times $2^{32}$, since taking the floor commutes
with adding an integer and halving before the next floor.
The 96 extra sites beyond the band bound the omitted part
by less than one scaled unit, using $a_i\le i/2$. Thus
the error per pair is below two scaled units, per comparison
below four. Assertions exclude ambiguous rounding and threshold
decisions. The largest run used under 710 MB of resident memory locally.

The [independent check](tolerance_check.py) verifies all 81
[witness entries](tolerance-witness.tsv) by trial division and
112-term integer sums. At a site $i$ the omitted part is
bounded by $(i+113)/2^{113}$. Entries give the first repeated
gap's first two copies for both at $d\ge8$, or the first
diff comparison at $d\ge10$, whenever available, regardless
of split. $K_4=0$ means no four-site check is claimed.
The checker tests table consistency and reproduces the $d=3$
core totals at $R=4,5,6$ against the original data. It does
not independently enumerate all matchings.
