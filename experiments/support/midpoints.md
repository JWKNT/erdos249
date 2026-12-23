# Three columns for every midpoint at 65,533 consecutive depths

For each $4\le K\le65536$ put $d=\lfloor2\log_2 K\rfloor$.
Use the [midpoint test](../../all-midpoints.md) for all
precisions $1\le m\le d$, requiring exactly one odd
$a_n=\varphi(n)/2$ on the support. Call its position the
anchor and give it positive sign, possible by negating a
solution. Other positions must be distinct and have even
$a_n$. All coefficients are $\pm1$ on the support.

**At every tested depth three positions suffice for every
precision. At every $6\le K\le65536$ one anchor works for
all precisions at that depth.** Only the other two positions
and signs need vary. The first anchor in increasing column
order already works at 61,783 of the 65,533 depths, including
$K=65536$. Here is the full distribution.

| First anchor rank working alone | Number of depths |
|---:|---:|
| 1 | 61,783 |
| 2 | 3,339 |
| 3 | 368 |
| 4 | 37 |
| 5 | 5 |
| None | 1 |

The five depths needing rank five are $3840,8560,13896,23220,47880$.
At $K=13896$ even allowing a different anchor for each precision
requires going to the fifth anchor for at least one precision.
At $K=5$ both anchors are needed to cover all precisions.

Allowing different anchors at different precisions, **18,616**
depths need at most two signed positions throughout. Thus at
the other **46,917** depths the largest minimum over precisions
is exactly three. The [band table](midpoints.tsv) groups the
results by $d$. Its last column is the largest, over depths
in the band, of the least initial segment of anchors whose
combined solutions cover all precisions. See also the
[single-precision pair scan](../odd_pairs/README.md).

[An unconditional result with nine positions](../../odd-adjustment.md#4-nine-terms-with-the-same-three-initial-positions)
works for all $2^m\le(9-\epsilon)K$ with three fixed signed
positions. Proving the three-position observation through
$2^d$ even on an unbounded subsequence would imply irrationality.

## Computation

Store the endpoint labels by the recurrence
$A_e=2A_{e-1}+a_e\bmod 2^{64}$. At depth $K$ use the value
$A_{n+K}$ for column $n$ since $d\le K$ and the last $d$ terms
give $W_K(n)$ modulo $2^d$. At precision $m$ the midpoint
condition just says the least set bit of the sum is $2^{m-1}$.
Zero modulo $2^d$ contributes no such bit.

The [scanner](midpoints.cpp) stores signed even labels and
one dummy zero, allowing fewer than two even positions.
Set $l=\min(d,\lfloor\log_2 K\rfloor+2)$. For an anchor
label $x$ and first even term $y$ the second term $w$
must satisfy $w\equiv-x-y\bmod 2^l$ for a hit at $m>l$.
Visit the labels in this bucket, skipping the same physical
column as $y$ in both signs. A dummy zero can be reused.
For $m\le l$ use a table of counts modulo $2^m$, subtracting
both sign contributions of the position of $y$ when applicable.
We need only query bits still missing from the coverage mask.

With $y$ fixed to the dummy this gives all hits of size at
most two. For each successive anchor also run through all
choices of $y$ until its mask is full or the choices are
exhausted. After finding the first anchor covering all bits,
only the two-position search needs to continue. The fields
`missing2` and `missing3` are bit masks, with bit $m-1$ set for
a missing precision. The last two fields give the least covering
prefix and first working single anchor rank, or zero if absent.

Run from the repository root with C++17 and Python 3. The audit
writes the summary table. It checks the ranges of every row and
independently computes every field for 131 depths (all $4$ through
$128$ plus six more through $1024$) using trial division, direct
weighted sums and residue counts separately at every modulus.

~~~sh
mkdir -p scratch
c++ -std=c++17 -O3 -Wall -Wextra -pedantic experiments/support/midpoints.cpp -o scratch/midpoints
scratch/midpoints 65536 > scratch/midpoints-full.tsv
python3 -B experiments/support/midpoints.py scratch/midpoints-full.tsv
~~~

The full output before summarization has SHA-256
`943bbc20027dc2b0aeaa17177b3db5e07b66ef768ffed64c461aaa2a692c93df`.
