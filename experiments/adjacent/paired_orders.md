# Checking the joint test with one common block length

We use the same records as the [two-neighbor scan](double_fiber.md)
and the [three nested moduli](../../paired-orders.md) with
$g=6$, $X=2^j$, $10\le j\le25$. At each offset all three
residues use one weighted block difference of length
$24\lceil(j+34)/24\rceil$. A joint hit requires the middle
test at $12$ and either of the tests at $6,24$.

Of 45,775 pairs with verified odd pairing, **45,774** stay legal
through offset 46 including the full block. From the
[per-scale table](paired_orders.tsv) we obtain the following counts.

| Test | Count |
|---|---:|
| Joint hit at offset 0 | 32,300 |
| Joint hit at offset 0 or 2 | 41,707 |
| Joint hit by offset 12 | 45,769 |
| Joint hit by offset 15 | 45,774 |
| All three tests at one offset by 46 | 45,774 |

We checked every middle hit at offsets 0 through 32. There were
1,133,760, including 69,819 without a simultaneous hit on either
side. All satisfied the [finite implication](../../paired-orders.md#1-the-test)
with its specified list of possible offsets. That implication
guarantees two tests at once. The third test and the initial
middle hit require separate justification at unbounded scales.

In the table, start and either refer to offsets 0 and
$\{0,2\}$ respectively, first13 to offsets through 12, passed
and all3 to offsets through 46. The numbers of middle hits and
isolated middle hits are triggers and alone. The last four
fields give the maximum delay to the first joint hit among
passing pairs and one record attaining it.

Build the enumerator and totient stream as in the
[four-order experiment](short_blocks.md#four-choices-of-the-order-parameter),
then run the [checker](check_paired_orders.py) from the repository root.

~~~sh
scratch/block_totients | python3 -B experiments/adjacent/check_paired_orders.py scratch/block-scan.tsv > scratch/paired_orders.tsv
diff -u experiments/adjacent/paired_orders.tsv scratch/paired_orders.tsv
~~~
