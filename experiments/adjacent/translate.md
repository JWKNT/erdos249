# Four centers with the same totient difference

This checks the [four-center obstruction](../../middle-translates.md#2-what-arithmetic-input-would-suffice)
with unequal right values. For every $10\le j\le18$ we scanned all centers
$2^j\le n<2^{j+1}$, looking up neighboring totients as far
as $2^j-1$ and $2^{j+1}$. Write
$$
        L_n=\varphi(n-1),\qquad M_n=\varphi(n),\qquad
        R_n=\varphi(n+1).
$$
These are full totients. A row $(a,b)$ requires $L_a=L_b$,
$d=M_a-M_b>0$ and $R_a\ne R_b$. Two rows $(a,b),(c,e)$
match if their **ordered** keys $(R_a,R_b,d)$ agree.
A hit additionally requires $L_a<L_c$ and all four middle
totients distinct. Thus each pair of rows is counted once.
Allowing either sign of the difference and either order of
the rows multiplies the hit count by four.

The [summary](translate.tsv) has 8,046,319 rows across the nine
intervals. Exactly 28 keys occurred twice, none more than twice.
All 28 matches passed both extra tests, giving the
[complete witness list](translate-hits.tsv). The counts by
increasing $j$ were $0,0,1,3,1,2,6,7,8$.

The first match has $d=1632$.

| $n$ | $L_n$ | $M_n$ | $R_n$ |
|---:|---:|---:|---:|
| 6265 | 2016 | 4272 | 2880 |
| 4719 | 2016 | 2640 | 1856 |
| 8029 | 2664 | 6480 | 2880 |
| 5663 | 2664 | 4848 | 1856 |

In the summary, `left_pairs` counts unordered pairs of distinct
centers sharing $L$. The next fields count admissible rows,
distinct keys, keys occurring at least twice, all unordered
pairs within a key, pairs remaining after requiring different
left values, and hits. The last four fields give one witness
or four zeros if there is none. Counts are separate by interval.

These are integer translation tests only. They use the whole
interval, with no restriction to a particular product family.
The finite data give no asymptotic bound. We did not test prefix
labels, real errors or parity here.

## Reproduction

Run the following from the directory containing these files.

```sh
c++ -std=c++17 -O3 translate.cpp -o ../../scratch/translate
../../scratch/translate | diff -u translate.tsv -
../../scratch/translate --hits | diff -u translate-hits.tsv -
python3 -B check_translate.py
```

The [enumerator](translate.cpp) computes totients by a sieve,
groups centers by $L$, then sorts rows by key. The largest
interval has 4,811,117 left pairs, so even counting every
pair of rows fits in 64 bits. Peak resident memory measured
on macOS was about 157 MiB. The independent
[checker](check_translate.py) recomputes all totients by trial
division and enumerates by $R_a$, keeping one set of
$(R_b,d)$ buckets at a time. It verifies every count and witness.
