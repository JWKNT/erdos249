# Exact row identification on the reduced disjoint lists

Run `python3 -B experiments/paired_word_recovery.py` from the repository root. The [standalone script](experiments/paired_word_recovery.py) uses Python integers, trial division, and a direct enumeration of the defining proper divisors of $V$. It checks each value against the sieve identity. It also checks signed prefix differences, the translation and doubling identity, and the bit windows shared by the omitted lists. The assertions passed.

For the finite test at $K=23$, five bits on each of eleven trailing coordinates of **any one list** identify all 128 rows. Giving the whole omitted list at the same precision allows at most four correct guesses. The signed grid also identifies every row, compared with at most 107 correct guesses from the four omitted lists at all four starts. At $K=16$ the four omitted lists at those starts already identify every row with just one bit per coordinate.

## Setup

Use the parameters of the [finite disjoint test](paired-disjoint.md#6-a-finite-comparison-on-518-disjoint-intervals),
$$
 X=2^{22},\quad m=23,\quad n=3573548,\quad G=3684,\quad
 H=140,\quad P=7,\quad \Pi=210,\quad N=128 .
$$
For each of the twelve $t=3n-3+j_0$ with $0\le j_0\le11$ enumerate every $128\le r<256$. The start is known. Use both $K=23$ and $K=16$. The individual words at start $w$ are
$$
    \left\lfloor 2^q\{2^{-s}V(w+840r+420u+3684v+s)\}\right\rfloor,
                 \qquad u,v\in\{0,1\}.
$$

* For the [single list](paired-word-recovery.md), use $w=t$, $(u,v)=(0,0)$ and $s=K-j$. The narrow range $8\le j\le10$ comes from $\lceil m^{5/8}\rceil$ and $\lfloor m^{3/4}\rfloor$. The longer range $0\le j\le10$ gives the full eleven trailing slots. At five bits the script additionally checks all four choices of $(u,v)$ separately.
* For the [signed grid](paired-prefix-recovery.md), use $Q=4$ with $0\le\ell<4$ and $8\le j\le12$. Read the first $q$ fractional bits of $D_{K-j-\ell,t+\ell}(2r)-D_{23,t+\ell}(i)$. There are 20 coordinates, and $i=0,1$ are tested separately. The shortest prefix is one at $K=16$.
* The omitted records contain every $s>K$ at the original $K$. Test one individual list at $t$, all four at $t$, and all four at each of $t,t+1,t+2,t+3$. The omitted records are complete for each $q\le8$. At $s=32$ every input $x_s$ satisfies $2^8x_s<2^s$. The ratio $x_s/2^s$ decreases thereafter, so all remaining words vanish because $0\le V(x_s)\le x_s$.

For exact observations and a uniform row, the optimal success probability is the number of distinct records divided by 128. In each class of rows producing the same record a decoder can guess exactly one row correctly. The stronger count of rows whose record uniquely determines them equals the number of singleton classes. This experiment evaluates the information available by exhaustive lookup. It does not test the asymptotic prime-report algorithm at this scale.

## Observed counts

The entries count optimal correct guesses out of 128. Ranges are the minima and maxima across the twelve fixed starts. The two references have identical ranges for the grid in the table.

| $K$ | $q$ | Narrow | Trailing | Signed grid | One omitted | Four omitted | Four omitted at four starts |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 23 | 1 | 8 | 61–71 | 128 | 1 | 1 | 1 |
| 23 | 2 | 43–49 | 122–128 | 128 | 1 | 1 | 1 |
| 23 | 3 | 84–94 | 128 | 128 | 1 | 1–2 | 1–2 |
| 23 | 4 | 106–115 | 128 | 128 | 1–2 | 1–10 | 9–22 |
| 23 | 5 | 117–122 | 128 | 128 | 3–4 | 11–38 | 83–107 |
| 23 | 6 | 120–125 | 128 | 128 | 6–13 | 63–93 | 128 |
| 16 | 1 | 8 | 115–121 | 127–128 | 10–18 | 108–124 | 128 |
| 16 | 2 | 38–53 | 127–128 | 128 | 55–75 | 128 | 128 |
| 16 | 3 | 86–101 | 128 | 128 | 108–121 | 128 | 128 |
| 16 | 4 | 102–119 | 128 | 128 | 123–128 | 128 | 128 |
| 16 | 5 | 110–124 | 128 | 128 | 127–128 | 128 | 128 |
| 16 | 6 | 111–124 | 128 | 128 | 128 | 128 | 128 |

At five bits the $K=23$ omitted records give only 0–1 singleton rows for list $(0,0)$, 4–23 for all four lists, and 63–94 for all four at four starts. Over all 48 individual list and start combinations, the five-bit trailing records are injective at both cutoffs. The corresponding individual omitted records give 2–4 optimal guesses at $K=23$ and 127–128 at $K=16$.

Even retaining the exact fractional parts in just the three narrow slots gives 124–128 distinct records at $K=23$ and 111–124 at $K=16$. Thus the eleven-slot and three-slot results differ at this scale.

## Corruptions at five bits

Among 8,128 unordered row pairs per start, count the grid coordinates where the two exact angles have circle distance strictly greater than $1/16$. These are precisely the coordinates where closed error balls of radius $1/32$ cannot intersect. For either reference the minimum count across pairs ranges from 5 to 8 over the twelve starts at $K=23$, and from 1 to 4 at $K=16$. The first bound guarantees unique recovery even with **two arbitrary corruptions** and circular errors at most $1/32$ elsewhere. Two competing rows could discard at most four separating coordinates between them. The $K=16$ minimum gives no uniform guarantee for even one arbitrary corruption with these circular errors.

If the uncorrupted entries are exact five-bit words, the minimum Hamming distances at $K=23$ range from 10 to 13 for reference zero and from 11 to 13 for reference one. At $K=16$ both ranges are 1–4.

These finite comparisons concern a collection of distinct coordinates. They imply no separation for one ordinary summed harmonic and no conclusion at unbounded scales.
