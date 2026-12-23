# First low-precision repetitions

Use the [two-column test](../pair-split.md) with $X=2^e$.
Scan $H$ endpoints from $2X+3$ upward until the first repeated
$r$-bit label. Write $i<j$ for that pair, and $m$ for the first
precision at which the labels differ. In every row the first
repetition splits within eight additional bits. The depth $K$
is the largest in $[0.95X,X]$ yielding odd
$F_0=a_{i-K}-a_{j-K}$ and valid positions.

| $e$ | $H$ | $r$ | $i$ | $j$ | $m$ | $K$ | $F_0$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 323 | 12 | 2105 | 2155 | 13 | 1018 | 165 |
| 11 | 617 | 13 | 4123 | 4179 | 14 | 2048 | -245 |
| 12 | 1182 | 14 | 8315 | 8316 | 18 | 4096 | 1269 |
| 13 | 2272 | 15 | 16432 | 16481 | 23 | 8190 | -2249 |
| 14 | 4378 | 16 | 32883 | 32899 | 17 | 16380 | -2759 |
| 15 | 8460 | 17 | 65947 | 66043 | 19 | 32768 | 4489 |
| 16 | 16384 | 18 | 131694 | 131755 | 20 | 65528 | -11839 |
| 17 | 31789 | 20 | 262475 | 262840 | 21 | 131069 | -46085 |
| 18 | 61787 | 21 | 524586 | 526659 | 22 | 262133 | 59379 |
| 19 | 120279 | 22 | 1049315 | 1049672 | 24 | 524281 | -133137 |
| 20 | 234468 | 23 | 2098240 | 2098824 | 24 | 1048570 | -125187 |
| 21 | 457636 | 24 | 4194651 | 4194972 | 26 | 2097152 | 629189 |

For example, at $X=2^{21}$ the signed columns are
$+2097499,-2097820$. The lowest 24 bits match, the 25th also
matches, and the difference modulo $2^{26}$ is $2^{25}$.
The theorem requires successes at unbounded scales, with no
restriction to powers of two.

Run `python3 -B experiments/pair_split.py` from the repository root.
The [code](pair_split.py) uses integer square roots and bit lengths
for both parameters. It updates the low bits by doubling and
adding the next normalized totient. It recomputes the two labels
by direct summation at increasing precision and verifies the final
congruence and parity. For $64\le X<320$ it checks the first-pair
selection against direct sums with totients counted by gcd.
