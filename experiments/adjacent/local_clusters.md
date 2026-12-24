# Testing the preceding candidate in a three-form example

The [short-interval proof](../../local-equal-clusters.md) uses many
forms and a growing gap. Here we isolate the local calculation with
just three forms and fixed gap four. For $X=2^j$ take the triples
$$
       A=8t+2,\quad B=8t+4,\quad D=8t+8,\quad X\le A<D<2X
$$
where $t+1$ and $2t+1$ are both prime. Then
$\varphi(B)=\varphi(D)=4t$. We test the predicted levels
$$
         m=2+v_2(\varphi(A)/2),\quad m'=4+v_2(\varphi(B)/2).
$$
Keep only $m<m'$ and require the indicated term to have strictly
smaller valuation than every other term of the respective prefix
at $B-1,D-1$. This gives exactly the first split at $m$, and the
equal totients double the differences at the next depth.

The [counts](local_clusters.tsv) cover $10\le j\le25$. Among
48,157 prime pairs, **193** had these isolated levels. All 193
admitted a depth $K$ with odd pairing and both positions legal for
the entire scan. Of these, 167 were outside the interval in (7)
of the proof. For (6) we started directly at $B-1$ and $D-1$,
with no shift to a common testing window. There were 117 hits
at the start and all 193 hit by offset 10.

For example $t=119418$ gives $(A,B,D)=(955346,955348,955352)$
and $(m,m')=(3,6)$. At $K=318484$ the fixed positions are
$636863,636867$. The first is prime $3\bmod4$ and the second
has totient $330480$. The comparison in (7) gives the residue
$2916648$ modulo $2^{24}$ up to sign. It lies outside the
required neighborhood of the midpoint.

The gap in this example is always four, so the denominator
argument only applies when the order of two modulo the odd
denominator part divides four. The example supplies no
asymptotic conclusion about general denominators.

## Reproduction

Run from the repository root.

~~~sh
mkdir -p scratch
c++ -O3 -std=c++17 experiments/adjacent/block_totients.cpp -o scratch/block_totients
scratch/block_totients | python3 -B experiments/adjacent/check_local_clusters.py > scratch/local_clusters.tsv
diff -u experiments/adjacent/local_clusters.tsv scratch/local_clusters.tsv
~~~

The [checker](check_local_clusters.py) recomputes both levels with
64 low bits and uses exact integer comparisons. The last five
columns give one example per scale outside (7) with an immediate
hit on (6), or zeros if none. The final column is the numerator
of $-V/2^m$ taken modulo the common denominator $2^{j+5}$.
