# Minimum support at the halfway residue

For [the halfway test](../halfway.md), let $K=2^j$, $M=K^2$,
$a_n=\varphi(n)/2$ and
$$
 W(n)=\sum_{i=1}^K 2^{K-i}a_{n+i}.
$$
On $K+3\le n\le 2K+2$ minimize the number of nonzero terms
of $y_n\in\{-1,0,1\}$ subject to
$$
 F_0=\sum_n y_n a_n\equiv 1\pmod 2,\qquad
 \sum_n y_n W(n)\equiv M/2\pmod M.
$$

The exact minimum is **two** at $j=11,13,14,15,18$ and
**three** at the other twelve depths tested. Each signed
index gives a column number with its coefficient sign.
For example, the first row uses $W(70)+W(115)-W(107)$.
These finite minima do not establish a bound at unbounded depths.

| $j$ | $K$ | Minimum | $F_0$ | Signed indices |
|---:|---:|---:|---:|:---|
| 6 | 64 | 3 | 3 | +70 +115 -107 |
| 7 | 128 | 3 | 175 | +132 +248 +191 |
| 8 | 256 | 3 | 251 | +259 +350 +334 |
| 9 | 512 | 3 | 199 | +516 +973 -599 |
| 10 | 1024 | 3 | 265 | +1027 +1752 -1966 |
| 11 | 2048 | 2 | -689 | +3606 -2579 |
| 12 | 4096 | 3 | 5023 | +4100 +5249 +6814 |
| 13 | 8192 | 2 | -2277 | +11024 -9547 |
| 14 | 16384 | 2 | -2145 | +17973 -32534 |
| 15 | 32768 | 2 | 38063 | +63856 +46751 |
| 16 | 65536 | 3 | -14591 | +65540 +85672 -97103 |
| 17 | 131072 | 3 | -4985 | +131076 +218505 -149411 |
| 18 | 262144 | 2 | 222303 | +324249 +471902 |
| 19 | 524288 | 3 | -386433 | +524300 -757881 -902102 |
| 20 | 1048576 | 3 | 677849 | +1048579 -1590061 +1822123 |
| 21 | 2097152 | 3 | 3306533 | +2097160 +2772797 +3105071 |
| 22 | 4194304 | 3 | 390949 | +4194309 +5414313 -5012023 |

## Reproduction

Run [halfway.py](halfway.py) with standard Python from the project root.
The first command checks the recorded upper bounds by factoring the
needed arguments individually and summing the last $2j$ terms of each
window directly. The second recomputes the minima, including the
lower bounds. To rerun selected exponents use, for example,
`--first 18 --last 20`.

```sh
python3 -B experiments/halfway.py --check-table
python3 -B experiments/halfway.py
```

Both commands first check $K=2,4,8,16,32$ against an independent
search. It counts coprimes by gcd, computes the full $K$ terms of
every window, and tries every support of sizes one through three
with all signs. This also checks the case $K=2$ where no witness exists.

## How minimality is checked

As $2j\le K$, the first window modulo $M$ uses only its last $2j$
terms. The remaining windows come from
$$
 W(n+1)\equiv 2W(n)+a_{n+K+1}\pmod M.
$$
The [totient sieve](../certificate.py) runs once up to $3K+2$
for the largest depth. Call an index odd or even according to
$a_n\bmod 2$. Global negation preserves the target because
$-M/2\equiv M/2\pmod M$.

1. A singleton must be odd and have $W(n)\equiv M/2\pmod M$.
   While checking this, store the smallest odd index giving
   each residue $\pm W(n)$, with the appropriate sign.
2. Every admissible pair contains exactly one even and one odd
   index. Give the even one sign $+$ and look up $M/2-W(n)$
   among the signed odd residues. The two indices must be
   distinct. Failure at every even index rules out all pairs.
3. A triple contains either two even indices or three odd indices.
   In the first case scan the two even indices $n<m$. In the second
   scan the two largest odd indices $n<m$. Fix sign $+$ at $n$
   and look up both $M/2-W(n)\pm W(m)$. In the all-odd case
   require the returned index to be smaller than $n$. Retaining
   just the smallest odd index for each residue suffices in both
   cases, even with repeated residues.

The search stops at the first witness. After sieving, the singleton
and pair checks take $O(K)$ dictionary operations. The triple scan
can take $O(K^2)$ operations in the worst case and needs only $O(K)$
storage. A triple proves minimality as soon as the two smaller
support sizes have been excluded.
