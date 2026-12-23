# First four-term match at the specified depth

Set $a_n=\varphi(n)/2$ for $n\ge3$. At integer depth $K$ take
$$
 b=2K+3,\quad n=\lceil\log_2 K\rceil,\quad
 \ell=n+\lceil\log_2 n\rceil+5,\quad
 Z_i=\sum_{j=1}^\ell 2^{\ell-j}a_{b+i+j}.
$$
Use just the first $H$ columns $K+3+i$, $0\le i<H$. Seek
four distinct offsets, with two coefficients $+1$ and two $-1$,
subject to
$$
 F_0=\sum_i y_i a_{K+3+i}\ \text{odd},\qquad
 \sum_i y_i a_{b+i}\ \text{even},\qquad
 n\left|\sum_i y_i Z_i\right|\le 2^\ell .             \tag{1}
$$
Minimize $H$ before inspecting any higher bits. At the chosen
vector ask for the first $m\ge2$ with
$$
    \sum_i y_i A_{b+i}(m)\equiv2^{m-1}\pmod{2^m},\qquad
    A_j(m)=\sum_{u=0}^{m-1}2^u a_{j-u}.                \tag{2}
$$
Both the match and the split use the same depth. The search
does not vary $K$ to fix the current pairing.

**Theorem.** Fix $7/12<\theta<1$. Search up to
$H=\lfloor K^\theta\rfloor$ and test through
$m=\lceil3K^\theta\rceil$, skipping depths without a match.
There are successes at unbounded depths if and only if
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ is irrational. This works for
any choice among ties, even for any choice satisfying (1)
within that width. In every sufficiently large interval of the
form $[X,X+2X^\theta]$ a positive proportion of depths have a
match. On the other hand, the [sparse lower bound](../scattered.md)
excludes widths up to $\exp(c\sqrt{\ln K})$ at almost every depth
for a sufficiently small positive $c$.

## 1. Computations

[All 25 rows](four_near.txt) for $K=2^n$, $8\le n\le32$,
give a split at bit 2 through 6. The minimum here concerns
the initial interval and **all three** conditions (1).

| $n$ | Minimum $H$ | Plus offsets | Minus offsets | $F_0$ | $m$ |
|---:|---:|---:|---:|---:|---:|
| 8 | 20 | 6, 19 | 17, 18 | −9 | 3 |
| 12 | 29 | 10, 28 | 22, 26 | 925 | 3 |
| 16 | 46 | 0, 29 | 2, 45 | 8,569 | 3 |
| 20 | 63 | 48, 52 | 12, 62 | 243,429 | 2 |
| 24 | 373 | 163, 372 | 156, 323 | 3,079,717 | 3 |
| 28 | 440 | 120, 307 | 334, 439 | 4,412,753 | 2 |
| 32 | 1,379 | 283, 724 | 379, 1378 | 154,534,779 | 3 |

Run `python3 -B experiments/four_near.py`. The [search](four_near.py)
uses a segmented totient sieve. Orient the signs to make the
plus pair odd at the current depth. Store those pairs by endpoint
parity and by their forward sum in bins of integer width
$1+\lfloor2^\ell/n\rfloor$. Each even pair need only check its
own and both neighboring bins at matching parity. Take the least
tuple of prefix length and ordered offsets. Doubling the prefix
until a solution exists retains all shorter candidates.
The code compares the search with brute force on small synthetic
inputs and rechecks each witness by trial factorization. The
column `diff` is the signed sum of the four $Z_i$.

For scale, the observed ratios $H/(K^{1/4}\sqrt n)$ lie between
0.43 and 1.78. A heuristic counts $\asymp H^4$ patterns, assigns
probability of order $1/n$ to odd pairing and $1/(Kn)$ to a
close forward sum. This predicts the indicated scale. Neither
the independence nor these probabilities are proved. The test
requires success at unbounded integer depths, without a
restriction to powers of two.

## 2. Rationality forces persistence

Write $s_r=\sum_{j\ge1}2^{-j}a_{r+j}$ and $E=\sum_i y_i s_{b+i}$.
For large $K$,
$$
  0<s_{b+i}-2^{-\ell}Z_i=2^{-\ell}s_{b+i+\ell}
                    \le 2K2^{-\ell}\le1/(16n).
$$
Thus $|E|\le5/(4n)$ under (1). If $S$ is rational with odd
denominator part $q$, then $qs_r$ is integral for all large $r$.
Hence $qE=0$ eventually. Using
$A_r(m)=2^m s_{r-m}-s_r$ and oddness of $q$ shows that the
signed label vanishes through precision $K$. The same estimate
for $E$ gives the claimed typical lower bound by (1) in
[the sparse estimate](../scattered.md), with $d=4$.


## 3. A match at many depths in each interval

Take $H_*=\lfloor X^\theta\rfloor$, $J=\lfloor H_*/8\rfloor$,
$B=2(X+H_*+J)+3$ and vary the depth over
$$
           X+H_*\le K\le X+H_*+J .
$$
The $J$ endpoints $B+i$, $0\le i<J$, always lie in the
permitted prefix since $0\le B-b\le2J$.

There is a single signed pattern on those endpoints with two
terms of each sign, even signed endpoint sum and
$$
 \left|\sum_{i<J}y_i s_{B+i}\right|\le1/(4N),
              \qquad N=\lceil\log_2(2X)\rceil .
$$
Indeed keep the at least $J/2$ positions with common endpoint
parity. Round the real tails down to multiples of $1/(8N)$.
Their two-term sums take $O(XN)$ values, while $J^2/(XN)\to\infty$.
The [disjoint-subset argument](../near-masks.md#requiring-exactly-t-groups-of-each-sign)
therefore yields two disjoint pairs with identical rounded
sum. Explicitly, for $h$ retained terms there are
$\gg h^4/(XN)$ ordered equalities allowing repetitions. If the
number of equalities is $E_2$, at most $8h\sqrt{E_2}$ have a
repetition, which is $o(E_2)$. Removing the rounding gives
the bound. Reindex at $b$ by adding $B-b$ to each offset.
Since $n\le N$, Section 2's truncation error gives the last
condition of (1) throughout this depth interval.

Prescribe the first occupied current position $B+i-K$ to be a
prime $3\bmod4$. We have $\gg_\theta J/\ln X$ such depths by
[Thorner and Zaman, Corollary 3.1 and (3.2)](https://arxiv.org/pdf/2108.10878v2#page=7).
For instance take a sufficiently large fixed power of two as
modulus and the class 3. Its radical is fixed, so the criterion
immediately before (3.2) holds. The interval has length
$\asymp X^\theta$, giving the required power margin above
$7/12$ after division by the fixed totient of the modulus.
For a different occupied position, the exceptional odd entries
from prime powers of exponent at least two cost
$O(\sqrt X\ln X)=o(J/\ln X)$. The
[two-residue upper sieve](../seven.md#1-prime-endpoints-with-even-current-entries)
at scale $J$ bounds the remaining exceptions by
$O_\theta(J(\ln\ln X)^2/(\ln X)^2)$. It counts two linear forms
on a translated interval of length at most $J$ with nonzero
offset difference below $J$, using the same progression errors.
This gives many depths with exactly one odd current entry.

To obtain a positive proportion, first choose $\gg J$ disjoint
patterns by repeating the rounding argument while at least
$J/4$ positions of that parity remain. Each pattern qualifies
at $\gg_\theta J/\ln X$ depths. At one depth there are at most
$O_\theta(J/\ln X)$ qualifying patterns by the
[one-residue sieve](../near-masks.md#many-odd-pairings-at-a-common-depth)
on their distinct first positions. Counting incidences gives
$\gg_\theta J$ different depths as claimed.

## 4. Simultaneous separation

Let $x=2^{2X+2}S$ and $P=2^{\lfloor3H_*/2\rfloor}$.
If $S$ is irrational, at unbounded $X$ we have
$$
          \|u x\|\ge1/(64P)\qquad(1\le u<P).
$$
This is the [successive-scale determinant](../modular-masks.md#3-simultaneous-high-precision).
Indeed $x'=4x$ and $1\le P'/P\le4$ at the next scale, since
$H_*$ increases by at most one.

Use any matched depth from Section 3 at such a scale, and
**any** match on its permitted prefix. Take $d=2(K-X)$ so
$b-d=2X+3$ and $2H_*\le d\le3K^\theta$. The ternary moment
$U=\sum_i2^i y_i$ is nonzero and $|U|<P$ for large $X$ since
$K^\theta=(1+o(1))H_*$. We have
$$
 \sum_i y_i A_{b+i}(d)\equiv 2^d U x-E\pmod{2^d}.
$$
The distance to $2^d\mathbb Z$ is at least
$2^d/(64P)-5/(4n)>0$. Thus a first split occurs by $d$
even when selecting the minimum prefix as in the computation.
