# Exact one-bit matches with coefficients through three

The [scan](close_one.tsv) found a **unit-coefficient error below one
at all 15 scales** when the gap was at most $j^2$, where $X=2^j$
and $11\le j\le25$. The smallest error was below $0.001054$.
With gap at most $j$, unit coefficients succeeded at six scales.
Allowing coefficients through three raised this to nine, including
three successes at gap one.

## Search and counts

Write $S=\sum_{n\ge1}2^{-n}\varphi(n)$, $a_n=\varphi(n)/2$ and
$s_n=\sum_{u\ge1}2^{-u}a_{n+u}$.
For each scale take
$$
  2.4X\le i=p-g<p\le2.7X,\qquad p\text{ prime }3\bmod4,
  \qquad a_i\text{ even}.
$$
Minimize $|A s_p-B s_i|$ over these endpoints with $g\le G$
and coprime positive integers $A,B\le T$, $A$ odd. The signed
coefficients are $+A,-B$. The choices at height one are $(1,1)$,
height two adds $(1,2)$, and height three adds $(1,3),(3,1),(3,2)$.

Every candidate has $Aa_p-Ba_i$ odd, the exact one-bit midpoint.
For each minimizing witness the table also supplies a depth
$X\le K\le1.05X$ with $p-K$ prime $3\bmod4$, $a_{i-K}$ even and
both positions in $[K+3,2K+2]$. This gives odd current pairing
with the same coefficients. The counts are over $(p,g,A,B)$,
before selecting $K$. A successful scale has at least one candidate
below the indicated strict threshold.

| Gap cap $G$ | Height $T$ | Scales below $1$ | Count below $1$ | Scales below $1/j$ | Count below $1/j$ |
|---|---:|---:|---:|---:|---:|
| $j$ | 1 | 6 | 12 | 1 | 2 |
| $j$ | 2 | 6 | 12 | 1 | 2 |
| $j$ | 3 | 9 | 16 | 2 | 3 |
| $j^2$ | 1 | 15 | 313 | 9 | 15 |
| $j^2$ | 2 | 15 | 313 | 9 | 15 |
| $j^2$ | 3 | 15 | 382 | 10 | 17 |

The minima and counts at heights one and two agree in every row.
Height three improves the minimum at $j=12,14,15,20,22$ for the
shorter cap, and at $j=19,24$ for the longer one. Every improved
minimizer uses $(3,2)$. At $j=24$ and gap cap $576$ this brings
the error below $1/24$, from above $0.0461$ to below $0.0304$.

## Small gaps and small errors

The smallest gap **meeting the threshold** can be smaller than
the gap of the minimum-error witness in the table. The
[independent check](check_close_one.py) finds the following
least gaps over all $g\le j^2$. A dash means no success.

| $j$ | $T=1,2$ below $1$ | $T=3$ below $1$ | $T=1,2$ below $1/j$ | $T=3$ below $1/j$ |
|---:|---:|---:|---:|---:|
| 11 | 24 | 19 | – | – |
| 12 | 28 | 1 | 66 | 1 |
| 13 | 6 | 6 | 77 | 77 |
| 14 | 32 | 1 | 38 | 38 |
| 15 | 44 | 44 | – | – |
| 16 | 54 | 54 | 120 | 120 |
| 17 | 6 | 6 | – | – |
| 18 | 30 | 19 | 66 | 66 |
| 19 | 6 | 6 | – | – |
| 20 | 30 | 1 | – | – |
| 21 | 3 | 3 | 164 | 164 |
| 22 | 28 | 28 | 240 | 240 |
| 23 | 8 | 8 | 12 | 12 |
| 24 | 46 | 46 | – | 337 |
| 25 | 6 | 6 | 38 | 38 |

At gap one, $2s_{p-1}=s_p+a_p$. For unit coefficients the
error is at least $(p-11)/16$, since $p+1$ is even and hence
$s_p\le(p+2)/2-(p+1)/8$. The pair $(1,2)$ has error $a_p$.
The pair $(3,2)$ gives $|2s_p-a_p|$ and attains the strict
$1/j$ threshold at $j=12$.

Selected witnesses have the following error bounds, rounded upward.

| $j$ | $p$ | $g$ | $(A,B)$ | $K$ | Error below |
|---:|---:|---:|---:|---:|---:|
| 12 | 10,499 | 1 | $(3,2)$ | 4,120 | 0.056487 |
| 21 | 5,206,427 | 3 | $(1,1)$ | 2,097,168 | 0.579042 |
| 21 | 5,320,363 | 164 | $(1,1)$ | 2,097,152 | 0.001054 |
| 23 | 21,261,787 | 12 | $(1,1)$ | 8,388,624 | 0.010747 |
| 25 | 83,368,699 | 38 | $(1,1)$ | 33,554,492 | 0.007206 |

The $j=21$, gap $164$ witness gives the best error overall.
The $j=23$ witness gives the best error under the shorter cap.

These are finite observations. The [subpower-gap theorem](../../one-bit-unit.md)
permits height $O(X^2)$ and a larger gap for a bound of one.
For any odd denominator part $q$ of a rational $S$, eventually
$q(A s_p-B s_i)$ would be an odd integer for every candidate.
An unbounded sequence of errors tending to zero would therefore
prove irrationality. The scan supplies no such sequence.

## Certification and reproduction

The [scanner](close_one.cpp) takes $R=\lfloor2.7X\rfloor+96$,
sets $U_R=0$ and iterates $U_{n-1}=\lfloor(U_n+2^{32}a_n)/2\rfloor$.
This gives exactly the floor of the scaled tail cut off at $R$,
since the shift adds an integer and divides by two. For a searched
endpoint $n$, put
$$
 Z_n=\sum_{u=1}^{96}2^{96-u}a_{n+u}.
$$
Then $2^{96}s_n=Z_n+s_{n+96}$, with $0<s_{n+96}<2^{26}$ throughout
the experiment by $s_t\le(t+2)/2$. The omitted scaled tail after
$R$ is thus less than one. Whenever $U_n=\lfloor 2^{32}s_n\rfloor$
the floor error is less than one. The checker certifies this equality
at every endpoint used in its comparisons by verifying that
$Z_n$ and $Z_n+2^{26}$ have the same quotient upon division by $2^{64}$.
The scanner's finite sum lies between these bounds in the same units.

For $d=|AU_p-BU_i|$, stored as `delta32` for the winning pair,
the error is below $(d+6)/2^{32}$. Even before checking the floors,
each endpoint loses less than two units and the two rounding losses
have the same sign, so their weighted difference has magnitude below
six. The scanner counts a hit if $d+6<2^{32}$ or
$j(d+6)<2^{32}$, respectively.

The checker verifies every witness by trial division and direct
96-term sums. Through $j=16$ it enumerates all admissible choices.
With `--all` it extends the check through $j=25$ using segmented
factorization and rolling the unrounded $Z_n$ forward. It sorts the
possible left endpoints of each block by scaled tail, using binary
search to retain all pairs with $d\le4\cdot2^{32}$. Larger errors
cannot affect either count or the minimum. It verifies a margin of
more than 12 units from the best to every competitor and checks
both classifications against the true-tail intervals. Thus the
reported minimizers and both counts also hold for the infinite
tails at all 90 settings.

Run in this directory with C++17 and Python 3.

~~~sh
c++ -std=c++17 -O3 -Wall -Wextra close_one.cpp -o /tmp/close_one
/tmp/close_one > /tmp/close_one.tsv
cmp close_one.tsv /tmp/close_one.tsv
python3 -B check_close_one.py
python3 -B check_close_one.py --all
~~~
