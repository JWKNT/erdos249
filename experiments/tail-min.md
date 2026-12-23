# Minimum ternary combinations of neighboring tails

For $t_n=\frac12\sum_{j\ge1}2^{-j}\varphi(n+j)$ let $V_i=2t_{r+i}/r$.
For $q=1,3,5$ we measure
$$
 M_{r,h,q}=
 \min_{\substack{0\ne y\in\{-1,0,1\}^h\\
                  q\mid U(y)}}\left|\sum_{i=0}^{h-1} y_i V_i\right|,
 \qquad U(y)=\sum_{i=0}^{h-1}2^iy_i .
$$
The [table](tail-min.txt) reports quartiles of
$3^h M_{r,h,q}/(q\sqrt h)$, testing the heuristic scale
$q\sqrt h\,3^{-h}$. The factor $q$ accounts heuristically for
restricting the binary moment to multiples of $q$. No independence
of the candidate sums is assumed in the calculation. The
[asymptotic theorem](../tail-minimum.md) determines the exponential
rate only. The factor $q\sqrt h$ is a separate prediction.

For each $R=10^6,10^{10}$ we use the 20 deterministic starts
$r=R+\lfloor R((2654435769i)\bmod 2^{32})/2^{32}\rfloor$,
$1\le i\le20$. At $h=20$ the medians are

| $R$ | $q=1$ | $q=3$ | $q=5$ |
|---:|---:|---:|---:|
| $10^6$ | 1.11135 | 1.37710 | 0.84672 |
| $10^{10}$ | 0.63298 | 0.40667 | 1.57058 |

Over even $6\le h\le20$, all 960 minima are positive and 874
normalized values lie in $[0.1,10]$. These finite samples share starts
and nested sets of candidates. They do not establish a limiting law
or settle irrationality.

## Reproduce

Run from the directory containing [the script](tail-min.py).

~~~sh
python3 -B tail-min.py
~~~

Add `--jsonl tail-min.jsonl` to save the [individual bounds and
witnesses](tail-min.jsonl). Only the Python standard library is required. The default
run begins by checking the totient sieve against direct coprime counts
and comparing with exhaustive ternary enumeration through $h=9$.

## Exact calculation and error

Put $H=20$ and $L=H-1+128=147$. Compute the integer
$$
 A_i=2^i\sum_{j=i+1}^L 2^{L-j}\varphi(r+j).
$$
The omitted positive tail of $V_i$ after $A_i/(r2^L)$ equals
$2^{i-L}(2t_{r+L})/r$, at most $2^{i-L}(r+L+2)/r$ by
$\varphi(k)\le k$. Thus if `num` is the minimum of
$|\sum_i y_i A_i|$, put
$$
 \text{den}=r2^L,\qquad
 E=(2^H-1)(r+L+2).
$$
The JSON field `err_num` is $E$. The actual minimum lies between
$\max(0,\text{num}-E)/\text{den}$ and
$(\text{num}+E)/\text{den}$. The bound applies to
every vector, hence to the minima even if their optimizers differ.
The reported witness attains the truncated minimum.

The script takes the highest nonzero digit positive, equivalent to
$U>0$. At each length it keeps the previous minimum and checks vectors
with new top digit one. For the first ten digits it enumerates directly.
Thereafter it sorts the lower ten-digit sums in groups by $U\bmod q$.
For each upper sum the required lower residue is determined, and only
the two neighbors of the negated upper sum in that group need checking.
This covers every possible minimum, including ties.

Quartiles use linear interpolation at fractions $1/4,1/2,3/4$ of
the way from the first to the last sorted value. They are increasing
in each observation, so applying the same interpolation separately
to lower and upper endpoints bounds the actual quartiles. Both
bounds round to the same five decimal places, verified by integer
squaring after rational interpolation. The script also checks the
two thresholds $0.1$ and $10$ by squaring the endpoint inequalities.
