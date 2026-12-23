# Exact two-position midpoints with a measured tail difference

At $X=2^j$, $14\le j\le32$, use the first $H=\lfloor X^{3/4}\rfloor$
endpoints starting at $5X/2$ and the largest primorial $P\le X^{1/3}$.
Among pairs $e<f$ with $P\mid f-e$ and
$$
         A_m(e)-A_m(f)\equiv 2^{m-1}\pmod {2^m},
$$
minimize the measured difference of the real tails
$s_e,s_f$ in [the unit-coefficient test](../../unit-pairs.md).
The labels $A_m(e)$ use the last $m$ half-totients through $e$.
For $m=1$ the congruence just asks for opposite parities of
$\varphi(e)/2$ and $\varphi(f)/2$. Separately, the depth $K$
in the [table](tail_pairs.tsv) makes $e-K$ prime $3\bmod4$
and $a_{f-K}$ even, giving odd current pairing.

All 57 searches found an exact midpoint. The table below gives
upper bounds on $|s_e-s_f|/2^m$, rounded upward.

| Precision | Largest bound in 19 searches | Bound at $X=2^{32}$ |
|---|---:|---:|
| $1$ | 0.0450 | 0.000604 |
| $\lfloor j/2\rfloor$ | 0.001802 | 0.0000462 |
| $j-\lfloor\sqrt j\rfloor$ | 0.01345 | 0.0000431 |

At $X=2^{31}$ the one-bit pair $e=5369496773$, $f=5378188043$
has $|s_e-s_f|<0.000451$ and $K=2147483674$. The gap is
$8{,}691{,}270$, divisible by 210. An infinite sequence of
exact midpoints with relative tail difference tending to zero
would prove irrationality. The [conditional theorem](../../unit-pairs.md)
gives approximate midpoints at a variable precision.
These finite results do not establish recurrence.

## Error and reproduction

At a common right cutoff $R=5X/2+H-1+96$ let
$$
       B_n=\left\lfloor2^{30}\sum_{u=1}^{R-n}2^{-u}a_{n+u}\right\rfloor.
$$
The [scanner](tail_pairs.cpp) uses $B_R=0$ and
$B_{n-1}=\lfloor(B_n+2^{30}a_n)/2\rfloor$. It groups by residue
modulo $P$ and low $m-1$ label bits, sorts by $B_n$, and checks
adjacent opposite top bits. This minimizes
$\Delta=|B_e-B_f|$ over the exact matches. Each true scaled tail
lies between $B_n$ and $B_n+2$ since the omitted part is at most
$2^{30-96}(R+2)/2<1$. Thus the reported column `delta30` gives
$$
                   \frac{|s_e-s_f|}{2^m}<\frac{\Delta+2}{2^{30+m}}.
$$

Run in this directory with C++17 and Python 3.10 or newer.

~~~sh
c++ -std=c++17 -Wall -Wextra -pedantic -O3 tail_pairs.cpp -o /tmp/tail_pairs
/tmp/tail_pairs > tail_pairs.tsv
python3 -B check_tail_pairs.py
~~~

The [independent check](check_tail_pairs.py) uses trial division,
direct summation for labels and 96 future terms per endpoint.
It verifies that the floor is unambiguous, checks the endpoints
and current parities, and exhaustively checks the minima through
$X=2^{18}$.
