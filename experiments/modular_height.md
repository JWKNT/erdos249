# The same columns modulo an odd integer and over the integers

We compare two exact height minima with the same odd pairing
$F_0(y)=\sum_{i<h}y_i\varphi(P+i)/2$. Put
$$
 V_i=\sum_{j=1}^d 2^{d-j}\varphi(P+i+j)/2 .
$$
The modular test requires $M\mid\sum y_iV_i$. The integer test
requires $\sum y_iV_i=0$. The height is $\max_i|y_i|$.

These examples were selected by searching prime starts between
10,000 and two million and depths 22 through 399 for the
divisibility conditions in [the finite formula](../modular-height.md#1-the-finite-minimization),
with small chosen odd moduli and $\gcd(V_0,M)=1$. They illustrate
the finite statement. They do not estimate typical frequencies.
Here are the results at the first modular width permitting height
one. “None” means the exact integer kernel contains no odd pairing
at this width, even with arbitrary coefficient size.

| Prime $P$ | Depth $d$ | Modulus $M$ | Width $h$ | Modular minimum | Integer minimum |
|---:|---:|---:|---:|---:|---:|
| 10,111 | 22 | 3 | 2 | 1 | 6,337,724,357 |
| 11,159 | 22 | 5 | 3 | 1 | 94,347 |
| 17,659 | 22 | 7 | 3 | 1 | 107,194 |
| 44,171 | 22 | 9 | 4 | 1 | 3,067 |
| 267,959 | 22 | 15 | 4 | 1 | None |
| 174,931 | 23 | 15 | 4 | 1 | 2,089 |
| 74,027 | 24 | 15 | 4 | 1 | None |
| 1,965,443 | 86 | 21 | 5 | 1 | None |
| 1,166,903 | 36 | 27 | 5 | 1 | 5,402 |

In the last row the modular heights at widths one through five
are $27,9,4,2,1$. The integer problem first becomes feasible at
width three. Its successive minima are $111944725,283042,5402$.
At width five one optimal vector is
$$
 (3583,\ 5402,\ -2684,\ -1661,\ -4391).
$$

## Reproduce

With python-flint installed run from the repository root

~~~sh
python3 -B experiments/modular_height.py
~~~

The [script](modular_height.py) exhausts boxes directly in the
modular problem. In the integer problem it verifies a unimodular
Hermite transform of the single column. The rows mapping to zero
form an integer basis of the kernel. A second checked unimodular
transform reduces this basis. If all its rows have even pairing,
the problem is infeasible. Otherwise [exact enumeration](exact.py)
uses rational Gram–Schmidt data to minimize the height.

A second exclusion check takes the reduced basis $B$ in rows and
forms $R=B^{\mathsf T}(BB^{\mathsf T})^{-1}$. For a proposed
minimum $H$, every smaller solution $y=zB$ must satisfy
$|z_j|\le(H-1)\sum_i|R_{ij}|$, since $z=yR$. The script checks
the entire resulting integer box. The [34 records](modular_height.jsonl)
include every intervening width and all the minimizing vectors
used for the upper bounds. Different basis choices may return
different minimizers at the same height.
