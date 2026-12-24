# Small coefficients when two blocks share a prime

The [bounded-coefficient proof](../../../bounded-return.md) uses
two edges sharing the first prime hit. We searched both orientations
for small coefficients, including **unit** weights. The
[exact search](shared.py) examines all
$$
       4\le i\le10000,\qquad 4i/5\le j<i,\qquad d=0,1.
$$
Here $d$ is the column called side. With a prime $P$ set
$$
             n=(i+d)P-d,\qquad v=(j+d)P-d .
$$
Assume the following two quotients are also prime and all three
primes exceed the multipliers:
$$
           \frac{n+1-d}{i+1-d},\qquad \frac{v+1-d}{j+1-d}.
$$
Put $U_i=2(i+1)\varphi(i)+i\varphi(i+1)$. Then
$$
    \frac{2\varphi(n)+\varphi(n+1)}{P-1}=\frac{U_i}{i+1-d}.
$$
Indeed when $d=0$ the two contributions before weighting are
$\varphi(i)$ and $i\varphi(i+1)/(i+1)$. When $d=1$ they
are $(i+1)\varphi(i)/i$ and $\varphi(i+1)$.
Consequently the only coprime positive weights giving an exact
return have
$$
                \frac AB=\frac{U_j(i+1-d)}{U_i(j+1-d)}.
$$
We exclude vanishing first increments. The [table](shared.tsv)
contains all eleven remaining cases with $\max(A,B)\le5$.
Four have unit coefficients and none have height exactly two.
These counts concern only the displayed parametrization and box.

## Which ones have unit weights?

Write $W_i=2\varphi(i)+\varphi(i+1)$, $f(i)=\varphi(i)/i$.
The two possible slopes are
$$
                W_i-f(i+1),\qquad W_i+2f(i).
$$
Since $W_i$ is even and $0<f(i)<1$ for $i\ge2$,
equality of slopes requires and suffices for $W_i=W_j$ and
$f(i+1-d)=f(j+1-d)$. The latter is exactly equality of prime
supports by taking the largest unmatched prime in the Euler
products. The four hits are

| Shared slot | $i$ | $j$ | $W_i=W_j$ |
|---:|---:|---:|---:|
| 0 | 299 | 269 | 608 |
| 1 | 50 | 40 | 72 |
| 1 | 896 | 784 | 1296 |
| 1 | 2560 | 2500 | 4400 |

For each row, putting $P=1+\operatorname{lcm}(i+1-d,j+1-d)t$
gives three integer affine prime candidates, all one at zero.
They have distinct roots. Thus Dickson's conjecture for three
forms would give infinitely many hits. Even with $t=2\bmod 4$
the system is admissible, as the forms stay odd and at odd
primes we can still take $t=0$ locally. The nonzero increment
$A\varphi(n)-B\varphi(v)$ is a fixed rational multiple of $t$,
so its valuation is fixed on this progression. We could force
an arbitrarily high starting level by prescribing large prime
divisors on earlier shifts, as in
[the three-form proof](../../../three-prime-return.md#1-the-three-forms).
No earlier shift coincides with a prime root. For side zero
the new roots in $P$ are positive and the prime roots nonpositive.
For side one the new roots are at least $2/(i+1)>1/(j+1)$.
The three-form conjecture alone would leave visibility of the
starting level open.

## Finite examples

These instances need no prime conjecture. The [checker](check.py)
verifies the actual three primes, signed totient differences,
levels and odd pairing on the legal positions $n-1-K,v-1-K$.

| Side | $(i,j)$ | $(A,B)$ | $P$ | $K$ | Levels |
|---:|---|---|---:|---:|---|
| 0 | 299,269 | 1,1 | 14272201 | 1535688846 | 8,5,10 |
| 1 | 50,40 | 1,1 | 318001 | 5867130 | 7,6,9 |
| 1 | 100,90 | 2,3 | 415801 | 15135166 | 8,6,10 |
| 0 | 26,23 | 5,4 | 6369841 | 58602587 | 7,6,9 |

Reproduce from this directory with

~~~sh
python3 -B shared.py | diff -u shared.tsv -
python3 -B check.py
~~~
