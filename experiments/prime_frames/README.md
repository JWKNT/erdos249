# Four-column midpoint units with translated prime pairs

Write $a_n=\varphi(n)/2$, $F_j(y)=\sum_n y_na_{n+j}$,

$$
 M=2^{\lfloor2\log_2K\rfloor},\qquad
 W_K(y)=\sum_n y_n\sum_{j=1}^K2^{K-j}a_{n+j}.
$$

We require four distinct columns in $[K+3,2K+2]$, signs $\pm1$,
$F_0(y)=1$ and $W_K(y)\equiv M/2\bmod M$.
The [translated-unit theorem](translated.md) gives many solutions
for smaller moduli. This experiment uses the full $M$.

**Observed.** Through $K=32767$ the prime-pair family below gives
208,631 units at 31,592 of the 32,764 tested depths. It covers
**every depth from 28,281 through 32,767**, even on restricting its
multipliers to at most four. The scan finds 75 solutions also
satisfying $F_1=0$, the last at $K=32300$. None also has $F_2=0$.
These are finite counts in a restricted family. No conclusion
about unbounded depths follows.

## Prime pairs

Take $b\in\{1,2\}$, $b\le c\le12$, and positive integers $u,v$.
Use columns and signs in the indicated order

$$
 (bp,\ b(p+2u),\ cq,\ c(q+2v)),\qquad s(-1,1,1,-1),\quad s\in\{\pm1\},
$$

where $p,p+2u,q,q+2v$ are all prime and exceed $\max(3,c)$.
When $b=c$, use only $s=1$ and disjoint pair intervals.
Multiplicativity gives $F_0=s(u-\varphi(c)v)$, so use precisely

$$
 u=\varphi(c)v+s.
$$

This includes **every** four-column unit with all columns prime,
or all twice primes, subject to the prime cutoff. Indeed three
positive terms minus one negative already exceed 1 by the endpoints
of the column interval, and the opposite case gives a negative sum.
For two of each sign the signed sum of the prime parts is 2. In
sorted order only the outer pair sum and inner pair sum can differ
by 2, since the other pairings differ by at least 4. The leftmost
and rightmost gaps in prime parts therefore differ by 2. Take the
longer pair first. This also uniquely orders the two disjoint pairs.
For mixed multipliers the larger prime factor of each column exceeds
its square root, so each column determines its own multiplier. The
resulting counts have no multiplicities from the parametrization.

| Maximum $c$ | Depths with a unit | Units | Last uncovered depth |
|---:|---:|---:|---:|
| 1 | 20,615 | 38,167 | 32,749 |
| 2 | 28,726 | 99,634 | 32,445 |
| 3 | 30,213 | 133,424 | 29,508 |
| 4 | 30,840 | 156,170 | 28,280 |
| 12 | 31,592 | 208,631 | 28,280 |

## Repeated endpoints

An endpoint is the column index plus $K$. Among the 108,398 active
frames of four endpoints with their multiplier and sign data,
48,545 work at more than one depth. The most frequent frame has
$b=c=1$, $s=1$ and endpoints $(65574,68554,61504,64482)$, in the
column order above. Its 20 depths are

~~~
23435 23615 23855 24305 24443 24581 25733 26333 26783 26825
27143 27581 27791 28025 28385 28571 30251 30323 30353 30485
~~~

For $b=c$ the prime offsets are even and cannot all agree modulo 3
because their signed sum is 2. When prime realizations exist the
offsets occupy exactly two classes modulo 3. Thus every successful
depth for a given frame lies in a single class modulo $6b$.

A depth progression of length four occurs with $b=c=1$, $s=1$ at
$(49086,53686,37732,42330)$, with depths $17939,18149,18359,18569$.
At the largest depth one vector therefore gives the midpoint and

$$
 F_0=F_{210}=F_{420}=F_{630}=1.
$$

This follows by translating all four columns to each smaller
depth while fixing the endpoints. No longer arithmetic progression
was found in a frame.

## Enumeration

For a band $L\le K\le H$ of fixed $M$, put $m=\log_2 M$.
For $K\ge4$ we have $m\le K$, so the endpoint label
$A(e)=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod M$ gives the weighted
column residue for all $K$ in the band. The recurrence
$A(e)=2A(e-1)+a_e$ works modulo $2^{64}$ followed by masking.
For fixed $b,c,v,s$ put $g=2bu$, $h=2cv$, and denote the four
endpoints by $(e,e+g,f,f+h)$. We hash the $e$ in $[2L+3,3H+2-g]$
using $A(e+g)-A(e)\bmod M$ and $e-b\bmod 2\gcd(b,c)$.
Each $f$ queries the corresponding bucket with

$$
 A(f+h)-A(f)+M/2\bmod M,\qquad f-c\bmod 2\gcd(b,c).
$$

All hash collisions are checked exactly. The residue match gives
the midpoint and the other match ensures the two parity requirements
$K\equiv e-b\bmod 2b$, $K\equiv f-c\bmod 2c$ are compatible.
The remaining interval for these depths is

$$
 \max(L,\lfloor\max(e+g,f+h)/3\rfloor)
 \le K\le
 \min(H,\lfloor(\min(e,f)-3)/2\rfloor).
$$

The compatible depths form one progression modulo
$2\operatorname{lcm}(b,c)$. Test the four prime parts for local
obstructions along that progression. At 3 try three consecutive
progression positions, independently of the allowed depth interval.
At primes $\ell\ge5$ dividing $c$ the first pair is fixed modulo
$\ell$ and must be nonzero there. At other primes $\ell\ge5$ all
four forms vary and exclude at most four classes. Finally test
primality by a totient sieve at every compatible depth in the
allowed interval. The sieve cutoff $c^2\le2H+2$ follows from $q>c$.

## Reproduction

Run in this directory with a C++17 compiler and Python 3.

~~~sh
c++ -O3 -std=c++17 -Wall -Wextra -pedantic frames.cpp -o frames
./frames 32767 12 all.tsv > all-bands.tsv
python3 audit.py 32767 12 all.tsv > summary.txt
~~~

[Band counts](all-bands.tsv) and the [audit summary](summary.txt)
are included. The command generates the 30 MB intermediate table
locally. The [audit](audit.py) checks each listed unit against
directly summed endpoint labels and independently enumerates the
prime-pair family by column differences for all $K\le255$.
The [scanner](frames.cpp) keeps only linear-size arrays in memory.
