# Three terms at the quadratic modulus with one endpoint fixed

Take $X=2^s$, $8\le s\le26$. Prescribe the endpoint $c=5X/2$ and
allow two more endpoints $j<i$ from $(2.2X,2.8X]$, excluding $c$.
We searched all four sign choices for
$$
       A_c+\epsilon_i A_i+\epsilon_j A_j\equiv X^2/2\pmod {X^2},
       \qquad A_e=\sum_{v=0}^{2s-1}2^v a_{e-v},
       \qquad a_n=\varphi(n)/2 .
$$
Global negation preserves the target, so taking the first sign
positive loses nothing. We chose $c$ since $a_c=X/2$ and thus
$A_c-2A_{c-1}\equiv X/2\bmod X^2$. This is the direct
[center identity](../../centers.md) at precision $s$. Here we ask
for the midpoint at **twice** that precision with two unrestricted
other terms.

For every integer $X\le K\le1.05X$ we have
$\lfloor 2\log_2 K\rfloor=2s$. Subtracting $K$ from each endpoint
gives an allowed column $n\in[K+3,2K+2]$ with
$$
 W_K(n)=\sum_{v=1}^K 2^{K-v}a_{n+v}\equiv A_{n+K}\pmod{X^2}.
$$
For each triple, we tested these depths for an odd pairing
$F_0=a_{c-K}+\epsilon_i a_{i-K}+\epsilon_j a_{j-K}$
and a unit $|F_0|=1$.

## Findings

* **29 triples at 13 of 19 scales**. The missing exponents are
  $8,9,10,11,18,20$. Every exponent from 21 through 26 works.
* Four triples have odd pairing at $K=X$. All 29 have odd pairing
  by $K=X+20$. None gives a unit anywhere in the tested interval.
* At $s=26$ there are two triples. Both first give odd pairing at
  $K=67{,}108{,}869$. Subtracting this depth from the endpoints of
  the first one gives
  $$
      W_K(100663291)+W_K(83042980)-W_K(81584520)
                    \equiv 2^{51}\pmod {2^{52}},\qquad F_0=56098221 .
  $$

The [counts](counts.tsv) and [signed endpoints](triples.tsv) include
all hits. These observations apply only to this fixed center and
interval. Existence at unbounded scales would imply irrationality
by the [midpoint argument](../../halfway.md#1-why-the-midpoint-is-special).
We have no proof of such existence.

## Reproduction

Run in this directory with a C++17 compiler and Python 3.
The largest search needs about 1.6 GiB of memory.

~~~sh
c++ -O3 -Wall -Wextra -pedantic -std=c++17 scan.cpp -o scan
./scan 26 > triples.tsv 2> counts.tsv
python3 -B audit.py
~~~

The [scanner](scan.cpp) sieves the totients once, computes the first
label from its $2s$ terms and then uses $A_{e+1}=2A_e+a_{e+1}$
modulo $X^2$. When scanning $i$ it looks up the four required values
for $A_j$ among earlier endpoints. Linear probing retains duplicate
labels and checks all collisions exactly. Unsigned arithmetic followed
by masking gives the residues even when a sign is negative.

The independent [audit](audit.py) factors the arguments by trial
division, directly sums the labels, and verifies the first odd depth
for each hit. It also checks completeness by brute force at
$8\le s\le12$. The full search for units across the depth interval
is performed by the C++ program.
