# The first extra bit with a common gap

The [lift scan](experiments/adjacent/lift_scan.md) separates the
next bit into a gap contribution and a block contribution. If we
allow a bounded number of disjoint signed pairs in each row, then
**either direction of disagreement is equivalent to irrationality**.
In one direction the integer difference of the two signed gaps
vanishes exactly. All pairs use the same gap, of order $\ln X$.
Checking a proposed row needs only $\log_2 X+\log_2\ln X+O(1)$
entries per endpoint, including its current position.

There is a price. The incoming equality and the numerical identities
from the prime predecessors hold on signed sums. The individual
predecessors need not be prime, and this argument does not place a
marker prime. The [marker replacement test](marker-replacements.md)
preserves the prime placement and separate incoming equalities,
but allows more bits.

## 1. The two cells

Write $a_j=\varphi(j)/2$, $P_2=0$, $P_j=2P_{j-1}+a_j$ for $j\ge3$,
$s_j=\sum_{r\ge1}2^{-r}a_{j+r}$, and
$S=\sum_{j\ge1}2^{-j}\varphi(j)$. At integer scale $X$ take
$$
 h=\lfloor\log_2\ln X\rfloor,\qquad A=2^h,\qquad
 D=\lceil\log_2(8X)\rceil+O(1),\qquad d=D+1+h,\qquad B=2^d.
$$
Section 2 chooses $D$, a depth $X\le K\le1.03X$ and a single
gap $g\asymp A$ with $v_2(g)=h$, independently of the tests.
Let $W$ be a nearest integer to $2.5X$ congruent to $2\bmod 4A$.

A row $y$ has coefficients $y_n\in\{-1,0,1\}$ on pairs
$(n,n+g)$ with $2.4X\le n\le2.6X$. Write
$[f(n)]_y=\sum_n y_n f(n)$. Require all centers of all pairs
in the two rows being compared to be distinct. For a mass
$b\in\{1,3\}$ (the sum of its signs) impose
$$
 [1]_y=b,\quad [n]_y=bW,\qquad
 [a_{n-1-K}]_y=1,\quad [a_{n+g-1-K}]_y=0 .
$$
At $j=0,g$ require
$$
 [a_{n+j}]_y=X,\qquad
 [a_{n+j-1}]_y=b((W+j)/2-1),\qquad
 [P_{n+j-2}]_y\equiv0\pmod A .                                \tag{1}
$$
The positions $n-1-K,n+g-1-K$ are legal through depth $K+1$.
The current pairing is exactly one. In either row
$$
 [P_{n+j-1}]_y\equiv b((W+j)/2-1)\pmod {2A}.
$$
The two early labels are therefore $0,A/2\bmod A$ for either
mass. The first split at depth $K$ is exactly $h$, since the
finite column sums agree with the endpoint prefixes modulo $2^K$.
The incoming equality moves the split to $h+1$ and doubles both
the weighted difference and the real difference exactly.

Use
$$
 R(y)=[P_{n+D}-P_{n+g+D}]_y,\qquad
 U(y)=\sum_{i=0}^D2^{D-i}[a_{n+i}-a_{n+g+i}]_y .
$$
For two rows $y,z$ of masses $1,b$ with $R(y)\equiv R(z)\bmod B$,
put
$$
    G=\frac{(b-1)g}{2A},\qquad V=\frac{U(y)-U(z)}B .
$$
The recurrence and (1) show that $V$ is integral and
$$
                   (R(y)-R(z))/B\equiv G+V\pmod2.              \tag{2}
$$

**Theorem.** For an absolute support bound, each of the following
tests at unbounded scales is equivalent to irrationality.

* Take $b=1$ and ask for $V$ odd. Here $G=0$ exactly.
* Take $b=3$ and ask for $V$ even. Here $G=g/A$ is odd.

Both tests include the low match $R(y)\equiv R(z)\bmod B$.
If $S$ is irrational the two successes occur on the same
unbounded scales. Unconditionally, both opposite choices of
parity (agreement in (2)) can be obtained at **every** large
scale under the same conditions.

Indeed if $S$ is rational with odd denominator part $q$, then
$q(P_i+s_i)$ is divisible by $2^{d+1}$ at every delayed endpoint
for large $X$, since $P_i+s_i=2^{i-1}(S-3/4)$. The combined
tail error times $q$ is $O_q(X)=o(B)$ for bounded support.
Thus the low match forces this error to vanish, and the lift
also matches. The other assertions are proved below. Throughout
one can replace $h$ by any positive integer function tending to
infinity arbitrarily slowly with $h\le\log_2\ln X$ and bounded
successive increments. The gap then has order $2^h$ and the
number of entries is $\log_2 X+h+O(1)$.

## 2. Choosing the shifts and obtaining integer corrections

We explain the interpolation used here since several distant
shifts are needed at once. Let
$$
 J_0=\{-K-1,\ldots,-K+2\}\cup\{-1,\ldots,3\}
                 \cup\{D+1,D+2,D+3\},\qquad J=J_0\cup(J_0+g).
$$
There are 24 shifts for large $X$. By
[Green and Tao, Theorem 1.1](https://arxiv.org/pdf/math/0404188#page=2),
fix primes $e_x=C+rx$ in arithmetic progression,
$0\le x<N=2^{24}$, with $C>10^5 Nr$. Take the last $N$ terms
of a sufficiently long progression. Put $P=\prod_x e_x$.

Choose $D$ as the first integer in the stated range at or above
$\lceil\log_2(8X)\rceil$ with $D\equiv100\bmod P$, and choose
$K\equiv-200\bmod P$ in its interval. Take $g=A t$, with $t$
odd, $10\le t\le 10+2P$ and $g\equiv10\bmod P$.
These congruences ensure that all shifts in $J$ are distinct
modulo every $e_x$.

We use the following consequence of
[the sparse interpolation proof](sparse-interpolation.md).
For any fixed $C_0$, all integer lists of magnitude at most
$C_0X$ on $J$ are realized by integer combinations of
$(a_{n+j})_{j\in J}$ with $2.42X\le n\le2.58X$ and bounded
total absolute coefficient sum. One can exclude $X^{.9}$
indices beforehand.

For details, number the shifts $j_0,\ldots,j_{23}$, write
$x=\sum_i 2^i v_i$ with binary $v_i$, and put
$$
 Z_x=\sum_i 2^i v_i j_i,\qquad \lambda_x=(-1)^{\sum_i v_i}.
$$
On every line $Z_x-j_i x=\text{constant}$ the signs sum to zero
by toggling $v_i$. Choose $0\le C'<P$ with
$C'\equiv rZ_x\bmod e_x$ for all $x$, and set
$$
           M_x(l)=(Pl+C'-rZ_x)/e_x .
$$
Then $e_x(M_x(l)+j)=Pl+C'+Cj-r(Z_x-jx)$, giving precisely
the cancellation used in
[Section 3 of sparse interpolation](sparse-interpolation.md#3-a-uniform-prime-estimate-and-isolation).
For $Pl/e_0\in[2.48X,2.52X]$ all $M_x(l)$ are in the desired
interval. Indeed $|Z_x|\le2NX$, $e_x/e_0\le1+10^{-5}$, and
$P$ is fixed. All shifted arguments are positive of order $X$.

Here is the remaining isolation argument explicitly. Put $p=e_0$,
choose a shift $i\in J$ and write
$M_0(l)+i=f(ql+s)$ with $f>0$, $(q,s)=1$, $fq=P/p$.
Require $ql+s\equiv p\bmod p^2$ and odd. At each $e_x\ne p$
exclude the roots of all $M_x(l)+j$, $j\in J$, and of $ql+s$.
There are at most 25 forbidden classes. The resulting progression
can be chosen so $(ql+s)/p$ runs in a reduced class modulo $2P^2$,
by the same calculation as in that section. The prime values
$\ell$ in it give
$$
  \sum_x\lambda_x(e_x-1)(a_{M_x(l)+j})_{j\in J}
                   =-(p-1)\varphi(f)a_\ell\,\mathbf u_i ,
$$
where $\mathbf u_i$ is the coordinate vector. Indeed the sole
failure of coprimality in multiplication by $e_x$ is at $x=0,j=i$.
The fixed-modulus prime number theorem gives $\gg X/\ln X$
such primes even after exclusions, since each map $M_x$ is injective.

[Sections 4–5 of that proof](sparse-interpolation.md#4-many-different-prime-differences)
now yield every target. More precisely, subtracting prime
representations realizes all multiples of a bounded positive
integer in each coordinate up to $O(X)$ using bounded cost.
For the preliminary residue corrections use the same isolated
prime at $n+i$ there, making $n+j$ divisible by an auxiliary
prime $1\bmod 2L_0$ for each other coordinate, where $L_0$
is the lcm of those bounded integers. The auxiliary primes
can avoid all nonzero differences of shifts as in that proof.
The estimate there gives $X^{1-o(1)}$ choices, exceeding the
exclusions. This argument uses only distinct shifts and positive
arguments of order $X$, so negative shifts in $J$ cause no change.

## 3. A row with a prescribed correction to its delayed value

Write $R(n)=P_{n+D}-P_{n+g+D}$. Starting with any one index
$u\in[2.49X,2.51X]$, for either mass $b$, one can construct
a row as in Section 1 with
$$
                     R(y)\equiv R(u)+c\pmod {2B}                \tag{3}
$$
for any integer $|c|\le C_0 X$, at bounded support. One may
exclude boundedly many centers in advance if $u,u+g$ remain
available. We keep the original pair at $u$.

First work formally with a column $[n]$ and the translation
$E[n]=[n+1]$. The correction $(E-2)[l]$ has mass $-1$,
first moment $1-l$, and changes $R$ by
$a_{l+D+1}-a_{l+g+D+1}=O(X)$. For mass three add two negatives
of such corrections with $l=W+1$. For either mass add
$(E-2)([l]-[l'])$ with $l'-l=W-u$ to finish the moment.
All these operations can be carried out with fresh indices
in the interval, subject to the exclusions below. For the
two negatives, if needed replace the two arguments $W+1$
by $W+1-j,W+1+j$ with $|j|\le .01X$.
The mass and first moment are now $b,bW$.

Put $Q(E)=(E-1)^2(E-2)$. This preserves the two moments
when used as a correction. At an auxiliary index $l$ its effect
on a prefix $P_{l+i}$ is $(E-1)^2a_{l+i+1}$, where on values
$E$ increases the subscript. Its effect on $a_{l+i}$ is
$Q(E)a_{l+i}$. Hence the remaining corrections to the row
are prescribed by the interpolation of Section 2:

* For each $j=0,g$, correct the current value with
  $Q(E)a_{l+j-1-K}$.
* Correct $P_{l+j-2}$ modulo $A$ using $(E-1)^2a_{l+j-1}$,
  then the predecessor value and incoming value using
  $Q(E)a_{l+j-1}$ and $Q(E)a_{l+j}$.
* Correct $R$ by $(E-1)^2(a_{l+D+1}-a_{l+g+D+1})$.

These are independent integer prescriptions. The middle three
expressions have successive highest shifts $j+1,j+2,j+3$
with coefficient one. All the other blocks are disjoint and
each has a coefficient one. Setting free coordinates to zero
and solving in that order requires targets of size $O(X)$,
including the residual correction in (3). This gives a bounded
integer combination.

To keep the coefficients ternary with distinct physical centers,
use the [replacement lemma](sparse-interpolation.md#1-a-replacement-lemma)
on pair indices in $[2.4X,2.6X]$, excluding the original pair
and all forbidden centers and their partners. Record the vector
of mass, first moment, both current values, both predecessor
and incoming values, both earlier prefixes at offset $-2$
modulo $A$, and $R\bmod 2B$. Sums of 20 vectors take at most
$O(X^7 A^2 B)=X^{8+o(1)}$ values. Use blocking allowance
$\lceil\ln X\rceil$. The same proof gives $X^{.4+o(1)}$ as an
upper bound for the number of bad indices even when replacements
must avoid pairs overlapping at distance $g$. Indeed in its
coloring proof add edges between indices at distance $g$, raising
the degree bound for greedy coloring by at most two. All subset
sums in one color are then formed from disjoint pairs.

Avoid these bad indices in all the formal corrections, also
excluding a starting index if one of its next three translates
is bad or forbidden. This costs less than $X^{.9}$ choices,
so the preliminary translations and Section 2 still work.
Replace each formal copy with its own signed representation.
Block the previously used pair indices and their translates
by $\pm g$ at each step. The allowance exceeds this bounded
cost for large $X$. This proves (3).

## 4. The short dynamical test

Write $|x|_{2B}$ for distance to $2B\mathbb Z$. It suffices
to find two indices $u,v\in[2.49X,2.51X]$ with
$$
      0<|u-v|<g,\qquad
                  |R(u)-R(v)-B|_{2B}\le C_0X .                 \tag{4}
$$
Indeed take rows of masses $1,b$ at the two indices and
correct the second delayed value by the signed residual in (4).
Avoid both initial pairs when choosing the corrections, and
avoid the support of the first row in the second. Their delayed
values differ by $B\bmod 2B$. By (2) this proves both claimed
disagreements, choosing $b$ separately.

For the unconditional agreement cases, use two indices at
distance less than $g$ with $|R(u)-R(v)|_{2B}=O(X)$.
They exist by partitioning the circle into $A$ equal arcs
and using $A+1$ successive indices. Use (3) to make the two
delayed values equal modulo $2B$.

Lastly assume irrationality. We prove (4) at unbounded scales
for a fixed sufficiently large $C_0$. Put
$$
             x_i=\{2^{i-h-3}(1-2^g)S\}.
$$
The prefix identity gives
$R(i)\equiv2B x_i-s_{i+D}+s_{i+g+D}\bmod 2B$.
Opposite first binary digits and identical next $h$ digits
at two indices a distance below $g$ apart suffice, since
$2B\cdot 2^{-h-1}=O(X)$.

Suppose every large scale lacks such a pair. On every interval
of $g$ consecutive indices in the indicated range, the $h$
bits after the first determine the first bit. Reading backwards
as in [the two-position argument](halfway.md#2-two-positions-within-42k-of-the-target)
gives a deterministic walk on at most $A$ states. Thus the first
$g-A$ digits on the interval are periodic with period at most
$A$. The periodic extensions agree on successive intervals.
Indeed their overlap has length at least $g-A-1>2A$,
so the first extension agrees with its translate by the
second period on at least one whole first period. The two
extensions now share the second period and coincide everywhere.

We obtain a periodic stretch of length at least $.019X$
beginning at the first digit of $x_{i_0}$,
$i_0=\lceil2.49X\rceil$, of period $p\le A$.
Consequently for $w=(2^p-1)(2^g-1)$,
$$
    \|w2^{i_0-h-3}S\|\le 2^{p-.019X},\qquad
                         \log_2 w=O(A)=o(X).
$$
The binary exponent changes by $O(1)$ between successive
scales. As in [the earlier-bit test](narrow-prime-collisions.md#1-an-exact-test),
the resulting rational approximants must stabilize. Distinct
successive fractions with denominators $2^a w,2^{a'}w'$
would differ by at least $2^{-\max(a,a')}/(ww')$, larger
than the sum of the two errors. This would make $S$ rational.
It proves (4) on unbounded scales. Finding (4) without assuming
irrationality remains open.
