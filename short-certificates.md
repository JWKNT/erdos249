# The smallest obstructions to lifting a bit

Use $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
$W_i=2a_i+a_{i+1}$ and $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$.
Use $W,A,P,T$ for sums of $W_i,a_i,P_{i-1},T_i$ against a row.
Fix $M=2^m\ge2$, write $p_i=P_{i-1}\bmod M$ in $[0,M)$, and put
$$
 x_i=(W_i,p_i)\in G=\mathbb Z\times\mathbb Z/M,\qquad \tau=(0,M/2).
$$
A row is balanced if its coefficients sum to zero. The
[one-bit test](strict-bit.md#1-a-binary-certificate) takes
balanced ternary rows $y$ with $x(y)=0$, $A(y)\ne0$ and asks for
one bit $z_i$ per site satisfying
$$
              \sum_i y_i z_i = \frac{\sum_i y_i p_i}{M}\pmod2 .
$$
A certificate is a selection of rows in which every site occurs
evenly often and the right sides sum to one modulo two.

## 1. Two rows are enough at the common level

A two-row certificate is equivalent to two disjoint balanced
ternary vectors $u,v$ satisfying
$$
               x(u)=x(v)=\tau,\qquad |A(u)|\ne |A(v)|.
$$
The certificate consists of $u+v,u-v$. Conversely for two
certificate rows $y,z$, take $u=(y+z)/2$, $v=(y-z)/2$.
The supports of $y,z$ are identical by parity. Their half-sum
and half-difference therefore have disjoint supports with unit
signs. Both have zero $W$ and odd multiples of $M/2$ in the
prefix coordinate. The two inequalities $A(y),A(z)\ne0$ give
the displayed condition. This is minimal since one ternary
row with nonempty support cannot have even incidence.

For rows of four signs each, $u,v$ must each have **two signs**.
They match $W$ within each pair, both entering at $m$. Identical
incidences in the two equations make the contradiction independent
of the actual next bits. Exactly one of $u+v,u-v$ enters at $m+1$,
since the two odd quotients $P(u)/(M/2),P(v)/(M/2)$ have exactly
one of their sum and difference equal to $2\bmod4$.

[Disjoint pairs at a common level](chen-tree.md) give this minimal
certificate at every sufficiently large $X$ for **some** $m\to\infty$.
Both underlying pairs and both four-site rows have strict drops,
and odd pairing is available for each. The modulus is the remaining
issue. If $2^m/X\to\infty$ and $m\le0.8X$ at unbounded scales,
one such pair would already imply irrationality. Indeed for
rational $S=\sum_{i\ge1}\varphi(i)/2^i$ with odd denominator
part $q$, at sites $i\ge 2.4X$ we have
$q(P_{i-1}+T_i)=q2^{i-2}(S-3/4)\in M\mathbb Z$ eventually.
Then $qT(u)\equiv M/2\bmod M$, impossible for $|qT(u)|=O_q(X)$.

## 2. Exactly checked examples

Take $M=2^{25}$. Each ordered pair below has signs $+1,-1$.

| Pair | Centers | Common $W$ | $A$ | Levels | Normalized endpoint bound |
|---|---|---:|---:|---|---:|
| $u$ | 6331945, 5655247 | 6569296 | −44968 | 25, 4, 27 | $2^{-9}$ |
| $v$ | 6548229, 5819956 | 5351856 | 652236 | 25, 3, 27 | $2^{-7}$ |
| $u'$ | 21939272, 20351644 | 18282720 | 413784 | 25, 4, 27 | $2^{-7}$ |
| $v'$ | 22638932, 22598208 | 18797952 | 1876896 | 25, 6, 27 | $2^{-7}$ |

For the first four sites the low residues in order are
$19878892,3101676,713936,17491152$. The differences are
$M/2,-M/2$. Thus the right sides for $u+v,u-v$ are zero
and one. At $K=2500253$ the four current parities are
$(1,0,0,1)$ so each of $u,v$ is odd. At $K=2500000$ they
are $(0,1,0,0)$ so both combinations are odd. The first
example uses the slightly wider legal interval $[2.25X,2.7X]$.

| Row | Depth with odd pairing | Levels | Normalized endpoint bound |
|---|---:|---|---:|
| $u+v$ | 2500000 | 26, 3, 28 | $2^{-7}$ |
| $u-v$ | 2500000 | 28, 3, 30 | $2^{-10}$ |
| $u'+v'$ | 8400004 | 26, 4, 28 | $2^{-7}$ |
| $u'-v'$ | 8400004 | 28, 4, 30 | $2^{-14}$ |

The second example uses $X=8400000$ and fits $[2.4X,2.7X]$.
Both constituent pairs are odd at $K=8400040$.
The [integer verifier](experiments/adjacent/returns/two_rows.py)
computes the totients by trial division, takes 64 prefix and
tail terms, and bounds the omitted tails. All endpoint bounds
are strict and all the indicated errors are nonzero. Run

    python3 -B experiments/adjacent/returns/two_rows.py

To reproduce the search, compile the [scanner](experiments/adjacent/returns/antipodes.cpp)
and use exponent 26 (about 1.2 GiB peak memory).

    clang++ -O3 -std=c++17 experiments/adjacent/returns/antipodes.cpp -o /tmp/antipodes
    /tmp/antipodes 26 > /tmp/pairs.txt

For $8\le h\le25$ use $2^h\le n<2^{h+1}$ and
$\max(3\cdot 2^{h-2},7n/10)\le v<n$. The scan found 597
pairs with equal $W$, nonzero $A$ difference and a strict
drop from $m\ge h-2$. Output columns are $h,m,r,n,v,W,A$.
The two displayed examples were selected from disjoint pairs
with equal $m$ and distinct absolute increments. They illustrate
the criterion without claiming extremality.

## 3. If there is no two-position pair at the chosen level

Suppose every certificate row has four signs. For $t$ rows
$y_1,\ldots,y_t$ of a certificate and any orientations
$\sigma_j=\pm1$, put
$$
                    h=\tfrac12\sum_j\sigma_j y_j .
$$
This is a balanced integer row by even incidence, and $x(h)=\tau$
because reversing a row preserves the parity of its right side.
It need not have nonzero $A$. The next conclusions concern
$x$ alone, without a strict-drop claim.

For independent uniform orientations, a site of degree $d$
contributes at most $d/4$ in expectation to $\|h\|_1$.
At $d=2$ this is exact. At $d=4$ the expectation is $3/4$,
and for larger even $d$ use $\sqrt d/2<d/4$. Hence
$\mathbb E\|h\|_1\le t$, strictly if any degree exceeds two.
The norm is positive and even. In particular **three rows
force a two-position pair** with key difference $\tau$.

Suppose a four-row certificate exists but no pair has key
difference $\tau$. Then every orientation has norm at least
four. All sites must have degree two, and $\|h\|_1=4$ for
every orientation. Expanding the contribution of each site gives
$$
           \|h\|_1=4+\tfrac12\sum_{j<k}
                    \sigma_j\sigma_k\langle y_j,y_k\rangle.
$$
Thus all rows are mutually orthogonal, by averaging against
$\sigma_j\sigma_k$. Every overlap is even. An overlap of size
four would split the rows into two isolated pairs, one of which
would itself certify inconsistency. Section 1 excludes this.
Consequently the rows form a cycle, with two sites on each
edge. Within each row the signs on the two overlapping pairs
are either constant on both pairs or opposite on both pairs.
Orthogonality forces the two types to alternate.

Equivalently the four pairs of keys, up to ordering, have form
$$
 (a,b),\quad(a+s,b-s),\quad(a+s+t,b-s+t),\quad
 (a+t+\tau,b+t+\tau),\qquad a,b,s,t\in G.
$$
Indeed successive rows impose equal sums, equal differences,
equal sums and equal differences. Order the pairs to orient
the two differences. The final pair must be $(a+t+e,b+t+e)$
with $2e=0$. For the four rows taken as first sum minus second,
second difference minus third, third sum minus fourth, and
fourth difference minus first, the half-sum evaluates to
$b-(b-s)+(b-s+t)-(b+t+e)=-e$. Hence $e=\tau$.
Conversely this form on eight distinct sites gives a certificate
whenever the four indicated $A$ values are nonzero.
