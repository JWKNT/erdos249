# Can the short relations survive one more bit?

Put $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$,
$W_i=2a_i+a_{i+1}$ and $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$.
The subscript of $T$ here is the first index included. At integer
scale $X$ use $I=[2.4X,2.7X]\cap\mathbb Z$. For a power of two
$M$ let $p_i$ be the least nonnegative residue of $P_{i-1}\bmod M$.
Use $W,A,P,T$ on a signed vector $y$ for its sums of the columns
$W_i,a_i,P_{i-1},T_i$, respectively. Write $S=\sum_{n\ge1}2^{-n}\varphi(n)$.

## 1. A binary certificate

Take **any** collection of balanced ternary rows $y$ such that
$$
                   W(y)=0,\qquad M\mid P(y),\qquad A(y)\ne0.
$$
Balance means $\sum_i y_i=0$. This definition only uses $W_i,a_i,p_i$.
Form one binary equation per row in unknown bits $z_i$,
$$
             \sum_i y_i z_i=\frac{\sum_i y_i p_i}{M}\pmod2.     \tag{1}
$$
This asks whether we can choose the next bits **in any way**
so that all relations still hold modulo $2M$. We do not use the
actual next bits to form this system.

A certificate of inconsistency is a subcollection in which
every site occurs evenly often and the right sides sum to one
modulo two. This is necessary and sufficient by elimination over
$\mathbb F_2$. An inconsistent system forces at least one row
with
$$
                        P(y)\equiv M\pmod {2M},                \tag{2}
$$
since the actual next bits must fail too. In fact an odd number
of rows of the certificate satisfy (2).

Suppose each row has at most $C$ signs and $M>2CX$.
For a row giving (2), the labels at three successive depths are
$P(y),2P(y)+A(y),4P(y)$. Since $0<|A(y)|<M$, its levels are
$$
       m,\quad 1+v_2(A(y)),\quad m+2,\qquad m=1+\log_2 M.
$$
There is a strict drop and exact recovery at the specified bit.
The real errors are $T(y),2T(y)-A(y),4T(y)$, giving equal
normalized endpoint errors of magnitude $\le CX/M$.
For fixed $C$ and $m=o(X)$ the
[prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg_C X/\ln X$ choices of $K\in[X,1.03X]$ with exactly
one odd current half-totient at the positions $i-1-K$.
The signs and positions are unchanged at all three depths.

For rational $S$ with odd denominator part $q$, eventually
$$
           q(P_{i-1}+T_i)=q2^{i-2}(S-3/4)\in2M\mathbb Z.     \tag{3}
$$
If $M/X\to\infty$, $M\le X^2$ and $C$ is fixed then
$M\mid qT(y)$ and $|qT(y)|\le 2qCX<M$ for every row.
Thus $T(y)=0$ and the actual bits solve (1).
**Inconsistency for just four signs at unbounded scales would
suffice for irrationality.** Section 4 gives finite examples.

## 2. A converse with boundedly many signs

Let $M/X\to\infty$ and $M\le X^2$. There are absolute constants
$C,C'$ for which $S$ is rational if and only if both conditions
hold at every sufficiently large scale.

1. For each $i,i+1\in I$ there is a balanced ternary relation on
   at most $C$ sites with $W(y)=0$, $M\mid P(y)$ using $i$ but
   avoiding $i+1$. Here $A(y)$ is unrestricted.
2. System (1) is consistent using all rows on at most $C'$ sites
   with **$A(y)=1$**.

In particular these conditions use only binary linear algebra
and the existence of certain rows. The second condition uses
the same unit increment on every row. Four signs have not been
shown sufficient in this converse.

Necessity follows from (3) and
[the rational case of the rank argument](strict-rank.md#3-rational-series).
Indeed two centers differing by a multiple of the order of two
modulo $q$ have integral tail difference $O(X)$, which the
corrections there realize on fresh sites. For $q=1$ use order one.

To see what a putative solution of (1) implies, define the lifted
column $g_i=p_i+Mz_i\bmod 2M$. Apply
[the inclusion of row lattices](strict-rank.md#5-restriction-to-exact-unit-drops).
Take $C=C_0$ in that note, $h=C+C_1$, $C'=D_h$.
Then $g$ annihilates **every** balanced ternary zero-key row on
at most $h$ sites, including those with $A=0$.
It thus acts on the quotient $G_h(\varnothing)$ there.
By condition 1, equation (5) in
[the correction argument](strict-rank.md#2-short-corrections-inside-the-quotient)
holds at all pairs $i,i+1$ in $I$. Write $u,v,w$ for the
values of $g$ on $e_0,e_W,e_T$. That equation becomes
$$
         2g_i-g_{i+1}=u+(2W_i-W_{i+1})v+a_i w\pmod {2M}.
$$
By the prescribed low residues of these three classes we have
$u,v\equiv0$ and $w\equiv-1\bmod M$. In particular $w$ is a
unit modulo $2M$. Normalize by
$$
                   g'_i=-w^{-1}(g_i-u-vW_i)\pmod {2M}.
$$
This keeps all the zero-key equations and still gives
$g'_i\equiv P_{i-1}\bmod M$. But now
$$
                    2g'_i-g'_{i+1}\equiv-a_i\pmod {2M}.
$$
The error from the true prefix is a multiple of $M$, so one
doubling kills it. Thus $g'_i=P_{i-1}\bmod 2M$ **at every site
except possibly the first**. In particular these two conditions
preclude any row of length at most $h$ satisfying (2) and
$W(y)=0$ away from the first site, regardless of its $A$.

Suppose $S$ is irrational. At unbounded $X$, Section 4 of
[the sparse precision proof](sparse-precision.md#4-two-small-signed-sums-under-irrationality)
gives a balanced ternary $z$ on at most eight sites in
$[2.60X,2.65X]$ with
$$
             P(z)+T(z)\equiv M+e\pmod {2M},\quad |e|\le1.
$$
Use just the backward translation there at $m=1+\log_2 M$.
Four-element subset sums suffice, since even restricting to
one parity there are $\gg X^4$ choices and $2M\le 2X^2$.
The separation argument is uniform in these $m$.
Thus $P(z)\equiv M+t\bmod 2M$ with $t$ an integer of
absolute value at most $17X$.

Use the fresh correction of
[Section 2 of the rank argument](strict-rank.md#2-short-corrections-inside-the-quotient)
of mass zero, $W=-W(z)$ and pulse tail $t$. Here
$|W(z)|\le 4\max_i W_i<20X$ by balance.
Its prefix equals $-t$ modulo $2M$, because the formal
pulses give $-t$ exactly and each replacement preserves the
actual lift by the preceding argument. Avoid the first site
and the support of $z$ at every step. Adding the correction
gives a balanced ternary zero-key row of length at most
$8+21U\le h$ satisfying (2), contrary to the lift.
This proves the equivalence.

## 3. A failure of the first condition also gives the prescribed bit

A failure of condition 2 immediately gives (2) with $A=1$.
For a failure of condition 1 there is also a balanced ternary
row satisfying (2) and $W=0,A=1$ on bounded support, now allowing
the interval $I^+=[2.4X,2.8X]$. As before all positions are legal
for $K\in[X,1.03X]$ through the three consecutive depths.

Indeed if any $i,j\in I^+$ satisfy
$$
 \operatorname{dist}(P_{i-1}-P_{j-1}-M,2M\mathbb Z)\le 25X,
                                                                    \tag{4}
$$
start with $[i]-[j]$ and correct its prefix by the required
integer of magnitude at most $25X$, and its increments to
$1,-2$. Use [the integer correction](sparse-precision.md#3-many-copies-of-one-correction)
at modulus $2M$, $t=1$, excluding $i,j$. Its size parameter is
bounded since $\log_2(2M)=O(\log X)$. One can prescribe $F_0=1$
for the final row at any one of the allowed depths of that lemma.

Assume (4) fails throughout. Among the indices in
$[2.71X,2.79X]$ choose $u<u+d$ with prefix distance modulo $M$
at most $14X$, by circular pigeonholing and $M\le X^2$.
For
$$
     B_i=(P_{i+d-1}+T_{i+d})-(P_{i-1}+T_i)
$$
we have $\operatorname{dist}(B_u,M\mathbb Z)\le 18X$.
Whenever this bound holds, the nearest multiple of $M$ is even
in units of $M$, since otherwise (4) holds by $|T_i|\le 2X$.
But $B_{i-1}=B_i/2$, so the bound propagates backwards, halving
at each step. Consequently $|B_i|$ modulo $M$ is at most $X$
for every $i,i+d\in I$.

For any $i,i+1\in I$ we can now choose a distinct
$j\in I\setminus\{i+1\}$ at distance $d$ in either direction.
If $d=1$ and $i$ is the first site use $j=i+2$.
Thus the circular distance of $p_i,p_j$ is at most $6X$
by (3) without its divisibility assertion, or directly by
subtracting the tails. Correct $[i]-[j]$ to a zero-key row
using a fresh representative of length $21U$ in
[the rank argument](strict-rank.md#2-short-corrections-inside-the-quotient)
with mass zero, $W=W_j-W_i$ and pulse tail congruent to
$p_i-p_j$ modulo $M$ of magnitude at most $6X$. Avoid $i,i+1,j$.
This gives condition 1, proving the claim by contraposition.

## 4. Four-sign experiments

For $M=8X$ use all rows $[i]+[j]-[k]-[l]$ on four distinct sites
with $W(y)=0$, $M\mid P(y)$ and $A(y)\ne0$, one orientation per
row. Here $|A(y)|\le2\max a_i<M$. In the table the nullities
refer to the coefficient matrix, before the right side is added.

| $X$ | Sites | Rows | Nullity mod 3 | Nullity mod 2 | Lift possible |
|---:|---:|---:|---:|---:|:---|
| 2048 | 614 | 543 | 79 | 79 | Yes |
| 4096 | 1229 | 2234 | 22 | 23 | No |
| 8192 | 2458 | 9713 | 10 | 11 | No |
| 16384 | 4915 | 42795 | 3 | 4 | No |
| 32768 | 9830 | 189169 | 2 | 3 | No |

At $X=32768$, $M=8X$, the rational nullity is also exactly two.
The rank over the rationals is at least the rank modulo three.
The mass and $W$ columns already give two independent solutions.
For the integer quotient of the site lattice by the four-sign
rows, the entire 2-primary torsion at this scale is **cyclic of
order $M$**. Indeed the nullity modulo two exceeds the rational
one by one, so there is one cyclic factor of even order in Smith
normal form. The reductions of mass, $W,p$ are independent
modulo two, as checked in the scan. The first two homomorphisms
kill the torsion and span the reductions coming from the free
part. Thus the homomorphism $p$ to $\mathbb Z/M\mathbb Z$ maps
the even torsion generator to an odd residue. Its order must be
a multiple of $M$. If it were divisible by $2M$, the map would
lift on that generator, and hence on the entire quotient by
lifting the free generators arbitrarily. This contradicts the
binary certificate.

### Increasing the precision

We also took $M=X^2/512$, so that $M/X$ doubles at each
successive scale. The first line is shared with the preceding
table. Every row below has an inconsistency certificate.

| $X$ | $M/X$ | Four-sign rows | Nullity mod 3 | Nullity mod 2 | Certified levels | Common absolute normalized error below |
|---:|---:|---:|---:|---:|---|---:|
| 4096 | 8 | 2234 | 22 | 23 | $16,1,18$ | $2^{-13}$ |
| 8192 | 16 | 4889 | 39 | 40 | $18,1,20$ | $2^{-17}$ |
| 16384 | 32 | 10792 | 81 | 82 | $20,1,22$ | $2^{-16}$ |
| 32768 | 64 | 23877 | 156 | 157 | $22,1,24$ | $2^{-16}$ |

For example in the last line the positive centers are $84086,87964$,
the negative centers $80898,87775$ and $A=-5337$.
At depth $32791$ the positions are $51294,55172,48106,54983$.
Exactly one current half-totient is odd. The levels and the
error bound describe one individual row in each certificate.
They are finite results. In particular the larger nullities at
quadratic precision leave the one-bit equations useful even
when the rank-two argument no longer applies.
If the inconsistency persists on any unbounded sequence at
quadratic precision, Section 1 gives errors $O(1/X)$ and
irrationality follows. We have no proof of this persistence.

### Reproduction

The [scanner](experiments/adjacent/returns/rank.cpp) groups unordered
pairs by the sum of their $W$ and low prefix keys. It computes the
rank modulo three and the augmented rank modulo two. A pivot in
the final binary column is equivalent to inconsistency. The
[full table](experiments/adjacent/returns/rank.tsv) starts at $128$.
The [independent verifier](experiments/adjacent/returns/lift.py)
checks [seven explicit certificates](experiments/adjacent/returns/lift.txt)
of inconsistency, bypassing both elimination and the full pair
search. It verifies the incidence and parity conditions before
reading the true next bits to exhibit individual rows. It bounds the nonzero real errors by
summing 64 terms and bounding the geometric remainders.

Run from the repository root with

~~~sh
python3 -B experiments/adjacent/returns/lift.py
c++ -O3 -std=c++17 experiments/adjacent/returns/rank.cpp -o /tmp/erdos249-rank
/tmp/erdos249-rank
~~~
