# Exact minima one unit above the rounded relaxation

At start $K+3$ let $M_h$ denote the minimum integer height with
odd pairing and zero weighted sum on $h$ columns. Use the
[real minimum $R_*$ with two integral parameters](../one-unit.md).
Write $D=\lceil R_*\rceil$. The following examples all have
**$M_h=D+1$**. We certify each instance directly, including the
upper bound, without a threshold for the asymptotic theorem.

| $K$ | $h$ | $M_h$ | $D-R_*$ | Deficit | Repairs |
|---:|---:|---:|---:|---:|---:|
| 256 | 129 | 221,517,225,029,441,936 | 0.12485544 | 0.01511884 | 2 |
| 512 | 267 | 38,750,852,341,613,115,295,321,787,899,039,584 | 0.03773014 | 0.13876284 | 4 |
| 1536 | 772 | 113 decimal digits | 0.14130558 | 0.03847601 | 7 |

The full integers and all comparisons are in [rounding.py](rounding.py).
Run `python3 -B experiments/rounding.py` from the repository root with
standard Python. Only the displayed decimals use floating point.
The script returns the actual coefficients from `verify`. These are
selected instances, found by searching for a positive deficit.
They do not estimate the frequency of such gaps.

## 1. Certifying the real optimum with three strips

Set $a_i=\varphi(K+3+i)/2$ for this section and
$w=\sum_{l=1}^K2^{K-l}a_l$. Define
$$
 z_0=(1,0,0),\qquad z_i=2z_{i-1}+(0,a_i,a_{K+i}).
$$
As in [the earlier calculation](steps.md#a-real-optimum-that-rounds-one-short),
the constraints reduce to
$$
 v=\sum_{i<h}y_i z_i=(U,A,B),\qquad
 U,A\in\mathbb Z,\qquad B=2^KA-wU,\qquad a_0U+A\text{ odd}.
$$
Indeed writing $s_n=\sum_{r\ge1}2^{-r}\varphi(n+r)/2$ and $b=K+3$,
the second coordinate of $z_i$ is $2^i s_b-s_{b+i}$ and the third
is $2^i s_{b+K}-s_{b+K+i}$. The two integer parameters for the
relaxation correspond to $U$ and $p=A+(2^{K+2}S-s_b)U$, where
$2^{K+2}S-s_b$ is an integer of parity $a_0$. Thus the projected
search for real digits includes every admissible class, whether
or not the integer digits can realize it.

For $z_{h-1}=(t,*,l)$ put $L(v)=tB-lU$, $f=2^h-1$ and
$g=\sum_{i<h}|L(z_i)|$. At height at most $D$,
$$
 |gU|\le Dfg,\qquad |fL(v)|\le Dfg.
$$
In these coordinates a basis is
$(g,-f(tw+l)),(0,ft2^K)$. Reduce by swaps and subtracting integer
multiples. For reduced rows $x,y$ with absolute determinant $d$
the coefficient of $x$ in a point of the square has magnitude
at most $Dfg\|y\|_1/d$ by Cramer's rule, and likewise for $y$.
This gives a short complete enumeration up to sign.

For the third strip take $n=z_i\times z_j$ for the two indices
listed in the script, $w_k=n\cdot z_k$ and $T=\sum|w_k|$.
Impose $|n\cdot v|\le DT$ and the odd condition. Exactly one
point remains up to sign. In fact the script expands **all three
strips** by replacing $D$ with $\lceil 1.1 D\rceil$ at depth 256
and $\lceil 1.5 D\rceil$ at depths 512 and 1536. The point stays
unique up to sign. Orient $n$ to have $n\cdot v>0$.
Then $R_* \ge r=(n\cdot v)/T>D-1$. To attain this take
$y_k=r\operatorname{sgn}(w_k)$ off $i,j$ and solve the remaining
two coordinates by cross products. The script checks all three
sums and the norm by clearing denominators.

## 2. The integer obstruction in quadratic time

Maximize $\sum w_k y_k$ at the specified $U$ over **integer**
digits in $[-D,D]$. The deficit in the table is
$(n\cdot v-\mathrm{maximum})/T$. A positive value rules out
height $D$, even with the other coordinates dropped.

This is the coin collector's problem of
[Larmore and Hirschberg, Section 2](https://web.cs.unlv.edu/larmore/Research/larHir90.pdf#page=3).
For `best_score` we compress their package-merge algorithm by
storing runs of equal scores. Start at $y_k=-D$ and choose up to
$2D$ coins of denomination $2^k$ with score $w_k$, reaching total
$U+Df$. At each level merge in the new coins in descending score
order. If the remaining target in current units is odd, take the
best coin. Pair consecutive remaining coins and send the combined
scores to the next level. Discard an unpaired last coin. Indeed
any fixed number of coins used at the level can be taken from
the front of the list, and after the forced choice that number
is even. After all levels take the required number of highest
scoring packages. The argument allows negative scores.

Here the number of arithmetic operations is $O(h^2)$ independently
of $D$, with $O(h)$ integers in memory for this maximization.
To see this, track the positions between unequal scores, indexed
by the number of preceding coins. Cover the positions by pairs
of consecutive integers. Inserting a run of identical scores
adds at most two such pairs, for the two new boundaries. Old
pairs can be kept or translated intact because the insertion
cut is integral. If a pair touches the cut, its other member
lies on just one side, and the cut itself is covered by the
new boundaries. Removing a forced first coin only translates
the positions and possibly deletes one. Pairing coins transfers
a boundary at $b$ to possible boundaries at
$\lfloor b/2\rfloor,\lceil b/2\rceil$. The images of two consecutive
positions fit in one such pair. Hence the number of runs is at
most $4h+1$. In fact the first inserted run starts with no internal
boundaries, giving the slightly smaller bound used by the code.
The largest list after pairing had 748 runs at $K=1536$.

## 3. Recovering the exact integer witnesses

For the real lift set $c_h=0$, $c_i=y_i+2c_{i+1}$ backwards,
so $c_0=U$. Round the $c_i$ to nearest integers. Each digit
$c_i-2c_{i+1}$ changes by at most $3/2$, so its new absolute
value is at most $D+1$. Changing one interior $c_i$ by a unit
then changes the last two projected sums by $(a_i,a_{K+i})$
times that unit and keeps $U$ fixed. We searched for small
sets of these moves by matching sums of pairs after a few
preliminary moves for the largest case. The listed changes
suffice. The script checks the final peak, parity, all three
projected coordinates and the original weighted equation
directly.
