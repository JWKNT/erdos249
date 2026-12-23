# Sparse affine relations cannot account for most persistent tail pairs

Write $a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$,
$L=\ln X$, and $h=\lfloor c\sqrt L\rfloor$ for a sufficiently
small absolute $c>0$. For integer coefficient lists set
$$
 F_y(r)=\sum_{i=0}^{h-1} y_i s_{r+i},\qquad
 U_y=\sum_{i=0}^{h-1}2^iy_i .
$$
Take all nonzero ternary lists, or more generally any prescribed
family of $\le e^{2h}$ integer lists with $|y_i|\le e^h$ and
$U_y\ne0$. The family may depend on $X$.

**Theorem.** Prescribe at most $e^{h/6}$ lines
$A r+B r'=C$ with nonzero integer $A,B$ and integer $C$. The
number of ordered pairs of **different** integers $r,r'$ in
$[X,5X]$ on any of the lines satisfying
$$
      |F_y(r')-F_y(r)|\le X e^{-100h}
      \quad\text{for at least one allowed }y
 \tag{1}
$$
is $O(X e^{-h/3})$. There is no size restriction on the line
coefficients. Lines are prescribed before the exceptional pairs
are counted.

This includes any set of $\le e^{h/6}$ prescribed differences,
even large ones. Also, by taking lines with coefficient magnitudes
and constant term at most $e^{h/20}$, outside the exceptional
earlier endpoints any equality at a distinct endpoint requires
$$
 |A r+B r'|>e^{h/20}
 \qquad(1\le |A|,|B|\le e^{h/20}).
$$
This applies, for example, to both $s_{P-1}$ and the binary
combination of tails at prime centers in
[the repetition estimate](prime-collisions.md). Its list
length is $O(\ln\ln X\cdot\ln\ln\ln X)=o(h)$, and its tails
are twice our normalization. A fixed index shift can be absorbed
by translating the lines. The exceptional estimate is negligible
relative even to the prime sample. If the series were rational
the mandatory repetitions in that estimate would have to use
other pairs. This does not exclude them.

## 1. Truncation on a line

Consider one line with integer points. Write $r=r_0+b n$,
$r'=r'_0+b'n$ with nonzero coprime steps, using the integral
parametrization with $n$ in an interval. Exclude the diagonal
line. Put $J=180h$ and $Y=e^{128h}$. Subdivide the possible
values of $r,r'$ into boxes of side $X e^{-110h}$, using at most
$O(e^{220h})$ boxes. Discard the intersections with fewer than
$X^{9/10}$ parameters $n$, costing $O(X^{9/10}e^{220h})$
points. On each remaining interval of length $N\ge X^{9/10}$
in integer parameters translate $n$ to start at zero. Both
intercepts are $O(X)$ and $|b|,|b'|\le 10X^{1/10}$.

For each argument $u$ write
$f(u)=\prod_{p\le Y,\ p\mid u}(1-1/p)$, over primes. Set
$$
 b_j(y)=\sum_{0\le i<\min(j,h)}2^{i-j}y_i
 \quad (1\le j\le J).
$$
These coefficients have magnitude at most $e^h$ and are
$2^{-j}U_y$ for $j\ge h$. For $R,R'$ fixed lower coordinates of
the box, define
$$
 Z_y(n)=\sum_{j=1}^J b_j(y)
     \left(\frac{R'}X f(r'+j)-\frac R X f(r+j)\right).
$$
Then $Z_y(n)$ differs from $2(F_y(r')-F_y(r))/X$ by at most
$e^{-105h}$ for large $X$. The geometric tail beyond $J$ costs
$O(e^{2h}2^{-J})$, and the total remaining error is
$$
 O\left(Je^h(e^{-110h}+J/X+(\ln X)/Y)\right),
$$
since each argument has $O(\ln X)$ prime divisors.
Consequently (1) implies $|Z_y(n)|\le 3e^{-100h}$.

## 2. Independent residues and isolated shifts

For each prime through $Y$, replace $n\bmod p$ by an independent
uniform residue. The probability in the actual interval of any
event determined by all the products in $Z_y$ is at most
$$
 O(\Pr_*(\text{event}))+O(e^{-h}),
 \tag{2}
$$
where the star denotes the independent model.
Here is the adaptation of
[the one-sided record comparison](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records).
Use full residues through $2J$, then record any residue that
hits a nonconstant affine argument modulo $p$, or one empty
symbol. Arguments constant modulo $p$ are already determined.
At most $2J$ different residues are recorded as hits per prime.
Thus the number of forbidden classes $s_p$ can vary from prime
to prime, with $1\le s_p\le 2J$ since the steps are coprime.
Coincident roots prescribe a single class.

The proof of (3) in the linked note works with the interval
length $N$ in place of $X$. The large-product bound uses
$\prod(1+(2J)(p^{1/\ln Y}-1)/p)$ as an upper estimate and
costs $O(\exp(-\ln N/(8\ln Y)))$. On specified records the
Selberg bound uses the actual densities $s_p/p$, at least $1/p$,
whose mean-logarithm bound is $O(J\ln Y)$. The small-prime
modulus is $\exp(O(J))$ and the same $O(N^{-1/3})$ CRT error
applies since the number of labels on any hitting prime is at
most that prime. Choosing $c$ small ensures
$2J\ln Y\le a\ln N$ with the absolute $a$ of that proof and
$\ln N/(8\ln Y)\ge h$. This proves (2), uniformly in the line.

Merge identical arguments in $Z_y$. We can choose $h$ of the
resulting arguments with $h\le j\le4h$ on one side whose rational
roots are distinct from those of every other argument. If the
larger step in absolute value exceeds one, take that side.
For instance when $|b'|>1$, any $j$ with
$b'\nmid r'_0+j$ has a root with reduced denominator greater
than one dividing $|b'|$, impossible on the other side by
coprimality. There are at least $h$ such choices. When both
steps have magnitude one and opposite signs the roots cannot
agree since the arguments are positive on the interval.
When both steps are equal write $r'=r+d$, interchanging the
sides to have $d>0$. In this last case use $h\le j<2h$ on
the $r'$ side, **merging** an identical argument on the other
side if present. Its total coefficient is either
$b_j(y)R'/X$ or $b_j(y)(R'-2^{-d}R)/X$, of magnitude at least
$2^{-j}/2$ since $R'\ge R\ge X$ for the same box grid.
In every case the chosen coefficients have magnitude at least
$e^{-4h}$.

Use the prime band $e^{8h}<p\le e^{16h}$, deleting prime divisors
of either step or of the nonzero cross determinants between
arguments. These are $O(J^2\ln X)$ primes since the integers
are polynomially bounded in $X$. Thus their reciprocal sum
is $o(1)$. Every chosen position is now isolated at each
remaining prime, and the reciprocal sum of the band is
$\ln2+o(1)$ by the prime reciprocal sum estimate.
The probability in the model of no hit on those $h$ positions
is at most $e^{-h/2}$.

For a hit, remove one hitting prime at its chosen position,
temporarily recording the empty symbol there. At fixed $y$,
position and residual record, reinserting $p$ changes $Z_y$
by $-b f/p$ where $b$ is the full coefficient at that position
and $f$ the product before reinsertion. The
[prime product lower bound](carry-density.md#2-an-exponential-sum-over-primes)
gives $f\gg1/\ln Y$. Distinct possible primes give results
separated by $\gg e^{-4h}e^{-32h}/h>6e^{-100h}$.
At most one can work. Its probability relative to the residual
record is $1/(p-s_p)\le2e^{-8h}$. Summing over residual records
and allowing all $h$ chosen positions and $e^{2h}$ lists gives
$O(h e^{-6h})$, with multiple removals only overcounting.

Apply (2) to the single event for the union of all lists.
There are $O(X)$ parameter values on one line. Summing the
bounds over boxes and then over the permitted lines proves
the theorem, including the discarded short intersections.

## 3. A determinant for finite-precision matches

Take $2X\le r,r'\le5X$, $r\ne r'$ on any one fixed affine
line and fix one list $y$ from the theorem. At any precision
$$
             \log_2 X+1000h\le d\le X
$$
the number of pairs with
$$
 \sum_{i<h}y_i A_{r+i}(d)\equiv
 \sum_{i<h}y_i A_{r'+i}(d)\pmod{2^d},
 \qquad A_i(d)=\sum_{t=0}^{d-1}2^t a_{i-t}
$$
is
$$
 O\left(Xe^{-h/2}+\frac{Xh}{d-\log_2 X}\right).
 \tag{3}
$$
In particular this includes the labels of the
[split criterion](pair-split.md) at any one prescribed
difference, uniform even in large differences.

Use the primitive parameter $n$ of Section 1 with steps $b,b'$.
Put $W=d-\log_2 X$ and $B=\max(|b|,|b'|)$. Partition the
parameter interval into pieces of span at most $W/(4B)$ by
taking blocks of $\lfloor W/(4B)\rfloor+1$ successive integers.
There are $O(1+X/W)$ pieces since the total number of parameters
is $O(1+X/B)$. Exclude pairs satisfying (1), costing
$O(Xe^{-h/2})$ by the single-line estimate in Section 2.

Within one piece let $u,v$ be the respective minimum values of
$r,r'$. For a match put
$$
 P=2^{r-u},\qquad Q=2^{r'-v},\qquad
 \Delta=F_y(r)-F_y(r').
$$
We have $|\Delta|\le O(Xe^{2h})$. Also
$$
 \Delta\equiv 2^d\big(P F_y(u-d)-Q F_y(v-d)\big)\pmod{2^d}
 \tag{4}
$$
as a congruence of reals, meaning the difference is in
$2^d\mathbb Z$. This follows from
$A_i(d)=2^d s_{i-d}-s_i$ and $s_{j+t}\equiv2^ts_j\pmod1$
for $t\ge0$.

For $b\ne b'$ and three matches, take the determinant of their
rows $(P,Q,\Delta)$. It lies in $2^d\mathbb Z$ by (4) and
has magnitude $O(2^{W/2}Xe^{2h})<2^d$, hence is zero.
But if the three parameter indices are pairwise at least $200h$
apart, among the six terms there is a unique largest power of
two multiplying a $\Delta$, with exponent exceeding all others
by at least $200h$. Indeed the exponents, up to a common constant,
are pairings of the three indices with the three distinct integer
slopes $b,b',0$. Sorting them in the same order maximizes their
dot product. Swapping any inversion gains at least $200h$.
Since all remaining $|\Delta|>Xe^{-100h}$, that term dominates
the other five in absolute value, a contradiction. When $b=b'$,
$P=Q$, so use the two-row determinant with columns $P,\Delta$
in exactly the same way.

Consequently each piece has $O(h)$ remaining matches by choosing
successive parameters greedily with minimum spacing $200h$.
This proves (3).

For any fixed $\theta>0$, at precision $d\ge X^\theta$ all but
$O(X e^{-h/3})$ pairs on the $e^{h/6}$ prescribed lines split
by precision $d$ simultaneously. This follows by summation of
(3) for one common list or a separate fixed list per line.
With no real-separation input the determinant still shows that
on one line, except at $O(X^{1-\theta/2})$ matching pairs, the
real difference has magnitude at most $X2^{-X^{\theta/2}}$.
Indeed repeat the argument with parameter spacing
$\lceil2 X^{\theta/2}\rceil$ and this smaller real threshold.
Thus at polynomial precision, failure to split either occurs
at a power-saving number of pairs or forces extremely close
real tails. This last statement does not exclude exact equalities.
