# A lower bound for the first sparse match

Write $a_n=\varphi(n)/2$ for $n\ge3$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$$
 T_y(r)=\sum_i y_i s_{r+i},\qquad
 W_y(K)=\sum_i y_i\sum_{j=1}^K2^{K-j}a_{K+3+i+j}.
$$
The entries of $y$ are ternary. We allow its occupied positions
to be far apart. The cost in the sieve depends on their number.

**Theorem.** Let $h,d$ be integers with $h\ge 2\ln\ln X$,
$1\le d\le h$ and $dh^2\le c\ln X$ for a small absolute constant
$c>0$. Prescribe at most $e^{h/6}$ nonzero patterns, each with
at most $d$ occupied positions in $[0,X^{1/2}]$. Outside
$O(Xe^{-h/3})$ exceptional integers $K\in[X,2X)$ all these
patterns satisfy
$$
  |T_y(2K+3)|>Xe^{-100h},
  \qquad |W_y(K)|_{2^K}>Xe^{-100h}.                     \tag{1}
$$
The second absolute value denotes distance to the nearest
multiple of the modulus. The real assertion alone applies
outside $O(Xe^{-h/3})$ exceptional $r\in[X,5X]$ as well.

For example when $h\ge 12d\ln 3$ take **all** patterns with
at most $d$ entries on the first $\lfloor e^{h/(12d)}\rfloor$
columns. They number at most $(3e^{h/(12d)})^d\le e^{h/6}$,
by padding lists of signed indices with blanks. For fixed $d$
the width is $\exp(c_d\sqrt{\ln X})$ for a suitable constant
$c_d>0$, up to rounding. For growing $d=o((\ln X)^{1/3})$
one obtains widths $\exp(\Omega(\sqrt{\ln X/d^3}))$.

Thus the first [four-term match](experiments/four_near.md)
requires more than $\exp(c_4\sqrt{\ln X})$ positions at almost
every depth. The result does not guarantee this on the particular
powers of two in the computation. Nor does it rule out matches
on the much larger width in [the upper bound](near-masks.md).

## 1. Truncate only after occupied positions

Fix a pattern. As in [the affine estimate](affine-pairs.md)
put $J=180h$ and $Y=e^{128h}$. Form the set $I$ of at most
$dJ$ different shifts $i+j$ with $y_i\ne0$ and $1\le j\le J$.
Merge coincident shifts by setting
$$
 b_u=\sum_{1\le u-i\le J}y_i2^{i-u},\qquad
 f_u=\prod_{p\le Y,\ p\mid r+u}(1-1/p),\qquad
 Z=\sum_{u\in I} b_u f_u .
$$
Uniformly for $X\le r\le5X$,
$$
 |Z-2T_y(r)/r|
  \ll d(2^{-J}+X^{-1/2}+(\ln X)/Y)< e^{-105h}
$$
for large $h,X$. This uses $\sum |b_u|\le d$, the bound
$s_n\le(n+2)/2$ after truncation, and at most $O(\ln X)$
omitted prime factors at each argument. A real violation of
(1) therefore requires $|Z|\le3e^{-100h}$.

Let $l$ be the last occupied index. The $h$ shifts $l+j$,
$1\le j\le h$, all have
$$
      |b_{l+j}|\ge 2^{-j-(d-1)}\ge2^{-2h}.
$$
Indeed the contribution of the last term in units of $2^{-j}$
is $\pm1$. The other at most $d-1$ terms have distinct negative
powers of two and total magnitude at most $1-2^{-(d-1)}$.

## 2. Vary one prime factor

Record $r$ modulo primes through $2dJ$. At larger primes through
$Y$ record which residue $-u\bmod p$ it hits, if any. Several
shifts may give the same class. Write $s_p$ for the actual
number of distinct classes. The
[one-sided comparison](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records)
for any event on these records gives
$$
 \Pr(E)\ll\Pr_*(E)+e^{-h},
$$
where $\Pr_*$ uses independent uniform residues. In its proof
use $s_p\le dJ$ in the large-product bound and $s_p/p$ in the
Selberg estimate. The product of small primes is
$\exp(O(dJ))\le X^{1/100}$ and $dJ\ln Y\le a\ln X$ for the
required small $a$ by choosing $c$ sufficiently small. The
large-product error $\exp(-\ln X/(8\ln Y))$ is at most $e^{-h}$.
The count of records is unchanged as an upper bound since
there are at most $p$ hitting classes at each prime. This proves
the comparison without a restriction on the diameter of $I$.

From $e^{8h}<p\le e^{16h}$ omit prime divisors of any nonzero
difference in $I$. To ensure the omitted reciprocal sum is $o(1)$
use $\ln X\le e^{h/2}$. At most
$O((dJ)^2\ln X)$ primes are deleted. The remaining reciprocal
sum is $\ln 2+o(1)$. All shifts are isolated there, so the
model probability of no hit at the designated $h$ shifts is at
most $e^{-h/2}$.

For a hit at one such shift remove its prime and record a blank.
Reinserting $p$ changes $Z$ by $-b_u f_u/p$ with the product
taken before reinsertion. Since $f_u\gg1/\ln Y$, distinct possible
primes give changes separated by
$\gg 2^{-2h} e^{-32h}/h>6e^{-100h}$. At most one can work,
and its probability relative to the residual record is
$1/(p-s_p)\le2e^{-8h}$. Summing over the $h$ possible marked
positions gives $O(h e^{-8h})$. Apply the comparison and sum
over patterns to obtain the real assertion.

## 3. A modular violation cannot recur at a moderate distance

For a fixed pattern, set $T_K=T_y(2K+3)$. We have
$$
 W_y(K)=2^K T_y(K+3)-T_K
  \equiv 2^{2K+2}S\sum_i2^i y_i-T_K\pmod{2^K}.
$$
Take an integer error $e_K$ congruent to $W_y(K)$ modulo $2^K$
with $|e_K|=|W_y(K)|_{2^K}$. For $K'=K+j$,
$$
       T_{K'}+e_{K'}\equiv4^j(T_K+e_K)\pmod{2^{K'}}.
$$
These congruences are of real numbers with difference an integer
multiple of the specified modulus.

Use Section 1 with the slightly enlarged real threshold
$2Xe^{-100h}$, changing the harmless constant 3 in the bound for
$Z$ to 5 and 6 in the spacing comparison to 10. Exclude those
real exceptions. At any remaining modular violation,
$$
 Xe^{-100h}<|T_K+e_K|\ll dX.
$$
Two such violations at distance $100h\le j\le X/4$ are impossible.
The congruence would be an equality, since both sides have
magnitude $O(2^{X/2}dX)$, and the right side would be too large.
Partition $[X,2X)$ into four intervals of length $X/4$.
Each contains $O(h)$ remaining violations per pattern. Summing
over the list is absorbed by the claimed error.
