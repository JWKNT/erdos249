# An obstruction with two overlapping windows at every center

The [sparse perturbation](return-residues.md#2-an-arithmetic-comparison-at-length-two)
can handle two neighboring starts simultaneously. We construct a family
of returns inside each window. Every sampled triple $a_n,a_{n+1},a_{n+2}$
lies in many nonconstant returns beginning at $n$ and many beginning at
$n+1$. The modified prefix at $n$ is both the interior label of the
first start and the entering label of the second start. There is just
one edit per triple, preceding both windows.

Write $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$ and $W(i)=2a_i+a_{i+1}$.
Use $3<A<32\sqrt{\mathrm e}/15$, $0<\delta<1/3$, and
$$
                \sigma=\delta(1-3/A)>0.
$$
Fix $b,\rho\ge0$ with $b+2\rho<\sigma$.
At $X=4^j$ for all sufficiently large $j$, we have sets
$\mathcal N_X\subset[2.4X,2.7X]$ of size
$X^{1-3\delta/A-o(1)}$ with the following properties.

* For every $n\in\mathcal N_X$ and each $i=0,1$, at least
  $X^{\sigma-b-2\rho-o(1)}$ other members $v$ satisfy
  $$
       W(n+i)=W(v+i),\qquad
       0\ne a_{n+i}-a_{v+i}\equiv0\pmod{2^{\lfloor b\log_2 X\rfloor}},
       \qquad
       \max_{-1\le l\le1}|s_{n+i+l}-s_{v+i+l}|\le X^{1-\rho}.
  $$
  Each such pair has odd current pairing at $\gg X/\ln X$ legal
  depths in $[X,1.03X]$ by the [translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing).
  The pairs counted here have modified starting level at least
  $\lfloor b\log_2 X\rfloor-1$.
* Put $\mathcal S_X=\mathcal N_X\cup(\mathcal N_X+1)$.
  There is a single positive integer sequence $\widetilde a$
  agreeing with $a$ off a set with convergent reciprocal sum,
  with all the edit safeguards below. For **every** distinct
  $m,m'\in\mathcal S_X$ with $W(m)=W(m')$, the three modified
  levels satisfy
  $$
         \widetilde M_0=\widetilde M_{-1}+1,\qquad
         \widetilde M_1=\widetilde M_{-1}+2
                   \le (1-\delta+o(1))\log_2 X .
  $$
  Thus there is no internal drop, even outside the rich classes
  in the first assertion. All three splits are visible. The
  construction works regardless of whether there are also matches
  between first and second windows.

The safeguards are those of the original construction. For a small
fixed $c>0$ put $d=\lfloor c\ln X/\ln\ln X\rfloor$. The edits
at scale $X$ are downward by multiples of $2^d$, of magnitude at
most $X^{1-\delta+o(1)}$. They leave all $a_{n-d},\ldots,a_{n+2}$
and all current pairing positions unchanged. At the four slots
$n-1,\ldots,n+2$ the modified prefixes agree with the originals
modulo $2^{2d}$ and the real tails change by less than
$\exp(-(\ln X)^2)$.

## 1. Many matches in both windows

Use [the three-slot construction](power-returns.md#2-coprime-products-in-a-single-totient-class)
at $n,n+1,n+2$. Thus $n+i=c_i u_i$ with pairwise coprime
$c_i$ from a common totient class $F$, with
$G=F/2^{v_2(F)}=X^{\delta+o(1)}$ odd and
$v_2(F)\gg\ln X/\ln\ln X$. Take $c$ small enough that every
$a_{n+i}$ is divisible by $2^{2d+6}$. They are also multiples of
$G$. Retain the joint injectivity for every pair of the three
coordinates, as in Section 3 of that proof.

Space the centers by fixing one residue modulo
$\lceil(\ln X)^3\rceil$, at subpower cost. For each of the two
starts $m=n,n+1$ make a key
from the following data.

* $W(m)$, which is a multiple of $G$ of size $O(X)$.
* $a_m\bmod 2^{\lfloor b\log_2 X\rfloor}$.
* The low $2d$ bits of $P_{n-1}$, at cost $X^{o(1)}$.
* The bins of width $X^{1-\rho}/8$ containing $s_{m-1},s_m$.

There are at most $X^{1-\delta+b+2\rho+o(1)}$ keys on each
side. A center gives an edge between its two keys. If the number
of edges is $E$ and total number of keys is $V$, iteratively
remove all vertices of degree less than $E/(2V)$ using the
original threshold. Fewer than half the edges are lost and the
remaining minimum degree is at least $X^{\sigma-b-2\rho-o(1)}$.
Distinct centers with equal $W$ in the same window have different
first entries by joint injectivity. The recurrence gives the
required last tail bound from the first one. This proves the
first assertion and leaves the desired sets $\mathcal N_X$.

## 2. One edit implements both assignments

Put $D=\lceil\log_2(16X/G)\rceil$. For a center $n$ write
$x=a_n$, $y=a_{n+1}$. Let $r_n$ be the original residue of
$P_{n-1}$ modulo $2^{2d}$ translated into the interval
$[2\cdot 2^{2d},3\cdot 2^{2d})$. Prescribe
$$
      \widetilde P_{n-1}\equiv r_n-x/2+y/8\pmod{2^D}.
$$
Then the *same* recurrence gives
$$
              \widetilde P_n\equiv2r_n+y/4\pmod{2^D}.
$$
The first and second windows therefore have respective initial
labels congruent to $r_n$ and $2r_n$ modulo $2^{2d+3}$.
These lie in disjoint intervals in the least nonnegative range.

For a match between two windows with unequal such residues,
the entering difference has valuation below $2d+3$, while the
first increment difference is divisible by $2^{2d+6}$. Thus
the next level rises by one and the exact return forces the
second rise. This covers every possible cross-window match.

For equal residues the two starts are of the same type and the
$r_n$ values agree. Write $e$ for the valuation of the first
increment difference. For a match at $n,v$ we have
$\Delta y=-2\Delta x$. Thus the difference at the entering
label is $-3\Delta x/4\bmod 2^D$. For a match at $n+1,v+1$
it is $\Delta y/4\bmod 2^D$. In either case the valuation of
the entering difference is exactly $e-2$, since $G$ divides
the nonzero first increment difference of magnitude below
$2X$. Its contribution doubled at the next slot has valuation
$e-1$, strictly smaller than that of the first increment.
The weighted return gives the final level. The three levels
are therefore $e-1,e,e+1$ and again bounded by $D$.
Every pair from a common key is in this case, with
$e\ge\lfloor b\log_2 X\rfloor$.

To implement the first congruence process centers in increasing
order. Its right side agrees with the original prefix modulo
$2^{2d}$. All earlier edits are already invisible modulo $2^D$
by distance. Subtracting $2^d z$ from $a_{n-1-d}$ changes the
entering prefix by $-2^{2d}z$, so one can take
$0\le z<2^{D-2d}$. The cost is below $2^{D-d}$, which preserves
positivity by $\varphi(i)=i^{1-o(1)}$. The spacing and scale
separation give the safeguards just as in
[the sparse perturbation](return-residues.md#2-an-arithmetic-comparison-at-length-two).
In particular the first future edit is at distance at least
$(\ln X)^3/2$, and the possible current positions are outside
the edited intervals at every scale.

This shows a limitation of the local evidence and of requiring
many partners at two overlapping starts. The perturbed sequence
does not preserve the full multiplicative law at the edited
indices. It gives no counterexample for the original half-totients.
