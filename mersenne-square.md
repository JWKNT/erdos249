# A finite rational square and two signed positions

Put
$$
 B_Y=\sum_{a,d\le Y}\frac{\varphi(a)\mu(d)}{2^{ad}-1}
            \qquad(Y=1,2,\ldots).
$$
This uses only the two arithmetic functions through $Y$. Here
are two equivalences for $S=\sum_{n\ge1}\varphi(n)2^{-n}$.

* At unbounded $Y$, the **finite** continued fraction of $B_Y$
  has a convergent denominator $b$ satisfying
  $$
                  2^{Y^2/2-2Y-1}\le b\le2^{Y^2/2+2Y+1}.             \tag{1}
  $$
* At unbounded scales a single comparison at two positions
  detects a discrepancy in the values of $B_Y$. The gap can be
  fixed at two or chosen from the original strict returns.
  In the latter version precisely the same two positions with
  odd pairing can be used for both measurements.

The short input list in the second version concerns the
evaluation given a gap. Selecting a strict return can use
larger arguments. The continued fraction test and fixed-gap
test need no such selection. We do not know how to establish
the required infinitely many hits.

## 1. Two finite strips

Let $L_j=1/(2^j-1)$ and use
$$
 R_d=\frac{2^d}{(2^d-1)^2},\qquad U_Y=\sum_{d\le Y}\mu(d)R_d,
 \qquad P_Y=\sum_{a\le Y}\varphi(a)2^{-a}.
$$
Expanding $L_j$ as a geometric series gives
$$
 \sum_{a\ge1}\varphi(a)L_{ad}=R_d,\qquad
 \sum_{d\ge1}\mu(d)L_{ad}=2^{-a}.
$$
Use $\sum_{a\mid n}\varphi(a)=n$ and $\sum_{d\mid n}\mu(d)=1_{n=1}$,
respectively. Thus by absolute convergence and inclusion-exclusion
$$
 \begin{aligned}
 S&=U_Y+P_Y-B_Y+E'_Y,\\
 E'_Y&=\sum_{a,d>Y}\varphi(a)\mu(d)L_{ad},\qquad
               |E'_Y|\ll Y\,2^{-(Y+1)^2}.                     \tag{2}
 \end{aligned}
$$
Indeed $ad\ge(Y+1)^2+(Y+1)(a+d-2Y-2)$ on this corner.

Let
$$
 D_Y=\prod_{\substack{j\le Y\\j\ {\rm squarefree}}}\Phi_j(2)^2,
 \qquad M_Y=Y!D_Y .
$$
As in [the denominator argument](mobius-square.md#2-a-common-denominator-below-the-square-root-threshold),
$D_Y U_Y$ is integral, $M_Y\mid M_{Y+1}$ and
$$
 \log_2 M_Y=(C+o(1))Y^2,\qquad C<.4285,\qquad
 \log_2(M_{Y+1}/M_Y)\le2Y+O(\ln Y).
$$
These statements also follow directly by the cyclotomic
factorization and the mean of $\mu(j)^2\varphi(j)/j$.
The fact that $C$ is strictly below $1/2$ leaves room for
both dyadic translations in Section 3.

## 2. The finite continued fraction criterion

Use the ordinary finite continued fraction with final partial
quotient at least two for a noninteger rational. If $S$ is
rational, $U_Y+P_Y-S$ has denominator $b\le 2^Y M_Y$ eventually.
Its distance from $B_Y$ is at most $O(Y2^{-(Y+1)^2})$.
It is therefore a convergent by Legendre's criterion, or the
final convergent in case of exact agreement. If there is a
following denominator it is $\ge2^{(1-C-o(1))Y^2}$ by the
continued fraction error bound $1/(b(b+b_{\rm next}))$.
Thus there are no late hits in (1).

If instead there is no hit at any sufficiently large $Y$,
let $p_Y/q_Y$ be the last convergent below the lower bound
on the denominator. Write $l_Y=2^{Y^2/2-2Y-1}$ and
$u_Y=2^{Y^2/2+2Y+1}$. Then
$$
          q_Y<l_Y,\qquad
          |B_Y-p_Y/q_Y|\le1/(q_Y u_Y),
$$
including a possible exact final convergent. The change in
$U_Y+P_Y$ at the next step has denominator dividing
$$
                       H_Y=2^{Y+1}(2^{Y+1}-1)^2 .
$$
Compare the rational approximations $U_Y+P_Y-p_Y/q_Y$ at
two successive steps. Their difference multiplied by
$H_Y q_Y q_{Y+1}$ is integral and bounded in absolute value by
$$
 H_Y\left(l_{Y+1}/u_Y + l_Y/u_{Y+1}
                 +O(Y l_Y l_{Y+1}2^{-(Y+1)^2})\right).
$$
The first term is at most
$2^{3Y+3+Y+1/2-4Y-4}=2^{-1/2}$, the second tends to zero
and the third is $O(Y2^{-2Y})$. Thus the integer is zero
eventually, and the common approximant equals its limit $S$.
The extra unit in each exponent of (1), compared with
[the Eisenstein squares](mobius-square.md#4-one-convergent-in-a-specified-range),
allows for the dyadic denominator of the increment of $P_Y$.

## 3. A two-position criterion

Put $t_Y=\lfloor Y^2/2\rfloor$. Given a positive gap $g$ use
the single residue
$$
          Z(Y,g)=(2^g-1)2^{t_Y-1}M_Y B_Y\bmod1 .
$$
A hit means $\|Z(Y,g)\|>2^{-10Y}$, with distance to the nearest
integer. This is a finite sum of residues at odd moduli. The
definition uses the full square. Section 5 gives a version
omitting **every term with $ad\le Y$**.

Take $Y_k=\lfloor(1.006)^k\rfloor$ for all large integers $k$.
In block $k$ use just the integers
$$
                  Y_k\le Y\le1.01Y_k,\qquad Y\equiv k\bmod2.
$$
There is at most one comparison per integer $Y$ since the
blocks of the same parity are eventually disjoint. Use one
gap $1\le g_k\le .0001Y_k^2$ throughout each block. This
includes the choice $g_k=2$ for all $k$.

**Claim.** Rationality rules out late hits for every choice.
Irrationality implies that for infinitely many blocks **every**
allowed gap gives a hit somewhere in that block.

Indeed by (2), with $g=g_k$,
$$
      \left\|Z(Y,g)+2^{t_Y-1}M_Y(2^g-1)S\right\|
                                                \le 2^{-.06Y^2}
                                                               \tag{3}
$$
eventually, since $t_Y-1\ge Y$ and $.5+.4285+.0001<.94$.
Rationality makes the term involving $S$ an integer eventually.

If a whole block has no hit, throughout that block the nearest
integer gives a rational approximation to $S$ with denominator
$$
            b(Y,g)=2^{t_Y-1}M_Y(2^g-1)
$$
and error at most $2^{1-10Y}/b(Y,g)$. On going from $Y$
to $Y+2$, the ratio of denominators is integral and has log
to base two at most $6Y+O(\ln Y)$. Thus these approximants
are identical throughout the block by integrality, as in the
[successive scale argument](mobius-square.md#3-two-tests).

Suppose every late block has such a gap. At the first $Y$
of block $k+1$ and the last $Y$ of block $k$, write the
respective indices $a,b$. Then $b-a\ge .003Y_k$ eventually,
so $t_b-t_a\ge .003Y_k^2$. Compare the common approximant of
each block using its **first denominator and last error**.
Both first denominators divide
$$
             2^{t_a-1} M_a (2^{g_k}-1)(2^{g_{k+1}}-1).
$$
The error of block $k$ times this integer is bounded above by
$2^{1+t_a-t_b+g_{k+1}}=o(1)$ using $M_a\mid M_b$. The
corresponding bound for block $k+1$ is $o(1)$ as well
since its last index exceeds $b$ and $g_k\le .0001Y_k^2$.
The two rationals coincide, forcing $S$ rational.

## 4. Keeping the original strict return

For block $k$ put $X=\lfloor Y_k^2/5.16\rfloor$. Take one of
the [strict two-position matches](two-unit-return.md#1-result)
$n>v$ in $[2.4X,2.7X]$, with gap $g=n-v=o(X)$ and starting
depth $K\in[X,1.03X]$. This gap is in the allowed range
eventually. Recall that $a_i=\varphi(i)/2$ for $i\ge3$ and
$$
   2(a_n-a_v)+a_{n+1}-a_{v+1}=0,\qquad a_n\ne a_v .
$$
The positions $u=n-1-K$ and $u-g=v-1-K$ have $a_u-a_{u-g}$
odd and the three visible levels there are $m,r,m+2$ with
$r<m$. Use those same two positions throughout the block.

At depth $K+t_Y-v$ the centers are $t_Y+g,t_Y$.
Indeed $t_Y/X$ lies between $2.58-o(1)$ and $2.632+o(1)$.
Thus the new depth is between $.88X-o(X)$ and $1.262X+o(X)$,
while the positions lie between $1.37X-O(1)$ and $1.7X$.
At any intervening depth $k'$ the two positions therefore
remain in $[k'+3,2k'+2]$ with linear slack. For
$T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$ one has
$$
      2M_Y(T_{t_Y+g}-T_{t_Y})
                \equiv 2^{t_Y-1} M_Y (2^g-1) S\pmod1 .
$$
Thus the residue in (3) measures this difference up to sign,
with the stated exponentially small error. The physical
coefficients are $+1,-1$, followed by one common multiplier
$2M_Y$ on the observation. This comparison does not assert a
second strict drop. The multiplier is large, with log to base
two of order $Y^2$. The gain is the short range of the exact
arithmetic inputs relative to the locations of the two tails.

For the fixed gap two, odd pairing needs no matching theorem.
For example take $u$ prime $7\bmod20$ in $[1.45X,1.46X]$.
Then $5\mid u-2$, and the legal depth $t_Y+2-1-u$ places
the same pair at the required centers. This version makes
no assertion of an earlier exact return.

## 5. Optional omission of the first hyperbola

Replace $M_Y$ in Section 3 by
$$
  M'_Y=M_Y\prod_{\substack{j\le Y\\j\ {\rm not\ squarefree}}}
                                      \Phi_j(2) .
$$
Then $2^j-1\mid M'_Y$ for every $j\le Y$ by factorization,
and successive ratios still have log at most $2Y+O(\ln Y)$.
The cost in the quadratic exponent is now
$$
       \log_2 M'_Y=(3/\pi^2+C/2+o(1))Y^2 .
$$
Indeed we count $\varphi(j)$ on every index plus a second
copy on the squarefree ones, with error $O(Y)$ before the
factorial. Summing $\varphi(j)=j\sum_{d\mid j}\mu(d)/d$
gives $\sum_{j\le Y}\varphi(j)=(3/\pi^2)Y^2+O(Y\ln Y)$.
This cost is slightly above $1/2$. Accordingly take
$t_Y=\lfloor .4Y^2\rfloor$ in this version. Now
$.4+3/\pi^2+C/2+.0001<.94$, so (3) still applies.
The bound for $t_b-t_a$ becomes $.002Y_k^2$, still sufficient.
Use $X=\lfloor Y_k^2/6.45\rfloor$ in Section 4 to keep all
geometry estimates unchanged.

One may therefore use only the terms $Y<ad\le Y^2$ for
this version of the two-position test. Both factors are at
least two. Every modulus is $2^{ad}-1$ with **composite**
exponent. After collecting equal moduli the integer weight is
$$
     \sum_{\substack{ad=m\\a,d\le Y}}\varphi(a)\mu(d)
                  \qquad(Y<m\le Y^2).
$$
This does not reduce the size of each modulus. It eliminates
all prime exponents from the residue calculation.

## 6. Integer checks

[Verifier](experiments/mersenne_square.py). For each square
we enclose the rational value at $2Y^2+1024$ binary places
by summing integer floors of the signed contributions after
collecting each exponent. Both endpoints give the same
continued fraction through the tested range. Through $Y=32$
the script also checks the enclosure by exact fraction addition.

The last two columns give lower bounds for the two distances
at gap two in Sections 3 and 5. The finite checks evaluate
the formulas at the displayed $Y$ without imposing the
asymptotic block schedule or selecting strict returns.

| $Y$ | Composite exponents with nonzero weight in Section 5 | Convergents in (1) | Full | Composite only |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 70 | 38 | .195535 | .382500 |
| 24 | 159 | 52 | .092550 | .464007 |
| 32 | 277 | 75 | .308340 | .016644 |
| 48 | 611 | 113 | .281849 | .255404 |
| 64 | 1035 | 150 | .165231 | .005494 |
| 80 | 1635 | 191 | .264033 | .082784 |
| 96 | 2283 | 236 | .001219 | .219454 |
| 128 | 4031 | 289 | .115919 | .450335 |
| 160 | 6224 | 381 | .030352 | .197073 |
| 192 | 8857 | 436 | .163426 | .463277 |
| 256 | 15618 | 600 | .329076 | .394553 |

In particular there are 600 convergents at the last tested
size in the indicated range. One per square on an unbounded
subsequence would suffice.
