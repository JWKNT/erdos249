# A shared split at consecutive depths

An eight-term ternary vector can undergo the halfway split at
**three consecutive depths**, with exactly the same occupied
columns and signs, and exactly one bit of delay at each step.
Here we require the vector to come from a specified low match.
Success at unbounded scales is equivalent to irrationality of
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. With bounded integer coefficients
depending on the length, there is a version for any fixed number
of consecutive depths. A [prime-product construction](prime-products.md)
keeps height one for every fixed length at a larger support cost.

The construction has two ingredients. A four-term affine identity
cancels two consecutive totient shifts with coefficients of
magnitude one. A determinant argument gives full separation for
arbitrary fixed lists of distinct slopes at unbounded scales
under irrationality.

## 1. An explicit rectangle with coefficients of magnitude one

Use $a_z=\varphi(z)/2$ for $z\ge3$. Take $M_i(n)=p_i n+t_i$
from the following table, with $n\equiv279279\bmod930930$.

| $i$ | $p_i$ | $t_i$ | $e_i$ | $\lambda_i$ |
|---:|---:|---:|---:|---:|
| 1 | 56420 | 37695 | 495 | 1 |
| 2 | 53196 | 35541 | 525 | $-1$ |
| 3 | 45045 | 30095 | 620 | $-1$ |
| 4 | 42966 | 28706 | 650 | 1 |

Then
$$
              \sum_i\lambda_i a_{M_i(n)+j}=0
                     \qquad(j=0,1).                        \tag{1}
$$
Here is a direct verification. The $e_i$ all have totient
240, and $e_i p_i=27927900$. The four intercepts
$e_i(t_i+j)$ are
$$
 \begin{array}{c|rrrr}
 0&18659025&18659025&18658900&18658900\\
 1&18659520&18659550&18659520&18659550 .
 \end{array}
$$
Thus the scaled arguments pair with opposite signs, in a
different direction at each shift. For the multiplication rule
$$
 \varphi(ez)=\varphi(e)\varphi(z)
       \prod_{\ell\mid\gcd(e,z),\ \ell\text{ prime}}\frac\ell{\ell-1},
$$
the multiplying factors agree within every pair. Indeed, the
squarefree kernels of $\gcd(e_i,M_i(n)+j)$ are respectively
$(15,15,10,10)$ and $(1,1,1,1)$. This can be checked at the
given representative $279279$ since the progression modulus
is divisible by all prime factors of the $e_i$.
The construction uses the two-dimensional version of
[the cube](cube.md#2-isolating-a-coordinate-by-the-cube),
with the extra equality of the multiplying factors.

## 2. The low match and the test

More generally let $M_i(n)=p_i n+t_i$ be a fixed list of $r$
integer affine forms with distinct slopes
$2\le p_1<\cdots<p_r=Q$ (reorder the table), with $Q<3p_1/2$.
Let $\lambda_i$ be nonzero fixed integers, at least one odd.
Assume that (1) holds for $0\le j<d$ on a fixed nonempty
residue class. The table gives $r=4,d=2$.

As in [the two-dilation test](dilated-split.md), put
$$
 L=\ln\ln X,\quad k_*=2L-50\sqrt{L\ln L},\quad k=\lfloor k_*\rfloor,
 \quad H=\lceil XL^2 2^{-k_*}\rceil,\quad R=\lceil\log_2(XL)\rceil.
$$
At each sufficiently large integer scale $X$ define
$$
         C=8r^2,\qquad D=CQH,\qquad n_0=X+CH,\qquad
         I=[n_0,n_0+H)\cap\mathbb Z.
$$
Use the endpoint sums
$$
 \begin{aligned}
 A_z(l)&=\sum_{u=0}^{l-1}2^u a_{z-u}\pmod{2^l},\\
 B_n(l)&=\sum_i\lambda_i A_{M_i(n)-1}(l)\pmod{2^l}.
 \end{aligned}
$$
Choose any two distinct $n,n'\in I$ in the given residue class
with $B_n(R)=B_{n'}(R)$. Ask whether $B_n(D)\ne B_{n'}(D)$.
This uses $r$ disjoint intervals of length $O(H)$, centered at
$p_i X+O(H)$, with the fixed forms determining the constants.

**Theorem.** The choice can always be made at large scales.
Under rationality every low match persists at every sufficiently
large scale. Under irrationality at unbounded scales not even one
nonzero ternary combination of the $B_n(D)$ vanishes, allowing
every $n\in I$. In particular the test works with any rule for
choosing the low match.

For existence, all but $o(H)$ parameters in $I$ have
$2^k\mid a_{M_i(n)-u}$ for every $i$ and $1\le u\le k$.
Use [the common-divisor proof](dilated-split.md#2-existence-and-persistence)
separately on each affine form. All large sieving primes are
coprime to each fixed slope, so the counts per residue are
unchanged. Intersect this full-density set with the fixed
progression. We have $\gg H$ parameters and only
$2^{R-k}=O(H/L)$ labels.

Write $s_z=\sum_{u\ge1}2^{-u}a_{z+u}$. Then
$$
            A_z(l)\equiv2^l s_{z-l}-s_z\pmod{2^l}.            \tag{2}
$$
If $S$ is rational with odd denominator part $q$, then all
$q s_z$ are integers eventually. Thus a low match gives that
$q\sum_i\lambda_i(s_{M_i(n)-1}-s_{M_i(n')-1})$ is divisible by
$2^R$ and of size $O_q(X)=o(2^R)$. The sum is zero, so (2)
gives persistence through $D=o(X)$ since $q$ is odd.

## 3. Separation at any fixed number of slopes

Suppose $S$ irrational. Put
$$
      x_i=2^{p_i n_0+t_i-2-D} S,\qquad N=2^{4r^2 QH}.
$$
The largest slope gives $x_r=2^{QX+t_r-2} S$. For a small
fixed $\kappa>0$ at unbounded scales we have
$$
             \|u x_r\|\ge\kappa/N\qquad(1\le u<N),           \tag{3}
$$
where $\|\cdot\|$ denotes distance to the nearest integer.
Indeed, at successive scales $x_r'=2^Qx_r$ and
$1\le N'/N\le 2^{4r^2Q}$ because the increments of $H$ are
eventually zero or one. If (3) always failed eventually, take
violations $|ux_r-v|<\kappa/N$. For consecutive scales
$|2^Qvu'-v'u|<\kappa(2^QN'/N+N/N')<1$. This integer vanishes,
making $v/(u2^{QX+t_r-2})$ eventually constant with limit $S$.

At a large scale satisfying (3) compare the $r$ test windows
at $X_j=X+2(j-1)H$, $1\le j\le r$. Denote their widths by
$H_j=H(X_j)=(1+o(1))H$, using the explicit formula. These
windows are disjoint with gaps at least $H/2$ since $H$ is
nondecreasing. They lie in $[n_0,n_0+3rH)$.
Their precisions are at least $D$.

If each had a nonzero vanishing ternary mask, let $f_j(z)$
be its polynomial, using exponent $n-n_0$ for parameter $n$,
and changing all signs if necessary to give positive leading
coefficient. Its signed labels vanish at the common precision
$D$. By (2) and $s_z\equiv2^{z-1}S\bmod1$,
$$
       \left\|\sum_i\lambda_i f_j(2^{p_i})x_i\right\|
             \ll HX2^{-D} .                                \tag{4}
$$
We claim the integral matrix $B_{ji}=\lambda_i f_j(2^{p_i})$
has nonzero determinant. Write $l_j=\deg f_j$ so that
$l_{j+1}-l_j\ge H/2$. For each $i,j$ one has
$$
    \tfrac23\,2^{p_i l_j}\le f_j(2^{p_i})
                         \le\tfrac43\,2^{p_i l_j}
$$
by the geometric series because $p_i\ge2$. In the determinant
expansion every permutation other than the identity has
$\sum_j p_{\pi(j)}l_j\le\sum_j p_jl_j-H/2$, since correcting
an inversion increases the sum by at least $H/2$. Its absolute
contribution relative to the identity is therefore at most
$2^r2^{-H/2}$. The number of permutations is fixed, proving
the claim.

The determinant and all cofactors have magnitude at most
$O(2^{3r^2 QH})$. Applying the last row of the adjugate matrix
to (4) yields
$$
     \|(\det B)x_r\|\ll HX2^{-D+3r^2 QH}=o(1/N).
$$
This contradicts (3) since $1\le|\det B|<N$. Thus one of
the $r$ windows has no vanishing nonzero ternary mask. This
proves the theorem.

## 4. Transfer through the consecutive depths

For a successful pair let $m>R$ be its first split. Put coefficients
$\lambda_i$ and $-\lambda_i$ at columns $M_i(n)-1-K$ and
$M_i(n')-1-K$ respectively. These $2r$ positions are distinct.
Take $c_1X\le K\le c_2X$ with $Q/3<c_1<c_2<p_1/2$ fixed.
For large $X$ the resulting vector $y$ lies in every column range
$[K+j+3,2(K+j)+2]$, $0\le j\le d$. Define
$$
         W_h(y)=\sum_v y_v\sum_{u=1}^h2^{h-u}a_{v+u}.
$$
Because $m\le D<K$, the first split gives
$W_K(y)\equiv2^{m-1}\bmod2^m$. The next $d$ entering terms
vanish by (1), so
$$
      W_{K+j}(y)=2^j W_K(y)\equiv2^{m+j-1}\pmod{2^{m+j}}
                       \qquad(0\le j\le d).
$$
One can select a depth $K$ with $\sum_v y_v a_v$ odd, by
requiring a column of odd coefficient to be prime congruent
to $3\bmod4$ and all other current entries even. This uses
[the fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector)
on $2r-1$ other positions. Finding such a specific $K$ can
involve further totients. The vector, pairing and actual column
numbers then stay unchanged through all these depths.

## 5. Any fixed number of steps with bounded coefficients

We record how to meet (1) for arbitrary fixed $d\ge1$ if
bounded heights depending on $d$ are allowed. This is the
[Boolean cube construction](cube.md#2-isolating-a-coordinate-by-the-cube)
without a surviving prime term.

Take $T$ the product of primes through $\max(2^d,d+1)$,
$h=1+4T2^d$, and for $v\in\{0,1\}^d$ put
$$
      e_v=h+T\sum_{j=0}^{d-1}2^jv_j,\qquad
      B=\prod_v e_v,\qquad p_v=B/e_v.
$$
The $e_v$ are pairwise coprime since any prime dividing a
difference divides $T$, and all their prime factors exceed $d$.
The slopes $p_v$ are distinct, at least two, and their largest
to smallest ratio is below $3/2$. By the Chinese remainder
theorem choose $Z$ with
$$
        t_v=\frac{Z-T\sum_{j=0}^{d-1} j2^j v_j}{e_v}
                     \ \in\mathbb Z
$$
for each $v$. For every prime $\ell\mid e_v$ exclude the at
most $d$ residues of $n\bmod\ell$ giving a multiple of $\ell$
among $p_v n+t_v+j$, $0\le j<d$, and fix any surviving
residue. This is possible since $\ell\nmid p_v$ and $\ell>d$.
All choices combine into one fixed progression.

For the shift $j$, the quantity $e_v(p_v n+t_v+j)$ is unchanged
by flipping bit $j$ of $v$. The totient of this product is
$\varphi(e_v)\varphi(p_v n+t_v+j)$ by construction. Hence
(1) holds with
$$
       \lambda_v=\frac{(-1)^{\sum_j v_j}\varphi(e_v)}
                         {\gcd_w\varphi(e_w)}.
$$
At least one coefficient is odd. The theorem gives the test
with $2^{d+1}$ occupied columns. For height one at arbitrary fixed length, use the
[prime-product construction](prime-products.md).
