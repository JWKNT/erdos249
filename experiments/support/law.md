# A support limit detecting the odd denominator

Use the notation and results of [the long difference bound](sharp.md).
Take **any** sequence of powers of two $M=M(K)$ with
$$
                     M/K\to\infty,\qquad M/K^2\to0.
$$
Write $D_{1/2}=D(K,M;M/2)$ for the midpoint minimum and
$D_*=D_*(K,M)$ for the largest minimum over all residues.
Both ask for exact current pairing one.

**Theorem.** The two lower limits are equal, with
$$
 \boxed{\displaystyle
    \liminf_{K\to\infty}\frac{KD_{1/2}}M
      =\liminf_{K\to\infty}\frac{KD_*}M
      =\begin{cases}
          0 & S\text{ irrational},\\[2pt]
          1/(3qB) & S\text{ rational with odd denominator part }q.
        \end{cases}}                                           \tag{1}
$$
Here $1/(3B)=0.42669173720766421977\ldots$.
For odd pairing alone the rational branch is a full limit at
all depths, as shown in [the odd-pairing variant](odd.md).
The argument does not decide which case occurs. In particular
a universal little-oh bound along even a subsequence would resolve
the irrationality problem.

## 1. Rational lower bound

Suppose $S=a/(2^\nu q)$ in lowest terms with $q$ odd. For large $j$
we have
$$
 q s_j\in\mathbb Z,\qquad q s_j\equiv 2^{j-1-\nu}a\pmod q,
$$
by subtracting the finite prefix from $q2^{j-1}S$.
For $M\le2^K$ the identity $W(n)=2^K s_n-s_{n+K}$ gives
$qW(n)\equiv -q s_{n+K}\pmod M$. Hence by
[the upper bound (2)](sharp.md#1-the-constant),
$$
   D(K,M;z)\ge \frac{2|qz|_M}{q((3K+2)B+2)},\qquad
                 |t|_M=\min_{h\in\mathbb Z}|t-hM|.           \tag{2}
$$
At the midpoint $|qz|_M=M/2$. This proves the required lower
bound for both quantities.

## 2. Rational upper bound

For every $\epsilon>0$ there is a fixed progression on which
for all sufficiently large $K$ and all residues,
$$
 D(K,M;z)\le\left(\frac{2}{3B}+\epsilon\right)
                      \frac{|qz|_M}{qK}+O_{q,\epsilon}(1).       \tag{3}
$$
Use [the two sets](sharp.md#3-two-sets-of-positions) with $r$
large and $\delta$ small, and put
$$
            A=(3-\delta)(B_r-\delta)/2,\qquad
            \gamma=1/(4\cdot2^r).
$$
For $n\in\mathcal A_+$ we have $s_{K+n}\ge AK$ and
$a_n\le\gamma K$. For $n\in\mathcal A_-$ we have $a_n>.8K$.
All these positions have $a_n\le K$ and $s_{K+n}\le2K$.
This time we use **single columns**.

Let $R=|qz|_M$ and choose $\sigma\in\{1,-1\}$ with
$qz\equiv\sigma R\bmod M$. Starting with empty sets, select
fresh positions from $\mathcal A_+$ with sign $-\sigma$.
After each selection, if the sum of the selected $a_n$ from
$\mathcal A_+$ exceeds that from $\mathcal A_-$, select one
fresh position from $\mathcal A_-$ with sign $\sigma$.
The difference of these two sums stays in $[-K,0]$.
After $N$ positive-set selections the number of compensating
positions is at most $2\gamma N+1$, since just before the last
compensation their sum of $a_n$ is below $\gamma KN$.

Let $P$ be the sum of the selected $qs_{K+n}$ from
$\mathcal A_+$ minus the corresponding sum from $\mathcal A_-$.
Then $qW_K(y)\equiv\sigma P\bmod M$ and
$$
                  P\ge qK((A-4\gamma)N-2).
$$
Stop at the first $P\ge R$ after a complete step, taking no steps
if $R=0$. The increment is at most $2qK$, so the overshoot is
at most that much. Since $A-4\gamma>0$, the total number used
is at most
$$
                  \frac{1+2\gamma}{A-4\gamma}
                      \frac{R}{qK}+O(1).
$$
This is $o(K)$ by the modulus hypothesis, so both sets suffice.
The coefficient tends to $2/(3B)$ on taking $r$ large and
$\delta$ small.

It remains to divide a small residual by $q$ **as an integer**.
Put $e=\sigma(R-P)$. For $q>1$ take up to $q-1$ distinct extra
positions $n\in[1.84K,1.85K]$, in a common class modulo
$\operatorname{ord}_q(2)$. The $q s_{K+n}$ have the same
invertible residue modulo $q$ by §1. Thus by adding the right
number of these positions with positive sign we may arrange
$$
               e'=e+\sum_{\rm extra}q s_{K+n}\equiv0\pmod q.
$$
Use no extras if $q=1$. Now $q(z-W_K(y))\equiv e'\bmod M$,
so $e'/q=O(qK)$ is a valid ordinary integer correction to the
weighted residue, since $q$ is odd. The remaining current pairing
correction is also $O(qK)$. Apply
[the bounded corrections](sharp.md#2-exact-bounded-corrections)
on the disjoint interval, having chosen their constants and
progression in advance. This proves (3). Every fixed progression
contains arbitrarily large depths. As $M/K\to\infty$, taking
$\epsilon\to0$ proves the rational case of (1).

## 3. Irrationality supplies every residue

In this direction we show more. If $S$ is irrational there are
unbounded $K$ at which **simultaneously for all powers of two**
$M\le K^2$,
$$
              D_*(K,M)\ll 1+\max(0,\log_2(M/K)).              \tag{4}
$$

Put $m_0=\lfloor2\log_2 K\rfloor$ and $M_0=2^{m_0}$.
By [the opposite-bit pair](../../halfway.md#2-two-positions-within-42k-of-the-target)
there are unbounded $X$ such that throughout $X\le K\le1.01X$
two distinct positions $i,j$ in $I_K$ with a proportional margin
from the boundaries satisfy
$$
        W(i)-W(j)=(a+1/2)M_0+e_0,\qquad |e_0|\le4.2K
$$
for an integer $a$. Here $i,j$ denote the column indices, obtained by subtracting
$K$ from the two fixed endpoints. Choose $K$ in a fixed
progression satisfying the coprimality requirement needed
for [the bounded corrections](sharp.md#2-exact-bounded-corrections).
For every $0\le h\le m_0$ the translated positions are still legal,
and
$$
        W(i-h)-W(j-h)=\frac{M_0}{2^{h+1}}\,b_h+e_h,
             \quad b_h\text{ odd},\quad |e_h|\le 5K.         \tag{5}
$$
Indeed moving back one step divides by two after subtracting
$a_{K+i-h}-a_{K+j-h}$ and adding a multiple of $M_0$, by
[the difference identity](sharp.md#2-exact-bounded-corrections).
This preserves the odd numerator at the next denominator.
The subtracted difference has magnitude at most $2K$, so the
error bound propagates.

For $K<M=2^m\le M_0$ let $d=\lceil\log_2(M/K)\rceil$.
Use (5) at $h=m_0-m+\ell$ for $0\le\ell<d$. The fractions
$b_h/2^{\ell+1}$ have subset sums giving **all** multiples
of $2^{-d}$ modulo 1. Indeed after multiplying by $2^d$, choose
the bit of lowest weight first and continue by ascending
2-adic valuation, since every numerator is odd. Thus for any $z$
a subset of these pairs gives $W_K$ within $O(dK)$ of $z$
modulo $M$, as the grid spacing is $M/2^d\le K$.
The actual support is at most $2d$. Overlaps can only occur
between opposite signs, so the coefficients stay ternary.
The current pairing has magnitude $O(dK)$ as well.

Apply $O(d)$ bounded corrections avoiding the original positions
and all previous corrections. For $M\le K$ one such correction
directly suffices. This proves (4), hence the irrational case
of (1) since $\log(M/K)=o(M/K)$ for the sequences considered.

### A quantitative refinement

For $d=\lceil\log_2(M/K)\rceil\ge 1$, the bound from the last
paragraph can be sharpened to
$$
                       D_*(K,M)\le \tfrac43 d+O(\sqrt d).    \tag{6}
$$
This is useful when the bounded correction has a large constant.
Retain the subset of pairs chosen using (5), writing its vector as
$y^0$. The sum of the ideal half-integer terms in (5), with the
chosen shifts, is within $K$ of the target modulo $M$.
In fact
$$
             2^K\sum_n y^0_n s_n
$$
has the same approximation to within an additional $O(K)$.
To see this, at the original two positions
$2^K(s_i-s_j)$ differs from $(a+1/2)M_0$ by $O(K)$ since
$W(n)=2^K s_n-s_{K+n}$. Moving back one position divides the
error by two, with the same odd numerator update as in (5)
modulo the corresponding power. More directly, take
$e_h=W(i-h)-W(j-h)-b_h M_0/2^{h+1}$ by the exact recurrence
in (5), so
$$
 e_h+s_{K+i-h}-s_{K+j-h}
     =2^{-h}(e_0+s_{K+i}-s_{K+j}).
$$
Indeed $2s_{n-1}=s_n+a_n$, and the same initial shifted
coefficient terms $2^K(a_{i-h}-a_{j-h})$ enter the numerator.
The resulting errors sum absolutely to $O(K)$.

Normalize the signed digits of $y^0$ while preserving this phase.
The two intervals of $d$ consecutive positions supporting the
translated pairs have total length $2d$ counting overlap.
If they overlap or are adjacent merge them, otherwise use them
separately. For an interval starting at $p$ of length $l$, put
$U=\sum_{t=0}^{l-1}2^t y^0_{p+t}$. Starting with $U_0=U$, take
$a_t'=0$ if $U_t$ is even and $a_t'=\pm1$ equiprobably if it is
odd. Set $U_{t+1}=(U_t-a_t')/2$. Since $|U|<2^l$ we have
$|U_l|\le1$. Use $a_t'$ on the interval and $U_l$ at the next
position, available by the boundary margins and the merging rule.
This keeps the local binary moment $U$ exactly. It therefore
preserves $2^K\sum y_n s_n$ modulo $M$ by $s_{n+1}=2s_n-a_{n+1}$
and $M\mid2^K$.

The $l$ random digits have conditional mean zero. Each $U_t$
is one of the adjacent integers to $U/2^t$ since the previously
chosen weighted digits have total absolute value $<2^t$,
and $\mathbb E U_t=U/2^t$. Thus if $p_t=\Pr(a_t'\ne0)$,
$$
        p_t=2\|U/2^{t+1}\|,\qquad p_{t-1}+2p_t\le2
                                      \quad (1\le t<l),
$$
where $\|x\|$ denotes distance to the nearest integer. The
inequality follows from $\|2x\|+2\|x\|\le1$.
Summing gives expected support at most $2l/3+O(1)$.
The two linear sums $F_0(y)$ and $\sum y_n s_{K+n}$ have
expected absolute values $O(K\sqrt d)$, by orthogonality of
successive mean-zero digits and the at most two bounded final
digits. Hence the expected cost of exact corrections in (3) of
[the long difference bound](sharp.md#2-exact-bounded-corrections)
is $O(\sqrt d)$, since the weighted error is at most
$O(K)+|\sum y_n s_{K+n}|$ modulo $M$. Even the worst possible
errors here are $O(dK)$. Taking an outcome no worse than the
mean total cost gives (6).
