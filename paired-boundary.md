# How far the odd proper-divisor sum must move

Here is an unconditional lower bound for the [single-start test](paired-one.md). We can reach the leading constant in the upper bound implied by avoidance. The bounds meet, so they **do not** yet force a forbidden output.

Use $X=2^{m-1}$ and choose the original strict pair with the [extra gap property](paired-gap-primes.md). The signs, depth convention and odd pairing are those of the [single-start test](paired-one.md#1-the-test). Take $2m\le J\le m^{1.04}$ divisible by twelve. Write
$$
 D=2^{v_2(G)}\ge m^{1.08},\qquad B_J=2^{J+3},\qquad
 N_J(n)=\sum_{i=-2}^J 2^{J-i}\big(U(3n+G+i)-U(3n+i)\big),
$$
where for $a=2^v r$, $r$ odd,
$$
             U(a)=\varphi(2^v)\sum_{f\mid r,\ 1<f<r}\varphi(f).
$$
Use the starts $n\equiv0\bmod4$ with $n,\ldots,n+J+2\in I_X$ and $D\nmid 3n+i$ for $-2\le i\le J$. Let $R(n)$ be the representative of $N_J(n)$ in $[-B_J/2,B_J/2)$. Put
$$
     M_X=\max_n |R(n)|/X .
$$

**Theorem.** There is a constant $C$ with
$$
              2.06237881651717\ \le\ 2.64 C\
                             \le\ 2.06237881651718
$$
such that, for these gaps,
$$
 \begin{aligned}
          M_X&\ge 2.64 C-o(1) &&\text{unconditionally},\\
          M_X&\le 2.64 C+o(1) &&\text{if the scan has no forbidden output}.
 \end{aligned}                                                   \tag{1}
$$
In the first line, for every fixed $\delta>0$, at least $X^{1-o(1)}$ starts give $|R(n)|/X\ge 2.64 C-\delta$. One can replace $.88$ in the upper endpoint of the scan by any fixed number $b\in(.85,.88]$ and replace $2.64$ by $3b$ in the two bounds.

Thus any gain by a fixed positive constant over the first line along unbounded scales would give irrationality. More locally, the upper estimate below gives a separate threshold for **each** start. It could be much lower than the maximum.

## 1. The constant and a computable upper bound

For $y\ge3$ write
$$
 F_y(a)=\prod_{p\le y,\ p\mid a}(1-1/p),\qquad
 C_y=\max_{b\equiv0\bmod12}\sum_{h\ge1}2^{-h}F_y(b+h),\qquad
 C=\lim_{y\to\infty} C_y .
$$
The maximum is over a finite set of residue classes by periodicity. The limit exists by monotonicity. In fact, if
$$
          c_k=\max_{b\equiv0\bmod12}\sum_{h=1}^k2^{-h}F_k(b+h)
                         \quad(k\ge3),
$$
then $c_k\le C\le c_k+2^{-k}$. For the lower bound extend an optimal residue by requiring $b\equiv0\bmod p$ at each added prime $p>k$. None of the first $k$ terms is affected. The upper bound follows by dropping the primes above $k$ and bounding the tail.

The [integer computation](experiments/paired_boundary.py) uses $k=52$. It maximizes the finite sum by choosing the residue of $b$ at successive primes. A branch is dropped only if its current partial product sum already fails to improve the best completed assignment, since all further factors are at most one. The common denominator is $2^k\prod_{p\le k}p$. The calculation gives
$$
                 .78120409716559\le C\le .78120409716560 .
$$
The interval for $2.64 C$ in (1) is obtained by multiplying the rational bounds before rounding.

Write $A=3n+J$, $c_i=G$ for odd $i$ and $G/2$ for even $i$. Use the real boundary sum
$$
  T(n)=\sum_{h\ge1}2^{-h}
       \big(\varphi(A+G+h)-\varphi(A+h)-c_{J+h}\big).
$$
The [affine cancellation](paired-one.md#2-why-the-affine-terms-disappear) gives the exact congruence
$$
                   B_J t_n\equiv -N_J(n)+T(n)\pmod{B_J},
          \qquad t_n=8^{n-1}(8^g-1)S .                         \tag{2}
$$
If the readings during $n,\ldots,n+J+2$ all avoid $3,4,5$, then $\|t_n\|\le(14/1024)8^{-J}$. Since $T(n)=O(X)$, (2) gives
$$
                |R(n)-T(n)|\le (14/1024) B_J 8^{-J}.          \tag{3}
$$
This is a necessary condition at an individual start.

Both $A$ and $A+G$ are multiples of twelve. For either $a$ and any $y\ge3$,
$$
  0\le\sum_{h\ge1}2^{-h}\varphi(a+h)
      \le a \sum_{h\ge1}2^{-h}F_y(a+h)+2\le a C_y+2 .
$$
The absolute difference of two nonnegative sums is bounded by their maximum. Thus $|T(n)|\le(A+G)C+2+G$ by taking the limit. As $A\le2.64X+o(X)$ and $G=o(X)$ this gives the upper bound in (1) under avoidance. Keeping the two actual product sums gives a sharper threshold when both arguments have less favorable residues.

## 2. A finite identity giving a lower bound

Fix a positive multiple $r$ of twelve. Use starts for which $n$ and $n+r/3$ are both in range and $D\nmid 3n+i$ through $i=J+r$, starting at $-2$. Let $T_r(n)$ be $T(n)$ stopped at $h=r$. Multiplying the finite numerator by $2^r$ and shifting the window gives
$$
          R(n+r/3)\equiv 2^r\big(R(n)-T_r(n)\big)\pmod{B_J}.    \tag{4}
$$
Indeed all terms passed over are now divisible by $B_J$. At the new slots the difference of the two $U$ values is exactly $c_{J+h}-\varphi(A+G+h)+\varphi(A+h)$ by equality of the powers of two on the two sides.

For large $m$, $|T_r(n)|=O(X)<B_J/2^r$. In fact it is $o(B_J/2^r)$ since $r$ is fixed. By taking the distance to a multiple of $B_J$ in (4),
$$
         \max\big(|R(n)|,|R(n+r/3)|\big)
                    \ge \frac{|T_r(n)|}{1+2^{-r}} .            \tag{5}
$$
This part uses no hypothesis about the outputs. The two different starts in (5) are trials of the same single-start test, each using only the original two positions.

## 3. Making the boundary sum large

Fix a small $\epsilon>0$. Choose $r$ above large enough that $2^{-r}<\epsilon$. Take a residue $b\equiv0\bmod12$ giving $c_r$. We will force the first $r$ totient ratios on the upper side near $F_r(b+h)$, and those on the lower side near zero. Take $n$ in $[(.88-\epsilon)X,(.88-\epsilon/2)X]$, shortening the interval if necessary so that all the required times lie in the scan. Prescribe
$$
                   A+G\equiv b\pmod{\operatorname{lcm}(12,\prod_{p\le r}p)} .
$$
This is a consistent progression for $n$ divisible by four, with two-part of the modulus exactly four. The factor three is already accounted for since $3\mid G,J,b$.

Use the primes
$$
        (\ln m)^4<p\le\sqrt m,\qquad
                 p\nmid G+e\quad(-r\le e\le r).
$$
Their reciprocal sum tends to infinity by Mertens' estimate and the [gap lemma](paired-gap-primes.md). Partition them into $r$ groups each with reciprocal sum tending to infinity, for example by adding each successive prime to a group of smallest sum. At a prime in group $h$ impose $p\mid A+h$. This misses every upper slot $A+G+j$ for $1\le j\le r$. At every remaining prime $r<p\le\sqrt m$ choose a class avoiding all upper slots. There are fewer forbidden classes than residues. By the Chinese remainder theorem the resulting progression has modulus $\exp(O(\sqrt m))$ and still has two-part four. It contains $X^{1-o(1)}$ candidates.

Every lower ratio $\varphi(A+h)/(A+h)$ for $1\le h\le r$ is $o(1)$ by the forced reciprocal sums. For the upper terms the only additional loss beyond $F_r(b+h)$ comes from primes $p>\sqrt m$. If the progression has $Z$ candidates, the mean of the sum of their reciprocals at one upper slot is at most
$$
    \sum_{\sqrt m<p\le4X}\frac1p\left(\frac1p+\frac1Z\right)
                        \ll m^{-1/2}+m/Z=o(1).
$$
The coefficient three and the progression modulus are units at those primes. Thus for all but $o(Z)$ candidates the upper ratios equal $F_r(b+h)+o(1)$ simultaneously. The extra exclusions $D\nmid 3n+i$ cost $O((J+r)(1/D+1/Z))=o(1)$ in proportion, since the progression has two-part four. We retain $X^{1-o(1)}$ starts.

For them
$$
 \frac{T_r(n)}X
       \ge(2.64-3\epsilon)(C-2^{-r})-o(1)
$$
since $G=o(X)$. Using (5), each such start or its translate supplies the asserted lower bound up to $O(\epsilon)$. A given start is used at most twice. Taking $\epsilon$ arbitrarily small proves (1).

The same mechanism explains the remaining difficulty. If avoidance holds, the signed residue is forced to reproduce the boundary sum in (3). The construction in this section makes that boundary sum nearly extremal. It leaves open whether the actual residue ever departs from the particular value required at its own start.
