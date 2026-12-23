# Small coefficients with a gap of logarithmic length

Write $a_n=\varphi(n)/2$ for $n\ge3$, and put

$$
 F_j(y)=\sum_{n\ge B}y_n a_{n+j},\qquad B=K+3,
$$

for finitely supported integers $y_n$. We want $F_0(y)$ odd, $F_1(y)=\cdots=F_K(y)=0$, and $\sum_n(n+K+2)|y_n|=o(2^K)$ along an unbounded sequence. See [the binary criterion](interpolation.md).

**Partial result.** For any fixed $\epsilon>0$, set $g=\lceil(1+\epsilon)\log_2 K\rceil$. There are integers $y_n$ supported between $B$ and $O(K)$ with

$$
 F_0(y)\text{ odd},\qquad
 F_{g+1}(y)=\cdots=F_{g+K}(y)=0,\qquad
 \sum_n (n+K+g+2)|y_n|\le 2^{(1/(1+\epsilon)+o(1))K}.
$$

This is the desired size with $g$ intervening shifts left free. One can even use $g=\lceil\log_2 K\rceil+C$ for a sufficiently large absolute integer $C$ and achieve cost $2^{K-\Omega(K/\log K)}$. For $g=K$ the maximum coefficient is $O(K^2)$. The proof uses exact integer cancellations and an elementary counting argument that retains information modulo two.

## 1. Counting parity conditions by coefficient size

Let $A$ be an integer $k\times m$ matrix of rank $k$, $L=\ker(A)\cap\mathbb Z^m$, and $d=m-k$. Reduction of $L$ modulo two has dimension $d$ since $L$ is saturated. Indeed $\mathbb Z^m/L\simeq A\mathbb Z^m$ is free, so a basis of $L$ extends to an integer basis of $\mathbb Z^m$. For $t\ge1$ let

$$
 V_t=\operatorname{span}_{\mathbb F_2}
 \{y\bmod 2:y\in L,\ \|y\|_\infty<2^t\},\qquad
 h_t=d-\dim V_t .
$$

Thus $h_t$ counts independent parity tests on $L$ that vanish on every vector of height less than $2^t$. Write $A_J$ for the square submatrix with columns indexed by $J$ and $D(A)=\sum_{|J|=k}|\det A_J|$. Then

$$
 \boxed{\displaystyle \sum_{t\ge1} h_t\le\log_2 D(A).} \tag{1}
$$

**Proof.** Fix $T\ge1$ and consider the integer box $0\le x_i<2^T$. A fiber of $x\mapsto Ax$ meets at most $2^{d-h_T}$ parity classes, since all differences in the fiber are in the defining set of $V_T$. Inside each such class, subtract its common binary digit vector and divide by two. This gives a subset of a single fiber on the box of side $2^{T-1}$. Iterating bounds the size of the original fiber by $2^{Td-\sum_{t=1}^T h_t}$. Consequently the number of distinct images is at least

$$
 2^{Tk+\sum_{t=1}^T h_t}.
$$

All images are integer points in $2^T Z$ for $Z=A[0,1]^m$. Their number is at most $2^{Tk}(\operatorname{vol}_k Z+o(1))$ as $T\to\infty$ with $A$ fixed, by Riemann sums for the polytope $Z$.

For completeness, the volume of this sum of line segments is $D(A)$. Adding the segment $[0,v]$, $v\ne0$, increases the volume by $\|v\|_2$ times the volume of the previous body's orthogonal projection onto $v^\perp$, by integrating along parallel lines. The projection is the sum of the projected segments. Induction on the number of segments and the dimension gives exactly the sum of the absolute determinants involving the new column $v$ as the increment. Zero columns change neither side and the one-dimensional formula is the sum of lengths. This proves (1) by taking $T\to\infty$.

Since $h_t$ is nonincreasing, $h_t\le(\log_2 D(A))/t$. More generally, for independent parity tests on $L$, the sum of the floors of the base-two logarithms of the **minimum** witnessing heights is at most $\log_2 D(A)$. At each level $t$ the tests whose minimum is at least $2^t$ lie in the annihilator of $V_t$.

## 2. Translating the test while keeping one fixed matrix

Take any $0\le g\le K$ and let $R=32(K+2g+1)$ be the [linear interpolation endpoint](interpolation.md#5-linear-support-and-uniform-cost) for $B$ and length $K+2g+1$. On columns $B\le n\le R$, take as $A$ the $k=K+g$ future rows at shifts $g+1,\ldots,K+2g$. The $g+1$ tests

$$
 F_0,F_1,\ldots,F_g\pmod 2
$$

are independent on $L$. In fact the augmented matrix maps onto $\mathbb Z^{K+2g+1}$, so every assignment of these $g+1$ values can be made while the future rows vanish exactly.

By (1) some test $F_i$ has a witness $z$ of height less than $2D(A)^{1/(g+1)}$. Shift its indices forward by $i$, setting $y_{n+i}=z_n$ on the columns and zero elsewhere. Then $F_0(y)=F_i(z)$ is odd. For $g+1\le j\le g+K$ the index $i+j$ is in the rows of $A$, so $F_j(y)=0$.

By the [determinant bound](determinants.md), each maximal minor is at most $(C_0 K)^{K+g}$. There are at most $2^R=2^{O(K)}$ minors. For an absolute constant $C_1$ this gives
$$
 \log_2\|y\|_\infty\le 1+\frac{K+g}{g+1}(\log_2 K+C_1). \tag{2}
$$
The weighted cost loses a factor $O(K^2)$. For $g=\lceil\log_2 K\rceil+C$ take $C>C_1+2$ to get the claimed saving. For $g=K$ the height is $O(K^2)$. In particular the sum of (1) over heights can leave at most $(1/c+o(1))\log_2 K$ independent hard parity tests at height $2^{cK}$ when $g=o(K)$ and $c>0$ is fixed.

**Height one with a variable gap.** If the location of the cancelled block can vary, a different tradeoff works. Fix $G\ge K$ and use just $K$ exact rows $F_{G+1},\ldots,F_{G+K}$ on $B\le n\le 32(G+K+1)$. The preceding $G+1$ tests are independent as before. By (1) at most
$$
 K\log_2 K+2K\log_2(1+G/K)+O(K)
$$
of them vanish on every vector with entries $-1,0,1$. Indeed the row volume is at most $(C (K+G)^{3/2}/\sqrt K)^K$ and Cauchy–Schwarz bounds $D(A)$ by that volume times the square root of the number of minors, at most $(C'(1+G/K))^{K/2}$ for the square-root factor. Every remaining test $F_i$ supplies a height-one witness with gap $g=G-i$ by translating indices by $i$. In particular for $G=\lceil(1+\epsilon)K\log_2 K\rceil$ a positive proportion of all gaps in $[0,G]$ work, with weighted cost $O_\epsilon(K^2\log^2 K)$. This gives no guarantee for any particular gap.

**Extension to a block of parities.** One may prescribe all parities $F_0,\ldots,F_{w-1}$ for $1\le w\le K$, leave a gap of $g$ shifts, and require exact cancellations at $w+g,\ldots,w+g+K-1$. Replace the rows of $A$ by $w+g,\ldots,w+K+2g-1$, and apply interpolation at length $w+K+2g$. For every nonzero test $\sum_{j<w}c_j F_j$ over $\mathbb F_2$, its translates by $0,\ldots,g$ are independent on $L$. This follows from the independent earlier rows and the distinct leading degrees of the translates of the nonzero polynomial $\sum c_j x^j$. As above, some short shifted vector realizes a nonzero value of this test. Hence all the short parity patterns together span $\mathbb F_2^w$. Adding at most $w$ of the witnesses realizes any prescribed vector with at most a factor $w$ loss in (2)'s height bound.

## 3. Why this stops short of irrationality

With a gap, rationality of $S$ and a small enough cost would force

$$
 2^g F_0(y)+2^{g-1} F_1(y)+\cdots+F_g(y)
 \equiv0\pmod{2^{g+1}}. \tag{3}
$$

Indeed let $q$ be the odd part of a hypothetical reduced denominator. For large $K$, $qT_n$ is an integer congruent to $-2qa_n$ modulo four, where $T_n=\sum_{j\ge1}\varphi(n+j)2^{-j}$. The cancellations give

$$
 q\sum_n y_n T_n
 = 2q\sum_{j=1}^g 2^{-j} F_j(y) + q2^{-g-K}\sum_n y_n T_{n+g+K}.
$$

Multiplying by $2^g$ makes the remainder an integer of absolute value below one for our logarithmic gap, hence zero. Reducing the remaining equation modulo $2^{g+2}$ gives (3).

Odd $F_0$ alone does not contradict (3) when $g>0$. For example $F_0=1,F_1=-2$ and all subsequent entries zero satisfy it. Moreover translating the weighted test by one place, while the next row is zero, multiplies its value by two modulo $2^{g+1}$. Its translations therefore fail to give the independent tests used in Section 2. A useful next target is to exclude this particular congruence for one short gap witness, or to control the single adjacent parity test directly.

## 4. One free shift for a weighted future sum

The [scalar kernel criterion](https://erdosproblems.ai/wiki/research/leads/totient_binary_series/integer_interpolation/two_depth_carries) only needs one weighted cancellation in place of $K$ separate equations. For this version, the same counting argument leaves **one** free shift. In fact one may keep a growing initial block of exact zeros immediately after that shift.

Fix $0<\eta<1$ and set $l=\lfloor\eta K/\log_2 K\rfloor$. For all large $K$ we can achieve

$$
\begin{aligned}
 F_0(y)&\text{ odd},\\
 F_2(y)&=\cdots=F_{l+1}(y)=0,\\
 W(y)&=\sum_{j=2}^{K+1}2^{K+1-j}F_j(y)=0,\\
 \sum_n(n+K+3)|y_n|&\le 2^{((1+\eta)/2+o(1))K}.
\end{aligned}
$$

For $l=0$ the same argument gives $2^{K/2}K^{O(1)}$ cost. In both cases the support starts at $B$ and ends at $K^{1+o(1)}$.

**Proof.** Take $R$ as in the interpolation theorem at length $K+3$. Use the matrix with rows $F_2,\ldots,F_{l+2}$, $F_{K+2}$ and $W$. They have full rank since $l+2<K+1$, and $F_0,F_1$ are independent parity tests on the kernel by the same interpolation theorem.

For $l>0$ expand each maximal minor along $W$. Entries in that row are at most $2^K K^{1+o(1)}$. The remaining minors have size $l+2=K^{1+o(1)}$ and the determinant estimate bounds them by $K^{(1+o(1))(l+2)}$. There are only $2^{o(K)}$ maximal minors by the binomial bound. Hence $D(A)\le 2^{(1+\eta+o(1))K}$. For $l=0$ the two ordinary rows cost only a polynomial factor, including the count of minors.

By (1), at least one of $F_0,F_1$ has an odd witness $z$ of height below $2\sqrt{D(A)}$ in this kernel. If $F_0(z)$ is odd, take $y=z$. Otherwise shift the indices of $z$ forward by one. The exact zeros persist in the required range, and the shifted weighted sum is

$$
 W(y)=2W(z)-2^K F_2(z)+F_{K+2}(z)=0.
$$

The passage from height to weighted cost loses only a polynomial factor, as required.

**Remaining residue.** The argument for (3) only uses the weighted cancellation, so it applies with $g=1$. For a rational $S$, every such witness at all large depths must satisfy

$$
 F_1(y)\equiv 2\pmod4 .
$$

It would suffice to produce witnesses violating this residue for unbounded $K$. Counting $F_0,F_1$ as two independent parity tests does not settle that step. In particular the failure of the desired residue can persist as a single linear relation modulo four, $2F_0+F_1\equiv0$.

## 5. A cheaper construction and a warning about the weighted version

For the **weighted** result of Section 4 there is a simpler construction with even smaller coefficients. It explains why success with a one-place gap should be interpreted cautiously. Put $l=\lfloor\eta K/\log_2 K\rfloor$ as above, or take $l=0$. Then one can replace the cost bound by $2^{(\eta+o(1))K}$ for fixed $0<\eta<1$, or by $K^{O(1)}$ for $l=0$. One may also require the binary moment $Y(2)=\sum_n 2^ny_n$ to be nonzero.

To see this, use the same interval $[B,R]$ and the ordinary rows

$$
 F_2,\ldots,F_{l+2}, F_{K+2}.
$$

By interpolation these rows together with $F_1$ have full rank modulo two. Choose an odd maximal minor of that augmented matrix and let $u$ be the cofactors along its $F_1$ row, extended by zero. Then $F_1(u)$ is odd and all the displayed rows vanish. The cofactor bound used in Section 4 gives $\|u\|_\infty\le2^{(\eta+o(1))K}$, polynomial for $l=0$.

Let $Du$ denote the forward translation of the **indices** by one, so $F_j(Du)=F_{j+1}(u)$. Define $v=Du-2u$. Then

$$
 F_0(v)=F_1(u)-2F_0(u)\text{ is odd},\qquad
 F_1(v)=-2F_1(u)\equiv2\pmod4.
$$

The required initial zeros $F_2(v),\ldots,F_{l+1}(v)$ hold. Telescoping gives $W(v)=F_{K+2}(u)-2^K F_2(u)=0$. In polynomial notation $V(x)=(x-2)U(x)$, so $V(2)=0$. This particular witness always gives the residue consistent with rationality.

To obtain a nonzero binary moment, use the first $4K$ available columns. The $2^{4K}$ binary input vectors give at most

$$
 2^{K+O(\log K)}(O(K^2))^l=2^{(1+2\eta+o(1))K}
$$

distinct tuples $(W,F_2,\ldots,F_{l+1})$ for fixed $\eta$ (and $2^{K+O(\log K)}$ if $l=0$). Indeed each ordinary coordinate is bounded by $O(K^2)$ and $|W|\ll K^2 2^K$. Subtract two inputs with the same tuple to get a nonzero ternary vector $z$ satisfying all the weighted and initial cancellations. Its binary moment is nonzero by uniqueness of finite binary expansions. Take $y=z$ if $F_0(z)$ is odd, and $y=z+v$ otherwise. This proves the stronger cost bound with $Y(2)\ne0$.

The correction never changes $2F_0+F_1$ modulo four. Thus the useful target in a collision search is a difference $z$ with $2F_0(z)+F_1(z)\not\equiv0\pmod4$. Merely correcting parity, or insisting on a nonzero binary moment, does not guarantee that. For the original system of $K$ separate cancellations the same shortcut would require $F_2(u),\ldots,F_{K+2}(u)$ all to vanish with $F_1(u)$ odd, recreating the starting problem at a higher depth.

## 6. Why shifting alone does not amplify the adjacent test

Here is an algebraic limitation of the proof in Section 2. Work formally over $\mathbb F_2$ with polynomials $v_i$ encoding arbitrary linear combinations of shifts. Suppose $v_1,\ldots,v_r$ are independent modulo the span of $x^jv_i$ for $1\le j\le K$. Then all $(K+1)r$ polynomials $x^jv_i$ for $0\le j\le K$ are independent. In a purported dependence, divide out the smallest occurring power $x^j$. The remaining nontrivial combination at power zero lies in the future span, a contradiction.

This conclusion transfers to finite rows whenever evaluation of all involved shifts is injective over $\mathbb F_2$, for instance on the interval supplied by interpolation for their whole range. Thus an attempt to get $r$ independent adjacent tests by changing only the combinations of shifts also requires $Kr$ independent future rows. The compression of Section 2 genuinely uses the gap.
