# Excluding the other two-semiprime layouts at gap two

The conclusion of [quadratic rigidity](quadratic-rigidity.md)
holds when the two semiprime slots may be **any two** of the four
positions, allowing prime squares as well.
In particular the unique nonzero residual in this larger class
is $48$.

## 1. A general square test

Use the same hypotheses except for the choice of slots.
Write $A,B,C,D$ for the fixed multipliers at offsets
$0,1,-2,-1$, with weights $2,1,-2,-1$. The two split slots
have products of two distinct nonconstant affine polynomials
with positive slopes as cofactors. Each remaining cofactor is
quadratic. Assume the multiplicative prime formulas give identical
nonzero residual polynomials, and at some integral parameter the
six prime candidates are integers coprime to six. Section 3 then
allows repetitions within a split slot.

The quadratic coefficient test is unchanged, so
$$
   A=2^a,\quad B=3^b,\quad C=2^c3^d,\quad D=1,
   \qquad \min(a,c)=\min(b,d)=1
$$
with positive exponents. In the same order put
$$
       (J_A,J_B,J_C,J_D)=(A,2B/3,2C/3,1).
$$
These are the absolute weights times the totients of the multipliers.
On replacing each prime-cofactor totient expression by its
Euler-density main term, the signed sum becomes
$$
  2f(A)n+f(B)(n+1)-2f(C)(n-2)-f(D)(n-1)=3,
  \qquad f(m)=\varphi(m)/m.
$$
The corrections to be subtracted, before the weight signs,
are $J$ on unsplit slots and $J(p+q-1)$ for a split cofactor
$pq$. The two split slots must have opposite signs, since their
affine corrections have positive slopes and must cancel.

Write $i,j$ for the positive and negative split offsets and
$m_i,m_j$ for their multipliers. Let $J_i,J_j$ denote the
corresponding entries of the preceding list. With
$n+i=m_i pq$, $n+j=m_j rs$ put
$$
 T=3-\sum_{l\ne i,j}\operatorname{sgn}(w_l)J_l,\qquad
 x=J_i/J_j,\quad y=m_i/m_j,\quad z=(j-i)/m_j .
$$
Here $w_l$ is the weight at offset $l$. We need
$$
    J_i(p+q-1)-J_j(r+s-1)=T,\qquad
    r+s=x(p+q)+e,\quad rs=ypq+z,\quad e=1-x-T/J_j.
$$
Consequently
$$
                      V=e^2+4(x^2-y)z/y                         \tag{1}
$$
must be a rational square. Indeed use $p$ as affine coordinate
and write $q=hp+k$, $r=up+v$, $s=Up+V_0$. Then
$$
   u+U=x(1+h),\quad uU=yh,\quad
   uV_0+Uv=yk,\quad vV_0=z.
$$
The two rationals $v(1-xU/y)$ and $V_0(1-xu/y)$ have sum $e$
and product $z(1-x^2/y)$. Their squared difference gives (1).

## 2. The three exclusions

**$B,D$ split.** Here $T=3-A+2C/3$ is odd and $e$ is even.
Equation (1) becomes
$$
                        V=e^2+8-32\cdot3^{b-2}.
$$
If $b=1$ its reduced denominator is three. Otherwise $V/4$ is
an integer congruent to $2$ or $3$ modulo four. Neither case
permits a rational square.

**$B,C$ split.** Now $T=4-A$ and
$$
                C^2V=(C-B-6+3A/2)^2-12(B-C).
$$
If $4\mid A$ this is $5\bmod8$, impossible. If $A=2$ the
unsplit slots $A,D$ give residual $2\varphi(n)-\varphi(n-1)=2-A=0$
under the prime formulas.

**$A,C$ split.** Here $T=4-2B/3\equiv2\bmod4$ and $4\mid J_C$.
Evaluating the correction identity at the compatible parameter
forces $A=2$, because $p+q-1$ is odd. Thus $4\mid C$ and
$C\ge12$. Equation (1) gives
$$
    C^2V=(C+B-9)^2-36+8C=(C+B-5)^2-4(2B-5).
$$
If this is a square, its nonnegative square root $m$ is an
even integer. Put $N=C+B-5$. The positive integers
$(N-m)/2,(N+m)/2$ have product $2B-5$ and sum $N$.
If both are at least three, the sum is at most
$3+(2B-5)/3$, smaller than $N$ since $C\ge12$.
Otherwise the smaller odd factor is one, giving
$C+B-5=2B-4$, or $C=B+1$. This contradicts $3\mid B,C$.

The only remaining layout is $A,D$ split. The earlier rigidity
theorem therefore applies.

## 3. Repeated affine factors

Suppose one cofactor is a square $p^2$. The correction in
Section 1 becomes $Jp$ since $\varphi(p^2)=p^2-p$. It still
has positive slope, so the other split must be on the opposite
side. If $n+i=m_i p^2$, then the other split,
$n+j=m_i p^2+j-i$, has rational roots as a polynomial in $p$.
Thus $j<i$ and $m_i(i-j)$ is a square. The second split cannot
be another square since these two roots are distinct. The
slot $i$ therefore has positive weight, so it is $A$ or $B$.

If $B$ is the square slot, the distance to $D$ is two and twice
a power of three is never square. Thus the other split is $C$.
At the compatible parameter both $n-2,n+1$ have a factor three
and a cofactor whose prime formula contributes another factor
two to the totient. This last assertion uses only that the
candidate values are odd. Hence their predicted totients are
multiples of four. Since $n-1$ uses the prime formula, (2) in
[the main note](quadratic-rigidity.md) forces $4\mid n-2$.
Thus $A=2$ and the residual is identically zero.

If $A$ is the square slot, then $2^a p^2=n=2\bmod3$ forces $a$
odd. The distance one to $D$ is impossible, so again $C$
is the second split. The same divisibility by four at $n+1,n-2$
gives $A=2$. Now $n=2p^2$, and the two affine factors at $n-2$
are $r=u(p-1)$ and $s=w(p+1)$ in some order, where $u,w>0$
and $uw=2/C$. The residuals become
$$
  2-2p=\frac23\big(B+C-3-C(r+s)\big).
$$
Comparing slopes gives $C(u+w)=3$. But $C\ge6$ and
$C(u+w)\ge2\sqrt{2C}>3$. This excludes all squares in
nonzero-residual identities.
