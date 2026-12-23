# The exact lattice of short initial blocks

Keep the notation and range of [the backward shift theorem](backward.md).
At a fixed depth $K$ and precision $L$, we can describe not only
$F_0$ but all short initial blocks followed by exact zeros. In
particular we can locate the first gap length that allows an odd
current pairing, or allows a unit pairing with the desired binary
residue, up to the stated height loss. The answer uses only the
coefficients of the common polynomial $Q_B$.

## 1. A triangular lattice

Let $N=K^4$, $C\sqrt K\log K\le L\le 2K$, $h=K\log K/L$.
Outside $O(K\log K)$ starting points $K+3\le B\le N/3$ the
following holds **simultaneously** for all integers
$$
 0\le g\le c_0 L/\log K
$$
where $c_0$ is a sufficiently small absolute constant.
As before one may take a good $B$ satisfying
$B\le K\log_2 K+K\log_2\log K+O(K)$.
Write $Q=Q_B=\sum q_i x^i$ with zero coefficients outside its
degree range. Use only integer $y$ supported on $[B,N]$ with
$F_j(y)=0$ for $g<j\le K$, where
$F_j(y)=\sum_n y_n\varphi(n+j)/2$.

Put $f_j=F_j(y)$ for $0\le j\le g$ and reverse this block into
$T_f(x)=\sum_{j=0}^g f_j x^{g-j}$. The lattice condition is
$$
 \boxed{\quad T_f(x)\equiv Q(x)D(x)\pmod{x^{g+1}}
          \quad\text{for some }D\in\mathbb Z[x].\quad}
 \tag{1}
$$
Its index in $\mathbb Z^{g+1}$ is $|q_0|^{g+1}$, by triangularity.
There is an absolute $C_1$ such that

* Every vector of peak $\le \exp(L-C_1(h+(g+1)\log K))$ obeys (1).
* Every integer block obeying (1) with $\max |f_j|\le e^{L/6}$
  occurs at peak $\le4K^3 e^L$.

Choose $C$ large enough and $c_0$ small enough for these bounds.
The second assertion holds at every start. For $L=cK$ with $c>0$
fixed and $g$ bounded, the height loss is a polynomial factor.
For $g=o(K/\log K)$ at this precision the loss is $\exp(o(K))$.

**Sufficiency.** Take $D$ truncated through degree $g$. As
$M(Q)\le K^{O(1)}$ by [the moving interval estimate](backward.md#3-the-phases-on-a-moving-interval),
the coefficients of $1/Q$ through degree $g$ have size at most
$2^{\deg Q}(2M(Q))^g$. Indeed every root has modulus at least
$1/M(Q)$ and we can use the circle of radius $1/(2M(Q))$, as in
[the gap reduction](bounded-gap.md#4-reducing-gap-values-while-preserving-the-residue).
Thus $\|D\|_\infty\le e^{L/3}$ by the choice of $c_0$.
Apply [the exact target construction](bounded-gap.md#2-common-polynomial-and-exact-targets)
with $c_i=[x^{g-i}]D$ for $0\le i\le g$, all later $c_i$ zero.

## 2. Necessity at the same depth

At an earlier start $s$ take the phase $P,b$ with reduced
denominator $Q_s$ and numerator $U_s$ from
[equation (5)](backward.md#3-the-phases-on-a-moving-interval).
Write $d=\deg Q_s$, $H=B-s$, and assume $H\ge d$. Form
$$
 T=\sum_{i=0}^{g+H}F_{g-i}(y)x^i,\qquad
 Z=\sum_{i=g}^{g+H}x^i\sum_n y_n b_{n+g-i},\qquad
 A=(PT)\bmod x^g ,
$$
using the remainder of degree $<g$ (zero for $g=0$). For
$g\le i\le g+H$, the coefficient of $PT$ is
$\sum_{j=0}^K P_j F_{g-i+j}(y)$ by the future cancellations.
This identity need not hold at $i<g$, since it might require
shifts beyond $K$. Those first $g$ unknown coefficients are the
reason for introducing $A$.

Through degree $g+H$, the coefficients of $PT-Z-A$ are bounded
by $K^3 e^{-L}\|y\|_1$. Consequently
$$
 W=U_s T-Q_s Z\in\mathbb Z[x],\qquad
 |[x^i](W-Q_s A)|\le \delta=\exp(-C_2(h+(g+1)\log K))
 \quad(0\le i\le g+H)
 \tag{2}
$$
for any required absolute $C_2$ by taking $C_1$ large enough.
Here use (5) of the cited proof, $\|Q_s\|_1\le2^d M(Q_s)$ and
$\|T\|_\infty\ll K^4\|y\|_1$. Thus every coefficient of $W$
from $g+d$ through $g+H$ vanishes. Put $V=W\bmod x^{g+d}$.
We have $\|V-Q_s A\|_\infty\le\delta$ on the entire polynomial.

We claim $Q_s\mid V$. Otherwise cancel the primitive greatest
common divisor of $V,Q_s$, obtaining $V_1,R$ with $r=\deg R>0$
and $\deg V_1<g+r$. Put $J=V_1-RA$. If $J=0$, polynomial
division gives the claim. Otherwise
$$
 \|J\|_1\le 2^{g+r} M(J)
 \le 2^{g+r} M(V-Q_s A)
 \le 2^{g+r}\sqrt{g+d}\,\delta .
$$
Here the cancelled factor has Mahler measure at least one, and
Mahler measure is bounded by Euclidean coefficient norm.
Evaluating at the roots of $R$ gives
$$
 1\le|\operatorname{Res}(R,V_1)|
 \le M(R)^{g+r}\|J\|_1^r<1 ,
$$
since $\log M(R)\ll\log K$, $r\le d\ll h$, and
$(g+r)/r\le g+1$. This proves the claim by primitivity.

Now $W$ agrees with $V$ through $g+H$, and $V/Q_s$ is integral.
We have proved
$$
 U_s T/Q_s\text{ integral through }g+B-s.
 \tag{3}
$$
Use the [successive quotient argument](backward.md#5-paying-only-for-new-factors)
unchanged, with $g$ added to every truncation order and with $T$
taken at the earliest start. The only extra requirement is
$B-s_i\ge d_{s_i}$ at every change $s_i\le B$. Exclude the
intervals $[s_i,s_i+d_{s_i})$. Since the degrees increase strictly,
this costs $O(h^2)=O(K)$ more starts, independently of $g$.
At the remaining good starts $T/Q_B$ is integral through $g$,
which proves (1). The count at the smaller cutoff in (1) of the
backward shift theorem absorbs this extra $O(K)$ as well.

## 3. First gap allowing an odd pairing

The possible $f_0$ in the lattice (1) are precisely the multiples of
$$
 b_g=\gcd(q_0,\ldots,q_g)>0.
$$
Indeed $f_0=[x^g](QD)$ is a general combination of those coefficients.
Every such $f_0$ with $|f_0|\le e^{L/6}$ is attainable at the
upper height with $|f_i|\le q_0^2$ for $1\le i\le g$. Given any
combination, write $c_i=[x^{g-i}]D$. Changing $c$ by
$q_0 e_i-q_i e_0$ fixes $f_0$, changes $f_i$ by $q_0^2$, and
leaves the later $f_j$ unchanged, where $e_i$ is the $i$-th
coordinate vector. Work down from $g$ to 1, then use sufficiency.

Define
$$
 j_*=\min\{i:q_i\text{ odd}\},\qquad
 k_*=\min\{i:b_i=1\}.
$$
By primitivity both exist and $j_*\le k_*\le\deg Q$. Increase
$C$ if necessary so $\deg Q\ll h$ lies inside the permitted gap
range. At the heights in Section 1, the first gap allowing odd
$f_0$ is $j_*$, and the first allowing $f_0=1$ is $k_*$.
More precisely, smaller gaps are impossible at the lower height
and these and larger gaps work at the upper height. Modulo two the
whole lattice consists of the blocks whose final $\min(j_*,g+1)$
entries vanish, since $Q$ modulo two is $x^{j_*}$ times a unit.
Every such parity pattern has a small lift by taking binary
coefficients of $D$, since $\|Q\|_1\le\exp(O(h+\log K))$.

## 4. Which gap allows the high binary residue?

Put $v=v_2(Q(2))$, using $v=+\infty$ for zero. For $f_0=1$
also require
$$
 T_f(2)=\sum_{j=0}^g 2^{g-j} f_j
       \equiv 2^g\pmod{2^{g+1}}.
 \tag{4}
$$
At good starts, necessary at the lower height and sufficient at
the upper height is exactly
$$
 \boxed{\quad g\ge k_*,\qquad v\le g,\qquad
          (g>j_*\ \text{or}\ v=g).\quad}
 \tag{5}
$$
For the zero residue the corresponding test is
$g\ge k_*$ and $(g>j_*\ \text{or}\ v>g)$.

Indeed in (1) we need $[x^g](QD)=1$ and the residue is
$Q(2)D(2)$ modulo $2^{g+1}$. When $g\ge k_*$ the coefficient
condition has a solution. If $g=j_*$, it forces $D(0)$ odd so
$D(2)$ is odd as well. This proves both tests in that case.
If $g>j_*$, vary $D$ by integer multiples of
$$
 q_{j_*}-q_g x^{g-j_*}.
$$
This last polynomial always leaves $[x^g](QD)$ unchanged and has
odd value at two. Thus $D(2)$ can be given any residue modulo
$2^{g+1}$, proving the tests. To ensure small entries in the
chosen block, successively add multiples of
$2^{g+1}(q_0 e_i-q_i e_0)$ to $c$ as in Section 3. This preserves
the residue and gives $|f_i|\le 2^{g+1}q_0^2\le e^{L/6}$ at
the free positions. One can also use the smaller
[residue-preserving changes](bounded-gap.md#4-reducing-gap-values-while-preserving-the-residue)
to get $|f_i|\le2q_0^2$.

For example $Q=2-x$ gives $j_*=k_*=1$ and $v=+\infty$.
For $Q=2+x$ these first two numbers are unchanged but $v=2$,
so (4) first becomes possible at $g=2$. In general when $Q(2)\ne0$,
$v\le\log_2(3^{\deg Q} M(Q))=O(h+\log K)$. Thus only the
vanishing of $Q(2)$ could obstruct (4) throughout our gap range
for a sufficiently large initial constant $C$. The argument still
leaves precisely that possibility open.

## 5. All residues for an arbitrary current value

There is a direct formula even if one wants a particular residue,
beyond the two choices in Section 4. In the $D$-coordinates put
$$
 \alpha_i=q_{g-i},\qquad
 b=\gcd(\alpha_0,\ldots,\alpha_g)=b_g,\qquad
 w=\frac1b\gcd_{1\le i\le g}(\alpha_i-2^i \alpha_0)
$$
where the gcd of an empty list or of all zeros is zero.
Take any $m$ divisible by $b$, and any integral $D_0$ of degree at
most $g$ with $[x^g](QD_0)=m$. The possible values of $T_f(2)$
in (1) modulo $2^{g+1}$ with $f_0=m$ form the single class
$$
 Q(2)D_0(2)\pmod{\gcd(2^{g+1},Q(2)w)}.
$$
Indeed the image of the map $D\mapsto([x^g](QD),D(2))$ is generated
by $(\alpha_i,2^i)$ for $0\le i\le g$. Subtracting multiples of $(\alpha_0,1)$
shows that its index is $bw$ when $w>0$. Projection onto the first
coordinate gives $b\mathbb Z$, so the subgroup on the vertical
axis is generated by $(0,w)$. When $w=0$ the image is generated by
$(\alpha_0,1)$ and its intersection with that axis is zero. This proves
the formula. As in Section 4, for $|m|\le e^{L/6}$ each allowed
residue has a small representative block, hence an actual vector
at the upper height of Section 1.
