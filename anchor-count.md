# Nearly one column per shift for proportional cancellation

Let $M_v$ be distinct nonconstant integer-valued functions on a
common parameter set with a chosen point $o$. Put
$$
  N_v=M_v(o)\ge3,\qquad
  A_v=\gcd_\omega |M_v(\omega)-N_v|,\qquad
  a_n=\varphi(n)/2.
$$
Give the $k$ occupied columns signs $y_v=\pm1$. In the weighted sum
$$
               W=\sum_v y_v\sum_{j=1}^d2^{d-j}a_{N_v+j}
$$
group terms whose arguments $M_v+j$ are positive rational
multiples of each other **as functions**. A class is exceptional
if its contribution to $W$ at $o$ is nonzero.

**Theorem.** Suppose $\ln A_v\le Cd$ for each $v$ with $C$ fixed.
If the number $E$ of exceptional classes satisfies
$E\le d/(\ln\ln d)^2$, then for every fixed $B\ge1$,
$$
                    k\ge d-E-O_{B,C}(d/(\ln d)^B).           \tag{1}
$$
There is no bound on the width, the number of offsets at the same
slope or the sizes of the $N_v$. This strengthens the square root
support estimate of [the envelope argument](narrow.md#6-a-support-bound-at-arbitrary-width)
when the exceptional set is small. In particular it applies
to affine patterns of slopes at most $2^d$.

[Using the signs](two-per-shift.md) improves the lower bound to
$(2-o(1))d$ under the same assumptions.

This restricts a proposed use of multiplicativity. It does not
rule out cancellation between classes or impose (1) on solutions
at one numerical depth that use such cancellation.

## 1. One column per slope as an anchor

Assume $k\le d$. Define the primitive direction of a column by
$P_v=(M_v-N_v)/A_v$. Proportional shifted arguments have identical
primitive directions, since subtracting their values at $o$ and
taking gcds recovers their ratio. We may retain just one nonempty
direction, decreasing the number of columns and never increasing
the number of exceptional classes. Denote the remaining count
again by $k$. Thus $M_v=A_vP+N_v$ for one nonconstant $P$.

Let $r$ be the number of distinct slopes $A_v$, and $s_b$ the number
of columns with slope $b$. For each slope choose the column $v$ of
**least** $N_v$ as its anchor. Consider its $d$ terms one at a time.
They belong to distinct classes. At a given $j$ write
$$
        g=\gcd(A_v,N_v+j),\qquad T=(N_v+j)/g .
$$
The term of column $w$ at shift $j'$ is in this class exactly when
$$
        \frac{N_w+j'}{N_v+j}
           =\frac{A_w}{A_v}=\frac{h'}{h},\qquad (h,h')=1.   \tag{2}
$$
In particular $h\mid g$ and there is at most one $j'$ per column.
Every other term of the anchor's own slope has $j'<j$. The
contribution of that slope by itself is nonzero by binary
dominance.

We first check that
$$
                           r>(\ln d)^{100(B+1)}              \tag{3}
$$
eventually. If not, take an anchor of largest slope. Every
other slope gives $h>1$ in (2). Select one prime divisor of
each such $h$ and remove repetitions. For every $N_v+j$
avoiding these primes, the class is exceptional.

There are $\gg_B d/\ln\ln d$ such shifts. Indeed for the selected
prime set $\mathcal P$,
$\prod_{p\in\mathcal P}(1-1/p)\gg_B1/\ln\ln d$.
Apply [Mertens' estimate](carry-density.md#2-an-exponential-sum-over-primes)
through $(\ln d)^{200(B+1)}$, and the larger primes have negligible
reciprocal sum. Truncate inclusion-exclusion at the largest
odd integer $u\le\ln\ln d$ for a lower bound. The rounding cost
is at most $(1+|\mathcal P|)^{u+1}=d^{o(1)}$, and the omitted
main term as a proportion is at most
$(\sum_{p\in\mathcal P}1/p)^{u+1}/(u+1)!=o(1/\ln\ln d)$.
This follows since the reciprocal sum is $O_B(\ln\ln\ln d)$.
We have contradicted the exceptional class bound, proving (3).

## 2. A partner in the same class

For each anchor, as in [the gcd bound](narrow.md#1-the-common-divisors-and-the-remaining-prime-factors),
$$
                \prod_{j=1}^d \gcd(A_v,N_v+j)
                         \le A_v(d-1)! .
$$
Indeed each prime power dividing $A_v$ hits at most one more
shift than its exponent-count contribution in $(d-1)!$.
Thus all but $O_C(d/(\ln d)^B)$ of its shifts have
$g\le\exp((\ln d)^{B+1})$. Ignore the other shifts and exceptional
classes. This leaves at least $r(d-E-O_C(d/(\ln d)^B))$ anchor
terms which must cancel within their respective classes,
counted once for each anchor.

Put $L=\lceil10(\ln d)^{B+1}\rceil$. Each retained anchor term has
a partner of a **different** slope for which at least one of
the following holds
$$
      \max(h,h')>d,\qquad\text{or}\qquad |j-j'|\le L.         \tag{4}
$$
Suppose otherwise. Divide its class sum by
$2^{d-j}\varphi(T)/2$. Each term is now of the form
$$
       y_w\,2^{j-j'} b_w,\qquad
       b_w=\varphi((gh'/h)T)/\varphi(T)\in[1,gd]\cap\mathbb Z .
$$
The integrality and bound follow from the totient formula.
Terms with $j'>j+L$ total in magnitude at most
$kgd\,2^{-L}<1$, while all remaining terms are integers.
The latter sum cannot be zero. The anchor's coefficient $b_v$
is at most $g<2^L$. Terms of its own slope have the same $b_v$
and extra positive powers of two, and other remaining slopes
have at least $L$ extra powers. Hence the anchor has strictly
least 2-adic valuation. This proves (4).

## 3. Counting possible partners

For a given ordered pair of columns $v,w$ of different slopes,
the shift pairs in (2) lie in an arithmetic progression of
step $(h,h')$. When $\max(h,h')>d$ there can be only one.
Otherwise, if $|h'-h|>2L$, the gap condition in (4) also
permits at most one. These choices account for at most $rk$
anchor terms. We will show that the remaining ratios, with
$$
       1\le |h'-h|\le 2L,\qquad \max(h,h')\le d,             \tag{5}
$$
can account for at most $O_B(rd/(\ln d)^B)$ terms altogether.
This will prove (1) on comparing with the end of Section 2.

Two bounds are useful. For **one column** $w$ at most $2L+1$
shift pairs satisfy the gap condition by the nonzero step of
$j'-j$. For **all columns of its slope together** there are at
most $1+d/h$ possibilities for the anchor shift, since
$h\mid N_v+j$ regardless of the offset of $w$.

First remove the pairs of slopes with $h>r^2$. They account for
at most $r^2(1+d/r^2)\le2d$ anchor terms when this case occurs,
since then $r^2<d$. Call a partner slope heavy when
$s_b>k/r^{1/4}$. There are at most $r^{1/4}$ heavy slopes.
For each anchor their ratios with $h\ge r^{1/3}$ account for
at most $r^{1/4}(1+d/r^{1/3})$ shifts. For smaller $h$,
each heavy slope can have at most $O(Lr^{1/3})$ different
anchor slopes by (5), since the numerator has at most $4L$
choices per denominator. This affects at most $O(Lr^{7/12})$
anchors, charging them all $d$ shifts if needed.

It remains to treat light partner slopes with $h\le r^2$.
For each such slope $b$ let $D_b$ count the different anchor
slopes giving these ratios. Any two distinct anchors have
at most $L^2r^{o(1)}$ common partner slopes. Indeed write
the ratio of their two ratios as $a/c$ in lowest terms. If
there is any common partner, then $a,c\ll r^4$ and $a\ne c$.
For each common partner
$$
       \frac{1+u/h_1}{1+v/h_2}=\frac{a}{c},\qquad
                  1\le |u|,|v|\le 2L .
$$
Factoring after cross multiplication gives
$$
     ((c-a)h_1+cu)((c-a)h_2-av)=-acuv .
$$
For fixed $u,v$ there are $r^{o(1)}$ choices by the divisor
bound, and each determines the partner slope. Here the input
to the divisor bound is nonzero of size $r^{O(1)}$ by (3).
For completeness $\tau(n)\ll_\epsilon n^\epsilon$ follows
from $j+1\le2^j\le p^{\epsilon j}$ for large primes and a
constant factor for each of the finitely many smaller primes.

Counting pairs of anchors and then applying Cauchy–Schwarz gives
$$
  \sum_b D_b^2\ll L^2r^{2+o(1)},\qquad
  \sum_b s_b D_b
     \le\left(\sum_b s_b^2\sum_b D_b^2\right)^{1/2}
     \ll kLr^{1-1/8+o(1)},
$$
since $\sum_b s_b^2\le k^2/r^{1/4}$ on the light slopes.
The single-column bound gives at most
$O(k L^2 r^{1-1/8+o(1)})$ anchor terms here. By (3) and
$k\le d$ all the errors from (5) are $O_B(rd/(\ln d)^B)$
as required.

In particular if every class cancels, the loss in (1) is
smaller than any fixed negative power of $\ln d$ as a fraction
of the depth. The obstruction applies separately to each
nonempty primitive direction.
