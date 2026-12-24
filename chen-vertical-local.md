# A local test across a division by three

In the [vertical cycle](chen-vertical-cycle.md), a witness to
irrationality can use **one early link on two adjacent rows**.
It needs a short interval on each side of the link in each row.
The four central half-totients are omitted, and no multiple of
three is read on the upper row. The test concerns the actual
translated tails. It does not evaluate the large cycle integers.

Two early links with close gaps also shorten the range of possible
translations. They can belong to one cycle, or one can allow
different cycles for a shorter search. We do not prove success
at unbounded scales.

## 1. Setup and test

Use the [common scales of the vertical cycle](chen-vertical-cycle.md#4-a-common-range-for-the-comparisons).
Thus for a large integer $Y$,
$$
 H=2\lceil Y\exp(-c_0\ln Y/\ln\ln Y)\rceil,\quad
 b=\lceil 2.5Y\rceil,\quad X=3^jY,\quad i=A-j\ge1 .
$$
Here $j,A$ can be any of the allowed choices there. Row $i$ has
scale $Y$ and row $i-1$ has scale $Y/3$. For an early link, write
$g>0$ for the center gap on the lower row. At the original
depths the lower centers belong to $[b/3,(b+H)/3]$, and the upper
centers are exactly their triples. In particular $g\le H/3$.
By the factorial tag, every fixed integer divides all $g$ eventually.
In particular $3\mid g$.

Put $a_m=\varphi(m)/2$ and
$$
 T_z=\sum_{l\ge0}2^{-1-l}a_{z+l},\qquad
 U_g(z)=T_{z+g}-T_z,\qquad S=\sum_{m\ge1}2^{-m}\varphi(m).
$$
Fix a stride $D$ divisible by three with $3\le D\le\log_2 Y$.
One can simply take $D=3$. Set
$$
     L=\lceil\log_2 Y\rceil+4D+12,\qquad
     \epsilon_D=2^{-4D-5}.
$$
Choose **any** common hole offset $0\le k<L$, for example
$k=\lfloor L/2\rfloor$. At a multiple $N$ of three specified
below, form
$$
       G_g(N)=U_{3g}(3N-k)-3U_g(N-k).                         \tag{1}
$$
Use the first $L$ terms of each tail, with the omissions in
Section 2, to obtain $\widehat G_g(N)$. A hit means
$$
                      \|\widehat G_g(N)\|>\epsilon_D,           \tag{2}
$$
where the norm denotes distance to the nearest integer. For
$D=3$ the threshold is the constant $2^{-17}$. Each row uses
unit signs on the same two physical positions as its original
drop and keeps the odd current pairing. The factor three
compares the two observations.

There are three versions, with an absolute $\eta>0$ sufficiently
small. The length parameter $R$ is as follows.

* **One link.** Take any early link with $g>2L$ and put $R=H$.
* **One cycle.** In one record of the vertical construction
  select two paths with early gaps $2L<g_1<g_2$ and
  $\Delta=g_2-g_1\le R=\lceil Y^{1-\eta}\rceil$.
  They give a single four-link cycle.
* **Two cycles allowed.** Take two such early links, allowing
  different records, with $\Delta\le R=\lceil Y^{1/2-\eta}\rceil$.

Section 3 provides the choices, even with $g_1\equiv g_2\bmod D$.
All choices are made before the translated tests. Put
$$
     B_0=\lceil(b+2H)/3\rceil,\qquad
     M_0=D\lceil B_0/D\rceil,\qquad
     M=M_0+tD,\quad 0\le t\le\lceil 8R/D\rceil+1 .
$$
In the one-link version use (2) at $N=M$. For two links test
$$
            (g,N)=(g_2,M),\qquad (g_1,M+\Delta).              \tag{3}
$$
One hit on either link suffices. In (3) the larger centers
coincide. In the one-cycle version this is also the same physical
position, so the depths of the two tests agree within each row.

**Criterion.** If $S$ is irrational, in each version there are
unbounded $Y$ such that at every integer scale from $Y$ through
$Y+R_Y$, using that scale's parameters, **every** allowed choice
of the links, $j,A,D,k$ gives a hit somewhere in the indicated
scan. Conversely even one hit at each of unbounded scales implies
irrationality. The runs for the different versions may differ.

This is a cost per witness. The scan still allows $O(1+R/D)$
translations and the construction of the original links is
separate.

## 2. Entries needed and the missing centers

The lower row at one endpoint uses indices $N-k+l$ and the
upper row uses $3N-k+l$, $0\le l<L$. At $l=k$ the contributions
cancel because $a_{3N}=3a_N$ for $3\mid N$. This holds also at
$N+g$. No value at any of these four centers is required.
For every other multiple of three on the upper row use
$$
      a_{3N-k+l}=(2+\mathbf1_{3\mid m})a_m,\qquad
                       m=N+(l-k)/3 .
$$
This lower argument is already in the observed interval, off its
hole. The same formula works at the other endpoint. Within each
row the two intervals are disjoint since $g>2L$, and the different
rows are separated by order $Y$. Thus even the substitutions never
read an omitted center. No multiple of either $N$ or $N+g$ is
read in this comparison. The only possible multipliers in the
two rows are one and three, respectively. This omission is per
comparison. A different translation can read the earlier holes.

This uses at most $(10/3)L+O(1)$ half-totients, with no run longer
than $\lceil L/2\rceil$ at the middle choice of $k$. For each
individual hit the two central arguments on the lower row can
be required divisible by $3^s$ by taking $D=3^s$ with $D$ dividing
the factorial tag. This includes any $s$ up to
$\lfloor\sqrt{\ln\ln Y}/10\rfloor$ for large $Y$. The two upper
centers then have one more factor of three.

For each row adjust the original depth by the translation of
the smaller center. The two shifts from the original depths
are $O(H)=o(Y)$, with positive room by the definition of $B_0$.
Thus the [original position bounds](chen-vertical-cycle.md#2-keeping-the-same-four-links)
give legality with the same signs. The translated tests do not
assert new drops. Every tail starts below $3Y$ for large $Y$,
so its truncation error is at most $2Y2^{-L}$ by $a_m\le m/2$.
Consequently
$$
                |\widehat G_g(N)-G_g(N)|\le2^{-4D-8}.         \tag{4}
$$

## 3. Close gaps

Recall the [count of positions and records](chen-vertical-cycle.md#2-keeping-the-same-four-links).
Before choosing a record one can use disjoint early and late
gap lists of size $\gg X^{1/2+\delta}$ each with $\delta>0$
fixed. Trim to that order of magnitude. A record fixes the
two common physical endpoints in every row. Its different
paths have distinct early gaps and distinct late gaps.
In particular some record has $\gg X^{2\delta-o(1)}$ paths.
Since $X=Y^{1+o(1)}$, this more than suffices for the first
two choices.

In detail, in any list of $m$ distinct lower gaps in $[1,H/3]$,
remove those $\le 2L$, leaving at least $m-2L$. Some residue
class modulo $D$ contains at least $(m-2L)/D$ of the remainder.
Two consecutive gaps in this class have distance
$O(HD/m)$ when $m\gg Y^\delta$. For the one-cycle choice use
this argument inside the record just found. Taking $\eta<\delta/2$
suffices.

For the shorter search, most early gaps can be retained even
with the requirement that each comes from a record with many
paths. In fact each early gap contributes at least
$$
                 c X^{1/2+\delta}\prod_{l=0}^{A}
                               \frac{c'X_l}{\ln X}
$$
inputs to records, on varying the late gap and the prime choices.
The total number of inputs to records of size below $X^\delta$
is at most
$$
                    O(X^{1+\delta})\prod_{l=0}^{A}O(X_l).
$$
Dividing the latter bound by the former shows that only
$X^{1/2+o(1)}$ early gaps can fail to occur in a record of
size at least $X^\delta$. Here $(A+1)\ln\ln X=o(\ln X)$.
Dividing the initial gaps by the common scale factor to reach
the lower row preserves distinctness. Apply the residue-class
argument with $m\gg X^{1/2+\delta}$ and choose one such record
for each selected gap. Any other path in its record completes
the cycle. The measurements on different records need not have
the same depths.

## 4. From local comparisons to a rational approximation

Write $\theta=S-3/4$. Since $T_z\equiv 2^{z-2}\theta\bmod1$,
rationality makes every $U_g(z)$ in these comparisons an integer
eventually. Indeed the order of two modulo the odd denominator
part divides the factorial tag, and $z$ tends to infinity. This
also applies to $U_{3g}$ and proves the converse by (4).

Suppose no hit occurs. In the one-link version put $d=g$,
and in either two-link version put $d=\Delta$. The cancellation
at the common larger center in (3) gives the exact identity
$$
                 G_{g_2}(M)-G_{g_1}(M+\Delta)=G_\Delta(M).
$$
Thus in every case $1\le d\le R$ and on the whole scan
$$
               \|G_d(M)\|\le 2^{-4D-3}.                       \tag{5}
$$
For the two phases in (1) the increments of the starts from
$M$ to $M+D$ are $3D$ and $D$. Therefore
$$
 G_d(M+D)-2^{3D}G_d(M)
         \equiv 3(2^{3D}-2^D)U_d(M-k)\pmod1 .
$$
Set $J=3(2^{3D}-2^D)$. At every sampled $M$ except the last,
the centered representative $z_M$ of $J U_d(M-k)$ has
$$
        |z_M|\le (1+2^{3D})2^{-4D-3}<2^{-D-2}.
$$
Where both are defined, $z_{M+D}=2^D z_M$ exactly, since
both sides lie strictly between $-1/2$ and $1/2$. The number
of iterations gives
$$
                         |z_{M_0}|\le2^{-8R}.
$$

For a common exponent independent of the choices, take
$L_*=\lceil6\log_2 Y\rceil+12$ and $a_Y=B_0-2-L_*$. Then
$$
   \|m_Y2^{a_Y}\theta\|\le2^{-8R},\qquad
   m_Y=J(2^d-1)2^{M_0-B_0+L_*-k}\in[1,2^{2R}]\cap\mathbb Z .  \tag{6}
$$
Indeed $k<L\le L_*$ and the extra bit cost beyond $d$
is $O(\log Y)=o(R)$. There is no cost from the larger gaps
in (3).

If every sufficiently late run in the criterion contains a
failure, consecutive failing scales $Y<Y'$ satisfy
$Y'\le Y+1+R_{Y+1}$. In each version $R_{Y'}\sim R_Y$, and
$|a_{Y'}-a_Y|\le 2R_Y$ eventually. To see the latter, the
unrounded function defining $H$ has derivative $o(1)$ and
$b$ advances at rate $2.5$ up to bounded rounding errors.
The rationals with denominators $m_Y2^{a_Y}$ and
$m_{Y'}2^{a_{Y'}}$ obtained in (6) must agree. Indeed the
sum of their error bounds multiplied by
$m_Ym_{Y'}2^{\max(a_Y,a_{Y'})}$ is at most
$$
             2^{2R_{Y'}+2R_Y-8R_Y}
                   +2^{2R_Y+2R_Y-8R_{Y'}}=o(1).
$$
If different, the rationals would be separated by at least the
reciprocal of this multiplier. Their eventual common value
is $\theta$, giving rationality. This proves the criterion.

## 5. Omitting an entire block with more rows

With $r+1$ consecutive rows we can omit **$r$ consecutive
arguments at each lower endpoint, together with every dilated
copy on the other rows**. No multiple of any of these lower
arguments is queried. We give the one-link version. Each
measurement still uses only $O(\log Z)$ entries per row.
The threshold is constant for each fixed $r$, and we allow
$r$ to grow.

Here index the scales by the **lowest** row $Z$, so that
changing $r$ does not move the base of the approximation.
Write $b_Z,H_Z$ as in Section 1. Allow
$$
 r\ge1,\quad E=3^r,\quad rE\le\log_2 Z,\quad
 X=3^j E Z,\quad j\ge0,\quad
 j+r\le A\le\tau(\ln\ln X)^2/\ln\ln\ln X .
$$
Use the vertical cycle with interval length $3^j E H_Z$
starting at $3^j E b_Z$. This meets the length requirement
by monotonicity of $\ln x/\ln\ln x$. Use the rows from
$A-j-r$ through $A-j$, numbered locally $0,\ldots,r$.
Let
$$
 L=\lceil\log_2(E Z)\rceil+40rE+12,\quad
 k=\lfloor L/2\rfloor,\quad \epsilon=2^{-10E}.
$$
Take any early link with lower gap $2L<g\le H_Z$, available
by the count in Section 3. Again $3\mid g$. Put
$$
 M_0=3\left\lceil(b_Z+2H_Z)/3\right\rceil,\qquad
 M=M_0+3t,\qquad 0\le t\le\lceil8H_Z/3\rceil+r .
$$
These translations, dilated by $3^a$ on row $a$, have size
$O(3^aH_Z)=o(3^a Z)$ relative to the original centers, so
all physical positions and signs stay legal.

For integers $0\le l<r$ define
$$
 \kappa_{0,l}=1,\qquad
 \kappa_{a,l}=3^{a-1}(2+\mathbf1_{3\mid l})\quad(1\le a\le r).
$$
Thus $a_{3^a(N+l)}=\kappa_{a,l}a_{N+l}$ for either
$N=M$ or $N=M+g$. Form the integer matrix and weights
$$
 B_{l,a}=\kappa_{a,l}2^{3^a(r-1-l)},\qquad
 c_a=2^{3^a(r-1)}(-1)^a\det B_{\widehat a}
                       \quad(0\le a\le r),
$$
where the hat deletes a column. The signed minors lie in
the kernel of $B$, so
$$
 \sum_{a=0}^r c_a\kappa_{a,l}2^{-3^a l}=0
                       \qquad(0\le l<r).
$$
Also $c_0\ne0$. After removing the row factors
$2+\mathbf1_{3\mid l}$ and the column factors
$3^{a-1}2^{3^a(r-1)}$ from $B_{\widehat0}$, the matrix is
Vandermonde at the distinct points $2^{-3^a}$, $1\le a\le r$.
Clearing denominators separately in each column gives
$$
 |c_a|\le r!\,E^r\,2^{(r-1)\sum_{b=0}^r3^b}\le 2^{6rE}.
$$

Use the first $L$ terms of each tail in
$$
            G(M)=\sum_{a=0}^r c_a U_{3^a g}(3^aM-k).
$$
Call the resulting sum $\widehat G(M)$. The terms at offsets
$k+3^a l<L$ above each start cancel exactly across the rows
by the kernel identity. Every other multiple of three above
row zero can be replaced from the row below as in Section 2.
Dividing the displacement from the center by three stays
in the lower interval and cannot reach a missing argument,
since its triple would also be missing. The two intervals per
row are disjoint. Moreover every argument in row $a$ differs
from $3^a(N+l)$ by at most $E H_Z+2L=o(Z)$, smaller than
$N+l$ itself. This proves the asserted omission of all multiples.
The total truncation error is bounded by
$$
             4E Z(r+1)2^{6rE-L}<\epsilon/4 .
$$

**Block criterion.** If $S$ is irrational, at unbounded $Z$
and every integer scale through $Z+H_Z$ all permitted choices
at that scale have $\|\widehat G(M)\|>\epsilon$ somewhere in
the scan. Hits at unbounded scales again imply irrationality
by the factorial tag.

Indeed, in the absence of a hit apply to $G$ the polynomial
in the forward shift $t\mapsto t+1$ given by
$$
               F(z)=\prod_{a=1}^r(z-2^{3\cdot 3^a}).
$$
It kills all rows except row zero modulo one. Its coefficient
norm satisfies $\|F\|_1\le 2^{6E}$ by the geometric sum.
With $J=c_0 F(8)\ne0$, for $0\le t\le\lceil8H_Z/3\rceil$
this gives
$$
           \|J U_g(M-k)\|\le2\epsilon\|F\|_1<1/16 .
$$
The centered representatives multiply exactly by eight.
At $M_0$ the norm is therefore at most $2^{-8H_Z}$.
As in (6) we obtain
$$
 \|m_Z 2^{a_Z}\theta\|\le 2^{-8H_Z},\qquad
 a_Z=b_Z+2H_Z-2-\lceil50\log_2 Z\rceil,\qquad
 m_Z=|J|(2^g-1)2^{M_0-k-2-a_Z}\le 2^{2H_Z}.
$$
Here $m_Z$ is a positive integer, since $L\le50\log_2 Z$
eventually, and $\log_2|J|=O(\log Z)$ uniformly. For consecutive
failures $Z<Z'\le Z+1+H_{Z+1}$, the exponent difference
is at most $3H_Z$ eventually and $H_{Z'}\sim H_Z$. The same
separation argument as in Section 4 applies since $2+3<8$.
This proves the block criterion even when $r$ varies.
