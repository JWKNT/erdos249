# Two columns per shift for proportional cancellation

Use [the anchor-count setup](anchor-count.md). For clarity, take
distinct nonconstant integer-valued functions $M_v$ on one parameter
set with a chosen point $o$, and signs $y_v=\pm1$ on the $k$ columns.
Write
$$
 N_v=M_v(o)\ge3,\qquad A_v=\gcd_\omega|M_v(\omega)-N_v|,\qquad
 W=\sum_v y_v\sum_{j=1}^d2^{d-j}\varphi(N_v+j)/2 .
$$
Group the terms by proportionality of $M_v+j$ as functions, with
positive rational ratios. A class is exceptional if its contribution
to $W$ at $o$ is nonzero.

**Theorem.** Suppose $\ln A_v\le Cd$ with $C$ fixed. If the number
of exceptional classes is at most $d/(\ln\ln d)^2$, then each
nonempty primitive direction has at least
$$
                           (2-o(1))d
$$
columns. This still permits cancellation between different classes.

There are two sources of savings over counting ordered pairs of
columns. Nearby offsets of the same slope can be charged together.
On isolated columns we show that cancellation usually requires a
partner of opposite sign.

## 1. Thresholds and partners

Work in one nonempty direction, so $M_v=A_v P+N_v$ with the same
nonconstant $P$ throughout. The direction is recovered from every
shifted argument by subtracting its value at $o$ and dividing by
the gcd of the resulting values. Hence different directions never
interact. Keep $k$ for the number of columns in this direction and
assume $k\le2d$. Let $r$ be the number of slopes and $s_a$ the
number of columns of slope $a$. For any fixed $B>0$,
$$
                           r>(\ln d)^B                         \tag{1}
$$
for large $d$, by [the maximal-slope sieve](anchor-count.md#1-one-column-per-slope-as-an-anchor).
That argument needs only the exceptional class bound. It applies
unchanged for $k\le2d$.

Fix a large integer $m\ge2$ independently of $d$. All asymptotic
estimates below are for fixed $m,C$. Write
$$
   G=\exp((\ln d)^2),\qquad L=\lceil10(\ln d)^2\rceil,
                              \qquad H=4mL .
$$
For each column consider its distance in $N$ from the nearest
other column of the same slope, taking infinity if there is none.
Among the $m$ disjoint ranges
$$
             (T,T^{10}],\qquad T=(\ln d)^{10^a},
                                  \quad 1\le a\le m,
$$
choose one containing at most $k/m$ such distances, and put
$S=T^{10}$. Group columns separately at each slope, in increasing
order of $N$. Chains with successive gaps at most $T$ and with at
least two members can be partitioned into groups of two or three
consecutive columns. Call these groups clusters. Each has diameter
at most $2T$. Among singleton chains, call the columns of distance
at most $S$ intermediate and the rest isolated. Write $b$ for the
number of intermediate columns and $s$ for the number of isolated
columns. Thus $b\le k/m$ and the number of clusters is at most
$(k-s-b)/2$. The choice of threshold splits the putative partners
into close groups and leaves the isolated anchors sufficiently
separated for Section 3.

For a term $(v,j)$ put
$$
                   g_{v,j}=\gcd(A_v,N_v+j).
$$
As in [the factorial bound](narrow.md#1-the-common-divisors-and-the-remaining-prime-factors),
$$
               \sum_{j=1}^d\ln g_{v,j}\le Cd+\ln((d-1)!)
                                        =O_C(d\ln d).          \tag{2}
$$
Call an anchor term good if its class cancels and $g_{v,j}\le G$.
Each column has $d-o(d)$ good terms, since its $d$ classes are
distinct.

For columns of different slopes write $A_w/A_v=h'/h$ in lowest
terms. A partner of $(v,j)$ is a term $(w,j')$ of a different
slope in the same class, so
$$
               N_w+j'=(h'/h)(N_v+j),                          \tag{3}
$$
which in addition satisfies
$$
             \max(h,h')>2d\quad\text{or}\quad |j'-j|\le H.    \tag{4}
$$
There is at most one term per column in a class. We first use as
anchors the columns of least $N$ at each slope. Each good term of
such a column has a partner. To see this, abbreviate
$g=g_{v,j}$ and $t=(N_v+j)/g$. For every term $(w,j')$ of
this class, including the same slope, put
$$
 c_w=\frac{\varphi(N_w+j')}{\varphi(t)}
     =\frac{\varphi(g_{w,j'}t)}{\varphi(t)}
                    \in[1,g_{w,j'}]\cap\mathbb Z .
$$
Here $g_{w,j'}=gh'/h$ by (3), using $h=h'=1$ for the same slope.
After normalization the class equation is
$$
                      \sum_{(w,j')}y_w2^{j-j'}c_w=0.          \tag{5}
$$
If there is no partner, $c_w\le2dG$ throughout. Terms at
$j'>j+H$ have total magnitude less than one and the rest are
integers. Among the latter, terms of the anchor's slope other
than the anchor itself have $j'<j$ and $c_w=c_v$. All other
terms there have $j-j'>H$. Thus the anchor has strictly least
2-adic valuation among these integers since $c_v\le G$.
Equation (5) is impossible.

## 2. One charge per cluster

Call a partner anomalous if
$$
             \max(h,h')\le2d,\qquad 1\le|h'-h|\le4T,         \tag{6}
$$
and regular otherwise. Fix an anchor column $v$. For a given
cluster at a different slope, at most **one** anchor shift $j$
has a regular partner in it. The same is true for a singleton
column.

Indeed for $h>d$ there is only one possible $j$ by
$h\mid N_v+j$. For $h'>2d$ every $N_w+j'$ from this cluster
lies in an interval of diameter $d+2T<2d$ and must be divisible
by $h'$, again leaving at most one possibility for $j$. Otherwise
all the matched shifts have $|j'-j|\le H$. In (3) subtract two
such matches with different $j$ and with $w$ in the same cluster.
The change in $j$ is a nonzero multiple of $h$, so the difference
in
$$
                 N_w+j'-j=(h'/h)N_v+(h'/h-1)j
$$
has magnitude at least $|h'-h|>4T$. This is impossible since the
left side varies by at most $2T+2H<4T$.

For the one anchor per slope used in Section 1, at most $o(rd)$
anchor terms have an anomalous partner. This follows from
[the codegree argument](anchor-count.md#3-counting-possible-partners),
with $4T$ in place of the bound on $|h'-h|$. To recall the
details, if $h>r^2$ the divisibility bound gives at most
$r^2(1+d/r^2)\le3d$ terms since this case requires $r^2<2d$.
There are at most $r^{1/4}$ right slopes of multiplicity
$>k/r^{1/4}$. For these, $h\ge r^{1/3}$ gives at most
$r^{1/4}(1+d/r^{1/3})$ shifts per anchor. Those with smaller
$h$ affect at most $O(T r^{7/12})$ anchors.

For the remaining slopes, let $D_a$ count distinct left
slopes with a ratio (6) into right slope $a$, restricting
$h\le r^2$. A pair of distinct left slopes has at most
$T^2 r^{o(1)}$ common right slopes by the linked factorization
and divisor bound, as all inputs have size $r^{O(1)}$ by
(1). Thus $\sum_a D_a^2\ll T^2 r^{2+o(1)}$.
On these light slopes $\sum_a s_a^2\le k^2/r^{1/4}$, so
Cauchy–Schwarz and at most $2H+1$ gaps per column pair give
$O(H T k r^{1-1/8+o(1)})$ terms. All the errors are $o(rd)$
by (1), since $T$ is bounded by a fixed power of $\ln d$.

Comparing the charge count with the good terms of the $r$
anchors now gives
$$
                 d\le \frac{k+s+b}{2}+o(d).                 \tag{7}
$$
In particular a positive saving below $2d$ would require a
positive proportion of isolated columns for $m$ sufficiently
large.

## 3. Anomalous partners of isolated columns

Now take **every** isolated column as an anchor. We claim that
at most $o(d^2)$ anchor terms have any anomalous partner.
In this count the left slopes can have large multiplicity too.

Fix a right column $w$ and a left slope giving (6), and put
$u=h'-h$. Since $|j'-j|\le H$, (3) puts the left offset $N_v$
in an interval of length at most
$$
                (d|u|+2hH)/h'.
$$
The isolated anchors at that slope have separation greater than
$S$. Their number here is therefore at most
$$
                  1+\frac{d|u|+2hH}{h'S}.                   \tag{8}
$$
Each ordered column pair accounts for at most $2H+1$ terms.
For a fixed $w$ the pair $(h',u)$ determines the left slope.
Summing the second term in (8) with the factor $2H+1$ over
$h'\le2d$, $1\le |u|\le4T$, and using $h\le 2d$,
costs at most $O(dT^3\ln d/S)=o(d)$ per right column.

For the first term in (8), call a right slope light when
$s_a\le d^{1/4}$. The same common-neighbor proof as above,
now with $h,h'\le2d$, yields $\sum D_a^2\le d^{2+o(1)}$
for all right slopes, since $r\le2d$ and $T=d^{o(1)}$.
Thus all light slopes cost at most
$$
           (2H+1)d^{1/4}\sum_a D_a\le d^{7/4+o(1)}.
$$
For the at most $2d^{3/4}$ remaining right slopes and
$h\ge d^{7/8}$, count the whole contribution instead by
$h\mid N_v+j$, giving $O(d^{3/4}(1+d^{1/8}))=o(d)$ per
anchor. For $h<d^{7/8}$ each right column has only
$O(Td^{7/8})$ possible left slopes, so the first term of
(8) again costs $o(d)$ per right column after including the
factor $2H+1$. This proves the claim.

## 4. A partner of opposite sign

Consider good terms of isolated anchors, excluding those with
an anomalous partner. We can also discard any term with at
least $m$ partners at a total cost of at most $sk/m$, by the
one-charge count for singleton right columns in Section 2.

We first handle terms in classes with a very large individual
weight. Call a term $(w,j')$ large if $g_{w,j'}>G$. Discard
a remaining anchor term $(v,j)$ if a large term in its class
satisfies
$$
                  -H\le j'-j\le H+\log_2 g_{w,j'}.          \tag{9}
$$
The number discarded is $o(d^2)$. Indeed, for a fixed large
term partition the range of $j$ in (9) into
$O(1+(\ln g_{w,j'})/H)$ intervals of length $H$.
In any one interval there can be at most $m$ remaining
anchor terms belonging to this class. Two of them cannot be
of the same slope, since the isolated offsets differ by
more than $S>H$. Every two are therefore partners by (4).
Each has fewer than $m$ partners. Summing this bound over
large terms using (2) gives
$$
  O_m\left(\sum_{w,j':\ g_{w,j'}>G}
        (1+(\ln g_{w,j'})/H)\right)
                     \ll_{m,C} kd/\ln d=o(d^2).
$$

For each remaining anchor term the class must contain a partner
of opposite sign. In fact there are at most $m-1$ other terms
at $|j'-j|\le H$, since all such terms have different slope
from this isolated anchor. Among the $m$ shells
$$
             2aL<|j'-j|\le 2(a+1)L,\qquad 0\le a<m,
$$
at least one is empty. Put $l=2aL$ for such a shell.
The inner sum in (5), over $|j'-j|\le l$, is an integer
multiple of $2^{-l}$ with magnitude at most
$kG2^l<2^{l+2L}$. All its weights are bounded by $G$ by
the exclusion of (9). Terms at $j'<j-l-2L$ are multiples
of $2^{l+2L}$. The remaining terms at $j'>j+l+2L$
have total magnitude less than $2^{-l}$, since ordinary
terms cost at most $G2^{-l-2L}$ each and large terms cost
at most $2^{-H}$ each by (9). Thus the latter sum is zero
by the denominator bound, and the inner sum is zero by the
magnitude bound. The inner sum contains the anchor and has
positive weights apart from the signs. This proves the claim.

## 5. Combining the counts

There are $sd-o(d^2)$ good terms of isolated anchors before
the discards. Anomalies and (9) cost $o(d^2)$, and at most
$sk/m$ terms have at least $m$ partners. For the remaining
terms, a partner from a cluster or an intermediate column
accounts for at most one shift per cluster or such column
for each isolated anchor, by Section 2. Among the isolated
columns there are at most $2s_+s_-\le s^2/2$ ordered
opposite-sign pairs, where $s_++s_-=s$. Again each pair can
account for just one anchor shift. Consequently
$$
       sd\le \frac{sk}{m}+s\left(\frac{k-s-b}{2}+b\right)
                    +\frac{s^2}{2}+o(d^2)
          = \frac{sk}{m}+\frac{s(k+b)}{2}+o(d^2).          \tag{10}
$$
If $s<d/m$, (7) with $b\le k/m$ gives
$k\ge2d-O(d/m)-o(d)$. Otherwise divide (10) by
$s\ge d/m$ for the same conclusion. All little-oh terms
are for fixed $m$. Letting $m$ grow after taking the lower
limit over $d$ proves the theorem.
