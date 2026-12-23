# Tracking both widths between successive small wide minima

This supplement improves the lower bound in
[relative-saving.md](relative-saving.md) using the second parity
class at the wider width. All logarithms are base two. Let
$d=P-1$, with $P\ge7$ prime and $P\equiv3\pmod4$. For
$S=\sum_{n\ge1}\varphi(n)2^{-n}$ and $a_n=\varphi(n)/2$ for $n\ge3$,
let $H_j(d)$ be the minimum of $\|y\|_\infty$ over $y\in\mathbb Z^j$
satisfying
$$
 \sum_{i=0}^{j-1} y_i a_{d+i}\text{ odd},
 \qquad
 \sum_{i=0}^{j-1} y_i\sum_{r=1}^d 2^{d-r}a_{d+i+r}=0.
$$

**Theorem.** Take $3\le h(d)\le k(d)\le d$ with $h(d)/d\to a$,
$k(d)/d\to b$ and $0\le a<b\le1$. Write
$$
 c=(1+a)/2,\qquad e=(1+b)/2,\qquad D=e-c.
$$
For a variable $g\in[0,D]$ put $F=e-g$, $M=1+2c-F$. Let $G$ be the
unique root in $(0,D)$ of
$$
 P(g)=(1+2c+g)F^2+eF-e(2c+g)M=0.
 \tag{1}
$$
If $S$ is irrational, then
$$
 \limsup_{d\to\infty}\frac{1}{d}\log\frac{H_h(d)}{H_k(d)}\ge G.
 \tag{2}
$$
For $h=3$, $k=d$, this gives the root of $2-6g-g^2+g^3=0$ in
$(0,1/2)$, approximately $0.3216371743$. Rationality gives zero
limsup, so for instance savings of $0.32d$ bits at unbounded depths
are equivalent to irrationality. For these widths, [three successive intervals](successive-intervals.md)
raise the lower bound to $0.326$. Establishing such savings
for the totient remains open here.

## 1. The constant

The polynomial is strictly decreasing on $[0,D]$ because $F>0$,
$F<2(1+2c+g)$, and $M$ increases. The identity
$$
 P(g)/e=2(1+2c+g)(D-g)-2(1+c)g+g^2 M/e
 \tag{3}
$$
shows that $P(0)>0$ and $P(g_*)>0$ at the earlier bound
$(1+2c+g_*)(D-g_*)=(1+c)g_*$.
At the other endpoint, (3) gives
$$
 P(D)/e=(1+c)D(D/e-2)<0.
 \tag{4}
$$
This proves existence, uniqueness and the strict improvement over $g_*$.

## 2. Minima and the two sets of depths

Write $\xi_d=2^{d-1}S$. Define
$$
 N_{j,d}(U,p)=\max(2^{-j}|U|,2^d|U \xi_d-p|),
 \quad
 R_j(d)=\min_{p\ \mathrm{odd}}N_{j,d}(U,p),
 \quad
 T_j(d)=\min_{U\ \mathrm{odd},\ p\ \mathrm{even}}N_{j,d}(U,p),
$$
where both coordinates range over integers with the displayed parity
conditions. We use the height comparison and the planar product bound
proved in [three-columns.md, Section 4](three-columns.md#4-the-full-range-of-widths)
and the balanced subsequences in
[Section 5](three-columns.md#5-the-predicted-slope-and-its-hypotheses).
In detail, uniformly for $3\le j\le d$,
$$
 \log H_j(d)=\max(0,\log R_j(d))+O(\log d),\qquad
 \log R_j(d)+\log T_j(d)=d-j+O(1).
 \tag{5}
$$
The product estimate follows from the nonzero determinant of the
two classes and planar basis reduction. Its error is absolute, before
any clipping at height one. For irrational $S$, at either width $j=h,k$
there are arbitrarily large depths where
$\log H_j(d)=(d-j)/2+o(d)$, with separate sequences allowed.

Assume $S$ irrational and suppose (2) fails. Fix $g$ strictly between
the limsup and $G$. Denote the two logarithmic costs by
$$
 A(d)=\log R_h(d),\qquad B(d)=\max(0,\log R_k(d)).
$$
At all large depths
$$
 A(d)\le B(d)+gd .
 \tag{6}
$$
Here the strict slack in choosing $g$ absorbs the $O(\log d)$ errors.
Fix $0<\epsilon<(D-g)/5$. Consider two sets of permitted depths
$$
 \mathcal L=\{d:B(d)\le(1-e+\epsilon)d\},\qquad
 \mathcal H=\{d:A(d)\ge(1-c-\epsilon)d\}.
$$
Both are unbounded by the balanced subsequences and $c<1$.
They are disjoint at large depths by (6). Take consecutive members
$t<t'$ of $\mathcal L$ with at least one member of $\mathcal H$
strictly between them. Such intervals occur with $t\to\infty$.
We will choose an intermediate depth $y\in(t,t')$ below.

Consecutive permitted depths $d,d+l$ have $l=o(d)$ by the
[prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html).
All $o(d)$ bounds below can be taken uniformly beyond $t$ for
fixed $\epsilon$, so errors from any single such comparison are
$o(t')$. The constants in $O(\epsilon t')$ are bounded as
$\epsilon\downarrow0$. No errors are summed over an entire interval.

## 3. From the two narrow endpoint pairs to an intermediate bound

At $v_0=t$, $v_1=t'$ choose narrow minimizing pairs $(U_i,p_i)$
with $U_i>0$. Zero $U_i$ would cost at least $2^{v_i}$, excluded
by (6). The fractions $p_i/Q_i$, $Q_i=2^{v_i-1}U_i$, are reduced
because $p_i$ is odd and a common odd factor of $U_i,p_i$ could
be removed. Write
$$
 m_i=1+\log Q_i,\qquad f_i=-\log|Q_i S-p_i|.
$$
By (6) and the definition of $\mathcal L$,
$$
 m_i\le(M+\epsilon)v_i+o(v_i),\qquad
 f_i\ge(F-\epsilon)v_i.
 \tag{7}
$$
In particular $2+a-M=F$.

Choose $y$ to be the first permitted depth after $t$ such that
either $y\in\mathcal H$ or $2^{y-1}\nmid Q_0$.
It exists strictly before $t'$ by the choice of interval.
We claim that
$$
 A(y)+a y\ge F t-O(\epsilon t')-o(t').
 \tag{8}
$$
Indeed, let $y-l$ be the predecessor of $y$. The integer
$V=Q_0/2^{y-l-1}$ is well-defined by the choice of $y$. At $y$
we have $|V\xi_y-2^l p_0|=2^{l-f_0}$.
Choose a narrow minimizer $(U,p)$ at $y$ with $U\ge0$.
If $2^l p_0 U-pV\ne0$, then
$$
 1\le 2^{l+A(y)+h(y)-f_0}+2^{m_0-y+l+A(y)-y}.
$$
Hence $A(y)+a y\ge\min(f_0,(2+a)y-m_0)-o(t')$. This gives
(8) by (7) and $y\ge t$.

If the determinant is zero, then $U>0$ and the reduced fraction
$p/(2^{y-1}U)$ equals $p_0/Q_0$. Thus $2^{y-1}\mid Q_0$, so
$y\in\mathcal H$. The horizontal cost at $y$ has logarithm
$m_0-y-h(y)\le(1-e+g+\epsilon)y+o(y)$, below the high threshold.
Consequently $A(y)=y-f_0\ge(1-c-\epsilon)y$, giving
$f_0\le(c+\epsilon)y$ and
$A(y)+a y\ge(c-\epsilon)y\ge f_0-2\epsilon y$. Again (8)
follows.

On the other hand, any pair at $t'$ transfers to $y$ by
multiplying the first coordinate by $2^{t'-y}$ and keeping the
numerator. The horizontal logarithm changes by
$t'-y+h(t')-h(y)=2c(t'-y)+o(t')$, and the vertical one decreases.
Therefore
$$
 A(y)+a y\le A(t')+2c(t'-y)+a y+o(t')
 \le (M+\epsilon)t'-y+o(t').
 \tag{9}
$$

## 4. The wide dual throughout the intervening interval

At every permitted $x\in(t,t')$ we have $B(x)=\log R_k(x)>
(1-e+\epsilon)x$. Choose a minimizing pair $(u,r)$ for $T_k(x)$
with odd $u>0$ and even $r$. It is primitive, since any common
factor is odd. Equation (5) gives, with absolute constants,
$$
 u\ll 2^{x-B(x)},\qquad |u \xi_x-r|\ll 2^{-k(x)-B(x)}.
$$
Here $\xi_x=2^{x-1}S$ denotes the shifted real number at depth $x$.
In particular $u\ll 2^{(e-\epsilon)x}$ and
$|u \xi_x-r|\le2^{-(e+\epsilon+o(1))x}$. For successive depths
$x,x+l$ in this interval the primed pair at $x+l$ satisfies
$$
 |2^l r u'-r'u|
 \le 2^l u'|u\xi_x-r|+u|u'\xi_{x+l}-r'|
 \le 2^{(-2\epsilon+o(1))x}.
$$
This integer vanishes at all sufficiently large $x$. Since $u$ is odd, $2^l r/u$
is reduced. Thus $u'=u$, $r'=2^l r$. Write
$$
 C=\log u,\qquad J=x-\log|u \xi_x-r|.
$$
Both quantities are exactly constant throughout $(t,t')$.
Substitution in (5) gives the uniform formula
$$
 B(x)=\min(x-C,\ J-x-k(x))+O(1).
 \tag{10}
$$
The successor of $t$ and predecessor of $t'$ belong to this
interval. Using $B(x)>(1-e+\epsilon)x$ at those depths gives
$$
 C\le e t+o(t),\qquad J\ge(1+e)t'-o(t').
 \tag{11}
$$

Transfer the narrow pair from $t'$ to any permitted $x\in(t,t')$,
writing $W=Q_1/2^{x-1}$. The determinant $u p_1-rW$ is odd, since
$p_1,u$ are odd and $r$ is even. Thus
$$
 1\le u|W\xi_x-p_1|+W|u\xi_x-r|
   =2^{C-f_1}+2^{m_1-J}.
 \tag{12}
$$
By (7), (11) we have $J-m_1\ge(2D-g-\epsilon)t'-o(t')$.
The second summand tends to zero. Therefore
$$
 C\ge f_1-O(1)\ge (F-\epsilon)t'-O(1),\qquad
 e t\ge F t'-O(\epsilon t')-o(t').
 \tag{13}
$$

## 5. Combining the bounds at the intermediate depth

By (6) and (10),
$A(y)+a y\le(2c+g)y-C+O(1)$.
Combining this and (9) with (8) eliminates $y$ and yields
$$
 (1+2c+g)F t+C
 \le (2c+g)M t'+O(\epsilon t')+o(t').
$$
Apply (13) to the left. Divide by $t'$, take $t\to\infty$
and then $\epsilon\downarrow0$. We obtain
$$
 (1+2c+g)F^2/e+F\le(2c+g)M,
$$
or $P(g)\le0$. This contradicts $g<G$ and proves (2).
