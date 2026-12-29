# An ellipse for the off-atom means and simultaneous factor 2.575

Use [Two Stars](paired-intact-two-stars.md) and
[Four Advances](paired-intact-four-advances.md) with the original odd
pairing, all rows, both references and frequency one. One weight bounded
above and below by positive absolute constants, computed from the two
measured cosine means and the taper, satisfies
$$
        \boxed{[g_i]_\omega\ge2.575\,\bar H_i-O(\mathcal B)
                     \qquad(i=0,1).}
$$
All assumptions and notation are those of Four Advances §1. Its
denominator-one and central plateau options also hold here.

We retain the contribution where both endpoints fall in the
continuous part of the omission law. A quadratic bound exploits
the two roles of a physical site as origin and as target. This
requires only previously verified inequalities. The discrepancy
can still vanish, leaving the irrationality question open.

## 1. Both endpoints off the atom

Take the joint law of $M,M'$ in the limit of Two Stars §1.
Draw independently conditional on these two random probabilities.
In particular $Z=D_\infty$ and $W=D_L-D_\infty$ are
turns, and the atom means $W=0$ modulo one. Write $p=\rho$, $q=1-p$
and $c(y)=\cos(2\pi y)$. Within a block, conditioned off the atom,
put
$$
      B=E e(Z),\quad C=E e(Z+W),\quad B_-=E e(Z-W),
      \qquad x=|B|,\qquad y=|C|.
$$
The corresponding primed letters come from $M'$. The two blocks
have identical marginal distributions. We distinguish inner means $E$
from the outer
expectation $\mathbb E$. Set $l=\mathbb E |B_-|^2$.
Our ellipse bound is
$$
            \mathbb E(x^2+y^2+2a xy)\le1.019-.4l,\qquad a=.37 .    \tag{1}
$$
To prove it take $u=\min(x,y), v=\max(x,y), d=1-u^2-v^2$.
The six-squaring argument of [Scan Cap §3](paired-intact-scan-cap.md)
applies directly, since it uses only outer squaring invariance and
the inner Haar law of the ratio. Here we keep one extra frequency.
In (4) of Scan Cap, the initial block uses frequencies $0,64$
and pairs from $\pm2^j,64\pm2^j$ for $0\le j\le5$, multiplying
$e(64Z)$ by these powers of $e(W)$. The frequency $-64$
is disjoint from them all. Its squared moment has expectation
$l$ by squaring invariance. Including it in Bessel's inequality
therefore gives $\mathbb E F\le\mathbb E d-l$ for
$$
     F=\max_{M_0,k} k(u-M_0(1-v))_+^2
$$
using just three of its pairs $(1.083,7.42)$, $(1.284,14)$,
$(1.561,23.43)$. We check pointwise
$$
                 x^2+y^2+2a xy+.4(d-F)\le1.019.
$$
For $v=1$ orthogonality gives $u=0$. Otherwise set
$r=u/(1-v)$ and $w=1-v$, so $0<w\le1/(1+r)$. With any one of the
pairs the left side minus one is bounded by
$$
        2bw+Lw^2,\qquad b=.37r-.6,\quad
        L=.6(r^2+1)-.74r-.4k(r-M_0)_+^2 .
$$
Use the first pair through $r=1.7$. On $[0,1.083]$ one has $L>0$, so
the maximum is at an endpoint. For $1.083\le r\le1.7$ this remains
true since $(1+r)b+L=.97r(r-1)-2.968(r-1.083)^2$ is positive by
concavity and the endpoints. At $w=1/(1+r)$ the test is
$$
      .619(1+r)^2-1.94r^2+2.968(r-1.083)_+^2\ge0 .
$$
Through $1.083$ use $r/(1+r)\le.52$. Thereafter the quadratic has
positive leading coefficient and discriminant below $-.068$. For the
remaining ranges take the three pairs in order on
$$
                [1.7,1.9],\qquad [1.9,2.5],\qquad [2.5,\infty).
$$
Direct substitution gives $-.019L-b^2>0$. The first two quadratics
are concave with endpoint values above $.00018$ and $.0039$
respectively. The last is convex increasing from a value above
$.0038$. This proves (1).

Write $r_*=\mathbb E\Re(\overline B B')$ and
$t_*=\mathbb E\Re(\overline B C')$. Taking $K=\sqrt{1-a^2}$, by Young's inequality
$$
     t_*-a r_*\le\mathbb E[x(y'+a x')]
        \le\frac{\mathbb E[K^2x^2+(y'+a x')^2]}{2K}
        \le\frac{1.019-.4l}{2K}.                                   \tag{2}
$$
In the law with both endpoints off the atom put $Y=Z'-Z$, $U=W'$, so
$r_*=\mathbb E c(Y)$ and $t_*=\mathbb E c(Y+U)$, now averaging the
inner draws too. This law is doubling invariant. We claim
$$
       5.13\mathbb E\|Y\|+t_*<2.0661.                          \tag{3}
$$
Indeed, for $D=\|Y\|$, $D'=\|2Y\|$,
$$
 \mathbb E(D-1/3)^2=(1/3-\mathbb E D)/3,\qquad
 \mathbb E(c(Y)+1/2)=\tfrac23\mathbb E(c(Y)+1/2)^2 .
$$
For the first identity, $(D'-1/3)^2-4(D-1/3)^2=-(1-4D)_+/3$ and
$(1-4D)_+=1-2D-D'$. The second is the double-angle formula. Therefore
$$
    0\le r_*+1/2\le(8\pi^2/9)(1/3-\mathbb E D).
$$
Write $v_*=r_*+1/2$. From (2) and these identities,
$$
        t_*\le.36343+.37v_*-.215l,
        \qquad 5.13\mathbb E D\le1.71-.584v_* .
$$
On the other hand
$$
  t_*+\mathbb E\Re(\overline B B_-')
        =2\mathbb E[(c(Y)+1/2)c(U)]\le\sqrt{3v_*}
$$
by the cosine product identity, Cauchy, the variance formula
and Haar $U$. Hence $t_*\le\sqrt{3v_*}+\sqrt l$.
Using this with weight $.04$ and the earlier bound with
$.96$, and completing two squares, gives
$$
  5.13\mathbb E D+t_*\le
     1.71+.96\cdot.36343
     +\frac{3(.04)^2}{4(.584-.96\cdot.37)}
     +\frac{(.04)^2}{4\cdot.96\cdot.215}
                         <2.0661 .
$$

## 2. The two angular levels

Use the events $Q_j$ and thresholds of Four Advances §1. If
$Q_1+\mathcal B$ or $Q_2+\mathcal B$ tends to zero as
$C_{\rm tap}\to\infty$, that argument gives the improved unweighted bounds in
the limit
$$
  5.13\bar H_i-\bar g_i <
       \begin{cases}.626715& j=1,\\ .63471& j=2.\end{cases}       \tag{4}
$$
To verify this, condition on the four possibilities for the two atoms
in Two Stars §1. Their masses are $p^2,pq,qp,q^2$, since the
conditional draws from the two blocks are independent and the
marginal masses constant. With target on the atom use the bound
$.33044$ from [Adaptive §2](paired-intact-adaptive-weight.md) for
either source condition. With both off use (3). With source on the
atom and target off it use the Four Advances margin of $.1735$ or
$.1155$ subtracted from the Adaptive off-atom bound $2.31122$.

Indeed, the arc restrictions of Four Advances §3 apply inside each
target block $M'$ before drawing the source. At fixed large $J$ take
this block starting at $t+2rh$ and of length $\lfloor N/J\rfloor$.
Translating to this start preserves the lower projection hypothesis,
including all fixed shifts, and sliding in the block costs $2/J$. The
proof applies also after conditioning on either source piece. In the
arc case fix the source draw and rotate the four arcs by its four
powers. The conditional target omission is still Haar and the lower
estimate in Four Advances §4 holds unchanged. Invariance of the
restricted pair law supplies the same cancellations of the transfer
terms after averaging. In the inverse-sign case the target off-atom
moment is zero within each block. Thus its off-atom loss is at most
$1.71$ even with the source restricted. This gives the asserted
margins in either case. The inequalities pass to the second limit
$J\to\infty$ since they hold for every sufficiently large fixed $J$.
Numerically the two left sides in (4) are at most
$$
     .33044p+pq(2.31122-\text{margin})+2.0661q^2
        <.626712,\ .634703
$$
respectively. The strict slack gives (4) at sufficiently large scales
and taper constants with $Q_j+\mathcal B$ sufficiently small by
compactness.

## 3. A common weight

Apply Four Advances §5 with $\gamma=2.57501$, $a_*=5.13$.
Replace the slack parameters $.0001,.0002$ in the
[Charge §6](paired-intact-charge.md) construction by
$10^{-6},2\cdot10^{-6}$ throughout, taking scales
sufficiently large for the proxy error to be below $10^{-7}$.
Increase the fixed boost to $2\cdot10^6 C$. For a sufficiently
small fixed $\eta>0$, take the first applicable row.

| Condition | $b_*$ | $p_*$ | $c_*$ |
|---|---|---|---|
| $Q_0<\eta/2$ | .55982 | .23115 | .6262 |
| $Q_1<\eta/2$ | .626718 | .2452959 | .63165 |
| $Q_2<\eta/2$ | .63493 | .2488 | .6414 |
| Otherwise | .64252 | .2521 | .6508 |

When $\mathcal B\ge\eta/2$ use weight one with a larger
boundary constant. Otherwise the required additive estimates
$5.13\bar H_i-\bar g_i\le b_*-2\cdot10^{-6}$ follow from
Four Advances §2, (4) and Two Stars in order. In each row
$(a_*-\gamma)p_*>b_*$ and $c_*-\gamma p_*>10^{-5}$.
The small-discrepancy inputs hold since $3.39p>2.57501$.
Thus exactly the same convex combination proof gives the
claimed factor, with slack for the endpoint argument.

## 4. A smaller unconditional additive loss

Even without the angular hypotheses of §2, at sufficiently
large scales and taper constants and sufficiently small
$\mathcal B$, both references satisfy
$$
             \bar g_i\ge5.13\bar H_i-.64095 .
$$
Indeed keep the nonnegative margin $R$ and distance
$D_*$ of Two Stars §2. In its limiting independent draws
conditional on the blocks let $B_{01},B_{11}$ be the
mean margins with the target off the atom, and the source
on and off the atom respectively. Its first test bounds
$B_{11}+5B_{01}$ below by $.0477+3.093D_*$. Its second
test applies with the source on the atom since $D_*$
uses only the two targets. The target omission remains
uniform independent of the other difference. Thus
$B_{01}\ge.2831-1.2D_*$. Also $B_{11}>.24511$ by (3),
since the exact off-atom loss used to define $R$ in
Adaptive §2 is above $2.311219$.

With $\lambda=1.2p/(6+3.093)<\min(p/5,q)$ we obtain
$$
 \begin{aligned}
 pB_{01}+qB_{11}&\ge
   (p-5\lambda)(.2831-1.2D_*)+(q-\lambda).24511
               +\lambda(.0477+3.093D_*)\\
      &>.09909 .
 \end{aligned}
$$
Consequently the limiting loss is at most
$.657291-.09909q<.64095$ by Two Stars (2) using
the Adaptive loss before rounding to $.6573$.
