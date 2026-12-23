# A single-column drop at a prescribed height scale

Use the [one-unit rounding theorem](one-unit.md), with depth $K$,
start $B=K+3$, $a_n=\varphi(n)/2$ and
$s_n=\sum_{r\ge1}2^{-r}a_{n+r}$. Write $M_h(K)$ for the minimum
sup norm of an integer vector $y$ on $0\le i<h$ for which
$$
 \sum_i y_i a_{B+i}\text{ is odd},\qquad
 \sum_i y_i\sum_{r=1}^K 2^{K-r} a_{B+i+r}=0.
$$
All logarithms are base two.

**Theorem.** Fix $0<c<1$, $b\ge1$ and $1<\rho<\sqrt2$. Choose
any integer widths $cK\le L=L_K\le K$ with
$0\le L_{K+1}-L_K\le b$ for all large $K$. Put
$$
 A_K=2^{(K-L_K)/2}/K,
$$
and suppose $A_K\to\infty$. Then $S=\sum_{n\ge1}\varphi(n)2^{-n}$
is irrational if and only if at unbounded depths $K$ some $j$ satisfies
$$
 |j-L_K|=O(1),\qquad M_j\asymp M_{j+1}\asymp A_K,
 \qquad M_j\ge\rho M_{j+1}.
 \tag{1}
$$
All implied constants can depend just on $c,b,\rho$. In particular
the ratio test alone in a bounded window around these prescribed
widths is equivalent to irrationality. Rationality would force the
ratios uniformly to one by
[Section 4.3 of the rounding theorem](one-unit.md#43-the-rational-case).

For example any $0<\theta<1/2$ allows
$L_K=\lfloor (1-2\theta)K-2\log K\rfloor$, giving a drop of order
$2^{\theta K}$ under irrationality. Likewise
$L_K=\lfloor K-2(1+\nu)\log K\rfloor$ gives drops of order
$K^\nu$ for every fixed $\nu>0$. A drop of order $\log K$ is
allowed by replacing $\nu\log K$ by $\log\log K$.

## 1. Scaling the planar minima

Write
$$
 Q=Q_K=2^{(K+L)/2}/K,\qquad x=x_K=2^{K+2}S,
 \qquad N_h=2^h-1,
$$
$$
 d_h=K^{-2}\min_\lambda\sum_{i<h}
       |s_{B+i+K}-\lambda s_{B+i}|.
$$
For $h=L+m$ with any fixed bounded range of integer $m$, eventually
$0<d_-\le d_h\le d_+$ for constants depending only on $c$, by
[the rectangle bound](one-unit.md#4-a-two-dimensional-rectangle-for-all-height-scales).
Indeed all such widths eventually lie in $[cK/2,2K]$. Define
$$
 r_K(m)=\min_{U,p\in\mathbb Z,\ p\text{ odd}}
   \max\left(\frac{2^L|U|}{N_h Q},\frac{Q|Ux-p|}{d_h}\right),
$$
$$
 \beta_K(m)=\min_{q>0\text{ odd},\ n\in\mathbb Z}
 \left(\frac{N_h}{2^L}Q|qx-2n|+d_h q/Q\right)
$$
with $q$ integral. These are $R/A_K$ and $A_K\gamma$ in the
rectangle bound. Thus by (2), (8), (9) of that note
$$
 M_h=(1+o(1))A_K r_K(m)+O(1),\qquad
 1\le r_K(m)\beta_K(m)\le1+\min(\eta,1/\eta),
 \quad \eta=\frac{2^L}{N_h d_h r_K(m)^2}.
 \tag{2}
$$

Assume $S$ irrational. There are unbounded depths with
$$
 \sigma_K:=\min_{(U,p)\ne(0,0)}
     \max(|U|/Q,Q|Ux-p|)\ge\delta>0
 \tag{3}
$$
over integer pairs without a parity condition. Indeed
$Q_{K+1}/Q_K$ and its reciprocal are bounded. If a pair of size
below $\delta$ exists at every large depth, then consecutive
pairs satisfy $|2pU'-p'U|\le\delta^2(2Q'/Q+Q/Q')<1$ for
$\delta$ sufficiently small. Neither denominator vanishes, so
$p/(2^{K+2}U)$ is eventually constant with limit $S$, impossible.
At (3) we have $r_K(0)\ll1$ by the dual lower bound
$\beta_K(0)\gg\sigma_K$ and (2).
For each fixed $J$, all $K\le k\le K+J$ also have
$\sigma_k\gg_J1$ if (3) holds at $K$. A pair at $k$ pulls back to
one at $K$ by multiplying its denominator by $2^{k-K}$, increasing
its size by at most a constant depending on $b,J$.
In particular $r_k(m)\gg_{J,m}1$ for each fixed $m$.

## 2. Bounded normalized minima

Fix a sufficiently large constant $B_0$ chosen in Section 3.
First suppose $r_K(0)\le B_0$ eventually.
Choose a fixed positive integer $m$ to be specified below and
consider the widths $L_k-m,\ldots,L_k$ at consecutive depths
$K\le k\le K+J$ beginning at (3). For any fixed $J$, all heights
in these lists are comparable with $A_k$ by (2), Section 1 and
$r_k(-i)\ll 2^i r_k(0)$ for $0\le i\le m$.
If no step has ratio at least $\rho$ in the lists then
$$
 r_k(-m)\le 2B_0\rho^m
$$
for all large $K$, using (2) and $A_k\to\infty$.
Thus each minimizing pair at $L_k-m$ has
$$
 |U_k|/Q_k\le 2B_0(\rho/2)^m,\qquad
 Q_k|U_k x_k-p_k|\le 2d_+ B_0\rho^m .
 \tag{4}
$$
The integer $2p_k U_{k+1}-p_{k+1}U_k$ has magnitude at most
$C B_0^2(\rho^2/2)^m$, where $C$ depends only on $c,b$.
Choose $m$ so large that this is below one and the first bound
in (4) is below $\delta$. These choices are independent of $J$.

All pairs have nonzero first coordinate, taken positive. They
are primitive by minimality and $p_k$ odd. Hence the reduced
fraction $p_k/(2^{k+2}U_k)$ stays fixed throughout the block, with
unchanged numerator and denominator. In particular
$|U_k x_k-p_k|$ is fixed. At its beginning (3), (4) imply
$Q_K|U_K x_K-p_K|\ge\delta$.
Yet $Q_{K+J}/Q_K\ge 2^{J/2}K/(K+J)$.
Choose $J$ sufficiently large in terms of $m$ to contradict (4).
This proves (1) in this case.

## 3. Descents from large normalized minima

Otherwise $r_K(0)>B_0$ at unbounded depths. Choose $B_0$ larger
than the bound at (3). Fix an integer $l$ large enough that
$$
 2(d_+/d_-)Q_K/Q_{K+l}\le 1/4
$$
eventually, using $Q_{K+l}/Q_K\ge 2^{l/2}K/(K+l)$.
There are arbitrarily large $K$ with $r_K(0)>B_0$ but
$r_{K+l}(0)\le B_0$. To justify this for the specified $l$, use
(3) and its next $l-1$ depths. All those depths have $r_k(0)$
bounded in terms of $c,b,l$ by Section 1 and (2). Enlarge $B_0$
to dominate that bound **before** making the case split, so each
residue class modulo $l$ visits $r_k(0)\le B_0$ unboundedly.

At such a crossing let $(q,n)$ attain $\beta_K(0)$ and put
$V=Q|qx-2n|$. By (2),
$$
 q/Q\le 2/(B_0 d_-),\qquad V\le 4/B_0.
$$
At $K+l$ test its dual with $(q,2^l n)$. The second term is
at most $1/(4B_0)$ by the choice of $l$, while
$\beta_{K+l}(0)\ge1/B_0$. The first term is at most
$2^l(Q_{K+l}/Q_K)V$, and $Q_{K+l}/Q_K$ is bounded. Consequently
$$
 V\ge c_1/B_0
 \tag{5}
$$
for some $c_1>0$ independent of $B_0$.

Choose a fixed integer $m\ge1$ so large that
$d_+ q/Q\le 2^m V/10$, possible uniformly by (5).
For offsets $i=m,m+1$ the same dual pair minimizes $\beta_K(i)$,
provided $B_0$ is sufficiently large depending on $m$.
Indeed its cost is $O(2^i/B_0)$. A minimizing competitor $(q',n')$
therefore has $q'/Q\ll 2^i/B_0$ and $Q|q'x-2n'|\ll 1/B_0$.
Their integer determinant $2qn'-2q'n$ has magnitude
$O(2^i/B_0^2)<1$, hence vanishes. The two pairs are primitive
since their first entries are odd and any common odd factor
could be divided out. Thus they coincide.

Consequently $\beta_K(i)\asymp 2^i/B_0$ for $i=m,m+1$, and
$$
 \frac{\beta_K(m+1)}{\beta_K(m)}
 \ge \frac{2-2^{-L-m}}{1+1/10}.
$$
By (2), $r_K(i)\asymp B_0/2^i$, $\eta\ll 2^i/B_0^2$.
Taking $B_0$ sufficiently large now yields
$r_K(m)/r_K(m+1)>3/2$. Since $\rho<\sqrt2$ and $A_K\to\infty$,
(2) proves (1). The choice order in this case is $l,m,B_0$,
independent of the choices of $m,J$ in Section 2.

## 4. A bounded absolute drop

There exists $A_0=A_0(c,b,\rho)$ such that (1) still holds if the
assumption $A_K\to\infty$ is weakened to $A_K\ge A_0$ eventually.
Indeed first apply the argument of Sections 1–3 to the **real
planar numbers** $r_K(m)$, with a slightly larger ratio
$\rho<\rho'<\sqrt2$. The proof of the planar assertion uses no
lower bound on $A_K$. In Section 2 absence of a ratio $\rho'$ for
$r_K$ directly gives $r_k(-m)\le B_0(\rho')^m$, which suffices
for (4). In Section 3 the ratio is already above $3/2$.
Thus under irrationality there are unbounded $K$ with a bounded
offset $i$ for which both $r_K(i),r_K(i+1)$ lie in a fixed compact
subinterval of $(0,\infty)$ and their ratio is at least $\rho'$.
The implied constants depend only on $c,b,\rho'$.
Equation (2) then gives (1) as soon as $A_0$ is sufficiently large.

In particular there exist absolute constants $C_1,C_2$ such that
$S$ is irrational if and only if at unbounded depths there is a
single step with
$$
 |j-(K-2\log K)|\le C_1,
 \qquad 2\le M_j-M_{j+1}\le C_2 .
$$
For sufficiency see [the rational gap](gap.md). Under rationality equal supports eventually permit a drop of at most one, and unequal supports force a drop tending to infinity. For necessity
choose $\rho=6/5$, $c=1/2$, $b=1$ and
$L_K=\lfloor K-2\log(KT)\rfloor$ with a sufficiently large
fixed $T$. Then $T\le A_K<\sqrt2 T$, and (1) gives drops bounded
above and below by positive absolute constants times $T$, with
the constants independent of $T$. Fixing $T$ large enough gives
the stated conclusion.
