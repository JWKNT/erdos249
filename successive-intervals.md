# A congruence between successive intervals

For $h=3$, $k=d$, [the two-width bound](dual-saving.md) can be sharpened to
$$
 \limsup d^{-1}\log(H_3(d)/H_d(d))\ge 0.326
 \qquad\text{if }S\text{ is irrational}.
$$
Use the notation of that note. Suppose the limsup is smaller, put
$g=0.326$, $F=1-g$, $M=1+g$, and take $\epsilon\downarrow0$.
Equations (5)–(13) of the note hold under the resulting assumption (6).
Their proofs require only $0<g<1/2$ here.

## 1. Consecutive intervals

For fixed small $\epsilon$, enumerate the successive intervals
$(t_i,s_{i+1})$ between consecutive members of $\mathcal L$ containing
at least one member of $\mathcal H$. Thus $s_i\le t_i$, with no
member of $\mathcal H$ anywhere in $[s_i,t_i]$. On this last stretch
the reduced narrow fraction $p_i/Q_i$ is constant. Indeed, at two
successive depths $d,d+l$ outside $\mathcal H$ the minimizing pairs
$(U,p),(U',p')$ obey $|2^lpU'-p'U|\le 2^{(-2\epsilon+o(1))d}$
by the bounds on $U$ and $|U\xi_d-p|$ and $l=o(d)$.
Define
$$
 m_i=1+\log Q_i,\qquad f_i=-\log|Q_iS-p_i|,\qquad
 z_i=1+v_2(Q_i),\qquad v_i=Q_i/2^{z_i-1}.
$$
Use $C_i,J_i$ for the wide dual parameters on $(t_i,s_{i+1})$.

In the linear inequalities below we suppress additive errors of
$O(\epsilon t_{i+1})+o(t_{i+1})$ locally, taking depths large first.
We justify the use of exact limiting inequalities momentarily.
From (7), (11), (13) we have
$$
 m_i\le M s_i,\qquad f_i\ge F t_i,\qquad
 f_{i+1}\le C_i\le t_i,\qquad J_i\ge 2s_{i+1}.
 \tag{1}
$$
The intermediate depth $y$ in (8) satisfies $y\le z_i+o(y)$ by
its predecessor's divisibility. From (8), (9), (10), (6),
$$
 (F t_i+C_i)/M\le y\le M t_{i+1}-F t_i.
$$
Consequently
$$
 z_i\ge (F t_i+C_i)/M,\qquad
 r:=\frac{F(1+M)}{M^2-F}\le t_{i+1}/t_i\le 1/F.
 \tag{2}
$$
The upper ratio bound follows first from (1), with error
$O(\epsilon)+o(1)$ as $F>0$. Hence any fixed number of adjacent
intervals have comparable depths. For each $\epsilon$ we can center
a block of three consecutive intervals at an arbitrarily large index
$i$ with
$t_{i+1}/t_i\le t_i/t_{i-1}+\epsilon$,
since the ratios are bounded. Let $\epsilon\to0$, choosing blocks
sufficiently late for all the little-oh bounds. Reindex the central
interval as $i=0$, divide logarithmic sizes and depths by $t_0$ and
pass to limits. All the parameters used below are bounded after this
division by (1), (2) and $t_i\le z_i\le m_i$, except possibly $J_i$,
for which only the lower bound is needed. Thus (1), (2) hold exactly
for the limits, with
$$
 t_0=1,\qquad T=t_1\in[r,1/F],\qquad F\le t_{-1}\le1/T.
 \tag{3}
$$
We keep the original unscaled integers for exact vector identities.
Bounds on logarithms refer to their normalized limits or upper limits.

## 2. Integer identities

At depth $x$ write
$$
 P_i=(Q_i/2^{x-1},p_i),\qquad D_i=(u_i,r_i(x)),
$$
where $D_i$ is the wide dual pair in interval $i$ continued forward
by doubling its second entry at each unit depth.
At the first permitted depth $x_i$ after $t_i$, $x_i=t_i+o(t_i)$.
Here $P_i,P_{i+1},D_i$ are integral since (2) gives
$z_i/t_i\ge F(1+r)/M>1$. Also $z_{i+1}>z_i$ since $r>M$.
For $i=-1,0$ define
$$
 a_i=2^{x_i-z_i}\det(P_i,P_{i+1}),\qquad
 b_i=\det(D_i,P_i),\qquad d_i=\det(D_i,P_{i+1})
$$
at $x=x_i$. All three are odd integers. In particular
$a_i=v_i p_{i+1}-2^{z_{i+1}-z_i}v_{i+1}p_i$.
A mixed determinant is unchanged under a change of depth with the
indicated scalings. Write $E=\det(D_0,D_{-1})$ at $x=x_0$.
Expanding determinants using the approximation errors gives
$$
 \begin{aligned}
 \log |a_i|&\le m_{i+1}-f_i-z_i,\\
 \log |b_i|&\le C_i-f_i,\qquad
 \log |d_i|\le C_i-f_{i+1},\\
 \log |E|&\le C_0+x_0-2s_0 .
 \end{aligned}
 \tag{4}
$$
Here and below $\log 0=-\infty$. For $a_i$ the other term has
exponent $m_i-f_{i+1}-z_i<0$ by (1). For the two mixed
determinants the other exponents are $m_j-J_i<0$ for $j=i,i+1$
by (1). These terms are exponentially small before normalization,
so oddness gives the stated bounds and in particular
$z_0\le MT-F$. For $E$ use (1), $s_1\ge s_0$ and
$C_0\ge FT>1/r\ge C_{-1}$.

Put $\Delta_i=z_{i+1}-z_i$. Before normalization we have
$$
 u_i a_i-v_i d_i=-2^{\Delta_i}v_{i+1}b_i,\qquad
 u_0 d_{-1}-u_{-1}b_0+2^{z_0-x_0}v_0 E=0.
$$
Multiply the latter identity by $a_0 a_{-1}$ and substitute the
former identities. Thus the integer
$$
 W=v_0d_0d_{-1}a_{-1}
   -v_{-1}d_{-1}b_0a_0
   +2^{z_0-x_0}v_0 E a_0a_{-1}
$$
also satisfies
$$
 W=2^{\Delta_0} v_1 b_0 d_{-1}a_{-1}
   -2^{\Delta_{-1}}v_0 b_{-1} b_0 a_0.
$$
Both powers of two multiply odd integers. In normalized limits
$$
 \Delta_0-\Delta_{-1}
 \ge F((1+r)T+1+F)/M-2MT+2F>0.10,
$$
by (2), (3) and $z_0\le MT-F$, evaluating the decreasing affine
function at $T=1/F$. Therefore for all sufficiently late blocks
$v_2(W)=\Delta_{-1}$ exactly.

## 3. Archimedean contradiction

The following bounds concern the logarithm of each term of $W$
minus $\Delta_{-1}$, normalized as above. They are all strictly
negative. Write $C=C_0$. By (4) the first term gives at most
$$
 2m_0-2z_0+C-f_1+C_{-1}-f_0-f_{-1}
 \le 2M-2F(1+r)/M+1-Fr+g/r-F<-0.25.
$$
The second gives at most
$$
 \begin{aligned}
 m_{-1}+C_{-1}+C+m_1-3f_0-2z_0
 &\le (M+1)/T+C+MT-3F-2(F+C)/M\\
 &\le (M+1)/T+(M+F-2F/M)T-3F-2F/M<-0.007.
 \end{aligned}
$$
Here $C\ge FT$ and its coefficient is negative. The last expression
is convex in $T$, so it suffices to evaluate at $r$ and $1/F$.
Finally the third term gives at most
$$
 \begin{aligned}
 2m_0+C-2s_0+m_1-f_0-2z_0-f_{-1}
 &\le 2g+C+MT-F-2(F+C)/M-F^2\\
 &\le 2g+1+M/F-F-2(F+1)/M-F^2<-0.03,
 \end{aligned}
$$
using $C\ge FT$ again and maximizing the resulting increasing affine
function at $T=1/F$. All decimal inequalities use the exact rationals
$F=337/500$, $M=663/500$. Hence $|W|<2^{\Delta_{-1}}$ on all
sufficiently late blocks, contradicting its exact valuation.
