# A finite sign rule in the one-point case

Use the [block theorem](paired-intact-block.md) at a legal gap
and step $h$. In a block of $5Nh$ starts retain the references
with $C_i>500/B$ throughout, where $B=\ln m$. Suppose at least
one remains and $q=1$. Write $R=2N-1$. For either remote
length $K=L,m$ use
$$
 \begin{aligned}
 A^K_{r,i}(t)&=D_K^t(2r)-D_m^t(i),\\
 U^K_{r,i}(t)&=A^K_{r,i}(t)-D_\infty^t(2r)+D_\infty^t(i),\\
 g_i^K(t)&=\mathbb E_r\big[\cos(2\pi U^K_{r,i}(t))
                              -\cos(2\pi A^K_{r,i}(t))\big].
 \end{aligned}
$$
The original test is $K=L$. Retention is always tested at $L$.
For each retained $i$ the common real lift on the interior $J$
satisfies
$$
 x_{r,i}(t)=\operatorname{ctr}(A^K_{r,i}(t)-U^K_{r,i}(t))
           =2^{t-u}(2^{2rh}-2^{ih})\beta=O(2^{-8h})
$$
by [the one-point formula](paired-intact-block.md#4-the-one-point-case).
Here $\operatorname{ctr}$ takes the representative in $[-1/2,1/2)$.

**Theorem.** Put $M=\lceil m^2\exp(\sqrt B)\rceil$.
For every $t\in J$, $K=L,m$ and retained $i$, let
$$
 j=\min\{l\ge0:A^K_{R-l,i}(t)\notin\tfrac12\mathbb Z\}.
$$
Then $j<M$. In fact every interval of $M$ rows contains
$\gg M$ such rows. Except possibly on the final $2Mh=o(Nh)$
starts of $J$,
$$
 \begin{aligned}
 \operatorname{sgn}g_i^K(t)
   &=\operatorname{sgn}\big(\beta\sin(2\pi A^K_{R-j,i}(t))\big),\\
 N|g_i^K(t)|&\ge 2^{-2Mh-m}|x_{R,i}(t)|\ge |x_{R,i}(t)|^2.       \tag{1}
 \end{aligned}
$$
Only the sign of one real number is needed in addition to
the finite dyadic data. A zero value of $\beta$ would force
rationality and is still possible.

## 1. Escaping the half-integer grid

Write $B=\ln m$, $P=m/10$, $Y_K=X2^{-K}$. Take $r$ uniform
over any $M$ consecutive rows at a fixed $t$. At the four columns
of the remote omission put
$$
 n_{v,w,d}=t+2rh+vh+wG+K+1+d,\quad d\ge0,\quad v,w\in\{0,1\}.
$$
Give a prime $p>P$ dividing this input the cost
$(\ln(p/P)+d\ln2)/\sqrt B$. In one prescribed column ask for
a single hit with cost in $(.27,.28)$ and no other hit anywhere
through cost $.35$. The probability has a fixed positive lower
bound. In fact, by the [first-prime count](paired-intact-point.md#2-the-sign-of-the-last-omitted-row)
the mean for the prescribed hit count tends to
$\lambda=(.28^2-.27^2)/(2\ln2)$, and that for all the hits
through $.35$ tends to $\Lambda=2(.35)^2/\ln2<1$.
The sites are distinct by the choice of $p_*$. After discarding
primes with possible multiple labels as in
[the collision estimate](paired-poisson.md#3-which-primes-can-have-two-labels),
which changes these means by $o(1)$ and costs $o(1)$ in
probability, the mean number of ordered pairs of a prescribed
hit and another hit is at most $\lambda\Lambda+o(1)$.
Indeed all two-prime CRT rounding errors cost
$O(Bm^2 e^{.7\sqrt B}/M)=o(1)$.
Subtracting and excluding any discarded hit gives the lower bound
$\lambda(1-\Lambda)+o(1)$.

The winning site contributes with its column sign and magnitude
at least $\gg Y_K e^{-.28\sqrt B}/(mB)$ by
$V(n)\ge\varphi(n/p)\gg n/(p B)$. Its prime in the elementary
upper bound contributes at most $O(Y_K e^{-.27\sqrt B}/m)=o(1)$
since $Y_K\le 2m e^{\sqrt B/4}$. The unsigned upper bound for
all costs over $.35$ has expectation
$$
 \ll Y_K\left(\frac{(1+\sqrt B)e^{-.35\sqrt B}}m
              +\frac B M+\frac1{p_*}+2^{-3m}\right).
$$
Indeed at a site the expected reciprocal sum over hit primes
above $Z\ge P$ is $O(1/Z+B/M+1/p_*)$, by counting multiples
and using the reciprocal prime bound through $4X$. Apply it at
$\max(P,P e^{.35\sqrt B}2^{-d})$, sum with weights $2^{-d}$
through $3m$ and bound the rest geometrically. Thus the
remainder is negligible relative to the winning lower bound
outside $o(1)$ of all rows.

Doing this for two opposite column signs gives remote tails of
both signs, of absolute values $o(1)$ but $>m^{-2}$.
The actual row angles differ by the same amount up to
$O(2^{-8h})$ and a possible common sign, modulo one, because
the reference cancels. If any row in one group has half-integral angle,
no row in the other group can have one. Each group contains
$\gg M$ rows. This proves the claim.

## 2. The first nonzero sine

Suppose $\beta\ne0$ and put $x=x_{R,i}(t)$. Since $t+2Mh\in J$,
$|x|\ll2^{-2Mh-8h}$. With $x_l=x_{R-l,i}(t)$
the formula for the real lifts gives
$$
     \tfrac12\,2^{-2lh}\le x_l/x\le 2\cdot 2^{-2lh}.
$$
Taylor expansion at the **actual** angles, with
$\sum_l x_l^2\ll x^2$, now gives
$$
  Ng_i^K(t)=2\pi x_j\sin(2\pi A^K_{R-j,i}(t))
                      +O(2^{-2h}|x_j|+x^2).
$$
The nonzero sine has absolute value at least $4\cdot2^{-m}$
since the grid is $2^{-m}\mathbb Z$. As $j\le M-1$,
$|x|^2/|x_j|\ll2^{-10h}$. This proves (1). For $\beta=0$
it follows immediately from phase equality.
