# A shorter interval for binary subset sums

Use the notation of [the binary subset sum theorem](binary-sums.md),
including $B=K+3$, $I=[B,N]\cap\mathbb Z$ and
$$
 V_n=(a_n,2^{-K}W_n)=(a_n,t_n-2^{-K}t_{n+K}).
$$
Here $N$ may depend on $K$. Logarithms without a base are natural.

**Theorem.** There is an absolute constant $C$ such that the
irrational-case conclusions of the binary subset sum theorem hold
for
$$
 K^{5/3}(\log K)^C\le N\le K^A
 \tag{1}
$$
for any fixed $A>5/3$. In particular one may take
$N=\lceil K^{5/3+\epsilon}\rceil$ for any fixed $\epsilon>0$.
The same good depths as in equation (9) of that proof work.
Thus for irrational $S$ the binary sums fill every integer pair
in any fixed central contraction in the scaled coordinates, along
unbounded depths in any prescribed increasing sequence with bounded
successive ratios. For irrational $S$ of finite irrationality exponent
every sufficiently large depth works. On the good depths,
$$
 |\mathcal S_K|=(1+o(1))2^K\operatorname{area}(Z_K).
$$
In particular the ternary test with **exact** current pairing one
and weighted future sum zero is equivalent to irrationality on this
shorter support. The rational-side count from Section 4 of the
binary theorem holds even for $(1+\sigma)K\le N=o(2^{K/2})$ with
any fixed $\sigma>0$.

The key change is to integrate over the two small frequency
coordinates before estimating the error from the first binary
digits. A smooth cutoff gives a third, periodic kernel. The first
digits move the two ordinary coordinates by $O(K^2)$ and the
periodic phase by $O(2^{-K}K^2)$ after its binary part is removed.
These displacements are small on the scales of all three kernels.
We prove the needed estimates uniformly in their centers.

## 1. Frequency localization

Let $J=[\lceil N/2\rceil,N]\cap\mathbb Z$. For torus coordinates
$(\gamma,\theta)\in(\mathbb R/\mathbb Z)^2$, set
$$
 \mathcal E=\sum_{n\in J}\|\gamma a_n+\theta W_n\|^2,
$$
where $\|\cdot\|$ is distance to the nearest integer. For every
fixed $D>0$, if $\mathcal E\le DK$, we have a lift
$$
 \gamma\equiv m/2+g\pmod1,\qquad
 2^K\theta=m/2+\beta,\qquad
 |g|+|\beta|+|\theta|\ll_D
 (\log N)^{C_0}\sqrt K\,N^{-3/2},
 \tag{2}
$$
for an integer $m$, with $|\theta|\le1/2$ and an absolute $C_0$.

Indeed, put $L=\log N$. Applying $2-E$ as in
[Section 1 of the binary theorem](binary-sums.md#1-three-shifted-rows-and-the-low-frequencies)
gives energy at most $9DK$ on $[N/2,3N/4]$ for the three shifts
$0,1,K+1$ with coefficient vector
$(2\gamma,2^K\theta-\gamma,-\theta)$. Reduce its entries modulo
one into $[-1/2,1/2]$ and call the resulting vector $\xi$.
First $|\xi|\le L^{O(1)}K^{-1/4}/N$. To verify this, use
[the cube argument, Sections 2 and 3](cube.md#3-removing-rational-frequencies)
with $Y=N$ and both parity bands inside $[N/2,3N/4]$. In its
equation (3) the sum of squared distances on the prime side is
$\ll_D K L^{O(1)}$. With tolerance $\tau=K^{-1/4}$ the number of
exceptions is $\ll_D K^{3/2}L^{O(1)}$, negligible beside $N/L^{O(1)}$
by (1). The close-pair count there gives for each coordinate a
rational approximant of denominator $L^{O(1)}$ with error
$\le L^{O(1)}\tau/N$. Explicitly, for the multiplier $B_i\xi_i$
of that equation take a gap $h\le L^{O(1)}$ between two good
integers and write $B_i\xi_i=b/h+\Delta$ with
$|h\Delta|\le 2\tau$. For $\Delta\ne0$ the same count bounds the
number of good integers by
$$
 O(Nh\tau+1+\tau/|\Delta|).
$$
The first two terms are negligible. Taking a common denominator
and using the isolated prime classes of that proof excludes any
nonintegral rational coordinate, since the error per row is
$\le L^{O(1)}\tau=o(1/L^c)$ for every fixed $c$, and
$N/L^{O(1)}\gg DK$ with ratio tending to infinity.

Thus the reduced phases are $o(1)$ in absolute value and the energy
is now a sum of ordinary squares. The three-coordinate real Gram
bound in [equation (5) of the cube argument](cube.md#3-removing-rational-frequencies)
gives
$|\xi|\ll_D L^{C_0}\sqrt K\,N^{-3/2}$.
This yields (2), since $2\gamma$ is close to an integer and
$2^K\theta-\gamma$ is close to an integer. We also use
$$
 \sum_{n\in J}(w\cdot V_n)^2\gg N^3 |w|^2,\qquad
 |V_n|\ll N\quad(n\in I).
 \tag{3}
$$
This is equation (6) of the binary theorem. Its proof by the two
parity classes and $2-E$ works unchanged since $K=o(N)$.
In particular the centered sum of the segments for $J$ contains
a ball of radius $\gg N^2$.

Put
$$
 R=(\log N)^{C_0+1}\sqrt K\,N^{-3/2},\qquad M=2^K R.
$$
Choose the absolute $C$ in (1) large enough that
$$
 K^2 R=o(1),\quad NR=o(1),\quad RN^{3/2}\to\infty,
 \quad M\to\infty,\quad 2M\le 2^K/K^2.
 \tag{4}
$$
For instance any $C>2(C_0+2)$ suffices. The last two conditions
also use the polynomial upper bound and $K^2R=o(1)$.

## 2. Smooth cutoffs and the first digits

Write $e(x)=\exp(2\pi i x)$. Fix an even real smooth function
$\psi$ valued in $[0,1]$, equal to one on $[-1,1]$ and zero outside
$[-2,2]$. Define
$$
 L_R(a,b)=\int_{\mathbb R^2}\psi(g/R)\psi(\beta/R)
                        e(ga+\beta b)\,dg\,d\beta,
 \qquad
 P_M(t)=\sum_{m\in\mathbb Z}\psi(m/M)e(mt).
$$
For $j=0,1$, with the zeroth derivative the function itself,
$$
 \begin{aligned}
 |\nabla^j L_R(a,b)|&\ll R^{2+j}(1+R|(a,b)|)^{-5},\\
 |P_M^{(j)}(t)|&\ll M^{1+j}(1+M\|t\|)^{-5}.
 \end{aligned}
 \tag{5}
$$
The first estimate follows by scaling and integration by parts.
For the second use the trivial bound when $M\|t\|\le1$ and
otherwise difference the coefficients $(2\pi i m)^j\psi(m/M)$
five times. Their fifth differences have absolute sum
$O(M^{1+j-5})$ and $|1-e(t)|\gg\|t\|$.

Take $A_0>1$ and a good depth from
[equation (9) of the binary theorem](binary-sums.md#2-cancellation-from-the-first-binary-digits),
so with $\alpha=2^{K+1}S$,
$$
 \|l\alpha\|\ge 2^{-A_0K}\qquad(1\le l\le 2^K/K^2).
$$
As proved there, such depths have the stated sequence and uniformity
properties with a suitable fixed $A_0$. Put
$F=\lceil A_0K\rceil+\lceil3\log_2 K\rceil$ and
$I_0=[B,B+F-1]\cap\mathbb Z$. Use independent fair digits on
$I_0$, so $U=\sum_{n\in I_0}2^{n-B}y_n$ is uniform on the
integers in $[0,2^F)$. By (4) the points $m\alpha$ for
$|m|\le2M$ are at distance at least $2^{-A_0K}$ from zero when
$m\ne0$, and are pairwise separated by this much for large $K$,
since actually $4M\le 2^K/K^2$ by $K^2R=o(1)$. Consequently
$$
 \sum_{0<|m|\le2M}|\mathbb E_U e(m\alpha U)|
 \le\sum_{0<|m|\le2M}\frac{2^{-F}}{2\|m\alpha\|}
 \ll 2^{A_0K-F}K=o(1)
$$
by a harmonic sum. Uniformly in real $t$ we have
$$
 \mathbb E_U P_M(t+\alpha U)=1+o(1),\qquad
 \mathbb E_U M(1+M\|t+\alpha U\|)^{-5}\ll1.
 \tag{6}
$$
For the second assertion let $l=\lfloor M/4\rfloor$. The Fejér
kernel $l^{-1}|\sum_{h=0}^{l-1}e(hx)|^2$ has coefficients of
absolute value at most one and constant term one. Thus its average
at $x=t+\alpha U$ is $1+o(1)$ by the same estimate. It is
$\gg M$ on $\|x\|\le1/M$, so the probability of any arc of
length $1/M$ is $O(1/M)$. Sum over consecutive such arcs on either
side of zero to obtain (6).

## 3. A bound for the remaining digits

For an integer target $(u,v)$ in the prescribed contraction, take
independent Bernoulli digits on $I\setminus I_0$ with probabilities
in $[\eta/4,1-\eta/4]$ such that
$$
 X=\sum_{n\in I\setminus I_0}y_n V_n-(u,2^{-K}v)
 \quad\text{satisfies}\quad\mathbb E X=0.
$$
In fact the contraction gives probabilities in $[\eta/2,1-\eta/2]$
on all of $I$. Discarding the low block from this mean costs
$O_{A_0}(K^2)$ since $|V_n|\ll n+2$. Change the probabilities on
$J$ by at most $\eta/4$ to compensate, using (3), $K=o(N)$ and
$J\cap I_0=\varnothing$. The fair low digits are independent of
$X$. The mean of the remaining digits alone equals the target.

For $|g|,|\beta|\le2R$, (3) and $RN=o(1)$ give
$$
 |\mathbb E e(gX_1+\beta X_2)|
 \le \exp(-c_\eta N^3(g^2+\beta^2)).
 \tag{7}
$$
Indeed all scalar products with $V_n$ are $o(1)$ and we can use
the ordinary Bernoulli bound from Section 3 of the binary theorem.
We need two consequences,
$$
 \mathbb E(1+R|X|)^{-5}\ll_\eta R^{-2}N^{-3},
 \qquad \mathbb E L_R(X)\gg_\eta N^{-3}.
 \tag{8}
$$
For the first, any square of side $1/R$ has probability
$O_\eta(R^{-2}N^{-3})$. To see this, center at the square's
center and majorize the indicator up to a constant by
$$
 \prod_{i=1}^2\left(\frac{\sin(\pi R x_i)}{\pi R x_i}\right)^2.
$$
Each factor is the Fourier transform of the triangular density
$R^{-1}(1-|g|/R)_+$, as follows by convolving two uniforms.
Integrate (7) against these densities. Summing the square bound
with the decaying weight proves the first estimate.

For the second estimate, integrate the characteristic function
against the two cutoffs defining $L_R$. On the disk
$|(g,\beta)|\le N^{-3/2}\log N$ these cutoffs equal one, and the
centered Bernoulli expansion gives the characteristic function as
$$
 \exp\left(-2\pi^2\sum_{n\notin I_0,\ n\in I}
       p_n(1-p_n)((g,\beta)\cdot V_n)^2+o(1)\right).
$$
Here $p_n$ are the chosen probabilities. The cubic remainder is
$O(N^{-1/2}(\log N)^3)$ by (3). The real part is positive on the
disk and bounded below on its concentric disk of radius $N^{-3/2}$.
The integral outside the larger disk is $o_\eta(N^{-3})$ by (7).
This proves (8).

## 4. Integrating before estimating the perturbation

The probability of the target is the torus integral of
$$
 \mathbb E\,e\left(
 \gamma\Big(\sum_I y_n a_n-u\Big)+
 \theta\Big(\sum_I y_n W_n-v\Big)\right).
$$
Its integrand has modulus $\le\exp(-c_\eta\mathcal E)$, using
the digits on $J$. Choose $D$ large enough that the contribution
of any subset of $\mathcal E>DK$ is $o(2^{-K}N^{-3})$ in absolute
integral. In the lifted coordinates of (2) insert the cutoff
$$
 \psi(g/R)\psi(\beta/R)\psi(m/M),
 \qquad \gamma=m/2+g\bmod1,\quad
 \theta=2^{-K}(m/2+\beta).
$$
Set it to zero outside the indicated boxes. The boxes for distinct
$m$ have disjoint $\theta$ intervals since $4R<1/2$, and all lie
inside $|\theta|<1/2$ by (4). The cutoff equals one wherever
$\mathcal E\le DK$ by (2) and the spare logarithm in $R$.
It takes values between zero and one elsewhere, so the change in
the integral is $o(2^{-K}N^{-3})$.

Define
$$
 Y=\sum_{n\in I_0}y_n V_n,\qquad
 T=(X_1+X_2)/2,\qquad
 h(U)=-2^{-K-1}\sum_{n\in I_0}y_n t_{n+K}.
$$
We have $|Y|\ll_{A_0}K^2$ and $|h(U)|\ll_{A_0}2^{-K}K^2$.
By $a_n+t_n\equiv2^{n-1}S\pmod2$,
$(Y_1+Y_2)/2\equiv\alpha U+h(U)\pmod1$.
The Jacobian for each $m$ is $2^{-K}$. Integrating in
$g,\beta$ and summing in $m$ gives the cutoff integral **exactly** as
$$
 2^{-K}\mathbb E\left[L_R(X+Y)
                  P_M(T+\alpha U+h(U))\right].
 \tag{9}
$$
The use of a lift modulo one in $\gamma$ is legitimate since
$X_1+Y_1$ is an integer.

Conditional on $X$, estimate (9) by replacing $Y,h(U)$ by zero
inside the two kernels. By (4),
$R|Y|+M|h(U)|\ll_{A_0}RK^2=o(1)$ uniformly. By (5) and the mean
value theorem the change in the product is at most
$$
 O_{A_0}(RK^2)\,R^2(1+R|X|)^{-5}\,
          M(1+M\|T+\alpha U\|)^{-5}.
$$
Indeed each decaying weight is comparable along the short displacement
to its value at the start. By (6) and then (8) the expected change
is $o(N^{-3})$. The remaining expectation is
$\mathbb E L_R(X)+o(N^{-3})$ by (6), since
$\mathbb E|L_R(X)|\ll N^{-3}$ by (5) and (8). It is positive
and $\gg_\eta N^{-3}$ by (8). Restoring the Jacobian and the
discarded integral proves positive target probability for all
sufficiently large good depths.

This proves the interior assertion. For the count use the lattice
$\mathbb Z\times2^{-K}\mathbb Z$ of covolume $2^{-K}$ in the
scaled plane. Its fundamental rectangles have bounded diameter.
By the inball from (3), the relative counting error on $Z_K$ or
any fixed contraction is $O_\eta(N^{-2})$ by tiling and convexity.
The filled contraction has area $(1-\eta)^2\operatorname{area}(Z_K)$.
Let $\eta$ decrease to zero. The ternary conclusion and its
converse are unchanged from the binary theorem since $N^2=o(2^K)$.

## 5. Rationality

Suppose $S=p/(2^v q)$ in lowest terms with $q$ odd. Use the integer
columns $U_n=(a_n,qt_n,qt_{n+K})$ of
[Section 4 of the binary theorem](binary-sums.md#4-the-binary-subset-sums-under-rationality).
For $(1+\sigma)K\le N=o(2^{K/2})$ choose fixed
$1/(1+\sigma)<a<b<1$. Then $[aN,bN]\subseteq[B,N-1]$ for all
sufficiently large $K$, and $K+1\le N$. The operation $2-E$
on these columns gives the same three coefficients
$(2\gamma,q\beta-\gamma,q\theta)$ on the three shifts as there.
Use the cube proof on the two parity bands in $[aN,bN]$.

In detail, the real Gram lower bound remains $N^{3-o(1)}$ by
[equation (5) of the cube proof](cube.md#3-removing-rational-frequencies)
and invertibility of the coefficient transformation. For the
rational-side energy threshold $(\log N)^2$, applying $2-E$ costs
a factor of at most nine. The localization in equation (6) of
the cube proof therefore places the three transformed frequencies
within $N^{-3/2}(\log N)^{O(1)}$ of integers. The fixed factor
nine is harmless in its proof, merely multiplying the exceptional
count after its equation (6) by a constant. Thus the distance to
a candidate dual point $\xi_*$ of the binary theorem is
$O_q(N^{-3/2}(\log N)^{O(1)})$. The per-column perturbation is
$N^{-1/2+o(1)}$, small enough both to exclude the nondual points
and to give an $o(1)$ cubic remainder on translating to the origin.
The remaining Fourier and lattice count arguments there apply
without change. In particular the projection is injective because
the third-coordinate range is $O_q(N^2)=o(2^K)$. We obtain
$$
 |\mathcal S_K|=(1+o(1))
 \frac{\operatorname{vol}_3(\sum_{n\in I}[0,U_n])}{2q}
 =N^{6+o(1)}.
$$
The rational and irrational statements are conditional. Neither
establishes which regime holds for $S$.
