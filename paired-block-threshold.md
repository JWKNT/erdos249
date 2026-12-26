# Disjoint interpolation up to the scale of the absolute tail

Use the notation and inverse estimate (3) of [the block interpolation argument](paired-block-interpolation.md).
Keep the strict pair, its original odd pairing and the signs within
each comparison. Let $m$ be the bit length of $X$, $B=\ln m$ and
fix $0<\theta\le1$. Define
$$
 (n_*,A_*)=
 \begin{cases}
 (X^\theta,X/B),&\theta<1,\\
 (X/m,X B/(m\ln B)),&\theta=1,
 \end{cases}
 \qquad D_*=n_* A_* .
$$
Constants may depend on $\theta$ and a fixed upper bound for the
number $s$ of blocks. Assume the gap condition (2) of the block interpolation
argument for $d=s+2$.

## 1. The bound

For any partition $0=b_0<b_1<\cdots<b_s=M$ let $l_j=b_j-b_{j-1}$,
$$
 W_0(t)=P_0(t),\qquad
 W_j(t)=\sum_{b=b_{j-1}+1}^{b_j}2^{b_j-b}P_b(t)\quad(1\le j\le s).
$$
There is a constant $c>0$ such that whenever
$$
 2^M+|z_0|+\sum_{j=1}^s 2^{-l_j}|z_j|\le c D_*                 \tag{1}
$$
the integral target $z$ is attained by
$$
          \sum_{t\in I} y_t W(t)=z,\qquad y_t\in\{-1,0,1\}.
$$
The support has size at most $X^\theta$. All eight input intervals
per selected start are disjoint throughout the support, even if
extended to $[0,2m]$ in the local offset.

In particular one may prescribe the current sum one and cancel all
the weighted blocks at lengths through
$$
 M=
 \begin{cases}
 (1+\theta)m-\log_2 B-O(1),&\theta<1,\\
 2m-2\log_2m+\log_2 B-\log_2\ln B-O(1),&\theta=1 .
 \end{cases}                                                    \tag{2}
$$
Section 6 proves the matching upper bound $O(D_*)$ on the total
absolute size of an individual slot over such disjoint supports.
Thus (2) reaches within a bounded number of slots of the threshold
for a vanishing tail by absolute values. It does not cross it.
In fact the same target $(1,0,\ldots,0)$ permits a prescribed odd
integer as the combined infinite tail to within
$X^{-\theta/2+o(1)}$ at those lengths. Section 7 proves this,
allowing a constant in (2) depending on that integer.

## 2. Many large individual coordinates

Use the $d$-vector
$$
        v(t)=(P_0(t),P_1(t),P_{b_1+1}(t),\ldots,P_{b_s+1}(t)).
$$
The offsets are in $[0,2m]$ by (1) at large scales. Recall
$P_b(t)=\tfrac12\Delta_G\Delta_h\Delta_R V(t+ih+b)$, so each
coordinate involves eight arguments $t+a$. The $8d$ offsets $a$
are distinct by the disjoint-list construction.
For each coordinate $j$ we construct a pool of adjacent pairs
$(t,t+1)$ in $I$ satisfying
$$
       |v_j(t)|\ge c_1 A_*,\qquad
       \sum_{i\ne j}|v_i(t)|\le c_1 A_*/2.                      \tag{3}
$$
Here and below the pairs are **candidates**. We will use at most
one member of each pair as an actual start.

Choose one of the eight offsets $a$ in coordinate $j$. From the
primes in $[C m,2C m]$ exclude every divisor of $a-a'$ for any
other offset. At most $O_d(m/B)$ primes are lost by the size of
the differences, so $C$ can be fixed large enough to leave
$\asymp m/B$ primes by the prime number theorem. Write $\mathcal P$
for these primes. For a subset $U\subseteq\mathcal P$ of size $k$
require $D_U=\prod_{p\in U}p\mid t+a$. We use
$$
 \begin{cases}
 k=\lfloor \gamma (\ln X)/(2B)\rfloor,
       \quad 0<\gamma<\min(\theta,1-\theta)/10,&\theta<1,\\
 k=\lfloor B/(8\ln B)\rfloor,&\theta=1 .
 \end{cases}
$$
In the first case take any one such subset, decreasing $\gamma$
if necessary, so $D_U\le X^\gamma$. In the second case take all
such subsets, for which $D_U=X^{o(1)}$.

A fixed positive fraction of each progression satisfies (3).
Indeed, with $P=m/10$ and $F_P(x)=\prod_{p\le P,p\mid x}(1-1/p)$
the mean of $-\ln F_P(t+a)$ is bounded, by counting divisibility
on the progression. In detail each $p\le P$ has probability
$1/p+O(D_U/X)$, with weight at most $2/p$.
Thus $F_P(t+a)$ exceeds a fixed positive constant on at least
three quarters of it. On that event the identity
$V(x)=x F_P(x)-\mathbf1_{(x,\prod_{p\le P}p)=1}-\varphi(x)$
gives
$$
  V(t+a)\gg X(1-(1-1/(2Cm))^k)\gg Xk/m\asymp A_*.
$$
At each other argument the prescribed primes cannot occur.
By $V(x)\le x\sum_{p>P,p\mid x}1/p$ the mean there is
$O(X/(mB)+D_U B)=o(A_*)$, using partial summation of the prime
counting bound and the reciprocal prime sum. Markov's inequality
proves the claim. We may further require that exactly the primes of
$U$ from $\mathcal P$ divide $t+a$, since additional hits cost
$O(1/B+(m/B)D_U/X)=o(1)$.

The resulting pools have size $\gg X^{1-\gamma}$ for $\theta<1$,
and $\asymp X\lambda$ for $\theta=1$, where
$$
      \lambda=\sum_{|U|=k}1/D_U=m^{-1/4+o(1)} .
$$
Indeed the sum is bounded between
$\binom{|\mathcal P|}{k}(2Cm)^{-k}$ and
$\binom{|\mathcal P|}{k}(Cm)^{-k}$, giving this exponent by
$\ln k!=k\ln k+O(k)$. For different coordinates denote the
corresponding sums by $\lambda_j$.

Join starts by an edge if their extended input intervals intersect.
This graph has degree $O(m)$ since the differences causing conflict
lie in a bounded number of intervals of length $O(m)$. Two candidate
pairs conflict if they share a start or if any members are joined.
This still restricts differences to a bounded number of intervals of
length $O(m)$. In the case $\theta=1$ the number of conflicting
ordered pairs between pools $j,j'$ is
$$
                         O(m X\lambda_j\lambda_{j'}).             \tag{4}
$$
For disjoint prescribed prime sets this follows by summing the CRT
bound $O(X/(D_U D_{U'}))$ over the differences. For intersecting
sets, fix the first member $t$ and one of its $k$ primes. That prime
forces the difference into one residue class, allowing only $O(1)$
possibilities. The resulting $O(k X\lambda_j)$ is absorbed in (4).

## 3. Removing exceptional starts for all small-energy frequencies

Write $W(t)$ as a column and let $D$ be the integer matrix satisfying
$$
       2W(t)-W(t+1)=D v(t).
$$
Its action on a column $(a,c_0,\ldots,c_s)$ is
$(2a-c_0,2^{l_1}c_0-c_1,\ldots,2^{l_s}c_{s-1}-c_s)$.
The kernel is generated over the reals by
$g=(1,2,2^{b_1+1},\ldots,2^{b_s+1})$.
Every integral vector perpendicular to $g$ lies in $D^{\mathsf T}
\mathbb Z^{s+1}$ by solving from the last coordinate backwards.

Fix $\kappa=\theta/30$, $H_0=X^{1-\theta} m^{12}$.
There is a set $J\subseteq I$ obtained by deleting at most
$O(m H_0 X^{4\kappa})$ points with the following properties.
For each $\zeta\in[-1/2,1/2]^{s+1}$ with
$$
    \sum_{t\in J}\|\zeta\cdot W(t)\|^2\le H_0,                    \tag{5}
$$
write $r_\zeta(t)$ for its centered fractional part. Then
$$
 \max_{t\in J}|r_\zeta(t)|\le X^{-\kappa},
 \qquad D^{\mathsf T}\zeta=h_\zeta+\eta_\zeta,
 \quad h_\zeta\in\mathbb Z^{s+2},\quad
 |\eta_\zeta|\le X^{-1-\theta/3}.
                                                                    \tag{6}
$$
On pairs inside $J$,
$$
    2r_\zeta(t)-r_\zeta(t+1)=\eta_\zeta\cdot v(t).               \tag{7}
$$
Moreover the real span $\mathcal F$ on $J$ of all these centered
rows and all ordinary rows of $W$ has dimension $O(m)$.

Start with $J=I$. For a frequency under (5) use the nearest
integer vector $h_\zeta$ in (6) and mark the integer
$g\cdot h_\zeta$. If any such integer lies outside the set of
signed sums with coefficients $0,\pm1$ of the previously recorded
integers, record it and the corresponding frequency. Remove every
point where this frequency's centered row exceeds $X^{-2\kappa}$
in magnitude. Each step costs at most $H_0 X^{4\kappa}$ points.
Through the first $10m$ steps the energy over the full interval
for any frequency under consideration is $\ll m H_0 X^{4\kappa}$.
Apply the inverse estimate of the block interpolation argument (3) to
$2\zeta\cdot W(t)-\zeta\cdot W(t+1)$, whose energy is at most
ten times this, to get the second bound of (6) with room to spare.
The estimate allows shortening by one point.

Each recorded integer has magnitude
$|g\cdot\eta_\zeta|=O_d(X^2)$ since $Dg=0$. The subset sums
are distinct by the selection rule. Thus the process ends before
$10m$ steps, since $2^{10m}$ exceeds the number of integers of
magnitude $O_d(mX^2)$. On stopping, the marked integer of any
frequency under (5) is a signed sum of the recorded ones.
Subtract the same combination of their frequencies, obtaining
$\zeta'$ with
$D^{\mathsf T}(\zeta'-u)=O_d(m X^{-1-\theta/3})$ for some
$u\in\mathbb Z^{s+1}$ by perpendicularity to $g$. Solving from
the first coordinate gives
$$
 |\zeta'_0-u_0|+\sum_{j\ge1}2^{l_j}|\zeta'_j-u_j|
                         \ll_d m X^{-1-\theta/3}.
$$
Thus on the surviving set the centered row equals the signed
sum of the recorded centered rows plus $(\zeta'-u)\cdot W$,
the latter being $O_d(m X^{-\theta/3})$. Indeed the sum has
magnitude at most $10m X^{-2\kappa}+O_d(mX^{-\theta/3})$
which is smaller than $X^{-\kappa}$ and ensures no wrap.
This proves (6) and the dimension bound. Now (7) follows
since the difference is integral and both sides are $o(1)$.

## 4. A disjoint sample for both large and small energies

We select an independent set $T\subset J$ of at most $X^\theta$
starts. It will have both properties
$$
 \begin{aligned}
 \sum_{t\in J}\|\zeta\cdot W(t)\|^2>H_0
 &\implies\sum_{t\in T}\|\zeta\cdot W(t)\|^2\gg m^8,\\
 f\in\mathcal F&\implies
      \sum_{t\in T}|f(t)|\gg D_* |K(f)|_\infty .                  \tag{8}
 \end{aligned}
$$
Here $K(f)$ is the unique vector satisfying
$2f(t)-f(t+1)=K(f)\cdot v(t)$ on every adjacent pair in $J$.
Existence follows by (7) and the definition of $D$.
For uniqueness each pool from Section 2 still has almost all its
pairs after trimming, and a pair in the pool of a largest
coordinate of $K$ satisfies $|K\cdot v(t)|\ge c_1 A_* |K|_\infty/2$
by (3). Thus $K$ is well defined and linear.

For the first property mark vertices of $J$ independently with
probability $\rho=c_2\min(X^{\theta-1},1/m)$, with $c_2$ a small
constant, and retain isolated marked vertices. Each indicator
$Y_t$ of retention has mean at least $\rho/2$. The square of the
conflict graph has a greedy coloring using $L=O(m^2)$ colors,
with independence within each color. For weights $0\le a_t\le1$,
Hölder's inequality on the colors gives
$$
 \mathbb E\exp(-\textstyle\sum a_t Y_t/L)
 \le \exp(-\rho\textstyle\sum a_t/(4L)),
$$
by $1-e^{-a}\ge a/2$ on this range. Hence the probability of
a retained total below $\rho\sum a_t/8$ is at most
$\exp(-\rho\sum a_t/(8L))$. For the squared distances in (8)
use a mesh $X^{-10}$ grid on the unit cube at which the total
on $J$ is at least $H_0/2$ before sampling. There are
$\exp(O_d(m))$ grid points and the failure exponent is
$\gg m^9$. Passing off the grid costs $o(1)$ in either sum by
$|W_j|\ll X^3$. Thus the first property holds with probability
$1-o(1)$.

For $c_2$ sufficiently small we may simultaneously require at most
$X^\theta/3$ retained points and that fewer than half the pairs
in each pool conflict with the retained points. Indeed a fixed
pair has probability at most $O(m\rho)$ of any mark at either
member or their neighbors, so Markov's inequality and the fixed
number of pools suffice.

From the remaining pairs one may take $\lfloor c_3 n_*\rfloor$
in each pool with no conflicts between any two, for a small
constant $c_3>0$. For $\theta<1$ each choice costs $O(m)$ other
pairs and each pool has $\gg X^{1-\gamma}$ pairs.
For $\theta=1$ use (4). Discard in pool $j$ every pair with
more than $C' m\lambda_{j'}$ conflicts in any pool $j'$.
By (4) only a small fraction is discarded for a large fixed $C'$.
Now each choice costs $O(m\lambda_{j'})$ pairs from a remaining
pool of size $\gg X\lambda_{j'}$, giving the assertion greedily.

Add to $T$ just one member of each chosen pair, selected independently
and uniformly, reducing $c_3$ to respect the total size.
In every pool and simultaneously for all $f\in\mathcal F$ it is
possible to select the member with larger $|f|$ on at least a
quarter of the pairs, breaking ties in favor of the first member.
Indeed the signs of $f(t)\pm f(t+1)$ on the chosen pairs determine
these preferences. There are only $\exp(O(m^2))$ sign patterns.
To see this in dimension $h'=O(m)$, select at most $h'$ independent
linear equations defining the common zero subspace of the vanishing
forms. There are $X^{O(h')}$ choices. On that subspace the strict
sign regions number at most $\sum_{j\le h'}\binom{O(X)}j$, by adding
one hyperplane at a time and bounding the new regions by the
regions on the added hyperplane. The binomial lower tail
$\exp(-\Omega(n_*))$ for each pattern therefore allows the union
bound. In a pool of a largest coordinate of $K(f)$ the larger
absolute value is at least $c_1 A_* |K(f)|_\infty/6$ by (3).
This proves the second property of (8).

## 5. Exact targets at the larger scale

Choose $c_0$ of the parity of $z_0$ nearest to
$\sum_{j=1}^s2^{-b_j}z_j$, and put $c_j=2^{l_j}c_{j-1}-z_j$.
Then
$$
 z'=((z_0+c_0)/2,c_0,\ldots,c_s),\qquad Dz'=z,
 \qquad |c_j|\le 2^M+\sum_{a>j}2^{-l_a}|z_a|.
$$
In particular $z'$ is integral and $|z'|_1\ll_d c D_*$.
By (8) for small enough $c$ the linear functional
$f\mapsto K(f)\cdot z'$ is bounded by
$\tfrac14\sum_{t\in T}|f(t)|$. It therefore factors through the
restriction to $T$. By extending the functional in the $\ell^1$
norm there are real numbers $|\mu_t|\le1/4$ with
$$
               \sum_{t\in T}\mu_t f(t)=K(f)\cdot z'
                           \qquad(f\in\mathcal F).
$$
In particular $\sum_T\mu_t W(t)=z$. Crucially, for every frequency
in (5) we also have
$$
    \sum_{t\in T}\mu_t r_\zeta(t)=\eta_\zeta\cdot z'
                   \equiv \zeta\cdot z\pmod1,                 \tag{9}
$$
using the integrality of $h_\zeta$ and $z'$. The small frequencies
may wrap in the original coordinates.

Take independent $y_t$ with probabilities $1/4\pm\mu_t/2$ at
$\pm1$ and $1/2$ at zero. For the desired target the Fourier
integrand is
$$
    e(-\zeta\cdot z)\prod_{t\in T}\mathbb E e(y_t\zeta\cdot W(t)),
               \qquad e(x)=\exp(2\pi i x).
$$
Its modulus is at most $\exp(-c_4 E_T)$, where $E_T$ is the sum
of squared distances over $T$, by comparing the masses at zero
and one in each squared modulus. When $E_T\le m^6$, (8) implies
(5). By (9) the integrand is exactly
$\prod_T\mathbb E e((y_t-\mu_t)r_\zeta(t))$.
Its logarithm obtained by summing the local Taylor expansions is
$$
   -2\pi^2\sum_T\operatorname{Var}(y_t)r_\zeta(t)^2
          +O(m^6 X^{-\kappa}).
$$
Thus its real part is positive throughout that region and at
least $1/2$ on $[-X^{-5},X^{-5}]^{s+1}$ by the entry bound.
The integral outside the region is $O(\exp(-c_4 m^6))$ in
absolute value. Fourier inversion proves positive probability
of the exact target.

## 6. The scale of the tail

For $M\ge m$, every support as in Section 1 obeys, uniformly at
each $0\le b\le 4m$,
$$
                  \sum_{t:y_t\ne0}|P_b(t)|\ll D_* .            \tag{10}
$$
If $\theta<1$, use $V(x)\ll X/B$ from the disjoint-list proof.
If $\theta=1$, disjointness allows at most $O(X/m)$ starts.
Put $Z(x)=\sum_{p>P,p\mid x}m/p$ and $u=(\ln B)/20$.
Expanding the positive divisor sum gives
$$
 \sum_{x\le 5X}\exp(uZ(x))
 \le 5X\prod_{P<p\le5X}\left(1+\frac{\exp(um/p)-1}{p}\right)
 \ll X .
$$
Indeed the logarithm of the product is
$O(u e^{10u} m\sum_{p>P}p^{-2})=O(u/\sqrt B)$.
Above $Z=3 B/u$ the total of $Z$ is $O(X e^{-3 B/2}/u)$,
by $z\ll e^{uz/2}/u$ for $z\ge0$. Below this threshold any
$O(X/m)$ arguments have total $O(X B/(m\ln B))$.
Use $V(x)\le (5X/m)Z(x)$ at each of the eight translates
of the support. This proves (10). In particular the uniform target
radius in (1) has optimal order already on the current coordinate.
For a matching example at the first omitted slot, take the first
members of the selected pairs in the last pool of Section 4 before
choosing the orientations. By (3) these $\asymp n_*$ disjoint starts
have $\sum_t|P_{M+1}(t)|\gg D_*$.

For the target $(1,0,\ldots,0)$ the unaccounted tail with weights
$2^{-b}$ is $O(2^{-M}D_*)$ by (10) and a geometric bound beyond
$4m$. The sum is bounded at (2), with no proof that it tends
to zero. Under rationality it would in fact be an odd integer at
all large scales. For $a(x)=\varphi(x)/2$ the tail
$\sum_{b\ge1}2^{-b}a(x+b)$ equals the full shifted series minus
its prefix. Applying $-\Delta_G\Delta_h\Delta_R$ cancels the
odd denominator of the shifted series since $G$ is eventually
a multiple of the order of two there. The large positive shift
in the series makes its contribution even, and the prefix
reduces to its last term modulo two. Thus the infinite weighted
sum on each trial is integral of parity $P_0(t)$. This explains
the outstanding need for cancellation beyond absolute values.

## 7. Choosing the actual tail near an odd integer

For any odd integer $q$ with $|q|2^M\le c D_*$, reducing $c$ if
necessary, the target $(1,0,\ldots,0)$ can be attained with
$$
       \sum_t y_t\sum_{b>M}2^{-b}P_b(t)
                 =q+O(2^{-M}m^2 X^{1+\theta/2}).               \tag{11}
$$
This error is $X^{-\theta/2+o(1)}$ for $2^M\asymp D_*$.
Thus even for exact cancellation the absolute tail bound at this
scale cannot be made uniformly small over the witnesses.

Indeed adjoin to $\mathcal F$ the single real row
$U_M(t)=\sum_{j\ge1}2^{-j}P_{M+j}(t)$. It has
$2U_M(t)-U_M(t+1)=P_{M+1}(t)$, so $K(U_M)$ is the last unit vector.
Section 4 works unchanged with one more dimension. Use
$$
 z'=((1+q)/2,q,2^{b_1}q,\ldots,2^{b_s}q)
$$
in Section 5. This is integral, has the prescribed image under $D$
and has $\ell^1$ norm $O(|q|2^M)$.
Consequently $\sum_T\mu_t U_M(t)=2^M q$.
Since $|U_M(t)|\ll X$ by geometric summation, the probability
that $\sum_T y_t U_M(t)$ misses this mean by more than
$m^2 X^{1+\theta/2}$ is at most $2\exp(-c_5 m^4)$ by Hoeffding's
inequality. The probability of the exact integer target is at least
$\exp(-O_d(m))$ by Section 5. This proves (11).

The parity restriction enters (9). For $q=0$ the same argument
would work if the first coordinate of $h_\zeta$ were even for
every frequency in (5), since the proposed $z'$ would be
$(1/2,0,\ldots,0)$. Under rationality at $2^M\asymp D_*$, however,
$\zeta=(1/2,2^{-b_1-1},\ldots,2^{-b_s-1})$ has $h_\zeta$ equal
to the first unit vector. Indeed the infinite sum has parity
$P_0(t)$ as shown above, so this phase is
$-2^{-M-1}U_M(t)$ modulo one. Its energy is
$O(X^3 2^{-2M})=X^{1-2\theta+o(1)}$ or smaller, within (5).
The argument supplies no exclusion of such a frequency.
