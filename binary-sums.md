# Binary subset sums of the weighted totient row

Write $S=\sum_{n\ge1}2^{-n}\varphi(n)$, $a_n=\varphi(n)/2$ for
$n\ge3$, and
$$
 t_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 W_n=\sum_{j=1}^K 2^{K-j}a_{n+j}=2^K t_n-t_{n+K}.
$$
Put $B=K+3$, $N=K^4$, $I=[B,N]\cap\mathbb Z$ and consider
ordinary **binary** subset sums
$$
 \mathcal S_K=\left\{
 \left(\sum_{n\in I} y_n a_n,\sum_{n\in I}y_n W_n\right):
                 y_n\in\{0,1\}\right\}.
$$
Write $V_n=(a_n,2^{-K}W_n)$ and let $Z_K=\sum_{n\in I}[0,V_n]$
be the sum of the indicated line segments. Put $z_K=\tfrac12\sum_I V_n$.

**Theorem.** If $S$ is irrational, at unbounded depths $K$ the
following holds for every fixed $0<\eta<1$ once $K$ is sufficiently
large in terms of $\eta$. Every integer pair $(u,v)$ with
$$
 (u,2^{-K}v)\in z_K+(1-\eta)(Z_K-z_K)
 \tag{1}
$$
belongs to $\mathcal S_K$. The good depths are independent of $\eta$,
and can be taken along any given increasing unbounded sequence with
bounded successive ratios. If $S$ is irrational with finite
irrationality exponent then every sufficiently large depth works.
The set $Z_K$ contains a ball of radius $cN^2$ about $z_K$ for an
absolute $c>0$. Along these depths
$$
 |\mathcal S_K|=(1+o(1))\,2^K\operatorname{area}(Z_K)\asymp 2^K N^4.
$$
For rational $S$ with odd denominator part $q$
we have $|\mathcal S_K|\ll_q N^6$ for all sufficiently large $K$.
Section 4 gives the corresponding rational-case asymptotic.

In particular $S$ is irrational if and only if at unbounded depths
there is a **ternary** vector on $I$ with
$$
 \sum y_n a_n=1,\qquad \sum y_n W_n=0.
 \tag{2}
$$
Subtract binary representations of two central integer pairs differing
by $(1,0)$. For the converse observe that
$$
 a_n+t_n\equiv 2^{n-1} S\pmod {2}
 \tag{3}
$$
for $n\ge4$ by direct expansion. Under rationality $C_n=qt_n$ is
integral and $C_n\equiv a_n\bmod2$ for large $n$. Then
$qW_n=2^K C_n-C_{n+K}$, so (2) would force the odd integer
$\sum y_n C_n$ to be $O_q(2^{-K}N^2)$, impossible. Also each binary
sum of the $W_n$ is determined by the two corresponding sums of
$C_n,C_{n+K}$, giving the stated rational bound. This leaves the
irrationality question open.

## 1. Three shifted rows and the low frequencies

Use $e(x)=\exp(2\pi i x)$ and let $\|x\|$ denote distance to the
nearest integer. We use this consequence of
[the cube proof](cube.md#3-removing-rational-frequencies).
For $\xi\in[-1/2,1/2]^3$ and any fixed $A>0$,
$$
 \sum_{N/2\le n\le 3N/4}
 \|\xi_0 a_n+\xi_1 a_{n+1}+\xi_2 a_{n+K+1}\|^2\le AK
 \quad\Longrightarrow\quad
 |\xi|\le K^{-5+o(1)} .
 \tag{4}
$$
To check the change of threshold, take scale $Y=N$, shifts $0,1,K+1$
and the two parity bands of that proof inside $[N/2,3N/4]$. Write
$L=\log N$. By its equation (3) the prime sum for each coordinate
is $\ll_A K L^{O(1)}$. With tolerance $1/K$, at most
$O_A(K^3 L^{O(1)})$ good-prime candidates fail the tolerance,
leaving at least $N/L^{O(1)}$ good integers $(\ell-1)/2$ per
coordinate. The same close-pair count gives a denominator
$\le L^{O(1)}$ and error $\le L^{O(1)}/(KN)$ in each coordinate.
Indeed the first two terms of that count are
$O(N L^{O(1)}/K+1)$, negligible compared with $N/L^{O(1)}$.
The common denominator is still $\le L^{O(1)}$. The isolated prime
classes in that proof would contribute at least $N/L^{O(1)}$ to
the energy for any nonintegral rational coordinate, since the error
in each row is only $L^{O(1)}/K$. This proves (4).

We also use the real bound
$$
 \sum_{N/2\le n\le 3N/4}|u a_n+v a_{n+1}|^2
       \gg N^3 (u^2+v^2).
 \tag{5}
$$
Indeed for $f(n)=\varphi(n)/n$ the means over odd and even arguments
in this interval are $\beta+o(1)$ and $\beta/2+o(1)$ respectively,
where $\beta=\prod_{p>2}(1-p^{-2})>0$ over odd primes. Expand
$f(n)=\sum_{d\mid n}\mu(d)/d$ and count multiples of odd $d$
in each parity class, with error $O(\log N/N)$ after normalization.
Even $d$ give the factor $1/2$ in the even class. The same estimates
hold on shifting the interval by one. Thus the means of
$(2a_n/n,2a_{n+1}/n)$ in the two classes approach two linearly
independent vectors. Cauchy–Schwarz gives (5).

Let $J=[\lceil N/2\rceil,N]\cap\mathbb Z$. The identity
$$
 2W_n-W_{n+1}=2^K a_{n+1}-a_{n+K+1}
$$
gives, by applying the operation $2-E$ with $E$ the forward shift
and using (5),
$$
 \sum_{n\in J}|g a_n+\beta' 2^{-K}W_n|^2
 \gg N^3(g^2+(\beta')^2) .
 \tag{6}
$$
Indeed the transformed coefficients on $a_n,a_{n+1}$ are
$2g,\beta'-g$ and the remaining term has norm
$O(2^{-K}|\beta'|N^{3/2})$. The operation costs a factor at most
three in Euclidean norm. Since $|V_n|\ll N$, the support function
of $Z_K-z_K$ on any unit vector $w$ is
$\tfrac12\sum_I|w\cdot V_n|\gg N^2$ by (6). This proves the ball claim.

For frequencies $(\gamma,\theta)$ on the two-dimensional torus put
$$
 \mathcal E=\sum_{n\in J}\|\gamma a_n+\theta W_n\|^2 .
$$
When $\mathcal E\le AK$, applying $2-E$ modulo one costs at most a
factor nine in energy. By (4) all three coefficients
$$
 2\gamma,\quad 2^K\theta-\gamma,\quad -\theta
$$
are within $K^{-5+o(1)}$ of integers. Use $|\theta|\le1/2$ and write
uniquely
$$
 \gamma\equiv m/2+g\pmod1,\qquad
 2^K\theta=m/2+\beta',\qquad m\in\mathbb Z,\qquad
 |g|+|\beta'|+|\theta|\le K^{-5+o(1)} .
 \tag{7}
$$
In particular $|m|\le 2^K/K^3$ for large $K$. For each $m$ the
area element is $2^{-K}\,dg\,d\beta'$. Since the transformed phases
are $O(N)K^{-5+o(1)}=o(1)$, the energy $\mathcal E$ bounds from
below, up to a constant,
$$
 \sum_{N/2\le n\le 3N/4}
 \left|2g a_n+(\beta'-g)a_{n+1}
       -2^{-K}(\beta'+m/2)a_{n+K+1}\right|^2 .
$$
The matrix of the homogeneous part has least singular value
$\gg N^{3/2}$ by (5). Completing the square about a least-squares
minimizer gives, uniformly in $m$ and for any fixed $c'>0$,
$$
 \int_{\mathcal E\le AK,\ m\ {\rm fixed}}
       e^{-c'\mathcal E}\,d\gamma\,d\theta\ll_{c'}2^{-K}N^{-3}.
 \tag{8}
$$

## 2. Cancellation from the first binary digits

Let $R$ bound the ratios of successive depths in the specified
sequence. Fix $A_0>2R-1$. If $S$ is irrational, at unbounded
depths along this sequence we have, with $\alpha=2^{K+1}S$,
$$
 \|l\alpha\|\ge 2^{-A_0 K}\qquad (1\le l\le 2^K/K^2).
 \tag{9}
$$
Otherwise at every large depth choose a violating $l_K$ and the
corresponding nearest integer $p_K$. At successive depths $K<K'$,
the integer $2^{K'-K}p_K l_{K'}-p_{K'}l_K$ has magnitude at most
$2^{2K'-(1+A_0)K}+2^{K-A_0K'}=o(1)$. Its vanishing makes
$p_K/(2^{K+1}l_K)$ eventually constant with limit $S$, impossible.
If $S$ has finite irrationality exponent, take $t$ greater than
that exponent, so $\|qS\|\gg q^{1-t}$ for positive integers $q$.
Then (9) holds at every large depth for $A_0>2(t-1)$ since
$q=2^{K+1}l\le2^{2K+1}$.

Fix such a depth. Take $F=\lceil A_0 K\rceil+\lceil3\log_2 K\rceil$
and use independent fair binary digits on $I_0=[B,B+F-1]$.
By (3) and (7), for $n=B+j$
in $I_0$,
$$
 \gamma a_n+\theta W_n
 \equiv 2^j m\alpha+g a_n+\beta't_n-\theta t_{n+K}\pmod1 .
$$
The last three terms have absolute sum at most $K^{-4+o(1)}$
since $n=O(K)$. Let $D(z)=|(1+e(z))/2|$. We claim
$$
 \sum_{m\ne0}\ \sup_{\mathcal E\le AK,\ m\ {\rm fixed}}
 \prod_{n\in I_0} D(\gamma a_n+\theta W_n)=o(1),
 \tag{10}
$$
omitting empty regions.

Indeed $D$ is $\pi$-Lipschitz. Bound each factor by
$D(2^jm\alpha)+\delta$ with $\delta=K^{-4+o(1)}$ and expand.
With no deletions, the product of the $D$ factors is a normalized
geometric sum of length $2^F$, bounded by $2^{-F}/(2\|m\alpha\|)$.
The points $m\alpha$ under consideration are pairwise separated
by $2^{-A_0K}$ and at least this far from zero by (9). Thus this
contribution summed over $m$ is $O(2^{A_0K-F}K)=o(1)$.

If $j$ factors are deleted, the survivors split into $j+1$
consecutive runs, allowing empty runs. For each run of length $l$
starting at position $i$, set $z=\{2^i m\alpha\}$ and
$r=\lfloor 2^l z\rfloor$. Its product is bounded by
$$
 \min(1,(2^{l+1}\|z\|)^{-1})
 \le \frac{2}{1+\min(r,2^l-1-r)} .
$$
The integer $r$ is the corresponding substring of the first $F$
binary digits of $\{m\alpha\}$. These $F$-bit strings are distinct
by separation. Summing the displayed bound over $r$ costs
$O(l+1)$, so summing the product over **all** strings bounds the
sum over $m$ by $2^j(C(F+1))^{j+1}$, with the deleted bits free.
All terms with a deletion together therefore cost at most
$$
 C(F+1)\big((1+2C(F+1)\delta)^F-1\big)
 =O(F^3\delta)=o(1).
$$
The bounds are uniform in the perturbations, proving (10).

## 3. Filling the interior

Given a target in (1), the fair probabilities on $I_0$ can be
completed to probabilities $p_n\in[\eta/4,1-\eta/4]$ on the
remaining positions with $\sum_I p_n V_n=(u,2^{-K}v)$.
Indeed (1) first gives probabilities in $[\eta/2,1-\eta/2]$.
Resetting $I_0$ to fair costs $O(K^2)$ in the target. The
centered sum of the segments for $J$ alone contains a ball of
radius $\gg N^2$ by (6), so changing the probabilities on $J$ by
at most $\eta/4$ suffices to restore the target.

Take independent Bernoulli digits of these means. The probability
of the target pair is the torus integral of
$$
 \prod_{n\in I}\mathbb E\,e\big((y_n-p_n)(\gamma a_n+\theta W_n)\big).
$$
Its modulus is at most $\exp(-c_\eta\mathcal E)$ times the fair
product in (10), by $|1-p+p e(t)|^2=1-4p(1-p)\sin^2(\pi t)$
and disjointness of $J,I_0$. Choose the fixed $A$ large enough
so the contribution from $\mathcal E>AK$ is $o(2^{-K}N^{-3})$.
On $\mathcal E\le AK$ the parts with $m\ne0$ also contribute
$o(2^{-K}N^{-3})$ by (8) and (10).

For $m=0$ take the lift $\gamma=g$, $\theta=2^{-K}\beta'$.
The integrand is periodic as the target is integral. The unwrapped
phases $w_n=g a_n+\beta'2^{-K}W_n$ have maximum $K^{-1+o(1)}$
by (7). On $J$ their squares sum to $\mathcal E$, so
(6) and $|V_n|\ll N$ give $\sum_I w_n^2\ll\mathcal E$.
Restrict further to $\mathcal E\le(\log K)^2$, losing
$O(2^{-K}\exp(-c_\eta(\log K)^2))=o(2^{-K}N^{-3})$
by (7) and the area element. On this region Taylor expansion gives
the product as
$$
 \exp\left(-2\pi^2\sum_I p_n(1-p_n)w_n^2
                   +O\left(\sum_I|w_n|^3\right)\right).
$$
The remainder is uniformly $o(1)$ by the preceding estimates.
The real part is positive throughout, and bounded below on
$|g|+|\beta'|\le c N^{-3/2}$ for a sufficiently small absolute
$c>0$. This diamond lies in the region and has torus area
$\gg 2^{-K}N^{-3}$. Thus the probability is positive. This proves
the coverage in (1).

Tile the scaled plane by rectangles of side lengths $1,2^{-K}$
centered on the scaled lattice. Their area is $2^{-K}$ and their
diameter is less than two. By the centered inball bound and
convexity, the union of the tiles centered in $Z_K$ lies between
central scalings of $Z_K$ by $1\pm O(N^{-2})$. The same argument
applies in each fixed contraction. By (1), the lower and upper
bounds for $|\mathcal S_K|/(2^K\operatorname{area}(Z_K))$ are
therefore $(1-\eta)^2-o(1)$ and $1+o(1)$. Now let $\eta$ decrease
to zero.

## 4. The binary subset sums under rationality

Suppose $S=p/(2^v q)$ in lowest terms with $q$ odd. For large $K$
form the integer columns $U_n=(a_n,C_n,C_{n+K})$, $n\in I$, and
put $Z'=\sum_I[0,U_n]$. We claim that their binary subset sums
fill every lattice point in any fixed central contraction of $Z'$
for the lattice
$$
 \Lambda=\{(x,y,z)\in\mathbb Z^3:
           y\equiv x\bmod2,\quad z\equiv 2^K y\bmod q\}.
$$
The congruences are necessary by (3) and the carry recurrence
$2C_n-C_{n+1}=q a_{n+1}$. Moreover
$C_n\equiv 2^{n-1-v}p\bmod q$, so $C_n$ is a unit modulo $q$.

Use $\xi=(\gamma,\beta',\theta)$ on the three-dimensional torus
and $\mathcal E'=\sum_I\|\xi\cdot U_n\|^2$. The operation $2-E$
transforms the coefficients into
$$
 (2\gamma,\ q\beta'-\gamma,\ q\theta)
$$
on the three shifts in (4). In particular, by the real Gram bound
in [equation (5) of the cube proof](cube.md#3-removing-rational-frequencies)
and invertibility of the displayed transformation, the least
eigenvalue of $\sum_I U_n U_n^{\mathsf T}$ is $\ge N^{3-o(1)}$.
If $\mathcal E'\le(\log N)^2$, (4) shows that $\xi$ lies within
$K^{-5+o(1)}$ of some
$$
 \xi_*=\left(\frac r2,\frac{r+2k}{2q},\frac lq\right)
 \qquad (r,k,l\in\mathbb Z).
$$
For any $(x,y,z)\in\Lambda$,
$$
 2q\,\xi_*\cdot(x,y,z)=rq x+(r+2k)y+2l z
$$
is even, and modulo $q$ it equals $(r+2k+2^{K+1}l)y$.
Unless $q\mid r+2k+2^{K+1}l$, every $U_n$ therefore contributes
distance at least $1/(2q)$ at $\xi_*$, because $C_n$ is a unit.
The perturbation in a row is at most $O_q(N)K^{-5+o(1)}=o(1)$,
contradicting the energy bound. Thus each surviving $\xi_*$
pairs integrally with all of $\Lambda$.

Given a lattice point in the contraction by $1-\eta$, take digit
probabilities in $[\eta/2,1-\eta/2]$ realizing it as their mean.
The centered Fourier integrand is unchanged on translating by
any surviving $\xi_*$, since both the target and all outcomes lie
in $\Lambda$. At energy at most $(\log N)^2$ translate back to zero.
The unwrapped phases then have maximum $K^{-1+o(1)}$ and sum of
squares $\le(\log N)^2$, so the same Taylor estimate as in Section 3
gives positive real part. On a ball of radius $c_q N^{-3/2}$ about
zero it is bounded below by a positive constant. The outside error
$O(\exp(-c_\eta(\log N)^2))$ is negligible compared with the ball
volume. This proves the claim.

Finally, the projection $(x,y,z)\mapsto (x,(2^K y-z)/q)$ is
injective on $Z'\cap\Lambda$ for large $K$, since the range of
$z$ has length $O_q(N^2)<2^K$. It sends the binary sums onto
$\mathcal S_K$. Thus
$$
 |\mathcal S_K|=(1+o(1))\frac{\operatorname{vol}_3 Z'}{2q}
             =N^{6+o(1)}.
$$
Indeed $\Lambda$ has index $2q$ with a fundamental domain of
diameter $O_q(1)$, since it contains $(2q)\mathbb Z^3$. The Gram
bound and $|U_n|\ll_q N$ give a centered inball of radius
$N^{2-o(1)}$ in $Z'$ as in Section 1, while the outer radius is
$O_q(N^2)$. Tiling by fundamental domains thus gives the volume
estimate for the lattice count in $Z'$ and every fixed contraction.
For example, the covered volume is sandwiched between central scalings
by $1\pm O_q(1)/r$ for inradius $r$, by convexity. Apply the claim
and then let $\eta$ decrease to zero.
