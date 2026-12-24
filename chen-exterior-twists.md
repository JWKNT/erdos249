# Three prime factors and an arbitrary additive twist

There is a resonance in the [one-sided exponential sum](chen-exterior-sums.md).
On prime multipliers $w$, rationality forces an almost perfect
correlation with a suitable linear phase in $w$. Even for $w=pq$
one linear phase and separate weights on $p,q$ suffice. Indeed
$(p-1)(q-1)=pq-p-q+1$.

For $w=pqr$, rationality would instead imply **exponential
cancellation for every real linear twist in $w$**, with the
square-root exponent in the number of predicted residues. The
estimate even allows arbitrary weights $A(p,r)B(q,r)$. We also
give a power saving in the number of residues for arbitrary real
polynomial twists of fixed degree. The estimates concern the
actual forward sum on a sample with visible drops. We have no
lower bound violating them.

## 1. Sample and statement

Write $e(x)=\exp(2\pi i x)$, $a_i=\varphi(i)/2$ for $i\ge3$ and
$S=\sum_{i\ge1}2^{-i}\varphi(i)$. Fix a positive integer $d$.
For sufficiently large integers $n$ take
$$
 Y=2^{\lfloor n/48\rfloor},\quad X=Y^3,\quad
 h=\lfloor c\sqrt n\rfloor,\quad t=3h,\quad
 Q=\text{odd part of }(\lfloor\sqrt{\log_2 n}\rfloor)!
$$
with $c>0$ sufficiently small in terms of $d$. Use three primes
$$
 p\in(Y,1.1Y],\qquad q\in(1.1Y,1.2Y],\qquad r\in(1.2Y,1.3Y],
 \qquad w=pqr,\qquad N=6nw .
$$
Each prime must be $3\bmod4$. We take one additional reduced
class for each prime modulo the same odd $R\le Y^\nu$, with
$\nu<1/(100d)$. The precise choices are given in Section 2.
Each prime set has size $\gg Y/(R\ln Y)$.
Use uniform probability on this product, optionally deleting a
proportion $O(2^{-.54h})$ to ensure the visible drops of Section 2.

Use just the two forward windows
$$
 D=\lceil\log_2(128QN)\rceil-t,\qquad
 E(w)=Q\sum_{j=t+1}^{t+D}2^{-j}(a_{9N+j}-a_{8N+j}).
$$
Each has length $\log_2 N-\Theta(\sqrt{\log N})$ and contains
no multiple of $n$. Form
$$
 \mathcal C(P,A,B)=\mathbb E\left[
     A(p,r)B(q,r)e\big(E(w)/2^h+P(w)\big)\right],
 \qquad |A|,|B|\le1 .
$$

**Consequence of rationality.** If $S$ is rational, eventually
$$
 \begin{aligned}
 \sup_{\deg P\le1,A,B}|\mathcal C(P,A,B)|&\le 2^{-h/2+O(\log n)},\\
 \sup_{\deg P\le d,A,B}|\mathcal C(P,A,B)|&\le 2^{-\delta_d h}
                         \qquad(\delta_d>0).                    \tag{1}
 \end{aligned}
$$
All polynomial coefficients are arbitrary reals, chosen afresh
at each scale. In particular the first line includes any additive
character of the product, even together with arbitrary bounded
completely multiplicative weights. A correlation larger than
$2^{-(1/2-\epsilon)h}$ in the first line for some fixed $\epsilon>0$
at unbounded scales would prove irrationality.

To see the difference between the two and three prime cases, put
$$
 C=Q\varphi(6n)/2,\qquad \beta=-C/2^h,\qquad
 \ell=v_2(C)=O(\log n).
$$
The arithmetic in Section 2 gives under rationality, on the entire grid,
$$
 e(E(w)/2^h)=e\big(\beta(p-1)(q-1)(r-1)\big)+O(2^{-h}).
                                                               \tag{2}
$$
For fixed $r$, row and column weights can remove the terms involving
only $p$ or only $q$. After a linear twist $\alpha w$, the coefficient
of $pq$ is $(\alpha+\beta)r-\beta$. Its constant part $-\beta$
will keep this coefficient away from rationals of small denominator
on most slices. The order of quantifiers matters. A separate
choice of $\alpha$ for each $r$ would eliminate the coefficient.

## 2. Prime grid and visibility

Use the [two auxiliary prime lists](chen-exterior-drop.md#3-choosing-multipliers-by-congruences)
for the integer $w$ with the untreated predecessor $i_0$ a prime in
$(h,1.05h)$ coprime to $6n$. Such a choice follows by the prime
number theorem since $\omega(6n)=O(\ln n)$. At each of the two
odd moduli the prescription on $w$ forces
$$
 2^{4h}\mid a_{e'N+j}
 \quad(e'=8,9,\ -4h\le j\le t,\ j\ne0,\
                 (e',j)\ne(9,-i_0))
$$
and keeps $54nw-i_0$ coprime to that modulus. Only divisibility
is used here. We take $c$ small enough that four times the product
of the two moduli is at most $Y^\nu$ for sufficiently small $\nu$.

As in the linked argument, one list, of product $R$, works
simultaneously for **every** reduced class modulo $4R$ in all
three prime intervals. Indeed apply
[Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
at the full joint modulus with intervals of length $.1Y$.
The interval length divided by the totient exceeds the required
power even for exponent $32/37$, and the relative error is below
$1/2$ for small $\nu$. Leave free a list containing an odd prime
of the possible exceptional primitive conductor. Such a prime must
exist for large $Y$ since conductors dividing four are fixed.
Then at least half the reduced extensions of each class have
main term factor at least one, by varying the free component.
In the absence of an exceptional character either list suffices.
This gives the asserted prime lower bounds since $\varphi(R)\asymp R$
by the size and number of auxiliary primes.

Write $b\bmod R$ for the prescription on $w$. Allow the three
classes $u,v,b/(uv)$ modulo $R$ to range over all choices of
units $u,v$ for now. Every triple in every such grid satisfies
$$
 a_{9N}-a_{8N}=a_N=\frac{\varphi(6n)}2(p-1)(q-1)(r-1).
$$
Indeed $N$ contains both two and three, and $p,q,r$ are distinct
and coprime to $6n$. The [prefix calculation](chen-exterior-drop.md#2-the-shorter-observation)
now gives $\operatorname{dist}(E(w)+Qa_N,2^h\mathbb Z)\le1/8$
under rationality, uniformly for large $n$. It uses divisibility
on the two sides of the centers and the inclusion of the fixed odd
denominator in $Q$. This proves (2).

For visibility we give a stronger exceptional set bound than a
negative power of $n$. Put $F=54nw-i_0$, $V(m)=v_2(\varphi(m))$,
$Z=110nX$. On integers $w\in(X,2X]$ satisfying the class
modulo $4R$, $F$ is an odd primitive affine form in the progression
parameter with slope $B_0=216nR$. Its parameter interval has
length $T\gg X/R$. We claim
$$
                  \Pr(V(F)>.9h)\le n^{O(1)} 2^{-.567h}.        \tag{3}
$$
For odd $m$, $V(m)$ is the sum of $v_2(l-1)$ over distinct prime
divisors $l$. First note
$$
           \sum_{m\le Z,\ m\ {\rm odd}}\frac{2^{.9V(m)}}m
                             \le n^{O(1)} .
$$
Indeed the [reciprocal sum bound](crt-density.md)
by Brun–Titchmarsh gives
$\sum_{l\le Z,\ l\equiv1\bmod 2^j}1/l\ll 2^{-j}(1+\ln\ln Z)$
over primes, uniformly in $j\ge1$. Summing with weights $2^{.9j}$
bounds the logarithm of the Euler product with factors
$1+2^{.9V(l)}/(l-1)$.

If every prime of $F$ is $\le Z^{.2}$, order its distinct primes
by decreasing $V(l)/\ln l$, taking the longest initial product
$m\le Z^{.9}$. It either contains all the primes or exceeds
$Z^{.7}$. By the ordering $V(m)\ge .7V(F)$. Each such $m$ divides
$F$ on a proportion at most $1/m+1/T\le2/m$. The reciprocal bound
proves (3) in this case since $.9\cdot .7\cdot .9=.567$.

Otherwise write $F=ml$ with a prime $l>Z^{.2}$, so $m\le Z^{.8}$.
If $V(F)>.9h$, then $l\equiv1\bmod 2^s$ for
$s=\max(0,\lceil .9h-V(m)\rceil)$, even if $l\mid m$. Hence
$F\equiv m\bmod m2^s$. For soluble classes $(B_0,m)=1$, so
the proportion is at most $2^{v_2(B_0)-s}/m+1/T$. Since
$2^{-s}\le 2^{-.9(.9h-V(m))}$ and $v_2(B_0)=O(\ln n)$, summing
gives $n^{O(1)}2^{-.81h}+O(Z^{.8}/T)$, proving (3).

Across the $\varphi(R)^2$ grids all triples give distinct integers
$w$ by unique factorization and the disjoint intervals. Their
total count is $\gg X/(R\ln^3 Y)$, so (3) gives a grid with
exceptional proportion at most $2^{-.54h}$ eventually. Fix such
a grid. On deleting these exceptions the entering level is
$i_0+v_2(a_F)\in[h,2h]$, by the unique untreated term. The
landing level is $1+v_2(a_N)=4+\ell$, followed by $t$ one-bit
rises. The [odd pairing and legal depths](chen-exterior-drop.md#1-parameters-and-claims)
apply unchanged since they only use the size and gap of the centers.

## 3. The linear estimate

It suffices to prove (1) for the phase on the right of (2) on
the full grid. Both deleting the exceptional triples and replacing
the phase cost $O(2^{-.54h})$. Write $L=4R$ and parametrize
$p=p_0+Li$, $q=q_0+Lj$, with $0<p_0,q_0<L$. Put
$H=\lceil 2Y/L\rceil$. Extend both weights by zero away from
the allowed primes on $1\le i,j\le H$. Means over the primes
on these two axes equal the corresponding means on the square
times a factor $O(n^2)$.

On the slice $r$ the mixed term for a twist $\alpha w$ is
$$
           \theta_r ij,\qquad
          \theta_r=L^2((\alpha+\beta)r-\beta).
$$
Absorb other terms into the weights. For
$K=\lfloor H^{3/2}\rfloor$ take a reduced Dirichlet approximation
$|d_r\theta_r-a_r|\le 1/K$, $1\le d_r\le K$. The normalized
bilinear sum on the square is
$$
             \ll (\ln H)^{1/2}(d_r^{-1/2}+H^{-1/4}).            \tag{4}
$$
Indeed by Cauchy–Schwarz in one variable its square is at most
a constant times
$H^{-2}\sum_{|j|\le H}\min(H,\|j\theta_r\|^{-1})$,
where $\|\cdot\|$ denotes circle distance to zero. On each block
of length $\max(1,\lfloor d_r/2\rfloor)$ the phases have mutual
spacing at least $1/(2d_r)$ by the approximation. The block
cost is $O(H+d_r\ln(2d_r))$, giving (4).

Let $M=2^{h-\ell-4}$ be the reduced denominator of $L^2\beta$.
For $1\le D_0\le M$, the primes with $d_r\le D_0$ satisfy
$$
                \Pr_r(d_r\le D_0)\ll nD_0/M.                  \tag{5}
$$
For two such primes $r,r'$, set $b_*=\operatorname{lcm}(d_r,d_{r'})$.
By eliminating the slope in $r'\theta_r-r\theta_{r'}$,
$$
   \|b_* L^2\beta(r-r')\|\ll YD_0^2/K<1/M
$$
for large $n$. Thus $M\mid b_*(r-r')$. The two-part of $b_*$
is at most $D_0$, so all those primes lie in one residue class
modulo $M/2^{\lfloor\log_2 D_0\rfloor}$. Intersect this class
with their fixed one modulo $L$, counting integers. Since
$v_2(L)=2$ the count is $O(YD_0/(LM)+1)$. The prime lower
bound proves (5). Summing (4) by dyadic ranges using (5) and
the trivial $d_r^{-1/2}\le M^{-1/2}$ beyond $M$ gives the
first line of (1).

The exponent is sharp up to the polynomial losses in $n$.
For $P=0$ on each slice the predicted matrix has at most $2^h$
different columns since it depends on $q\bmod 2^h$. Give each
column class an independent random sign. For each row the
resulting normalized signed sum has second moment the sum of
the squared class proportions, at least $2^{-h}$. Its fourth
moment is at most three times the square of that second moment
by expanding in the signs. Hölder gives mean absolute value
$\gg 2^{-h/2}$. Choose signs attaining this bound on average
over the rows, and use the other weight to align their phases.
The error and deletion costs above preserve the lower bound
under rationality.

## 4. Polynomial twists

Here is an elementary inverse estimate with only fixed-degree
losses. In this section $0<\delta\le1/2$ and $\Delta$ denotes
a bound $\delta^{-O_d(1)}$, allowed to grow from line to line.
Assume $H$ exceeds a sufficiently large such bound.

First, for a polynomial $f(x)=\sum_{j=0}^d c_j x^j$ with
$|\mathbb E_{1\le x\le H} e(f(x))|\ge\delta$, there exists
an integer $1\le b\le\Delta$ with
$$
                   \|bc_j\|\le\Delta H^{-j}\qquad(1\le j\le d).
                                                                  \tag{6}
$$
We give the induction for clarity. Degree one follows from the
geometric sum. At degree $d\ge2$, square the original sum and
group by positive differences $u$. For $\gg\delta^2 H$ differences
the sum for $f(x+u)-f(x)$ on $1\le x\le H-u$ has modulus
$\gg\delta^2H$, since the diagonal costs only $H$. Apply the
induction hypothesis to its leading coefficient $d c_d u$.
By pigeonholing the denominators there are $\ge H/\Delta$
values of $u$ with $\|b d c_d u\|\le\Delta H^{1-d}$ for the
same $1\le b\le\Delta$. Two have distance $1\le v\le\Delta$.
Write $vbd c_d=a+\epsilon$ with integer $a$ and
$|\epsilon|\le\Delta H^{1-d}$. On the indicated $u$ we have
$\|\epsilon u\|\le\Delta H^{1-d}$. Because $|\epsilon u|\le\Delta$,
some one nearest integer occurs at two such $u$ separated by
at least $H/\Delta$. Thus $|\epsilon|\le\Delta H^{-d}$.

To obtain the lower coefficients, expand $e(ax^d/(vbd))$ in the
linear characters modulo $vbd$. There are $\le\Delta$ terms
of modulus at most one. The residual factor
$e(\epsilon x^d/(vbd))$ has total variation $\le\Delta$ on
$[1,H]$. Thus by partial summation some prefix of length at
least $H/\Delta$ has sum of modulus at least $H/\Delta$ for
the lower-degree polynomial, with its linear term adjusted by a
multiple of $1/(vbd)$. Apply induction and multiply the resulting
denominator by $vbd$. This proves (6).

Next let $f(i,j)=\sum_{a,b=0}^d c_{ab}i^a j^b$ and suppose
$$
        |\mathbb E_{1\le i,j\le H} u_i v_j e(f(i,j))|\ge\delta,
                      \qquad |u_i|,|v_j|\le1 .
$$
Then a common integer $1\le k\le\Delta$ satisfies
$$
             \|k c_{ab}\|\le\Delta H^{-a-b}
                                    \qquad(1\le a,b\le d).       \tag{7}
$$
Indeed by Cauchy–Schwarz in $i$ and expansion there is $j_0$
such that the unweighted mean in $i$ for $f(i,j)-f(i,j_0)$
has modulus at least $\delta^2/2$ on at least $\delta^2H/2$
values of $j$. By (6) and pigeonholing, a single $1\le k_0\le\Delta$
works on at least $H/\Delta$ points simultaneously for each $a\ge1$,
giving
$$
       \|g_a(j)\|\le\Delta H^{-a},\qquad
       g_a(j)=k_0\sum_{b=1}^d c_{ab}(j^b-j_0^b).
$$
On each such polynomial there is a nonzero harmonic of order
$\le\Delta$ with mean of magnitude $\ge1/\Delta$ over all $j$.
In detail, if the point fraction is $\sigma$, take a Fejér kernel
$K_m(x)=m^{-1}|\sum_{l=0}^{m-1}e(lx)|^2$ of order
$m=\lceil10/\sigma\rceil$. It is at least $m/2$ at these points
for large $H$, hence its mean is at least five. The constant
coefficient is one and all other coefficients are at most one.

Applying (6) at this harmonic gives an integer $k_a\le\Delta$,
$k_a\ge1$, so that each nonconstant coefficient of $k_a g_a$
is within $\Delta H^{-b}$ of an integer at degree $b$.
Subtract this integer polynomial, including a nearest integer
to the constant, leaving a polynomial bounded by $\Delta$ on
$[1,H]$. At the selected points its distance to an integer is
at most $\Delta H^{-a}$. Fix the nearest integer by pigeonholing,
retaining at least $H/\Delta$ points. Subtract that integer.
Choose $d+1$ retained points separated pairwise by at least
$H/\Delta$ by taking spaced ranks. Lagrange interpolation in
$j/H$ now bounds all coefficients in that variable by
$\Delta H^{-a}$, since the interpolation denominators are
$\ge1/\Delta$ in absolute value. This gives the required
precision in (7) on taking $k=k_0\prod_{a=1}^d k_a$.

Finally take $P$ of degree at most $d$ with linear coefficient
$\alpha$. On each slice use (7) with
$$
 f(i,j)=\beta(p-1)(q-1)(r-1)+P(pqr),
       \qquad p=p_0+Li,\quad q=q_0+Lj .
$$
Assume the normalized weighted sum on the square has modulus
at least $\delta=2^{-\epsilon h}$, for small fixed $\epsilon>0$.
The mixed derivative at $i=-p_0/L$, $j=-q_0/L$ is
$L^2((\alpha+\beta)r-\beta)$ since all higher powers of $pq$
drop out. Both evaluation points have magnitude below one.
Multiply the derivative by $L^{2d-2}$ to clear the denominators
of the evaluation in the mixed monomials. Thus for some
$1\le k_r\le\Delta$,
$$
 \|k_r L^{2d}((\alpha+\beta)r-\beta)\|
                        \le \Delta L^{2d-2} H^{-2}.
$$
The denominator of $L^{2d}\beta$ is $M_d=2^{h-\ell-4d}$
for large $n$. Eliminating the slope for two such slices as
in (5) costs at most
$$
          \Delta Y L^{2d-2}H^{-2}<1/M_d
$$
since $L\le4Y^\nu$, $2d\nu<1/50$ and $\Delta=Y^{o(1)}$.
Thus $M_d$ divides $\operatorname{lcm}(k_r,k_{r'})(r-r')$.
By the same count as in (5) the exceptional slice fraction
is at most $n\Delta/M_d$ up to a constant. Choose $\epsilon$
small enough that the final $\Delta$ is at most $2^{h/3}$.
The other slices cost $O(n^2\delta)$ after prime normalization.
This proves the second line of (1).
