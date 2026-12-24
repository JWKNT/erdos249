# Three sums of neighboring totient pairs fill positive density

Put $L=\ln X$. Fix $1<\alpha<\beta<2$ and any fixed finite
list of positive even multipliers $d$ with **distinct** ratios
$\varphi(d)/d$. For example one may take twice distinct odd primes.
Use $f_d=\varphi(d)$ and consider primes $p\in[\alpha X,\beta X]$
such that
$$
               p+1=d v,\qquad
       v=q\text{ prime}\quad\text{or}\quad v=tq,\quad
       X^{.09}<t<q,\quad t,q\text{ prime}.
$$
We can choose a constant $0<\delta<.01$ so that for each $d$
there are $\gg X/L^2$ such primes even requiring $t\le X^{1/2-\delta}$.
This is [the fixed-slope Chen bound](chen-uniform.md) and
[the removal of the upper band](two-unit-return.md#2-many-prime-and-almost-prime-blocks)
with $c=1$, on the indicated interval.

Partition the allowed factors $t$ into a fixed finite number
of bands $[T,U]$ with $U/T\le X^{\delta/20}$ and
$X^{.09}\le T\le U\le X^{1/2-\delta}$, assigning shared boundaries
only once. Call each band a type, with $v$ prime a separate type.
Write
$$
                 b(p)=(\varphi(p),\varphi(p+1)).
$$

**Triple estimate.** Take any three different multipliers and
one common type. Among triples $(p_1,p_2,p_3)$ using these
multipliers in order and this type, the number of ordered
pairs of triples giving the same $b(p_1)+b(p_2)+b(p_3)$ is
$$
                             O(X^4/L^{12}).                      \tag{1}
$$
In particular, whenever at least $c X^3/L^6$ triples remain
after arbitrary restrictions, they give $\gg_c X^2$ distinct
sums by Cauchy–Schwarz. One can get any fixed number of families
with a common type and $\gg X/L^2$ primes in each by starting
with sufficiently many multipliers. The upper-band removal can
use a common $\delta$ independently of the list for $d=2p_0$
with $p_0$ prime. Indeed the singular factors are bounded
absolutely, and the fixed-multiplier Chen proof has a common
margin for $d\le\ln X$. The threshold in $X$ can depend on the list.

This upgrades the [two-sum estimate](six-strict.md#2-nearly-quadratic-growth-for-neighboring-totients)
to positive density with one more term. We will use it on
[short tests for strict returns](strict-window.md).

## 1. The linear systems

Use six indices $i=1,\ldots,6$ in three consecutive pairs, one
pair per multiplier $d_i$, and signs $\epsilon_i=(-1)^{i+1}$.
Put $f_i=f_{d_i}$. For the semiprime type,
$$
            b(p_i)=(d_i t_i q_i-2,\ f_i(t_i-1)(q_i-1)).
$$
Fix the six smaller primes. Equality of the triple sums is a
system $Aq=b$ with integer right side and columns
$$
                   A_i=\epsilon_i(d_i t_i,f_i(t_i-1))^t .
$$
For the prime type use $t_i=1$ as a size convention and
$A_i=\epsilon_i(d_i,f_i)^t$, since the second coordinate of
$b(p_i)$ is now $f_i(q_i-1)$. In both cases $q_i\asymp X/t_i$.
Any two columns of different families have determinant of
magnitude $\asymp t_i t_j$ for sufficiently large $X$. Thus
deleting any two columns leaves rank two. Write
$$
  \Lambda=\{x\in\mathbb Z^6:Ax=0\},\qquad
  g=\gcd_{i<j}|\det(A_i,A_j)|.
$$
The lattice has rank four.

Call a semiprime system good if $\Lambda$ has four independent
vectors of maximum norm at most $UX^\delta$. Prime systems
are always treated as good, since their lattices are fixed.

## 2. The cost of bad systems

For $s>0$ write $N_A(s)=|\Lambda\cap[-s,s]^6|$ and
take $R=C X/T$ with $C$ large enough to contain all differences
of potential $q$ vectors in $[-R,R]^6$. Any nonempty
inhomogeneous count is at most $N_A(R)$ by subtraction of one
solution. On a bad system,
$$
            N_A(R)\ll (R/U)^4 X^{-\delta} N_A(U).               \tag{2}
$$
Indeed the count up to $U X^\delta$ lies in a subspace of
dimension at most three, so it is $O(X^{3\delta}N_A(U))$.
To see this, cover the ball of the induced maximum norm on
that subspace by $O(X^{3\delta})$ balls of radius $U/2$,
and take differences within each. The covering bound follows
by taking a maximal separated set and comparing volumes.
From $U X^\delta$ to $R$ use dimension four in the same way.
Here $R/U\gg X^{2\delta}$.

Allowing all integers $1\le t_i\le U$, we have
$$
                \sum_{\mathbf t}N_A(U)\ll U^8 L^2 .            \tag{3}
$$
Fix $t_5,t_6,x_5,x_6$ in $O(U^4)$ ways. Given $x_1,\ldots,x_4$,
the equations determine both $t_1 x_1-t_2 x_2$ and
$t_3 x_3-t_4 x_4$ since $d_1 f_3-d_3 f_1\ne0$. For a pair
$x,y$ not both zero the number of $t,u$ with $tx-uy$ prescribed
is $O(1+U\gcd(|x|,|y|)/\max(|x|,|y|))$. Summing over pairs of
absolute values at most $U$ costs $O(U^2 L)$ by counting the
$O(j)$ primitive directions with maximum norm $j$ and $O(U/j)$
multiples in each. The zero pair costs at most $U^2$. Apply this
twice to prove (3). Equations (2) and (3) give a total cost
$$
        \ll X^{4-\delta}(U/T)^4 L^2=o(X^4/L^{12})
$$
for the bad systems even without prime restrictions.

## 3. Counting prime hits on a good lattice

Let $D$ be the absolute product of the minors between different
families, times all $d_i f_i$. Put
$$
                  \mathfrak S(D)=\prod_{\ell\mid D}(1+C_0/\ell)
$$
over primes, for a sufficiently large fixed $C_0$. For each
good system the number of hits is
$$
              \ll \frac{X^4 g}{L^{12}\prod_i t_i}
                                         \mathfrak S(D).        \tag{4}
$$
We prove this with uniform constants.

Scale by the positive diagonal matrix $B=\operatorname{diag}(t_i/X)$,
so the solutions fit inside a ball of fixed radius in the
affine four-plane. The covolume of $B\Lambda$ is
$$
  \Delta=\det B\,\frac{\sqrt{\det(AB^{-2}A^t)}}g
                           \asymp\frac{\prod_i t_i}{X^4 g}.
$$
Indeed the image $A\mathbb Z^6$ has index $g$ by Smith normal
form. Append lifts of a basis of this image to a basis of the
kernel to get a basis of $\mathbb Z^6$. After scaling, project
the last two vectors orthogonally off the kernel. Their area
times $\Delta$ equals $\det B$. The map $AB^{-1}$ multiplies
this area by $\sqrt{\det(AB^{-2}A^t)}$ to give $g$. Finally
the scaled minors between different families have magnitude
$\asymp X^2$, and all scaled minors are $O(X^2)$.

By goodness the covering radius of $B\Lambda$ is $O(X^{-\delta})$.
Indeed the four spanning vectors have length
$O(U^2 X^{\delta-1})=O(X^{-\delta})$ in these coordinates.
Their parallelepiped already covers by translates, and for the
prime type the corresponding estimate is $O(1/X)$.
In any single residue class modulo $m\Lambda$ in the solution
coset, the number in the ball is therefore
$$
          \frac{V_4+O(mX^{-\delta})}{m^4\Delta}
                      \qquad (m\le X^{\delta/2}),               \tag{5}
$$
where $V_4=O(1)$ is the four-volume of the section of that ball.
Use nearest-point cells of $mB\Lambda$. The boundary layer has
volume $O(mX^{-\delta})$ uniformly, even for a small section.

Sieve by primes $\ell>30$ up to $X^\tau$ with $\tau>0$
sufficiently small compared to $\delta$, skipping $\ell\mid D$.
The reductions of $\Lambda$ fill the kernel modulo $\ell$,
since the kernel is a direct summand and the reduced matrix
has rank two. Each pair of coordinates of a solution is uniform
modulo $\ell$ in the local model, since the other four columns
have rank two. In slot $i$ the two forbidden conditions are
$$
           q_i=0,\qquad d_i t_i q_i-1=0\pmod\ell .
$$
They give distinct classes since $\ell<t_i$ for the semiprime
type and $t_i=1$ otherwise. It follows by the two-term
inclusion-exclusion bounds that the union of the exclusions
has density $12/\ell+O(1/\ell^2)$. Thus the independent
survival product is $\ll L^{-12}\mathfrak S(D)$ by Mertens.

Use [even Bonferroni expansions on successive bands](chen-collision.md#2-the-one-dimensional-sieve)
with the union as a single event per prime. The proof applies
unchanged with these densities since their sum per band
is bounded and each survival factor is bounded below.
The resulting nonnegative majorant has mean at most a constant
times the survival product. Each squarefree modulus in it
has coefficient of magnitude at most one. Take $\tau$ small
enough that all expanded moduli are $\le X^{\delta/4}$.
In (5) even allowing $m^4$ classes for each such modulus the
total error is $O(X^{-\delta/2}/\Delta)$. The main terms
multiply by CRT, proving (4).

## 4. Averaging the indices and the sieve losses

For the prime type (4) already proves (1). For the semiprime
type use the measure $\prod_i 1/t_i$ on prime tuples in the
band. Write $\int$ for summation in this measure, whose total
mass is $O(1)$ by Mertens. We prove
$$
                  \int g^{3/2}\ll1,\qquad
                  \int \mathfrak S(D)^3\ll1 .                 \tag{6}
$$
Hölder then proves (1) by summing (4).

First $g$ divides each $d_i f_i(t_i-t_{i+1})$ for $i=1,3,5$.
It is $\ll U^2$ in all cases. If all three differences vanish,
the mass is $O(T^{-3})$, which by itself would give only
$O((U/T)^3)$. In that case use **one cross minor** to sum
more precisely. Indeed one may take the two smallest of the
three repeated primes, say $a\le b\le c$, to obtain
$g\ll ab$. The contribution is at most
$$
       O\left(\sum_{\substack{1\le a\le b\le c\le U\\a,b,c\ \mathrm{prime}}}
                         a^{-1/2} b^{-1/2} c^{-2}\right)=O(1).
$$
For the last estimate the sum over $a$ is $O(\sqrt b)$ even
over all integers, and the sum over primes $b\le c$ is then
$O(c/\ln(2c))$. The remaining prime sum converges.

Otherwise $g$ is bounded by a fixed constant times the gcd
of the three differences. Bound its $3/2$ power up to this
factor by summing $m^{3/2}$ over common positive divisors
$m\le U$. For $m\le\sqrt T$ the measure of pairs of primes
in one common class modulo $m$, summed over classes, is
$O(1/\varphi(m))$. Indeed for a fixed first prime the reciprocal
sum over the other prime is $O(1/\varphi(m))$ by
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
on dyadic intervals, using $\ln T\gg L$.
Thus the cost is $O(\sum_m m^{3/2}/\varphi(m)^3)=O(1)$.

For $m>\sqrt T$ a pair of distinct primes congruent modulo
$m$ costs $O(L/m)$ by fixing the smaller and summing $1/(jm)$
over positive steps $j$. An equal pair costs $O(1/T)$.
With $r=1,2,3$ unequal pairs the cost is
$$
      \ll L^r T^{r-3}\sum_{\sqrt T<m\le U}m^{3/2-r}=o(1),
$$
since $U/T\le X^{\delta/20}$ and $T\ge X^{.09}$.
This proves the first bound in (6).

By another application of Hölder it suffices for the second
bound to handle a single cross minor $D_{ij}$ raised in the
sieve product to any fixed moment. Fix $t_i$. Up to sign the
minor is
$$
       ((d_i f_j-d_j f_i)t_i+d_j f_i)t_j-d_i f_j t_i .
$$
The coefficients as a function of $t_j$ have gcd dividing
$d_i f_j d_j f_i$. Skip the finitely many primes dividing this
constant, absorbing their cost. At all other primes divisibility
requires at most one residue of $t_j$. Expand the product,
upper bounding it by the sum of $C_1^{\omega(h)}/h$ over
squarefree divisors $h$ of the minor away from the skipped
primes, where $C_1$ depends on the moment.
For $h\le\sqrt T$ use the same Brun–Titchmarsh estimate to
bound the integral by a constant times the convergent series
$\sum_h C_1^{\omega(h)}/(h\varphi(h))$ over squarefree $h$.
Larger divisors cost at most
$T^{-1/2}(1+C_1)^{\omega(|D_{ij}|)}=o(1)$ pointwise by
$0<|D_{ij}|\ll U^2$ and the elementary factorial bound for the
number of distinct prime factors. This proves (6) and the
triple estimate.
