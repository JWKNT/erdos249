# A power saving in the unused width for fixed numbers of rows

For every fixed $d\ge1$ the [cube subset sum lemma](../../cube.md#1-a-subset-sum-result-for-arbitrary-shifts)
works on intervals of length $Y^{1-\delta}$ for
$$
                        0<\delta<\frac1{3\cdot2^d+2}.             \tag{1}
$$
The subset sum radius can be taken to be
$c_d Y^{2-\delta}/(\ln Y)^6$. The argument does not require
primes in short intervals at moduli of any fixed positive power
of $Y$. The intermediate cube runs over **composites as well as
primes**. We remove large denominators by varying its multiplier
and counting prime factors. Primes in progressions are needed at
the end only for moduli $Y^{o(1)}$.

In particular the [full-width equivalence](full-width.md) holds
with
$$
                   m=K-\lceil K^{1-\delta}\rceil
$$
when $|J\cup(J+1)|+1\le d$. Thus, for example, $F_0=1$ and every
weighted residue simultaneously at this many bits, on unbounded
depths, is equivalent to irrationality for every $\delta<1/26$.
The witnesses may depend on the residue. The exact shifted rows,
bounded-gap choices of depths and reduction to all smaller moduli
remain as in that equivalence. Section 7 also treats growing $d$.

## 1. The short interval and its real covariance

Let $d$ be fixed and let $0\le j_1,\ldots,j_d\le Y$ be distinct
integers. Write $a_n=\varphi(n)/2$. Work on an interval of length
$H\asymp Y^{1-\delta}$ with endpoints between fixed positive
multiples of $Y$. Take two separated bands in its interior,
each of length comparable to $H$. Let $\mathcal M$ consist of the
odd indices of the first band and the even indices of the second.
The bands have distances comparable to $H$ from each other and
from the ends. Put
$$
 v_m=(a_{m+j_i})_{i=1}^d,\qquad b_m=\pm v_m,\qquad
 G=\sum_{m\in\mathcal M}b_mb_m^{\mathsf T},\qquad L=\ln Y.
$$
The signs are arbitrary. The desired conclusion is that every
integer point within the stated radius of $\tfrac12\sum_m b_m$
is a subset sum. Constants can also depend on the band and interval
comparisons and on $\delta$.

Uniformly in the shifts,
$$
              H Y^2 L^{-6} I\ll G\ll H Y^2 I.                \tag{2}
$$
For the lower bound take a real unit vector $\xi$ and choose
$i$ with $|\xi_i|\ge d^{-1/2}$. Choose a prime $l\in[L^2,2L^2]$
dividing no nonzero shift difference, possible by the prime
number theorem since there are $O_d(L)$ excluded primes.
On one band with parity $\sigma$, compare the two classes of
$m\bmod 2l$ with that parity and residues $-j_i$ and $r\bmod l$,
where $r$ avoids all $-j_h$. In such a class of residue $u\bmod l$
the sum of $a_{m+j_h}$ equals
$$
 \frac1{4l}\int_{\rm band}(t+j_h)\,dt
   \left(1-\frac{\mathbf1_{2\mid\sigma+j_h}}2\right)
   \left(1-\frac{\mathbf1_{l\mid u+j_h}}l\right)
   \prod_{p\ne2,l}(1-p^{-2}) +O(YL).
$$
Indeed extract the factors at $2,l$, expand the other factors
using the Möbius divisor sum, and use one progression of step
$2la$ per divisor $a$ coprime to $2l$. Replacing the weighted
progression sum by its integral costs $O(Y)$ before the weight
$1/a$. The tail after divisors of size $O(Y)$ is absorbed.
The difference for $\xi\cdot v_m$ has magnitude $\gg_d HY/l^2$,
since only the $i$-th main term changes. Cauchy–Schwarz over
$O(H/l)$ positions proves (2).

## 2. Counting all surviving multipliers

Use the [cube construction](../../cube.md#2-isolating-a-coordinate-by-the-cube)
with $c=2^d$ and
$$
                \alpha=c\delta,\qquad 3\alpha+2\delta<1 .
$$
Fix $i$ and let $p$ range over primes in
$[C Y^\delta,2C Y^\delta]$ dividing no nonzero shift difference.
Choose the constant $C$ sufficiently large in terms of the fixed
parameters. For clarity the following are the relevant parts of
the construction. Let $P$ be the product of primes through
$\max(c,d+1)$ and put
$$
 e_v=p+P\sum_{h=1}^d2^{h-1}v_h,\quad D=\prod_v e_v,\quad
 m_v=D/e_v\qquad(v\in\{0,1\}^d).
$$
These are pairwise coprime $e_v$ with no prime factors through
$d+1$. Choose $0\le B<D$ making
$y_v=B-P\sum_h2^{h-1}v_hj_h$ divisible by $e_v$ for every $v$.
Use the indices $M_v(n)=m_vn+y_v/e_v$. Write
$$
 m_0=D/p,\quad g=(m_0,B/p+j_i),\quad r=m_0/g,\quad
 b=(B/p+j_i)/g .
$$
Thus $M_0(n)+j_i=g(rn+b)$ and $(r,b)=1$.

Take $m_0 n$ in the middle third of the band with parity
$1-j_i\bmod2$. All $M_v(n)$ are then in that band geometrically.
Indeed $m_v/m_0=p/e_v=1+O_d(1/p)$ and
$|y_v/e_v|\le m_v+O_d(Y/p)$, where $m_v\ll Y^{(c-1)\delta}=o(H)$
and $C$ can make the $O_d(Y/p)$ errors as small a fraction of
$H$ as needed. These indices all have the same parity.

Impose only $rn+b\equiv p\bmod 2p$ at first. This fixes a class
of $n\bmod 2p$ since $r$ is odd and $p\nmid m_0$.
The integers
$$
                       u=(rn+b)/p
$$
are in a reduced progression of step $S_0=2r$, have size
$\asymp Y/(gp)$, and number
$$
                 N\asymp H/(m_0 p)\asymp Y^{1-\alpha-\delta}.       \tag{3}
$$
The parity of $M_0(n)$ is now correct. Remove $p\mid u$ and,
for each prime $l\mid m_0$, remove $l\mid u$ and all
$l\mid M_v(n)+j_h$ at the unique vertex $v$ with $l\mid e_v$.
At $l$ this removes at most $d+1<l$ classes, since $l\nmid m_v$
and $(r,b)=1$. Inclusion-exclusion leaves
$\gg_d N/L^{O_d(1)}$ survivors. In detail, the main fraction
is at least $(1-1/p)\prod_{l\mid m_0}(1-(d+1)/l)$, at least
a fixed inverse power of $L$ by Mertens' estimate. The total
interval error is at most $2(d+2)^{\omega(m_0)}=Y^{o(1)}$
by the elementary factorial bound for the number $\omega$ of
distinct prime divisors.

At every survivor all multiplications by $e_v$ on the shifted
arguments are coprime except at $(0,i)$. There $p$ divides
$M_0(n)+j_i=gpu$ and $g,p,u$ are pairwise coprime. The cube
identity, by flipping bit $h$ at shift $j_h$, reads
$$
  \sum_v(-1)^{|v|}\varphi(e_v)(\xi\cdot v_{M_v(n)})
       =-B_i\xi_i a_u,\qquad B_i=(p-1)\varphi(g).             \tag{4}
$$
This only needs $u$ coprime to $gp$, with no primality condition.
We may **sum over all $p$** while retaining bounded multiplicity.
Indeed, for a given $m=M_v(n)$ and fixed $v\ne0$, reduction of
$e_vm=Dn+y_v$ modulo $p$ gives
$$
                 p\mid P\sum_h 2^{h-1}v_h(m+j_h).
$$
This is a positive integer $O_d(Y)$, with $O_{d,\delta}(1)$
prime divisors $p\gg Y^\delta$. At $v=0$ use $p\mid m+j_i$.
Each $M_v(n)$ is injective in $n$ once $p$ is fixed. Thus with
$\|\cdot\|$ denoting distance to the nearest integer, the triangle
inequality, Cauchy–Schwarz and the integer coefficients in (4) give
$$
 \sum_p\sum_{u\ {\rm surviving}}\|B_i\xi_i a_u\|^2
           \ll_{d,\delta} Y^{2\delta}\mathcal E(\xi),\qquad
 \mathcal E(\xi)=\sum_{m\in\mathcal M}\|\xi\cdot b_m\|^2.   \tag{5}
$$
Here $B_i,g,u$ and the progression all depend on $p$.

## 3. Rational approximation from composite arguments

Suppose $\mathcal E(\xi)\le L^2$ with
$\xi\in[-1/2,1/2]^d$. In a reduced progression as in (3),
$$
                 \sum_u \tau(u)\ll N L+\sqrt Y.              \tag{6}
$$
Indeed sum divisors up to $O(\sqrt Y)$, multiplying by two.
Only divisors $t$ coprime to $S_0$ occur and each costs at most
$N/t+1$. Consequently we may discard $\tau(u)>L^{C_d'}$ for
a sufficiently large constant and still retain
$N/L^{O_d(1)}$ survivors, each with $\omega(u)=O_d(\ln L)$.

Put $A=gpu$. By (3) and the prime number theorem there are
$\gg Y^{1-\alpha}/L^{O_d(1)}$ surviving pairs $(p,u)$ after
this restriction. For a fixed $\varphi(A)\ll Y$ the number of
these pairs is $Y^{o(1)}$. Indeed $(p-1)\mid\varphi(A)$ gives at
most $\tau(\varphi(A))=Y^{o(1)}$ choices of $p$ by the elementary
divisor bound. Once $p$ is fixed, $g$ is determined, hence so
is $\varphi(u)=\varphi(A)/B_i$.

To count $u$ write it as a product of
$k=O_d(\ln L)$ distinct-base prime powers. Their totients form
an ordered factorization of $\varphi(u)$ into $k$ factors.
Prime divisors below $\sqrt L$ have at most
$(O(L))^{k\sqrt L}$ allocations. Above this cutoff the
$O(L/\ln L)$ prime factors with multiplicity have at most
$k^{O(L/\ln L)}$ allocations. Both bounds are $Y^{o(1)}$.
For each factor and each specified exponent there is at most
one underlying prime, by monotonicity of $t^{j-1}(t-1)$.
Allowing $O(L)$ exponents per factor and all $k$ preserves the
bound.

By (5) and this multiplicity bound there are at least
$Y^{1-\alpha-o(1)}$ distinct integers $w=a_A=B_i a_u\ll Y$ with
$$
      \|w\xi_i\|\le\eta=Y^{-1/2+\alpha/2+\delta+o(1)} .
$$
Here take the $Y^{o(1)}$ factor in $\eta$ to be a sufficiently
large fixed power of $L$ so that the failures in (5) cost less
than half the surviving count before passing to distinct values.

By Dirichlet approximation write $\xi_i=b_i'/q_i+\rho$ with
$(b_i',q_i)=1$, $1\le q_i\le Y$ and $|\rho|\le1/(Yq_i)$.
Every good $w$ satisfies $\|b_i'w/q_i\|\le\eta+O(1/q_i)$.
Consequently the good integers occupy $O(1+q_i\eta)$ classes
and number at most $O(Y/q_i+Y\eta)$. Since $Y\eta$ is negligible
by $3\alpha+2\delta<1$, we have $q_i\le Y^{\alpha+o(1)}$ and
$q_i\eta=o(1)$. Thus only $O(1)$ classes occur. Within any
one of them $w\rho$ ranges over a bounded interval, and it must
lie in one of $O(1)$ intervals of length $2\eta$ as $w$ varies
over good integers. If $\rho\ne0$ this gives a count of at most
$O(1+\eta/(q_i|\rho|))$. We conclude, including $\rho=0$, that
$$
 \xi_i=b_i'/q_i+O\left(Y^{-3/2+3\alpha/2+\delta+o(1)}/q_i\right),
 \qquad q_i\le Y^{\alpha+o(1)}.                             \tag{7}
$$

## 4. Removing the power-sized denominators

Fix (7) for each coordinate. We show $q_i=Y^{o(1)}$ before
combining denominators. This avoids a factor $d$ in (1).

Write $q=q_i$ and $Z=\exp(L^{3/4})$. For $U\ge Z$ we use
$$
    \sum_{t\mid q,\ t>U}1/t\le U^{-1/2}\exp(O(\sqrt L)).   \tag{8}
$$
Indeed the unrestricted sum with exponent $1/2$ is at most
$\prod_{l\mid q}(1-l^{-1/2})^{-1}$, bounded as stated by
ordering the $O(L)$ primes.

Repeat Section 2 with a fresh choice of $p$ adapted to $q$.
We may require simultaneously for each $e=e_v$ that
$$
    \tau(e)\le L^4,\quad (e,q)\le Z,\quad
          (l-1,q)\le Z\quad\text{for every prime }l\mid e .
$$
Indeed for a fixed offset $e-p$ count excluded candidates even
over all integers $e\ll_d Y^\delta$. The divisor count bound
costs $O_d(Y^\delta/L^3)$ by the elementary divisor sum.
The second exclusion costs
$O_d(Y^\delta\sum_{t\mid q,t>Z}1/t)$.
The last costs at most
$$
   O_d\left(Y^\delta\sum_{t\mid q,t>Z}
          \sum_{l\ll_d Y^\delta,\ l\equiv1\bmod t,\ l>1}1/l\right)
       \ll_d Y^\delta L\sum_{t\mid q,t>Z}1/t .
$$
By (8) the total loss is $o(Y^\delta/L)$, so primes remain.
In particular for this new construction
$$
           (S_0,q)\le 2Z^{c-1},\qquad (B_i,q)=Y^{o(1)}.     \tag{9}
$$
Indeed $r\mid m_0$, and the factors of $\varphi(g)$ come from
a divisor of $m_0$ and $O_d(\ln L)$ numbers $l-1$ with
$l\mid m_0$. The factor $p-1$ is included by $e_0=p$.

Now for all but $o(N/L^A)$ members of the progression (3), for
every fixed $A$, one has
$$
        (u,q)\le U,\qquad (l-1,q)\le U
          \quad\text{for every prime }l\mid u,
                  \qquad U=Z^{10c}.                         \tag{10}
$$
For the first condition count multiples of $t\mid q$, $t>U$
as in (6). This costs at most
$N\sum_{t\mid q,t>U}1/t+\tau(q)$. Here
$\tau(q)=Y^{o(1)}$ by the elementary divisor bound, also
following by splitting primes at $\sqrt L$ as in Section 3.
For $l\le\sqrt Y$ in the second condition count multiples of
$l$ in the progression. The count is
$O(N L\sum_{t\mid q,t>U}1/t+\sqrt Y)$, charging the unit errors
only once per prime. If $l>\sqrt Y$, write $u=v l$ with
$v\ll\sqrt Y$ coprime to $S_0$. For each $t\mid q$, $t>U$,
the congruences on $l$ put it in at most one class modulo
$\operatorname{lcm}(S_0,t)$. Its interval has length at most
$N S_0/v$, giving a total cost
$$
 \ll N L(S_0,q)\sum_{t\mid q,t>U}1/t+\sqrt Y\,\tau(q).
$$
All bounds are $o(N/L^A)$ by (8)–(9) and $1-\alpha-\delta>1/2$.

Combining (6), (9), (10) and the surviving count, we have
$\gg Y^{1-\alpha}/L^{O_d(1)}$ pairs $(p,u)$ with
$(q,B_i a_u)=Y^{o(1)}$. Indeed $\varphi(u)$ divides
$u\prod_{l\mid u}(l-1)$ and $\omega(u)=O_d(\ln L)$ here.
By (5) at least one of them has
$\|B_i\xi_i a_u\|\le Y^{-1/2+\alpha/2+\delta+o(1)}$.
But $B_i a_u\ll Y$, so (7) gives
$$
     q\|B_i b_i'a_u/q\|\ll
            Y^{-1/2+3\alpha/2+\delta+o(1)}<1
$$
since $3\alpha+2\delta<1$. Hence $q\mid B_i a_u$, proving
$q=Y^{o(1)}$ as promised.

## 5. The only remaining prime input

Take $Q=\operatorname{lcm}_i q_i=Y^{o(1)}$ by fixed $d$.
For $x\asymp Y$, $h\asymp Y^{1-\delta}$, every reduced class
modulo $D=Y^{o(1)}$ has at least $Y^{1-\delta-o(1)}$ primes in
$(x-h,x]$. To verify this use
[Thorner–Zaman, Theorem 1.1 and (1.2)](https://arxiv.org/pdf/2108.10878v2#page=1).
Take modulus two if $D=1$. Their main term for the sum of
$\ln p$ is $\lambda h/\varphi(D)$. In the exceptional case
$1-\beta_1\gg D^{-1/2}$ and $\lambda\gg D^{-1/2}$ since the
integration variable exceeds $x/2$. In all cases the main term
is $Y^{1-\delta-o(1)}$, above $x^{32/37+1/200}$ by (1).
The denominator of their error exponent is
$\ln D+O(L^{2/3}(\ln L)^{1/3}+L^{2/5}(\ln L)^{1/5})=o(L)$.
Thus the relative error tends to zero. Dividing by $\ln x$
gives the claim.

If a coordinate $b_i'/q_i$ in (7) is nonintegral, choose distinct
primes $l_h\equiv1\bmod 2Q$ for $h\ne i$, avoiding all nonzero
shift differences, of sizes $Y^{o(1)}$. For example the preceding
prime estimate with $\delta=0$ at scale
$X=\exp(\sqrt{L\ln(2QL)})=Y^{o(1)}$ gives $X^{1-o(1)}$
choices in $(X/2,X]$, since $Q=X^{o(1)}$. This exceeds $O_d(L)$.

In the band of parity $1-j_i\bmod 2$ take indices $m$ with
$P'=m+j_i$ prime satisfying
$$
 P'\equiv-1\pmod{2Q},\qquad
 P'\equiv j_i-j_h\pmod{l_h}\quad(h\ne i).
$$
These specify one reduced class modulo $Y^{o(1)}$. The preceding
prime estimate supplies $Y^{1-\delta-o(1)}$ indices. Here
$a_{P'}\equiv-1\bmod Q$ and $Q\mid a_{m+j_h}$ for $h\ne i$.
By (7) each contributes at least $(2Q)^{-2}$ to
$\mathcal E(\xi)$, impossible. Thus all fractions in (7) are
integers and the fundamental box gives
$$
                    |\xi|\le Y^{-3/2+3\alpha/2+\delta+o(1)} .
$$
In particular all $|\xi\cdot b_m|=o(1)$ on this low energy set.
There is no wrap modulo one, so by (2) we can sharpen the bound to
$|\xi|\ll L^4/(Y\sqrt H)$ there.

## 6. Exact sums and application

For a target deviation $t=z-\tfrac12\sum_m b_m$ of norm at most
$c_d HY/L^6$, (2) puts
$p_m=1/2+b_m^{\mathsf T}G^{-1}t$ in $[1/4,3/4]$ for sufficiently
small $c_d$. Use the independent Bernoulli Fourier inversion of
[the cube proof](../../cube.md#4-exact-subset-sums).
The high energy contribution is $O(\exp(-c' L^2))$. At low energy
the absolute sum of cubic Taylor errors is
$O(H(L^4/\sqrt H)^3)=o(1)$, so the real part of the centered
integrand is positive there. On a ball of radius
$c_d'/(Y\sqrt H)$ it is bounded below by a positive constant by
the upper bound in (2). This polynomial contribution dominates,
proving the subset sum assertion.

Finally use $Y=K+1$ and the interval
$[2K-\tfrac12 K^{1-\delta},2K]$ for the pairs in
[the full-width argument](full-width.md#2-the-switches-and-their-center).
With $m=K-\lceil K^{1-\delta}\rceil$, the free positions end at
$K+3+m$, before that interval. The grid proof still applies
because the unused width has bounded increments and
$m(K+1)-m(K)\in\{0,1\}$. The required deviations are
$O_d(K^{3/2})=o(HY/L^6)$. The same switches therefore give
all the stated exact rows and all residues. The converse is
unchanged.

## 7. Uniformity for a growing number of shifts

In fact fix $0<\epsilon<1/2$ and $0<\kappa<1/3$. For all large
$Y$ we may take
$$
   1\le d\le(1/2-\epsilon)\log_2 L,\qquad
   c=2^d,\qquad \delta=\frac{\kappa}{c+1}.
$$
Then $3\alpha+2\delta\le3\kappa<1$ and $\delta<1/9$. The
uniform subset sum radius is $HY/L^7$. Here are details of the
dependence on dimension.

* In Section 1 there are $O(d^2 L)$ excluded primes, still
  negligible in $[L^2,2L^2]$. The selected coordinate has size
  at least $1/\sqrt d$ so the lower bound in (2) becomes
  $HY^2/(d L^6)$ up to an absolute factor. The upper bound
  is $O(dHY^2)$.
* In Section 2 take the lower endpoint for $p$ to be
  $X_0=Y^\delta(10Pc)^2$, with upper endpoint $2X_0$. Here
  $\ln P=O(c\ln(2c))$, even by the factorial bound. Thus
  $\ln(2X_0)=\delta L+O(c\ln(2c))$ and
  $c^2\ln(2c)=o(L)$. The band comparison holds uniformly as
  $d\to\infty$ since $Pc Y/p=o(H)$. For bounded $d$ multiply
  $X_0$ by a sufficiently large constant depending on the band
  comparisons if necessary. We have $D=Y^{\alpha+o(1)}$,
  $N=Y^{1-\alpha-\delta+o(1)}$ and $p=Y^{\delta+o(1)}$,
  with $X_0$ growing faster than any power of $L$.
* In inclusion-exclusion the main fraction is at least
  $\exp(-O((\ln L)^2))$. Indeed $l>\max(c,d+1)$ and the sum of
  $1/l$ over the prime divisors is $O(\ln L)$ by Mertens' bound.
  The interval error is $\exp(O((L/\ln L)\ln(d+2)))=Y^{o(1)}$.
  In (5) each $m$ is used $O(c/\delta)$ times, counting vertices,
  by the same positive-integer divisibility test, since $PcY$
  has logarithm $O(L)$. Thus the right side of (5) has factor
  $Y^{2\delta+o(1)}$.
* In (6) keep $\tau(u)\le\exp(C_1(\ln L)^2)$ with $C_1$ sufficiently
  large. Hence $k=O((\ln L)^2)$, and the two allocation bounds
  are still $Y^{o(1)}$. In the definition of $\eta$ choose a
  factor $Y^{o(1)}$ large enough to discard at most half the
  surviving pairs. For instance take the square root of twice
  the right side bound in (5) at $\mathcal E=L^2$ divided by
  the lower bound for the pair count, as the full value of
  $\eta$. Now (7) holds with uniform little-oh errors.
* To keep control of common divisors in Section 4 take
  $Z=\exp((\ln L)^3)$. Replace (8) by
  $$
       \sum_{t\mid q,t>U}1/t
       \le U^{-1/\ln L}\exp(O(\ln L))\qquad(U\ge Z).
  $$
  Indeed the Euler product with exponent $1-1/\ln L$ has
  logarithm at most $O(\sum_{2\le j\le C L}j^{-1+1/\ln L})
  =O(\ln L)$ by ordering the primes. In the selection of $p$
  bound the exclusions per offset by
  $O(X_0/L^3+X_0 L\exp(-(\ln L)^2+O(\ln L)))$ as before,
  so their union over $c$ offsets is $o(X_0/L)$.
  In (10) take $U=Z^{10c\ln L}$. The estimates there, even
  after multiplication by $2Z^{c-1}$, give exceptional counts
  $o(N\exp(-C_2(\ln L)^2))$ for every fixed $C_2$. The
  $\sqrt Y\tau(q)$ error is harmless as $N\ge Y^{2/3+o(1)}$
  and $Z^c=Y^{o(1)}$. Since $\omega(u)=O((\ln L)^2)$ and
  $\omega(m_0)=O(c\ln L)$ on the restricted choices,
  $\ln\gcd(q,B_i a_u)\ll c(\ln L)^6$. Thus the divisibility
  conclusion of Section 4 yields
  $\ln q_i=O(c(\ln L)^6)$.
* In Section 5, $\ln Q\ll c(\ln L)^7$ and the auxiliary scale
  there satisfies $d\ln X=o(L)$. Hence the full modulus for
  the last primes is $Y^{o(1)}$ as required. We get
  $|\xi|\le Y^{-3/2+3\alpha/2+\delta+o(1)}$ and then
  $|\xi|\ll \sqrt d\,L^4/(Y\sqrt H)$ on $\mathcal E\le L^2$.
  In Section 6 the tilt is $O(d^{3/2}/L)=o(1)$ at the stated
  radius. The cubic sum is $O(H(dL^4/\sqrt H)^3)=o(1)$.
  The box $[-Y^{-2},Y^{-2}]^d$ has integrand with real part
  at least $1/2$ for large $Y$ and volume
  $\exp(-O(dL))\gg\exp(-c'L^2)$ for every fixed $c'>0$.

For the application with a varying dimension cap, take any fixed
$0<\epsilon<1/2$ and use the smooth choice
$$
     m(K)=K-\left\lceil K\exp\left(-\frac{\kappa}{2}
                             (\ln K)^{1/2+\epsilon}\right)\right\rceil.
$$
Indeed with $Y=K+1$ and
$d\le(1/2-\epsilon)\log_2\ln K$, the available interval after
the free positions is longer than $Y^{1-\kappa/(2^d+1)}$ by a
factor tending to infinity. Take a subinterval of this length.
The unused width before rounding has derivative tending to zero,
as needed for the grid argument. The subset sum radius dominates
the $O(2^d d K^{3/2})$ error in the simultaneous row adjustment.
This gives the [same equivalence](full-width.md) in this smaller
loss range, provided $|J\cup(J+1)|+1\le(1/2-\epsilon)\log_2\ln K$.
