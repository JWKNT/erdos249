# Large prime factors on every row progression

At one actual input of the [disjoint trial](paired-disjoint.md),
we prove the largest-prime law and give a sharpness result
for conditional binary words. No averaging over physical
starts, slots, gaps or steps is needed.

## 1. Statement

Use $m=\lfloor\log_2 X\rfloor+1$, $P=m/10$,
$\Pi=\prod_{p\le P}p$ over primes and $d_0=4p_*\Pi$ for the
original step prime $m^3\le p_*\le2m^3$. At one remote address
write $z=z_*+d_0r$, $X\le z\le5X$, for $r$ uniform on the $N$
rows starting at $N=\lfloor X^{.8}\rfloor$. Put
$$
     g=(z_*,d_0),\quad W=z/g,\qquad a_g=1-\log_X g .
$$
Then for $0<x<1$
$$
    \boxed{\Pr(P^+(W)\le X^{a_g x})=\mathcal D(1/x)+o(1),}     \tag{1}
$$
where $P^+$ is the largest prime factor and $\mathcal D$ is
the Dickman function, one on $[0,1]$, with
$u\mathcal D'(u)=-\mathcal D(u-1)$ for $u>1$. The estimate
is uniform in the trial and in $x$ on compact subintervals.
In particular for $0<\beta<\rho<a_g/2$ with fixed positive
margins,
$$
   \Pr\big(X^{a_g-\rho}<P^+(W)\le X^{a_g-\beta}\big)
                      =\ln\frac{a_g-\beta}{a_g-\rho}+o(1).      \tag{2}
$$

We may also restrict to one row class modulo $D=X^{o(1)}$
and one interval leaving $X^{.8+o(1)}$ rows. In this version
replace $d_0$ by $d_0D$ in the gcd and use the offset of the
new progression. The change to $a_g$ is $o(1)$. The extra
factor in the gcd divides $D$ so cannot affect the presence
of prime factors above any fixed positive power of $X$.

## 2. Counting prescribed large factors

In either version $W$ runs over a unit class $b\bmod R$ in
$[Z,Z+L]$, with $R$ the stride after dividing by $g$.
Move the endpoints between consecutive rows to have
$L/R$ equal to the row count. We have
$$
 \begin{gathered}
 a_g\ge .855,\quad Z\asymp X^{a_g},\quad L/R=X^{.8+o(1)},\\
 R\le X^{.1/\ln 2+o(1)},\qquad L/Z=X^{-.055730\ldots+o(1)}.
 \end{gathered}                                                  \tag{3}
$$
The product of the full powers of primes occurring at least
twice in $R$ divides $8D^2$, with $D=1$ for the original
trial. Every prime factor of $R$ is $X^{o(1)}$.

Fix $0<\theta<1$ and $0<\epsilon<.01$, and let $Q$ divide $R$.
For a fixed positive number $j\le1/\theta$ of primes $q_i$
in prescribed intervals in $[X^\theta,5X]$ and unit classes modulo
$Q$, put $A=\prod_i q_i$. Restrict $A\le X^{a_g-\epsilon}$.
There exists $c=c(\epsilon,\theta)>0$ such that
$$
 \sum_{q_1,\ldots,q_j}^{\prime}
  \left(\#\{a\ge1: Z\le Aa\le Z+L,\ Aa\equiv b\bmod R\}
               -\frac L{RA}\right)
                       \ll (L/R) X^{-c}.                       \tag{4}
$$
The prime on the sum requires distinct primes. For $A\le X^{.7}$
round individually at total cost $X^{.7+o(1)}$ since $A$ is a
unit and divisor multiplicities are $X^{o(1)}$.

On the rest, repeated prime factors among the $q_i$ may be
included at a power saving. For a fixed $p\ge X^\theta$ with
$p^2\mid z$ the progression probability is $\le1/p^2+O(R/L)$,
and $p\ll\sqrt X$. The same reasoning allows replacement of
any prime indicator by $\Lambda(v)/\ln v$ in its interval.
Indeed powers $p^e\ge X^\theta$ with $e\ge2$ give reciprocal
sum $O(X^{-\theta/2}\ln X)$ and number $O(\sqrt X\ln X)$
by dyadic counting. Their possible bases are coprime to $R$
when the power divides $z/g$. In the reciprocal main sum the
same bounds apply, by summing the other variables with
reciprocal weights. Impose $(A,R)=1$ throughout. Individual
multiplicities of tuples are $X^{o(1)}$, also with these powers.

Replace the interval indicator by a smooth function $w(y)$
supported in $[Z,Z+L]$, taking values in $[0,1]$ and equal to
one away from edges of width $X^{-.001}L$, with derivatives of
order $d$ bounded by $O_d((X^{.001}/L)^d)$. The cost at either
side is $O((L/R)X^{-.001+o(1)})$, replacing $L$ in the main
term by $I_w=\int w$. Dyadically subdivide the prime ranges and
any factors in a convolution below. Enforce the interval for
$A$ itself throughout. The following two sections establish the
estimate for all resulting sums.

## 3. Short hybrid sums at the cofactor

For $X^{\epsilon/2}\le U\le X$, every subinterval $\mathcal U$
of $[U,2U]$, each character modulo $R$ and $|v|\le X^{.061}$,
one has, with some $c_0=c_0(\epsilon)>0$,
$$
 \sum_{a\in\mathcal U}\chi(a)a^{iv}
   =\mathbf1_{\chi=\chi_0}\frac{\varphi(R)}R
                \int_{\mathcal U} y^{iv}dy+O(U X^{-c_0}).       \tag{5}
$$

Here are proofs to cover even the smallest fixed cofactor exponents.
For $v=0$, use inclusion and exclusion on unit conditions. If the
conductor of a nonprincipal character is $<X^{\epsilon/20}$,
each complete period of the primitive character sums to zero and
the remaining restrictions cost $2^{\omega(R)}=X^{o(1)}$ terms.
The principal case follows directly by rounding.

Otherwise reserve a squarefree divisor $F$ of the conductor
between $X^{\epsilon/40}$ and $X^{\epsilon/30}$ composed of
odd primes of exponent one in $R$, possible by the size conditions.
It is coprime to the complementary part $R/F$ and the character
at each prime of $F$ is nontrivial. Factor $R/F$ into a bounded
number $s=O_\epsilon(1)$ of coprime factors $d_i\le X^{\epsilon/20}$
by grouping its prime powers. At these factors extend each
character by value one at nonunits, separately maintaining the
unit condition by inclusion and exclusion. On writing $a=dn$
for $d\mid\operatorname{rad}(R/F)$, terms with
$d>X^{\epsilon/10}$ cost $O(U X^{-\epsilon/10+o(1)})$ in all.
For the rest put $V=U/d\ge X^{.4\epsilon}$. The extended factors
are unit functions periodic modulo $d_i$, and the remaining
character is a constant times $\chi_F(n)$.

Apply van der Corput differencing once per factor with positive
shifts $d_i h_i$ where $h_i\le\lfloor V/d_i\rfloor$.
In detail, for a sequence of modulus at most one supported on an
interval of length at most $V$, Cauchy on the average over
$H'$ translates by multiples of $d_i$ with $d_iH'\le V$ bounds
its squared normalized sum by
$$
 O\left(\frac1{H'}+\frac1{H'}\sum_{h=1}^{H'}
       \frac1V\left|\sum_n b(n+d_i h)\overline{b(n)}\right|\right).
$$
Each step cancels that periodic factor. Iterating with Jensen
leaves the $2^s$-th power bounded by a constant times the sum
of diagonal costs and the mean final normalized absolute sum.

The final summand is the product of $2^s$ translates of
$\chi_F$ and its conjugate at the subset sums of the shifts.
Let $F_0\mid F$ contain exactly those primes at which two subset
sums coincide. At the other primes the complete sum is
$O_s(\sqrt p)$ by the [Weil bound for multiplicative characters
of polynomials, Theorem 1.5](https://math.ucr.edu/~mcc/paper/DubProc.pdf#page=2), since a linear root has multiplicity $1$ or
$\operatorname{ord}(\chi_p)-1$ and all are distinct.
Thus complete periods and one remainder cost after normalization
$$
                 X^{o(1)}\sqrt{F_0/F}+O(F/V).
$$
For $e\mid F$, $\Pr(e\mid F_0)\le 2^s C_s^{\omega(e)}/e$.
Indeed the shifts are independent and each $h_i$ ranges over
more than $e$ terms. Reduce modulo $e$ and use at each prime
the union bound over nontrivial linear equations. Consequently
$\mathbb E\sqrt{F_0}\le X^{o(1)}$ by summing over divisors.
This gives a fixed power saving at $v=0$. Partial summation
then proves (5) for $|v|\le X^\eta$ for sufficiently small
fixed $0<\eta<\epsilon/50$.

For $|v|>X^\eta$ factor **all** of $R$ as above without reserving
$F$, extending local characters and applying the same inclusion
and exclusion. Increase $s$ by factors one so $s\ge 10/\epsilon$.
Use $h_i\le\lfloor D_0/d_i\rfloor$ with
$$
               D_0=V(X^{\eta/2}/|v|)^{1/s}.
$$
The diagonal costs are power small since $D_0\ge V X^{-.061/s}$.
Outside probability $O_s(X^{-\eta/(4s)})$ all shifts are at least
$D_0X^{-\eta/(4s)}$. On any nonempty final interval all combined
arguments are in $[V,2V]$. The phase is $v$ times the $s$-fold
difference of $\ln n$. Its second derivative has modulus
$\asymp_s |v|\prod_i(d_i h_i)/V^{s+2}$ by iterated integration,
so lies between constant multiples of
$X^{\eta/4}/V^2$ and $X^{\eta/2}/V^2$. The second derivative
test bounds the normalized sum by
$O_s(X^{\eta/4}/V+X^{-\eta/8})$. The principal integral itself
is $O(U/|v|)$. This proves (5).

## 4. Splitting the large product

On each box, if the prime variables admit a split into two
groups of products $B_1,B_2$ each of size at least $X^{.215}$,
use the two-group estimate below. Otherwise one factor is of
size $>X^{.46}$. To see the split, any factor with log-base-$X$
size between $.22$ and the total minus $.22$ suffices. If all are
smaller than $.22$, accumulate to $.22$, leaving at least $.26$
up to $o(1)$ errors. Use lower dyadic endpoints in this argument,
allowing $o(1)$ for the finite box widths.

Expand the large factor by Vaughan's identity with $V_0=X^{.225}$,
$$
 \Lambda=\mu_{\le V_0}*\ln-\mu_{\le V_0}*1*\Lambda_{\le V_0}
         +\mu_{>V_0}*1*\Lambda_{>V_0}+\Lambda_{\le V_0}.
$$
Indeed $\mu*1$ is the identity of convolution and $1*\Lambda=\ln$.
The last term vanishes. The third has two groups. For the first
two apply the same partition argument to the new factors.
The only possible large factor without a split is a **free**
integer variable $v$ weighted by $1$ or $\ln v$. All other
old prime factors in this case had total log size below $.22$
up to $o(1)$ and the new restricted factors have size
$\le X^{.225}$. Subdivide any new factors dyadically.

For two groups, conditions on products extending across groups
can be separated at cost $O((\log X)^{O(1)})$ in summed absolute
weight. For a sharp interval on a product of integer variables,
convolve its indicator in the logarithmic coordinate by a smooth
probability kernel of width $X^{-10}$ after moving endpoints to
half-integers in the ordinary coordinate. This leaves all tested
integer values unchanged since the products involved are $O(X^2)$.
The Fourier transform has integrable absolute value of order
$O(\log X)$ by bounding it by
$O(\min(\log X,1/|t|)(1+|t|X^{-10})^{-2})$.
Each Fourier term factors into unit powers. Incorporate the
reciprocal logarithm for a replaced prime by partial summation
on its interval. The corresponding class condition modulo $Q$
separates by character orthogonality. The number of these
operations is bounded in terms of $\theta$.

Let $B,C$ denote the scales of the two products. Each grouped
coefficient is $X^{o(1)}$ by the elementary fixed-order divisor
bound. Write the Dirichlet polynomials on these scales as
$P_B(\chi,v)=\sum_{n\asymp B} c_n\chi(n)n^{iv}$ and $P_C$
likewise, with implicit constants dependent on the number of
factors. Restrict the free cofactor $a$ to an interval
$\mathcal U$ of size $\asymp Z/(BC)$ containing the whole
support for this box. It lies at scale $\ge X^{\epsilon/2}$
and may be split into boundedly many dyadic pieces. By
character orthogonality and Mellin inversion the discrepancy
in this box is the integral, up to a constant, of
$$
 \frac{\widehat w(v)}{\varphi(R)}
   \sum_{\chi\bmod R}\overline{\chi(b)}P_B(\chi,v)P_C(\chi,v)
   \left(\sum_{a\in\mathcal U}\chi(a)a^{iv}
       -\mathbf1_{\chi=\chi_0}\frac{\varphi(R)}R
                      \int_{\mathcal U}y^{iv}dy\right).         \tag{6}
$$
Here $\widehat w(v)=\int w(y)y^{-iv}dy/y$.
The subtracted term indeed gives $I_w/(RA)$ on units, by the
substitution $y\mapsto Ay$. For every fixed $d$,
$$
 |\widehat w(v)|\ll_d (L/Z)(1+|v|X^{-.001}L/Z)^{-d}.
$$
Thus the integral outside $|v|\le T=X^{.061}$ is negligible by
taking $d$ large, since $.001+.055731<.061$.

For either group
$$
 \sum_{\chi\bmod R}\int_{-T}^T |P_B(\chi,v)|^2dv
       \ll (RT+B\ln(2B))\sum_n|c_n|^2\le B^2 X^{o(1)} .
$$
Indeed only pairs in one residue class remain, and a difference
of $kR$ costs $O(B/(|k|R))$ in the integral for $k\ne0$.
Use $2|c_n c_l|\le |c_n|^2+|c_l|^2$ and sum harmonically.
Here $RT\le X^{.206}$ eventually. Apply Cauchy to the two
polynomials and (5) to the parentheses in (6). The resulting
bound is
$$
      \frac{L}{Z\varphi(R)} BC\frac Z{BC} X^{-c_0+o(1)}
                   =(L/R)X^{-c_0+o(1)} .
$$

For the free factor case, fix all remaining variables of product
$C$, so $A=Cv$, $v\asymp V>X^{.45}$, $(C,R)=1$.
The constraints are an interval for $v$, a unit class
$v\equiv v_0\bmod Q$, and a weight $g_1(v)$ of size and total
variation $X^{o(1)}$, absorbing the original reciprocal logarithm
and the interval. For fixed $a$ a solution requires $(a,R)=1$
and $a\equiv b(Cv_0)^{-1}\bmod Q$. The inner count on the
class $v\equiv b(Ca)^{-1}\bmod R$ can be replaced by
$$
             R^{-1}\int g_1(v)w(Cav)\,dv
$$
at cost $X^{o(1)}$ by partial summation. Summed over $a$ this
costs $O(X^{o(1)}Z/(CV))\ll (L/(RC))X^{-.2}$.
In the integral use $y=Cav$. The sum over $a$ of the remaining
$g_1(y/(Ca))/a$ on the specified unit class can be replaced by
the integral with density $\varphi(R)/(R\varphi(Q))$, with
absolute error $O(X^{o(1)} CV/Z)$. Indeed the partial count
error is at most $2^{\omega(R)}$ by inclusion and exclusion,
and $a\asymp Z/(CV)\ge X^{\epsilon/2}$. The resulting main
term is
$$
 \frac{I_w}{RC}\frac{\varphi(R)}{R\varphi(Q)}
                          \int g_1(v)\frac{dv}v.
$$
By the same count estimate on $v$ this agrees with the discrete
main term to within $(I_w/(RC))X^{o(1)}/V$. Thus all errors
save a power against $L/(RC)$. Summing over the other variables
with the harmonic weight $1/C$ costs $X^{o(1)}$. This proves
(4), with no assumption about exceptional characters of $R$.


## 5. The law of the largest factor

Take $x$ bounded away from zero, and $\theta>0$ so small
that $2\theta<.855x$. Count all ordered $j$-tuples of
distinct prime divisors above $X^{a_gx}$ with $Q=1$.
Their product is at most $5X^{a_g}$, and their number per
row is bounded in terms of $\theta$. It suffices to take
$j\le1/\theta$.

The tuples not covered by (4) have remaining cofactor
at most $5X^\epsilon$. Their presence implies that $W$
has no prime factor between $X^{2\epsilon}$ and $X^\nu$,
where $\nu=\min(.1,\theta/2)$ and $\epsilon<\nu/2$.
For fixed $\epsilon$ the mean number of such factors is
$\ln(\nu/(2\epsilon))+o(1)$ and the variance is at most the
mean plus $o(1)$. Indeed these primes are coprime to the
stride, and the total row rounding error for first and
second moments is $O(X^{2\nu}R/L)$. Thus this loss tends to
zero by Chebyshev as $\epsilon\downarrow0$ after $X\to\infty$.

On dividing (4) by $L/R$ the main term is a reciprocal sum.
Scaling $u_i=\ln q_i/(a_g\ln X)$, Mertens' theorem on intervals
and subdivision into boxes give the integrals
$$
    \int_{\substack{u_i>x\\\sum_i u_i\le1}}
                        \prod_{i=1}^j\frac{du_i}{u_i}
$$
for the limiting factorial moments. Repeated primes have
negligible reciprocal-square mass, and the omitted boundary
strip has integral $O_\theta(\epsilon)$. All limits are
uniform by the same subdivision or monotonicity.

Apply inclusion and exclusion. Writing $s=1/x$ and changing
variables to $v_i=u_i/x$, the answer is
$$
 F(s)=1+\sum_{j\ge1}\frac{(-1)^j}{j!}
       \int_{\substack{v_i>1\\ \sum_i v_i\le s}}
                          \prod_{i=1}^j\frac{dv_i}{v_i}.
$$
This sum is locally finite. To differentiate a $j$-fold
integral, eliminate the last variable on the boundary by
$v_j=s-\sum_{i<j}v_i$. Multiplying the derivative by
$s=\sum_i v_i$ gives $j$ equal terms by symmetry, each
the $(j-1)$-fold integral at $s-1$. Thus $sF'(s)=-F(s-1)$
for $s>1$ and $F=1$ on $[0,1]$. This proves (1). Equation
(2) follows since $\mathcal D(s)=1-\ln s$ on $[1,2]$.

## 6. Obstruction at every start

Return to the original progression, $D=1$. Write
$$
 C=g\prod_{p\le P,\ p\mid g}(1-1/p),\qquad
 V(z)=CW-\chi_0(g)-\varphi(z),\quad
 \chi_0(g)=\mathbf1_{(g,\Pi)=1}.
$$
This is the [identity for the original proper divisors](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list).
Write $W=x+Hr$ with $x=z_*/g$ and $H=d_0/g$.
Use $[y]_k=\lfloor2^k\{y\}\rfloor$, and let $\mathcal U_k$
be the uniform law on these words. For any observations
$\mathcal A$ including $\varphi(z)\bmod2^n$, any integer $l$,
any function $\theta(\mathcal A)$ and $Z_1$ one of $V(z)$,
$W,CW,r$, define
$$
 \begin{aligned}
 D_1&=\mathbb E_{\mathcal A}\left\|
 \mathcal L([l Z_1/2^n+\theta(\mathcal A)]_k\mid\mathcal A)
                         -\mathcal U_k\right\|_{\rm TV},\\
 D_2&=\left\|\mathcal L([V(z)/2^n]_k,[\varphi(z)/2^n]_k)
                         -\mathcal U_k\otimes\mathcal U_k\right\|_{\rm TV}.
 \end{aligned}
$$
Put
$$
   K=k/m,\qquad T=n/m,\qquad
   L_g(x)=
   \begin{cases}
     1-\mathcal D(a_g/(a_g-x)), & 0\le x<a_g,\\
     1,&x\ge a_g .
   \end{cases}
$$
For $cm\le k\le n\le m$ with $c>0$ fixed, at every
physical start,
$$
 \boxed{\begin{aligned}
   D_1&\ge L_g(K)-o(1),\\
   D_2&\ge L_g\big(\max(K/2,2K-T)\big)-o(1).
 \end{aligned}}                                                \tag{7}
$$
The errors are uniform. In particular $L_g(c)$ and $L_g(c/2)$
are lower bounds up to $o(1)$ for the two distances.

Explicitly $L_g(x)=-\ln(1-x/a_g)$ through $a_g/2$.
The function is continuous also at $a_g$ since $\mathcal D(u)$
decreases to zero. Indeed integrating its equation gives
$u\mathcal D(u)=\int_{u-1}^u\mathcal D(v)\,dv$ for $u\ge1$.

Fix $0<\xi<c/4$ and take $\xi\le\rho\le a_g-\xi$.
Equation (1) gives probability $L_g(\rho)+o(1)$ for
$P^+(W)>X^{a_g-\rho}$. Discard squares at primes above
$X^\xi$, costing $O(X^{-\xi}+\sqrt X/N)$ by counting along
the progression. Denote the remaining event by $E_\rho$.
On it $p=P^+(W)$ occurs once and
$W=b p$, $b\le5X^\rho$ and $p\nmid gb$. Thus
$$
    \varphi(z)=\varphi(gb)(p-1),\qquad
    V(z)=Cb p-\chi_0(g)-\varphi(z).
                                                               \tag{8}
$$

### Totient residue disclosed

By [uniform valuation control](paired-intact-early.md#3-uniform-valuation-control),
$v_2(\varphi(z))\le B_0=v_2(\varphi(g))+\lceil(\ln m)^2\rceil
=o(m)$ on all but $o(1)$ of the original rows. Indeed $v_2(\varphi(g))=o(m)$ by counting
$v_2(p-1)$ for primes $p\le P$ in levels. For the first
$\lceil2\log_2\ln m\rceil$ levels use $\pi(P)$ per level,
then $P/2^j$ at level $j$. The extra prime costs $O(\ln m)$.
This gives $v_2(\varphi(gb))\le B_0$ on the restricted event.
Given the totient residue and any candidate $b$ satisfying
this cutoff, there are at most $2^{B_0}$ residues $p\bmod 2^n$
by (8). Each gives $V(z), W, CW\bmod2^n$ and at most eight
residues for $r$ using $W=x+Hr$. Hence for each observation
the union of the corresponding multiplied, rotated words
has at most $40X^\rho 2^{B_0}$ elements. Choose
$\rho=\min(K,a_g)-\xi$. The uniform mass tends
to zero. Taking the actual mass minus this uniform mass,
averaging and then letting $\xi\downarrow0$ gives the first part of (7).

### Neither residue disclosed

For each $b$ set
$$
  d=(C,\varphi(g)),\qquad A=Cb/d,\qquad F=\varphi(gb)/d.
$$
These are integers. In fact if $g=p_*^\epsilon g_0$ with
$p_*\nmid g_0$, then
$C=p_*^\epsilon\varphi(g_0)$,
$\varphi(g)=(p_*-1)^\epsilon\varphi(g_0)$,
$d=\varphi(g_0)$, and
$\varphi(gb)/\varphi(g)\le b$. Hence
$1\le F\le A\le2m^3 b$. The equality before reduction is
$$
           F V(z)-(A-F)\varphi(z)=F(Cb-\chi_0(g)).             \tag{9}
$$
It follows directly from (8), so no inversion of $d$ modulo
a power of two is used. Divide by $2^n$ and reduce modulo one.
For independent uniform words the two left cell endpoints
pass (9) to tolerance $A2^{-k}$ with probability
$O(A2^{-k})$. Indeed randomizing uniformly inside the
two cells costs at most the same tolerance and yields a
uniform angle because $F$ is a nonzero integer.

Another upper bound for the same candidate's possible
word pairs is $2^n$ in cardinality. Just vary $p\bmod2^n$
in (8). Using the intersection of the two tests and then
the union over $b$, the uniform mass is at most
$$
   O\left(\min(m^3 X^{2\rho}2^{-k},\ X^\rho 2^{n-2k})\right).
$$
The actual mass is at least $\Pr(E_\rho)$.
Taking $\rho=\min(\max(K/2,2K-T),a_g)-\xi$ and sending
$\xi\downarrow0$ proves the second
bound. The second test improves the constant when $k>2n/3$.

## 7. Nearly complete recovery from the longer totient residues

For fixed $\delta>0$ one has
$$
 \begin{aligned}
   K+T\ge a_g+\delta&\implies D_1=1-o(1),\\
   2K\ge .8+\delta&\implies D_2=1-o(1).
 \end{aligned}                                                  \tag{10}
$$
The second implication is immediate since the pair takes
at most $N$ values. For the first we show that, on a common
set of $1-o(1)$ of the rows, each exact totient occurs at most
$X^{o(1)}$ times. Use
[the multiplicity argument for the middle bits](paired-intact-chirp.md#a-multiplicity-estimate-for-theorem-1)
with $J=\lfloor m^{1/3}\rfloor$. For $f(b)=\varphi(gb)/\varphi(g)$
that proof shows the following outside $\exp(-\Omega(J))$
of the rows. Simultaneously for all divisors $b\le X^{.76}$
of $W$, one has $\Omega(f(b))\le 4J^2/\ln m$, and for each
output value the number of such $b$ across all retained rows
is at most $\exp(O(J^2))$. Here $\Omega$ of an integer counts
prime factors with multiplicity. The same prime-power argument
applies to $b=W$ if every prime factor is at most $X^{.76}$.
Indeed the bound on the number of distinct prime factors
and the maximum exponent in that proof already apply to $W$.

Otherwise there is just one prime $p>X^{.76}$ in $W$,
and $W=b p$ with $b\le 5X^{.24}$. For a given
$F=f(W)=f(b)(p-1)$, we know that $f(b)$ divides $F$.
The number of its candidate divisors with at most
$\lfloor4J^2/\ln m\rfloor$ prime factors is at most
$(1+\Omega(F))^{\lfloor4J^2/\ln m\rfloor}=\exp(O(J^2))$
since $F\le5X$. For each such divisor there are at most
$\exp(O(J^2))$ values of $b$, and $p=F/f(b)+1$ is unique.
This proves the multiplicity bound in both cases.

The observed residue fixes
$\varphi(gW)/\varphi(g)\le W\le 5X^{a_g}$ modulo
$2^{n-v_2(\varphi(g))}$. Hence at most
$X^{\max(0,a_g-T)+o(1)}$ retained rows can produce any
one observation. If $K+T\ge a_g+\delta$, their words have
uniform mass $o(1)$ since $K\ge c$. Testing on this set of
words gives $D_1\ge1-o(1)$.

The support arguments concern one input. They impose no
restriction on possible cancellation between the complete
columns at harmonic one.
