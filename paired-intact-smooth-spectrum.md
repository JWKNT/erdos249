# Smooth rows, sparse Fourier tests and the intact Hankel bound

At every start, the Dickman probability of the remaining
smooth inputs bounds the **norm** of the projection onto
any subpower set of row frequencies. We also lower the
threshold for simultaneous coefficient changes in
[Hankel](paired-intact-hankel.md) to $.000355$ on the norm
itself. Using the two-prime estimate, §8 lowers it further
to $.000108$. This uses all original rows, both true omissions and
the original odd pairing. The estimates give no contradiction
to exact agreement for the intact reading.

## 1. Results

Use [Twisted Slots §1](paired-intact-twisted-slots.md) with
either stride and $r$ uniform on any $N$ consecutive integers.
Thus for $m=\lfloor\log_2 X\rfloor+1$ we have
$$
 \begin{gathered}
 N=\lfloor X^{.8}\rfloor,\qquad \Pi=\prod_{p\le m/10}p,\qquad
 d_0=4\Pi\ \text{or}\ 4p_*\Pi,\qquad m^3\le p_*\le2m^3,\\
 z=z_*+d_0r\in[X,5X],\quad g=(z_*,d_0),\quad x=z_*/g,\quad
 H=d_0/g,\qquad W=z/g=x+Hr,\\
 h_*=.1/\ln2,\qquad G_*=\log_X g,\quad a=1-G_*,\qquad
 \tau=d_0N/X=X^{h_*-.2+o(1)} .
 \end{gathered}
$$
Here $p,p_*$ are primes. Write $e(t)=\exp(2\pi i t)$,
$$
 V(z)=\sum_{\substack{1<d<z,\ d\mid z\\ (z/d,\Pi)=1}}\varphi(d),
 \qquad Y=X^{.2}/g,\qquad
 \mathcal A=\{P^+(W)\le Y\},\qquad
 D_g=\mathcal D\left(\frac a{.2-G_*}\right).
$$
Here $P^+$ is the largest prime factor and $\mathcal D$ is
Dickman's function. By [Large Factor (1)](paired-intact-large-factor.md)
and [Giant Early §6](paired-intact-giant-early.md#6-size-of-the-remaining-smooth-branch)
we have $\Pr(\mathcal A)=D_g+o(1)$ for both strides.

**Weights.** A record $\mathcal R$ may give every prime
divisibility through $m^5$ at any $O(\ln m)$ prescribed
integer affine functions of $r$. At each record $R$ allow
a different row function
$$
  P_R(r)=\sum_\nu c_{R,\nu}e(\alpha_{R,\nu}r),\qquad
  \sup_R\sum_\nu|c_{R,\nu}|\le X^{o(1)},\qquad
  P(r)=P_{\mathcal R(r)}(r),\qquad \mathbb E_r|P(r)|^2\le1 .
$$
The frequencies can be arbitrary reals. We require no
pointwise unit bound. Uniformly,
$$
 \boxed{\begin{aligned}
 \mathbb E_r\mathbf1_{\mathcal A}|P(r)|^2
              &= D_g \mathbb E_r |P(r)|^2+o(1),\\
 |\mathbb E_r P(r)e(lT(z)/2^j)|&\le D_g+o(1)
                  \qquad (T=V\ \text{or}\ \varphi).
 \end{aligned}}                                                \tag{1}
$$
The harmonic range is $.04m\le j\le.94m$, $l\ne0$ integral,
$|l|\le X^{.4-h_*-\zeta}$ and $j-v_2(l)\ge\zeta m$ for
any fixed $0<\zeta<.04$. For any fixed tolerance $\eta>0$
the coefficient sum bound can be replaced by $X^{\sigma}$
for some $\sigma=\sigma(\eta,\zeta)>0$, replacing each
$o(1)$ error by at most $\eta$ eventually.

In particular for any $S=X^{o(1)}$, $|w(\mathcal R)|\le1$
and $F=w(\mathcal R)e(lT(z)/2^j)$,
$$
 \max_{\substack{E\subseteq\mathbb Z/N\\|E|\le S}}
     \sum_{n\in E}|\mathbb E_r F(r)e(-nr/N)|^2\le D_g^2+o(1).
$$
Indeed test against a unit vector on $E$, whose Fourier
coefficient sum is at most $\sqrt S$, absorbing $w$ into
the test.

**Common smooth rows.** For any fixed $\eta>0$ there is an
actual subset $\mathcal E\subseteq\mathcal A$ with
$\Pr(\mathcal A\setminus\mathcal E)\le\eta$ and
$$
     \sup_{\xi\in\mathbb R}
     |\mathbb E_r(\mathbf1_{\mathcal E}-\Pr(\mathcal E))
                              e(\xi r)|\ll_\eta X^{-c(\eta)}     \tag{2}
$$
for some $c(\eta)>0$. The same holds with a strict upper
cutoff defining $\mathcal A$. The construction in §5 only
needs the two-group case of the counting lemma below.

**Hankel bound.** At a physical start in the original trial,
use $s,F_k,K_j$ from [Hankel §1](paired-intact-hankel.md).
Thus $s$ is the square root of the sum of the leading $K$
squared singular values, $F_0$ is the intact unit and
$F_k=F_0e(-kR)$ with $R=\epsilon_b 2^{-j}V(t+2rh+b+j)$
one signed remote input. For any fixed
$\mathcal D(5)<d<1$ put
$$
       \mathcal C_d(t)=\max_{b,j}
       \sum_{1\le|k|\le K_j}(s(F_k)-d)_+^2 .
$$
For a sufficiently small fixed matrix exponent $\sigma>0$
depending only on $d$,
$$
 \boxed{\displaystyle
       (s(F_0)-d)_+^2+\mathcal C_d(t)\le(1-d)^2+o(1).}          \tag{H}
$$
In particular $d=.000355$ is allowed. The corresponding
bound on the **original intact signed gains** is given in §7.
Under exact agreement $s(F_0)=1-o(1)$, so every change,
including every single deletion on this depth range, has
$s(F_k)\le d+o(1)$.

## 2. Twisted large-factor counting

We need a real-twist version of
[Large Factor (4)](paired-intact-large-factor.md).
Fix positive $\epsilon,\theta$, $k\ge1$ fixed, and sum over
ordered distinct primes $p_i$ in any prescribed intervals
above $X^\theta$. Put $A=\prod_i p_i$, require $A\le X^{a-\epsilon}$,
and define
$$
    T(W)=\sum_{\mathbf p}\mathbf1_{A\mid W},\qquad
                         T_*=\sum_{\mathbf p}1/A .
$$
Allow also a bounded number of prescribed sharp interval
conditions on subproducts of the tuple.
Uniformly in every real $\xi$, there exists $c>0$ depending
only on the fixed parameters such that
$$
 \boxed{\displaystyle
 \mathbb E_r (T(W)-T_*)e(\xi r)=O(X^{-c}) .}                  \tag{3}
$$
All means here are over the full row interval. The case $\xi=0$
without the extra restrictions follows from Large Factor. The details below address the
twist because pointwise uniformity over arithmetic progressions
alone does not suffice to sum over $S$ frequencies.

Suppose (3) fails, and take a sequence with absolute discrepancy
$X^{-o(1)}$, allowing subsequences and subpower losses as in
[Twisted Slots §2](paired-intact-twisted-slots.md).
Subdivide into dyadic boxes throughout.
For $A\le X^{.7}$ the desired estimate is elementary.
On a dyadic range $A\asymp A_0$ any large original contribution
forces $A_0X^{-o(1)}$ distinct products with
$$
                  \|A\xi\|\le (A_0/N)X^{o(1)}
$$
by the geometric bound on one row class modulo $A$.
Apply the elementary inverse fact of Twisted Slots §3. We obtain
$\xi=b/d+\delta$ in lowest terms, $d=X^{o(1)}$,
$|\delta|N=X^{o(1)}$. Since all $A$ are coprime to $d$,
the displayed inequality requires $d=1$. If instead just the
subtracted term was large, the same $d=1$ conclusion follows
immediately by the geometric bound. Now each progression
sum minus its density times the unrestricted sum costs
$O(1+|\delta|N)$ by partial summation, saving a power after
summing $A$ and dividing by $N$. This proves (3) in this range.

### Reduction for larger products

For $A>X^{.7}$ use exactly the splitting of Large Factor §4.
We recall the parts relevant to extra twisting.
Impose $(A,H)=1$ throughout. Distinctness
may be removed and primes replaced by $\Lambda(v)/\ln v$
at fixed power cost by the same reciprocal and divisibility
bounds for squares there, since the twist is bounded.
Indeed only $O(\sqrt X\ln X)$ prime powers with
exponent at least two are in range, and those above
$X^\theta$ have reciprocal sum $\ll X^{-\theta/2}\ln X$.
Rounding on the progression costs $O(\sqrt X\ln X/N)$
before subpower multiplicities. For repeated primes in
the reciprocal main term use $\sum_{p>X^\theta}1/p^2$.
Divide into dyadic boxes. If there is no split into
two groups of scales at least $X^{.215}$, some factor
exceeds $X^{.46}$. Indeed isolate any factor with exponent
between $.22$ and the total minus $.22$. If all factors
have exponent below $.22$, accumulate through $.22$,
leaving at least $.26-o(1)$ in the other group.
Apply the Vaughan identity of Large Factor §4 at
$X^{.225}$ to that factor, keeping the reciprocal
logarithm by partial summation. As explained there,
the resulting boxes have
one of the two forms

* two groups $B,C$ each with dyadic scales $\gg X^{.215}$,
  with coefficients of size $X^{o(1)}$,
* a free factor $v\asymp V$ of $A$ with $V>X^{.45}$ and
  weight of size and total variation $X^{o(1)}$.

Every box has the additional
unrestricted cofactor $u$ in $W=Au$, of length parameter
$U\asymp X^a/A_0\gg X^\epsilon$ on all boxes which meet
the cutoff (up to fixed dyadic constants), where $A\asymp A_0$.
Use a full interval of $u\asymp U$ containing the entire
product window for each supported $A$. Cross-group product
conditions on $A$ including exact sharp intervals separate
at $X^{o(1)}$ cost by Large Factor §4, without changing this
unrestricted cofactor. In the free case one simply keeps
such restrictions as an interval of $v$ once the other factors
are fixed. In detail, separating a product cutoff uses
Fourier inversion in its logarithm after moving its
endpoints to half-integers and smoothing at width
$X^{-10}$ in the logarithm. All integer products are
$O(X^2)$, so the values are unchanged. The absolute
integral of the transform is $O(\ln X)$ as in Large
Factor §4. All separated phases go into the coefficients,
and the number of interval restrictions is bounded.

We first show that any failure requires
$$
     \xi=\xi_0+\lambda,\qquad \xi_0=b/(DH),\quad
         D=X^{o(1)},\qquad |\lambda|N\le X^{.2-h_*+o(1)}.        \tag{4}
$$
A large subtracted term again gives this at once. If a
free-factor box contributes a large original sum, fix
the other variables of product $C_0=A/v$. The geometric
bound on $v$ in one class modulo $H$, with partial summation,
is $X^{o(1)}\min(\tau V/H,\|C_0 u\xi\|^{-1})$.
A large sum forces $C_0 U X^{-o(1)}$ distinct values
of the product $C_0u$ (here and below a scale for $C_0$
is understood), with
$$
                \|C_0u\xi\|\le (H/(\tau V))X^{o(1)} .
$$
Use the inverse fact again, since $C_0U\gg X^{\epsilon-o(1)}$
and $(C_0U)\tau V/H\asymp N$. This yields (4), even with
$|\lambda|N=X^{o(1)}$.

In a two-group box first fix $u$. For $B,C$ as above,
$T_1=B\tau/H$, $T_2=C\tau/H$ are $\gg X^{.014}$.
For each $u$ the full sum costs
$O(X^{o(1)} BC\tau/H)$ by divisor multiplicity.
Consequently $U X^{-o(1)}$ values of $u$ must contribute
at least $(BC\tau/H)X^{-o(1)}$ each.
Use Cauchy in the first group, summing over all first-group
integers after removing their coefficients.
The two second-group inputs must differ by $Hv$ with
$|v|\ll T_2$ to have a common first-group input, by the width of
the physical window. The geometric estimate for the first group is
$O(\min(T_1,1/\|Hu\xi v\|))$. The complete cofactor
window in $u$ restricts the first input to an interval
in one class at fixed second input. There are $O(C)$ second
pairs per $v$ and $(BC\tau/H)^2=BC T_1T_2$, so a large sum
forces $\|Hu\xi v\|\le X^{o(1)}/T_1$ for $T_2X^{-o(1)}$
values of $v$. The inverse fact and pigeonholing provide
one $D_0=X^{o(1)}$ with
$$
             \|D_0Hu\xi\|\le X^{o(1)}/(T_1T_2)
$$
at $UX^{-o(1)}$ values of $u$. A second application gives
(4), using $UT_1T_2\asymp N\tau/H$.

## 3. Short character estimate with an extra residue

Take any positive integer $D=X^{o(1)}$. Split $D=D_0D_1$
where $D_0$ is supported at the primes of $H$ and
$(D_1,H)=1$. Put $H_1=HD_0$. Outside $2D$, all local
powers of $H_1^2$ have exponent at most two and size
at most $(2m^3)^2$. Those at $2D$ together have product
$X^{o(1)}$ since the odd part of $H$ is squarefree
and $v_2(H)\le3$.

For $V\gg X^\epsilon$, $|t|\le X^{.12}$,
a character $\psi\bmod H_1^2$ and a class indicator $C_D$
modulo $D$, the estimate needed is
$$
   \sum_{v\in I}\psi(v)C_D(v)v^{it}
    =\operatorname{mean}(\psi C_D)\int_I y^{it}dy
                                +O_\epsilon(V X^{-c_0})
$$
on intervals at scale $V$ with $V\le 6X$, where mean denotes the full period.
The proof of [Large Factor §3](paired-intact-large-factor.md)
extends as follows. At $t=0$, for conductor $\le X^{\epsilon/20}$
sum by complete periods of the primitive character times $C_D$,
using inclusion-exclusion at the additional unit conditions.
This costs $X^{\epsilon/20+o(1)}$. Otherwise reserve a product
$F\in[X^{\epsilon/40},X^{\epsilon/30}]$ of whole odd local
conductor powers at primes not dividing $D$. This is possible
because the omitted local powers together have size $X^{o(1)}$,
and the available ones have size at most $(2m^3)^2$.
The full period mean vanishes. Group the other local
characters into $O_\epsilon(1)$ factors of moduli at most
$X^{\epsilon/20}$ prime to $F$. At any prime where the primitive conductor has
smaller positive exponent than the modulus use its primitive
power, with the same unit condition. Extend each factor by one at
nonunits and restore the omitted unit conditions by
inclusion-exclusion, retaining the local primitive characters
at $F$ with their zeros. On writing $v=an$ for the resulting
divisor $a$ discard $a>X^{\epsilon/10}$ at cost
$O(V X^{-\epsilon/10+o(1)})$ by the divisor bound.
Expand $C_D$ into additive characters of absolute coefficient
sum one, viewed as one more periodic unit factor.
Use the differencing of Large Factor §3 with $V'=V/a$
in place of its length and one shift $d_i j_i$ per periodic
factor, $1\le j_i\le\lfloor V'/d_i\rfloor$.

Each shift removes a unit periodic factor. As in Large
Factor §3, after $s$ steps the $2^s$-th power of the
normalized sum is bounded by a constant times the sum
of reciprocal shift counts and the mean normalized
absolute sum on the last interval. The final summand
is a product of translates of the primitive character
at $F$ and its conjugate, with shifts the subset sums
of the chosen shifts and signs by parity of the subset.

For the remaining complete sums at $F$ the exponent-one
case is precisely the Weil bound used there. At an exponent
two prime $p$, a primitive character on $1+p\mathbb Z$
is a nontrivial additive character of the coefficient of
$p$. Write $n=r+pb$ and sum over $b\bmod p$. At units
the only possible survivors satisfy
$\sum_j\pm1/(r+s_j)=0\bmod p$, with $s_j$ the subset
shifts. For distinct shifts modulo $p$ the numerator
after clearing denominators is nonzero at every pole,
giving $O_\epsilon(1)$ solutions and complete sum $O_\epsilon(p)$.
At a collision prime use the trivial bound. Thus the final
normalized estimate is $X^{o(1)}\sqrt{F_0/F}+O(F/V')$,
where $F_0$ contains the full local powers at collisions.
For squarefree $e\mid F$ the collision probability at
every prime of $e$ is $O_\epsilon(C_\epsilon^{\omega(e)}/e)$
since all shift counts exceed $e$, the periodic moduli are
coprime to $e$ and a collision at each prime forces one
of boundedly many nontrivial linear equations. Hence
$\mathbb E\sqrt{F_0}\le X^{o(1)}$
by bounding $\sqrt{F_0}$ by the product of its distinct
prime divisors and summing over squarefree divisors of $F$.
This gives the fixed power saving. Partial
summation extends to $|t|\le X^\zeta$ for small fixed
$\zeta>0$ in terms of $\epsilon$.

For larger $|t|$ use the final logarithmic differencing
argument of Large Factor §3 without reserving any local
powers. Include the extra periodic character as above.
Take $k\ge10/\epsilon$ shifts, padding with
periods one. Use $L=V'(X^{\zeta/2}/|t|)^{1/k}$
and lengths $\lfloor L/d_i\rfloor$. These still save
a power on the diagonal since $L\ge V'X^{-.12/k}$.
Outside probability $O_k(X^{-\zeta/(4k)})$, every
shift is between $LX^{-\zeta/(4k)}$ and $L$.
The second derivative of the differenced logarithmic
phase lies in magnitude between constant multiples of
$X^{\zeta/4}/(V')^2$ and $X^{\zeta/2}/(V')^2$.
Indeed every translated argument has size $\asymp V'$,
so the derivative is comparable to
$|t|\prod_i(d_i j_i)/(V')^{k+2}$ by repeated integration.
The second derivative estimate saves a power, as does
the integral by $O(V/|t|)$. This proves the estimate.

## 4. The rational term and localized Mellin inversion

Return to the original products $A>X^{.7}$ with (4)
fixed. Impose $(A,DH)=1$ on **every** expansion term.
This is exact on prime tuples since all primes are above
$X^\theta$. It is a separate condition in each Vaughan
factor. Use the physical window $Z\le W<Z+HN$, where
$Z$ denotes the first value on the progression.
The desired main term, in unnormalized sums, is
$$
 \mathbf1_{\xi_0=0\bmod1}
          \sum_{\mathbf p}\frac1{HA}
             \int_Z^{Z+HN}e(\lambda(y-x)/H)\,dy .               \tag{5}
$$
Indeed when $\xi_0\ne0\bmod1$ the original subtracted
mean is power small by $\|\xi_0\|\ge1/(DH)$ and (4).
Otherwise partial summation justifies the integral at
cost $O(1+|\lambda|N)$ since $\sum_{\mathbf p}1/A=O_\theta(1)$.

### The two groups

Smooth this window as in Large Factor §2 with edge width
$HN X^{-.001}$, costing $O(N X^{-.001+o(1)})$ by row
counting and divisor multiplicity. Expand the resulting
$w(W)e(\lambda(W-x)/H)$ by Mellin inversion. Its coefficient
is $O(\tau)$ and one may restrict to
$$
     |t-t_0|\le X^{.060},\quad t_0=2\pi\lambda Z/H,\quad
                         |t|\le X^{.12} .                      \tag{6}
$$
Indeed $|t_0|\le X^{2(.2-h_*)+o(1)}$. On writing
$s=\ln(W/Z)=O(\tau)$, after removing the linear modulation
the remaining phase is $t_0(e^s-1-s)$ up to a constant.
Its first derivative is $O(X^{.2-h_*+o(1)})$, higher
derivatives $O(X^{2(.2-h_*)+o(1)})$, and cutoff derivatives
of order $k$ cost $O_k(X^{(.201-h_*+o(1))k})$.
Integrating by parts proves the tail is negligible.
The interval **length** exponent in (6) is $.060$
even when the center is much larger.

For the periodic factor
$$
       \mathbf1_{W=x\bmod H}e\big(b(W-x)/(DH^2)\big)            \tag{7}
$$
use §3's notation $D=D_0D_1$
with $D_0$ supported on primes of $H$, $(D_1,H)=1$,
and $H_1=HD_0$. Split the two products and $u$ by
residues modulo $D$, then $W$ by its unit class modulo
$H_1$ over $x\bmod H$. This costs $X^{o(1)}$. The
$D_1$ part of the phase is fixed. The rest has denominator
dividing $H_1^2$ and on the given class of units is a
scalar times a multiplicative character $\psi_0$ modulo
$H_1^2$, by extension of the additive character of the
kernel $1+H_1v$ as follows. Write $W=w(1+H_1v)\bmod H_1^2$
for a fixed representative $w$ of this unit class.
The remaining additive phase is constant times a
character of $v\bmod H_1$. Multiplication on
$1+H_1v$ adds $v$ modulo $H_1$. The character therefore
extends to the full unit group. Indeed adjoining one
element whose coset has order $d$ only requires choosing
a $d$-th root of the prescribed value on its $d$-th
power. For $H_1=1$ this factor is constant. Detect the class by
orthogonality modulo $H_1$. Only one coset $\psi_0\chi$,
$\chi\bmod H_1$, occurs, with coefficients of modulus
$1/\varphi(H_1)$.

Apply §3 to the free $u$ with its given class modulo $D$.
Replace its twisted sum by the integral times the full
period mean, at cost $O(U X^{-c_0})$ for fixed $c_0>0$.
The boxes have $U\gg X^\epsilon$, so we can use §3
with $\epsilon/2$.

Include $\psi_0$ and $n^{it_0}$ in the group coefficients.
The mean-square estimate of Large Factor §4 over $\chi,t$
is bounded by $B^2X^{o(1)}$ and $C^2X^{o(1)}$ respectively
since $H_1 X^{.060}<X^{.205}$, $B,C\gg X^{.215}$.
Indeed for either group of length $B$ and coefficients
$a_n$ including its fixed factors,
$$
 \sum_{\chi\bmod H_1}\int_{-X^{.060}}^{X^{.060}}
   \left|\sum_{n\asymp B} a_n\chi(n)n^{it}\right|^2dt
 \ll (H_1X^{.060}+B\ln(2B))\sum_n|a_n|^2 .
$$
Use orthogonality, then bound the integral at nonzero
difference $dH_1$ by $O(B/(|d|H_1))$ and sum harmonically.
Cauchy gives a total error
$O(\tau U B C X^{-c_0+o(1)}/\varphi(H_1))\ll N X^{-c_0+o(1)}$.
Reverse the expansions on the integral term. At each fixed
$A$ the period mean in $u$ is the mean of (7) at $W=Au$.
Since $(A,DH)=1$, this equals
$\mathbf1_{\xi_0=0\bmod1}/H$. The integral in $u$
gives the smoothed integral in $W$ divided by $A$,
proving (5) for the box.

### The free factor

Fix the other variables of product $C_0=A/v$ coprime
to $DH$. The free variable $v$ has a weight $g_1(v)$
of size and total variation $X^{o(1)}$ on an interval
at scale $V>X^{.45}$, imposing $(v,DH)=1$ separately.
At fixed $u$ replace the $v$ sum by the ordinary integral
of
$$
       g_1(v)\mathbf1_{C_0uv\in[Z,Z+HN)}
                   e(\lambda(C_0uv-x)/H)
$$
times the period mean $K(u)$ of (7) at $W=C_0uv$
including the unit condition on $v$. The cost is
$O(DH(1+|\lambda|N)X^{o(1)})$ per $u$ by partial
summation, since the period $DH^2$ contains at most
$DH$ terms on the required class. This saves a fixed
power against $\tau V/H\gg X^{.25}$ by (4).

The function $K(u)$ has size at most $1/H$. It vanishes
if $(u,H)>1$, and otherwise depends only on $(u,D_1)$.
Indeed two such residues with equal gcd against $DH^2$
are related by multiplication by a unit, absorbed in
the complete sum on $v$. Its interval sums differ from
those prescribed by its mean by at most $X^{o(1)}/H$,
by counting modulo $D_1$ and inclusion-exclusion on $H$.
The mean by averaging $u$ first is
$$
          \frac{\varphi(DH)}{DH}\frac{\mathbf1_{\xi_0=0\bmod1}}H.
$$
In the integral change variables to $y=C_0uv$. At fixed
$y$ replace the sum in $u$ of $K(u)g_1(y/(C_0u))/u$ by
the corresponding integral with this mean, at cost
$O(X^{o(1)}/(HU))$ by partial summation including the
interval cutoff in $g_1$. The integral against $du/u$
is the integral of $g_1(v)\,dv/v$. Replacing the latter
with density $\varphi(DH)/(DH)$ by the discrete sum of
$g_1(v)/v$ over units modulo $DH$ costs $O(X^{o(1)}/V)$
by inclusion-exclusion. This gives (5) with error
$O((N/C_0)(1/U+1/V)X^{o(1)})$ besides the earlier cost
of replacing the original $v$ sum. Sum over the other
variables at subpower cost in harmonic weight $1/C_0$.
Recombine the Vaughan terms and restore prime tuples
as in §2. This proves (3).

## 5. A unique squarefree product with a free cofactor

Fix a large integer $J$, $u=J^{-2/3}$ and constants
$t_i=t_1u^{i-1}$, $1\le i\le J$, $t_1<.001$,
$0<\epsilon<ut_J/10$.
Let $\mathcal E_i$ be the event that a squarefree product
$A$ of primes in $(X^{t_i},Y]$ divides $W$ with
$$
                   X^{a-t_i/2}<A\le X^{a-\epsilon}.             \tag{8}
$$
Thus $W/A\le 5X^{t_i/2}<X^{t_i}$, so every prime factor
above $X^{t_i}$ is in $A$, with multiplicity one.
Hence the product is unique and $\mathcal E_i\subseteq\mathcal A$.
Take $\mathcal E=\bigcup_i\mathcal E_i$.

To check coverage write $I_i$ for no prime factor in
$(X^{ut_i},X^{t_i}]$. For any fixed $\zeta>0$ we have
$$
         \Pr(I_i)=u+O(\zeta)+o(1),\qquad
         \Pr(I_i\cap I_j)=u^2+O(\zeta)+o(1)\quad(i\ne j)
$$
by choosing $t_1$ sufficiently small. Indeed the disjoint
bands each have reciprocal prime mass $\ln(1/u)+o(1)$.
Take consecutive Bonferroni orders high enough for error
below $\zeta$ in the independent divisibility model,
using the factorial bound $(2\ln(1/u)+1)^k/k!$. Then
choose $t_1$ so the largest order times $t_1$ is below
$.4$. Every tested squarefree product gives one row
class, since the primes exceed all stride primes. Total
rounding costs $O_J(X^{.4}/N)$. Thus the probability of
no $I_i$ is $O(1/(Ju))+o(1)$ by Chebyshev with $\zeta$
sufficiently small depending on $J$.

The logarithm to base $X$ of the product of distinct prime
factors through $X^{ut_i}$ has second moment
$O((ut_i)^2)+o(1)$ by the two divisibility moments and
partial summation. Repeated powers contribute only $o(1)$
in first moment to the extra logarithm, by
$\sum_p\sum_{k\ge2}(\ln p)/p^k<\infty$ and rounding
over $O(m\sqrt X)$ powers. Thus outside probability
$O(Ju^2)+o(1)$ the full part supported through $X^{ut_i}$
is at most $X^{t_i/4}$ for all $i$.
Also the absence of prime factors in
$[X^{2\epsilon},X^{ut_J}]$ costs
$O(1/\ln(ut_J/(2\epsilon)))+o(1)$ by the two counting
moments. All factors above $X^{t_J}$ are simple outside
$o(1)$ by reciprocal squares and rounding.
Now for any $I_i$ that holds on the remaining smooth rows,
the full part of $W$ through $X^{t_i}$ lies between
$X^{2\epsilon}$ and $X^{t_i/4}$. Its complement satisfies
(8) since $X^a\le W\le5X^a$. Take $J$ large, then $t_1$
small, then $\epsilon$ small. As $1/(Ju)=Ju^2=J^{-1/3}$,
this proves coverage.

Use the **first** $i$ for which (8) holds. Given its product
$A$, every earlier test is determined by the subproduct of
$A$ at primes above $X^{t_{i'}}$ for $i'<i$. This is because
the remaining factors all lie below $X^{t_i}$. Thus the
indicator is a finite sum of counts of distinct prime tuples,
with weights $1/k!$ on ordered tuples of length $k$,
prescribed prime intervals and interval conditions on their
subproducts. The lengths are bounded in terms of $\eta$.
The additional factor $v=W/A$ is unrestricted except by
the product window and progression.

Apply (3) to every such count. There are boundedly many
for fixed $\eta$, and $a-\epsilon$ in (8) gives the required
product cutoff. Using (3) also at zero frequency proves (2).
In fact all these products have a direct two-group split,
since they have exponent above $.85$ and each factor has
exponent at most $.2$.

## 6. Sparse weights and the smooth probability

First let $P$ have fixed frequencies and coefficients, with absolute coefficient sum $X^{o(1)}$
and row mean square at most one. We claim
$$
        \mathbb E_r |P(r)|^2 \mathbf1_{P^+(W)\le X^{.2}/g}
                  =D_g\,\mathbb E_r|P(r)|^2+o(1).              \tag{9}
$$
Expand $|P|^2$ against (3), still at subpower cost. This
gives all the truncated factorial moments of the number
of primes above $X^{.2}/g$ dividing $W$, just as for ordinary
rows times the mass of the weight. To remove the truncation
$A\le X^{a-\epsilon}$, a missing tuple requires that $W$
have no prime factor in $[X^{2\epsilon},X^{.02}]$.
All tuple counts are bounded by a fixed constant.
Under $|P|^2$ the first and second moments of this latter
prime count also follow by (3), since its two-factor
products are $\le X^{.04}$. Thus the missing weighted
mass is $O(1/\ln(.01/\epsilon))+o(1)$ by the centered
second moment, uniformly for weights of total mass at
most one. Send $\epsilon$ down after taking the limit,
then use inclusion-exclusion and Large Factor §5.
This proves (9), with no division by possibly tiny
weight mass.

The same argument applies to the record-dependent functions
of §1. We need a quantitative expansion because $P$
need not be bounded by one.
Remove deterministic labels at every prime.
Each remaining prime $p\le m^5$ has $O(B)$ possible
nonempty classes with $B=\ln m$, and the total reciprocal prime mass is
$O(\ln B)$ by Mertens. Let $u$ count positive-hit primes.
Expand a bounded table by mixed differences from the
empty pattern at each prime, stopping at degree
$K=\lfloor c m/B\rfloor$, $c>0$ fixed sufficiently small.
The terms are fixed table evaluations at candidate
records times CRT class indicators. For impossible
records define the table as zero. A degree $k$ subset
costs at most $2^k$ evaluations per class combination.
The expansion is exact if $u\le K$ and its error otherwise
is bounded by
$$
                2\cdot 3^K\binom uK
$$
times the pointwise bound on the table, since
$\binom uk\le\binom uK\binom Kk$ for $k\le K\le u$.
The factorial moment on actual rows is at most
$$
             \frac{(O(B\ln B))^K}{K!}+
                   \exp((5+o(1))BK)/N .
$$
Use the single class count by the Chinese remainder theorem.
Thus the mean error factor is exponentially small in $m$, with rate depending
on $c$. Each retained indicator has Fourier coefficient
sum one, and the number of table evaluations is at
most $\exp((5+o(1))BK)$ counting multiplicity.

Apply the expansion to $|P(r)|^2$ with $r$ as free
argument. Each evaluation has coefficient sum $X^{o(1)}$
and the same pointwise bound on all rows, even when its
record differs from the actual one. For every fixed
instance of (3), choose $c$ small enough for its saving.
The mean error still tends to zero since the table
amplitude is subpower. Thus (9) holds also in the stated
record-dependent form. The same expansion works for $P$
itself and for bounded record multipliers times $P$.

### Projection against the actual proper-divisor turn

On the smooth event in (9), Cauchy and Large Factor give
$$
   \left|\mathbb E_r\mathbf1_{\rm smooth}P(r)e(lT(gW)/2^j)\right|
       \le (\Pr({\rm smooth})\,\mathbb E_r
                          \mathbf1_{\rm smooth}|P(r)|^2)^{1/2}
       \le D_g+o(1).
$$
For the remaining rows take the common selection
$\mathcal S\subseteq\mathcal A^c$ of Twisted Slots §§1, 2
and 9. At any fixed $\eta>0$ its construction gives
$\Pr(\mathcal A^c\setminus\mathcal S)\le\eta$.
On $\mathcal S$ the complete turn has power cancellation
against any real row frequency. Apply the same record
expansion with $c$ chosen for this saving. The omitted
nonsmooth rows cost at most $\sqrt\eta$ by Cauchy on the
actual $P$. Send $\eta$ to zero, proving (1). The assertion
with fixed tolerance follows by fixing the parameters before
choosing the exponent for the coefficient sum. Equivalently,
a counterexample at each positive exponent and unbounded
scales gives a counterexample with subpower coefficient sum
along a diagonal sequence.

## 7. Simultaneous changes of the actual input

Fix $d>\mathcal D(5)$ as in §1. Choose a fixed $\eta>0$
so small that $\mathcal D(5)+3\sqrt{2\eta}<d$.
For a single chosen input take $\mathcal E,\mathcal S$
as in (2) and §6 with this tolerance. Write
$p=\Pr(\mathcal E)\le D_g+o(1)\le\mathcal D(5)+o(1)$.
Thus $\Pr((\mathcal S\cup\mathcal E)^c)\le2\eta$.
For all $1\le|l|\le2K_j$ the nonsmooth selection has
$$
     \sup_{\beta\in\mathbb R}
        |\mathbb E_r\mathbf1_{\mathcal S} e(lR+\beta r)|
                                     \ll X^{-\kappa}
$$
for some $\kappa>0$, using $\zeta=.0004$ as in Hankel §3.
Take the matrix exponent $\sigma<\min(c(\eta),\kappa)/4$
and less than $.00001$.

Use the normalized row inner product. Take any nonempty
list of at most $K$ distinct $k$ with $|k|\le K_j$ and
$s(F_k)>d$, allowing $k=0$. For each choose the maximizing
$a_k=a_{Z_k}$ of Hankel §2. Thus
$$
    |\langle F_k,a_k\rangle|=s(F_k),\qquad
    \|a_k\|_2^2\le N/D=1+o(1),\qquad
    \sum_n|\widehat a_k(n)|\ll X^\sigma ,
$$
where $D$ here is the long matrix dimension.
By (2) applied to $|a_k|^2$ we obtain
$$
        \|\mathbf1_{\mathcal E}a_k\|_2^2
         =p\|a_k\|_2^2+O(X^{2\sigma-c(\eta)}).
$$
Let $k_*$ maximize $s(F_k)$ on the list. Use the vectors
$$
 b_{k_*}=\mathbf1_{\mathcal E^c} e(k_*R)a_{k_*},\qquad
 b_k=\mathbf1_{\mathcal S}e(kR)a_k\quad(k\ne k_*).
$$
Since $\mathcal S\subseteq\mathcal E^c$, all squared norms
are at most $1-p+o(1)$. The off-diagonal inner products
are $O(X^{2\sigma-\kappa})$ by the nonsmooth selection.
The Gram norm is at most $1-p+o(1)$ by absolute row sums.
Test against $\mathbf1_{\mathcal E^c}F_0$, whose squared
norm is $1-p$. The $k_*$ correlation has modulus at least
$s(F_{k_*})-p-o(1)$ by Cauchy on $\mathcal E$. Each other one
has modulus at least $s(F_k)-p-\sqrt{2\eta}-o(1)$ by also
using Cauchy off $\mathcal E\cup\mathcal S$. All are
uniformly positive. The number of changes above threshold
must therefore be bounded, since we could otherwise take
a growing number up to $K$.

Use the full list above threshold, assuming it nonempty,
and set $x_k=s(F_k)-d$ on this list, $v=d-p$. Since
$v>2\sqrt{2\eta}$, the preceding estimates give
$$
       (x_{k_*}+v)^2+\sum_{k\ne k_*}(x_k+v/2)^2
                                    \le (1-p)^2+o(1).
$$
The left side is at least $(\|x\|_2+v)^2$. Indeed
$\|x\|_2\le x_{k_*}+\tfrac12\sum_{k\ne k_*}x_k$
by squaring and maximality. Thus $\|x\|_2\le1-d+o(1)$.
This holds for the empty list too. Maximize over the
input to prove (H).

With exactly the normalized averages and gains of Hankel
§§1 and 4 we obtain
$$
 \boxed{\displaystyle
 \left\langle \frac{g_0+g_1}{2}\right\rangle_\omega
 \ge\frac{1.6708}{4.5}
   \left(1-d-\sqrt{\big((1-d)^2-
                    \langle\mathcal C_d\rangle\big)_+}\right)-o(1).}
$$
Indeed by Cauchy
$$
       \langle s(F_0)\rangle\le d+
          \sqrt{\langle(s(F_0)-d)_+^2\rangle}.
$$
Apply Hankel §4 with this bound. We can also use
$\mathcal C_d/(1-d)$ in place of the statistic in
Hankel (1), (2), (5) and (6), since
$(1-d)^2-(s-d)_+^2\le(1-d)(1-s^2)$ on $[0,1]$.
In particular with the common weight of Hankel (6)
we have
$$
 \left\langle\frac{g_0+g_1}{2}\right\rangle_\omega
      \ge \frac{.48455}{1-d}\langle\mathcal C_d\rangle-o(1).
$$

### An integer bound at 5

For completeness, $\mathcal D(5)<.000355$ follows by
the following outward-rounded trapezoidal calculation.
Use $\mathcal D(t)=1$ on $[0,1]$ and integrate
$-\mathcal D'(t)=\mathcal D(t-1)/t$ for $t>1$.
On each open unit interval the absolute values of the
first two derivatives of $\mathcal D$ are at most one
and two respectively by this identity. The integrand
therefore has second derivative of modulus at most six
on each open mesh interval. The trapezoidal integral
error per interval is at most $1/(2n^3)$.
Store lower and upper bounds in units of $1/s$.

~~~python
from collections import deque
n, s = 40000, 10**16
err = (s+2*n**3-1)//(2*n**3)
d = deque([(s,s)]*(n+1))
U = [s]*(n+1)
for i in range(n+1,6*n+1):
    a,b = d[-1]
    x,y = d.popleft()
    z,w = d[0]
    lo = x//(2*(i-1))+z//(2*i)
    hi = (y+2*i-3)//(2*(i-1))+(w+2*i-1)//(2*i)
    d.append((a-hi-err,b-lo+err))
    U.append(d[-1][1])
assert U[5*n] == 3547263469956
~~~

## 8. A smaller threshold for the two-prime range

Use [Prime Area (1)](paired-intact-prime-area.md).
Let $p\ge s$ denote the two largest prime factors of $W$
counted with multiplicity, taking $s=1$ if missing. Put
$$
 \mathcal A_2=\mathcal A\cap\{ps<(X/g)^{.352}\},\qquad
 d_2=\Pr(\mathcal A_2)\le .000107921+o(1).
$$
Then (1) and (2) hold with $\mathcal A_2,d_2$ in place of
$\mathcal A,D_g$, over the same full harmonic range.
The squared norm of the slot on any subpower set of
row frequencies is at most $.000107921^2+o(1)$.
The Hankel conclusion (H) and its signed consequences
hold with any fixed $.000107921<d<1$, for instance
$d=.000108$, keeping all $K_j$ of §1.

For the numerical bound apply the mesh of §7 to
Prime Area (10). The envelope there is
$$
 \mathcal D(1/.176)+\int_{.176}^{.2}
    \mathcal D\left(\frac{1-t}{.352-t}\right)\frac{dt}t.
$$
Use left endpoints $t=i/10000$ since the integrand is
decreasing. Round each Dickman argument down on the
mesh of §7 and each term in the upper sum up in units
of $1/s$. The following uses the same array.
~~~python
upper = U[1000*n//176]
for i in range(1760,2000):
    upper += (U[n*(10000-i)//(3520-i)]+i-1)//i
assert upper == 1079206143920
~~~

For the weighted identity test absence of two types of events.

* A prime above $Y$ divides $W$.
* Two distinct primes at most $Y$ with product at least
  $(X/g)^{.352}$ divide $W$.

Each member of such a pair has size at least
$X^{.152+.648G_*}$. Thus these tests are exact for
$\mathcal A_2$ except possibly where squares of primes
above $X^{.15}$ divide $W$, which costs a power saving
by reciprocal squares, rounding and the subpower
pointwise bound on $|P|^2$.

There are only boundedly many positive events on any row.
Expand their absence by finite inclusion-exclusion. Each
term uses distinct primes above $X^{.05}$ with interval
conditions on primes and products of pairs. Indeed group
an ordered list of events by its pattern of coincidences
of prime labels, counting the two orderings of each pair
with weight $1/2$. There are boundedly many patterns.
Apply (3) with the same truncation and missing marker
estimate as in §6, both weighted and unweighted. This
proves the weighted identity with $d_2$. Prime Area (1)
supplies a common power-saving selection on the
complementary rows up to arbitrarily small fixed losses
by its §2, giving the projection estimate as in §6.

For (2) take $\mathcal E\cap\mathcal A_2$ in §5. All
possible forbidden pairs there have both primes in the
product $A$ of (8), since this contains all factors above
$X^{.15}$ with no repetitions. Simply require the product
of each pair of tuple positions to lie below $(X/g)^{.352}$.
The missed mass is still at most $\eta$, and (3) applies
unchanged. This proves the version of (2) needed in §7.
Use the new selection there with the larger harmonics of
Prime Area §1, so every nonzero difference in §7 is covered.
