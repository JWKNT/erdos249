# Exact Wiener exponents for products at many starts

The sharp constant for the omission in
[Wiener Constant](paired-intact-wiener-constant.md)
extends to products at a growing number of arbitrary starts.
The starts may overlap and the integer powers can grow.
This also gives the constant for dense signed tables as in
[Critical Products](paired-intact-critical-products.md).
We retain the original trials, odd pairing, both references
and frequency one in the signed gain conclusion.

## 1. A test with finite intact lists

Use [Wiener §1](paired-intact-wiener.md) with any legal gap
$G$, step $h$, and
$$
 \begin{gathered}
  m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad R=\sqrt B,
     \quad N=\lfloor X^{.8}\rfloor,\quad K=(\ln N)/B,\quad
     c_*=(\ln N)/m,\\
  j=\lfloor\log_2(X/(m\exp(u_0R)))\rfloor,\qquad
                 Y=X2^{-j},\qquad e(x)=\exp(2\pi i x).
 \end{gathered}
$$
Here $u_0>0$ is fixed and $j=L$ for $u_0=1/4$. All products
use the same rows $N\le r<2N$. Recall
$$
  a_j(t,r)=e(D_j(t+2hr)),\qquad
  w_J(t,r)=e(D_j(t+2hr)-D_{j+J}(t+2hr)),\qquad
  \mathcal W(f)=B\log_N\sum_{s\bmod N}|\mathbb E_r f(r)e(-sr/N)|.
$$
Write $\|f\|_A$ for the Fourier coefficient sum inside this
logarithm.

Fix $0<\kappa<1/2$ and $C>0$. Use any $1\le n\le B^\kappa$
distinct starts $t_i$ in the scan, integers $1\le|\nu_i|\le B^C$,
and lengths $1\le J_i\le\infty$. Form
$$
                       w=\prod_{i=1}^n w_{J_i}(t_i,r)^{\nu_i}.
$$
Keep slots through $\min(J_i,3m)$ per list. The result is
$e(\sum_\alpha\lambda_\alpha V(s_\alpha+2hr))$, with
$$
     s_\alpha=t_i+dh+vG+j+l,\qquad
     \lambda_\alpha=-\nu_i(-1)^{d+v}2^{-j-l},\qquad
                d,v\in\{0,1\},\quad 1\le l\le\min(J_i,3m).
$$
Merge identical offsets by adding coefficients. Use the
first-row Euler coefficients and their trigonometric polynomial
$$
 \begin{aligned}
   c_\alpha^0&=-2\pi\lambda_\alpha(s_\alpha+2hN)
        \prod_{\substack{p\mid2h\\p\mid s_\alpha}}(1-1/p),\\
   A&=\int_0^1\left|\sum_\alpha c_\alpha^0 e(s_\alpha x)\right|dx,
                 \qquad u=R^{-1}\ln(A/m).
 \end{aligned}
$$

**Theorem.** Uniformly in these choices $u=u_0+o(1)$ and
$$
   \boxed{\displaystyle
   \mathcal W(w)=F+o(1),\qquad
     F=\ln(A/m)+\ln R+1-2u^2-\ln(2u c_*).}                  \tag{1}
$$
Thus one integral accounts for all relative positions of the
columns, even with exact coincidences.

For all $J_i=\infty$ take the product of **actual finite lists**
$f_{\rm act}=\prod_i a_j(t_i,r)^{\nu_i}$. Under exact agreement the same
formula must hold for $f_{\rm act}$ since it then differs from $w$ by a
constant rotation. More quantitatively, suppose
$$
                     |\mathcal W(f_{\rm act})-F|\ge\epsilon              \tag{2}
$$
for fixed $\epsilon>0$ and all chosen starts have distance at
least $Nh\ln^2 X$ from the scan endpoints. Then both original
weighted signed gains, with the common taper of
[Wiener Constant §7](paired-intact-wiener-constant.md#7-a-finite-test-for-the-original-signed-gains)
centered at one of these starts, satisfy
$$
       \langle g_i\rangle_\omega
          \gg (Nh)^{-1}\exp(2K(F-\epsilon)),\qquad i=0,1.     \tag{3}
$$
This holds for sufficiently large scales. We have no example
of (2) at unbounded scales.

Indeed the row $L^2$ distance of $f_{\rm act}$ from any unit rotation of
$w$ is at least $N^{-1/2}\exp(K(F-\epsilon/2))$ for large
scales by (1), the reverse triangle inequality for $\|\cdot\|_A$,
Cauchy and Parseval. For $z_i=e(D_\infty(t_i+2hr))$ choose
constant units $b_i$ minimizing $\|z_i-b_i\|_2$. Take the rotation
$\prod_i b_i^{\nu_i}$ and telescope, using
$\|z_i-b_i\|_2^2\le 2(1-|\mathbb E_r z_i|^2)$. Some $i$ satisfies
$$
        1-|\mathbb E_r z_i|^2
           \ge\frac{\exp(2K(F-\epsilon/2))}{2N(\sum_j|\nu_j|)^2}
           \ge \frac{\exp(2K(F-\epsilon))}{N}.
$$
Apply the translated-window argument of Wiener Constant §7 at
this start to obtain (3).

## 2. A general slot array and a second application

We prove (1) for any finite array
$w=e(\sum_\alpha\lambda_\alpha V(s_\alpha+2hr))$ with real
coefficients and distinct integer offsets, all inputs in
$[X,5X]$. Define $c_\alpha^0,A,u$ exactly as in §1.
For fixed $0<\eta<1$ and $0<\delta<1$ assume the following.

* $\eta\le u\le1/\eta$. There is a set $\mathcal H$ of
  $O(B^{1-\delta})$ labels outside which the sum of
  $|c_\alpha^0|$ is $O(m)$.
* A larger set $\mathcal H'$ of $B^{O(1)}$ labels leaves
  sum $O(m^{-60})$ outside it. The number of distinct integers
  $\sum_{\alpha\in\mathcal H'} b_\alpha s_\alpha$ with
  integral $b_\alpha$ and $\sum|b_\alpha|\le B^{20}$ is
  $\exp(o(R))$.

All assertions are uniform for fixed bounds and rates in
these hypotheses. In particular, by Fourier inversion,
$$
       A\le T:=\sum_\alpha|c_\alpha^0|\ll B^{1-\delta}A.       \tag{4}
$$
Geometric tails of sup norm $O(X^{-1})$ in the unit can be
restored at cost $o(1)$ in Fourier norm by Parseval.

For §1 the first slot at the least start has a nonzero
coefficient of modulus $\gg Y/B$ by Mertens and cannot overlap
any other. Thus $Y/B\ll A\le T\ll YB^{C+1}$ and $u=u_0+o(1)$.
Use the merged offsets of the first $C_1 R$ and $100B$
slots per column for $\mathcal H,\mathcal H'$ respectively,
with $C_1$ sufficiently large. The bounds on discarded
sums follow from geometric decay, and $\delta=1/2-\kappa$
suffices.

Each indicated integer is an integral combination of
$1,h,G,t_1+j,\ldots,t_n+j$ with coefficients polynomial
in $B$. There are $\exp(O((n+1)\ln B))=\exp(o(R))$
possibilities. The tail after $3m$ costs $O(Y B^{C+1}2^{-3m})$
in the unit.

**Critical tables.** For the coefficients and net harmonic
$k$ of [Critical Products §1](paired-intact-critical-products.md#1-the-tests)
use
$$
   s_{\alpha,l}=t+dh+vG+l,\qquad
   \lambda_{\alpha,l}=(-1)^{d+v}(c_{\alpha,l}-k)2^{-l},
                      \qquad l_-<l\le l_++3m ,
$$
where $\alpha=(d,v)$. This represents the omitted unit $w_c$
up to a negligible geometric tail. Formula (1) holds whenever
$\ln(A/m)\ge\eta R$ for fixed $\eta>0$. Indeed the upper
bound $\ln(A/m)\ll R$ follows from the coefficient limits there,
so one may decrease $\eta$. The first sufficiently large multiple
of $R$ slots leaves total coefficient mass $O(m)$, and a
sufficiently large multiple of $B$ leaves $O(m^{-60})$.
All frequencies through the latter segment are generated by
$1,h,G,t+l_-$ with polynomially bounded coefficients.
Hence the hypotheses hold. At net harmonic one, (2)–(3)
apply with $f_{\rm act}=a_c$, by the same argument since $a_c=w_c z$.
These statements include the dense tables allowed there.

## 3. The weighted prime sum

We use [Wiener Profile](paired-intact-wiener-profile.md)
and Wiener Constant, citing their equation numbers with
these titles. Work with the independent-prime model of
[Wiener §2](paired-intact-wiener.md#2-the-model-and-a-bound-for-all-numerators-at-one-denominator).

Its variable primes are $p\le5X$, $p\nmid2h$. Thus $p>P=m/10$
and each label fixes one hit residue $r_{\alpha,p}$ per prime.
Write $W$ for the model unit. Its Euler coefficients
$c_\alpha(r)$ are as in §1 with the affine factor evaluated
at $r$. On the complex $2N$-neighborhood of the row interval
the total drift of the Euler coefficients and the affine
constant is $O(TNh/X)=o(1)$. Indeed the small-prime products
in the constant part differ from those in §1 by at most
the step prime factor.

Put $U=AB^{20}$. With at most $m\exp(o(R))$ exceptional
primes, uniformly at variable primes $p>A$,
$$
        M_p=\frac1p\sum_{a=1}^{p-1}
          \left|\sum_\alpha c_\alpha^0 e(-a r_{\alpha,p}/p)\right|
                        =(1+o(1))A .                           \tag{5}
$$
Reindex by the stride to use the offsets $s_\alpha$ directly.
Restrict to $\mathcal H'$ and divide the polynomial by $T$.
Approximate its absolute value by the Bernstein polynomial
for the square root of its squared modulus, of degree
$\lceil B^{16}\rceil$. The uniform error is $O(B^{-4})$ by
the binomial variance estimate and the half-Hölder inequality.
Discard primes dividing any **nonzero** frequency generated
in this polynomial. There are $\exp(o(R))$ possible integers
by §2. Each has size $X^{1+o(1)}$ at most and $O(m)$ prime
divisors. At every other prime, grid average and integral
agree on the approximant. By (4) the errors after rescaling,
including one omitted sample and the $\mathcal H'$ tail,
are $o(A)$, proving (5).

Use $\mathcal P$ consisting of the nonexceptional variable
primes above $U$. Apply Wiener Constant §§1–2 with $Y_*=A$
and $R$ for its $\sqrt B$. The deleted reciprocal sum
above $U$ is $O(m\exp(o(R))/U)$ and $\ln(U/A)=O(\ln B)$.
Consequently
$$
 Z=R\sum_{p\in\mathcal P}\frac{M_p}{Ap}
        e^{-2u\ln(p/A)/R}=(1+o(1))/(2u)
$$
by (5) and the same Mertens argument as in its §6. Its
estimates (2)–(3) hold uniformly, since $u$ stays in a
compact positive interval. In particular with
$$
  L(D)=2\ln D-\omega(D)B,\qquad
  s=(uR+\ln R+\ln(Z/c_*)-2u^2)/B
$$
one has $\sum_{p\in\mathcal P}(M_p/p)e^{-sL(p)}=K(1+o(1))$.
It suffices to show $\ln\|w\|_A=s\ln N+K+o(K)$.

## 4. A square root saving on the early residue classes

Use the stopped expansion of Wiener §2 with threshold $N$.
For a completed product $D\le N$ take the entire mixed
difference of the exponential in its prime hit indicators,
all other variable primes absent. Write $F_D$ for its
restriction to the grid. Then
$$
       \|F_D\|_A\le e^{o(K)}\prod_{p\mid D} b_p,\qquad
 b_p=\begin{cases}
   C_2 B^{(1-\delta)/2},&p\le A\ \text{or exceptional},\\
   C_2 A/p,&A<p\le U\ \text{and nonexceptional},\\
   M_p/p,&p\in\mathcal P.
 \end{cases}                                                  \tag{6}
$$
Here $C_2$ is sufficiently large and fixed.

At each prime of the first kind separate the residues
hitting any label in $\mathcal H$. There are
$O(B^{1-\delta})$ of them. Expand into choices of the
subset $E$ of these primes using separated residues.
At every prime in $E$ take the two values of the difference
separately and keep the hit class varying over the separated
residues. At each remaining prime of the first kind set
all its hit indicators to zero on separated residues. This
implements exactly the nonseparated part of its difference.

Write $S=\{p:p\mid D\}\setminus E$. In the algebra of
functions of all these variables use the auxiliary norm
$$
       \|f\|_*=\sum_{\chi_S}\sup_{r_E}
                      |\widehat f(\chi_S;r_E)|
$$
where Fourier coefficients are taken in the $S$ variables
only, and $r_E$ ranges over the allowed residue tuples.
It is submultiplicative by convolution. Extend by zero at
the other $E$ tuples. The sum of all absolute Fourier
coefficients on the full product is at most
$$
         \left(C_3 B^{1-\delta}\right)^{|E|/2}\|f\|_* .
$$
Indeed at each $\chi_S$ apply Cauchy and normalized Parseval
in the $E$ variables, giving at most the counting $\ell^2$
norm of these coefficients over the allowed tuples. This
step saves a square root compared with separate bounds on
each early residue.

With $0\le x_p\le1$ for $p\in S$ the varying part of the
phase in radians is
$$
         G_0=\sum_\alpha c_\alpha
                    \prod_{p\in S}(1-x_p I_{p,\alpha}/p),
$$
where $I_{p,\alpha}$ is the hit indicator or zero as above.
The coefficients include the imposed Euler factors at $E$.

Uniformly even for the complex row parameters of §3,
$$
       \sum_\alpha\sup_{r_E}|c_\alpha-c_\alpha^0|
                     \ll TK/P+o(1)=o(A),
$$
because $\omega(D)\le(1+o(1))K$. All imposed factors are
real in $[0,1]$, so the norm of the exponential at $x=0$
is $O(1)$, including the affine constant.

In the three cases of (6) put $v_p=1,A/p,M_p/p$, respectively.
The singleton derivatives satisfy
$$
 \|\partial_pG_0\|_*\le
 \begin{cases}
        (1+o(1))v_p,&p\in\mathcal P,\\
        O(v_p),&p\notin\mathcal P .
 \end{cases}
$$
In the first kind of (6) the affected coefficients have
total absolute supremum $O(m)$ by the choice of $\mathcal H$,
and all other prime factors cost $(1+1/P)^{O(K)}=O(1)$.
In either other kind, take first the original coefficients
and omit all other prime factors. This gives norm
$(M_p+O(T/p))/p$ by Fourier expansion including the zero
mode. Restoring the coefficients and multipliers in the
auxiliary norm costs $O(TK/(Pp))+o(1/p)=o(A/p)$.
Use (5). Integrating along coordinate segments and applying
the exponential series to the change in phase bounds
$\|\exp(iG_0)\|_*$ by
$e^{o(K)}C_4^{|S\setminus\mathcal P|}$,
since $v_p=o(1)$ on $\mathcal P$.

For any block $J\subseteq S$ with $d=|J|\ge2$ one has
$$
       \|\partial_J G_0\|_*
                   \le (C_5/m)^{d-1}\prod_{p\in J} v_p .
$$

If any prime of the first kind occurs, use
$O(m)/\prod_{p\in J}p$ and $pv_p\gg m$ throughout.
Otherwise use $O(T)/\prod_{p\in J}p$, $pv_p\gg A$ and
$T/A^2=o(1/m)$. In the partition formula for the full mixed
derivative of $\exp(iG_0)$, after extracting the singleton
bounds and the exponential bound, the remaining sum is at
most $(1+O(K/m))^{|S|}=e^{o(K)}$ by inserting one index
at a time into a new or existing block. Integrate the mixed
derivative over the unit cube to obtain the mixed difference.
Summing over $E$ and the two choices there, including the
square root factor, proves the product-space bound in (6).
As in Wiener Constant §3, Cauchy's estimate with radius
$N$ gives the same bound on the integrated parameter
derivative, and restriction to the grid costs $O(\ln N)$
by partial summation, absorbed in $e^{o(K)}$.

## 5. Finishing the upper bound

We have $\sum_{p\notin\mathcal P} b_p e^{-sL(p)}=o(K)$
over the variable primes. Indeed $A P^{-s}\asymp m/R$
and $e^{-sL(p)}\ll P^{-s}$. Primes through $A$ cost
$O(B^{(1-\delta)/2}m/(RB))=o(K)$ by prime counting.
Those between $A$ and $U$ in the second kind of (6) cost
$O(m\ln B/(RB))$ by their reciprocal sum. All exceptional
primes together cost $O(B^{(1-\delta)/2}m\exp(o(R))P^{-s})=o(K)$.
Thus Wiener Constant (7) gives $\exp(s\ln N+K+o(K))$
for the sum through $L(D)\le\ln N+K B^{1/4}$.

For the larger effective denominators apply Wiener Constant
§4 with the scalar envelope $O(AB)$ by (4). Its proof only
uses that each input admits $O(K)$ prime factors above $P$
and that each label determines a unique residue per variable
prime. For a group with $k=\omega(D)$ and $D_0\le D<2D_0$
it gives the same bound
$$
      \exp(kuR-\tfrac12(2\ln D_0-kB-\ln N)+O(K\ln B)).
$$
Here $k\le K$ and $2\ln D_0-kB-\ln N>K B^{1/4}-O(1)$.
Thus the polynomial number of groups costs negligibly.

The scalar expansion cost of Wiener (3) is at most
$\exp(K(uR+O(\ln B)))$ by taking
$\epsilon=(uR+5\ln B)/B$ there and using (4). The stopped
sum estimate of Wiener Profile §6 persists. At each row
the number of primes hitting $\mathcal H'$ is
$O(K)|\mathcal H'|=KB^{O(1)}$, so summing the trivial cost
two per such difference among completed terms still costs
$\exp(O(K\ln B))$. The remaining Touchard series is bounded
as there by the $O(m^{-60})$ tail. Hence the stopped sum,
the unit minus the completed sum, has pointwise bound
$\exp(O(K\ln B))$. Its unnormalized absolute row sum is
bounded by the scalar expansion cost by singleton support.
Cauchy and Parseval give Wiener norm at most
$\exp(K(uR/2+O(\ln B)))$. This proves the upper bound.

## 6. An auxiliary multiplier removing the need for a large mean

Let $H$ count the variable primes $p\le U$ hitting at least
one label in $\mathcal H$. In the independent model $H$
is a sum of independent Bernoulli variables with individual
means at most $|\mathcal H|/P=o(1)$ and total mean
$\mu\ll|\mathcal H|/R=O(R)$ by Mertens.

In particular $\Pr(H=0)\ge\exp(-O(R))$. Set
$$
        L_1=\lceil B^2\rceil,\qquad
            f=\sum_{l=0}^{L_1}(-1)^l\binom Hl.
$$
Then $\|f-\mathbf1_{H=0}\|_{2,*}\le e^{-B^2}$ in model
mean square norm. Indeed they agree on $H\le L_1$ and
else $|f|\le2^H$. For $v=(\ln B)/4$ the squared error
therefore costs at most $\exp(-vL_1+4 e^v\mu)\le e^{-2B^2}$.
Expansion into joint classes at up to $L_1$ primes has
absolute coefficient sum at most
$(2+|\mathcal H|U)^{L_1+1}=\exp(O(B^3))$.
Thus on the grid $\|f\|_A\le e^{o(K)}$ by the geometric
bound on class indicators.

Fix $D$ as in Wiener Constant (8) with $k\le K$ primes
in $\mathcal P$, all above $U$. The multiplier $f$ uses
only external primes. With brackets denoting continuous
row-parameter average as in Wiener §2, we claim
$$
       \sum_{a\bmod D}^* |[\widehat{fW}_r(a/D)]|
                  \ge e^{-o(K)}\prod_{p\mid D}(M_p/p).         \tag{7}
$$
Here the star restricts to primitive numerators.
Use the signed functional $H_I(c)$ of Wiener Profile §2
with $I=\{p:p\mid D\}$ and coefficients $c$ including
external prime hits, selected primes initially missing.
Its proof of Profile (4) applies with amplitude $A$,
envelope $O(T)$ and prime cutoff $U$, since $KT/A^2=o(1)$
and $T^2/U=o(A)$. Write
$Z'=H_I(c)/H_I(c^0)$ and $X_0=\|c-c^0\|_1$.

Uniformly in the real row parameter, both with no conditioning
and conditional on $H=0$, we have
$$
     \mathbb E_* e^{m X_0/T}=1+o(1),\qquad
     \mathbb E_* |Z'-1|^2=o(1).
$$
Indeed the external residues remain independent on $H=0$,
and a residue at any prime $q$ has probability at most
$2/q$. The nonnegative additive majorant for $X_0$ from
Wiener Profile §3 costs $O(T/q)$ per prime and $O(T/q^2)$
in mean, apart from drift $O(TNh/X)$. This proves the first
estimate by independence and $m\sum_{q>P}q^{-2}\ll1/B$.
On $X_0\le c_1 A$ for a sufficiently small constant use the
logarithmic bound of Profile (4), since $K/A=o(m/T)$.
On its complement the crude derivative bound of Profile §3
costs $\exp(O(K\ln B))$ in relative modulus. Even after
squaring this is paid by the probability bound
$O(\exp(-c_1 m A/T))$, since $K\ln B=o(mA/T)$ by (4).

Conditional on $H=0$, the unit $W_\varnothing$ with the
selected primes missing has mean of modulus $1-o(1)$
also after integrating the affine parameter. Indeed the
labels outside $\mathcal H$ cost $O(m\sum_{q>P} q^{-2})=o(1)$
in expected change from the all-miss values, using the bound
$2/q$ per residue. For the other labels external hits above
$U$ cost $O(T\sum_{q>U}q^{-2})=o(1)$. All remaining factors
are deterministic and the affine variation costs $o(1)$.

Consequently by Cauchy and the model approximation to
$\mathbf1_{H=0}$,
$$
    |[\mathbb E_* f W_\varnothing Z']|
        \ge (1-o(1))\Pr(H=0)-O(e^{-B^2})\ge e^{-O(R)}.
$$
Multiplying by $|H_I(c^0)|$ gives (7) by the same duality
as in Wiener Profile §3.

## 7. Transfer to the actual rows

An individual model coefficient in (7) costs
$O((C_6 A B)^k/D^2)$ by conditioning on external primes
and using the primitive derivative estimate of Wiener §5
with (4) and $\|f\|_{1,*}\ll1$. The total transfer error
summed over primitive numerators is at most
$$
             (D/N)\exp(K(uR+O(\ln B))).
$$
In fact multiply the expansion of Wiener §2 by each class
of $f$ before transferring. A completed term remains zero
or a single class with unchanged drift, and the discrepancy
argument of Wiener (4) applies even if the new modulus
exceeds $N$. Stopped terms still occur at most once and
have model support less than $1/N$. The factor
$\exp(O(B^3))$ fits the displayed error by the scalar cost
in §5.

Apply Wiener Constant §5 with the same tilted sampling
law and $K B^{1/4}$ slack. Its (9) gives total product
mass at least $\exp(s\ln N+K-o(K))$. The transfer and
collision errors relative to (7) are $o(1)$ at each
denominator by the estimates just proved, since $M_p\asymp A$
and the losses $\exp(O(K\ln B))$ are absorbed by the slack.
Separation gives $\ln\|fw\|_A\ge s\ln N+K-o(K)$ on the
grid. Since $\|f\|_A\le\exp(o(K))$, submultiplicativity
proves the lower bound of (1).
