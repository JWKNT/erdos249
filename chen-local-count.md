# The dense Chen sample in intervals of power length

Use the parameters and multiplier construction of
[the frequency bound](chen-frequency.md), in particular
$$
 L=\ln X,\quad B=\ln L,\quad b=\sqrt{6B/\ln B},\qquad
 a=2B-b\big(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\big).
$$
There is a fixed $\epsilon>0$ such that at each sufficiently large
$X$ one can choose **one pool** $\mathcal C\subset[2.4X,2.7X]$ of
individual centers with
$$
       |\mathcal C\cap I|\asymp H/b^2                         \tag{1}
$$
simultaneously for every interval $I$ in that range of length
$H\ge X^{1-\epsilon}$. The pool is chosen before matching.
It uses only retained $(s,s',G)$ groups and satisfies the
individual conditions in [the gcd construction](chen-dense.md#3-grouping-by-the-gcd)
and [the two middle valuations](chen-frequency.md#the-two-middle-valuations).
In particular
$$
       v_2(P_{n-1}),\ v_2(\varphi(n)),\ v_2(\varphi(n+1))
                         \ \in a+O(b).
$$
Keep **both** the prime and semiprime types and **all** their
$(l_0,h_1,h_2,h_3)$ subclasses, however small. Equation (1) counts
their union. It does not assert local lower bounds for the two types
separately, or after a global matching or gap deletion.

## 1. Uniform conductor exclusions

Fix the small Chen parameter $0<\sigma<.01$ of the
[linear sieve calculation](chen-uniform.md#3-sieve-and-numerical-margin)
and fix $0<\tau<.001$. Put $\rho=\min(\sigma,\tau)$.
Choose $\eta<\rho/100$ small enough also for the numerical margin
below. Take the multiplier exponents sufficiently small in the
usual hierarchy that $cd_*\le X^\eta$, where $d_*=dz_1z_2z_3$.
Take $0<\epsilon<\rho/20$.

Put $Q=X^\tau$, $T_0=X^{.01}$. Call $f\le Q$ bad if a primitive
character of conductor $f$ has a nontrivial zero $\zeta_0$ with
$$
          (1-\Re\zeta_0)L\le1000B,\qquad |\Im\zeta_0|\le T_0 .
$$
There are $O(L^{30})$ bad conductors. Indeed
[Klurman–Mangerel–Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
with exponent $5/2$ gives a bound $O(\exp(.03(j+1)))$ for the
number of zeros with $j\le(1-\Re\zeta_0)L<j+1$, real part at least
$1/2$ and the stated height bound, summed over primitive
characters through $Q$. Here $(Q^2T_0)^{5/2}\le X^{.03}$.

There are no bad $f\le L^{1000}$ for large $X$. As in
[the small-conductor argument](chen-repeated.md#2-the-small-conductor-input),
[Thorner–Zaman, (2.4)](https://arxiv.org/pdf/2108.10878#page=5)
gives $1-\Re\zeta_0\gg (\ln(2f)+L^{2/3}B^{1/3})^{-1}$ apart
from a possible exceptional real zero. Use the zeta factor at
modulus two for $f=1$. For the exception apply Siegel's bound
with exponent $1/2000$, giving $1-\Re\zeta_0\gg L^{-1/2}$.
Both lower bounds exceed $1000B/L$ eventually. The threshold
can be ineffective.

Start with the $c,d$ in [equation (3) of the frequency bound](chen-frequency.md#2-using-both-small-prime-choices).
Discard pairs with $f/(f,u)\le L^{300}$ for any bad $f$ and
$u=c$ or $d$. For such a pair $f/r\mid u$ for some $r\mid f$,
$r\le L^{300}$, and $f/r>L^{700}$. For fixed $f,r$ the sum
of $1/(cd)$ even over all $c,d\le X$ with this divisibility is
$O(L^2 r/f)$. Thus the total discarded mass is
$O(L^{30+300+2-700})$. This method allows small primes in the
multipliers even when they occur in many bad conductors.

Now form the $(s,s',G)$ groups with
$s=v_2(\varphi(c))$, $s'=v_2(\varphi(d))$ and
$G=(\varphi(c),\varphi(d))$. Write $\mathcal P$ for the remaining
sum of $1/(cd)$ within a group. Keep groups with
$G\mathcal P/L^2\ge\exp(\kappa' B\ln B)$, where
$\kappa<\kappa'<1$ as in
[the group deletion (7)](chen-dense.md#3-grouping-by-the-gcd).
That estimate still applies because the common divisor $M$
there is unchanged. Consequently
$$
                 \sum_{\rm retained}\mathcal P\gg L^2/b^2 .    \tag{2}
$$
For the [three auxiliary primes](chen-dense.md#the-three-auxiliary-primes)
also exclude every prime divisor of any bad conductor. This costs
$o(1)$ of the reciprocal sum at each step, since there are
$O(L^{31})$ such primes and each eligible $z_i$ exceeds a fixed
power of $X$. We retain a reciprocal sum $\gg1$ at each step
and have
$$
       f/(f,u)>L^{300}\quad (f\text{ bad},\ u=c,d_*).           \tag{3}
$$
All these choices are independent of $I$.

## 2. The prime estimate

Write $\delta_0=H/X$. We verify the power margins in the
[short interval argument](chen-interval.md#2-a-prime-estimate-at-the-shorter-length).
For $X^{1/4}\le U\le4X$ and $J\subset[U,2U]$ of length
$O(\delta_0 U)$, put
$$
   E_J(\chi)=\sum_{p\in J}\chi(p)
                -\mathbf1_{f=1}\int_J\frac{dt}{\ln t}
$$
for a primitive character of conductor $f$. Uniformly,
$$
 \sum_{f\le Q}\sum_\chi^*|E_J(\chi)|\ll\delta_0 U/L,\qquad
 \sum_{\substack{f\le Q\\ f\ {\rm not\ bad}}}\sum_\chi^*|E_J(\chi)|
                 \ll\delta_0 U L^{-180}.                      \tag{4}
$$
Indeed use the
[smoothed explicit formula calculation](chen-large-uniform.md#1-the-smoothness-restriction-and-character-sums)
with $\Delta=X^{-.005}$ and $T_0$ as above. After division by
$U$ the smoothing, prime powers, contour, low real parts and
high ordinates cost in total
$$
   \ll Q^2 L^2\big(\Delta+U^{-1/2}+(\Delta T_0)^{-4}\big)
                       \ll X^{-.003}L^2.
$$
This absorbs $\delta_0^{-1}\le X^\epsilon$ with room to spare.
The Mellin transform is $O(\delta_0/L)$ by the support bound
since $\Delta\le\delta_0$. A remaining zero in strip $j$ costs
$O(\delta_0 e^{-.25j}/L)$. Sum using Section 1, starting
at $j>1000B-1$ in the second estimate.

For $u=c,d_*$ use
$$
   A_u(f)=\sum_{\substack{r\le X\\ f\mid ur}}\frac1{\varphi(ur)}
            \ll \frac{L}{\varphi(u)\varphi(f/(f,u))}.
$$
This follows by summing multiples of $f/(f,u)$ and using
$\varphi(ab)\ge\varphi(a)\varphi(b)$. By (3), (4) and
$v/\varphi(v)\ll\ln(2v)$ we have
$$
     \sum_{f\le Q} A_u(f)\sum_\chi^* |E_J(\chi)|
                  \ll \frac{\delta_0 U}{u}L^{-170}.            \tag{5}
$$
There is no restriction on the variable sieve moduli.

## 3. The count per multiplier choice

For each fixed retained $c,d,z_1,z_2,z_3$, uniformly in $I$,
the number of centers
$$
       n\in I,\quad n=cp,\qquad n+1=d_*w                       \tag{6}
$$
with $p$ prime and $w$ prime or a product of two distinct primes
above $X^{.09}$ is $\gg H/(cd_*L^2)$. In the product case we
require the smaller prime to be at most $X^{1/2-\delta}$ for some
small fixed $\delta>0$.

Use [the two distribution estimates](chen-uniform.md#2-two-distribution-estimates)
with $d_*$ in place of $d$,
$$
 x=\lfloor 2X/(cd_*)\rfloor,\quad z=x^{1/10},\quad
 y=x^{1/3-\sigma},\quad D=x^{1/2-\sigma}.
$$
The parameter length is $H/(cd_*)\asymp\delta_0 x$. For the
switched triples use the outer bound $(2.7X+1)/d_*$ in place of
$W(2x)$. We check that the two summed discrepancies are
$O(\delta_0 x L^{-10})$. In the
[interval proof](chen-interval.md#3-the-short-interval-chen-count)
the loss $\delta_0^{-1}$ was subpolynomial, so the large
conductors and the number of boxes require explicit estimates here.

* For primes, use (5) with $u=d_*$ and $U\asymp d_*x$.
  For $Q\le F\le d_*D$ the
  [mean value bound](chen-large-uniform.md#21-primes) on a
  dyadic range of conductors, also valid by subtraction for
  subintervals, is
  $$
    \ll L^6(U/F+\sqrt U F+U^{2/3}F^{1/2}+U^{5/6}).
  $$
  Here and below take ranges $F<f\le2F$ starting at $F=Q$.
  Relative to $x$
  the first two terms inside the parentheses are
  $O(X^{\eta-\tau}+X^{3\eta/2}x^{-\sigma})$. The last two are
  $O(X^{7\eta/6}x^{-1/12}+X^{5\eta/6}x^{-1/6})$.
  Together these give $O(X^{-\rho/2})$ before the log factors.

* For the switched triples $m p_3$ with $m=p_1p_2$, use
  [the switched product calculation](chen-large-uniform.md#22-switched-products).
  Both variables lie between $x^{.29}$ and $x^{.71}$ and
  $mp_3\asymp cx$. Replace the product region by interior boxes
  of side ratios $1+\delta_0 L^{-25}$, imposing the original
  restrictions on the prime pairs within the $m$ variable.
  The omitted products are within $O(\delta_0 cx L^{-25})$ of
  an endpoint. Their multiplicity is at most six. Counting integers
  in each class modulo $cr$ and including the main terms costs
  $O(\delta_0 x L^{-23}+D)$ after summing over $r\le D$.

  For $f\le Q$ fix $m$ first and use the entire interior union.
  For a fixed $m$ the allowed $p_3$ boxes form one interval,
  since the product inequalities defining interior boxes give
  a lower and an upper cutoff. Its relative length is
  $O(\delta_0)$. Apply (5) to $p_3$ with $u=c$,
  $U\asymp cx/m\ge X^{1/4}$, splitting at dyadic boundaries
  if needed. In a nonprincipal induced character replace the
  character on $p_3$ only, bounding the other factor by one.
  Since the prime pair multiplicity is at most two, summing
  $1/m$ gives a total $O(\delta_0 x L^{-169})$. The replacement
  and principal coprimality errors together are
  $O(Q^2(cx/z+1)L/\varphi(c))$ on the entire union. Indeed
  each $cr$ has boundedly many prime factors above $z$, and
  only products divisible by one of them matter.

  For $F\ge Q$ the large sieve bound per box, with upper
  endpoints $M,N$ and $MN\asymp cx$, is
  $$
       \ll L(MN/F+M\sqrt N+N\sqrt M+F\sqrt{MN}).
  $$
  Since $F\le cD$, the expression inside the parentheses
  divided by $x$ is
  $O(X^{\eta-\tau}+X^\eta x^{-.145}+X^{3\eta/2}x^{-\sigma})
   =O(X^{-\rho/2})$.
  There are $O(\delta_0^{-2}L^{52})$ boxes. Even allowing
  the $O(L)$ conductor ranges, the result is
  $O(\delta_0 x L^{-10})$ since $3\epsilon<\rho/2$.

For the main term in the switched count, use (4) at conductor one
on each original $p_3$ interval. Its lower endpoint exceeds $z$
by the factor ranges. The prime reciprocal integrals are as in
[the large multiplier calculation](chen-large-uniform.md#3-sieve-with-one-prime-omitted)
with slope logarithms $\ln c/\ln x,\ln d_*/\ln x\le 2\eta$.
The factor $H/(cd_*)$ replaces the long parameter length.
No sieve prime is omitted. The same strict numerical margin
holds for small $\eta$ by continuity, and the square overcount
$O(cx/z+\sqrt{cx})$ is negligible. Finally, for a smaller factor
$\ell\in(X^{1/2-\delta},2\sqrt X]$ the progression length
$H/(cd_*\ell)$ is $\gg X^{.49}$. The
[two-form upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
on $p$ and $w/\ell$ costs $O(H/(cd_*\ell L^2))$ since the odd
prime factors of $cd_*\ell$ have bounded reciprocal sum. The
reciprocal sum over such primes $\ell$ is $O(\delta)+o(1)$.
Choose $\delta$ sufficiently small, with the multiplier exponents
sufficiently small also for the hierarchy in the gcd construction.
This proves (6) with the asserted lower count.

## 4. Filtering and summing

We can impose the predecessor band
$|v_2(P_{n-1})-a|\le C_1 b$ and the two middle valuation bands
while preserving $\gg H/(cd_*L^2)$ centers per multiplier choice.

For the predecessor use the [individual center argument](chen-dense.md#the-individual-centers)
with the [conditional record comparison and omitted-prime estimates](chen-typical.md#1-a-typical-set-for-individual-centers).
Here are the length checks for the replacement of $X$ by $H$
in its counts. The parameter length is $\gg X^{1-\epsilon-\eta}$,
and all the small record moduli cost $X^{o(1)}$. The two rough
candidate forms still have determinant of magnitude one and
survival product $\asymp L^{-2}$. At marks in
$(\exp((\ln B)^2),X^{1/B^6}]$ omit the divisors of $cd_*$,
whose logarithm is $O(L)$ as required by the coupling.
Odd divisors from $cd_*$ at $n-i$ come only from primes of
$i(i+1)$, for $1\le i\le 1+\lfloor3B\rfloor$.

The power-of-two restriction costs $X^{o(1)}$ in progression
length and a squarefree modulus through $X^{.3}$ leaves
$\gg X^{.69}$ parameters. For a large prime $p_0>X^{.1}$
write $n-i=m_0p_0$ with $m_0\le3X^{.9}$. The available interval
for $p_0$ has length $H/m_0$. After imposing the progression
of step $cd_*/(m_0,cd_*)$ and the extra congruence
$p_0\equiv1\bmod 2^{\lfloor(\ln B)^2/50\rfloor}$, the parameter
length when compatible is still $\gg X^{.09}$. Thus the
three-form upper sieve there gives the same bound with $H$ in
the numerator. These estimates allow the discarded mass to be
arbitrarily small relative to $H/(cd_*L^2)$ by taking $C_1$
large, as the comparison with the penalized minimum is unchanged.
In particular $C_1$ may be fixed before the parameter $C$ in
[the multiplier valuation band](chen-dense.md#2-sampling-the-multipliers).

For the [middle valuations](chen-frequency.md#the-two-middle-valuations),
write $w=\ell q$, where $\ell=1$ or the smaller prime.
The two prime forms have steps $d_*\ell,c$. Even after imposing
$p$ or $q$ congruent to one modulo $2^{\lfloor b/5\rfloor}$,
the progression when compatible has length $\gg X^{.48}$.
The same upper sieve and prime reciprocal bounds therefore
delete only $o(H/(cd_*L^2))$ centers for which $p$ or a prime
factor of $w$ is one modulo this power of two.

The tests defining the surviving centers do not depend on $I$.
The representation is unique by the separated factor sizes.
Sum over the three auxiliary primes, each with reciprocal
sum $\gg1$, then over the multiplier pairs in (2). This gives
the lower bound in (1), and in fact $\gg H\mathcal P/L^2$
centers per retained group. For the upper bound apply
[the low valuation count](chen-frequency.md#4-counting-sites-with-two-low-valuations)
on $I$ with offsets $0,1$. The rounding errors still save a
fixed power because its CRT moduli and number of terms are
$X^{o(1)}$. More generally the same proof gives $O(H/b^r)$
for $r\le4$ distinct offsets of size $B^{O(1)}$ with the
specified low valuations. All estimates use the same choices
at scale $X$, so no union bound over intervals is needed.
