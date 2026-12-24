# Chen's sieve with larger smooth multipliers

Write $L=\ln X$, $B=\ln L$ and $P^+(m)$ for the greatest prime
factor of $m$, with $P^+(1)=1$.

**Theorem.** Fix $0<\delta<1/10$. There is a fixed $\eta>0$
such that at every sufficiently large scale $X$ one can set aside
at most **one odd prime** $p_*=p_*(X)$, tending to infinity when
present. The same prime works for every pair of coprime positive
integers $c,d$ of opposite parity satisfying
$$
        c,d\le X^\eta,\qquad P^+(cd)\le X^{\eta/B},
        \qquad p_*\nmid cd .                                   \tag{1}
$$
Uniformly for every such pair the number of $n\in[X,2X]$ with
$$
         n=cp,\quad n+1=dw,\quad p\ \text{prime},
$$
where $w$ is prime or a product of two distinct primes, all its
prime factors exceeding $X^\delta$, is
$$
             \gg_\delta \frac{X}{cdL^2}\mathfrak S(cd),
      \qquad \mathfrak S(h)=
            \prod_{\substack{\ell\mid h\\\ell>2}}
                           \frac{\ell-1}{\ell-2} .             \tag{2}
$$
Products indexed by $\ell$ are over primes. We can choose $\eta<\delta$.
The same conclusion holds on any fixed proportional subinterval
of $[X,2X]$, with the constant allowed to depend on its relative length.

In particular the estimate is individual in the two multipliers,
including the case $c,d\le\exp(C L^{.55})$ for fixed $C$, with no
smoothness requirement in that range. No condition on the number
of prime factors is needed. For a family built from a pool of
primes, remove $p_*$ before forming products. We do not claim
uniformity for multipliers containing the exceptional prime.
The argument also removes its multiples from the **sieve moduli**.

We extend [the polylogarithmic proof](chen-uniform.md) using
[Banks–Freiberg–Maynard, Lemma 4.1](https://arxiv.org/pdf/1404.5094#page=7).
The small-conductor argument parallels the [sharp interval
estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
The switched three-prime estimate needs a separate treatment.

## 1. The smoothness restriction and character sums

Fix $0<\kappa<.001$ sufficiently small and put
$$
       Q=X^\kappa,\qquad P=Q^{2/\ln\ln Q}.
$$
Banks–Freiberg–Maynard's lemma with parameters $Q,P$ states that
among primitive characters of conductor $f\le Q$ with $P^+(f)\le P$
there is at most one with a zero in
$$
 \Re s>1-\frac{c_0}{\ln P},\qquad
 |\Im s|\le\exp\left(\frac{\ln P}{\sqrt{\ln Q}}\right)
$$
for an absolute $c_0>0$. If present it is real with
$P^+(f)\gg\ln\ln Q$. Use this largest prime as $p_*$.
Thus $p_*\le P=X^{o(1)}$. If absent, omit all $p_*$ conditions.
Choose $\kappa$ so small that the region contains
$$
         (1-\Re s)L\le1000 B,\qquad |\Im s|\le L^{1000}.
$$
This is possible since $L/\ln P\sim B/(2\kappa)$.
Call $f\le Q$ good if $P^+(f)\le P$ and $p_*\nmid f$.

For $X^{1/4}\le U\le 4X$ and any subinterval $I\subset[U,2U]$
put
$$
 R_I(\chi)=\sum_{p\in I}\chi(p)
      -\mathbf1_{f=1}\int_I\frac{dt}{\ln t}
$$
for a primitive character of conductor $f$. Uniformly,
$$
 \sum_{f\le Q}\sum_\chi^* |R_I(\chi)|\ll U/L,\qquad
 \sum_{f\ \mathrm{good}}\sum_\chi^* |R_I(\chi)|\ll U L^{-180}. \tag{3}
$$
The star restricts to primitive characters at the indicated
conductor, and $p$ in this formula is prime.

For details smooth $1_{I/U}$ by convolution with a fixed smooth
nonnegative bump of integral one scaled to radius $\Delta=X^{-.005}$.
Divide by $\ln(Uv)$ at the argument $v$. The Mellin transform
$W(s)$ of this weight satisfies, for $-1/2\le\Re s\le2$,
$$
     W(s)\ll L^{-1}(1+|\Im s|)^{-1}
                          (1+\Delta|\Im s|)^{-4}
$$
by one or five integrations by parts, since the $j$th derivative
has integral norm $O_j(\Delta^{1-j}/L)$ for $j\ge1$.
Smoothing and introducing prime powers cost
$O(Q^2(\Delta+U^{-1/2}L^2))$ after dividing by $U$ and summing
over all the characters. By the [smoothed explicit formula and
local zero count](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
the remaining normalized errors are bounded by the sum of
$|U^{\rho-1}W(\rho)|$ over nontrivial zeros, up to
$O(Q^2 U^{-1}L^2)$ from the shifted line and the residue at zero.
Zeros of real part below $1/2$ cost $O(Q^2 U^{-1/2}L^2)$, and
heights above $T_0=X^{.01}$ cost
$O(Q^2 L^2(\Delta T_0)^{-4})$. All are power savings.

For the remaining zeros with
$j\le(1-\Re\rho)L<j+1$, the count over **all** the primitive
characters is $O(e^{.03(j+1)})$ by
[Klurman–Mangerel–Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
with exponent $5/2$, since $(Q^2T_0)^{5/2}\le X^{.03}$.
For the last strip take the larger of $1/2$ and the nominal
lower endpoint as the density parameter.
Each contributes $O(e^{-.25j}/(L(1+|\Im\rho|)))$.
This proves the first bound. For good conductors either
$j>1000 B-1$ or the height exceeds $L^{1000}$, proving the
second. The Riemann zeta function in the conductor-one term
also has this exclusion by the classical zero-free region.

Here is the form used below. Let $u$ be either multiplier and
$\eta<\kappa/10$. For $f\le Q$ put
$$
 A_u(f)=\sum_{r\le X,\ p_*\nmid r,\ f\mid ur}\frac1{\varphi(ur)}.
$$
Since $f\mid ur$ is equivalent to $f/(f,u)\mid r$,
$$
 A_u(f)\ll\frac{L}{\varphi(u)\varphi(f/(f,u))}.
$$
This uses $\varphi(ab)\ge\varphi(a)\varphi(b)$ and
$\sum_{r\le X}1/\varphi(r)\ll L$. A bad $f$ either has
$A_u(f)=0$ or $f/(f,u)>P$ because the prime factors of $u$
are at most $X^{\eta/B}<P$. Since $P$ exceeds every fixed power
of $L$, (3) and $v/\varphi(v)\ll\ln(2v)$ give
$$
        \sum_{f\le Q} A_u(f)\sum_{\chi}^*|R_I(\chi)|
                      \ll (U/u)L^{-170}.                        \tag{4}
$$
In particular no loss of a factor $u$ is incurred for these
conductors.

## 2. The distribution estimates in Chen's argument

Use the notation of [Sections 1–2 of the base proof](chen-uniform.md#1-linear-forms-and-local-densities)
including
$$
 x=\lfloor X/(cd)\rfloor,\quad P(t)=dt+p_0,\quad W(t)=ct+w_0,
 \quad d w_0-cp_0=1,\quad
 z=x^{1/10},\quad y=x^{1/3-\epsilon},\quad D=x^{1/2-\epsilon}.
$$
Here $P(t)$ is the affine form, whereas $P$ without an argument
denotes the bound in Section 1. Take a small fixed $\epsilon>0$
for which the limiting numerical margin in the base proof is
positive. We require $\eta<\min(\kappa,\epsilon,.01)/100$,
with further smallness conditions below. The interval $J$ of
parameters has length $\asymp x$.

We prove the estimates (3) and (5) of that proof with error
$O(x L^{-10})$ after restricting the moduli $r$ to $p_*\nmid r$.
The local densities and the reduced classes are unchanged. It
suffices to estimate discrepancies in reduced classes modulo $ur$,
$1\le r\le D$, with $u=d$ for primes and $u=c$ for the switched
products. Each modulus occurs once.

### 2.1. Primes

All primes in $P(J)$ exceed $dD$. Expand a class by characters,
with the integral main term, and group by primitive conductor $f$.
The range $f\le Q$ contributes $O(xL^{-170})$ by (4) with
$U\asymp dx$, splitting the interval into a bounded number of
pieces if necessary. For $f>Q$ we can allow all moduli $q\le dD$ when
bounding the sum of the weights by
$$
        \sum_{q\le dD,\ f\mid q}\frac1{\varphi(q)}
           \ll \frac{L}{\varphi(f)}.
$$
By [Vaughan's mean value inequality, Akbary–Hambrook, Theorem 1.2](https://arxiv.org/pdf/1309.2730#page=2)
and partial summation, a dyadic range $F<f\le 2F$ contributes
$$
   \ll L^6\big(U/F+\sqrt U F+U^{2/3}F^{1/2}+U^{5/6}\big).
$$
The prime powers removed in partial summation cost
$O(F\sqrt U L^4)$ in this bound. Since $Q\le F\le dD$,
$U\asymp dx$ and $d\le X^\eta$, every term saves a fixed power
relative to $x$. In particular the first two ratios to $x$ are
$O(X^{\eta-\kappa})$ and $O(d^{3/2}x^{-\epsilon})$.
This proves the required prime estimate.

### 2.2. Switched products

Use the exact multiplicities $b_j(v)$ of (4) in the base proof.
Write $v=mn$ with $m=p_1p_2$, $n=p_3$. Both factors are between
$x^{.29}$ and $x^{.71}$ and $mn\asymp cx$. As there, partition into
boxes with side ratios $1+L^{-25}$. Boundary boxes contribute
$O(x L^{-23}+D)$ to the discrepancy sum. Indeed their products
occupy intervals of total length $O(cx L^{-25})$ about the two
endpoints, with multiplicity at most six. Sum the class bounds
by length divided by $cr$ plus one, and use
$\sum_{r\le D}1/\varphi(cr)\ll L/\varphi(c)$ for the main terms.

There are $O(L^{52})$ interior boxes. On one with upper
endpoints $M,N$, let $\alpha_m$ count allowed pairs and $\beta_n$
be the prime indicator, each restricted to the box. We have
$MN\asymp cx$, $0\le\alpha_m\le2$. Compare with the full box
total divided by $\varphi(cr)$, using the principal character
for the main term. Omitting the coprimality restriction from that
term costs $O((cx/z+1)L/\varphi(c))$ over the moduli, since
each $cr$ has only boundedly many prime divisors $\ge z$.

For nonprincipal characters induced by $f\le Q$, replacing the
induced by the primitive sums costs at most
$$
              O(Q^2(cx/z+1)L/\varphi(c))
$$
on the box by the same argument. This is a power saving.
The resulting contribution is $O(xL^{-170})$ by (4) on the prime
variable, bounding the other factor by $2M$. Here $N/2\ge X^{1/4}$
for large $X$.

For $f>Q$, write the modulus as $fs$ and retain the restriction
that both variables be coprime to $s$. Drop the conditions
$c\mid fs$, $p_*\nmid fs$ in the upper bound after taking
absolute values. Exactly as in (6) of the base proof, apply the
[multiplicative large sieve, equation (12)](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)
at each fixed $s$. Including the character weights, the contribution
of $F<f\le2F$ summed over $s$ is
$$
       \ll L\left( MN/F+M\sqrt N+N\sqrt M+F\sqrt{MN}\right).
$$
Since $Q\le F\le cD$, $MN\asymp cx$, this again saves a fixed
power relative to $x$. This proves the switched estimate after
summing over all the boxes.

## 3. Sieve with one prime omitted

Omit $p_*$ from all sieving products. Formally replace a sifted
integer $m$ by $m/p_*^{v_{p_*}(m)}$, retaining its weight and
setting its local density at $p_*$ to zero. Divisibility by
other primes is unchanged, and remainders at squarefree moduli
containing $p_*$ vanish. In particular the summation
over primes $z\le p<y$ in the middle term of the Chen combination
does not meet $p_*$ since $p_*<z$. Thus every nonzero remainder used in
the base proof has modulus coprime to $p_*$, including those at
level $D/p$ multiplied by $p$. Apply the same linear sieve
[Matomäki–Shao, Lemma A.1](https://arxiv.org/pdf/1512.03213#page=30),
with the same reduction to cutoff $\sqrt{D/p}$ if $D/p<z^2$.
At every cutoff used, omitting $p_*$ multiplies both $V_i$
and the right side in (2) of the base proof by the common factor
$(p_*-1)/(p_*-2)=1+O(1/p_*)$ when the exceptional prime exists.
Indeed $p_*\nmid cd$, $cd+2<\sqrt{D/y}=x^{1/12}$ and $P=x^{o(1)}$.
This common factor cancels in the normalized sieve bound.

Here are the numerical changes when the multipliers can reach a
small power of $X$. Write $\lambda_i=\ln i/\ln x$ for $i=c,d$,
so $0\le\lambda_i\le 2\eta$. In using (9) of the base proof
normalize by $|J|V(z)/\ln x$. The first two terms have the
additional common factor $1/(1+\lambda_d)$, up to $o(1)$,
because $\ln P(t)=(1+\lambda_d)\ln x+O(1)$. In the last term,
replace the integrals $\delta_j$ by
$$
       \iint_{\mathcal R_j(\lambda_c)}
          \frac{da\,db}{ab(1+\lambda_c-a-b)} .
$$
The regions are those of (7) of the base proof with the upper
bound for $b$ replaced by $(1+\lambda_c-a)/2$ and, in the
second region, the upper bound for $a$ replaced by
$(1+\lambda_c)/3$. Indeed $\ln W(2x)=(1+\lambda_c)\ln x+O(1)$,
and the count of $p_3$ for each pair uses
$\ln(W(t)/(p_1p_2))=(1+\lambda_c-a-b)\ln x+O(1)$.
The prime number theorem and prime reciprocal Riemann sums apply
uniformly, since all variables stay bounded away from zero and the
regions have a bounded number of straight edges. The altered integrals
are continuous at zero. Thus the strict numerical margin established
in the base proof remains positive on choosing $\eta$ sufficiently
small after $\epsilon$. Also $zy^3>W(2x)$ and $z>X^\delta$ for
these choices, decreasing $\eta$ in terms of $\delta$ as needed.

It remains to remove the possible exceptional-prime multiples
from the lower bound. The only positive contributions of this
kind come from parameters with $p_*\mid W(t)$, $P(t)$ prime,
and $W(t)$ free of all other primes below $z$. They lie in a
single progression modulo $p_*$, of length $\asymp |J|/p_*$.
On this progression apply the elementary [two-form upper
sieve](chen-collision.md#2-the-one-dimensional-sieve) to
$P(t),W(t)$ through $x^\sigma$ for a sufficiently small absolute
$\sigma<.1$, skipping $p_*$. The proof only tests avoidance of
small prime divisors. At each prime other than $p_*$ the number
of roots is one if the prime divides $cd$ and two otherwise,
as the progression step is invertible there. The proof by
Bonferroni blocks gives a constant times the **actual** product
of survival probabilities, with error $O(x^{1/2})$ by choosing
$\sigma$ small enough. This product is
$\ll\mathfrak S(cd)/(\ln x)^2$ by Mertens, since a single
root in place of two at an odd prime costs $(\ell-1)/(\ell-2)$,
and omitting $p_*$ costs $1+O(1/p_*)$. Consequently the number
to discard is
$$
   \ll \frac{|J|}{p_*(\ln x)^2}\mathfrak S(cd)+x^{1/2}
         =o\left(\frac{|J|}{(\ln x)^2}\mathfrak S(cd)\right).
$$
For the remaining terms the original Chen inequalities apply
unchanged, with possible square overcount $O(cx/z+\sqrt{cx})$,
also negligible. This proves (2).

## 4. A version using only the classical zero-free region

For $c,d\le X^{\eta/B}$ the same proof can use the classical
zero-free region and uniqueness at the lcm in place of
Banks–Freiberg–Maynard. Take $P_0=X^{2\eta/B}$ and call $f$
good if $f\le P_0$ and $p_*\nmid f$. By the
[zero-free region at the start of Thorner–Zaman](https://arxiv.org/pdf/2108.10878v2#page=1),
for $\eta$ sufficiently small there is at most one primitive
character of conductor $\le P_0$ with a zero satisfying
$(1-\Re s)L\le1000B$, $|\Im s|\le L^{1000}$. Indeed the lcm
of any two such conductors is at most $P_0^2$. This character,
if present, is real. Its conductor goes to infinity by the
fixed-modulus zero-free region, and being a fundamental discriminant
in absolute value is squarefree away from two with two-part
at most eight. Its largest prime factor therefore tends to
infinity. Use that prime as $p_*$. When $A_u(f)>0$ and
$f$ is bad we now have $f/(f,u)\ge P_0/u\ge X^{\eta/B}$,
sufficient for (4). The rest of the argument is identical.
This version alone covers $\exp(C L^{.55})$.
