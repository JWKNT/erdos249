# Many forbidden residues alongside a cluster of primes

The [local-event transfer](maynard-transfer.md) approximates a
residue event with small absolute error. For a long list of forbidden
residues the event can be much rarer than that error. We obtain a
**relative** estimate by taking upper and lower inclusion-exclusion
bounds separately in bands of primes. We also allow an exceptional
real character in the original progression.

## 1. Setting and conclusion

Fix $r\ge2$ and take $k$ sufficiently large in terms of $r$.
Fix distinct positive integers $b_1,\ldots,b_k$ and a constant $C$.
Set
$$
 L=\ln X,\qquad T=c\sqrt L,\quad Z=T\ln L,\quad Y=e^{8T},
 \quad X^{.999}\le x\le X^{1.001}.
$$
Here $c>0$ is sufficiently small in terms of the fixed data.
Put $H=1000k^2$, $J_0=10H$ and use the list $\mathcal D$ and
possible small exceptional conductor $d_*$ of
[the progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
at scale $X$. Write $\chi_*$ for its primitive real character if present.

Suppose $W\le X^{.0005}$ contains all primes through $Z$,
$v_2(W)\le3$, $0\le t_0<W$, and
$$
 f_i(v)=b_i(t_0+Wv)+1=\alpha_i v+\beta_i,
 \qquad (\beta_i,W)=1.
$$
Assume for each $i$ that every $d\in\mathcal D$ satisfies
$d/(d,\alpha_i)>L^{J_0}$, with one exception allowed.
If $d_*\mid W$, we allow it provided $\chi_*(\beta_i)=-1$ for all $i$.

Use the interval $x\le v<(1+1/20)x$. At every prime
$Z<p\le Y$ outside $W$, avoid the $k$ roots of the forms and
an additional $0\le j_p\le CT$ distinct classes disjoint from
the roots. Define
$$
  \mu=\prod_{Z<p\le Y,\ p\nmid W}\left(1-\frac{j_p}{p-k}\right),
  \qquad \mathcal N=\mu\left(\frac W{\varphi(W)}\right)^k\frac{x}{L^k}.
$$
The roots are distinct since $p$ exceeds the fixed $b_i$ and
their nonzero differences. We have $\mu\ge\exp(-O(T\ln L))$.

There are $\gg\mathcal N$ parameters avoiding the indicated classes
with at least $r+1$ prime forms, **every** form free of prime divisors
through $X^\rho$ for some fixed $\rho>0$, and
$$
                         v_2(\varphi(f_i(v)))\le B              \tag{1}
$$
for every $i$, with $B$ fixed independently of $X,W,x,t_0$ and
the additional classes.

## 2. The progression and the exceptional sign

Apply [Maynard's Proposition 6.1](https://arxiv.org/pdf/1405.2593#page=7)
with all the integers in this interval, all primes, his $B=1$,
$\theta=.002$ and coefficient exponent two.
The estimates [in (3)–(4) of the progression argument](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
apply with the upper endpoint changed from $2x$ to $1.05x$.
In the sharp interval proof one smooths the shorter indicator
with the same boundary width. Its Mellin bounds and rounding errors
are unchanged. The zero-density input there is
[Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17).

If $d_*\mid W$, retain the simple exceptional zero $\beta_*$ in the
main term. More explicitly, in the notation of that estimate use
$$
 I=\int_{\alpha_i x+\beta_i}^{1.05\alpha_i x+\beta_i}
        \frac{dt}{\ln t},\qquad
 I_*=\int_{\alpha_i x+\beta_i}^{1.05\alpha_i x+\beta_i}
        \frac{t^{\beta_*-1}}{\ln t}\,dt .
$$
In the explicit formula for the character $\chi_*$ add $I_*$ back
to the error sum $R(\chi_*)$. Its smoothing cost is
$O(\alpha_i x X^{-1/20}/L)$ since $t^{\beta_*-1}\le1$.
All other zeros at this conductor, including those of the other
primitive characters, are outside the listed box, by
[uniqueness in the zero-free region](https://arxiv.org/pdf/2108.10878v2#page=1).
Thus the second estimate in (4) there includes this adjusted error
as well as the characters off the list. In the orthogonality step,
the induced character occurs once modulo $\alpha_i q$ and has
value $\chi_*(\beta_i)$ at every class $\alpha_i u+\beta_i$
coprime to $\alpha_i q$. The main term for such a class is now
$$
                  \frac{I-\chi_*(\beta_i)I_*}{\varphi(\alpha_i q)}
                  =\frac{I+I_*}{\varphi(\alpha_i q)} .
$$
Otherwise use just $I$ in the numerator. The other listed
conductors have the same divisor savings as before. This proves
the summed progression estimate with error $O_H(x L^{-H})$ in
both cases. Taking $q=1$ and then using
$\sum_{q\le x^\theta}\varphi(\alpha_i)/\varphi(\alpha_i q)\ll L$
gives Maynard's prime progression hypothesis, with normalized
prime density at least $1/2$ relative to the interval cardinality
$\sim x/20$. The integer conditions are immediate.
Admissibility follows from the fixed units at primes dividing $W$
and $p>k$ elsewhere.

In the notation of [the transfer proof](maynard-transfer.md#4-summable-twists)
the bound $\sum_{f\le X^{.01}}\sum_\chi^*|\mathcal P_i(\chi)|\ll1$
holds without removing the exceptional character. We use
$\mathcal P_i(\chi)$ normalized by $L/(\alpha_i x)$ on the
shortened prime interval. This bound suffices since all model
primes now exceed $Z$.

## 3. Relative polynomial estimates

Use the model primes $Z<p\le Y$, $p\nmid W$. Let $I_0$ denote
avoidance of the form roots there, $F$ avoidance of the extra
classes, and $G=I_0(F-\mu)$. We use two product measures as in
[the earlier approximation](maynard-transfer.md#3-approximation-of-local-records).

* In the integer model $v$ is uniform at each prime.
* In prime model $i$ the values $f_i(v)$ are uniform units at
  each prime, which excludes precisely one root there.

In either model write $\pi=\mathbb E I_0$. The probability of
$I_0F$ is $\pi\mu$, so $\mathbb E G=0$. Also $\pi\gg L^{-k}$ by
Mertens' theorem.

For either avoidance event $A=I_0$ or $I_0F$, there are polynomials
$P_A,E_A$ in residue indicators such that
$$
       |A-P_A|\le E_A,\qquad
       \mathbb E E_A\ll e^{-3T}\mathbb E A                       \tag{2}
$$
in both models. Each expanded monomial uses a squarefree modulus
at most $X^{.001}$.

Indeed divide the primes into bands
$8T/2^{j+1}<\ln p\le 8T/2^j$, truncating the last at $Z$.
In a band the sum of the hit probabilities is at most $C_1T$ by
Mertens, each hit probability is $o(1)$, and survival has probability
at least $e^{-2C_1T}$. At an even order $m$ just above $C_2T$ take
the Bonferroni upper polynomial $U_j$ for no hits, and the preceding
odd lower polynomial $V_j$. Their difference counts $m$-subsets of
hits. Its expectation is at most
$(eC_1T/m)^m\le e^{-(2C_1+5)T}$ for $C_2$ sufficiently large.
Use
$$
       P_A=\prod_j U_j,\qquad
       E_A=\sum_j (U_j-V_j)\prod_{l\ne j}U_l .
$$
The pointwise bound follows by telescoping with nonnegative upper
bounds. Independence of bands proves (2) since there are $O(\ln L)$
bands. Each monomial has log modulus at most $16mT$, giving the
claimed cutoff for sufficiently small $c$.

For $G$ subtract $\mu P_{I_0}$ from $P_{I_0F}$ and add the
corresponding errors. The expectation of its error polynomial is
$O(e^{-3T}\mu\pi)$. Consequently all additive Fourier coefficients
in the integer model, or multiplicative coefficients in prime
model $i$, of the error polynomial and of the difference from $G$
are bounded in absolute value by this same quantity. The
approximating polynomials have at most $O(X^{.002})$ characters
since there are at most $q$ per conductor $q\le X^{.001}$.
These estimates also apply to $I_0$ alone with $\mu$ replaced by one.

## 4. Passing the event through the weights

Use the weights $w_v$ and the sum in
[Maynard (6.2)–(6.10)](https://arxiv.org/pdf/1405.2593#page=8),
with threshold $r$. Put $W_0=\sum w_v$ and
$$
 Z_v=\sum_i 1_{\mathbb P}(f_i(v))-r
          -k\sum_i\sum_{p<x^{\rho_0},\ p\mid f_i(v)}1 .
$$
For large fixed $k$ and sufficiently small fixed $\rho_0>0$,
$\sum_v w_v Z_v\gg W_0$ by Section 2. The singular series is
$\asymp (W/\varphi(W))^k$, since all local root counts outside
$W$ are $k$. Hence
$W_0\asymp (W/\varphi(W))^k xL^k$ by Proposition 6.1.
It suffices to show $\sum_v w_v Z_vG(v)=o(\mu W_0)$.
In fact $\mu+G$ is nonnegative and equals $F$ wherever $Z_v>0$,
since then all forms are rough.

Use [the expansion (4)–(5)](maynard-transfer.md#2-the-positive-sum-and-its-expansion).
On $I_0$, the weight is a sum of progression indicators with
coefficients $c(D,u)$, $D\le x^{2\theta/3}$, and all primes of $D$
outside $W$ and above $Y$. The small prime cutoffs in the weights
are automatic since $W$ contains all primes through $Z$. In particular
$$
 \sum_{D:\ d\mid D}\sum_u\frac{|c(D,u)|}{\varphi(D)}
                         \ll L^{O_k(1)}d^{-1/2}.
$$
On any progression of step $d$ coprime to the model primes,
restricted to the interval in $v$, the sum of $G$ is
$$
                O(e^{-3T}\mu x/d+X^{.004}).                     \tag{3}
$$
Indeed the constant coefficient is bounded by (2), and each
nonconstant additive character contributes $O(X^{.001})$ by
complete periods. Apply this to the approximant and its error.
For $I_0F$ the corresponding main term is the progression length
times $\pi\mu$, with error $O(e^{-3T}\pi\mu x/d+X^{.004})$.
Summing (3) against the expansion gives $o(\mu W_0)$ for the
integer term and for the small-factor penalty. In the latter,
primes through $Y$ do not contribute, while each larger prime
adds at most one class of step $[D,p]$. Summing the first error
costs at most an extra factor $O(L+\omega(D))$ per $D$ and
the rounding errors together are
$O(X^{.004} x^{2\theta/3+\rho_0}L^{O_k(1)})$.

For the prime terms use
[the character expansion (9)–(10)](maynard-transfer.md#5-factoring-out-the-maynard-divisors)
with the model primes above. We specify the estimates because $\mu$
can be smaller than every $e^{-AT}$ for fixed $A$. In prime model
$i$ let $G'$ denote $G$ or $I_0$ and $\lambda$ denote $\mu$ or
one, respectively. Every coefficient of $G'$ has magnitude at
most $2\lambda\pi$. Every nonconstant coefficient is
$o(\lambda\pi)$ uniformly. Indeed, at a nonprincipal component
modulo $p$ sum the character by complement over the allowed units.
The ratio to the surviving mass is at most
$(k+CT)/(p-k-CT)=o(1)$. Apply this separately to $I_0F$ and $I_0$.

More explicitly, the prime sum $\sum_v w_v 1_{\mathbb P}(f_i(v))G'(v)$
times $L\varphi(\alpha_i)/(\alpha_i x)$ equals
$$
 \sum_{D,u}'\frac{c(D,u)}{\varphi(D)}
 \sum_{\xi,\zeta,\chi}
   \overline{\xi(\beta_i)\zeta(f_i(u))}
   \widehat{G'}(\chi)\mathcal P_i(\xi\zeta\chi)
       +O(\lambda e^{-3T}L^{O_k(1)}).                          \tag{4}
$$
The prime on the sum restricts to $(f_i(u),D)=1$.
The characters are modulo $\alpha_i$, modulo $D$, and on the
model primes with conductor $\le X^{.001}$ respectively. For
fixed $D$ these prime supports are disjoint, so primitive products
are distinct and have conductor $\le\alpha_i D X^{.001}<X^{.01}$.
Thus (2) and the summable twist bound in Section 2 give the
displayed error, first for the error polynomial and then for
replacing the approximating coefficients by the true ones.

For $\zeta$ nonprincipal, its conductor is determined by the
primitive product after removing the components on $W$ and the
model primes. It divides $D$ and exceeds $Y$. Thus the divisor
bound on $c(D,u)$ and summable twists bound this contribution by
$O(\lambda\pi L^{O_k(1)}Y^{-1/2})$.
For principal $\zeta$ retain the signed factor
$\Gamma_i=\sum_{D,u}' c(D,u)/\varphi(D)$. It multiplies
$$
 \widehat{G'}(1)\frac{L\varphi(\alpha_i)}{\alpha_i x}
                 \#\{v:f_i(v)\text{ prime}\}
                       +o(\lambda\pi).
$$
Here summable twists and the nonconstant coefficient bound suffice
even in the exceptional case. The normalized count is bounded below.
Taking $G'=I_0$ first, the original prime sum is at most $W_0$,
so $|\Gamma_i|\pi\alpha_i x/(L\varphi(\alpha_i))\ll W_0$.
Now take $G'=G$. Its constant coefficient is zero, giving the
desired $o(\mu W_0)$ estimate for the prime sum.

It follows that $\sum w_v Z_v(\mu+G)\gg\mu W_0$. Positive terms
have $r+1$ or more prime hits and all forms free of prime divisors
through $X^\rho$ for $\rho=\rho_0/2$. Each such term is
$O_k(L^{2k})$ by (6.3) of Maynard. This gives the required lower
bound before (1).

## 5. Bounded valuations

We need a uniform upper bound on the count satisfying $I_0F$ and
roughness, in any one progression modulo $d\le X^{.51}$ whose
odd prime factors exceed $X^\rho$. This count is
$$
                            \ll \mathcal N/d.                    \tag{5}
$$
Use [the elementary upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
in the progression parameter, sieving out the $k$ roots at all
$Y<p\le X^\kappa$ outside $W$, with $\kappa<\rho$ sufficiently
small depending on $k,\rho$. Use sieve weights supported through
$X^{.005}$, choosing $\kappa$ so that the mean log divisor in that
proof is below $.002 L$. For each pair of sieve divisors, apply
the $I_0F$ version of (3) for each class modulo their lcm times $d$.
For the **upper bound** use the polynomial $P_{I_0F}\ge I_0F$
from Section 3 multiplied by the nonnegative square of the sieve
sum. This makes the constant coefficient exactly the same in each
class, namely $\pi\mu(1+O(e^{-3T}))$. Thus the signed main terms
combine exactly as in the elementary sieve. The total error from
nonconstant terms and rounding is $O(X^{.004+6\cdot .005})$
by the same crude divisor weight bound. This is negligible since
$\mu=X^{-o(1)}$. The upper main term is
$$
 \ll \frac{x\mu}d
      \prod_{p\le X^\kappa,\ p\nmid W}(1-k/p)
 \ll \frac{x\mu}d\left(\frac{W}{\varphi(W)L}\right)^k
$$
by Mertens, proving (5).

For large fixed $b$ discard any rough solution having $p\mid f_i$
with $p\equiv1\bmod 2^b$. For $X^\rho<p\le\sqrt X$ apply (5)
to the single class modulo $p$ if it exists. The cost is
$O(2^{-b}\mathcal N)$ by the prime number theorem in fixed
progressions and partial summation. For $p>\sqrt X$ write
$f_i=pw$ with $w\le X^{.503}$ eventually. The condition
$f_i\equiv w\bmod 2^b w$ gives at most one class modulo
$2^b w/(2^b,\alpha_i)$ since $(w,\alpha_i)=1$.
Here $v_2(\alpha_i)\le3+v_2(b_i)$ and $w$ has no prime
factors through $X^\rho$. Apply (5) again and use
$$
       \sum_w 1/w\le
           \prod_{X^\rho<p\le X^{.503}}(1-1/p)^{-1}\ll_\rho1
$$
over possible $w$. This costs another $O(2^{-b}\mathcal N)$,
with constants independent of $b$ for $X$ large depending on it.
Take $b$ large enough to retain a fixed positive fraction across
all $k$ forms. Each form has $O_\rho(1)$ distinct prime factors,
all odd. Summing $v_2(p-1)<b$ gives (1).
