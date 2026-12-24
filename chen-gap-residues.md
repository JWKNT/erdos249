# Residue bounds for a signed gap and its translates

Use the [fixed-walk sample](chen-fixed-walk.md#1-setup)
with one supply, one type and $Y=B^a$, where $L=\ln X$,
$B=\ln L$ and $a$ is a sufficiently large fixed constant.
Take any integer $1\le F\le B$. Write $M_0=X\mathfrak P/L^2$ and
$E_0=XG\mathfrak P^2/L^4$ as in the
[collision count](chen-gap-walk.md#2-a-family-of-strict-pairs).
Take $\asymp M_0$ centers, trimming if necessary.

Let $\lambda$ count **all ordered pairs** with equal $W$ and
equal rounding key, including the diagonal, with weight $F/E_0$
per pair. Here one can use $\lfloor4F\{T_n/2\}\rfloor$ for the
extra key. Send a pair $(n,v)$ to its signed gap $g=n-v$.
The upper bounds below actually allow all equal-$W$ pairs.
Write $\lambda^\circ$ for the restriction to $n\ne v$.
Let $\mu$ denote the uniform measure on the strict signed
pairs after [the separation of the two extra primes](chen-fixed-walk.md#4-the-measure-on-gaps)
by at least $\delta_2Y/F^2$, or on any further choice retaining
$\gg E_0/F$ ordered pairs. Thus $\mu\ll\lambda^\circ$ when
the rounding key is retained. One may orient the pairs first
and then choose either sign with equal probability.

## 1. An arbitrary residue

There is a fixed $\rho>0$ such that for $\sigma=\lambda^\circ$
or $\mu$, all $b\in\mathbb Z$, all integers $1\le m\le X^\rho$
and every fixed $\epsilon>0$,
$$
              \sigma\{g:m\mid g-b\}\ll_{\epsilon}F\,
                                    m^{-1+\epsilon}.          \tag{1}
$$
The diagonal adds exactly the mass at zero
$\ll F M_0/E_0\ll\exp(-cB^2/\ln B)$ when $m\mid b$.
This last bound follows from the
[supply surplus](chen-sums.md#3-two-supplies-with-coprime-odd-factors).
In particular $\lambda$ has mass $O(F)$, and by grouping
the centers into $O(FX/G)$ keys its mass is also $\gg1$.

**Proof.** To distinguish the gap from the gcd, write
$g_H=(H,H')$ in the [line calculation](chen-gap-walk.md#3-the-step-of-the-gap).
The off-diagonal exceptions $D_0=0$ or $t=t'$ cost
$O(X^{1-\delta_1})$ ordered pairs for some $\delta_1>0$
by the [fixed determinant and length estimates](chen-short.md#3-the-length-and-determinant-estimates)
with [the extra multiplier](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope).
This bound does not remove all equal choices of $\ell$.
Keep those as well on the remaining lines. No lower bound on
the gap slope will be needed. The common integer parameter $z$
has an interval of length $O(V)$ with
$$
     V=\frac{Xg_H}{GHH'}\asymp\frac{XGg_H}{cuc'u'tt'}
        \ge X^\delta,\qquad g=g_*+zD,\quad D=E/g_H\in\mathbb Z .
$$
Here $g_*$ is an integral intercept, $E=cutH'-c'u't'H$,
and the other notation is from the fixed-walk proof.
Take $\rho>0$ small enough that $X^\rho\le T_{\min}^{.1}$
for either type and $4\rho<\min(\delta,\delta_1)$.

If the residue condition is consistent it fixes one class
of $z$ modulo $r=m/(m,D)$, including $r=1$ if $D=0$.
On this progression use the [four-form upper sieve](chen-bounded-sums.md#3-fourier-estimate-on-one-line),
omitting all primes dividing $m$ in addition to those through
eight and the prime divisors of the original product $\Pi$ of
slopes and determinants. For primes retained by the sieve the
change of parameter is invertible. The four roots stay distinct
and the prime values at the desired points exceed the cutoff.
For some absolute $A$ put
$$
 S_A(n)=\prod_{p\mid n,\ p>8}(1+A/p)\qquad(n\ne0),
$$
with the product over primes. The resulting count on this
line is
$$
      \ll \frac{V}{rL^4} S_A(\Pi) S_A(m)+O(X^{\delta/4}).    \tag{2}
$$
Indeed, pad to length $O(V/r)$, which can be taken at least
$X^{\delta-\rho}$. Use the same Bonferroni bands with fixed
power cutoff sufficiently small for at most $X^{\delta/4}$
expanded terms. The independent mean is bounded by a constant
times the product of the survival probabilities, at most
$O(L^{-4} S_A(\Pi) S_A(m))$ by Mertens. Each expanded
progression costs $O(1)$ in rounding. There is no
dependence on the prescribed residue.

Use the [averaged divisibility estimate (5)](chen-fixed-walk.md#3-averaging-the-line-sieve-conditional-on-divisibility)
with the earlier-tuple mass $\mathbb E_*$ there. For every
$h\mid m$,
$$
 \mathbb E_*\sum_{t,t':\,h\mid E}
       \frac{g_H}{tt'}S_A(\Pi)\ll_{A,\eta} h^{-1+\eta}
                           \qquad(\eta>0).                     \tag{3}
$$
This applies also without extra-prime separation. In that
proof (5) precedes the deletion and permits $A_0=0$.
Its case $h=1$ gives $\sum V\ll E_0L^4$. Thus the normalized
errors in (2) sum to $O(FL^4X^{-3\delta/4})$. Together with
the earlier exceptions of normalized size $O(FX^{-\delta_1+o(1)})$
these cost $O(X^{-\rho})$.

For the main term use
$$
 (m,D)=\sum_{h\mid m,\ h\mid D}\varphi(h)
       \le\sum_{h\mid m,\ h\mid E}\varphi(h).
$$
This implication uses $E=g_HD$ and never cancels $g_H$
modulo $m$. Summing (2), dividing by $E_0$ and using (3)
bounds the main term by
$$
    \ll_\eta \frac{S_A(m)}m
         \sum_{h\mid m}\varphi(h)h^{-1+\eta}
        \ll_{\epsilon}m^{-1+\epsilon},
$$
by taking $\eta<\epsilon/3$ and using the divisor bound.
Restoring the normalization costs a factor $O(F)$ for either measure. This proves (1).

## 2. Singular factors

For every fixed $C,A,j>0$ and $\sigma=\lambda$ or $\mu$,
$$
       \sup_{|b|\le X^C}\int_{g\ne b} S_A(g-b)^j\,d\sigma(g)
                                      \ll_{C,A,j}F .          \tag{4}
$$
More generally, for arbitrary $b\in\mathbb Z$ truncate the
product to $p\le X^C$. Its moments are $O_{C,A,j}(F)$ even including
$g=b$, interpreting every prime as a divisor of zero.

First work off the diagonal. Enlarge $A$ to absorb the fixed
power $j$. Put $Z=\exp(\sqrt L)$. Expand the product through
$Z$ over squarefree divisors $m$. The expected contribution
for $m\le X^\rho$ is bounded using (1) at $\epsilon=1/2$ by
$$
        O(F)\prod_p(1+A p^{-3/2})=O_A(F).
$$
For the other terms the pointwise cost, without any
divisibility condition, is at most
$$
 X^{-\rho/\ln Z}\prod_{p\le Z}(1+A p^{-1+1/\ln Z})
     \ll_A e^{-\rho\sqrt L}L^{O_A(1)}=o(1).
$$
Up through $X^C$ the product itself is $O_{A,C}(L^{O_A(1)})$
pointwise. Its increase on inserting primes from $Z$ through
$\min(X^\rho,X^C)$ is at most this bound times
$A\sum_{Z<p\le X^\rho,\,p\mid g-b}1/p$. By (1) the latter
sum has integral $O(FZ^{-1/2})$. The primes between
$X^\rho$ and $X^C$, when present, cost only a bounded factor
by Mertens. This proves the uniform truncated assertion.
The diagonal adds $o(1)$ even under the pointwise bound,
by the size of its mass. For $|b|\le X^C$ and $g\ne b$
one may take cutoff $X^{C+2}$ to obtain the full product,
giving (4).

In particular one may substitute the sum or difference of
any fixed number of independent signed gaps, conditioning
on all but one and using the uniformity in the shift.
After normalizing the measures to probability laws,
Hölder also gives an $O(F)$ bound for every fixed product of such factors
with possibly overlapping sets of variables, each factor
having a coefficient $1$ or $-1$ on at least one independent
variable. Omit zero arguments for untruncated products.
For arbitrary unbounded $b$ the full product cannot be
bounded uniformly even off the diagonal. At any atom $g_0$
one could take $b-g_0$ to be a nonzero product of all primes
through an arbitrarily large cutoff.
