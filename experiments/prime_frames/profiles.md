# Prescribing the sizes and signs of the first shifts of a unit

**Precision update.** The [near-frequency count](precision.md) extends this theorem
to $0<c<0.6711763498\ldots$ with the same counts.

In the [three-column construction](three.md) take
$$
 x=2v,\quad y=2w,\quad p=v+w-3,\qquad
 F_j=\frac{\varphi(x+j)+\varphi(y+j)-\varphi(p+j)}2,
$$
where $v,w,p$ are prime. Then $F_0=1$. In the
[finite experiment](../dyadic_triples/README.md) the odd shifts
are positive in this orientation for an elementary reason.
Here we show they can eventually have **any prescribed signs**,
even with the midpoint constraint at lower precision.

**Theorem.** Fix a positive integer $d$, a positive integer $Q$
and $\epsilon>0$. Put
$$
 L_0=10(d+1),\qquad
 \delta_d=\frac1{16}\prod_{\ell\le L_0}
                           (1-1/\ell)
 \qquad (\ell\text{ always prime}).
$$
For every $\boldsymbol\tau\in[-\delta_d,\delta_d]^d$ we can
impose all the extra conditions
$$
       \left|\frac{F_j}{p}-\tau_j\right|<\epsilon,\qquad
       Q\mid F_j\qquad (1\le j\le d)                           \tag{1}
$$
on the $t=1$ case of the [three-column theorem](three.md).
Specifically, for any fixed
$0<c<\sqrt{2\theta(2-\theta)/(4-\theta)}$, $\theta=0.4736$,
and $m=\lfloor c\sqrt{\log_2 X}\rfloor$, at all large $X$ there
are at least
$$
             X^2\,2^{-3m^2/2-O(m\log m)}
$$
endpoint triples, each working at $\gg X/(\ln X)^3$ depths
$K\in[.59X,.72X]$. Their columns are in $[K+3,2K+2]$ and
$$
            \sum_{j=1}^K 2^{K-j} F_j\equiv 2^{m-1}\pmod{2^m}.
$$
Constants and thresholds may depend on all the fixed parameters.
The signs follow on choosing $\tau_j=\pm\delta_d$ and
$\epsilon<\delta_d$. Taking all targets zero gives simultaneous
smallness relative to the column size. This does not give exact
zeros or the quadratic modulus.

## 1. Prescribing local factors

Use the box $.42X\le v\le .425X$, $.045X\le w-v\le .055X$.
Let $D(n)=\varphi(n)/n$. We shall approximate the ratios
$$
     D(x+j),D(y+j),D(p+j)
       \quad\text{by}\quad
     2\delta_d+\tau_j,\ 2\delta_d+\tau_j,\ 4\delta_d          \tag{2}
$$
to accuracy $2\eta$ with $0<\eta<\min(\epsilon/10,\delta_d/10)$.
This suffices since $x+y=2p+6$, so the error in $F_j/p$ is at
most $(3+o(1))\eta+O_d(1/X)$.

Choose a sufficiently large fixed cutoff $Z$. We specify one
class of $(v,w)$ modulo $W=\prod_{\ell\le Z}\ell$. At each
$\ell\le L_0$ put $v=w=1$. Then the three prime forms
$v,w,p$ are nonzero and the partial products in (2) are each
at least $16\delta_d$.

For $\ell>L_0$ the $3d$ shifted forms $x+j,y+j,p+j$
and the three prime forms give distinct affine lines of
zeros modulo $\ell$, in three parallel families. Thus we may
either avoid all zeros or hit any chosen shifted line alone.
Indeed fewer than $\ell$ lines are involved, and a second
line cuts at most one point from the first. For each shifted
form assign a separate prime $\ell\equiv1\bmod 2Q$ large enough
to change its partial product by less than $\eta$. Such primes
exist by Dirichlet's theorem. This ensures divisibility of
each shifted totient by $2Q$.

Continue with separate blocks of unused primes, all exceeding
$\max(L_0,1/\eta)$. For each form, stop at the first time its
product falls below its target in (2). This takes finitely many
primes since $\sum_\ell 1/\ell$ diverges, and the overshoot
is less than $\eta$. At all other primes up to $Z$ choose
classes avoiding every line. We can increase $Z$ arbitrarily
after completing the blocks. The Chinese remainder theorem
now supplies the desired class. In this class the products
truncated at $Z$ approximate (2) to accuracy $\eta$.

## 2. Controlling the remaining prime factors

Let $\mathcal T$ be the pairs in our box and class for which
$v,w,p$ are prime. Put
$$
           H=\frac{X^2}{W^2(\ln X)^3}
                           \left(\frac{W}{\varphi(W)}\right)^3 .
$$
We have $|\mathcal T|\asymp H$ with absolute comparison constants
once $X$ is sufficiently large in terms of $Z$. In fact apply
[Green and Tao, Corollary 1.7 and (1.8)](https://arxiv.org/pdf/math/0606088#page=10)
after substituting our two fixed residue classes. The three
gradients are pairwise nonproportional. At primes dividing $W$
the local factors are $(1-1/\ell)^{-3}$ and at the remaining
primes they are $1+O(\ell^{-2})$, by pairwise independence
modulo $\ell$. The box has fixed positive area after scaling.

For any one shifted form $L$ and prime $Z<r\le X^{1/10}$,
$$
        \#\{(v,w)\in\mathcal T:r\mid L(v,w)\}\ll H/r,          \tag{3}
$$
uniformly with an absolute constant. Indeed the extra condition
gives $r$ classes modulo $r$ in two variables. In each resulting
class modulo $Wr$ enclose the original box in a fixed rectangle
of side lengths comparable to $X$, and put $Y=X/(Wr)$.
Sift the three prime forms by primes $\ell<z=X^\nu$ outside
$Wr$, with $\nu>0$ a sufficiently small absolute constant.
The excluded fraction is $g(\ell)=3/\ell+O(1/\ell^2)$.
For a squarefree product $h$ of sifting primes the number of
excluded classes for the simultaneous divisibilities is
$h^2 g(h)\le3^{\omega(h)}h$ by multiplicativity. Counting
points in those classes gives main term equal to the rectangle
area divided by $(Wr)^2$ times $g(h)$, with error
$O(3^{\omega(h)}(Y+h))$.

Use the [fundamental lemma, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)
in dimension three. Its product hypothesis follows from Mertens'
theorem, since $1-g(\ell)=(1-1/\ell)^3(1+O(1/\ell^2))$
on the sifting primes and omissions only decrease the inverse
product. Choose the fixed sieve parameter $s$ large enough
and $\nu$ so small that $z^s\le X^{1/5}$. The errors summed up
to this level are $o(Y^2/(\ln X)^3)$, using
$3^{\omega(h)}\ll h^{1/4}$ and $Y\ge X^{9/10}/W$.
For each class the upper bound is therefore
$$
            \ll \frac{Y^2}{(\ln X)^3}
                          \left(\frac W{\varphi(W)}\right)^3,
$$
as omitting $r$ costs a bounded factor. Summing over the $r$
classes proves (3).

On averaging over $\mathcal T$, (3) gives
$$
 \mathbb E\sum_{\substack{r\mid L(v,w)\\ r>Z}}\frac1r
            \ll \sum_{r>Z} r^{-2}+O(X^{-1/10}) .
$$
Indeed there are boundedly many factors above $X^{1/10}$.
Take $Z$ so large that the expectation summed over the $3d$
forms is below $\eta/2$ for large $X$. At least half of
$\mathcal T$ then have all missing reciprocal sums below
$\eta$. The product errors are bounded by those sums, so
(2) and hence (1) hold with the claimed accuracies.

## 3. Returning to the weighted columns

This leaves $\gg X^2/(\ln X)^3$ prime triples. With $a=w-v$
the unrestricted second moment of the number of translations
per $a$ is $O(X^3/(\ln X)^6)$ by
[the three-column proof](three.md#1-the-prime-identity-and-the-number-of-shapes).
Thus $\gg X$ values of $a$ each retain $\gg X/(\ln X)^3$
translations. The endpoint construction in
[Section 2 there](three.md#2-imposing-the-three-labels)
excludes only $o(X)$ shapes. Intersecting gives the result
because the first-shift restrictions depend on the prime
translation alone and the midpoint depends on the endpoints
alone.
