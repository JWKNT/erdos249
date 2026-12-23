# Approximating a unit in ordinary size and modulo a growing power of two

Write $a_n=\varphi(n)/2$. Put $\theta=0.4736$. Fix $0<c<C$, $\gamma>0$ and positive
$\alpha,\eta$ with
$$
                  \alpha+\max(\alpha/\theta,\eta)+3\eta<5/12.
                                                               \tag{1}
$$
Put $m=2^{\lfloor\alpha\log_2 X\rfloor}$ and $U=X^{1-\eta}$.
Let $J\subset[cX,CX]$ have length at least $cX$. For a positive
even integer $\Delta\le CX$, consider the difference
$$
                         F_0=a_p-a_{p+\Delta}.
$$

**Proposition.** For all sufficiently large $X$, uniformly in the
data above and in targets $t\bmod m$ and $T\in\mathbb R$ satisfying
$$
                    U\le \Delta+2T\le X/(\ln X)^{1+\gamma},
                                                               \tag{2}
$$
there are $\gg U/(m^2\ln^2 X)$ primes $p\in J$ with
$$
                  F_0\equiv t\pmod m,\qquad
                  |F_0-T|\le U/4 .                            \tag{3}
$$
All implied constants may depend on the fixed parameters.
The factor $1/4$ can be replaced by any fixed positive constant.
The same bound holds with $t$ an odd residue, in which case
exactly one current entry is odd.

**Two-column consequence.** In [the shorter variable-precision
criterion](../../rare-pairs.md) one may impose
$$
                 0<F_0\le 2X^{1-\eta},\qquad F_0\equiv1\pmod m
                                                               \tag{4}
$$
on the exact signed midpoint at unbounded scales, retaining the
equivalence with irrationality. For example $\alpha=\eta$ can be
any fixed number below $370/5427=0.0681776\ldots$. This gives a power saving in
ordinary size while fixing a positive fraction of the low bits.
It does not give the exact unit.

Indeed the low-label pigeonhole in that proof has a ratio tending
to infinity, so also works after selecting the more frequent
endpoint parity. Under irrationality, at unbounded scales all
high labels in the interval differ. For the resulting $i<j$,
$\Delta=j-i$ is even and at most
$X/(\ln X)^{2\ln 2-o(1)}$. Use $p=i-K$ with $K\in[0.95X,X]$
so $J$ has proportional length, and take $T=U$, $t=1$,
$\gamma=1/5$ in (2). The signed difference of weighted columns
at the first differing bit is unchanged for all these depths.
The converse is the rational obstruction in the linked criterion.

## 1. Short intervals outside exceptional conductors

We detail an adaptation of the explicit-formula argument of
[Alford, Granville and Pomerance, Theorem 2.1, pp. 712–715](https://math.dartmouth.edu/~carlp/PDF/paper95.pdf#page=10).
For fixed $0<B<5/12$ and $A_0>0$, there is a list $\mathcal E$
of at most $(\ln X)^L$ integers, $L$ fixed, such that for
$y,y+h\in[cX,CX]$, $h>0$, $q\ge2$, $(a,q)=1$ and
$$
                           qX/h\le X^B
$$
one has
$$
          \sum_{\substack{y<p\le y+h\\ p\equiv a\pmod q}}\ln p
           =\frac{h}{\varphi(q)}
                    \left(1+O((\ln X)^{-A_0})\right)            \tag{5}
$$
unless some $e\in\mathcal E$ divides $q$. For every fixed $N$,
if $X$ is sufficiently large, all members satisfy
$$
                           \operatorname{rad}(e)>(\ln X)^N.      \tag{6}
$$

Choose $A>12/5$ with $AB<1$, put
$\tau=1-\lambda\ln\ln X/\ln X$, and take $\lambda$ a sufficiently
large fixed constant. List conductors $e\le X^3$ of primitive
characters whose $L$-functions have a zero $\beta+i\xi$ with
$\beta\ge\tau$, $|\xi|\le X^3$. The log-free density bound
of Bombieri quoted on p. 715 of the linked paper, with
height and conductor cutoff $X^3$, gives the required power
of $\ln X$ for the cardinality. For (6), if the radical
is at most $(\ln X)^N$, Iwaniec's zero-free region
[(3.1) in Thorner and Zaman](https://arxiv.org/pdf/2108.10878#page=6)
has width $\gg_N(\ln X\ln\ln X)^{-3/4}$ at these heights,
greater than $1-\tau$. The possible exceptional real character,
if primitive, has conductor at most four times its radical.
For such conductors the [classical Siegel bound](https://arxiv.org/pdf/2108.10878#page=2)
$1-\beta\gg_\epsilon e^{-\epsilon}$, where $e$ denotes the
conductor, excludes the indicated real zeros by choosing
$\epsilon<1/(2N+2)$. This use is ineffective.

For completeness, subtract the prime explicit formula on p. 713
of the linked paper at the two interval endpoints, with truncation
$X^3$. Its error $O(X^{1/2}\ln^2 X)$ is negligible relative to
$h/\varphi(q)\ge X^{1-B}$. For each zero with $\beta\ge1/2$
the contribution relative to the main term is at most
$$
                 O\left(X^{\beta-1}
                    \min(1,(X/h)/(1+|\xi|))\right),
$$
by integration and the trivial endpoint bound. No zero with
$\beta\ge\tau$ contributes if $q$ avoids the list, because
its primitive conductor would divide $q$. Group the heights
$1+|\xi|\asymp V$ dyadically. By the bounds (2.1), (2.2) in
the same paper, the number in each group across all characters
modulo $q$ with $\beta\ge\sigma$ is $O((qV)^{A(1-\sigma)})$
for $\sigma\ge1-1/A$, and $O(qV\ln X)$ for $\sigma\ge1/2$.
The first estimate is also [Thorner and Zaman, Theorem 2.1](https://arxiv.org/pdf/2108.10878#page=4).
For $\beta<1-1/A$ the group's contribution is therefore
$O(X^{-1/A+B}\ln X)$. For the rest split the real parts into
strips of width $1/\ln X$ starting at $\sigma\ge1-1/A$.
Since $A(1-\sigma)\le1$, each strip contributes
$$
  \ll X^{\sigma-1}(qX/h)^{A(1-\sigma)}
  \le X^{-(1-AB)(1-\sigma)}
  \le (\ln X)^{-\lambda(1-AB)}.
$$
Take $\lambda(1-AB)>A_0+3$ and sum over $O(\ln^2 X)$ groups
and strips to obtain (5).

## 2. Setting the real target

Choose constants $b_0,b_1,u,B$ with
$$
       \max(\alpha/\theta,\eta)<b_0<b_1,\qquad 2<u<3,\qquad
       \alpha+b_1+(1+u)\eta<B<5/12,
$$
possible by (1). Use (5) with this $B$, $A_0=6$. Set
$R=X/(\Delta+2T)$, so
$(\ln X)^{1+\gamma}\le R\le X^\eta$. Choose a prime $r\nmid\Delta$
of size $\asymp R$ so that
$$
                   p_0=r(\Delta+2T)-\Delta
$$
lies in the middle half of $J$. The allowable $r$ form an interval
of length $\gg R$ inside $[cR,2CR]$, giving $\gg R/\ln R$ prime
choices by the prime number theorem. At most $O(\ln X/\ln R)$
divide $\Delta$, which is negligible. If $R>(\ln X)^{L+4}$ also
exclude all prime divisors of the list $\mathcal E$. This costs
$O((\ln X)^{L+1})$ choices in that case.

Choose a second prime $l\in[X^{b_0},X^{b_1}]$ with
$l\equiv1\pmod{2m}$, avoiding divisors of $\Delta$ and of the
whole list. These primes satisfy
$$
                             \sum_l\frac1l\gg1/m.             \tag{7}
$$
Indeed this is the partial summation argument of
[the modular result, Section 2](modular.md#2-the-prime-divisors-of-the-shifted-columns),
where excluding $O((\ln X)^{L+1})$ primes still costs $o(1/m)$.
In particular $l>r$ for large $X$.

Put $q=2mrl$ and select the reduced residue $a\bmod q$ by
$$
               a\equiv 2t+1\pmod{2m},\qquad
               a\equiv-\Delta\pmod{rl}.
$$
For all $e\in\mathcal E$,
$$
                  e/(e,q)>(\ln X)^{L+10}.                    \tag{8}
$$
Indeed by construction the radical of $(e,q)$ is at most
$O((\ln X)^{L+4})$, so (6) with $N=2L+16$ suffices.

## 3. Sifting the remaining factors

Take the interval about $p_0$ of length $h=c_1 r U$ where
$c_1>0$ is sufficiently small in terms of $c,C$, so this
interval lies inside $J$. This is possible because $rU\ll X$.
Sift the primes $p$ in this interval in the class $a\bmod q$,
weighted by $\ln p$. Write $v=p+\Delta$. We require that
the only possible prime divisor of $v$ below $z=C_1X^\eta$
is $r$, where $C_1$ is a fixed large constant. In fact $v$ is
odd, $l>z$, and primes dividing $\Delta$ cannot divide $v$
unless equal to $p$, which is larger than $z$. Therefore we
sift by the primes $\ell<z$ not dividing $q\Delta$.

Use level $D=z^u$. For squarefree $d\le D$ supported on the
sifting primes, the condition $d\mid v$ gives a single reduced
class modulo $qd$. We have
$$
             qdX/h\ll X^{\alpha+b_1+(1+u)\eta}<X^B,
$$
since $r$ cancels. With $P=h/\varphi(q)$ the expected mass is
$P/\varphi(d)$. For $qd$ avoiding the list the errors from (5)
sum to $O(P/(\ln X)^5)$, by
$\sum_{d\mid\prod_{\ell<z}\ell}1/\varphi(d)\ll\ln X$.
For $e\mid qd$ we bound the mass and expected mass trivially
by $O(P\ln X/d)$, using $h/(qd)\gg1$ to absorb rounding.
Such $d$ are multiples of $e/(e,q)$. By (8), their errors summed
over $e,d$ are $O(P/(\ln X)^8)$.

The sieve densities are $1/(\ell-1)$ on the sifting primes.
For $2\le w<z$ the product of the inverse local survival factors
over $[w,z)$ is at most
$(\ln z/\ln w)(1+O(1/\ln w))$ by Mertens' theorem, since the
ratio to the usual inverse factor at each odd $\ell$ is
$1+1/(\ell(\ell-2))$. Thus the product of survival factors up
to $z$ is $\gg1/\ln z$. Apply the
[linear lower sieve, Theorem 2 and (11), (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/).
For a proof of the sieve theorem see Friedlander and Iwaniec,
*Opera de Cribro*, Theorem 11.12, as noted in the linked discussion.
The lower function $2e^{\gamma_{\rm E}}\ln(u-1)/u$ is positive,
and our total remainder is $o(P/\ln z)$. Hence the count of
sifted primes for this $l$ is
$$
                    \gg\frac{P}{\ln^2 X}
                    \gg\frac{U}{ml\ln^2 X}.
$$
Summing via (7) gives the asserted count, since each $v\ll X$
has at most $O(1)$ prime factors $l\ge X^{b_0}$.

For any such prime $p$ we have $m\mid a_v$ by $l\mid v$, and
$a_p\equiv t\pmod m$. In the totient product for $v$ the factor
$1-1/r$ occurs exactly once, and at most $O_\eta(1)$ further
distinct prime factors contribute, all at least $z$. Thus
$$
           \varphi(v)=(1-1/r)v+O_{C,\eta}(U/C_1),
$$
and consequently
$$
        2(F_0-T)=\frac{p-p_0}{r}-1+O_{C,\eta}(U/C_1).
$$
Taking $c_1$ sufficiently small and $C_1$ sufficiently large
gives (3).
