# Arithmetic of a two-column unit

For $X$ large, let $N(X,H)$ count unordered pairs in $[X,2X]$
with $|\varphi(u)-\varphi(v)|=2$ and $|u-v|\le H$, where
$1\le H\le X$. These include the pairs at a given depth
in the [two-column midpoint test](../../experiments/odd_pairs/README.md)
on taking $X=K+3$. We count the arithmetic condition alone.

**Bounds.** Put $L=\ln X$. Uniformly,
$$
 N(X,H)\ll \frac{X\ln L}{L\ln(2X/H)}.                        \tag{1}
$$
For any fixed $\epsilon>0$, in the polynomially shorter range
$H\le X^{1-\epsilon}$ one has
$$
 N(X,H)\ll_\epsilon X/L^2.                                   \tag{2}
$$
In particular for $H\le\sqrt X/2$, outside
$O(X\exp(-c\sqrt L))$ pairs for an absolute $c>0$, all possible
gaps are accounted for by prime pairs in the following table.
The notation is oriented so that $\varphi(u)/2$ is odd.

| $u$ | $v$ | Condition on primes $p,q$ | $u-v$ |
|---|---|---|---|
| $p$ | $q$ | $p=q-1+s$ | $s-1$ |
| $2p$ | $2^t q$, $t\ge1$ | $p=2^{t-1}(q-1)+s$ | $2s-2^t$ |

In both rows $s\in\{-1,3\}$ and $p\equiv3\bmod4$. Thus outside
the stated exceptional set the shortest gaps come from twin
primes or two simultaneous prime values of fixed affine forms.
The bounds are upper bounds. The [companion note](README.md)
gives a conditional supply of exact units and an unconditional
bounded substitute.

## 1. Orientation and prime powers

Exactly one of the two normalized totients is odd. By the
prime-power formula that argument is
$u=b p^j$, $b=1,2$, $p\equiv3\bmod4$ prime, $j\ge1$.
The isolated possibility $u=4$ is absent for large $X$. For $j=1$
the two possibilities are precisely
$$
 p=\varphi(v)-1\quad\text{or}\quad p=\varphi(v)+3.             \tag{3}
$$
In particular the second case requires $3\nmid\varphi(v)$.

**Claim.** Even without any gap restriction the pairs with $j\ge2$
number $O(X\exp(-c\sqrt L))$.

Write $Y=\exp(10\sqrt L\ln L)$. Up to the claimed error $v$ has
a prime divisor $q>Y^2$ occurring exactly once. Indeed a repeated
large prime costs $O(X/Y^2)$ by summing multiples of squares.
For integers with all prime factors at most $Z=Y^2$, Rankin's
bound is
$$
 (2X)^{1-\delta}\prod_{\ell\le Z}
          (1-\ell^{-1+\delta})^{-1},
 \qquad \delta=\frac{\ln L}{4\ln Z}.
$$
All products over $\ell$ here are over primes. The logarithm of
the product is $O(L^{1/4}\ln L)=o(\sqrt L)$ by Mertens' theorem,
and $\delta L=\sqrt L/80$.

We may also assume $\omega(\varphi(v))\le\sqrt L$, where $\omega$
counts distinct prime factors. To see this, put $z=2^{1/8}$.
By the prime-power formula,
$$
 \sum_{v\le 2X}z^{\omega(\varphi(v))}
 \le 2X\prod_{\ell\le2X}\left(1+\frac{z\,z^{\omega(\ell-1)}}\ell\right).
$$
Indeed majorize the summand by the product of
$z\,z^{\omega(\ell-1)}$ over primes dividing $v$, expand by
squarefree divisors and count multiples. Since
$z^{\omega(n)}\le\tau(n)^{1/8}$, Hölder gives
$$
 \sum_{\ell\le2X}\frac{z^{\omega(\ell-1)}}\ell
 \ll \left(\sum_{n\le2X}\frac{\tau(n)}n\right)^{1/8}
       \left(\sum_{\ell\le2X}1/\ell\right)^{7/8}
 \ll L^{1/4}(\ln L)^{7/8}.
$$
This suffices by Markov's inequality.

Write $v=fq$ with $f\le 2X/Y^2$. For fixed $f,p,j$ and sign,
$q$ is determined by
$$
            (q-1)\varphi(f)=p^{j-1}(p-1)-a,\qquad a=\pm2.
$$
Thus $p\le Y$ costs $O(XL/Y)$. For $p>Y$ we have
$2\le j\le\sqrt L$. The number of residue classes for $p$
modulo $\varphi(f)$ is bounded by
$$
 j^{\omega(\varphi(f))}
       \big|j^j a+(j-1)^{j-1}\big|^3\le Y.                    \tag{4}
$$
Here $\omega(\varphi(f))\le\omega(\varphi(v))$. To prove (4),
write $P(t)=t^{j-1}(t-1)-a$ and $D=j^j a+(j-1)^{j-1}\ne0$.
At a prime power $\ell^k\mid\varphi(f)$ the root $p$ is a unit
since $p$ is odd prime and cannot divide $a$. The derivative is
$t^{j-2}(jt-j+1)$. At a unit root the minimum of $k$ and the
derivative valuation is at most $d=v_\ell(D)$, by multiplying
the polynomial equation by $j^j$ and using $jt\equiv j-1$
modulo the corresponding prime power. For $d=0$ there are at
most $j$ roots by simple lifting. Otherwise there are at most
$\ell^{2d+1}$ roots. This is immediate if $k\le2d+1$, and if
$k>2d+1$ two roots congruent modulo $\ell^{d+1}$ agree modulo
$\ell^{k-d}$ by Taylor expansion. This gives at most $\ell^d$
lifts per class modulo $\ell^{d+1}$. Multiplication yields (4).

Now $p\le\sqrt{2X}$. Summing over $j$ and $f$ costs at most
$$
 O\left(LY\left(\frac X{Y^2}
    +\sqrt X\sum_{f\le2X}\frac1{\varphi(f)}\right)\right)
 \ll LY(X/Y^2+\sqrt X L^2),
$$
using $f/\varphi(f)\le\tau(f)$. This proves the claim.

## 2. The odd argument near ratio one half

For $T\ge1$, $R\ge2$, there are
$$
 O\big(T\ln(2R)/R\big)                                       \tag{5}
$$
odd integers $n\in[T,2T]$ with $|1-2\varphi(n)/n|\le R^{-3}$.
We prove this directly.

Suppose first $\operatorname{rad}(n)$ has a divisor $d$ between
$R$ and $R^2$. Write $n=md$ with $d$ squarefree. For fixed $m$
and $g=(m,d)$ the ratio
$$
 \frac{\varphi(n)}n
 =\frac{\varphi(m)/m}{\varphi(g)/g}\frac{\varphi(d)}d
$$
puts $\varphi(d)/d$ in an interval of length $O(R^{-3})$,
since the first factor must be bounded below. Different squarefree
$d$ give different ratios. Indeed the largest prime in the symmetric
difference of their prime sets cannot cancel after the common factors
are removed. In $D\le d<2D$ these ratios are separated by
$1/(4D^2)$ or more. Thus each $m,g$ costs $O(1+D^2/R^3)$
possible $d$. The number of $m,g$ is at most
$\sum_{g\le2D}2T/(Dg)\ll (T/D)\ln(2D)$.
Summing over dyadic $D$ from $R$ through $R^2$ proves (5)
for this case.

If no such divisor exists, the product $r$ of primes below $R$
dividing $n$ is less than $R$, by stopping at the first crossing.
All remaining prime factors exceed $R^2$. Since $r$ is odd,
$|1-2\varphi(r)/r|\ge 1/r>1/R$. Consequently
$\sum_{\ell\mid n,\ \ell>R^2}1/\ell\gg1/R$.
The sum over all $n\le2T$ of this last prime sum is
$O(T/R^2)$ by counting multiples. This proves (5).

Return to (3). Put $Z=\max(3,X/(H+6))$. If $b=2$ and $v$ is odd
then $|1-2\varphi(v)/v|\le (H+6)/X$. By (5) this case costs
$O(X Z^{-1/3}\ln(2Z))$, using a trivial bound for bounded $Z$.
If $b=1$ and $v$ is even, a gap $H<X/2-3$ is impossible.
In the two remaining cases, write $v=2^t m$ with $m$ odd.
Here $t=0$ for $b=1$ and $t\ge1$ for $b=2$. We have
$$
 v-b\varphi(v)=v\left(1-\prod_{\ell\mid m}(1-1/\ell)\right)
 \le H+6.
$$
Every odd prime factor of $v$ is therefore at least $Z$.
For $H\le\sqrt X/2$ their product with multiplicity can contain
at most one prime since $Z^2>2X$ for large $X$.
Omitting powers of two, of which there are $O(1)$ in the dyadic
interval, proves the table.

## 3. Counting the prime constraints

For (1), discard the exceptional sets in Section 1 so that we
can write $v=fq$ with largest prime factor $q>Y^2$ and $q\nmid f$.
For fixed $f$ put $A=\varphi(f)$, $W=2X/f$.
The number of possible primes $q$ for each sign in (3) is
$$
 \ll \frac W{(\ln W)^2}\frac{D}{\varphi(D)},\qquad
 D=2A|A-s|.                                                  \tag{6}
$$
Indeed both $q$ and $A(q-1)+s$ are prime of size $\gg W$ or
larger. The integer $D$ is nonzero since 3 is not a totient.
At each odd prime $\ell$ up to a small fixed power of $W$, exclude
the two roots when $\ell\nmid D$ and at least the root zero
otherwise. The [Selberg argument](../../odd-valuations.md#11-a-sieve-in-one-progression)
with these one or two forbidden classes gives (6) by Mertens'
theorem, since $(1-2/\ell)\le (1-1/\ell)^2$.
Throughout $D/\varphi(D)\ll\ln L$ by Mertens, splitting its prime
factors at $L$.

Group $W$ by $W_j^{1/2}< W\le W_j$, $W_j=X^{2^{-j}}$,
$j=-1,0,1,\ldots$. Only $W_j\ge Y^2$ occur. In this range all
prime factors of $f$ are at most $W_j$ and $f\ge 2X/W_j$.
When all odd prime divisors of $v$ are at least $Z$ we have
$W_j\ge Z$ and
$$
 \sum_f\frac1f\ll e^{-2^j}\frac{\ln W_j}{\ln Z}.               \tag{7}
$$
In fact with $\delta=1/\ln W_j$ the sum is at most
$(W_j/(2X))^\delta$ times the Euler product for
$f^{-1+\delta}$ over 2 and primes in $[Z,W_j]$.
The perturbation from exponent 1 costs a bounded factor since
$\sum_{\ell\le W_j}(\ell^\delta-1)/\ell
 \ll\delta\sum_{\ell\le W_j}(\ln\ell)/\ell\ll1$.
This proves (7). For $b=1$, $v$ even we need only the version
with bounded $Z$, already covering that case.

For $b=2$, $v$ odd, if $Z>\exp(\sqrt L)$ the estimate of
Section 2 suffices. Otherwise $q>Y^2$ implies
$|1-2\varphi(f)/f|\ll1/Z$. Applying (5) on dyadic ranges yields
$\sum_f1/f\ll L Z^{-1/3}\ln(2Z)$ over all such $f$.
Taking the geometric mean with the unrestricted form of (7)
gives $\sum_f1/f\ll e^{-2^j/2} L/\ln Z$ in group $j$,
since $Z^{-1/6}\sqrt{\ln(2Z)}\ll1/\ln Z$. Summing (6)
using $\ln W\gg 2^{-j}L$ and the convergent series
$\sum_{j\ge-1} 4^j e^{-2^j/2}$ proves (1).

For (2), put $\eta=\epsilon/2$ with $0<\epsilon<1$.
The exceptional odd case is negligible by Section 2, and the
remaining $v$ have all odd prime factors at least $X^\eta$.
Write $f=2^t r_1\cdots r_h$ with odd primes $r_i\ge X^\eta$.
Repeated odd factors cost $O(X^{1-\eta})$ by summing over squares,
and $h=O_\eta(1)$. Now $\ln W\gg_\eta L$.
We check that the mean of $D/\varphi(D)$ under weights $1/f$
is bounded, so the extra $\ln L$ in (1) can be removed.

When $h=0$ the bound $D/\varphi(D)\ll 1+t$ suffices after summing
$2^{-t}$. Otherwise
$$
 \frac D{\varphi(D)}
 \le 4 \prod_{i=1}^h\frac{r_i-1}{\varphi(r_i-1)}
       \frac{|A-s|}{\varphi(|A-s|)} .
$$
Under weights $\prod_i 1/r_i$ on distinct primes in
$[X^\eta,2X]$ with $f\le2X$, each displayed factor has bounded
moments of every fixed order, uniformly in $t$. By Hölder this
suffices, since $\sum_{X^\eta\le r\le2X,\ r\ {\rm prime}}1/r
\ll_\eta1$.

For the moment bound hold all primes but one, $r$, fixed. The
argument of the factor is $|B(r-1)-s'|$ with $s'=0,B=1$ or
$s'\in\{-1,3\}$ and $B=\varphi(2^t)\prod_{i\ne1}(r_i-1)$
after relabeling. Prime divisors 2 and 3 cost a constant.
For a small fixed $\delta>0$ depending on $\eta$, prime divisors
above $\delta L$ also cost a bounded factor since the argument
is $O(X)$. Expand the remaining $j$-th power as a sum over
squarefree divisors $d$ with weights at most $C_j^{\omega(d)}/d$.
These $d$ are all at most $X^{\eta/2}$ by the Chebyshev estimate
for $\sum_{\ell\le\delta L}\ln\ell$ on choosing $\delta$ small.
Each divisibility imposes one class modulo $d$ or is impossible.
Nonunit classes cannot contain the prime $r>d$. For unit classes
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
and partial summation bound their $1/r$-weight by
$O_\eta(1/\varphi(d))$. The resulting series
$\sum_{d\ {\rm squarefree}} C_j^{\omega(d)}/(d\varphi(d))$
converges. This completes the moment estimate and (2).
