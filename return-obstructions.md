# Obstructions to a return from just two prime hits

Use $W(n)=2\varphi(n)+\varphi(n+1)$. An exact two-step
return is $W(n)=W(v)$. This note describes limitations of
affine prime constructions. Neither rules out a strict drop
on the pairs obtained by [matching](power-returns.md).

## 1. Sharing an arbitrary cofactor

Consider the three-prime construction with $n=Ax$, $v=Bx-1$,
$n+1=kp$, $v=lq$, with $A,B,k,l$ fixed positive integers.
One way to try to remove the primality of $x$ would be to
cancel its contributions by $\varphi(Bx)=2\varphi(Ax)$
and make the rest cancel using just the prime hits $p,q$.
This fails for **every** choice of the four multipliers.

Indeed at sufficiently large hits the remaining equality is
$$
   f(k)(Ax+1-k)=2f(l)(Bx-1-l),\qquad f(d)=\varphi(d)/d.
$$
At two distinct values of $x$ it forces
$$
    A f(k)=2B f(l),\qquad (k-1)f(k)=2(l+1)f(l).
$$
Thus $k>2$ and
$$
          f(k)+2f(l)=\varphi(k)-2\varphi(l)=2 ,
$$
since the integer on the right is even and lies in $(0,3]$.
Consequently $1/2<f(l)<1$, so $l$ is odd and greater than one.
Also
$$
                  k=\frac{l(\varphi(l)+1)}{l-\varphi(l)}
$$
is odd by parity of the numerator. Since
$\varphi(k)=2\varphi(l)+2\equiv2\bmod4$, this forces $k=p_0^a$
for an odd prime $p_0$. Then $f(l)=(p_0+1)/(2p_0)$ in particular
implies $p_0\mid l$. Hence $p_0-1$ divides the difference
$\varphi(k)-2\varphi(l)=2$ and $p_0=3$. We get $f(l)=2/3$,
forcing $l=3^b$. The totient identity reduces to
$3^{a-1}=2\cdot3^{b-1}+1$, so $b=1,a=2$. The unique solution
$(k,l)=(9,3)$ has $A=2B$, incompatible with
$\varphi(Bx)=2\varphi(Ax)$ even at a single $x$.

This also applies if $x$ is restricted to a progression such
that the overlap of its prime support with $AB$ is fixed.
We never needed coprimality with $AB$. Interchanging $n,v$
covers the opposite orientation. Sharing the cofactor on
equal-weight slots and cancelling those contributions directly
would force both differences zero.

## 2. Common affine weighted sums form layers

Here is a restriction on forcing a return from **any** two
hits in a large family. Let $p_i(t)=\alpha_i(t+z_i)$ be
pairwise nonproportional prime candidates with positive slopes.
Fix a single affine target $C t+D$, $C>0$. Join $i$ to $j$
whenever for some fixed integers $A,k>2$ we have identically
$$
      A p_i(t)+1=k p_j(t),\qquad
      2\varphi(A)(p_i(t)-1)+\varphi(k)(p_j(t)-1)=Ct+D.
$$
At large prime hits the latter expression is $W(Ap_i(t))$.
Every edge is directed from smaller to larger $z$. Moreover the
graph is bipartite, with an integer height increasing by exactly
one along each directed edge.

Indeed $A\alpha_i=k\alpha_j$ and
$z_j-z_i=1/(A\alpha_i)$. Put $D_i=D-Cz_i$. Evaluation at
$-z_i$ and $-z_j$ gives
$$
        D_i=f(k)-2\varphi(A)-\varphi(k),\qquad
        D_j=-2f(A)-2\varphi(A)-\varphi(k).
$$
The even integer $2\varphi(A)+\varphi(k)$ is positive.
Since $0<f(k)<1$ and $0<2f(A)<2$,
$$
              \lfloor D_j/2\rfloor=\lfloor D_i/2\rfloor-1 .
$$
The height is therefore $-\lfloor D_i/2\rfloor$.
One may even allow $A=1,2$ because $-2f(A)\in[-2,0)$.

In particular a single common affine target does not give a
clique of three potential blocks on three prime forms. A
guarantee of a fixed number of hits in a sufficiently large
tuple, without control of their indices, cannot by itself force
even a single edge of that target. The observation allows
different targets on different subgraphs and does not address
those more general constructions.

If all positive multipliers are allowed the same graph is at
most four-colorable. In fact $1\le\lfloor D_i\rfloor-
\lfloor D_j\rfloor\le3$ since $0<f(k)\le1$ and
$0<2f(A)\le2$. Use $\lfloor D_i\rfloor\bmod4$.
Independently of the weighted target the identity
$Ap_i+1=kp_j$ uniquely fixes both $A,k$ from the ordered
pair of candidates, since $A=1/(\alpha_i(z_j-z_i))$ and
$k=1/(\alpha_j(z_j-z_i))$. Thus two different blocks made
entirely from the same two nonproportional prime hits are
impossible, even if one allows reversed assignments.

In [the two bounded coefficients construction](bounded-return.md#3-the-weighted-cancellation)
we instead make the two affine targets proportional and use
their ratio as the coefficient ratio. There the private prime
of a vertex prevents equality for the two selected edges.

## 3. The remaining cofactor is usually a third prime hit

One may also try to leave the common cofactor uncancelled.
For fixed positive $A,B,k,l$, among $X\le x\le2X$ with
$$
          n=Ax,\quad v=Bx-1,\quad
          p=(Ax+1)/k,\quad q=(Bx-1)/l
$$
where $p,q$ are primes and $W(n)=W(v)$, all but
$O_{A,B,k,l}(X^{3/4})$ have $x=mP$ for a prime $P$ and
one of finitely many fixed $m$. In particular the total count
is $O_{A,B,k,l}(X/(\ln X)^3)$. This includes the cases where
$A,B$ have common factors with $x$.

To prove this, fix which primes of $AB$ divide $x$. Then
$\varphi(Ax)/\varphi(x)$ and $\varphi(Bx)/\varphi(x)$ are
fixed. Substituting the two prime hits gives one equation
$$
                   a\varphi(x)=b x+d
$$
with fixed integers $a,b,d$ after clearing denominators.
If $a=0$ the equation has at most one solution by Section 1.
If $a\ne0$ and $b=0$ there are only boundedly many solutions
since $\varphi(x)\gg\sqrt{x}$. If $d=0$ and $ab\ne0$, the
ratio $\varphi(x)/x$ is fixed. The largest prime dividing $x$
survives in the reduced denominator, so this case costs
$O((\ln X)^{O(1)})$ choices.

Assume $abd\ne0$. A prime $P\mid x$ larger than $|d|$ occurs
only once since otherwise $P\mid\varphi(x)$ forces $P\mid d$.
Write $x=mP$. The equation implies
$$
              P-1\mid bm+d,\qquad
              (a\varphi(m)-bm)P=a\varphi(m)+d .
$$
For $P>X^{1/3}$ each $m\le 2X^{2/3}$ with $bm+d\ne0$ yields
at most one prime by the second identity, and $bm+d=0$ is
the single fixed multiplier allowed on this support pattern.

For the remaining $x$, all of whose prime factors are at most
$X^{1/3}$, choose a divisor $u$ by adjoining whole prime powers
until $u\ge X^{1/3}$. In doing this, every prime power factor
is at most $X^{1/3}$ eventually. Indeed if $p^e\Vert x$ then
$p^{e-1}\mid d$ for $e\ge2$ by the equation.
Thus $u\le X^{2/3}$, $x=uz$, $(u,z)=1$, and
$$
                a\varphi(u)\varphi(z)=buz+d.
$$
At a fixed $u$, $z$ satisfies a single class modulo
$|a|\varphi(u)/(bu,a\varphi(u))$ when soluble.
Solubility forces the gcd to divide $d$, so this modulus is
$\gg_{a,d}\varphi(u)$. Summing over all $u$ in the displayed range
gives at most
$$
     \ll_{a,d}\sum_{X^{1/3}\le u\le X^{2/3}}
             \left(1+\frac{X}{u\varphi(u)}\right)
                         \le X^{2/3+o(1)}
$$
by the elementary totient lower bound $\varphi(u)=u^{1-o(1)}$.
Thus one may replace $3/4$ in the assertion by $2/3+o(1)$.

For each fixed remaining $m$ the candidates
$P,(AmP+1)/k,(BmP-1)/l$ are pairwise nonproportional.
On each admissible residue modulo $kl$, the
[one-progression upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with three classes at all sufficiently large primes gives
$O_{A,B,k,l,m}(X/(\ln X)^3)$ hits. This proves the count.
In particular, a lower bound $\gg X/(\ln X)^3$ for the
two-hit construction would already force that many hits of
a three-prime system from a fixed finite list.
