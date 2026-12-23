# Odd witnesses on the exact experimental interval

Put $a_n=\varphi(n)/2$ for $n\ge3$. For **every** $K\ge1$ the matrix
$$
 (a_{n+j})_{0\le j\le K,\ K+3\le n\le4K+2}
$$
has full row rank over $\mathbb F_2$. In particular an odd integer witness exists on the $3K$ consecutive columns used in [the experiments](experiments/README.md). Indeed, take an odd maximal minor and use its signed cofactors along row zero as the coefficients, padding with zeros elsewhere. The first pairing is odd and the other $K$ pairings vanish exactly over the integers.

Here is a more general bound. For $B\ge5$ and $D\ge0$, the shifts $0,\ldots,D$ have full rank modulo two on $B\le n\le R$ whenever
$$
 R\ge \max\{B+3D-1,\ 2B+D+\lceil 2D/3\rceil\}.
 \tag{1}
$$
This gives the stated result for $B=K+3$, $D=K$, $R=4K+2$ as soon as $K\ge12$. The remaining eleven cases are checked below. The bound also implies full row rank over the reals. It makes no claim of full integer span on the same columns.

## 1. Extending two identities

All sequence operations until the final section are over $\mathbb F_2$. Let $E$ be forward shift. A nonzero row relation, with least and greatest indices $i,j$, gives a recurrence of order $d=j-i$ with nonzero end coefficients for the segment
$$
 [A,Z]=[B+i,R+j].
$$
Extend that segment by the recurrence to a bi-infinite sequence $u$. If $d=0$, the segment and extension are zero. Write $P$ for the monic annihilating polynomial of least degree, taking $P=1$ for the zero sequence. Its constant term is nonzero by invertibility of the shift, and $\deg P\le d$. We will use repeatedly that a sequence with an annihilator of degree $l$ with nonzero end coefficients is identically zero if it has $l$ consecutive zeros. The recurrence propagates them in both directions.

By (1) and $i+d\le D$,
$$
 Z-A+1\ge4d,\qquad Z-2A\ge 8d/3 .
 \tag{2}
$$
At multiples $4n\ge8$ we have $a_{4n}=0$ modulo two by the totient formula. Also $P(E^4)=P(E)^4$ kills $u$, so $P(E)$ kills the sequence $n\mapsto u(4n)$. The first inequality in (2) gives at least $d$ consecutive zeros. Hence
$$
 u(4n)=0\qquad(n\in\mathbb Z).
 \tag{3}
$$

No irreducible factor $f$ of $P$ has multiplicity one. Otherwise set $H=P/f$. Then $v=H(E)^4 u$ is nonzero, since $P$ does not divide $H^4$ and annihilators are multiples of $P$ by division with remainder. But $f(E)v=0$ and $v(4n)=0$ by (3), since $H(E)^4=H(E^4)$. The class of $x$ in the field $\mathbb F_2[x]/(f)$ has odd order, so $f$ divides $x^l-1$ for some odd $l$. Then $v$ has period $l$ and vanishes everywhere, a contradiction.

Write $P=\prod_f f^{m_f}$ and let $Q=\prod_f f^{\lceil m_f/2\rceil}$. Since all $m_f\ge2$, we have $\deg Q\le2d/3$. Both $Q(E^2)$ and $Q(E^4)$ kill $u$, so $Q(E)$ annihilates the difference of $u(2n+1)$ and $u(4n+2)$. These agree for $A\le2n+1\le Z/2$, since $\varphi(2m)=\varphi(m)$ for odd $m$. This gives at least $\lfloor(Z-2A)/4\rfloor\ge\lfloor 2d/3\rfloor$ consecutive equalities. Thus
$$
 g(n):=u(2n+1)=u(4n+2)\qquad(n\in\mathbb Z).
 \tag{4}
$$

## 2. The factor of four in recurrence order

Both $u$ and $g$ are periodic, since their recurrences act invertibly on finitely many states. Put $G(x)=\sum_{n\ge0}g(n)x^n=C(x)/L(x)$ in lowest terms with $L(0)=1$. This rational function is proper by periodicity. Its denominator degree $r$ equals the least recurrence order of $g$. Indeed, multiplying by a denominator gives the reversed recurrence, which extends everywhere by periodicity. Conversely the reversed polynomial of any recurrence clears the denominator.

The odd and even parts from (3) and (4) give
$$
 \sum_{n\ge0} u(n)x^n
 =xG(x^2)+x^2G(x^4)
 =\frac{x C(x)^2 L(x)^2+x^2 C(x)^4}{L(x)^4}.
$$
No factor of $L$ divides the numerator since $C$ and $x$ are both coprime to $L$. Consequently $4r=\deg P\le d$. This also holds for the zero sequence.

## 3. A power of three forces a contradiction

For **every odd** $m$ with $A/2\le m\le Z$, we have $u(m)=a_m$ modulo two. For $m<A$ this follows by using (4) and $2m\in[A,Z]$, since $Z\ge2A$. For an odd multiple $m$ of three, $a_m$ is odd exactly when $m$ is a power of three. Any second prime contributes another factor of two to $\varphi(m)$.

Let $p$ be the least power of three with $p\ge A/2$ and $p>3r$. Then $p\ge3$ and
$$
 p\le\max(3A/2,9r),\qquad
 p+6r\le\max(3A/2+3d/2,15d/4)\le Z,
$$
using (2). Also $p+6r<3p$. Thus $u(p+6t)$ for $t=0,\ldots,r$ is a one followed by $r$ zeros. This is impossible. The sequence is $g((p-1)/2+3t)$, whose translates span a space of dimension at most $r$ by restricting translates of $g$. Hence it has a recurrence of order at most $r$ with nonzero end coefficients, by taking a dependence among the first $r+1$ translates and trimming. For $r=0$ the observed one is already a contradiction. This proves (1).

## 4. Finite check and coefficient size

Here is a standalone check for $1\le K\le11$. It uses direct coprime counts and binary elimination.

```python
from math import gcd
for K in range(1, 12):
    B = K + 3
    a = [sum(gcd(t, n) == 1 for t in range(1, n + 1)) // 2
         for n in range(5*K + 3)]
    pivots = {}
    for j in range(K + 1):
        row = sum((a[n+j] % 2) << (n-B) for n in range(B, 4*K + 3))
        while row and row.bit_length() in pivots:
            row ^= pivots[row.bit_length()]
        assert row
        pivots[row.bit_length()] = row
```

The [determinant estimate](determinants.md) now bounds the largest coefficient of the cofactor witness by $(C K)^K$ with an absolute constant $C$. In contrast, a witness of height $o(2^K/K^{3/2})$ at unbounded depths would give irrationality by [the prediction bound](short-distance.md). The proof of rank does not supply that height.
