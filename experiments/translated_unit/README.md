# Forty-two signed columns with pairing one at logarithmic precision

**Update.** [Averaging the four primes](average.md) gives a positive
proportion of depths for each prescribed residue when $0<\alpha<0.04488519$.

Put $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
  F_0(y)=\sum_n y_na_n,\qquad W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j},
  \qquad W_K(y)=\sum_n y_n W_K(n).
$$

**Theorem.** Fix
$$
   0<\alpha<\frac5{12(1+13/\theta)}=0.0146459\ldots,
             \qquad \theta=0.4736 .
$$
For every sufficiently large $X$ put
$m=\lfloor\alpha\log_2 X\rfloor$, $M=2^m$.
For every residue $t\bmod M$ there are
$$
                \gg_\alpha \frac{X}{M^{14}(\ln X)^4}           \tag{1}
$$
distinct depths $K\in[X,1.01X]$ with **42 distinct columns**
in $[K+3,2K+2]$ and signs $\pm1$ satisfying
$$
                  F_0(y)=1,\qquad W_K(y)\equiv t\pmod M.
$$
The depths may depend on $t$. In particular we may take the
midpoint $t=M/2$. We can also use $m=\lfloor\alpha\log_2 K\rfloor$
by restricting to a subinterval of length $.004X$ where this
floor is constant. All estimates below hold there, since the
exponent bound has fixed slack and the floor differs by at most one.

This gives an explicit support bound at a fixed fraction of
logarithmic precision. The [three-column result](../prime_frames/three.md)
uses fewer terms at square-root logarithmic precision.
[Sparse interpolation](../../sparse-halfway.md) also yields bounded
support at linear modulus by taking the initial vector there to
be zero, with a much larger support bound. For the irrationality
problem the important remaining gap is to obtain a midpoint with
$M/K$ unbounded at bounded support.

## 1. Two identities

Write $[n]$ for a column with coefficient one. Use
$$
 W_K(n+1)-2W_K(n)\equiv a_{K+n+1}\pmod M                    \tag{2}
$$
when $m\le K$. We keep integer coefficients until Section 4.

### Five positions

For any large odd $v\equiv2\bmod9$ put $p=2v$,
$b=2(p-1)/3$ and use
$$
        T(v)=2[p-1]+3[p]-[p+2]-4[b]+[b+2].
$$
The integers $U=(p-1)/3,V=U+1$ are odd and even respectively,
both coprime to 3. Hence
$\varphi(3U)=2\varphi(2U)$ and $\varphi(3V)=\varphi(2V)$.
This proves $F_0(T(v))=3a_v$. The absolute coefficient sum
is 11. With $A_z=a_{K+z}$, (2) gives
$$
 W_K(T(v))\equiv -A_p-2A_{p+1}-A_{p+2}+2A_{b+1}+A_{b+2}
                                                \pmod M.     \tag{3}
$$

### Seven positions

For $s\equiv12689\bmod 532350$ put
$$
 u=(s-14)/195,\quad U=1+15u,\quad V=1+13u,\quad L=1+14u,
 \qquad b=14U,\quad c=13L.
$$
Use the vector of absolute coefficient sum 20
$$
       D(s)=6[s-1]-[s]-[s+1]-6[b]+3[b+1]-2[c]+[c+1].
$$
Indeed $s-1=13U$, $s+1=15V$, $b+1=15L$ and $c+1=14V$.
The class $u\equiv65\bmod2730$ gives
$$
 \begin{aligned}
   \varphi(13U)&=\varphi(14U),\\
   \varphi(15V)&=\varphi(14V),\\
   3\varphi(15L)&=2\varphi(13L).
 \end{aligned}
$$
For the first equality $U$ is even and coprime to $7\cdot13$.
For the second $6\mid V$ and $(V,35)=1$. For the third
$(L,195)=1$. Thus $F_0(D(s))=-a_s$, and applying (2) to
four consecutive pairs gives
$$
       W_K(D(s))\equiv -3A_s-A_{s+1}+3A_{b+1}+A_{c+1}
                                                  \pmod M.   \tag{4}
$$

These calculations use multiplicativity at small primes. The
[check](check.py) verifies both identities and their combined
effect on one explicit triple. It tests the integer coefficients
before replacement.

## 2. Matching the current pairing

Use primes $q,r,s$ with
$$
 \begin{aligned}
 &.983X< q <.985X,\qquad .768X<55r<.770X,\\
 &q\equiv182081,\qquad r\equiv11\pmod {532350},\\
 &s=3q-120r+116 .
 \end{aligned}                                                 \tag{5}
$$
There are $\gg X^2/(\ln X)^3$ such triples by
[Green and Tao, Corollary 1.7 and (1.8)](https://arxiv.org/pdf/math/0606088#page=10).
After substituting the two progressions the three gradients are
pairwise nonproportional. All three residues are units at the
primes dividing the common modulus, including $2,3,5$. At all
other primes the three lines do not cover the plane. The box
has area comparable to $X^2$ and all values are comparable to $X$.

Now $q,55r\equiv2\bmod9$, $s\equiv12689\bmod532350$ and
$\varphi(55r)=40(r-1)$. Hence the integer vector
$$
             Y=T(q)-T(55r)+D(s)
$$
satisfies
$$
        2F_0(Y)=3(q-1)-120(r-1)-(s-1)=2.                       \tag{6}
$$
For large $X$ we have $1.26X<s<1.29X$. The positions and
offsets in (3)–(4) are within $O(1)$ of
$$
        2q,\ 4q/3,\ 110r,\ 220r/3,\ s,\ 14s/13,\ 14s/15.
$$
The seven ranges are separated by fixed positive multiples
of $X$ and are inside $(1.02X,1.98X)$. In particular all
17 original positions are legal throughout the depth interval,
and the 14 offsets in the weighted coordinate are distinct.

## 3. A pool with small multiplicities

Retain indices $X\le n\le3X$ with both
$\omega(n)\le H=(\ln X)^{1/5}$ and $\omega(p-1)\le H$ for
every prime $p\mid n$. Here $\omega$ counts distinct prime factors.
At most $O(X(\ln X)^2 2^{-H})$ indices are lost. For the first
condition use $2^{\omega(n)}\le\tau(n)$, with $\tau$ the divisor
count. For the second use the bound
$$
     X2^{-H}\sum_{p\le3X}\frac{\tau(p-1)}p
                           \ll X2^{-H}(\ln X)^2
$$
up to an absolute factor, summing over multiples of each prime.
Since each original position determines one of $q,r,s$, each
excluded index costs $O(X)$ triples. We therefore still have
$\gg X^2/(\ln X)^3$ triples with every original position retained.

In this pool every value of $a_n$ occurs at most $X^{o(1)}$
times. Indeed if $v=\varphi(n)$ then
$\omega(v)\le H^2+H$ and $\tau(v)\le(1+\log_2(3X))^{H^2+H}$.
Every prime dividing an argument with value $v$ is one more
than a divisor of $v$. Choosing at most $H$ of these and
their exponents costs at most
$$
      (1+\tau(v)(1+\log_2(3X)))^{\lceil H\rceil}=X^{o(1)}.
$$

## 4. Prescribing the residue and removing repetitions

For each retained triple use the
[prime translation lemma](../pair_translation/modular.md)
with 13 nonzero offsets. Make $K+2q$ the varying prime,
on the translate of the depth interval. The offsets are the
other 13 indices from (3)–(4) minus $2q$. We may require
$a_{K+2q}\equiv-t\bmod M$ and every other entry in these
expressions zero modulo $M$. Thus $W_K(Y)\equiv t\bmod M$.
The count from that lemma gives at least
$$
                 \gg\frac{X^3}{M^{14}(\ln X)^4}              \tag{7}
$$
choices of $(q,r,s,K)$.

At each fixed depth take as the physical pool the retained
indices in $[K+3,2K+2]$ with labels
$$
       v_n=(a_n,W_K(n)\bmod M)\in\mathbb Z\times\mathbb Z/M\mathbb Z.
$$
For any fixed two signs call a signed pair poor if its label
sum cannot be represented by 100 pairwise disjoint pairs with
those signs, each pair itself using two distinct indices.

There are $O(XM)$ possible sums. For a poor sum, a maximal
disjoint list uses fewer than 200 indices, meeting every
representation. Fixing one such index and its role determines
the other label. By Section 3 this leaves $X^{o(1)}$ choices.
Thus at each depth at most $X^{1+o(1)}M$ ordered pairs of
distinct indices are poor, including all sign choices.

Expand $Y$ as 11, 11 and 20 signed copies in the three groups.
Match one copy from the first group to one from the second,
and match all remaining copies in those groups to copies in
the third. This gives 21 pairs, always across different groups.
Fix this matching by roles in advance. For any one of the pairs,
the two indices recover two of $q,r,s$ by injectivity, hence
the entire triple by (5). Over all depths the number of choices
with a poor matched pair is at most
$$
                X^{2+o(1)}M=o\left(\frac{X^3}{M^{14}(\ln X)^4}\right),
$$
since $15\alpha<1$. This is the point of matching across groups.

For each surviving choice replace each of the 21 pairs by a new
pair with the identical signed label sum, avoiding the 17 original
positions and every index already used. Fewer than 100 indices
are forbidden at each step. These replacements give 42 distinct
positions and preserve both (6) and the residue. Finally each
depth accounts for at most $O(X^2)$ choices in (7), proving (1).
