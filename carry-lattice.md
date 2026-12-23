# Smith normal form of the carry rows under rationality

Suppose the binary totient sum $S$ is $p/(2^v q)$ in lowest terms,
with $v\ge0$ and $q>0$ odd. Put

$$
 a_n=\varphi(n)/2,\qquad T_n=\sum_{j\ge1}2^{-j}\varphi(n+j),
 \qquad C_n=qT_n/2 .
$$

For $n\ge\max(4,v+2)$ the numbers $C_n$ are integers and satisfy

$$
 2C_n-C_{n+1}=q a_{n+1},\qquad
 C_n\equiv 2^{n-v-1}p\pmod q,\qquad C_n\equiv a_n\pmod 2.
 \tag{1}
$$

Indeed $T_n=2^n S-\sum_{j\le n}2^{n-j}\varphi(j)$, and the sum on
the right is $\varphi(n)$ modulo four.

The results below are conditional on this rationality hypothesis.
They use the actual shifted totient rows and hold independently of
any estimates on short vectors.

## 1. A primitive extra row

Fix $B\ge\max(4,v+2)$ and $M\ge1$. Take all columns $B\le n\le N$ with

$$
 N\ge R(B+1,M+1),\qquad
 R(b,k)=P\big(b+(P+2)k\big),
$$

where $P$ is the $(\lceil\log_2 k\rceil+1)$-st odd prime, as in
[integer interpolation](interpolation.md). Write $A_j=(a_{n+j})_n$
and $C[j]=(C_{n+j})_n$.

**Claim.** The row matrix $(C[0],A_1,\ldots,A_M)$ maps
$\mathbb Z^{N-B+1}$ onto $\mathbb Z^{M+1}$.

The $A$ rows alone have full rank modulo every prime $\ell$ by
interpolation. If $C[0]=h(E)A_1$ modulo $\ell$ for a polynomial $h$ of
degree below $M$, apply $2-E$ on columns $B\le n\le N-1$, with $E$
the forward shift. Equation (1) yields

$$
 (q-(2-E)h(E))a_{n+1}=0\pmod\ell.
$$

The starting indices $n+1$ run from $B+1$ through $N$, so interpolation
for $M+1$ shifts gives the polynomial identity $q=(2-x)h(x)$ over
$\mathbb F_\ell$. This requires $\ell\mid q$ and $h=0$. But then every
entry of $C[0]$ is a unit modulo $\ell$ by (1), a contradiction. Full
rank at all primes proves the claim by Smith normal form.

In particular $C[0]$ maps the integer kernel of $A_1,\ldots,A_M$
onto $\mathbb Z$. Its restriction is primitive even when $q$ is large.

## 2. Any collection of translates

Arrange vertices $0,\ldots,M$ on a path and include the edge from
$j-1$ to $j$ for every selected row $A_j$, $1\le j\le M$. Let $k$
be the number of selected edges. In any component one can also select
rows $C[i]$ at arbitrary vertices $i$.

Let $r\ge1$ be the number of components with a selected carry. In each,
retain the leftmost selected carry, at distance $h$ from the left
endpoint of its component. Order these distances as
$h_1\le\cdots\le h_r$.

**Smith form.** The nonzero invariant factors of the selected rows are

$$
 \underbrace{1,\ldots,1}_{k},\quad
 2^{h_1},\quad q2^{h_2},\ldots,q2^{h_r}.
 \tag{2}
$$

In particular any $r$ distinct carry translates alone have invariant
factors $1,q,\ldots,q$. With no carry rows the selected $A$ rows
have only unit invariant factors.

**Proof.** In a component each later selected carry is an integer
combination of the retained carry and intervening edge rows by (1).
It becomes a zero row by unimodular row operations. A retained carry
at distance $h$ from a left endpoint $s$ becomes $2^h C[s]$ after
adding a combination of the selected edge rows.

By Section 1 we can use $C[0]$ and all the $A_j$ as free integer output
coordinates. Each selected $A_j$ gives a unit pivot. Eliminate these
coordinates from all remaining rows. Equivalently set them equal to
zero when describing the remaining map. In the original left-to-right
order of the retained components, write their endpoints as
$s_1<\cdots<s_r$ and let $u_i=C[s_i]$ denote the corresponding scalar
outputs before the factors $2^h$ are applied.

The possible tuples are exactly those satisfying

$$
 u_i\equiv 2^{s_i-s_1}u_1\pmod q\quad (2\le i\le r).
$$

Indeed if $s_1=0$, $u_1$ is free. If $s_1>0$, the unselected edge
$A_{s_1}$ and $C[0]$ contribute $-q$ and $2^{s_1}$, which are coprime.
Then each later endpoint has its own free preceding edge $A_{s_i}$,
so the congruence is necessary and sufficient by forward substitution.

This lattice has index $q^{r-1}$ and invariant factors $1,q,\ldots,q$,
since the congruences give a surjective map onto
$(\mathbb Z/q\mathbb Z)^{r-1}$. Scaling the coordinates by $2^h$
keeps these factors at odd primes. At two, the original lattice has
odd index, so the scaled image has the invariant factors of the
diagonal scaling. Combining the prime parts in increasing divisibility
order gives (2).

## 3. Determinants and a rank bound for short vectors

Discard redundant carry rows as above and form the real matrix $W$
with the $k$ selected $A$ rows and the $r$ retained rows
$(T_{n+i}/2)_n$. Its maximal minors generate the following additive
subgroup of $\mathbb Q$:

$$
 \frac{2^{h_1+\cdots+h_r}}{q}\,\mathbb Z .
 \tag{3}
$$

Indeed the gcd of the integral maximal minors before division by $q$
in each of $r$ rows is the product in (2). Only a single $q$ remains
in the denominator of (3), regardless of the number of components.
In particular the Euclidean row volume of $W$ is at least
$2^{\sum h_i}/q$ by Cauchy–Binet.

A useful application is to disjoint runs of selected edges. Retain
one carry at the **right** endpoint of each run, so $h_i$ is its
length. On the integer kernel of the selected edges the corresponding
left endpoint carry has value $2^{-h_i}$ times that of the right
endpoint. Every vector $y$ in the kernel with

$$
 q\sum_{n=B}^N (n+M+2)|y_n|<2^{1+\min_i h_i}
$$

therefore annihilates all these left endpoint carries, by $T_u\le u+2$
and integrality. These are $r$ independent real constraints on that
kernel by (2). In the one-run case the index calculation gives an
exact relation between volumes. For $M=K$, write $A$ for the row
matrix of $A_1,\ldots,A_K$, $L=\ker A\cap\mathbb Z^{N-B+1}$ and
$L'=L\cap\ker C[0]$. Then

$$
 \frac{\operatorname{covol}(L')}{\operatorname{covol}(L)}
 =
 \|\operatorname{proj}_{\ker_{\mathbb R}A} C[0]\|_2
 =
 \frac{q}{2^{K+1}}\,
 \operatorname{dist}_2\big((T_{n+K})_n,\operatorname{rowspan}_{\mathbb R} A\big).
 \tag{4}
$$

For the first equality, extend a basis of $L'$ by a vector of $L$
pairing to one with $C[0]$, available by primitivity. Its perpendicular
height above the span of $L'$ is the reciprocal of the projected norm.
The second equality follows by iterating (1).

## 4. Which past values can occur at zero carry?

Allow $u\ge1$ past rows $A_{1-u},\ldots,A_0$ in addition to
$A_1,\ldots,A_K$. Use Section 1 starting at $B-u$ with
$M=K+u$, hence require $B-u\ge\max(4,v+2)$ and
$N-u\ge R(B-u+1,K+u+1)$. Write $F_j=A_j y$.
There exists an integer vector $y$ with prescribed integer $F_j$ for
$1-u\le j\le K$ and $C[0]y=0$ if and only if

$$
 F_0+2F_{-1}+\cdots+2^{u-1}F_{1-u}\equiv0\pmod {2^u}.
 \tag{5}
$$

Indeed $C[0]y=2^u C[-u]y-q\sum_{i=0}^{u-1}2^i F_{-i}$.
Since $q$ is odd, (5) permits an integral choice of $C[-u]y$, and
Section 1 realizes all these values simultaneously. Thus $F_0$ must
be even, but the earlier parities may be arbitrary if $F_0$ itself is
free to take any suitable even value. The lifting assertion puts no
bound on the coefficients. It does not provide a small odd witness.
