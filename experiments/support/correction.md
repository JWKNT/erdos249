# Bounded exact corrections at every depth

For $a_n=\varphi(n)/2$ and a formal column $[n]$, put
$$
 F_i([n])=a_{n+i},\qquad W_K([n])=\sum_{j=1}^K2^{K-j}a_{n+j}.
$$
Extend both maps linearly. Fix an integer $h\ge1$, a real $C>0$
and a closed interval $I\subset(1,2)$ of positive length.

**Theorem.** At every sufficiently large $K$, for every power of two
$M\le K^2$ and integers $|t_i|,|b|\le CK$, there is a signed sum $y$
of $O_{I,C,h}(1)$ distinct positions in $KI$ with
$$
             F_i(y)=t_i\quad(0\le i<h),\qquad W_K(y)\equiv b\pmod M .
$$
One may exclude any $K/(\ln K)^2$ positions in advance.

The [earlier correction](sharp.md#2-exact-bounded-corrections)
assumed a coprimality condition on the depth. To remove it, we
allow one of the first $h+1$ coordinates to be lost during projection.
The remaining $h$ coordinates still span a lattice of bounded index
after differencing. This is used in the
[support law at atypical depths](rare.md).

## 1. Differencing and prime differences

Initially use indices $n$ in a fixed closed subinterval of the
interior of $KI$ of length proportional to $K$, allowing repetitions
and integer coefficients of bounded total absolute value. We can
omit $O(K/(\ln K)^2)$ indices $n$ throughout Sections 1–3.
Write
$$
 D(n)=[n+1]-2[n],\qquad
 v_n=(a_n,\ldots,a_{n+h},a_{n+K+1})^{\mathsf T}.
$$
The early coordinates of $D(n)$ are obtained by applying the map
$$
        (Av)_i=v_{i+1}-2v_i\qquad (0\le i<h)
$$
to the first $h+1$ entries of $v_n$. Its weighted coordinate modulo
$M$ is the last entry of $v_n$, since
$W_K(D(n))=a_{n+K+1}-2^Ka_{n+1}$. We will set that last entry
exactly before replacing repetitions.

Here is the prime-difference fact used twice below. In a fixed reduced
residue class $u\bmod H$ on an interval of length and endpoints
comparable to $K$, take the primes $P=u+Ht$ after any $o(K/\ln K)$
deletions. Their positive parameter differences $t-t'$ include
$\gg K$ distinct integers. Their gcd $g_0$ is bounded, and every
multiple of $g_0$ of magnitude $O(K)$ is a bounded sum of signed
differences. All constants may depend on the fixed modulus and
interval comparisons.

Indeed the fixed-progression prime number theorem leaves
$\gg K/\ln K$ parameters. The [prime-difference argument](../../sparse-interpolation.md#4-many-different-prime-differences)
bounds the number of pairs at difference $s>0$ by
$$
        \ll_H \frac K{(\ln K)^2}
            \prod_{\substack{l\mid s\\l>2\ {\rm prime}}}(1-2/l)^{-1}.
$$
The product has bounded mean square by expansion. Cauchy–Schwarz
gives the asserted number of differences, so $g_0=O(1)$.
After dividing by $g_0$ take the maximum $m$ and reduce all positive
and negative differences, together with zero, modulo $m$. This
symmetric set generates the group and has size $\gg m$. Along a
shortest path from zero, its translates by every third vertex are
disjoint, since an intersection would shorten the path. Thus every
residue is a bounded sum. Lift the summands and add boundedly many
copies of $\pm m$, using $m\asymp K$.

## 2. Multiples at zero weighted cost

Use the [line construction for sparse interpolation](../../sparse-interpolation.md#2-the-projection-and-the-allowed-shifts)
with $d=h$ and $J=\{0,\ldots,h,K+1\}$. We use only its equation (6),
which does not require its condition (5). To make the uniformity
explicit, take a large fixed product $m$ of the first $R$ odd primes,
$H=\lceil(\ln m)^4\rceil$, $N=mH$, and labels
$$
 x=w+mu,\quad z_x=(w^2\bmod m)+mu(K+1),\qquad 0\le w<m,\quad 0\le u<H .
$$
Take $A_0$ the first odd integer above $C_0 N$ with $C_0$ a sufficiently
large constant depending on the index interval. Keep labels with
$e_x=A_0+2x$ prime. There are $\gg_{C_0} N/\ln N$ such labels for
$R$ large by the prime number theorem, and all $e_x>h+3$.

For each $0\le j\le h$ the number of different $z_x-jx$ is at most
$(h+2)N2^{-R}(R+1)$. Indeed for fixed $u$ the residues at each
prime $l\mid m$ lie in a translate of the squares, the lift costs
at most $h+2$ per residue modulo $m$, and
$\prod_{l\mid m}(1+1/l)\le R+1$. For $j=K+1$ the digit $u$
cancels, leaving at most $m$ values. The logarithm of the number
of possible records of subset counts on all these lines is at most
$$
       \big((h+1)(h+2)N2^{-R}(R+1)+m\big)\ln(N+1)=o(N/\ln N)
$$
as $R$ grows. Fix $R$ large enough that two distinct subsets have
the same record. Subtract them and keep the nonzero signs $\lambda_x$,
so for all $j\in J$ and all integers $v$,
$$
                   \sum_{x:z_x-jx=v}\lambda_x=0 .
$$

Let $P_0=\prod_x e_x$ over those signs. Choose $0\le B<P_0$ with
$B\equiv2z_x\bmod e_x$ and put
$$
 m_x=P_0/e_x,\qquad M_x(t)=m_xt+(B-2z_x)/e_x .
$$
The line identities imply
$\sum_x\lambda_x a_{e_x(M_x(t)+j)}=0$ for every $j\in J$.
Fix a pivot $*$ with $\lambda_*=1$, reversing signs if necessary,
and write $p=e_*$. Restrict $m_*t$ to the middle third of the
allowed index interval. All $M_x(t)$ are then in that interval for
large $K$, since $m_x/m_*=1+O(1/C_0)$ and the constant terms have
magnitude $O(P_0+K/C_0)$. Although the signs can vary with $K$,
$P_0$ is bounded by a fixed product.

At most one $i\in\{0,\ldots,h\}$ satisfies $p\mid K+1-i$.
Omit that coordinate if it exists, or any one otherwise. For each
remaining coordinate $i$ run the following construction separately.
Write
$$
 M_*(t)+i=g(qt+c),\qquad g\mid m_*,\quad q=m_*/g,\quad (q,c)=1.
$$
Require $qt+c\equiv p\bmod p^2$ and $qt+c$ odd. This is possible
because $(q,2p)=1$. At every nonpivot prime $e_x$ avoid the
classes making any of $M_x(t)+j$ for $j\in J$ or $qt+c$ divisible
by $e_x$. At most $h+3<e_x$ classes are excluded. Here $e_x\nmid m_x$, and if $e_x\mid q$ then
$e_x\nmid c$. Coincidences of forbidden classes only help.

After fixing allowed classes by CRT, $t$ runs in one progression
modulo $2pP_0$, and $\ell=(qt+c)/p$ runs in a reduced class
modulo $2qP_0$. Its interval has length and endpoints comparable to
$K$, since $p,g$ are bounded. The excluded indices cost
$o(K/\ln K)$ choices by injectivity of each $M_x$. For prime
$\ell$ in the remaining set, the only noncoprime multiplication
by $e_x$ occurs at $(*,i)$. Indeed $p$ divides no difference
$i-j$ with $j\in J\setminus\{i\}$. Using the line identities and
$\varphi(e_x v)=(e_x-1+\mathbf1_{e_x\mid v})\varphi(v)$ gives
$$
         \sum_x\lambda_x(e_x-1)v_{M_x(t)}
              =-(p-1)\varphi(g)\frac{\ell-1}{2}\,\mathbf e_i ,
$$
where $\mathbf e_i$ denotes a unit vector. In particular the last
entry is zero. By Section 1, taking differences produces every
multiple of some bounded positive integer $L_i$ of size $O(K)$ in
this coordinate alone at bounded cost. There are only finitely many
possible moduli and the interval comparisons are uniform, so the
bound on $L_i$ depends only on $I,h$.

Deleting column $j$ of $A$, numbered from zero, leaves a matrix
of determinant $(-2)^j$ by triangular blocks. Take $L$ to be
$2^h$ times a common multiple of all possible $L_i$. The adjugate
formula now gives every vector in $L\mathbb Z^h$ of size $O(K)$,
with integer last entry zero, at bounded cost after applying $A$.

## 3. Setting the residues and the weighted coordinate

We use an observation uniform in nonzero shifts $|u|\le2K$.
Among primes $P$ in a proportional subinterval of $[K,4K]$ with
$P+u\ge3$ throughout, all but $o(K/\ln K)$ satisfy $L\mid a_{P+u}$.

To prove it take primes $r\equiv1\bmod 2L$ between $(\ln K)^2$
and $(\ln K)^Z$ not dividing $u$, for fixed $Z>2$.
The sum of $1/(r-1)$ tends to
$\mu_Z=\ln(Z/2)/\varphi(2L)$ by the prime number theorem at fixed
modulus and partial summation. Deleting divisors of $u$ costs
$O(1/\ln K)$. Count the hits $r\mid P+u$. By
[Siegel–Walfisz, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html)
at moduli $r$ and $rr'$ for distinct primes, the mean and variance
of this count are both $\mu_Z+o(1)$. In fact the joint probability
is $1/((r-1)(r'-1))$ up to the prime counting errors, which sum to
$o(1)$ on taking a saving larger than $2Z+4$ powers of $\ln K$.
A hit gives $2L\mid\varphi(P+u)$. Chebyshev's inequality bounds
the limiting upper probability of no hit by $1/\mu_Z$.
Let $Z\to\infty$. The observation also holds simultaneously
for any bounded number of shifts by a union bound.

First prescribe the early rows modulo $L$, ignoring the last entry.
Columns $1,\ldots,h$ of $A$ have determinant one. For each such $i$
realize any residue in coordinate $i$ of $v_n$ with its other early
entries zero modulo $L$, using two indices. Every residue is a sum
of two $z$ with $(1+2z,2L)=1$ by CRT, since at most two classes
are forbidden at each odd prime. Take $P=n+i\equiv1+2z\bmod 2L$
prime. The other early entries vanish modulo $L$ for almost all
such $P$ by the observation, since this fixed reduced class has
$\gg_{L,I}K/\ln K$ primes. This costs $O_h(1)$ copies and alters
the desired last entry by $O_h(K)$.

Next take $P=n+K+1$ prime. The shifts $i-K-1$ for $0\le i\le h$
give $a_{n+i}\equiv0\bmod L$ simultaneously for all but $o(K/\ln K)$
such primes. Apply Section 1 to the remaining $(P-1)/2$, taking
$u=1$ and $H=2$. The gcd of differences is one for large $K$.
Indeed it is bounded, and for each bounded prime $l$ the surviving
primes $P$ still occupy at least two reduced classes modulo $2l$,
giving distinct values of $(P-1)/2$ modulo $l$.
We can therefore reach the last entry $b$ exactly while leaving
the early result unchanged modulo $L$. Finish those coordinates
by Section 2.

## 4. Distinct positions

Apply the [replacement lemma](../../sparse-interpolation.md#1-a-replacement-lemma)
on $KI$ after the prescribed exclusions to labels
$(a_n,\ldots,a_{n+h-1},W_K([n])\bmod M)$. Use subset size $s=h+3$
and blocking allowance $\lceil\ln K\rceil$. The number of possible
$s$-sums is $O_h(K^{h+2})$. Exclude bad indices and their predecessors,
as well as prescribed indices and their predecessors, when choosing
$n$ for $D(n)$. This costs
$$
          O_h(K^{1-1/(h+3)}\ln K+K/(\ln K)^2)=O_h(K/(\ln K)^2).
$$
All preceding steps tolerate this loss. Replace the boundedly many
copies in succession, avoiding original positions and earlier
replacements. This proves the theorem. The same proof works for
$M\le K^A$ with fixed $A>0$ by taking $s=h+\lceil A\rceil+1$,
with the cost then also depending on $A$.
