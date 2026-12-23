# The three-column height product and the projection index

Use the setup of [three-columns.md](three-columns.md). Thus
$P\equiv3\bmod4$ is prime, $P\ge7$, $d=P-1$, $a_n=\varphi(n)/2$
for $n\ge3$, and
$$
 V_i=\sum_{j=1}^d 2^{d-j}a_{d+i+j},\qquad
 F_0(y)=\sum_{i<h} y_i a_{d+i},\qquad
 U=\sum_{i<h}2^i y_i .
$$
Indices start at zero. On the integer kernel
$\mathcal K_h=\{y\in\mathbb Z^h:\sum_{i<h}y_iV_i=0\}$ let $H_h$
be the minimum sup norm with $F_0$ odd, and $E_h$ the minimum
with $F_0$ even and $y_0$ odd. Put $g_h=\gcd_{i<h} V_i$.
All widths below satisfy $3\le h\le d$.

**Product at width three.** Uniformly at every such prime,
$$
 \boxed{\displaystyle
 \frac{d\,2^d}{8g_3}\ \le\ H_3 E_3\ \le\
 \frac{3d\,2^d}{g_3}.}
 \tag{1}
$$
Neither height is clipped. The common divisor $g_3$ is odd and
divides the determinant
$$
 \Delta=\det M,\qquad
 M=\begin{pmatrix}a_P&a_{P+1}\\a_{2P-1}&a_P\end{pmatrix}.
$$
Section 2 gives the full projection index for every width.
Section 3 proves that at almost all these primes **every**
nonzero relation at width three has height exceeding
$\exp(c\sqrt{\ln d})$ for an absolute $c>0$.
In particular, if $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational,
then at almost all these primes
$$
 g_3\ll_S d^2\exp(-c\sqrt{\ln d}).
 \tag{2}
$$
Here and below almost all refers to relative density tending to one
in the indicated prime sample $X<P\le2X$, as the integer $X\to\infty$.
The estimate (2) alone is consistent with rationality.

## 1. Two parity classes in a plane

We use a geometric observation. Suppose a rank-two Euclidean
lattice of covolume $D$ is mapped onto $\mathbb F_2^2$ by a
homomorphism. Its three nonzero residue classes are partitioned
into a pair and a singleton. In any lattice basis the map gives
an invertible matrix modulo two. A shortest nonzero vector $v$
is primitive, so it has nonzero residue. Complete it to a basis
$v,w$, using Bézout in lattice coordinates, and reduce the
projection of $w$ along $v$ to have magnitude at most $\|v\|_2/2$.
Since $\|w\|_2\ge\|v\|_2$, their angle has sine at least
$\sqrt3/2$. Hence $\|v\|_2\|w\|_2\le 2D/\sqrt3$.

The vectors $w$ and $w\pm v$ represent both nonzero residues
other than that of $v$. Choose the sign making
$\|w\pm v\|_2^2\le\|w\|_2^2+\|v\|_2^2$. Thus one can obtain a
vector in each part of the partition with product of Euclidean
lengths at most $2\sqrt{2/3}\,D$. Conversely any two vectors in
different parts are independent, so the area they span is at
least $D$.

Apply this to $\mathcal K_3$ with residue map
$y\mapsto(U,F_0(y))\bmod2$. Indeed $V_2$ is odd because its last
term is $a_{2P}=a_P$, which is odd. Also $a_{P+1}$ is even since
$P+1$ is a multiple of four greater than four. Thus
$$
 U\equiv y_0,\qquad F_0(y)\equiv a_d y_0+y_1\pmod2 .
$$
The first two coordinates are free modulo two on $\mathcal K_3$,
as witnessed by $(V_2,0,-V_0)$ and $(0,V_2,-V_1)$.
The two parts of the partition correspond precisely to $H_3,E_3$.

The primitive normal is $v_*=(V_0,V_1,V_2)/g_3$ and the covolume
is $\|v_*\|_2$. Indeed choose $z\in\mathbb Z^3$ with
$v_*\cdot z=1$. A basis of the kernel together with $z$ is an
integer basis of $\mathbb Z^3$, so the cross product of the kernel
basis is $\pm v_*$. Thus the cross product of two minimizing
vectors is a nonzero integer multiple of $v_*$ and each coordinate
has magnitude at most $2H_3E_3$. We obtain
$$
 \frac{\max_{i<3} V_i}{2g_3}
 \le H_3E_3
 \le 2\sqrt{2/3}\,\frac{\|(V_0,V_1,V_2)\|_2}{g_3}.
$$
Now $V_0\ge 2^{d-1}a_P=d2^{d-2}$. All $a_m$ in these columns
are at most $d$ since $m\le2d+2$ and at the last index
$a_{2d+2}=a_P$. Hence $V_i<d2^d$ for $i<3$, giving (1).

## 2. The exact index for every width

Put $m_i=(a_{d+i},a_{2d+i})^{\mathsf T}$ for $1\le i<h$ and let
$\Lambda_h\subset\mathbb Z^2$ be their integer span. Put
$$
 \delta_h=\gcd_{1\le i<j<h}|\det(m_i,m_j)|.
$$
The first two columns form $M$, of odd determinant. In particular
$\Lambda_h$ has rank two. Its index in $\mathbb Z^2$ is $\delta_h$.
In fact the determinant of any two columns is a multiple of the
determinant of a lattice basis, and that basis determinant is an
integer combination of the column determinants by bilinearity.

Use the integer coordinates
$$
 y=Ue_0+\sum_{i=1}^{h-1}c_i(e_i-2e_{i-1}),\qquad
 (A,B)^{\mathsf T}=\sum_{i=1}^{h-1}c_i m_i .
$$
The first change of basis is unimodular, with
$c_i=\sum_{j=i}^{h-1}2^{j-i}y_j$. The kernel condition is
$B=2^d A-UV_0$ by the column recurrence. Thus the image in
$(U,A)$ is exactly the kernel of
$$
 \mathbb Z^2\longrightarrow\mathbb Z^2/\Lambda_h,\qquad
 (U,A)\longmapsto(A,2^d A-UV_0)\bmod\Lambda_h .
$$
The cokernel is obtained by also killing $(1,2^d)$ and $(0,-V_0)$
in $\mathbb Z^2/\Lambda_h$. Quotienting first by $(1,2^d)$ sends
$(A,B)$ to $B-2^d A$ in $\mathbb Z$. The remaining generators
are $-V_0$ and $a_{2d+i}-2^d a_{d+i}=V_i-2V_{i-1}$.
Their gcd is $g_h$, so the cokernel has order $g_h$.
Consequently $g_h\mid\delta_h\mid|\Delta|$ and all three numbers
are odd.

Write $t_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and $x_d=2^{d-1}S$.
As in the [planar reduction](three-columns.md#2-a-planar-lattice-with-a-parity-condition),
$x_d-t_d$ is integral of parity $a_d$. The change
$p=A+U(x_d-t_d)$ is therefore an integer shear, and $p\equiv A+Ua_d\equiv F_0(y)\pmod2$
by the digit formula above. The image
$\mathcal I_h$ of $\mathcal K_h$ under $y\mapsto(U,p)$ has
$$
 \boxed{\displaystyle [\mathbb Z^2:\mathcal I_h]=\delta_h/g_h.}
 \tag{3}
$$
The kernel of this projection on $\mathcal K_h$ consists exactly
of $U=A=B=0$, of rank $h-3$. At width three the projection is
injective.

In particular the *actual image* in the scaled plane,
$$
 \left\{\left(2^{-h}U,\ 2^d(Ux_d-p)\right):(U,p)\in\mathcal I_h\right\},
$$
has covolume $D_h=2^{d-h}\delta_h/g_h$. The residue map to
$(U,p)\bmod2$ is onto because the index (3) is odd.
If $\widehat R,\widehat T$ minimize the planar sup norm on this
image with $p$ odd and with $p$ even, $U$ odd, respectively, then
$$
 \frac{D_h}2\le\widehat R\widehat T\le 2\sqrt{2/3}\,D_h .
$$
The upper bound follows from Section 1 and the lower bound from
the two-dimensional determinant. These image minima are different
definitions from the minima on all integer pairs in the width
argument. The index between the two lattices is at most
$|\Delta|\le d^2$.

## 3. Separation at the shifted prime start

Let $\ell=\lfloor c_0\sqrt{\ln X}\rfloor$ for an absolute
$c_0>0$ sufficiently small. With probability $1-o(1)$ in the prime
sample, simultaneously for $3\le h\le\ell/2$, all relations
$y\in\mathcal K_h$ of height at most $\exp(\ell/h)$ satisfy
$$
 U=A=B=0.
 \tag{4}
$$
Thus all such relations at width three are zero, and both $H_h$
and $E_h$ exceed $\exp(\ell/h)$ throughout this range.
The start is $P-1$, so the odd-row condition at a prime start in
[first-odd.md](first-odd.md) is not imposed here.

We verify the real separation needed for (4). Temporarily sample
an integer $n\in[X,2X)$. For all lengths $3\le h\le\ell/2$ there
are at most
$\sum_h(3e^{\ell/h})^h\le e^{2\ell}$ vectors under consideration
for large $X$. Retain only the vectors with $U\ne0$.
We claim that outside $o(X/\ln X)$ integers, simultaneously for
all these vectors,
$$
 \left|\sum_{i<h}y_i t_{n+i}\right|>n e^{-40\ell}.
 \tag{5}
$$

Here are the details of the [real separation argument](local-injective.md#1-separation-in-the-real-tails)
for this collection. Put $J=\lceil100\ell/\ln2\rceil$, $Y=e^{100\ell}$,
and $b_j=\sum_{0\le i<\min(j,h)}2^{i-j}y_i$. Approximate
$2\sum_i y_i t_{n+i}/n$ by
$$
 R_y(n)=\sum_{j=1}^J b_j\prod_{\substack{p\mid n+j\\p\le Y}}(1-1/p),
$$
where $p$ denotes a prime in this display. The error is at most
$$
 O\left(e^\ell\left(\frac{h^2}X+2^{h-J}
                  +J\ln(3X)e^{-100\ell}\right)\right)
 \le e^{-90\ell}.
$$
Indeed $\sum j|b_j|\ll e^\ell h^2$ controls the replacement of
$\varphi(n+j)/n$ by $\varphi(n+j)/(n+j)$, the geometric tail has
sum at most $e^\ell2^{h-J}$, and each retained argument has at
most $\log_2(3X)$ prime factors. These bounds hold for
$h\le\ell/2$.

By the [finite record comparison, equation (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
with $t=e^{20\ell}$, accuracy exponent one and modulus one,
the probability that some $|R_y(n)|\le3e^{-40\ell}$ differs from
the independent residue model by at most
$O(e^{-40\ell})+X^{-1}\exp(O(\ell^2))$. This is a single event
depending on the recorded residues. Choose $c_0$ small enough
for the comparison's frequency range and for the second error
to be $O(X^{-1/2})$.

In the model each prime $e^{8\ell}<p\le e^{16\ell}$ can hit at
most one shift in $1,\dots,J$. The probability that none hits a
shift $\ell\le j<2\ell$ is at most $e^{-\ell/3}$ for large $X$,
since the reciprocal sum over that prime range tends to $\ln2$
by the [prime number theorem](https://dlmf.nist.gov/27.12).
Otherwise fix such a shift and a vector. Removing a hitting prime
leaves a record in which the prime hits none of the $J$ shifts.
For each residual record, reinsertion at $j$ of any prime $p$ in
the range currently hitting no shift has probability ratio
$1/(p-J)\le2e^{-8\ell}$. Its change to the model value is
$-b_j f_j/p$, where the residual product $f_j$ in the $j$-th
term satisfies $f_j\gg1/\ln Y$ by
[the elementary product bound](carry-density.md#2-an-exponential-sum-over-primes).
Since $|b_j|=2^{-j}|U|\ge2^{-2\ell}$, the values from distinct
choices of prime are separated by at least
$$
 2^{-2\ell} f_j e^{-32\ell}>6e^{-40\ell}
$$
for sufficiently large $X$. Thus at most one prime works for
each residual record, shift and vector. Summing the record
probabilities, allowing overcount if several removals are
possible, gives a total upper bound
$e^{-\ell/3}+2\ell e^{2\ell-8\ell}$ in the independent model.
Combining the errors gives (5), since
$X\exp(-\ell/3)=o(X/\ln X)$.

For integer $X$ the map $P\mapsto P-1$ sends the prime sample
injectively into $[X,2X)$. Thus (5) applies outside a vanishing
fraction of the sample by the
[prime number theorem in progressions](https://kskedlaya.org/ant/chapter-11.html).
But at $n=d=P-1$, every $y\in\mathcal K_h$ satisfies
$$
 \left|\sum_{i<h} y_i t_{d+i}\right|
 =2^{-d}\left|\sum_{i<h} y_i t_{2d+i}\right|
 \le 2^{-d}\,2d h e^{\ell/h}< d e^{-40\ell}
$$
under the height bound. Therefore $U=0$. In this case
$B=2^d A$, while $|B|\ll d2^h e^{\ell/h}<2^d$. Hence
$A=B=0$, proving (4). This last step is needed because $U=0$
alone need not imply the zero relation.

## 4. The short relation under rationality

Suppose $S$ is rational and $b$ is the odd part of its reduced
denominator. For all sufficiently large $d$, $x_d$ has reduced
denominator $b$ and $b x_d$ is even. For width three we have
$$
 2^d(Ux_d-p)=\sum_{i<3}y_i t_{2d+i}.
$$
If $Ux_d\ne p$, the left side has magnitude at least $2^d/b$.
The right side is bounded in magnitude by $(3d+9/2)\|y\|_\infty$
since $t_m\le(m+2)/2$. Therefore
$$
 H_3\ge\frac{2^d}{b(3d+9/2)},\qquad
 E_3\le\frac{3bd(3d+9/2)}{g_3}.
 \tag{6}
$$
Indeed $p$ odd excludes $Ux_d=p$, and the second bound follows
from (1). Taking $\ell$ as in Section 3 gives (2) by (4) and (6),
decreasing $c>0$ if necessary.

One can identify the unique short direction. Let $m$ be the order
of $(b,bx_d)$ in the finite group $\mathbb Z^2/\mathcal I_3$.
Then $m$ is odd and $m\mid |\Delta|/g_3$. There is a unique vector
$w\in\mathcal K_3$ projecting to $m(b,bx_d)$. It has $w_0$ odd
and $F_0(w)$ even. Every relation of height strictly less than
$2^d/(b(3d+9/2))$ projects to a multiple of $(b,bx_d)$ by the
preceding estimate, hence is an integer multiple of $w$. By (6),
$E_3$ is strictly below that threshold for all sufficiently large
$d$, so $E_3=\|w\|_\infty$.

In the $(U,c_1,c_2)$ coordinates of Section 2 this vector is
$$
 (mb,\ mb\,M^{-1}(t_d,t_{2d})^{\mathsf T}).
$$
Indeed $Ux_d=p$ gives $A=Ut_d$, $B=Ut_{2d}$. For almost all these
primes one has $\Delta\gg d^2/\ln d$. To see this, $P+1$ has an
odd prime divisor $r\le\ln d$ with probability tending to one.
For every fixed $z$, the limiting proportion avoiding all such
divisors up to $z$ is
$\prod_{3\le r\le z}(1-1/(r-1))$, over odd primes, by the
prime number theorem in fixed progressions and the Chinese
remainder theorem. This product tends to zero. With such a
divisor present, $a_{P+1}\le(P+1)(1-1/r)/4$ since $4\mid P+1$,
while $a_{2P-1}\le d$. Thus
$$
 \Delta\ge\frac d4\left(\frac{d+2}r-2\right)\gg d^2/\ln d.
$$
The entries of $M^{-1}$ are then $O((\ln d)/d)$, so
$E_3=\|w\|_\infty\ll mb\ln d$. By (4) rationality would require
$$
 \exp(c'\sqrt{\ln d})\ \le\ m\ \le\ |\Delta|/g_3
$$
at almost all these primes, for some absolute $c'>0$.
This gives a constraint on the order of the particular projected
point, but the available range still permits the rational short
direction.
