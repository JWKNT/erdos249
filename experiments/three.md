# What the third and fourth columns buy

Take the [three-column test](../three-columns.md), with $P\ge7$ prime,
$P\equiv3\bmod4$ and $d=P-1$. The weighted equation starts at $d$.
We measure the peak coefficient in bits, so an integer $H>0$ costs
$1+\lfloor\log_2 H\rfloor$ bits. The height $H_h$ requires odd
$F_0$ at width $h$. Its companion $E_h$ requires even $F_0$ and
odd first digit. The best pair may use **any two** of the first
three columns, with the same odd pairing.

The [scan](three.txt) covers all 286 such primes through 4,096.
All have $H_3\le2^{3d/4}$. At every sampled depth above 22,
the **shortest Euclidean length even without parity** exceeds
$\sqrt3\,d^3$. Thus no nonzero three-column relation at those depths
has peak coefficient at most $d^3$. Each of these observations
would imply irrationality if it held on an unbounded sequence.

Here are lower medians in successive depth intervals. Each entry
is the median of the indicated difference, taken separately.

| Depth $d$ | Count | Best pair bits minus $d$ | $H_3$ bits minus $d/2$ | $H_4$ bits minus $d/2$ | Bits saved from 3 to 4 |
|---|---:|---:|---:|---:|---:|
| 64–127 | 7 | 5 | 3 | −2 | 4 |
| 128–255 | 13 | 6 | 3 | −3 | 6 |
| 256–511 | 22 | 7 | 4 | −4 | 7 |
| 512–1,023 | 37 | 7 | 5 | −4 | 8 |
| 1,024–2,047 | 71 | 8 | 5 | −5 | 10 |
| 2,048–4,095 | 128 | 10 | 5 | −5 | 10 |

For example at $P=1031$, the best pair costs **1,039 bits**.
Here are the certified bit lengths of the two heights.

| Columns | 3 | 4 | 5 | 6 | 8 | 12 | 16 | 24 | 32 | 48 | 64 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Odd | 520 | 510 | 509 | 508 | 508 | 505 | 502 | 495 | 493 | 485 | 477 |
| Even, odd first digit | 519 | 510 | 510 | 509 | 506 | 504 | 502 | 501 | 494 | 486 | 478 |

The script computes the exact minima at widths three and four.
For larger widths it certifies intervals for the heights. In all
the reported cases both ends of each interval have the same bit
length. At $P=1031$, width 64, the bounds on $H_{64}$ differ by 31.

![Certified coefficient bit lengths at depth 1030](height_curve.svg)

From width 17 through width 32 the odd minimum has **one and the
same** triple $(U,A,B)$ up to sign, defined in Section 1. The
bit lengths of these three numbers are 519, 527 and 528. At each
of these widths the even minimum also determines a unique triple
up to sign. In $(U,A)$ coordinates the two give a determinant of
magnitude one. In particular they form an integer basis of the
whole projected lattice. At both widths 16 and 33 the minimizing
odd triple is different.

To verify this run `python3 -B experiments/height_curve.py`.
The [plot script](height_curve.py) enlarges the search radius at
all widths by the covering allowance of Section 3, so it includes
every integer minimum. For each parity it retains all triples
whose rounded-up real minimum is no larger than the certified
integer upper bound. A single surviving triple up to sign
therefore certifies uniqueness of the projection. The digit
vectors themselves need not be unique.

## 1. Why the fourth column helps both minima together

Use the [coordinates of the projection](../height-product.md#2-the-exact-index-for-every-width)
$$
 Z(y)=(U,A,B)=\sum_i y_i z_i,\quad z_0=(1,0,0),\quad
 z_i=2z_{i-1}+(0,a_{d+i},a_{2d+i}),\qquad a_m=\varphi(m)/2.
$$
The equation is $V_0 U-2^d A+B=0$ and the two parity coordinates
are $(U,a_dU+A)\bmod2$. The map $Z$ has rank three. At width four,
let $k$ generate its integer kernel, with relatively prime entries.
Write $V^{(h)}=(V_0,\ldots,V_{h-1})$ and $g_h=\gcd_i V_i$ over
these coordinates. Define the two areas
$$
 D_3=\frac{\|V^{(3)}\|_2}{g_3},\qquad
 D_4=\frac{\|V^{(4)}\|_2}{g_4\|k\|_2}.
$$
Then whenever $\min(H_4,E_4)\ge\|k\|_\infty$,
$$
 \boxed{\displaystyle
 \frac1{20}\frac{D_3}{D_4}
 \le \frac{H_3 E_3}{H_4 E_4}
 \le 7\frac{D_3}{D_4}.}
 \tag{1}
$$
This hypothesis holds on all samples above depth 22. In the final
depth interval the lower median bit length of $\lfloor D_3/D_4\rfloor$
is 21. The estimate explains the combined saving without controlling
how it splits between the two parities.

Indeed the full relation lattice in $h$ coordinates has covolume
$\|V^{(h)}\|_2/g_h$, by extending a kernel basis by a vector pairing
to one with the primitive normal. At width four complete $k$ to
a basis of the relation lattice, possible by primitivity. Orthogonal
projection along $k$ gives a planar lattice of area $D_4$, by the
base times height formula for volume. Both parity coordinates descend
to the projection and are jointly surjective already at width three.

On each plane the product of Euclidean minima for the two parity
conditions is between $D_h$ and $2\sqrt{2/3}D_h$ by
[planar reduction](../height-product.md#1-two-parity-classes-in-a-plane).
At width three, $D_3/3\le H_3 E_3\le2\sqrt{2/3}D_3$ by norm comparison.
At width four, projection cannot increase Euclidean length, so
$D_4/4\le H_4E_4$. Each projected minimum lifts to an integer
relation with peak coefficient at most that minimum plus
$\|k\|_\infty/2$ by rounding along $k$. Thus under the hypothesis
each actual minimum is at most twice the corresponding projected
one. Hence $H_4E_4\le8\sqrt{2/3}D_4$, giving (1).

## 2. Exact search in a plane

The [main script](three.py) uses integer and rational arithmetic.
The Hermite transform of rows $(a_{d+i},a_{2d+i})$ for $1\le i<h$
has nonzero rows $(r,s),(0,t)$, where $rt$ is odd. Its remaining
rows yield an integer basis for $\ker Z$ in digit coordinates.
All integral triples come from $U\in\mathbb Z$ and $(A,B)=(rj,sj+tl)$.
The equation becomes
$$
 V_0 U\equiv(2^d r-s)j\pmod t .
$$
Writing $g=\gcd(t,V_0)$ and $v=2^d r-s$, the allowed $j$ are
exactly the multiples of $g/\gcd(g,v)$. For each such $j$ there
is a unique residue class of $U$ modulo $t/g$. This gives two
basis vectors for the image of the full relation lattice and
explicit integer lifts. For widths three and four the script also
checks the [index formula](../height-product.md#2-the-exact-index-for-every-width).

Let $G=\sum_i z_i z_i^{\mathsf T}$, with $z_i$ viewed as columns.
For a triple $v$ the minimum squared Euclidean length of a real
lift is $v^{\mathsf T}G^{-1}v$, by orthogonal projection. Gauss
reduction of the planar basis in this metric gives the squared
length form
$$
 (s i^2+2tij+u j^2)/D,\qquad
 D=\det G,\quad 2|t|\le s\le u .
$$
Here the letters denote new coefficients. The script checks
the transformation is unimodular and the displayed inequalities
hold. In particular the shortest nonzero squared length is $s/D$,
since $i^2-|ij|+j^2\ge1$ off zero. At width three lifts are unique,
so this is exactly the unrestricted squared minimum used above.

For each parity condition one of $(1,0),(0,1),(1,1)$ qualifies.
Its projected Euclidean length bounds the minimum real peak.
To bound the integer minimum at width four add half the peak
of $k$ and round up. At widths above four the search bounds the
minimum real peak over the discrete image, with rounding handled
afterward. Given an upper bound $T$ on the quantity being minimized,
all candidates have
$$
 (si+tj)^2+(su-t^2)j^2\le shDT^2.
$$
Integer square roots exhaust these candidates up to overall sign.
At width three test the unique lift. At width four all lifts have
the form $y+mk$ for integer $m$. The peak is the maximum of eight
affine functions of $m$, so it suffices to test the two integers
bracketing each crossing. This gives the exact minima.

## 3. Bounding the heights on wider intervals

The least real peak for a triple $v$ equals
$$
 \mu(v)=\max_{n=z_i\times z_j\ne0}
           \frac{|n\cdot v|}{\sum_l|n\cdot z_l|}.
$$
Indeed the image of the unit cube $[-1,1]^h$ is a full-dimensional
polytope. A supporting face with normal $n$ leaves free precisely
the digits whose columns are perpendicular to $n$. A facet must
have at least two independent such columns, so the listed normals
suffice. The denominator is the support value in that direction.

Minimize $\mu$ over the planar candidates of the required parity,
giving $\mu_0$. For the computed integer basis $b_j$ of $\ker Z$,
put $C=\frac12\max_i\sum_j |(b_j)_i|$. The difference between
a real lift and any integer lift of the same triple lies in
the real span of these rows. Rounding the coefficients in that
basis shows the true height lies in
$[\lceil\mu_0\rceil,\lfloor\mu_0+C\rfloor]$. The covering bound
is computed from the reduced basis. Only unimodularity is needed
for this basis change, and the script checks it.

## 4. Reproduction and independent check

From the repository root, with python-flint installed, run

~~~sh
python3 -B experiments/three.py
python3 -B experiments/check_three.py
~~~

The [second script](check_three.py) independently verifies all 1,144
exact minima at widths three and four. It recomputes the original
weighted columns by direct summation and checks the returned witnesses.
For the exclusion it computes a basis $B$ of the entire integer
kernel of that single equation by a verified unimodular transform.
For any candidate $y=xB$, the right inverse $B^{\mathsf T}(BB^{\mathsf T})^{-1}$
bounds every coordinate of $x$ in terms of the putative smaller
height. It enumerates all but the first coordinate and intersects
the exact integer intervals for the remaining coordinate. The first
two integers in the intersection, when present, cover both parities.
This check uses neither the planar projection nor its real relaxation.
