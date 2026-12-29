# Four prime factors beyond the quarter range

We extend the common set estimate of
[Odd Numerators §12](paired-intact-odd-numerators.md#12-including-the-smooth-inputs)
to larger dyadic depths. The main case has seven large prime
factors. To control this case we use cancellation in a completed
character sum and a count of the few pairs in a Gram matrix
that can have a large stationary contribution.

## 1. Result

Use the notation and hypotheses of Odd Numerators §1, including
either stride. Thus $m=\lfloor\log_2 X\rfloor+1$,
$N=\lfloor X^{.8}\rfloor$ and on $N$ consecutive rows
$X\le z=z_*+d_0r\le5X$. Write
$$
 \begin{gathered}
  g=(z_*,d_0),\quad G=\log_X g,\quad H=d_0/g,\quad
  x=z_*/g,\quad W=x+Hr,\quad \tau=d_0N/X,\\
  h=.1/\ln 2,\quad d_0=X^{h+o(1)},\quad
  C=g\prod_{\substack{p\mid g\\p\le m/10}}(1-1/p),\\
  V(z)=CW-\chi_P(g)-\varphi(gW),
  \qquad \chi_P(g)=\mathbf1_{\text{no prime }p\le m/10\text{ divides }g}.
 \end{gathered}
$$
Let $e(t)=\exp(2\pi\mathrm i t)$ and $\nu=v_2$.

**Theorem.** For every $0<\zeta<.04$ and $\delta>0$ there
is a common set $\mathcal S$ of rows of mass at least $1-\delta$
and a constant $c=c(\zeta,\delta)>0$ such that
$$
  \left|\mathbb E_r\mathbf1_\mathcal S(r)\mathbf1_I(r)
            e(lV(z)/2^j+\theta r)\right|
                             \ll_{\zeta,\delta} X^{-c}           \tag{1}
$$
uniformly for odd integers $l$, row subintervals $I$, rational
$\theta$ of denominator at most $X^c$ and integer depths
$$
 \boxed{\displaystyle
     \zeta\le j/m\le .8G+(1-G)J_*,\qquad
          J_*=\frac{869}{3430}=.2533527696\ldots .}
$$
Section 9 gives a larger endpoint when $G$ is large, reaching
one third for $G\ge107/835$. The same assertion holds for
$V(z)+b'r$ with integer $b'$
satisfying $\nu(CH+b')=o(m)$ at any prescribed uniform rate.

In particular for the full valuation record $\mathcal R$ of
[Four Factors §1](paired-intact-halasz.md#1-statement) we have
on the original rows
$$
  \sup_{|f|\le1}
   \left|\mathbb E_r\mathbf1_I(r) f(\mathcal R)
                  e(lV(z)/2^j)\right|=o(1).
$$
This includes frequency one. The digit conclusions and
affine corrections of Odd Numerators §12 hold throughout
the new range. This is a single-input statement using the
original proper-divisor label for the odd pairing.
The intact signed comparison is still open.

### Character estimate used in the proof

We work in a local scale $P=2^M$ in §§2–5, with $M\to\infty$
real. Let $1\le b=o(M)$ be an integer. Use odd integers $y$
such that $1+2^b y\in[P_i,2P_i)$, where $P\le P_i\le P^{O(1)}$.
For dyadic character pairs $\xi=(\chi,\psi)$ put
$$
  T_\xi(y)=\chi(1+2^b y)\psi(y),\qquad
  \langle a,f\rangle=P_i^{-1}\sum_y a(y)\overline{f(y)},
  \qquad Z_\xi=\langle a,T_\xi\rangle,\quad |a(y)|\le1 .
$$
In each coordinate all characters belong to one fixed group.
Consider a family of distinct pairs for which all pairwise
quotients have both conductors at most $P^{\kappa+o(1)}$.
For $1.30\le\kappa\le2.8$ put
$$
 \Lambda(\kappa)=
 \begin{cases}
  \min(.3472,(25-11\kappa)/30),&\kappa\le25/17,\\
  (5-2\kappa)/7,&25/17\le\kappa\le9/5,\\
  (3-\kappa)/6,&9/5\le\kappa\le2.8 .
 \end{cases}
$$
For each fixed $\epsilon_0>0$ we will show
$$
   \boxed{\displaystyle
   \sum_{|Z_\xi|\ge P^{-\Lambda(\kappa)/2+\epsilon_0}}
                         |Z_\xi|^4 \ll P^{o(1)} .}               \tag{2}
$$
The bounded weight can include an odd character and a real
twist. Gram entries only involve the dyadic quotient characters.

## 2. Completion on a stationary class

Write $\alpha,\gamma$ for the conductor exponents of the two
characters of a quotient $\chi(1+2^b y)\psi(y)$, with exponent
zero for the trivial character. Put
$$
        K=\max(\alpha-b,\gamma),\quad k=K/M,\quad q_0=2^K .
$$
We need $K\gg M$. Fix a class of odd $y$ modulo four and set
$d=2^b$, $x_1=1+dy$. Up to a constant of modulus one
the quotient on the class is $e(f(y)/q_0)$, interpreting
dyadic integers by reduction, with
$$
     G_1(y)=f'(y)=A/x_1+B/y,\qquad
     \nu A=K+b-\alpha,\quad \nu B=K-\gamma .
$$
Indeed use the dyadic logarithm on ratios to a fixed center
as in [Four Factors §3](paired-intact-halasz.md#3-dyadic-correlations).
The two character coefficients are odd at their own conductor
denominators, allowing arbitrary odd multipliers on the trivial
subgroup. Around every center the degree $i\ge1$ coefficient
of $f$ has valuation at least $-\nu(i)$. The function $G_1$
has integral Taylor coefficients.

### Three sparse sets

Write $w=\nu(G_1')$ and
$$
 \begin{aligned}
   \mathcal D_2&=G_1'''G_1'-3(G_1'')^2,\\
   \mathcal D_3&=-G_1^{(4)}(G_1')^2+10G_1'''G_1''G_1'-15(G_1'')^3 .
 \end{aligned}
$$
For $j=O(M)$ each of $w\ge j$, $\nu(\mathcal D_2)\ge j$
and $\nu(\mathcal D_3)\ge j$ occupies $P^{o(1)}$ classes
modulo $2^j$. For $w$ use Four Factors (5).
For the others put $z_1=y/x_1$, a change of variable
preserving dyadic distances. Direct expansion gives
$$
 \frac{y^6}{6}\mathcal D_2
  =-d^4 A^2 z_1^6-B^2+
           AB(d^3z_1^4+dz_1^2-4d^2z_1^3).
$$
If $B$ is odd this is odd. Otherwise $A$ is odd and
the minimum coefficient valuation is at most $4b$,
attained once unless $\nu B=b$ or $3b$.
In the first tie divide by $2^{2b}$. The constant and
quadratic terms have odd coefficients and all others
are divisible by four. Differences of the polynomial
on one odd class modulo four have valuation exactly one
plus the input difference valuation. In the second tie
divide by $2^{4b}z_1^2$. The constant and quartic terms
now have odd coefficients, the linear coefficient is
divisible by eight and the coefficients of $z_1^2,z_1^{-2}$
by four. The same difference test gives exactly two plus
the input difference valuation, proving the second count.

For $u=Adz_1^2$, $v=dz_1$ we have
$$
 \begin{aligned}
 -y^9\mathcal D_3/24
  &= (uv^3+B)(u+B)^2-5(uv^2+B)(uv+B)(u+B)+5(uv+B)^3\\
  &=u^3v^3+B^3+u^2 B(1-5v+10v^2-3v^3)
                  +u B^2(-3+10v-5v^2+v^3).
 \end{aligned}
$$
Again $B$ odd gives odd. Otherwise put $j_0=\nu B$.
The four valuations are $6b,3j_0,2b+j_0,b+2j_0$.
The minimum occurs once except at $j_0=b,4b$.
At $j_0=b$ the three minimal terms have odd sum after
division by $2^{3b}$. At $j_0=4b$ divide by $2^{6b}$ to
obtain an integral polynomial in $z_1$ congruent modulo
two to $z_1^9+z_1^4$. Its derivative is odd on odd inputs,
so lifting gives at most $O(2^{6b+3})$ classes at depth
$j$. This proves the third count.

### Fourier coefficients on one class

Define the transform on a residue class $\mathcal C$
of odd $y$ by
$$
      T_\mathcal C(n)=q_0^{-1/2}
               \sum_{y\bmod q_0,\ y\in\mathcal C}
                      e((f(y)+ny)/q_0).
$$
Take $\mathcal C$ given by $y\equiv y_0\bmod 2^L$ with
$w$ fixed and $w+5\le L$, $2L+w\le K-4$.
The support is contained in
$n\equiv-G_1(y_0)\bmod 2^{L+w}$.
Indeed average shifts by multiples of $2^{K-L-w}$.
Terms of degree at least two vanish modulo $2^K$ by
the quadratic coefficient valuation $w-1$ and
$3(K-L-w)\ge K+4$. Also $G_1$ is constant modulo
$2^{L+w}$ there. This support argument works even if
$w$ is only a common lower bound.

For exact $w$ and $n$ in that supporting progression, the
equation $G_1(y(n))=-n$ has a unique solution in the class
over $\mathbb Z_2$. Indeed the map
$$
       t\mapsto2^{-L-w}(G_1(y_0+2^L t)-G_1(y_0))
$$
is an integral convergent power series with unit linear term
and even nonlinear coefficients. The inverse exists by lifting
and is again an integral convergent power series. Isolate
the linear term and solve iteratively from zero, contracting
the coefficient supremum norm by a factor of at least two.
Put $U(n)=f(y(n))+ny(n)$. We have
$$
         T_\mathcal C(n)=c_\mathcal C e(U(n)/q_0),\qquad
                   |c_\mathcal C|=2^{w/2}.                    \tag{3}
$$
In fact at $y=y(n)+2^L t$ the phase argument is
$$
 U(n)+2^{2L+w-1}d(n)t^2(1+8R_n(t)),
            \qquad d(n)=2^{-w}G_1'(y(n)),
$$
where $R_n$ is an integral convergent series. The binomial
series gives a square root of $1+8R_n$ equal to one plus
an even integral series. Multiplying $t$ by that square
root permutes each residue ring by lifting. Since $d(n)$
is constant modulo eight, we may replace it by a fixed
unit using another square root. The resulting quadratic
Gauss sum has magnitude $2^{(a+1)/2}$ on a full period
modulo $2^a$, $a=K-2L-w+1\ge2$, by squaring and summing
the linear differences. Counting the $2^{K-L}$ terms
and normalizing proves (3), including constancy of the
multiplier on the progression.

### Completion bound

For the full selected class modulo four write $T(n)$
for its transform. For every interval of dual indices $I$
of length at most $Y$, $1\le Y\le q_0$, we have
$$
          Y^{-1}\sum_{n\in I}|T(n)|
                   \ll P^{o(1)}(1+2^{K/6}/Y).                \tag{4}
$$
Indeed set $W_0=\lfloor K/3\rfloor-10$. For each $w<W_0$
partition into classes with $L=w+5$. There are $P^{o(1)}$
classes and their contribution is
$$
                \ll P^{o(1)}(2^{-3w/2}+2^{w/2}/Y)
$$
by (3) and support. For $w\ge W_0$ use $L=W_0+5$ and the
support at the common lower bound. The trivial bound
$2^{K/2-L}$ for each coefficient gives the same estimate
with $w$ replaced by $W_0$.

For any interval of length at most $\min(P,q_0)$, complete
by additive Fourier inversion modulo $q_0$. For
$|n|\le Y_0=\max(1,q_0/P)$ the interval sum of
$e(-ny/q_0)$, after separating the initial linear phase
in $n$, has size and variation $O(q_0/Y_0)$.
On larger signed dyads of width $Y$ through $q_0/2$
separate the two endpoint phases of the geometric sum,
leaving a weight of size and variation $O(q_0/Y)$.
Thus by partial summation a bound for
$$
           Y^{-1}\left|\sum_{n\in I} T(n)e(\theta n)\right|   \tag{5}
$$
for $Y\ge Y_0$, $|I|\le Y$, $\theta\in\mathbb R$,
multiplied by $P^{o(1)}2^{K/2}/P$, suffices for the
absolute quotient sum normalized by $P$. One may also
use (4) dyad by dyad with the same factor.

## 3. Differencing after completion

On any interval of length at most $P$, for $5/4\le k\le9/5$
the absolute sum of the quotient divided by $P$ is at most
$$
       P^{o(1)}
        \begin{cases}
          P^{-(25-11k)/30},&k\le25/17,\\
          P^{-(5-2k)/7},&k\ge25/17 .
        \end{cases}                                           \tag{6}
$$
Subpower changes in these endpoints are harmless.
In the first range take $t=3$, $r=4(4k-5)/15$.
In the second take $t=2$, $r=2(3k-4)/7$. Set
$\mu=k-1$. In both cases
$$
      0\le2r\le\mu,\quad
      k-t\mu+2(1-2^{-t})r=2(\mu-r),\quad
      \mu-k/6\ge r/2^t .
$$
By completion it suffices to bound (5) by
$P^{-r/2^t+o(1)}$ for $Y\ge P^\mu$.

Let $D=\lceil r M/2^t\rceil$ and $q=\nu(\mathcal D_t)$.
Discard $w\ge D$ at cost
$P^{o(1)}(2^{-3D/2}+2^{K/6}/Y)$ by (4).
For $w<D$ and $q\ge D$, partition by $L=w+D+50$.
There are at most $2^{L-D}P^{o(1)}$ classes for each $w$,
each contributing $O(2^{w/2-L-w})$ by (3) and support.
Both discards cost $O(P^{-r/2^t+o(1)})$.
On the remaining classes take $L=w+q+50$, $L_0=L+w$.
All these uses of (3) satisfy its size conditions, with
$2^{L+w}\ll Y$ since $2r\le\mu$.

### Derivatives on the supporting progression

Implicit differentiation gives $U'=y(n)$ and
$$
       U^{(t+2)}=\frac{\mathcal D_t}{(G_1')^{2t+1}}
                    \bigg|_{y=y(n)},\qquad
       w_*=\nu(U^{(t+2)})=q-(2t+1)w.
$$
The Taylor coefficients satisfy
$$
     \nu([a^i]U(n+a))\ge -(2i-3)w-5(i-2)-\nu(i),
                            \qquad i\ge2.                     \tag{7}
$$
Indeed redo the inverse construction of §2 at $y(n)$ with
$w+5$ in place of $L$. By uniqueness this inverse agrees
on the original progression. The coefficient of degree $i-1$
in $y(n+a)$ has valuation at least $w+5-(i-1)(2w+5)$.
Use $U'=y(n)$.

Write $D_h U(n)=U(n+h)-U(n)$ and put
$$
             F(n)=\frac{D_{h_1}\cdots D_{h_t} U(n)}
                               {h_1\cdots h_t}
$$
for nonzero shifts divisible by $2^{L_0}$. For every
nonzero $a$ divisible by $2^{L_0}$ we have
$$
 \begin{aligned}
    \nu(F'(n+a)-F'(n))&=w_*+\nu(a),\\
    \nu(F(n+a)-F(n)-a F'(n))&\ge w_*-1+2\nu(a).
 \end{aligned}                                                 \tag{8}
$$
The terms of degree at most $t+2$ in $U$ give
$a U^{(t+2)}$ and $a^2 U^{(t+2)}/2$ respectively.
For $i>t+2$, after extracting the shifts and indicated
powers of $a$, each monomial has at least $i-t-2$ more
powers of increments. Adding $(i-t-2)L_0$ to (7) yields
a valuation strictly greater than $w_*$.

### Shift averaging

On the supporting progression of $n$ normalize by $Y/2^{L_0}$.
Use $t$ successive van der Corput shifts
$$
    r_i=2^{i-t}r,\quad h_i=2^{\lfloor(\mu-r_i)M\rfloor}v_i,
          \qquad 1\le v_i\le R_i=\lfloor2^{r_iM}\rfloor .
$$
They preserve the progression since $\mu-r>3r/2^t$
and have size $O(Y)$. Averaging translates of the sequence
extended by zero, applying Cauchy and opening the squares
at each step bounds the $2^t$ power of the absolute normalized
sum by a constant times
$\sum_i R_i^{-2^{t-i}}\ll2^{-r M}$ plus a constant times
the mean of the absolute normalized sums of
$e(h_1\cdots h_t F(n)/q_0)$ over the intersection intervals.
The linear twist disappears.

Put $d_1=\nu(v_1\cdots v_t)$ and $H_1=\nu(h_1\cdots h_t)$.
The weight at $d_1$ is $O((1+d_1)^2 2^{-d_1})$ so
$d_1\ge r M$ costs $O(M^2 2^{-r M})$. Otherwise take
$$
 \begin{aligned}
   u&=\lceil(K-H_1-w_*+1)/2\rceil\\
    &=(\mu-r)M-d_1/2+((2t+1)w-q)/2+O(1).
 \end{aligned}
$$
Then $u-L_0\ge(\mu-1.5r)M-1.5q+O(1)\gg M$ and
$u\le\mu M+O(1)$. By (8) the phase is linear on each
progression modulo $2^u$ with slope
$2^u h_1\cdots h_t F'(n)/q_0$ modulo one.
The numerator is dyadically integral by (8) and integrality
of $h_1\cdots h_t F$. For uniform residues modulo $2^u$
inside the given progression the slopes are uniform on
a translated grid of size $2^{K-H_1-w_*-u-L_0}\asymp 2^{u-L_0}$.
Indeed (8) shows that all slopes lie in one such translate
and coincide exactly for indices congruent modulo
$2^{K-H_1-w_*-u}$.

Geometric summation on these progressions, then harmonic
summation over the grid, gives the normalized bound
$$
 \begin{aligned}
       &\ll M2^u/Y+2^{-u+L_0}\\
       &\ll M2^{-rM}
           (2^{-d_1/2+(2t+1)w/2-q/2}+2^{d_1/2+3q/2})
 \end{aligned}
$$
since $2r\le\mu$. After averaging over $d_1$ and taking
$2^t$ roots this costs
$P^{-r/2^t+o(1)}2^{((2t+1)w+3q)/2^{t+1}}$.
For each $w,q$ there are at most
$2^{L-\max(w,q)}P^{o(1)}$ classes, each carrying an
additional factor $2^{w/2-L_0}$ by (3).
The product of these powers of two is at most one for
both $t=2,3$. Summing proves (6).

### Higher conductors

For $9/5\le k\le 2.8+o(1)$ the saving is
$(3-k)/6$ in exponent up to $o(1)$. Use the one-shift
argument of Four Factors §4 with shifts
$2^{\lfloor K/3\rfloor}v$ for $1\le v\le P^{1-k/3}$.
Each shift has size $O(P)$ so the diagonal in the normalized
square costs $O(P^{-1+k/3})$. In Four Factors (4) on
the differenced sum take length parameter $P$.
Its effective exponent in bits is
$2K/3-\nu(v)+o(M)\gg M$. The two terms save $1-k/3$
and $2k/9$ in exponent after averaging over $v$,
since the mean of $2^{\nu(v)/3}$ is bounded.
As $2k/9\ge1-k/3$, taking square roots proves the claim.

## 4. Critical centers

Partition the family of (2) into classes by requiring
both quotient characters to factor through $2^{\lfloor.715M\rfloor}$.
When $\kappa\ge15/11$ instead take $2^{\lfloor M\rfloor}$.
In this latter case all inner products between different
classes are $O(P^{-\Lambda(\kappa)+o(1)})$ directly.
Indeed $1-o(1)\le k\le\kappa+o(1)$, so apply Four Factors (4)
through $k=5/4$ and §3 above this. Subdivide the data
interval into $O(P_i/P)$ intervals of length at most $P$.

Now suppose $1.30\le\kappa<15/11$. Each class will omit
up to $P^{.0845}$ residues of $y$ modulo $2^s$,
$s=\lceil.26M\rceil$. We estimate the inner product
between two different classes, restricting to the intersection
of their allowed sets. Thus $k\ge.715-o(1)$.
Work again on intervals of length at most $P$ and normalize
by $P$. We detail the possible exceptions to a bound
$P^{-\Lambda(\kappa)+o(1)}$.

### Restricted completion

At $k\le.80$ remove full periods of length $q_0$.
Their normalized mean even with the omissions is
$O(2^{-K/2})$. Average shifts by multiples of
$2^{\lceil K/2\rceil+1}$, preserving the omissions.
This forces $G_1(y)=0$ through precision
$\lfloor K/2\rfloor-1$. After multiplying by $x_1 y$,
the congruence is linear with odd slope when $A$ is
odd and impossible otherwise. On the remaining interval
of length at most $q_0$, Four Factors (4) costs
$P^{2k/3-1+o(1)}$ after normalization by $P$, and
the omitted terms cost $O(P^{k-1-.1755})$ trivially.

For $k>.80$ the proof of (4) persists on the allowed
classes. For $w+5\ge s$ the original classes work.
Otherwise subdivide each former class modulo $2^{w+5}$
into classes modulo $2^s$. Formula (3) applies as
$3s<K-4$. At any $n$ at most one subclass of a former
class contributes by uniqueness of the inverse in §2.
The same statements hold for the omitted set.
Full periods have mean $O(2^{-K/2})$ as before.

For $k\ge1.30$ use (6) on the unrestricted interval.
To subtract the omitted contributions, use (4) on
$w\ge.03M$. Their cost in (5) is at most
$P^{o(1)}(P^{-.045}+2^{K/6}/Y)$.
For $w<.03M$, each omitted residue is a working class
in (3) since $2^{s+w}\ll Y$ and the valuation condition
is constant there. Each costs $O(2^{-s})$ by support.
The resulting normalized cost after completion is
$O(P^{k/2-1-.045+o(1)})$, sufficient since
$(4k-5)/30<.045$.

For $.80<k\le1.30$ use (4) separately for each $w$
and dual dyad of width $Y\ge\max(1,2^K/P)$, including
the central interval. The first term after completion
saves at least $.35$ in exponent. The remaining term is
$$
                 \ll P^{o(1)}2^{K/2-M+w/2}/Y,
                    \qquad w\le W_0,                           \tag{9}
$$
where the top level includes all greater valuations.
It saves at least $.3473$ for $k\le.979$ or $k\ge1.042$
by the bounds $2k/3-1$ and $-k/3$ for its exponent.
The same holds at $w<.305M$ since $-1/2+.305/2<-.3473$.
Elsewhere $Y>P^{.043}$ suffices since
$2(1.042)/3-1-.043<-.3473$.

For each remaining $K,Y$ take common dual dyads for
all pairs. By the support calculation in §2 a
contribution to (9) requires an allowed odd $y$ with
$$
   \nu G_1'(y)\ge.305M,\qquad \nu(G_1(y)+n)\ge.610M,\qquad
                 n\in\mathbb Z,\quad |n|\ll Y .              \tag{10}
$$
Here $w\ge.305M$ so $w+5>s$. Call the possible residues
$y\bmod 2^s$ satisfying (10) without any omissions
the centers of the pair at those parameters.

### Intersecting two critical conditions

View the character pairs as vertices. Between two distinct
vertex classes, the union of all centers, even over all
the indicated dyads, has bounded size. In fact represent
the two characters at each vertex on $1+4\mathbb Z_2$
by logarithm coefficients $a_\xi,b_\xi$ at denominator
one, so that for the quotient of vertices $\xi,\xi'$
the coefficients in §2 are
$$
     A=2^K d(a_\xi-a_{\xi'}),\qquad
     B=2^K(b_\xi-b_{\xi'}).
$$
One can use arbitrary compatible lifts. Differences
of lifts have valuation at least $-2$.
As $k\ge.979$ here, $K$ is determined by the two
classes, and $A,B$ are fixed modulo
$2^{K-\lfloor.715M\rfloor}$. In (10) necessarily
$A$ is odd, $\nu(B)=b$ and
$$
       (y/x_1)^2\equiv-B/(dA)
              \pmod{2^{\lceil.305M\rceil-b}}.
$$
Reduction to precision $s$ still gives a fixed right
side since $.979-.715>.26$. An odd square has at most
four roots at this precision. Also $G_1(y)$ and $n$
are odd, and the centers are unchanged on reversing a pair.

Fix two target vertices. For any fixed $K,Y$ as in (10),
the number of possible classes of a common source vertex
admitting **distinct centers** on the two edges is
$O(Y^2)$. To see this fix $n,n'$ and use witnesses $y,z$.
One can lift each to an exact critical point in
$\mathbb Z_2$ without changing its center or the second
congruence in (10) through precision $\lfloor.605M\rfloor$.
Indeed the odd square root above lifts with at most the
last bit lost, by changing the penultimate bit at each
new precision if necessary. The inverse map preserves
distances. The change in $G_1$ then has valuation at
least $.610M-O(b+1)$ by Taylor expansion.
At an exact critical point we have
$B=-dAy^2/x_1^2$ and $G_1=A/x_1^2$. Hence
$$
          A\equiv-n x_1^2,\qquad B\equiv n d y^2
                        \pmod{2^{\lfloor.605M\rfloor}} .
$$
Subtract the two sets of congruences, canceling the
common source. After dividing the second by $d$ and
expanding the first we obtain, with known $D_1,D_2$,
$$
     n y-n'z\equiv D_1,\qquad
     n y^2-n'z^2\equiv D_2
                        \pmod{2^l},\quad l=\lfloor.600M\rfloor .
$$
The losses of $O(b+1)$ bits are harmless.

Thus $F(y)=n'n y^2-(ny-D_1)^2-n'D_2$ vanishes modulo
$2^l$ and $F'(y)\equiv2nn'(y-z)\bmod 2^l$.
The derivative valuation $t_0<.261M$ by distinct centers.
There are at most two possible residues for $y$ modulo
$2^{\lfloor.338M\rfloor}$. Indeed fix one solution $y$.
Any other solution $y+h_1$ with $\nu(h_1)<l-t_0$ satisfies
$$
        h_1(F'(y)+n(n'-n)h_1)\equiv0\bmod2^l .
$$
This forces $\nu(n(n'-n))+\nu(h_1)=t_0$ and fixes $h_1$
modulo $2^{l-t_0}$. All others have $2^{l-t_0}\mid h_1$.
These residues determine the source class by the critical
congruences, since $K-\lfloor.715M\rfloor\le.327M+1$
and $b=o(M)$. Signs of characters factor through four
and do not affect this class. The $O(Y^2)$ choices of
$n,n'$ prove the assertion.

## 5. Omissions and the fourth moment

It suffices to work on one dyadic band of the amplitudes in
(2), say $u\le |Z_\xi|\le2u$ with the lower bound clipped
at the stated threshold. There are $O(M)$ bands. Count
only vertices of this band, numbering $N_0$.
For $\kappa<15/11$ call a class heavy if it has at least
$N_0P^{-.084}$ vertices. For each class omit residues as
follows, using the unions of centers over all the indicated
parameters in (10).

* Omit all centers between this class and any other heavy class.
* For each residue take all other classes for which some
  pair of vertices across the two classes has this center.
  Omit the residue if these other classes together contain
  at least $N_0P^{-.084}$ vertices.

The bounded number of centers per class pair gives
$O(P^{.084})\le P^{.0845}$ omissions per class.
For each fixed $K,Y$ retain directed edges between different
classes satisfying (10) on the intersection of the allowed
sets. Choose one surviving center per edge. Both endpoint
classes are light. If $d_\xi$ counts outgoing edges, then
$$
       \sum_\xi d_\xi^2\ll N_0^3 P^{-.084}(1+Y^2).
$$
Indeed for any source, at most $N_0P^{-.084}$ edges can
use a given center, which handles pairs with the same
center. For different centers fix both target vertices.
There are $O(Y^2)$ source classes by §4, all light.

By Cauchy there are $O(N_0^2 P^{-.042}Y)$ edges.
Their total cost from (9) is at most
$$
       N_0^2 P^{-.042+o(1)}Y\cdot P^{2k/3-1}/Y
                          \le N_0^2 P^{-.3473+o(1)}
$$
since $k\le1.042$. This survives summing the polynomially
many $K,Y,w$. Including the other contributions of §4,
the sum of absolute restricted inner products between
vertices in different classes is at most
$N_0^2P^{-\Lambda(\kappa)+o(1)}$. For $\kappa\ge15/11$
this already held with no omissions.

Let $M_\mathcal C$ denote the allowed set for class
$\mathcal C$ and put
$$
       W_\mathcal C=\sum_{\xi\in\mathcal C}|Z_\xi|^2 Z_\xi T_\xi,
       \qquad S=\sum_\xi |Z_\xi|^4\asymp N_0 u^4.
$$
By [Four Factors (8)](paired-intact-halasz.md#mixed-fourth-moment-on-a-block)
and Cauchy,
$\sum_\mathcal C\|W_\mathcal C\|_2^2\ll P^{o(1)}S$.
Indeed the proof there works for either class modulus,
as each residue occurs $O(P_i/q)$ times for a modulus
$q\le P_i$. Restriction can only decrease these norms.
The change in each $Z_\xi$ on restriction is
$O(P^{-.1755})=o(u)$ by the bounded weight and residue count.
Consequently
$$
 \begin{aligned}
    S^2&\ll\left|\left\langle a,\sum_\mathcal C
                         \mathbf1_{M_\mathcal C} W_\mathcal C
                           \right\rangle\right|^2\\
       &\ll P^{o(1)}S+P^{-\Lambda(\kappa)+o(1)}N_0^2 u^6
          \le P^{o(1)}S+o(S^2).
 \end{aligned}
$$
Absorption and summation over bands prove (2).

## 6. Returning to the physical rows

Write
$$
  a=1-G,\quad X_1=X^a,\quad
  J=(j/m-.8G)/a,\quad Q=2^j .
$$
Then $W\asymp X_1$, $a\ge1-h-o(1)$ and
$$
    Q=X^{.8G} X_1^{J+o(1)},\qquad
    HQ/\tau=X_1^{.2+J+o(1)}.                                \tag{11}
$$
Unless otherwise specified, measure all prime and factor
exponents below in base $X_1$. We must cover $J\le J_*$.

### Common selection

Use [Odd Numerators §12](paired-intact-odd-numerators.md#12-including-the-smooth-inputs)
for the initial removals, with the following parameters.
The largest-prime branch $P^+(W)>X^{.2}/g$ is within
its (1) since $j/m<.334$. Equality costs $o(1)$.
Extend the two-prime branch of
[Smooth Slots §4](paired-intact-smooth-slots.md#4-two-prime-factors-below-the-progression-threshold)
through $G\le.022$. Indeed the lower prime exponent
in base $X$ is at least $.2-.022-.16(h-.022)>.158$.
Use $.158$ in place of $.165$ there and $.684$ in place
of $.67$ for the upper exponent on $gA$ there.
Then $H\ge X^{.122}$ and $Z/H\gg X^{-.16(h-G)}$ still
gives $Z\ge H^{5/6+.005}$. The bound for the cofactor
$A$ there remains
$$
     H/(Z^2 A)\ll X^{-.6-G-(2/3)(h-G)+o(1)}
                   \le X^{-.696}.
$$
The quotient reduction through $X^{.47}$, last removal
and final counts for $Q\le X^{.49}$ therefore have the
same margins. For every odd numerator the reduced
denominator in those counts is still $Q X^{-o(1)}$.
Use the same short-denominator cutoff below $\zeta/2$
as in Odd Numerators §12. Both removed branches allow
arbitrary real row twists and their selections are
independent of the frequencies.

Fix $0<\eta<10^{-10}$ sufficiently small for the allowed
loss of mass. On the remaining rows use the tiny mark,
simplicity, valuation and color conditions of Odd Numerators
§12. Thus choose $\epsilon$ sufficiently small depending on
$\eta,\zeta,\delta$, mark a prime in $[X^{\epsilon^2},X^\epsilon]$
and impose simplicity above $X^{\epsilon^2}/2$ and distinct
colors above $X^\epsilon$. Require
$$
   \omega(W),\quad \nu(W),\quad
             \max_{p\mid W}\nu(p-1)\le(\ln m)^2 .
$$
Require the part supported through $X^\epsilon$ to be
at most $X_1^\eta$. Discard the band of prime exponents
within $10^5\eta$ of $1/7$ in base $X_1$. With $K_0$
colors these exclusions together cost
$$
 O(\epsilon/\eta+1/\ln(1/\epsilon)+\epsilon^{-2}/K_0+\eta)+o(1)
$$
by the same first and second moments and coloring there.
All parameters may be fixed so the total loss is below
$\delta$. None of the restrictions depend on $j,l,I,\theta$.

For $J\le8/35$ use the crossing of Odd Numerators §12,
with its finer bins and total endpoint error below $\eta$.
The tightened two-prime and band exclusions are compatible.
Throughout, its ordinary rank argument applies to
$W=A U$ where $A$ uses only primes above $X^\epsilon$,
$(A,gU)=1$ and
$$
             \min(A,U)\gg X_1^{.2+J+\eta}.
$$
The slack is $a\eta$ in base $X$, enough for the tiny
mark proof with $\epsilon$ sufficiently small. In its
shift construction use $a_0/m\le.034\epsilon^2$ since
$j/m<.334$, so the displacements are still at most
$X^{.19\epsilon^2}$. All other margins there persist.

### Large triples

For $8/35<J\le J_*$ put
$$
   \alpha=.2+J+\eta,\quad \beta=.8-J-\eta,\quad
   y=\beta-\alpha=.6-2J-2\eta>.09329 .
$$
Take bins of exponent width at most $\eta$ above
$X^\epsilon$, breaking ties by color. Cut also at all
thresholds used in each estimate. Bins depending on $j$
only partition the selected rows and never change the
common selection.
Every prime has exponent at most $.2$. When $G\le.022$
the second largest has exponent at most
$$
          (.2-G-.16(h-G))/(1-G)\le.17692 .
$$
When $G>.022$, three together have exponent at most
$(.6-3G)/(1-G)<.5461<\beta$.

Let $u,v,w$ denote the first three prime exponents in
decreasing bin order, with lower endpoints $u',v',w'$.
There are at least three by the tiny-part cap. First handle
patterns with $u'+v'+w'+3\eta>\beta$, hence $G\le.022$.
Start the crossing product with the first two primes,
whose combined exponent is at most $.37692+2\eta$.
A further prime above $X^\epsilon$ is eligible if its
lower endpoint is at most $\beta-u'-v'-3\eta$.
Thus every eligible prime has exponent at most $\beta-u-v$.
At most three further primes are ineligible, as four
would give total exponent exceeding
$$
              4\beta-3(u+v)-12\eta>1.04 .
$$
Including the first two the available exponent is at least
$1-3(.17692+\eta)-\eta>\alpha$. Also
$$
           \alpha-u-v\le\alpha-\beta+.17692+4\eta<y-\eta
$$
by the bound on $w$. Append eligible primes in decreasing
bin order until reaching exponent $\alpha$. If the first
crosses, the exponent is at most $\beta$ by eligibility.
Otherwise every later eligible prime has exponent at most
$\alpha-u-v+\eta<y$. Thus the crossing always occurs
in $[\alpha,\beta]$, giving ordinary rank.

### Four marks

In the remaining patterns every triple has exponent at
most $\beta$. Call primes of exponent above $y$ large and
those above $X^\epsilon$ through exponent $y$ medium.
Begin with up to the first three large primes in decreasing
bin order and append all medium primes in fixed order,
stopping at the first product of exponent at least $\alpha$.
Any such crossing gives ordinary rank. If still short,
there are at least seven large primes. Otherwise at most
three remain and each has exponent at most $\alpha/3+\eta$
by comparison with the initial three, giving total exponent
at most $2\alpha+4\eta<1$.

Append a smallest remaining large prime by bin order and,
if still short, a second smallest. This suffices since
$5y>\alpha$. If a second appending is needed at least five
large primes remain after the first. Indeed each remaining
exponent is then at most $(\alpha-y)/3+\eta$ by the
initial three. With at most four left the total exponent
would be at most $\alpha+4(\alpha-y)/3+5\eta<1$.
Again any crossing through exponent $\beta$ gives ordinary
rank. In each ordinary rank case both exact comparisons
before and after the crossing are on the crossing product,
all other tests separating by bin and color.

Otherwise let $A$ be the product before the last appending
and $p_1$ that last prime. Write
$$
 W=A U,\qquad U=p_1p_2p_3p_4 b_0,\qquad
         A<X_1^\alpha,\quad Ap_1>X_1^\beta .
$$
With exactly seven large primes, $U$ has exactly four
and $b_0\le X_1^\eta$. With at least eight large primes
it has at least five. In the latter case choose three
others in fixed order to join $p_1$. Use dyadic scales
$P_i=X_1^{\pi_i}$ of $p_i$, $A_0=X_1^z_A$ of $A$,
and $B_*$ of $b_0$.
Put $U_0=B_*\prod_i P_i$, $B_i=U_0/P_i$. Then
$$
 \begin{aligned}
      &\pi_1\ge y-\eta,\qquad
         \pi_1-2\eta\le\pi_i\le\alpha/3+2\eta,\\
      &\beta-\pi_1-o(1)\le z_A\le\alpha+o(1),\qquad
                        \log_{X_1}B_i\le\alpha+2\eta+o(1).
 \end{aligned}                                                  \tag{12}
$$
The last estimate uses $U/p_1\le5 X_1^\alpha$ and the
ordering of the remaining primes.

## 7. Contributions to the collision count

Use [Four Factors §§5–6](paired-intact-halasz.md#5-collision-count-for-the-marked-factor)
with the present partition. The only new mixed test is
$Ap_1>X_1^\beta$, with $p_1$ identified within $U$ by color.
For fixed $U$ it merely further restricts the interval of
$A$, so the same cyclic Fourier separation costs $O(m)$.
All other tests are on one factor or on the bin pattern.
Before the rational twist, the square of the normalized
bound in Four Factors §6 is at most
$$
          X_1^{o(1)}
              (1+HQ/(\tau A_0))\frac{HQ}{\tau}
                        \frac{E_U}{U_0^2},                   \tag{13}
$$
where $E_U$ counts pairs from the $U$ side with
$|\ln(U/U')|\ll\tau$, equal residue modulo $H_o Q$
for $H_o$ the odd part of $H$, and equal $\varphi(gU)$
modulo $Q$. Indeed $(gU,A)=1$ by the colors, and the
two-coordinate Fourier norm is $Q X^{o(1)}$ for every
odd $l$. Only $A\bmod Q$ is used on the other side
in the collision bound.

By Four Factors (10) the estimate to use is
$$
     E_U/U_0^2\ll X_1^{o(1)}\tau\,
         \mathbb E_{\chi_o,\chi_1,\chi_2}
           \int_{|t|\le1/\tau}|Z_0Z_1Z_2Z_3Z_4|^2\,dt .
$$
Here the preliminary conditions ensure
$\nu(U),\nu(\varphi(gU)),b_i=\nu(p_i-1)=o(m)$.
At fixed valuations we use the four independent integer
sums from that proof,
$$
      Z_i=P_i^{-1}\sum_{p_i}\chi_o(p_i)e(t\ln p_i)
                     \chi_1(p_i)\chi_2((p_i-1)/2^{b_i}),
$$
with prescribed $b_i$. We use the cofactor sum $Z_0$
of Four Factors §5, in particular $|Z_0|\ll1$.
The groups are those of characters modulo $H_o$,
$2^{j-\nu(U)}$ and $2^{j-\nu(\varphi(gU))}$ respectively.
Their last two sizes have product $Q^2 X_1^{o(1)}$.
Enlarging to these domains is on the positive pair
count, keeping the formal totient product
$\varphi(gb_0)\prod_i(p_i-1)$.

Take $s_i=J-.3+\pi_i/2+10\eta>0$.
On $|Z_i|\le X_1^{-s_i}$ the contribution to $E_U/U_0^2$
is at most
$$
       X_1^{-2s_i+o(1)}(B_i^{-1}+\tau/(HQ))
$$
by the complementary mean square of Four Factors §5.
As $A_0B_i$ has exponent $1-\pi_i+o(1)$ and both factors
have exponent at most $\alpha+2\eta+o(1)$, (11)–(13)
give exponent at most
$$
             2J-.6+\pi_i+6\eta-2s_i+o(1)<-10\eta .
$$

For the remaining contribution fix $\chi_o,t$. Suppose
a band has $|Z_i|\asymp X_1^{-\sigma_i}$ for one chosen
mark with $\sigma_i\ge0$, and
$|Z_1\cdots Z_4|\ll X_1^{-S}$.
Choose $\rho\le\pi_i$, $\rho>.09$, $D\ge0$ and
$1.30\le\kappa\le2.8$ such that
$$
       \kappa\rho\ge J-D,\qquad
           2\sigma_i\le\rho\Lambda(\kappa)-\eta .             \tag{14}
$$

Take cosets of the subgroup in the two dyadic coordinates
factoring through $2^{\lfloor\kappa\rho\log_2 X_1\rfloor}$,
using an entire coordinate group if its modulus is smaller.
By (11) there are at most $X^{1.6G}X_1^{2D+o(1)}$ such
cosets. Within each apply (2) with $P=X_1^\rho$,
$\epsilon_0=\eta$ and with the odd character and real
twist absorbed in the bounded weight, conjugating the
dyadic characters if needed. The margin in (14) permits
the constant in the band size. Each coset therefore has
at most $X_1^{4\sigma_i+o(1)}$ pairs on this band.
Its contribution after summing the cosets and dividing
by the dyadic group sizes is bounded by
$$
        X^{1.6G}Q^{-2}X_1^{2L+o(1)}
            =X_1^{2L-2J+o(1)},\qquad L=D+2\sigma_i-S .
$$
This applies also to the contribution to $E_U/U_0^2$.
The resulting exponent in (13) is at most
$2L+.2-J+(.2+J-z_A)_++o(1)$. Since $z_A\le\alpha+o(1)$,
it suffices that
$$
                     L\le(z_A-.4)/2-2\eta .                    \tag{15}
$$

## 8. Choosing a mark

### At least eight large primes

At least four large primes occur in $U/p_1$, so
$4\pi_1\le\alpha+9\eta$, giving $\pi_1<.11334$.
Thus $z_A>.433$ by (12). Use the small-value estimate
only for $i=1$. On the remainder take dyadic bands of
$\max_i|Z_i|\asymp X_1^{-\sigma}$ with $i$ attaining
the maximum and $0\le\sigma\le s_1+o(1)$. We take
$$
      \sigma_i=\sigma,\quad S=4\sigma,\quad
      D=.015+2\sigma,\quad \rho=\pi_1-2\eta,\qquad
       \kappa=\max(9/5,(J-D)/\rho).
$$
Here $\rho>.093$, $2\sigma<.0201$ and $\kappa<2.8$.
The margin in (14) follows from
$$
 \begin{aligned}
      .2\rho-2\sigma&\ge.6-2J-.8\pi_1-22\eta>.002,\\
      \rho/2-(J-D)/6-2\sigma
         &\ge.5025-11J/6-\pi_1/3-20\eta>.0002 .
 \end{aligned}
$$
Now $L=.015$ satisfies (15).

### Exactly seven large primes

Use the small-value estimate on each mark. On the remaining
dyadic bands put $|Z_i|\asymp X_1^{-\sigma_i}$ with
$0\le\sigma_i\le s_i+o(1)$, and write
$$
        S=\sum_i\sigma_i,\quad
        \Delta=1/7-\pi_1,\quad \Sigma=\sum_i\pi_i.
$$
Since at most six primes can lie above the discarded band
and $p_1$ is smallest by bin order, $\Delta\ge90000\eta$.
The initial three dominate each of the four remaining
exponents up to $2\eta$. Hence
$$
 \begin{aligned}
     2\Sigma-\pi_1&\le1+6\eta,\\
     z_A&\ge\max(3/7-6\eta,\ 1-\Sigma-2\eta,\ 3\pi_i-6\eta).
 \end{aligned}                                                  \tag{16}
$$
The first inequality compares marks 2 through 4 with the
initial three. For the first lower bound on $z_A$ use
$\pi_i\le z_A/3+2\eta$ and the tiny part $b_0\le X_1^\eta$.

Choose the mark $i$ attaining
$$
    r_0=\min_{1\le u\le4}
            \{\sigma_u-c_0(\pi_u-\pi_1)\},\qquad c_0=.1735 .
$$
Put $\rho=\pi_i$, $\lambda=2\sigma_i+4\eta$ and
$$
        \kappa=(25\rho-30\lambda)/(11\rho),\qquad
           D=(\max(J,.25)-\kappa\rho)_+ .
$$
We have $r_0\le\sigma_1\le J-.3+\pi_1/2+11\eta$,
so that
$$
       0<\lambda\le2J-.6+.653\pi_1+.347\rho+26\eta
                              <.347\rho
$$
since $2J_*-.6+.653/7<-.000008$. Thus
$1.30<\kappa<25/11$. In (14) we have
$\rho\Lambda(\kappa)\ge\lambda$. Indeed the first
branch follows by definition and for the other two use
$$
      (5-2\kappa)/7\ge(25-11\kappa)/30
                        \quad(\kappa\ge25/17),
      \qquad (3-\kappa)/6\ge(5-2\kappa)/7
                        \quad(\kappa\ge9/5).
$$

If $D=0$, then
$$
       L\le\sigma_i\le (25\rho-11(.25))/60
                        <\max(1/70,1.5\rho-.2)-.0005 .
$$
The last comparison follows at $\rho=1/7$ and hence on
either side by slopes. This proves (15) by (16).

If $D>0$, we have $S\ge4r_0+c_0(\Sigma-4\pi_1)$. Hence
$$
 \begin{aligned}
     L &\le J_*-25\rho/11+82\sigma_i/11-S+11\eta\\
       &\le J_*-25\pi_1/11+38r_0/11
                            -c_0(\Sigma-4\pi_1)+14\eta .
 \end{aligned}
$$
Indeed the coefficient of $\rho-\pi_1$ is
$(-25+82c_0)/11<0$ and $\rho-\pi_1\ge-2\eta$.
Insert the upper bound on $r_0$ to obtain
$$
   L+\Sigma/2\le (49J_*-11.4)/11+
                  (4c_0-6/11)\pi_1+(.5-c_0)\Sigma+60\eta .
$$
At $\pi_1=1/7$, $\Sigma=4/7$ the expression without
the error equals $.3$. By (16), $\Sigma\le4/7+3\eta$,
and $4c_0-6/11>.148$. Thus the actual bound is
$\le.3-.148\Delta+61\eta<.3-10\eta$.
Now $z_A\ge1-\Sigma-2\eta$ gives (15).

### Completion of the estimate

All bands in (13) therefore save a fixed power, absorbing
the polynomially many dyadic and valuation subdivisions.
As in Odd Numerators §12 the rational twist with denominator
$d'$ costs at most $(d')^2$ by splitting factor residues
modulo $Hd'$ after fixing the original classes modulo $H$.
Taking $c$ sufficiently small gives (1).
For the additional affine term $b'r$ use the same argument
as in the affine extension there. The odd-denominator part
after substituting $r=(AU-x)/H$ is constant on the given
product congruence. Refining the first Fourier coordinate
to modulus $2^{\nu(H)}Q$ preserves the norm bound
$Q X^{o(1)}$ by $\nu(CH+b')=o(m)$, and collision counts
can only decrease. The record and adaptive digit consequences
follow by the same expansion as in Odd Numerators §§11–12,
paying for omitted rows on the bounded tests before
sending $\delta$ to zero.

## 9. Reaching one third for larger gcd

In fact (1) and all its stated consequences hold through
the following upper endpoint for $j/m$,
$$
  \boxed{\displaystyle
   \max\{.2+G,\ .8G+(1-G)J_G'\},\qquad
      J_G'=\begin{cases}
            J_*,&G<1/8,\\
            413/1560,&G\ge1/8 .
            \end{cases}}                                      \tag{17}
$$
In particular this includes $j/m=1/3$ for $G\ge107/835$.
We retain the common selection in §6, making two more
thin band exclusions on the remaining smooth branch.
Discard primes with $\log_X p$ within $100\eta$ of
$.2-G$ or $\log_{X_1}p$ within $10^5\eta$ of $1/13$,
at cost $O(\eta)+o(1)$ by the same counts.
Here $j/m<.345$ throughout. The preliminary removals in
§6 still apply and we use $.035\epsilon^2$ in place of
$.034\epsilon^2$ for the tiny mark, keeping the shift
bound $X^{.19\epsilon^2}$.

For $j/m\le .2+G$ simply multiply primes above $X^\epsilon$
in bin and color order until first reaching $X^{.4+10\eta}$,
possible by the tiny-part cap. The exponent in base $X$
is at most $.6-G-90\eta$ by the first band exclusion.
Both factors are therefore large enough for ordinary rank.

### The only exceptional count

Suppose $G\ge1/8$ and $J_*\le J\le413/1560$, in the
scaled notation of §6. Take
$$
           \alpha=.2+J+\eta,\quad\beta=.8-J-\eta,\qquad
                        y=\beta-\alpha>.0705 .
$$
The largest prime exponent in base $X_1$ is at most
$(.2-G)/(1-G)\le3/35$. Above $X^\epsilon$ classify
primes with exponents above $y-10\eta$ as large and
the others as medium, cutting also at this threshold.
Use bins fine enough that the total error from using
lower endpoints for any subproduct is below $\eta/2$.

At fixed number $k$ of large primes, the sums of lower
endpoints for these $k$ and any medium primes are
connected by steps of size less than $y$. Indeed change
one large prime at a time or insert or remove a medium
one. A sum in $[\alpha,\beta]$ gives ordinary rank
with at least half the former slack. In its absence,
for each $k$ all sums are below $\alpha$ or all are
above $\beta$.

The number $n$ of large primes is at most 14.
Take $k=\lceil n/2\rceil$. By choosing the largest
$k$ and all medium primes the maximum exceeds $\alpha$.
The minimum is below $\beta$ for $n\le12$ since
$6(3/35)<\beta$. For $n=14$ take the smallest seven,
giving a sum at most $.5+o(1)$. Thus only $n=13$
can remain. All six-prime choices with any medium
factors are below $\alpha$, and all seven-prime choices
are above $\beta$.

Write $W=A U$ with $A$ the largest six and all medium
primes, $U=p_1\cdots p_7 b_0$ the other seven and the
tiny part. Use increasing bin order for these seven,
and the scales of §6 with seven marks. For
$\pi=\pi_1$, $\rho=\pi-2\eta$ we have
$$
 \begin{aligned}
    & y-11\eta\le\pi\le 1/13-90000\eta,\qquad
               \pi_i\ge\rho>.0704,\\
    & (1-\pi)/2-3\eta\le z_A\le\alpha+\eta,\qquad
                    \log_{X_1} B_1\le\alpha+\eta .
 \end{aligned}                                                  \tag{18}
$$
Indeed $p_1$ is smallest in bin order and at most twelve
primes exceed the second discarded band. The initial
six dominate $p_2,\ldots,p_7$ in total up to the bin
error. Together with $b_0\le X_1^\eta$ this proves
the lower bound on $z_A$.

### Character counts for seven marks

Use §7 with seven independent integer marks. Its positive
collision estimate and complementary mean square are
unchanged, since each product still has $X^{o(1)}$
representations. Use the small-value term on $i=1$
only with $s_1=J-.3+\pi/2+10\eta>0$.
It saves a power as there by (18). On the remaining
bands of $\max_i|Z_i|\asymp X_1^{-\sigma}$ take
$0\le\sigma\le s_1+o(1)$ and set
$$
   D=.05-\pi/4+5\sigma-20\eta,\quad
   \lambda=2\sigma+4\eta,\qquad \kappa_0=J-D .
$$
Here $0<\lambda<.00643$ and
$$
 \begin{aligned}
        \kappa_0+14\lambda
          &\le 24J-6.95+11.75\pi+330\eta\\
          &\le 4\rho-10\eta .
 \end{aligned}
$$
The second line uses $24(413/1560)=6.95-7.75/13$
and (18).

In each coset with both quotient conductors at most
$X_1^{\kappa_0+o(1)}$ we claim at most $X_1^{4\sigma+o(1)}$
pairs attaining the given maximum on any one chosen mark.
Use Four Factors §4 with block modulus
$2^{\lfloor\rho\log_2 X_1\rfloor}$. As in §5 the local
mixed fourth moment applies since $P_i\ge X_1^\rho$.
It suffices to show that the normalized Gram entry between
different blocks is $O(X_1^{-\lambda+o(1)})$.
For this quotient use §2 notation with $M=\log_2 X_1$,
$P=X_1^\rho$ as length parameter and $k=K/M$.
Thus $\rho-o(1)\le k\le\kappa_0+o(1)$.
Subdivide into $O(P_i/P)$ intervals of length at most $P$.

For $k\le2\rho-8\lambda+\eta$ the required estimate
follows directly from Four Factors (4), since
$\rho-k/2\ge4\lambda-\eta/2$ and $k/3\ge\lambda-o(1)$.
Otherwise take two shifts $h_i=2^{a_i}v_i$,
$1\le v_1\le X_1^{2\lambda}$, $1\le v_2\le X_1^{4\lambda}$,
with
$$
 \begin{gathered}
    a_1,a_2\ge\eta M/2,\qquad
    a_1/M\le\rho-2\lambda-\eta,\quad
    a_2/M\le\rho-4\lambda-\eta,\\
    (a_1+a_2)/M=k-2\rho+8\lambda+\eta+O(1/M).
 \end{gathered}
$$
This choice is possible by the lower bound on $k$ in
this case and $k+14\lambda\le4\rho-9\eta$.
Both shifts are $o(P)$. As in §3 the fourth power of
the normalized quotient sum is bounded by $O(X_1^{-4\lambda})$
plus a constant times the mean absolute normalized
twice-differenced sum on intersection intervals.

For the twice-differenced sum the bound of Four Factors
(4) applies with
$$
 K'=\max(\alpha_1-3b,\gamma)-a_1-a_2-\nu(v_1v_2)
          =(2\rho-8\lambda-\eta)M-\nu(v_1v_2)+o(M)\gg M ,
$$
where $\alpha_1,\gamma$ are the conductor exponents
called $\alpha,\gamma$ in §2.
Indeed at denominator $2^{K'}$ the logarithmic derivative is
$$
  B_1(y)=A_1 F_{d h_1,d h_2}(1+d y)+A_2 F_{h_1,h_2}(y),
   \qquad F_{u,v}(x)=\frac{2x+u+v}{x(x+u)(x+v)(x+u+v)} .
$$
This follows by differencing $1/x$ twice and dividing
by $uv$, with $d=2^b$. The coefficients $A_1,A_2$
are dyadically integral, at least one odd.
At odd arguments $F'$ has valuation one and $F''$
valuation three, by reducing to $2/x^3$ modulo $16$
including derivatives. Thus
$\Pr(\nu(B_1')\ge t)\ll 2^{b-t}$ on odd residues at
depth at least $t$. Indeed this is immediate unless
$A_1$ is odd and $\nu(A_2)=b$. In that tie $B_1'/2^b$
has integral Taylor coefficients and derivative of
valuation three. Within each odd class modulo 16,
differences of its values have valuation exactly three
plus the input difference valuation, giving the bound.
All coefficients of $B_1$ at odd inputs are dyadically
integral, so the translated phase coefficients of degree
$j$ have valuation at least $-\nu(j)$. This verifies
the hypotheses of the geometric summation proof of
Four Factors (4).

The resulting terms are $2^{K'/2}/P$ and $2^{-K'/3}$
up to subpowers. Both save $4\lambda$ in exponent
after averaging since $2\rho>20\lambda+\eta$ and
$\mathbb E 2^{\nu(v_1v_2)/3}\ll1$.
Taking fourth roots proves the desired Gram estimate,
hence the claimed count.

The normalization of §7 now applies with $S=7\sigma$.
Here
$$
         L=D+2\sigma-S=.05-\pi/4-20\eta
                              \le (z_A-.4)/2-10\eta
$$
by (18), enough in (13) even with $z_A\le\alpha+\eta$.
This gives a power saving, proving (17) by the same
final steps as §8.
