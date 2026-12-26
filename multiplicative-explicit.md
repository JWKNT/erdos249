# Effective coefficients for a multiplicative right inverse

Use the [integral Laurent matrix](multiplicative-inverse.md) with
the more general starting interval
$$
       A_{j,n}=\frac{\varphi(n+j)}2[n+j],
       \qquad 0\le j<d,\quad B\le n\le R,
       \qquad d\ge1,\quad B\ge3.
$$
Here we allow inverses of all prime variables. Put $T=B+4d$.
For $R=O(T^2)$ there is an explicit right inverse
$\sum_{v\mid L} C_v[v]/[D]$ with integer matrices $C_v$ and positive
integers $D,L$ satisfying
$$
       \ln D=O(d\ln T),\qquad \ln L=O(d T^2).
$$
The largest index $v$ used and the sum of absolute integer coefficients
are at most $\exp(O(d\ln T))$. These estimates concern this construction.
The linear interval in the earlier result uses a separate proof.

## 1. An explicit adjugate for nonconsecutive offsets

Here is a direct alternative to using a polynomial ideal membership
bound. Over any commutative ring let $a_{B+t}$ be a sequence up
to $t=H$ with $H\ge d-1$. Suppose $r_i,c_j$ are nonnegative integers for
$1\le i,j\le d$ with $\max r_i+\max c_j\le H$. Put
$$
     \Delta=\det(a_{B+r_i+c_j})_{i,j\le d}.
$$
Then $\Delta I_d$ is a multiple on the right of the matrix
$(a_{B+s+t})_{0\le t<d,\ 0\le s\le H-d+1}$, with an explicit
multiplier homogeneous of degree $d-1$ in the $a$'s.
We can assume distinct $r_i$ and distinct $c_j$, since otherwise
the determinant vanishes.

Let $L_j$ replace $z_j^s$ by $a_{B+s}$ linearly. Define
$$
 D(\mathbf z)=\det(z_j^{r_i})_{i,j\le d}\prod_j z_j^{c_j},
 \quad
 D_j(\mathbf z,x)=D(\mathbf z)\prod_{k\ne j}
                         \frac{x-z_k}{z_j-z_k}.
$$
These are integer polynomials since the determinant is alternating.
In $D_j$ the degree in $z_j$ is at most $H-d+1$ and the other
degrees in $\mathbf z$ are at most $H$. Let
$$
       b_s(x)=\sum_{j=1}^d
             \left(\prod_{k\ne j}L_k\right)[z_j^s]D_j(\mathbf z,x).
$$
Lagrange interpolation gives
$\sum_j z_j^t D_j=x^t D$ for $0\le t<d$. Applying all the $L_k$
shows
$$
           \sum_s a_{B+s+t}\,b_s(x)=\Delta x^t.
$$
Reading the coefficients of $1,x,\ldots,x^{d-1}$ gives the
claimed multiplier. There is no division by a factorial.

As universal integer polynomials in the $a$'s these multipliers
have total coefficient mass $\exp(O(d\ln(H+2)))$. Indeed each
division by $z_j-z_k$ costs at most $H+1$ in absolute coefficient
sum by synthetic division in $z_j$ with root $z_k$. Multiplication
by each $x-z_k$ costs at most two. The starting determinant has
coefficient mass at most $d!$ and there are $d$ summands.

## 2. An isolated diagonal and its cost

Set $t=2d-1$ and choose a prime $T<p\le2T$. In this section
$a_n=\varphi(n)[n]/2$ for $n\ge B$. The $t$ by $t$ matrix
$$
       \left(a_{p(p+i-j)}-(p-1)x_p a_{p+i-j}\right)_{0\le i,j<t}
                         = x_p a_p I_t
$$
is diagonal by $a_{pn}=x_p(p-1+\mathbf1_{p\mid n})a_n$,
since $p$ divides $p+i-j$ exactly at $i=j$.
All arguments lie between $B$ and $H_0=6T^2$.
The determinant on the right is
$$
               ((p-1)/2)^t [p^{2t}].
$$

Expand the determinant on the left by multilinearity of the rows,
pulling out the factors $-(p-1)x_p$. In every term at least $d$
rows are of the same type. Choose $d$ of them and expand along
these rows by Laplace's rule. Each resulting term contains a
$d$-row determinant of the form in Section 1. Indeed its indices
are $s(p+i-j)$ with either $s=1$ or $s=p$, so write
$$
      s(p+i-j)=B+(s(p-t+1)-B+si)+s(t-1-j).
$$
The two offsets are nonnegative and their sum is at most
$H_0-B$. Section 1 therefore gives by explicit polynomial operations
an integer polynomial matrix $U_p$ satisfying
$$
            A U_p=((p-1)/2)^t [p^{2t}] I_d                 \tag{1}
$$
using columns $B\le n\le H_0-d+1$. This already gives a rational
Laurent inverse, using just Bertrand's postulate for the prime.

The number of expanded terms before determinants are evaluated is
at most $2^t\binom td$. In each term the adjugate uses $d-1$
sequence factors, the complementary determinant uses $t-d$,
and the row factors give at most $t$ more copies of $x_p$.
Coefficients of the sequence entries have magnitude $O(H_0)$.
Together with the bound in Section 1 this gives absolute coefficient
sum $\exp(O(d\ln T))$ and each individual monomial index is
$\exp(O(d\ln T))$ or smaller. All monomial indices divide
$$
           \operatorname{lcm}(1,\ldots,H_0)^{2t}.
$$
The logarithm of this common multiple is $O(d T^2)$ by Chebyshev's
bound.

To get integer Laurent coefficients we can use just two primes
$p,q$ in $(T,2T]$ with $(p-1,q-1)=2$. To verify existence, take
two independent uniform primes in the interval. The chance that
both equal one modulo four tends to $1/4$. For an odd prime
$l\le(\ln T)^3$ the chance that both equal one modulo $l$ is
$(1+o(1))/(l-1)^2$ uniformly by
[Siegel–Walfisz](cube.md#1-a-subset-sum-result-for-arbitrary-shifts).
Summing these upper bounds costs at most
$(1+o(1))\sum_{k\ge1}(2k)^{-2}<1/2$. For $(\ln T)^3<l\le2T$
the chance is $O((\ln T)^2/l^2)$ by counting integers in a class.
This sums to $o(1)$, so the desired pair exists. For small $T$
replace $T$ in the construction by a sufficiently large absolute
constant, which only affects the constants in the estimates.

Divide (1) by its monomial for each prime, then use ordinary
Bézout on $((p-1)/2)^t$ and $((q-1)/2)^t$ with coefficients at
most $(2T)^t$ in magnitude. This gives the integer Laurent inverse.
The common monomial denominator has index $D=(pq)^{2t}$ and all
numerator indices divide $L=D\operatorname{lcm}(1,\ldots,H_0)^{2t}$.
This proves all the cost bounds in the statement.

## 3. Sizes for exact isolation

In [the single-input construction](multiplicative-inverse.md#5-exact-isolation-of-one-free-input)
take $B=3$, replace the linear offset range by the present one and
choose the distinguished prime congruent to three modulo four
between $2H_0$ and $4H_0$ by the prime number theorem for this
fixed progression. Then the parameters can be chosen to satisfy
$$
 \ln N=O(d^3),\qquad
 \max_u|\ln(s_u/N)|+\ln(1+\textstyle\sum_{u,l}|z_{u,l}|)
                             =O(d\ln(2d)).
$$
Indeed in the notation of that construction, $u$ in the correction
has the form $k_j v/D$ with $v\mid L$. It suffices to take $N$
to be $4L$ times the lcm of $1,\ldots,H_0$, the product of the
off-target $k_j$ and the product of all primes appearing in the
ring or in those $k_j$. This gives the required divisibilities and
avoids the distinguished prime. The slope ratios and coefficient
sum bounds follow from the individual monomial and coefficient
bounds above. The slope ratios still have too much freedom to
ensure that the telescopes lie inside the prescribed scan.

## 4. A short inverse checked exactly

The [finite verification](experiments/multiplicative_inverse.py)
tests 720 field specializations of the linear interval theorem.
Separately it constructs a two-row Laurent inverse using just
columns $3,\ldots,9$ and verifies the matrix product symbolically.
For $r=[4/3]$ and columns $C_l=(a_l,a_{l+1})^{\mathsf T}$, the
combination
$$
       \sum_{l=3}^{k-1}r^{k-1-l}(C_l-(a_l/a_3)C_3)
$$
has first entry zero and second entry $a_k-r^{k-3}a_3$.
Taking $k=5,6,8,10$ gives, by the combinations in the script,
second entries $r-2$ and $1-r^2$, hence also $3$. Using $k=7$
and $a_7=3[7]$ gives a unit. The two inverse columns have 17 and
18 terms. With the unused primes removed the distinguished prime
can be $11$. Trial division checks the actual integer identity
at $n=1,2,9$ for both target choices. These finite checks are
separate from the proof for general $d$.
