# Long blocks at one scale from equal totients

For any prescribed terminal position in the bulk of the list
or at its end, there are long consecutive blocks of full inputs
with small first harmonic. The blocks at a given test start
are two neighboring windows of the same length. We may keep
every term of the other three columns and both references.
The estimate uses the original rows, signs and odd pairing.

Two bounds hold with arbitrarily small fixed losses. The
average modulus is at most $2/\pi$ and the average square is
at most $1/2$. The latter remains true if we insert an arbitrary
common factor of modulus one on each pair of windows. For
terminal position $L$ the windows can occupy a fraction
arbitrarily close to one of all $L$ slots. The positions left
out could still account for the whole gain.

The arithmetic is that many different squarefree multipliers
can be made to have **exactly the same totient** and almost
the same size. The common right endpoints then cancel in
differences of two window tests. The left endpoints give
distinct powers of two applied to the same actual proper-divisor
sum. We use [Slot rank](paired-intact-slot-rank.md) to estimate
those differences.

## 1. Window tests

Take any original legal trial parameters at scale $X$ as in
[Disjoint §1](paired-disjoint.md#1-the-statistic), with gap $F$,
step $h=2p\Pi$, $d=2h$, and
$$
 m=1+\lfloor\log_2 X\rfloor,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad N=\lfloor X^{.8}\rfloor,\quad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor .
$$
Products over $q$ are over primes. Write
$$
 V(x)=\sum_{\substack{1<b<x,\ b\mid x\\(x/b,\Pi)=1}}\varphi(b),
 \qquad e(u)=\exp(2\pi\mathrm i u).
$$
Fix any one remote column $b_0\in\{0,h,F,F+h\}$ with original
sign $\varepsilon$ in $\Delta_h\Delta_F$. For an ordinary
start $t$ write $x=t+b_0+dr$ with the row $N\le r<2N$.
For $1\le k<j\le L$ put $s=j-k$ and use the two blocks
$$
    B_-(x)=\sum_{v=s}^{j-1}2^{-v}V(x+v),\qquad
    B_+(x)=\sum_{v=s+1}^{j}2^{-v}V(x+v).
$$
Define
$$
    C_\pm(t,k)=\left|\mathbb E_r
                  f_{t,k}(r)e(\varepsilon B_\pm(x))\right|
$$
for **any** $|f_{t,k}(r)|\le1$, common to the two means.
In particular for a signed test take the exponential of the
remaining three full columns minus the full reference,
with or without subtracting the true omission. One can
also include any common choice of the slots outside $[s,j]$
in the fourth column. Each mean uses all $N$ original rows.

**Theorem.** Fix $0<\eta<.01$. For all sufficiently large
scales and each $\eta m\le j\le L$ the following construction
gives an average over actual starts and lengths, all with
$$
              j-\eta m< k< j ,
$$
for which, simultaneously for all the common factors above,
$$
 \begin{aligned}
 \operatorname{Avg}\frac{C_-+C_+}{2}&\le 2/\pi+\eta,\\
 \operatorname{Avg}\frac{C_-^2+C_+^2}{2}&\le 1/2+\eta .        \tag{1}
 \end{aligned}
$$
In particular even with the other columns and references
complete, at least a fraction
$1-(2/\pi+\eta)/.8$ of the tests, counting both windows
equally, have modulus at most $.8$. The choice of reference
only changes a constant phase. Without subtracting the
omission this gives both modified gains greater than $.034$
by the [true omission mean](paired-poisson.md#1-statements).
The fraction refers to the stated sampling of windows.

## 2. Multipliers and starts

For every fixed $K$ and every $\delta>0$ we can choose $K$
distinct odd squarefree integers $a_1<\cdots<a_K$, all greater
than one, with
$$
      \varphi(a_i)=D\quad\text{for every }i,\qquad
      \sum_{q\mid a_1\cdots a_K}\frac1q<\delta,\qquad
      \frac{a_K}{a_1}<1+\delta .                               \tag{2}
$$
To see this, form the products of arbitrary subsets of the
$R$ primes in $(z/4,z]$, for large $z$. In the totients
of these products the exponents at primes up to $\sqrt z$
give only $\exp(o(R))$ possible vectors, since each exponent
is $O(R\ln z)$ and $R\sim 3z/(4\ln z)$. Each $p-1$ for
a selected prime $p$ has at most one factor $q>\sqrt z$,
of exponent one and satisfying $q\le z/2$. If $n_q$ counts
the available $p$ with this factor, then $\sum n_q\le R$.
Thus the larger primes give at most
$$
 \prod_{q>\sqrt z,\ q\le z/2}(1+n_q)
       \le (1+R/\pi(z/2))^{\pi(z/2)}
       =\exp\big(((2/3)\ln(5/2)+o(1))R\big)
$$
possibilities by the arithmetic-geometric mean inequality
with zero counts allowed. Since $(2/3)\ln(5/2)<\ln 2$,
some totient occurs exponentially often. All primes together
have reciprocal sum at most $4R/z=o(1)$. Finally all ratios
$a_i/D$ lie between one and $\prod_{z/4<q\le z}(1-1/q)^{-1}
=1+o(1)$. This proves (2).

Choose $K$ sufficiently large in terms of $\eta$, then
$\delta>0$ sufficiently small in terms of $\eta,K$, with
$\delta<\eta/100$. Use these fixed multipliers at all
sufficiently large scales. Each divides $d$, since its primes
are then below $P$. Put
$$
   D_0=\operatorname{lcm}(a_1,\ldots,a_K),\qquad
   l=D_0\left\lfloor\frac{j-\eta m/2}{a_K D_0}\right\rfloor,
   \qquad k_i=a_i l,\qquad s_i=j-k_i .
$$
We have $\eta m/2\le s_i<.6\eta m$ for large $X$.
The differences $|k_i-k_{i'}|$ for $i\ne i'$ grow at least
linearly in $m$, with a constant depending on the fixed
parameters.

Choose **any** integer $t_0$ with
$$
                       2.58X\le a_Kt_0-b_0\le2.61X .
$$
Let $r_1,\ldots,r_K$ be independent uniform original rows
and put
$$
    n=t_0+\sum_{i=1}^K\frac d{a_i}r_i,\qquad
    t_i=a_i\left(t_0+\sum_{u\ne i}\frac d{a_u}r_u\right)-b_0-s_i .
$$
The average in (1) chooses $i$ uniformly and uses $t_i,k_i$.
In fact $t_i$ is independent of $r_i$ and
$t_i+b_0+dr_i+s_i=a_i n$. The starts lie inside the scan,
since $b_0\le .075X+o(X)$, $KdN=o(X)$ and the ratios
in (2) are sufficiently close to one. These tests are
all at the **same** integer scale.

## 3. Orthogonality at the left endpoints

The following consequence of [Slot rank §§1–5](paired-intact-slot-rank.md)
will be useful. For fixed $0<\gamma<.001$, at any input
$z=z_*+d r\in[X,5X]$ and $\gamma m\le v\le .04m$ one has
$$
  \mathbb E_r\mathbf1_{r\in J}\mathbf1_{r\equiv c\bmod b}
             e(u V(z)/2^v)=o(1) ,                              \tag{3}
$$
uniformly for integer intervals $J$, any **fixed odd** $b$
and integers $1\le |u|\le X^{\gamma/4}$.

Here are the precise changes for the smaller lower endpoint
and the congruence. In the proof of Slot rank (6) and (9)
the valuations of the fixed numerator and of the discarded
small powers are $o(m)$, while $v_2(u)\le\gamma m/4$.
Both reduced denominators are therefore at least
$X^{\gamma/2}$. Their upper bound is unchanged. In the
prime estimate the $1/Q$ terms now give a power saving
depending on $\gamma$ and all other exponents still work.
In the rank calculation the quotient of the rank by the
Fourier denominator has the same bound, since the
$v_2(u)$ losses are identical in the two quantities.
In particular one still has $v-v_2(uC)>D_*$ for the
notation of Slot rank. The interval restriction works
exactly as there. For the residue restriction one can
split each factor progression in both matrix variables
into its classes modulo $b$. The Fourier denominator is
unchanged since $b$ is odd, the lengths lose only fixed
factors, and the residue of the product fixes the row
modulo $b$ in the progression parameters. Indeed for
factors $U=U_0+Hi,V=V_0+Hj'$ in that notation the row
is $(U_0V_0-x)/H+V_0 i+U_0 j'+Hij'$. In the prime
branch split the prime progression index modulo $b$
in the same way. Equivalently use the additive twists
of denominator dividing $b$ in Slot rank §7, costing
at most a factor $b$ in the upper denominator bound
and preserving the dyadic divisor. This proves (3).

Set
$$
       Z_i=2^{-s_i}V(a_1 n),\qquad Z_*=2^{-j}V(a_1(n+l)).
$$
When $(n,\prod_i a_i)=1$ we have
$$
                 B_-(a_i n-s_i)-B_+(a_i n-s_i)=Z_i-Z_* .       \tag{4}
$$
Indeed all interior terms cancel. For $(a,z)=1$ and
$a>1$ supported through $P$,
$$
       V(az)=\varphi(a)(V(z)+\chi_P(z))
$$
by the Euler product identity $V(z)=zF_P(z)-\chi_P(z)-\varphi(z)$.
Here $\chi_P$ tests for absence of prime factors through $P$.
Both $n$ and $n+l$ have the required coprimality since
$D_0\mid l$. Thus each of the two endpoint values is
common to all multipliers, giving (4).
The exceptional probability is at most $\delta+o(1)$.
Indeed for each prime of the union choose an $i$ with
$q\mid a_i$. Then $d/a_i$ is a unit modulo $q$, since
$q$ is a fixed odd prime and $p\ge m^3$. Vary $r_i$
with all other coordinates fixed and sum $1/q+O(1/N)$.

Fix the rows other than $r_1$. For any fixed nonzero integer
$u$ and different $i,i'$,
$$
     \mathbb E_{r_1}\mathbf1_{r_1\in J}
         \mathbf1_{r_1\equiv c\bmod a_1}
                e(u(Z_i-Z_{i'}))=o(1).                        \tag{5}
$$
For $i<i'$ the coefficient of $V(a_1n)/2^{s_i}$ is
$u(1-2^{k_{i'}-k_i})$. Its absolute value is at most
$X^{\gamma/4}$ for $\gamma=\eta/20$ on choosing
$\delta<\gamma/10$, since $k_{i'}-k_i\le\delta m$.
The input $a_1 n$ has step $d$ in $r_1$. Thus (3) applies
uniformly here. This uses the genuine arithmetic of the
unmodified input even when the common right endpoint is
deep in the unobserved part of the list.

## 4. Keeping the conditional row means

Write
$$
       J_i=B_-(a_i n-s_i)-B_+(a_i n-s_i).
$$
For each $i$ define two conditional means
$$
     P_i=\mathbb E_{r_i}e(J_i),\qquad
     R_i(\theta)=\mathbb E_{r_i}|\cos\pi(J_i+\theta)|.
$$
The first mean is the inner product of the two window
characters, up to conjugation. Their Gram matrix has
norm $1+|P_i|$, so $C_-^2+C_+^2\le1+|P_i|$ by testing
against the conjugate of the common factor. Also
$(C_-+C_+)/2\le\sup_\theta R_i(\theta)$ by choosing the
two rotations giving the moduli, then bounding half the
absolute value of the sum pointwise. It suffices to control
these two expressions, which are independent of $f$.

For every fixed positive integer $u$ we claim
$$
       \frac1K\sum_i \mathbb E_{r_{\ne i}}
                     |\mathbb E_{r_i}e(uJ_i)|
                    \le K^{-1/2}+2\delta+o(1).                \tag{6}
$$
The $o(1)$ here and below is for fixed multipliers as
$X\to\infty$. To see this, multiply each conditional mean
by a unit complex number giving its real modulus. For
$i=1$ this multiplier is independent of $r_1$. For
$i\ne1$ first partition $r_1$ into $H_1$ nearly equal
intervals and classes modulo $a_1$, with $H_1$ fixed.
Use the maximizing rotation for a representative of
each part. Changing $r_1$ by $a_1 v$ shifts $n$ by $dv$,
which is the same as shifting $r_i$ by $a_i v$. Thus
the conditional mean changes by at most $2a_i|v|/N$
by translation of its interval. Using the representative
costs $O(1/H_1)+o(1)$ in the real average by (2). Denote
the resulting rotations by $\lambda_i$. They are constant
in $r_1$ on each part with the other rows fixed.

Insert (4), at cost at most $2\delta+o(1)$, and take
out the common unit factor $e(-u Z_*)$ by the triangle
inequality. Cauchy bounds the remaining expression by
$$
       \left(\mathbb E_{r_1,\ldots,r_K}
            \left|\frac1K\sum_i\lambda_i e(u Z_i)\right|^2
        \right)^{1/2}=K^{-1/2}+o_{H_1}(1).
$$
Indeed the cross terms vanish by (5), including the
interval and residue restrictions. Let $H_1$ tend to
infinity after the large-scale limit. This proves (6)
with the stated limsup.

For the squared estimate in (1) apply (6) at $u=1$.
For the modulus estimate use the absolutely convergent
Fourier series
$$
       |\cos\pi x|=\frac2\pi+
          \frac4\pi\sum_{u\ge1}\frac{(-1)^{u+1}}{4u^2-1}
                                   \cos(2\pi ux).
$$
The coefficients follow by integration on $[-1/2,1/2]$.
The absolute sum after the constant is $2/\pi$ by
telescoping. Bound each nonconstant harmonic separately
after the row average, uniformly in the rotation $\theta$.
Using (6) on finite truncations and then letting the
truncation grow gives limsup at most
$$
              \frac2\pi+\frac2\pi(K^{-1/2}+2\delta).
$$
This proves (1) by our freedom to increase $K$ and
decrease $\delta$.

The two windows at a start differ exactly at their two
endpoints. In particular if both are extended to the same
intact list then (4) no longer supplies a varying difference.
The result does not rule out agreement with the true omission
on the full list.
