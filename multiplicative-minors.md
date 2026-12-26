# Isolating shifted totients by multiplicative determinants

The [quadratic projection construction](prime-squares.md) gives ternary
interpolation on a progression of length $(\ln Y)^{o(1)}$. A determinant
over multiplicative monomials allows consecutive shifts of length
$(\ln Y)^{1/2-o(1)}$. The multipliers can share prime factors,
including many small primes. The argument does not control the
remaining geometric tail in the irrationality problem.

## 1. Interpolation and a phase estimate

Let $L=\ln Y$, $a_n=\varphi(n)/2$ for $n\ge3$, and
$J\subseteq[0,H]\cap\mathbb Z$, $d=|J|\ge1$. Let $a<b$ stay in a
fixed compact subinterval of $(0,\infty)$, and define
$$
 \Delta=(b-a)/5,\qquad c_1=a+\Delta,\quad c_0=a+3\Delta,\qquad
 W=\ln(2+L+H+1/\Delta).
$$
Assume
$$
                        d^2 W=o(L).                              \tag{1}
$$
Use the [two parity bands](cube.md#1-a-subset-sum-result-for-arbitrary-shifts)
$$
 \mathcal M=\bigcup_{\sigma=0,1}
 \{m\in[c_\sigma Y,(c_\sigma+\Delta)Y]\cap\mathbb Z:
                           m\equiv\sigma\pmod 2\},\qquad
 v_m=(a_{m+j})_{j\in J}.
$$

**Theorem.** For every choice of signs $\epsilon_m=\pm1$, the subset
sums of $\epsilon_m v_m$ contain all lattice points within Euclidean
distance $Y^{7/4}$ of $\tfrac12\sum_m\epsilon_m v_m$. In particular
every integer vector of norm at most $Y^{7/4}/2$ is attained by
$(\sum_m y_m a_{m+j})_{j\in J}$ with $y_m\in\{-1,0,1\}$ supported
in $\mathcal M$.

For a fixed interval and $H\le L^C$ one may choose any
$d=o(\sqrt{L/\ln L})$ distinct shifts. This includes the prescription
$\sum_m y_m a_m=1$ with the next $d-1$ shifts exactly zero.

The proof gives an unconditional estimate for phases on these slots.
For $\xi\in[-1/2,1/2]^d$ let
$$
                 \mathcal E(\xi)=
                 \sum_{m\in\mathcal M}\|\xi\cdot v_m\|^2 ,
$$
where $\|\cdot\|$ is distance to an integer. For any fixed
$0<\eta<1$ we have
$$
 \mathcal E(\xi)\le Y^{1-\eta}
   \quad\Longrightarrow\quad
 |\xi|\le Y^{-3/2+o(1)}\sqrt{\mathcal E(\xi)}.                   \tag{2}
$$
For example the coefficients $\xi_j=2^{-j}$ on $J=[1,d]$ give
energy $Y^{1-o(1)}$. Condition (1) prevents extending this example
to lists as long as $\log_2Y$.

## 2. Multiplicative monomials and a distinguished minor

Adjoin the column index $l_0=-1$ to $J$, giving $J'=J\cup\{l_0\}$.
Set $A=\lceil\exp(4W)\rceil$ and choose a prime $3A<p<6A$.
For $l\in J'$ choose $\delta_l\in\{0,1\}$ to make
$b_l=p(A+\delta_l)-l$ odd. Define
$$
 k_{jl}=b_l+j,\quad
 R=\prod_{j\in J,\,l\in J'} k_{jl},\quad
 Q=\operatorname{rad}(R),\quad D=QR .
$$
All $k_{jl}$ are positive and $k_{jl}=pA(1+O(1/A))$, so
$$
                  \ln D\ll d^2 W=o(L).                         \tag{3}
$$
Use formal monomials $[u]=\prod_{q\mid Q}z_q^{v_q(u)}$ over primes
$q\mid Q$ for positive integers $u$ supported on these primes.
Thus $[u][v]=[uv]$.
With $f(k)=\varphi(k)/k$ form the $d$ by $d+1$ matrix
$$
                             (f(k_{jl})[k_{jl}])_{j,l}.
$$
Take its signed maximal minors, using alternating signs on deletion
of column $l$, and multiply them all by $R$. Write the result in
column $l$ as $\sum_u\lambda_{l,u}[u]$. Each $u$ is a product
of $d$ entries $k_{jl}$ in distinct rows and columns and divides
$R$, so the coefficients are integers. The sum of their absolute
values is at most $(d+1)!R$. Expansion along a repeated row gives
$$
             \sum_{l,u:\ u k_{jl}=v}\lambda_{l,u} f(k_{jl})=0
                       \qquad(j\in J,\ v\ge1).                 \tag{4}
$$
Here $p\mid k_{jl}$ holds exactly for $l=j$, and then $v_p(k_{jl})=1$.
Thus $v_p(R)=d$, and $v_p(u)=d$ occurs only for the diagonal permutation
in the minor deleting $l_0$. Write
$$
          u_*=\prod_{j\in J} k_{jj},\qquad
          \lambda_*=\lambda_{l_0,u_*}
                    =\pm R\prod_{j\in J}f(k_{jj})\ne0 .
$$
Every prime factor of $\lambda_*$ is at most $\max k_{jl}$. This
uses the unique diagonal term, regardless of cancellation in other
coefficients.

## 3. One exceptional multiplication

For each nonzero coefficient use
$$
             e=Qu,\qquad M_{l,u}=(D/e)n+b_l.
$$
An asterisk refers to $(l_0,u_*)$. Fix a target $i\in J$, and put
$$
      g_i=b_{l_0}+i,\qquad T=2(D/e_*)(Q/p),\qquad
      n=2(Q/p)g_i\nu .
$$
We have $p\nmid g_i T$. Select integers $\nu$ such that $T\nu+1=p\ell$
with $\ell$ a large prime. In particular
$M_*+i=g_i p\ell$ with pairwise coprime factors.

For every $q\mid Q$ other than $p$, taken prime, $q\mid n$.
For $q=p$ at every nondistinguished coefficient, $p\mid D/e$.
Consequently the primes shared between $e$ and $M_{l,u}+j$ are exactly
those dividing $k_{jl}$, except at $(*,i)$ where one adds $p$.
At the distinguished coefficient and $j\ne i$, the difference
$j-i$ is nonzero and smaller than $p$ in absolute value. All $e$
have radical $Q$. Thus multiplicativity gives
$$
 f(k_{jl})a_{Dn+Q u k_{jl}}
       =\varphi(e)a_{M_{l,u}+j}
          \begin{cases}
             p/(p-1)&\text{at }(*,i),\\
             1&\text{otherwise}.
          \end{cases}
$$
Multiply by $\lambda_{l,u}$ and sum. The left side vanishes by
(4). For any real vector $\xi$, we obtain the exact identity
$$
 \sum_{l,u}\lambda_{l,u}\varphi(Qu)\,\xi\cdot v_{M_{l,u}}
       =-B_i\xi_i a_\ell,\qquad
 B_i=\lambda_*\varphi(e_*)\varphi(g_i).                          \tag{5}
$$
Indeed $a_{M_*+i}=\varphi(g_i)(p-1)a_\ell$. The absolute sum of
the integer coefficients on the left is $Y^{o(1)}$ by (1), (3).
Moreover
$$
             1\le |\lambda_*|\varphi(e_*)
                     \prod_{i\in J}\varphi(g_i)\le Y^{o(1)}       \tag{6}
$$
and every prime factor in (6) or $T$ is $\exp(O(W))$ or smaller.

All $M_{l,u}$ are odd since $2\mid n$. Require $(D/e_*)n$ in the
middle third of $[c_1Y,(c_1+\Delta)Y]$. Since
$u_*/u=1+O(d/A)=1+o(\Delta)$
and $|b_l|=Y^{o(1)}$, all indices lie in the odd band of $\mathcal M$.
Thus $\ell$ runs over a reduced class $p^{-1}\bmod T$ in an interval
of length $\Delta Y/(3p g_i)$ at scale $Y/(p g_i)$.
We need $Y^{1-o(1)}$ primes here, even after refining to any
reduced class of modulus $q=Y^{o(1)}$ divisible by $T$.
For this broader version of the [prime estimate](cube.md#61-size-of-the-cube-and-the-prime-progressions),
apply [Thorner and Zaman, Theorem 1.1 and (1.2), (1.7)](https://arxiv.org/pdf/2108.10878v2#page=1).
In their notation $x,h=Y^{1+o(1)}$ for the upper endpoint and
interval length. We may halve the length to stay away from the
lower endpoint. Their $\lambda\gg q^{-1/2}$ gives
$\lambda h/\varphi(q)=x^{1+o(1)}$, and the denominator in the
error exponent is $o(\log x)$. The relative error tends to zero,
giving the claim upon division by $\log x$.

For each fixed $(l,u)$ the map from $\ell$ to $M_{l,u}$ is injective.
By Cauchy–Schwarz in (5), with $|\cdot|_*$ either absolute value or
distance to an integer,
$$
        \sum_{\ell}|B_i\xi_i a_\ell|_*^2
              \le Y^{o(1)}\sum_{m\in\mathcal M}
                             |\xi\cdot v_m|_*^2 .                \tag{7}
$$
Over the reals, $a_\ell=Y^{1-o(1)}$ and $|B_i|\ge1$, so every
eigenvalue of $\sum_{m\in\mathcal M}v_m v_m^{\mathsf T}$
lies between $Y^{3-o(1)}$ and $Y^{3+o(1)}$.

## 4. Removing the remaining rational frequencies

Suppose $\mathcal E(\xi)\le Y^{1-\eta}$. By (7) at least
$Y^{1-o(1)}$ distinct positive integers $s=a_\ell\ll Y$ satisfy
$\|\alpha s\|\le\delta=Y^{-\eta/3}$ with $\alpha=B_i\xi_i$.
Two differ by $1\le h\le Y^{o(1)}$, so $h\alpha$ differs from an
integer by $\beta$ with $|\beta|\le2\delta$.
If $\beta\ne0$, all the good $s$ satisfy $\|\beta s\|\le h\delta$.
Counting the possible nearest integers and the interval for each
bounds their number by
$$
               O((Y|\beta|+1)(1+h\delta/|\beta|)).
$$
Consequently $|\beta|\le Y^{-1-\eta/3+o(1)}$, also true when
$\beta=0$. Hence $\xi_i=b_i'/d_i+O(Y^{-1-\eta/3+o(1)})$ with
$b_i'/d_i$ reduced and $1\le d_i\le Y^{o(1)}$.

In fact $d_i\mid B_i T$. For each unit class $z\bmod 2d_i T$
refining $p^{-1}\bmod T$ we must have
$2d_i\mid B_i b_i'(z-1)$. Otherwise the approximation forces
$\|B_i\xi_i a_\ell\|\ge 1/(2d_i)$ on $Y^{1-o(1)}$ primes of this
class, contradicting (7). At an odd prime $q\mid d_i$ outside $T$
we can choose $z\not\equiv1\bmod q$. At any $q\mid d_i$ dividing
$T$, including two, choose a lift with $v_q(z-1)\le v_q(T)$.
These choices are compatible by the Chinese remainder theorem and
$2\mid T$. The claimed divisibility follows.

The common denominator $Q_0=\operatorname{lcm}_i d_i$ divides $T$
times (6), so $Q_0=Y^{o(1)}$ with all prime factors $\le\exp(O(W))$.
If $Q_0>1$, choose $q\mid Q_0$ prime and $i$ with $q\nmid Q_0 b_i'/d_i$.
For each $j\ne i$ choose a distinct prime $s_j\equiv1\bmod 2q$
not dividing $j-i$, of size $\exp(O(W))$. For instance take an
auxiliary prime $s$ between $\exp(4W)$ and $6\exp(4W)$ coprime
to $2q$ and add each possible unit class modulo $s$. Linnik's
theorem as used in [the cube proof](cube.md#3-removing-rational-frequencies)
gives enough primes after discarding the $O(d^2 W)$ factors of nonzero
shift differences.

In the parity band $m\equiv1-i\bmod2$ choose $m+i$ prime with
$$
            m+i\equiv-1\pmod{2q},\qquad
            m+i\equiv i-j\pmod{s_j}\quad(j\ne i).
$$
The modulus is $\exp(O(dW))=Y^{o(1)}$, and the class is reduced.
The same prime estimate gives $Y^{1-o(1)}$ such $m$.
Then $a_{m+i}\equiv-1\bmod q$ while $q\mid a_{m+j}$ for all
$j\ne i$. The rational part of $\xi\cdot v_m$ thus has distance
at least $1/Q_0$ from an integer, and the error is
$Y^{-\eta/3+o(1)}$. This contradicts the energy bound.
Hence $Q_0=1$, and all rational approximants are zero by the
fundamental domain. There is no rounding in $\mathcal E(\xi)$,
so the real eigenvalue estimate proves (2).

## 5. Subset sums

Write $w_m=\epsilon_m v_m$, $G=\sum w_m w_m^{\mathsf T}$.
For a required integer target $z$, set
$$
        t=z-\tfrac12\sum_m w_m,\qquad
        p_m=\tfrac12+w_m^{\mathsf T}G^{-1}t.
$$
The eigenvalue bounds give $p_m=1/2+O(Y^{-1/4+o(1)})$.
Independent Bernoulli variables $X_m$ of these means satisfy
$\mathbb E\sum X_m w_m=z$. Fourier inversion gives the probability
of this exact value as the integral on $[-1/2,1/2]^d$ of
$\prod_m\mathbb E e((X_m-p_m)\xi\cdot w_m)$, $e(u)=\exp(2\pi i u)$.
Its modulus is at most $\exp(-c\mathcal E(\xi))$ for an absolute
$c>0$. Above energy $dL^2$ the integral is negligible compared
with $(2Y^{-2})^d$. At lower energy (2) gives
$|\xi\cdot w_m|\le Y^{-1/2+o(1)}$. The logarithm of the product is
$$
       -2\pi^2\sum_m p_m(1-p_m)(\xi\cdot w_m)^2+O(Y^{-1/2+o(1)})
$$
by Taylor expansion. Thus its real part after exponentiation is
positive there and at least $1/2$ on $[-Y^{-2},Y^{-2}]^d$, where
the energy is $Y^{-1+o(1)}$ or smaller. The probability is positive.
Finally, some choice of signs makes the half sum $O(\sqrt d\,Y^{3/2})$
in norm by the second moment. This proves the ternary assertion.
