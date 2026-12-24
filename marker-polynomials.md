# Distinguishing two positions of a prime beyond a block

The [prime recovery test](prime-from-block.md) inserts a prime
beyond the last input. Here we use ordinary integers and put one
prime at **either of the next two positions**. The two samples
have almost identical averages for every bounded polynomial of
total degree up to $(\ln X)^{2-\epsilon}$ in the entire list of
normalized input totients. Rationality would nevertheless separate
the samples by more than one in a single complex phase computed
from the same list.

The polynomial estimate is unconditional. The phase varies too
quickly for that estimate to settle the question.

## 1. Two samples and the test

Write $e(x)=\exp(2\pi i x)$,
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ and $a_j=\varphi(j)/2$ for $j\ge3$.
At a large integer scale $X$ put
$$
 \begin{aligned}
 L&=\ln X, & J&=\lceil 8\log_2 L\rceil,
 &d&=\operatorname{lcm}(1,\ldots,\lfloor(\ln\ln L)/3\rfloor),\\
 m&=\lfloor\log_2(X/(10L))\rfloor,
 & M&=2^m, & H&=m+d .
 \end{aligned}
$$
Thus $d\to\infty$ and $d<J$ eventually by the prime number theorem.
Every fixed positive integer eventually divides $d$.
Use any prime
$$
                  X/M\le p\le1.01X/M ,
$$
which exists for all sufficiently large $X$ by the same theorem.
In particular $10L\le p<21L$ and $H<2L$ eventually.

Take $z=L/(\ln L)^3$ and either $Y=100L$ or $Y=L^2$.
For $i=1,2$ let $\mathcal E_i$ consist of the integers
$n\in I=[X,X+X/L^3]$ satisfying the following conditions.

* $n\equiv0\pmod q$ for every prime $q\le z$.
* $n\equiv-i\pmod p$.
* For each prime $z<q\le Y$ other than $p$, none of
  $n+j$ with $1-d\le j\le J$ is divisible by $q$.

The prime $p$ divides no input $n-h$ with $0\le h<H$, in either
sample. Write $\mathbb E_i$ for the uniform average on $\mathcal E_i$.
Put
$$
 \begin{aligned}
 Z(n)&=\left(\frac{\varphi(n-h)}{2X}\right)_{0\le h<H},\\
 R_m(n)&=\sum_{h=0}^{m-1}2^h a_{n-h},\qquad
 U(n)=e\left(\frac{R_m(n-d)-R_m(n)}{M}\right).
 \end{aligned}
$$
The union of the two input blocks is exactly the list used in $Z$.

**Theorem.** Both samples have size $X^{1-o(1)}$. Fix
$0<\epsilon\le1$. Uniformly for complex polynomials $P$ of total
degree at most $L^{2-\epsilon}$ with $|P|\le1$ on the whole real
cube $[0,1]^H$,
$$
 |\mathbb E_1 P(Z)-\mathbb E_2 P(Z)|\le
 \begin{cases}
 X^{-\epsilon+o(1)} & (Y=100L),\\
 X^{-\epsilon/2+o(1)} & (Y=L^2).
 \end{cases}                                                     \tag{1}
$$
If $S$ is rational, for either choice of $Y$ we must eventually have
$$
                   |\mathbb E_1 U-\mathbb E_2 U|>1 .             \tag{2}
$$
For $Y=L^2$ each sample then lies in its own arc of length $o(1)$
under $U$. For $Y=100L$ the arc statement holds after dropping
a proportion $o(1)$ of each sample.

Thus a violation of (2) at unbounded scales would prove
irrationality. Under rationality, (1) and (2) give
$\max_i\mathbb E_i|U-P(Z)|\ge1/2-o(1)$ for every such polynomial.
The bound on $P$ is on the specified cube, and the normalization by
$2X$ will matter in Section 4.

### Odd pairing and legal depths

For each $n$ in either sample take $0.38X\le K\le0.40X$,
$u=n-d-K$, $v=n-K$. Then $K+3\le u<v\le2K+2$ and $m<K$.
Writing $W_K(b)=\sum_{j=1}^K 2^{K-j}a_{b+j}$ gives
$$
                   U(n)=e((W_K(u)-W_K(v))/M).
$$
For $\gg X/\ln X$ such depths $a_u-a_v$ is odd, by
[the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
Indeed $u$ ranges over an interval of length $0.02X+O(1)$ at
size $\asymp X$. It contains $\gg X/\ln X$ primes $3\bmod4$,
of which $o(X/\ln X)$ have $a_{u+d}$ odd by the same upper sieve
at the nonzero shift $d$. These depths can depend on $n$.
The phase test does not prescribe a midpoint.

## 2. Counting and the forward terms

Put $W=\prod_{q\le z}q$ over primes and
$$
 \Delta=\frac1{pW}\prod_{z<q\le Y,\ q\ne p}
                 (1-(J+d)/q).
$$
All remaining products indexed by $q$ in the proof use primes.
Since $z>J+d$ eventually, all forbidden residues at each such
prime are distinct. We have $\Delta=X^{-o(1)}$ by
$\ln W=O(z)$ and $(J+d)\sum_{q\le Y}1/q=O((\ln L)^2)$.

For $Y=100L$ expand all exclusions by inclusion-exclusion.
There are at most $(1+J+d)^{\pi(100L)}=X^{o(1)}$ terms by the
prime counting upper bound. Each term fixes a single residue class
by the Chinese remainder theorem. Thus for $N=|I\cap\mathbb Z|$,
$$
                    |\mathcal E_i|=N\Delta+O(X^{o(1)}).         \tag{3}
$$
For any prime $q>Y$ through $2X$ and any listed $j$, inserting
$q\mid n+j$ gives $N\Delta/q+O(X^{o(1)})$ by the same proof.
Consequently
$$
 \mathbb E_i\sum_{q>Y,\ q\mid n+j}\frac1q
   \ll \sum_{q>Y}\frac1{q^2}+X^{-1+o(1)}
   \ll \frac1{L\ln L}.                                        \tag{4}
$$
The last bound follows by dyadic summation.

For $Y=L^2$ truncate inclusion-exclusion at adjacent even and odd
orders $k,k+1$ with $k=(\epsilon/2+o(1))L/\ln L$.
The number of terms through $k+1$ is at most
$$
       \sum_{b=0}^{k+1}\binom{\lfloor L^2\rfloor}{b}(J+d)^b
                       \le X^{\epsilon/2+o(1)}
$$
by $\binom{a}{b}\le(\mathrm e a/b)^b$.
The density of the difference of the two Bonferroni bounds,
computed with independent uniform residues, is at most
$$
    \frac1{pW}\frac{((J+d)\sum_{q\le Y}1/q)^{k+1}}{(k+1)!}
               \le X^{-\epsilon/2+o(1)}.
$$
Rounding on $I$ costs at most one per term, so that
$$
        |\mathcal E_i|/N=\Delta+O(X^{-\epsilon/2+o(1)}).        \tag{5}
$$
Either truncation also approximates the indicator in mean absolute
error on $I$ within $X^{-\epsilon/2+o(1)}$ by the pointwise
Bonferroni inequalities. For this larger $Y$ the sum in (4) is
$O(1/(L\ln L))$ at **every** $n$, since $n+j$ has at most
$O(L/\ln L)$ prime factors exceeding $L^2$.

## 3. What rationality forces

Write $s_v=\sum_{j\ge1}2^{-j}a_{v+j}$. The exact identity
$R_m(v)=2^m s_{v-m}-s_v$ and $s_v\equiv2^{v-1}S\pmod1$
give under rationality
$$
                      U(n)=e((s_n-s_{n-d})/M)
$$
eventually. Indeed the odd denominator of $S$ divides $2^d-1$
eventually, since the order of two divides $d$ then. The power
of two in the denominator is cleared by $2^{n-d-m-1}$.
The exact tail difference is
$$
         s_n-s_{n-d}=(1-2^{-d})s_n-
                  \sum_{j=1-d}^{0}2^{-j-d}a_{n+j}.
$$
Truncate $s_n$ at $J$, at cost $O(X2^{-J})$.
Set $F(j)=\prod_{q\le z,\ q\mid j}(1-1/q)$, including all those
primes when $j=0$. At every listed $j$ on sample $i$ we have
$$
 a_{n+j}=\frac X2 F(j)(1-\mathbf1_{j=i}/p)
       +O\left(\frac X{L^3}+X\sum_{q>Y,\ q\mid n+j}\frac1q\right).
$$
Here $p>J+d$ and the factor at $p$ occurs exactly once.
Using the geometric weights, (4) and $X/M<20L$, we obtain
$$
 \frac{s_n-s_{n-d}}M
   =C-\frac{(1-2^{-d})X}{2pM}\,2^{-i}F(i)+E_i(n),
 \qquad \mathbb E_i|E_i(n)|\ll 1/\ln L ,
$$
where $C$ is the common expression with $X F(j)/2$ throughout
the truncated difference. For $Y=L^2$ the same error bound is
uniform. For $Y=100L$ use Markov's inequality with threshold
$(\ln L)^{-1/2}$ for the arc assertion.

Since $F(1)=1$, $F(2)=1/2$, the two centers differ in turns by
$$
                  \frac{3(1-2^{-d})X}{16pM}.
$$
This lies in $[0.18,0.19]$ for large $X$. The corresponding
complex numbers differ by at least $2\sin(0.18\pi)>1$.
The error in each mean is $o(1)$, proving (2).

## 4. A bound for changing several Euler factors

We prove (1) by stopping a divisor expansion when the product of
selected primes first exceeds $X$. A mixed difference estimate
lets the total degree exceed the number of input positions.

Let $D\le L^{2-\epsilon}$ be the total degree of $P$, and put
$\eta=L^{\epsilon-1}/\ln L$. For $x\in[0,0.6]^H$ and a nonempty
set $C$ of coordinates, let $T_{q,C}$ substitute
$(1-1/q)x_h$ for $x_h$ at $h\in C$, leaving the other entries
unchanged. These substitutions commute.

Take a finite set $B$ of $r$ distinct primes $q>z$, each furnished
with a nonempty $C_q$. Define
$$
 b_h=\#\{q\in B:h\in C_q\},\qquad
 b(q)=\max_{h\in C_q}b_h .
$$
We claim, uniformly for the indicated $x$, that
$$
 \left|\left(\prod_{q\in B}(T_{q,C_q}-1)\right)P(x)\right|
     \le \exp(O(D\eta))\prod_{q\in B}\frac{4b(q)}{\eta q}.
                                                                    \tag{6}
$$

First, if $|v_h-x_h|\le2\eta x_h$ for all $h$, then
$|P(v)|\le\exp(O(D\eta))$. To see this, write
$2v_h-1=(w_h+w_h^{-1})/2$ with $|w_h|\ge1$. We have
$$
 (|w_h|+|w_h|^{-1})/2=|v_h|+|1-v_h|\le 1+O(\eta^2).
$$
In fact for $x_h>0$ the real parts of $v_h$ and $1-v_h$ are
at least $x_h/2$ and $1/4$ respectively for large $X$.
Use $|a+ib|\le a+b^2/(2a)$ for $a>0$ and $|b|\le2\eta x_h$.
The case $x_h=0$ is immediate. Hence $R=\max_h |w_h|\le e^{O(\eta)}$.
In the $w$ variables $P$ becomes a Laurent polynomial bounded by
one on the unit torus, invariant under inversion of each variable.
By the maximum modulus principle in successive annuli
$R^{-1}\le|w_h|\le R$ it suffices to bound it when all moduli are
$R$. On writing $w_h=t e^{i\theta_h}$ with real $\theta_h$,
the Laurent polynomial divided by $t^D$ is analytic for $|t|>1$
including infinity, and bounded by one at $|t|=1$.
This gives the claimed bound $R^D$.

Now set $\rho_q=\eta/b(q)$. For those $q$ with $q\rho_q<2$,
expand their differences directly. Each costs a factor two,
at most $4/(q\rho_q)$, and each resulting starting point is
still in $[0,0.6]^H$. For the remaining primes substitute
$$
                     x_h\prod_{q:\ h\in C_q}(1+u_q)
$$
in coordinate $h$ at that starting point, using only the remaining
primes in the product. On $|u_q|\le\rho_q$ the relative change
is at most $e^\eta-1\le2\eta$, because
$\sum_{q:\ h\in C_q}\rho_q\le\eta$. Thus the polynomial in the
$u_q$ is bounded by $\exp(O(D\eta))$ throughout this polydisc.
Taking the differences between $u_q=-1/q$ and zero retains just
the monomials with every exponent positive. Cauchy's coefficient
bound and geometric summation cost at most
$\prod_q (q\rho_q-1)^{-1}\le\prod_q 2/(q\rho_q)$.
This proves (6).

For our applications each $C_q$ is a nonempty residue class
among $0\le h<H$ modulo $q$. Its size is at most
$A=1+H/z\ll(\ln L)^3$. Suppose $r\le 1+L/\ln z$.
Summing the bound (6) over all choices of these classes gives
at most
$$
             \exp(O(D\eta))\frac{V^r}{\prod_{q\in B}q},
            \qquad V=C_0 L^{2-\epsilon}(\ln L)^4                 \tag{7}
$$
for a sufficiently large absolute $C_0$.

Indeed assign each prime to the least $h\in C_q$ attaining
$b(q)=b_h$. This assignment determines each class. If $r_h$
primes are assigned to $h$, then $\sum_h r_h=r$ and
$\sum_h b_h\le Ar$. Weighted arithmetic-geometric mean gives
$$
       \prod_q b(q)=\prod_{r_h>0} b_h^{r_h}
                   \le A^r\prod_{r_h>0} r_h^{r_h}.
$$
For fixed counts the number of assignments is at most
$r!/\prod_h r_h!$. Since $a^a/a!\le\mathrm e^a$ for $a\ge1$,
summing over counts costs at most
$$
          A^r\mathrm e^r r!\binom{H+r-1}{r}
                   \le (\mathrm e A(H+r))^r.
$$
This proves (7), also valid for $r=0$ by the initial cube bound.

## 5. Expansion up to the first large product

For integers $n\in I$ assume first just the conditions modulo
$pW$. Start at the vector
$$
       x_h(n)=\frac{n-h}{2X}\prod_{q\le z,\ q\mid h}(1-1/q),
                       \qquad 0\le h<H .
$$
It lies in $[0,0.6]^H$ on the entire real interval $I$.
Every prime $z<q\le2X$ other than $p$ acts by $T_{q,C_q}$
for $C_q=\{0\le h<H:h\equiv n\pmod q\}$, with the empty
class acting by the identity. Together these give $Z(n)$ because
$p$ is absent.

Process those primes in increasing order, expanding each operator as
$1+(T_{q,C_q}-1)$. Call the prime selected in the second summand.
Along any branch stop expanding at the first time the product of
selected primes exceeds $X$. Then there are two kinds of terms.

* A completed term has squarefree selected product $b\le X$,
  possibly $b=1$. After specifying a nonempty class for each
  selected prime it is supported on one residue modulo $b$.
  Its value there is a polynomial in $n$ of degree at most $D$
  bounded on the entire real interval $I$ by (6), since $x_h(n)$
  is affine.
* A stopped term has product $bq>X$ with $b\le X$ and $q\le2X$.
  The remaining unexpanded operators shrink the starting
  coordinates and commute with the selected differences.
  Hence (6) still bounds the term on its one residue modulo $bq$.

For both kinds the number of selected primes is at most
$1+L/\ln z$. Let $\omega(b)$ count distinct prime factors. The
total bound from (7) over all completed terms and all their
classes is at most
$$
     \exp(O(D\eta))
       \sum_{b\le X,\ q\mid b\Rightarrow q>z}
                    \frac{V^{\omega(b)}}b
                      \le X^{1-\epsilon+o(1)}.                  \tag{8}
$$
Only squarefree $b$ are summed. To verify this, $D\eta\le L/\ln L$
and $(V/L)^{\omega(b)}\le X^{1-\epsilon+o(1)}$ by
$\omega(b)\le L/\ln z$. The remaining sum with $L$ in place
of $V$ is $X^{o(1)}$. Indeed for every fixed $s>0$ it is at most
$$
         X^s\prod_q(1+L/q^{1+s})\le X^s\exp(o_s(L)).
$$
For the last bound split at $L^{1/(1+s)}$, bounding the small
logarithms by $\ln(1+L)$ each and summing $L/j^{1+s}$ over larger
integers $j$. Now take $s$ arbitrarily small.

For stopped terms the sum of the same bounds costs at most an
additional $V\sum_{q\le2X}1/q=X^{o(1)}$ by summing over the last
prime. Since $bq>X$, each specified residue contains at most
one integer of $I$. Therefore **all stopped terms together**
contribute at most $X^{-\epsilon+o(1)}$ to a sum divided by $N$,
even with an arbitrary additional weight of modulus at most one
on the integers satisfying the conditions modulo $pW$.

## 6. Comparing the two averages

Take any single inclusion-exclusion term from Section 2, including
the class modulo $pW$. Intersect it with a specified residue for
a completed term of Section 5. The two choices $i=1,2$ have
identical compatibility and identical resulting modulus whenever
compatible. The only change is at $p$, absent from every selected
product and every other condition.

For a polynomial $G$ of degree at most $D$ and supremum $B_0$
on $I$, its sums over any two classes of the same modulus differ
by $O((D+1)B_0)$. In fact the discrepancy of the counts on every
initial subinterval is at most one. The real and imaginary parts
of $G$ each have variation $O((D+1)B_0)$ by partitioning at the
zeros of their derivatives, with constant parts contributing zero.
Partial summation proves the assertion.

By (8), the total difference for this one inclusion-exclusion
term, divided by $N$, is at most $X^{-\epsilon+o(1)}$ since
$D=X^{o(1)}$. The stopped terms satisfy the same bound.
For $Y=100L$ sum over $X^{o(1)}$ terms and normalize by (3).
For $Y=L^2$ use one of the truncations in Section 2, summing
over at most $X^{\epsilon/2+o(1)}$ terms. The truncation error
in each average divided by $N$ is at most $X^{-\epsilon/2+o(1)}$
since $|P(Z)|\le1$. Normalize by (5). In either case the
difference of the normalizing densities obeys the corresponding
bound and $1/\Delta=X^{o(1)}$. This proves (1).

### Consequence for linear phases

Both bounds (1) also hold with $P(Z)$ replaced by
$e(\sum_h\theta_h Z_h)$ whenever the real coefficients satisfy
$\sum_h|\theta_h|\le L^{2-\epsilon}/1000$. Indeed take the Taylor
polynomial through degree $D=\lfloor L^{2-\epsilon}\rfloor$.
On the cube the integral remainder is bounded by
$$
      \frac{(2\pi L^{2-\epsilon}/1000)^{D+1}}{(D+1)!}
              \le e^{-3(D+1)}\le X^{-3}.
$$
The polynomial divided by two therefore meets the cube bound.

The open step is to control $U$ itself. In its displayed
representation on the normalized inputs the coefficient at
$h=m+d-1$ is $X/2$. The estimate for linear phases does not
reach this frequency.
