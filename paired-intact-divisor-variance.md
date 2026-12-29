# A variance bound for arbitrary weights on the smooth part

The small-divisor estimates require concentration in a short
interval of slots. We give a bound independent of the size and
prime factors of the period. It uses a pair-counting estimate
from the quantitative Duffin–Schaeffer theorem.

## 1. Statement

Let $M,J$ be arbitrary positive integers, $n$ uniform modulo
$M$, and $0\le F(s)\le v$ on the divisors of $M$. Put
$$
  W(n)=\sum_{j=1}^J F(\gcd(n+j,M)),\qquad
  \Lambda=\mathbb E_n W(n)=\frac JM\sum_{s\mid M}F(s)\varphi(M/s).
$$
Then for every fixed $0<\epsilon<1/2$,
$$
 \boxed{\displaystyle
  \operatorname{Var}_n W(n)
     \ll_\epsilon v\Lambda+v^{1-\epsilon}\Lambda^{1+\epsilon}.} \tag{1}
$$
In particular the variance tends to zero if $\Lambda=O(1)$
and $v=o(1)$. If $\Lambda/v\to\infty$ the relative variance
tends to zero. The estimate also works on a progression of
slots of step coprime to $M$ by multiplying by the inverse
step. There is no lower bound on $J$ in terms of $M$.

The point for [small proper-divisor masks](paired-intact-small-divisor-masks.md)
is that even very uneven selections of smooth parts now give
concentration throughout the range $d\le m\exp(o(\ln m))$.
The associated application at frequency one keeps all four
columns and the original odd pairing.

## 2. Counting pairs

We may assume $v,\Lambda>0$. For each $s\mid M$ put
$\lambda_s=JF(s)\varphi(M/s)/M$. For two divisors $s,t$ write
$$
     g=(s,t),\qquad U=J/g,\qquad R=st/g^2,\qquad
     \omega_z(R)=\#\{p\le z:p\mid R\}.
$$
For $D>0$ we have the estimates
$$
 \begin{aligned}
    \sum_{U\le D}\lambda_s\lambda_t
         &\ll_\epsilon(vD)^{1-\epsilon}\Lambda^{1+\epsilon},\\
    \sum_{\substack{U\le D\\\omega_z(R)\ge\kappa\ln z}}
                      \lambda_s\lambda_t
         &\ll_{\epsilon,\kappa,A}
           z^{-A}(vD)^{1-\epsilon}\Lambda^{1+\epsilon}
         \qquad(z\ge2,\ \kappa>0,\ A\ge1).
 \end{aligned}                                                   \tag{2}
$$
Indeed take the complementary denominators $q=M/s$, $r=M/t$,
and define
$$
      \psi(q)=\min\left(\frac12,\frac{JF(s)}{2s vD}\right)\quad(q\mid M),\qquad
      \psi(q)=0\quad(q\nmid M).
$$
For a pair with $U\le D$, both $s,t\ge g\ge J/D$, so neither
weight needs capping. On these pairs
$\psi(q)\varphi(q)/q=\lambda_s/(2vD)$,
$qr/(q,r)^2=R$, and
$$
      \frac{\max(r\psi(q),q\psi(r))}{(q,r)}
             =\frac{U\max(F(s),F(t))}{2vD}\le1/2\quad(U\le D).
$$
Apply Koukoulopoulos, Maynard and Yang,
[Propositions 7.1 and 7.3, with (5.1)–(5.2)](https://arxiv.org/html/2404.14628v1#S7),
with $Q=M$, $y=2$ and the displayed nonnegative function.
Their $\Psi(Q)$ is at most $\Lambda/(vD)$. Multiplying through
by $(2vD)^2$ gives (2). We can take their prime-count threshold
to be $(\kappa/2)\ln z$ in the second estimate.

## 3. Exact joint probabilities at a displacement

Write $p_s=\varphi(M/s)/M$. For a positive displacement
$h$, the joint probability of gcd values $s,t$ at $n,n+h$
vanishes unless $g\mid h$. For $h=gu$ it is
$$
                p_s p_t g\, K_{s,t}(u),                        \tag{3}
$$
where $K_{s,t}(u)$ is the following product over $p^a\Vert M$.
Write $i=v_p(s)$ and $j=v_p(t)$.

| Condition | Local factor |
|---|---|
| $i=j=a$ | $1$ |
| $i\ne j$ | $\mathbf1_{p\nmid u}/(1-1/p)$ |
| $i=j<a$ | $(1-2/p+\mathbf1_{p\mid u}/p)/(1-1/p)^2$ |

To verify (3), first impose the larger of the two divisibility
requirements at each prime. It implies the smaller and
saves the factor $p^{\min(i,j)}$ over multiplying the two
probabilities. For unequal exponents the smaller valuation
is exact precisely when $p\nmid u$ and the larger needs
its usual exactness test only if below $a$.
For equal exponents below $a$ we must avoid either one or
two residues after division, according as $p\mid u$ or not.
The factors follow by dividing by both marginal corrections.
Multiply by the Chinese remainder theorem.

The off-diagonal contribution (unequal slots) to $\mathbb E W^2$
is consequently
$$
       \sum_{s,t\mid M}\lambda_s\lambda_t A_{s,t},\qquad
       A_{s,t}=\frac2U\sum_{1\le u<U}(1-u/U) K_{s,t}(u).
                                                                    \tag{4}
$$
It is zero for pairs with $U\le1$. The diagonal contributes
at most $v\Lambda$.

## 4. Summing the excess

Group $U>1$ in ranges $D/2<U\le D$ for $D=2,4,8,\ldots$.
Fix $0<\kappa<\epsilon/4$. Call a pair good when
$\omega_z(R)<\kappa\ln z$ for all dyadic $z\ge D$.
Then
$$
           A_{s,t}\le 1+O_\epsilon(D^{-1+\epsilon/2}).            \tag{5}
$$
Indeed at $p>D$, $p\nmid u$. Of these factors only primes
dividing $R$ can increase the product. Their reciprocal sum
is $O((1+\ln D)/D)$ by the dyadic bounds. For each $p\le D$
write the local factor as $a_p+b_p\mathbf1_{p\mid u}$,
using factor one for primes outside $M$. Then
$a_p+b_p/p=1$ and
$$
 \prod_{p\le D} (|a_p|+|b_p|)
       \ll 2^{\omega_D(R)}(1+\ln D)^{O(1)}
       \ll_\epsilon D^{\epsilon/2}.
$$
Here the primes dividing $R$ cost $2/(1-1/p)$ and all others
cost $1+O(1/p)$, so the first inequality follows by Mertens.
Expand the product. Each divisibility indicator $d\mid u$
has weighted sum in (4) equal to $1/d+O(1/U)$ by integral
comparison, even for $d>U$. The main terms multiply to
one and the errors give (5).

For a bad pair let $z\ge D$ be the largest offending dyadic
number. The same tail estimate above $z$ costs a bounded
factor. At $p\le z$ every local factor is at most
$(1-1/p)^{-1}$, hence $A_{s,t}\ll 1+\ln z$. By (2) with
$A=3$, the bad pairs in this $D$ range contribute at most
$$
  \ll_\epsilon (vD)^{1-\epsilon}\Lambda^{1+\epsilon}
                     \sum_{\substack{z\ge D\\z\ {\rm dyadic}}}
                                     (1+\ln z) z^{-3}.
$$
For the good pairs use (5) and the first estimate in (2)
to bound their excess over the corresponding independent
terms by
$O_\epsilon(v^{1-\epsilon}\Lambda^{1+\epsilon}D^{-\epsilon/2})$.
Both bounds sum geometrically. The independent terms total
at most $\Lambda^2$ and (1) follows by including the diagonal.

## 5. Small proper divisors in the actual lists

Use the notation of
[Small Divisor Masks §6](paired-intact-small-divisor-masks.md).
For any fixed global mask in $d\le m e^f$ with $0\le f=o(B)$
take $y=10e^f$, $M=\Pi D_y$ and $F(s)=R_s$ for $s\le y$,
zero above $y$. At a single site this reads exactly the weight
of the full smooth part, since all larger smooth parts yield
a gcd above $y$. Here $v\ll(1+f)/B=o(1)$ by Mertens.
For $J=\lfloor\log_2 P\rfloor$, at each fixed row and column,
$$
       \Lambda=J\frac{\varphi(\Pi)}{\Pi}R
              =\left(\frac{e^{-\gamma_E}}{\ln2}+o(1)\right)R.
$$
The scan mean may replace uniform residues in (1) at additive
cost $O(J^2v^2 M/X)=o(1)$ because $M=X^{.1/\ln2+o(1)}$.
Thus the four-column intensity of §6.1 there is
$$
   \frac{4e^{-\gamma_E}}{\ln2}R+o_{L^2}(1+R)
$$
even for varying masks of unbounded reciprocal sum.
The error here means that its $L^2$ norm divided by $1+R$
tends to zero. No independence between columns is required.
This removes the log-log restriction on concentration in
the Fourier argument there. The phase of the terms left in
the actual list need not be independent of these weights.

## 6. Divisor-dependent ranges

The same estimate (1) holds with arbitrary lengths $J_s\ge0$,
one per divisor. Thus one may take
$$
  W(n)=\sum_{s\mid M} F(s)
           \sum_{1\le j\le J_s}\mathbf1_{\gcd(n+j,M)=s},
       \qquad \Lambda=\sum_{s\mid M} J_s F(s)p_s.
$$
Here the lengths are integers. Replace $J$ by $J_s$ in
$\lambda_s$ and $\psi(M/s)$, and take $U=\max(J_s,J_t)/g$.
Then (2) holds unchanged by the same substitution, since
the quotient on the left of the comparison with $1/2$
is now $\max(J_s F(s),J_t F(t))/(2vDg)$ for $U\le D$.

Ignore zero weights and lengths. In (4) instead take
$$
 A_{s,t}=\frac{g}{J_s J_t}
    \sum_{\substack{1\le j\le J_s,\ 1\le k\le J_t\\
                    j\ne k,\ g\mid k-j}}
          K_{s,t}(|k-j|/g).
$$
Still $0<|k-j|/g<U$ in the sum. On replacing $K$ by
$\mathbf1_{d\mid (k-j)/g}$, the result is $1/d+O(1/U)$.
Indeed fix the index with shorter range and count in the
longer one modulo $gd$, excluding equality. This suffices
in §4 for good pairs and, with $d=1$, for bad pairs.

More generally, replace $F(s)$ at slot $j$ by any
nonincreasing sequence $v\ge F_1(s)\ge F_2(s)\ge\cdots\ge0$
of finite support, and let $\Lambda=\mathbb E W$ as before.
Integrate the prefix indicators with lengths
$J_s(u)=\#\{j:F_j(s)>uv\}$ for $0<u<1$, each of height $v$.
Minkowski's inequality on the centered sums and concavity
of the powers $1/2,(1+\epsilon)/2$ give
$$
   \sqrt{\operatorname{Var} W}\ll_\epsilon
     \sqrt{v\Lambda}+v^{(1-\epsilon)/2}\Lambda^{(1+\epsilon)/2}.
$$
This proves (1) with the same independence of all length
and modulus parameters.
