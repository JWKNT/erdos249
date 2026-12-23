# Every depth with gap of order at most the square root of log log

Use the [two-column notation](adjacent.md), and put
$$
 L=\ln X,\quad B=\ln L,\quad d=\lfloor c\sqrt{\log_2 X}\rfloor,\quad
 0<c<\sqrt{2\cdot0.4736\cdot13/30}=0.64066\ldots .
$$

**Proposition.** For every sufficiently large integer depth
$X\le K\le1.05X$, there is an integer $0\le v\ll_c\sqrt B$ and
there are at least $X\,2^{-d^2/2-O_c(d\ln d)}$ primes
$p\equiv3\pmod4$ with all the following properties, for some
fixed constant $C=C(c)$.

* $W_K(p)\equiv0\pmod{2^d}$.
* For every $CB\le m\le d$ take $n=p-(d-m+1+v)$. Then $a_n$ is
  even and $W_K(p)-W_K(n)\equiv2^{m-1}\pmod{2^m}$.
* At depth $K'=K-v$, the two assertions hold with the same $p$
  and $n=p-(d-m+1)$ instead, including gap one at precision $d$.

Both endpoints are in $[2.4X,2.7X]$. Consequently **every**
interval of $O_c(\sqrt{\ln\ln X})$ consecutive depths inside
the range, with a sufficiently large implied constant, contains
a gap-one success at precision $d$. Compare
[the stronger almost-everywhere bounds](positive.md) and
[the arbitrary anchor with unrestricted gap](../support/prefix.md).

The key is to put the starting endpoint about $2\ln\ln X$
positions later than a zero-valuation model would predict.
We use an explicit mean in place of this heuristic. A Selberg
sieve controls the variance even in the arithmetic progression
of the prime anchor.

## 1. Progressions

Take $I=[2.45X,2.65X]$, $\eta=1/100$ and
$$
       M=\sum_{2<\ell\le X^\eta}\frac{w_\ell}{\ell},\qquad
       w_\ell=v_2(\ell-1)
$$
with $\ell$ prime. By Mertens and the
[Brun–Titchmarsh estimate for powers of two](../../crt-density.md#3-uniform-control-of-the-other-prime-factors),
$$
       B\ll M\le\sum_{2<\ell\le X^\eta}\frac{w_\ell^2}{\ell}\ll B .
                                                               \tag{1}
$$
Indeed for the upper bound sum the displayed estimate on primes
$1\bmod 2^j$ there with multipliers $2j-1$.

For a sufficiently large fixed constant $C_0$ let
$t=\lfloor M-C_0\sqrt B\rfloor$, $h=d-t$, $z=K-h$. We seek
$T=p+z\in I$ with $p\equiv3\bmod4$ prime. Set $H=\lceil CB\rceil$
where $C$ is large enough that $M+C_0\sqrt B\le H-1$ eventually.
Choose one of the two lifts of $p\bmod8$ ensuring $8\nmid T$.
Require
$$
 \begin{aligned}
   v_2(\varphi(T+j))&\ge H+2 &&(-H\le j\le-1),\\
   v_2(\varphi(T+j))&\ge j+H+2 &&(1\le j\le h),\\
   v_2(\varphi(p-g))&\ge 2 &&(1\le g\le h).
 \end{aligned}                                                 \tag{2}
$$
The requests for $\varphi(p-g)$ ensure even current entries
without any exceptional depths.

Take $\alpha>1/0.4736$ with $\alpha c^2/2<13/30$. For each
request of $e$ bits at a shift $a$ relative to $p$ take a
distinct prime $P_a\equiv1+q_a/2\bmod q_a$,
$q_a=2^{\lceil20\log_2 L\rceil+e+1}$, in the range
$q_a^\alpha/(\ln(q_a^\alpha))^2<P_a\le q_a^\alpha$.
The [Harman bound](../../harman.md#1-the-prime-input-including-powers-of-two)
supplies $\gg q_a^{\alpha-1}/\ln q_a$ choices.
Impose $p\equiv-a\bmod P_a$, excluding from that pool the prime
factors of $a$ and $z-a$ so that both $p,T$ are in unit classes.
Here $a=z+j$ or $a=-g$ and both numbers whose factors we exclude
are nonzero. This costs $O(L)$ primes per pool. Also make the
exceptional-conductor deletions of
[the prime-center proof](../../prime-center.md#2-removing-possible-exceptional-conductors)
with its parameter $\lfloor\sqrt L\rfloor$. These delete only
$L^{o(1)}$ choices, and all prior choices cost $O(d)$ per pool.

With $Q=\prod_aP_a$ we get a reduced progression for $p$ modulo
$8Q$. Uniformly
$$
          \log_2 Q=\alpha d^2/2+O_c(d\ln d),
          \qquad Q<X^{13/30-\epsilon}
$$
with fixed $\epsilon>0$. Indeed the total requested bits are
$d^2/2+O_c(d\ln d)$ and the number of requests is $O(d)$.
This $Q$ is odd and squarefree, with $P^+(Q)=Q^{o(1)}$ and
$\sum_{\ell\mid Q}1/\ell=o(1)$. The
[Chen–Gupta–Li prime estimate](../../prime-center.md#3-primes-in-the-retained-classes)
applies on $I-z\subset[X,2X]$. It uses only the modulus,
the fixed margin, the zero-free condition and the class being
reduced. Thus there are $\gg Z/L$ primes in each such progression,
where $Z=X/Q$. We show that all but at most half the lower bound
can be taken to satisfy
$$
             |v_2(\varphi(T))-1-M|\le C_0\sqrt B .              \tag{3}
$$

## 2. Variance of the small-prime contribution

Let $\mathcal P$ consist of the odd primes $\ell\le X^\eta$
not dividing $Qz$. Put
$$
 A(T)=\sum_{\ell\in\mathcal P}w_\ell\mathbf1_{\ell\mid T},
 \qquad M_1=\sum_{\ell\in\mathcal P}w_\ell/\ell .
$$
No ignored odd prime up to this cutoff can divide $T$ for these
prime $p$. Also $M-M_1=O(\ln B)$ by (1) applied up to $L^2$,
and the $O(L)$ larger prime factors of $Qz$ have total contribution
$O(1)$ by $w_\ell\ll L$. We claim
$$
 \sum_{p\text{ prime in the progression},\ p+z\in I}
                        (A(p+z)-M_1)^2\ll ZB/L.                \tag{4}
$$

Set $D=X^\eta$. All weight indices below are squarefree,
$\le D$ and coprime to $2Q$. Define Selberg weights by
$$
   G=\sum_m\frac1{\varphi(m)},\qquad
   u(m)=\sum_{m\mid r}\frac{\lambda_r}{r}
                        =\frac{\mu(m)}{G\varphi(m)}.
$$
Use zero for indices outside the range. By inversion,
$\lambda_1=1$ and $|\lambda_r|\le r$. Moreover $G\gg L$
since it dominates the harmonic sum of positive integers
$\le D$ coprime to $2Q$, grouping by radical and using
$\sum_{\ell\mid Q}1/\ell=o(1)$.
For a squarefree product $s_0$ of at most two primes of
$\mathcal P$, including the empty product, we have
$$
 \frac1G\le J(s_0):=
 \sum_{(rr',s_0)=1}\frac{\lambda_r\lambda_{r'}}{[r,r']}
 \le \frac1G\prod_{\ell\mid s_0}(1-1/\ell)^{-2}.               \tag{5}
$$
Indeed the quadratic form equals
$\sum_m\varphi(m)u_{s_0}(m)^2$, where $u_{s_0}$ is the defining
divisor sum restricted to $(r,s_0)=1$. The lower bound follows
by Cauchy from $\sum_m\mu(m)u_{s_0}(m)=1$.
For $(m,s_0)=1$ inclusion-exclusion gives
$u_{s_0}(m)=\sum_{b\mid s_0}\mu(b)u(mb)$, of magnitude at
most $|u(m)|\prod_{\ell\mid s_0}(1-1/\ell)^{-1}$.
For $(m,s_0)>1$ it is zero. This proves (5).

Majorize the prime sum by the sum over all integers in the
progression with weight $(\sum_{r\mid p}\lambda_r)^2$.
For a condition $s_0\mid p+z$ in the expanded square, the
weighted count has main term
$$
                \frac{|I|}{8Q}\frac{J(s_0)}{s_0}
$$
by the Chinese remainder theorem, since $(s_0,z)=1$.
Over the entire expansion the total rounding error is
$O(D^4(\sum_{\ell\in\mathcal P}w_\ell+M_1)^2)=O(X^{6\eta}L^2)$.
In the main term use the upper bound in (5) for the positive
terms and the lower bound for $-2M_1A$. After factoring out
$|I|/(8QG)$, the diagonal costs $O(B)$ by (1).
The off-diagonal is bounded above by
$$
    M_1^2+O\left(M_1\sum_{\ell\in\mathcal P}w_\ell/\ell^2\right)
       =M_1^2+O(B).
$$
The linear and constant terms together are at most $-M_1^2$.
This proves (4).

## 3. The large prime divisors

Set $D_0=2^{\lceil\sqrt B\rceil}$. We bound the number of
primes $p$ in our progression for which $T=p+z$ has a prime
factor $r>X^\eta$ with $r\equiv1\bmod D_0$ by
$$
                         O(ZB^2/(D_0L))=o(Z/L).                 \tag{6}
$$
Write $T=ru$, so $ru\equiv a_0\bmod Q$ in a fixed unit class.
Use the fundamental lemma in
[the rough endpoint sieve](../../rough-endpoint.md#2-a-sieve-in-one-residue-class)
in dimension two with fixed large parameter $s_0$ and cutoff
$w=X^\gamma$, $\gamma>0$ sufficiently small below $\eta$.
Omitting the prime divisors of any positive integer at most
$X^5$ inflates the usual product upper bound by $O(B^2)$,
since the product of $(1-1/\ell)^{-1}$ over such divisors
is $O(B)$ by Mertens up to $L^2$ and the trivial bound above it.

For each $u\le X^\eta$ with $(u,Q)=1$ the variable $r\in I/u$
is restricted to a class modulo $D_0Q$. Sieve against primes
$\ell<w$ not dividing $2Qzu$, excluding $\ell\mid r(ru-z)$.
There are two excluded classes. At squarefree index $m\le w^{s_0}$
the rounding error is $O(m)$, so the upper bound is
$$
       O\left(\frac{ZB^2}{uD_0 L^2}+w^{2s_0}\right).
$$
Summing over $u$ fits in (6) on choosing $\gamma$ small enough.

Otherwise both $r,u>X^\eta$. Split $r$ into dyadic intervals
$[R,2R)$, enlarging to all pairs with $1\le u\le3X/R$,
$r\equiv1\bmod D_0$ and $ru\equiv a_0\bmod Q$.
On primes $\ell<w$ not dividing $2Qz$, exclude
$\ell\mid r(ru-z)$. The surviving fraction for a pair modulo
$\ell$ is $(1-1/\ell)^2$. Indeed $r$ must be nonzero and
then exactly one class of $u$ is excluded.
For any pair of classes modulo squarefree $m\le w^{s_0}$
supported on these primes, the count equals
$$
       \frac{3X\varphi(Q)}{D_0Q^2m^2}
              +O(ZX^{-\delta_1})
$$
for a sufficiently small fixed $\delta_1>0$.
As in [the mixed sieve](positive.md#3-bounded-gap-with-a-rough-cofactor),
parameterize $r,u$ in progressions of steps $D_0m,m$ and
translate modulo $Q$. Apply (4) of the linked rough endpoint
proof on intervals of lengths $R/(D_0m)+O(1)$ and
$3X/(Rm)+O(1)$. Both are $O(X^{1-\eta})$, and their product
is $O(X)$. We have $\ln X/\ln Q$ in a compact subinterval of
$(82/55,\infty)$, and $D_0=X^{o(1)}$ is coprime to $Q$.
These facts ensure the fixed power saving, including rounding.

The total discrepancy over squarefree $m$ and at most $m^2$
pairs of excluded classes is $O(ZX^{-\delta_1} w^{3s_0})$.
Take $\gamma$ small enough that this error is negligible.
The upper bound is $O(ZB^2/(D_0L^2))$ per interval. Summing
over $O(L)$ intervals proves (6).

There are at most $2/\eta$ distinct prime divisors above
$X^\eta$. Outside (6) they contribute $O(\sqrt B)$ altogether
to $v_2(\varphi(T))$. The power of two in $T$ contributes at
most one since $8\nmid T$. Combining (4), (6) and (1) proves
(3) for $\gg Z/L$ prime choices by taking $C_0$ large enough
and applying Chebyshev. All constants in this argument are
uniform for the indicated progressions, using only fixed
margins for $\ln X/\ln Q$ and $|I|/X$.

## 4. Positions

Write $v=v_2(\varphi(T))-1-t$. Then $0\le v\le2C_0\sqrt B+1$
and $v+t<H$. By (2) the label $A_T$ has valuation $v+t$, and
$A_{T+j}$ has valuation $v+t+j$ for $0\le j\le h$ using
modulus $2^{d+H+1}$. In particular $T+h$ and $T+h-v$ have
zero labels modulo $2^d$. At $m\ge H$ the endpoint
$T+m-1-v-t$ has label $2^{m-1}$ modulo $2^m$. Its gap from
$T+h$ equals $d-m+1+v\le h$, so (2) guarantees the even current
entry. Its gap from $T+h-v$ is $d-m+1$ and the corresponding
current entry at $K-v$ is even as well.

Finally sum the counts $\gg X/(QL)$ over assignments. Every
pool has reciprocal sum $\gg 1/(q_a\ln q_a)$ even after the
exclusions and earlier choices. Their product is at least
$2^{-d^2/2-O_c(d\ln d)}$. For fixed $p$ each $P_a$ divides
$p+a$, giving at most $(O(L))^{O(d)}$ total multiplicity.
Keeping a most frequent $v$ among the distinct surviving
primes preserves the claimed bound.
