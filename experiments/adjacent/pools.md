# A prime progression estimate averaged over independent prime factors

Put
$$
 \theta=0.4736,\qquad \lambda=1-\theta,\qquad
 b_*=\frac{1-0.6\theta}{2-\theta}=0.4689727463\ldots .
$$
The [prime-center construction](../../prime-center.md) requires
a prime in one class modulo a product of auxiliary primes.
We can average over those primes. The elementary estimates below
raise the admissible exponent for the modulus from $13/30$ to
any fixed $b<b_*$. They apply to arbitrary reduced classes,
including classes depending on the entire factorization.

## 1. Statement and application to the prime fork

Write $L=\ln X$. Take $s=O(\sqrt L)$ disjoint sets of odd primes.
Independently sample one prime $P_i$ per set, with any
probabilities satisfying
$$
   P_i\le R_i,\quad \ln R_i=O(\sqrt L),\quad
   \prod_i R_i\le X^b,\quad
   \max_p\Pr(P_i=p)\le
   \min\{L^{-10000},R_i^{-\lambda}L^{O(1)}\}.
                                                               \tag{1}
$$
Let $Q=4\prod_i P_i$. For every assignment let $a$ be any
reduced class modulo $Q$. For fixed smooth $w$ of compact
support in $(0,\infty)$ we have
$$
  \mathbb E\left|\varphi(Q)
      \sum_{p\equiv a\bmod Q}(\ln p)w(p/X)-X\int_0^\infty w(u)\,du
                              \right|=o(X),                    \tag{2}
$$
summing over primes. In particular one can take a fixed
proportional subinterval of $[2.4X,2.7X]$ for the primes.

**Application.** Take the actual $r=\lceil\log_2(X\ln\ln X)\rceil$
and $F$ of [the prime-fork test](prime_forks.md).
For every
$$
    0<c<\sqrt{2\theta b_*}=0.6664915493\ldots,\qquad
    d=\lfloor c\sqrt{\log_2 X}\rfloor
$$
there are at least $X\,2^{-d^2/2-O_c(d\ln d)}$ primes of
**each** odd class modulo four in the required window with
$$
                         F(p)\equiv0\pmod{2^{d+1}} .           \tag{3}
$$
Thus these prime lists agree across classes on the indicated
low bits. For the test with the record length $r$ itself reduced
to $d$, the two lists can be constructed to agree in the whole
record. Neither assertion gives the required $r+1$ bits.

To prove this take any $r'\in[d,r]$ and impose
$$
        v_2(\varphi(p+r'-j))\ge d+2-j\qquad(0\le j<d).
$$
These exponents make the last $d$ terms vanish modulo
$2^{d+1}$. For $r'>d$ also impose exponent 2 at $j=d$.
For exponent $e_j$ use the pool of primes
$$
   R_j/(\ln R_j)^2<P_j\le R_j,\quad
   P_j\equiv1+q_j/2\pmod{q_j},\quad
   q_j=2^{\lceil10^5\log_2 L\rceil+e_j+1},\quad R_j=q_j^\alpha,
$$
choosing $\alpha>1/\theta$ with $\alpha c^2/2<b<b_*$.
The [Harman bound](../../harman.md#1-the-prime-input-including-powers-of-two)
gives $\gg_\alpha q_j^{\alpha-1}/\ln q_j$ choices, disjoint
by the exact valuations of $P_j-1$. Use probabilities
proportional to $1/P_j$. The largest probability is
$O((\ln q_j)^3 q_j^{1-\alpha})$, so (1) holds since
$\log_2\prod R_j=\alpha d^2/2+O_c(d\ln d)$.
The class $p\equiv j-r'\bmod P_j$ is reduced, and the
prime-power formula gives each divisibility. Use either
desired prime class modulo four. By (2) with a nonnegative
nonzero smooth weight inside $(2.45,2.65)$, a proportion
$1-o(1)$ of assignments by weight have $\gg X/(QL)$ primes.
Sum this lower bound, using that the weight of each assignment
is proportional to $1/Q$ and the reciprocal sum in each pool
is $\gg 1/(q_j\ln q_j)$. A prime can be counted at most
$(O(L))^{d+1}$ times, by taking divisors of its shifts.
This gives the two claims.

## 2. Reduction to conductor sums

In (2) use the von Mangoldt function $\Lambda$ instead of
the logarithmically weighted prime indicator. Prime powers
cost $O(Q\sqrt X L^2)=o(X)$. The principal character gives
the stated main term by the prime number theorem, since the
contribution of prime factors of $Q$ is $O(L^2)$.
For the other characters replace each induced character by its
primitive character of conductor $f\mid Q$, costing
$O(QL^2)=o(X)$ in total. By orthogonality it remains to bound
$$
  \sum_{f\mid Q,\ f>1}
       \sum_{\chi\bmod f}^{*}\overline{\chi(a)}
            \sum_n\Lambda(n)w(n/X)\chi(n),                    \tag{4}
$$
in expected absolute value. The star means primitive characters.
The conductor $4$ alone gives $o(X)$ by the fixed progression
prime number theorem, and conductors $2\bmod4$ give nothing.
Thus we need
$$
          f=b_0\prod_{i\in S}P_i,\quad b_0=1,4,\quad
          S\ne\varnothing .
$$
Use the triangle inequality over these subsets, preserving the
sum over primitive characters at each such $f$.

We give the elementary convolution identity used below.
Take $k=6$ and $U=(CX)^{1/k}$ for a fixed $C$ beyond the
support of $w$. With Dirichlet convolution, $\mu_U$ the Möbius
function cut off at $U$, and $\mathbf 1$ the constant one,
$$
 \Lambda=\sum_{j=1}^k(-1)^{j-1}{k\choose j}
     \mu_U^{*j}*\mathbf1^{*(j-1)}*\log \quad(n\le CX).
$$
Indeed $(\mathbf1_{\{1\}}-\mu_U*\mathbf1)^{*k}$ vanishes
there and $\Lambda*\mathbf1=\log$. Split the at most 12
variables into smooth dyadic pieces $x_i\asymp T_i$ with
$T_i\ge1$ and $\prod_i T_i\asymp X$. The Möbius factors also
retain the sharp cutoff at $U$. There are $O(L^{12})$ pieces.
By Fourier inversion of the smooth compactly supported function
$u\mapsto w(e^u)$ one can separate $w(\prod x_i/X)$ into
$X^{-it}\prod x_i^{it}$ integrated against a fixed rapidly
decaying density. Its $L^1$ norm is bounded. In estimates
requiring derivatives we can truncate at $|t|\le X^\epsilon$
for any fixed $\epsilon>0$, with negligible error by the
trivial bound on the finite sums.

A group of variables of product scale $M$ now has coefficients
$c_m$ supported on $m\asymp M$, with
$$
   |c_m|\ll L\tau_{12}(m),\qquad
   \sum_m |c_m|^2\ll M L^{146} .                              \tag{5}
$$
Here $\tau_j$ counts ordered $j$-factorizations.
Indeed $\tau_{12}(m)^2\le\tau_{144}(m)$ by realizing two
exponent compositions at each prime as row and column totals
of a nonnegative integer matrix. Sum $\tau_{144}$ by bounding
one variable after fixing the others and using the harmonic sum.

Choose $0.39<u_0<0.4$ close enough to $0.4$ that
$$
        \lambda(1-u_0-b)>b-u_0.                               \tag{6}
$$
We may and do enlarge $b$ if necessary to $b>0.46$.
Put $t_i=\ln T_i/\sum_j\ln T_j$, so the $t_i$ are nonnegative
and sum to one. A subset with sum in $[u_0,1-u_0]$ gives
two groups of scales $M\asymp X^u,N\asymp X^{1-u}$ with
$u_0\le u\le1/2$. These pieces are treated next.

## 3. Averaging the longer sum

For $D\le X$, $R\le X$ and coefficients $c_n$ on $n\asymp N$,
we use
$$
 \sum_{\substack{r\le R\\(r,D)=1}}\,
 \sum_{\chi_D\bmod D}\ \sum_{\chi_r\bmod r}^{*}
       \left|\sum_n c_n\chi_D(n)\chi_r(n)\right|^2
     \ll (N+DR^2)L\sum_n|c_n|^2.                              \tag{7}
$$
First sum over $\chi_D$, leaving $\varphi(D)$ times the
sum over reduced classes $n=a+Dv$ of the squared sums.
Expand primitive $\chi_r$ by its Gauss sum of modulus
$\sqrt r$, then bound the sum of squares by extending
orthogonality to all characters modulo $r$ on the frequency
variable. This gives at most the sum over units $h\bmod r$
of the squared additive sums at frequencies $Dh/r$ in $v$.
These fractions across $r\le R$ are $1/R^2$-separated
modulo one. The additive large sieve bound
$O(N/D+1+R^2 L)$ follows directly by duality. Each row
of the Gram matrix is bounded in absolute sum by the
diagonal length and $O(R^2 L)$ from geometric sums at the
successive separated distances. This proves (7).

For a fixed $S$ write $\sigma=\sum_{i\in S}\log_X R_i$.
First suppose $\sigma\le0.2$. For the longer sum take
$D=b_0$, varying all slots in $S$ in (7) with $R=X^\sigma$.
The product $r$ identifies all the choices by disjointness.
The probability of any one product is at most
$L^{-10000|S|}$. Thus by (5) and (7) the expected sum of
squares over the primitive characters of $f$ is
$\ll N^2 L^{147-10000|S|}$.
For the shorter sum use ordinary character orthogonality at
each $f$, giving
$$
       O((M+f)M L^{146})=O(M^2 L^{146}).
$$
Cauchy over characters and assignments gives
$O(XL^{147-5000|S|})$ per piece. Summing over all nonempty
subsets of these sizes and all pieces is $o(X)$ since
$s=O(\sqrt L)$. The class $a$ has disappeared in the
Cauchy bound.

Suppose now $\sigma>0.2$. Fix a sufficiently small
$\delta>0$, and choose a subcollection of the slots in $S$
of total nominal exponent
$$
       \rho=\min(\sigma-\delta,\,1-u-\sigma-\delta)+o(1).
$$
This is possible since the maximal individual exponent is
$O(L^{-1/2})$. Condition on all other slots. Use (7) with
$D$ the fixed part of $f$ and $R=X^\rho$. Then
$DR^2\ll X^{\sigma+\rho}\ll N$. Each value of the varying
product has probability at most $X^{-\lambda\rho+o(1)}$
by (1), since $s\ln L=o(L)$. For the longer sum the
conditional expected sum of squares is thus
$\ll N^2 X^{-\lambda\rho+o(1)}$. The shorter sum costs
$\ll M^2 X^{(\sigma-u)_++o(1)}$ by orthogonality. Together
they give
$$
           O\left(X^{1+((\sigma-u)_+-\lambda\rho)/2+o(1)}\right).
$$
There is a fixed power saving. Indeed
$\lambda\sigma>(\sigma-u)_+$ with uniform margin here,
and $\lambda(1-u-\sigma)>(\sigma-u)_+$ by (6) for
$\sigma\ge u$, the worst case being $u=u_0,\sigma=b$.
For $\sigma<u$ use $1-u-\sigma\ge1/2-b>0$.
Take $\delta$ small enough to preserve the margins.
This absorbs the $2^s=X^{o(1)}$ possible subsets and all
dyadic subdivisions.

## 4. The remaining pieces

We give an individual estimate where the preceding grouping
fails. If some $t_i>1-u_0$, it is a smooth free variable,
since the Möbius variables have $t_i\le1/6+o(1)$.
Otherwise all $t_i<u_0$. At least two must exceed
$1-2u_0$. Indeed if at most one exceeds it, start with the
largest and add the rest until reaching $u_0$. This produces
a forbidden subset in $[u_0,1-u_0]$. The two largest have
sum greater than $2(1-2u_0)>u_0$ and therefore greater than
$1-u_0$. In both cases there is a smooth free variable of
largest scale $T$, a second variable of scale $M\le T$,
and a remaining product of scale $N\ll X^{u_0}$, with
$TMN\asymp X$. Empty groups have scale one.

Fix $f>1$ and a reduced class $a$. For the free variable $t'$
use a smooth weight $W(t'/T)$ in one Fourier component of
Section 2. For $|t|\le X^\epsilon$, the $j$th derivative
of $W$ is $O_j(L X^{j\epsilon})$ on fixed compact support
away from zero, by the form of the free variable. Write $m,n$
for the other groups, restricting to $(mn,f)=1$.
Primitive character orthogonality turns their inner sum into
$$
 \sum_{l\mid f}\mu(f/l)\varphi(l)
       \sum_{\substack{t'\equiv a\overline{mn}\bmod l\\(t',f)=1}}
                   W(t'/T).
$$
This formula follows by Möbius inversion over induced
characters on the units. Remove the coprimality with $f$
by writing $t'=cv$ with weight $\mu(c)$, $c\mid f$,
$(c,l)=1$. Poisson summation on the $v$ progression gives
$$
  \frac{T}{lc}\sum_{h\in\mathbb Z}
      \widehat W\left(\frac{hT}{lc}\right)
             e_l(ha\overline{cmn}),\qquad e_l(x)=e^{2\pi ix/l},
$$
with the negative sign in the real Fourier transform.
For $h=0$ the factor after the $c$ sum, including
$\varphi(l)$, is $T\varphi(f)/f$ independent of $l$,
so the zero terms cancel. Truncate the others at
$1\le|h|\le H=X^{3\epsilon}lc/T$ with negligible error by
repeated integration by parts. If $H<1$ there is no sum.

For fixed $l,c$, group the coefficients of $h,m$ by residues
$h\overline m\bmod l$. Their squared norm is
$$
          \ll X^{o(1)} HM(1+HM/l).                            \tag{8}
$$
Indeed the coefficients are bounded by $X^{o(1)}$ by (5)
and the usual divisor bound. For fixed $h_2,m_1$ the product
$h_1m_2$ is nonzero of size $O(HM)$ and must be congruent
to $h_2m_1\bmod l$. For each of $O(1+HM/l)$ possibilities
there are $X^{o(1)}$ factorizations. This proves (8).
Grouping $n$ by its inverse modulo $l$ costs squared norm
$\ll X^{o(1)}N(1+N/l)$ by Cauchy. The matrix of phases
between these residues has operator norm $\sqrt l$,
by additive orthogonality and $(ac,l)=1$.

Including the factor $\varphi(l)T/(lc)$, the resulting bound is
$$
 \begin{aligned}
 &\ll X^{o(1)}\frac Tc
           \sqrt{HM(1+HM/l)\,N(l+N)}\\
 &\ll X^{1/2+3\epsilon+o(1)}
       \sqrt{l(l+N)(1/c+M/T)}
   \ll X^{1/2+b+3\epsilon+o(1)} .
 \end{aligned}
$$
Here $N\ll X^{u_0}$, $u_0<b$, $l\le f\le4X^b$ and $M\le T$.
Choose $\epsilon$ with $3\epsilon<1/2-b$. The power saving
absorbs the divisor sums, the subsets and the subdivisions.
This proves (2).

## 5. Adding a small fixed part to the modulus

There is a useful uniform version. Replace the factor 4 in
$Q$ by an arbitrary fixed-for-this-scale integer $D=X^{o(1)}$,
coprime to every pool prime, and allow $w$ to be any fixed
smooth weight as above. Then
$$
 \mathbb E\max_{(a,Q)=1}\left|
   \varphi(Q)\sum_{p\equiv a\bmod Q}(\ln p)w(p/X)
  -\varphi(D)\sum_{p\equiv a\bmod D}(\ln p)w(p/X)
                   \right|=o(X).                              \tag{9}
$$
Indeed use the original character expansion and group by the
set $S$ of **pool** primes on which the character is nonprincipal.
For $S$ empty the contribution is precisely the second sum,
up to deletion of prime factors and higher powers as before.
For nonempty $S$ drop the principal components on the other
pool primes at total cost $O(QL^2)$ for $\Lambda$, keeping
the character on $D$ as it is. In Section 3 simply include
the full $D$ in the fixed part of each modulus, summing over
all characters there. The positive power margins cover this
change, including in the case $\sigma\le0.2$, where
$DX^{2\sigma}\le X^{0.4+o(1)}$ and $DX^\sigma\le X^{0.2+o(1)}$.
Crucially this case incurs no factor counting divisors of $D$.
Retain the imprimitive character on $D$ everywhere. For the
pieces of Section 4 only, sum over all characters of $D$ by
orthogonality, and over primitive characters on the product
$R=\prod_{i\in S}P_i$ by Möbius inversion. In the displayed
primitive projection there take $f=DR$ and restrict $l$ to
$D l'$ with $l'\mid R$, using coefficient $\mu(R/l')$.
The unit condition remains $(t',f)=1$. The zero frequency
still cancels since $R>1$, and the same bounds apply.
This latter procedure avoids changing an imprimitive
character inside a convolution. All bounds before the
assignment average were independent of the residue, giving
the maximum in (9).

## 6. Consequences for nearby positions

The constant $0.64066\ldots$ in both
[the every-depth theorem](every.md)
and [the almost-everywhere gap-one theorem](positive.md)
can therefore be replaced by $0.66649\ldots$.

For the first, use the larger padding of Section 1 and split
each repeated pool evenly into disjoint parts before sampling.
Removing the forbidden prime factors of the shifts costs only
$O(L)$ primes per pool. No exceptional conductor deletions
are needed. The small fixed modulus in (9) is 8. Take a
nonnegative smooth weight supported in $(1.48,1.55)$, which
always puts the shifted endpoint in $(2.45X,2.65X)$.
By (9) and the ordinary prime number theorem modulo 8, the
prime lower bound holds for $1-o(1)$ of the assignments
with reciprocal product weights. The two upper estimates for
the variance and large prime factors there hold for each
assignment separately. They only use that the auxiliary
product has log exponent in a fixed compact subinterval of
$(0,55/82)$, the reciprocal sum of its prime factors is $o(1)$
and the maximal prime is $X^{o(1)}$. Thus their deletions
and the final count go through on the successful assignments.

For the second, follow Section 4 of the linked positive
approximation, making the same increase in padding, enlarged
further for its Fourier bounds if necessary.
Condition on the small cofactor $R$ in that proof. Apply (9)
to the pools of $P_j$ at prime scale $X/(bR)$ in that notation,
with fixed part $D=4Wm$. Use a smooth nonnegative weight of
integral one supported inside $(2.45,2.65)$ in place of the
indicator of that interval times its reciprocal length, inserting
the corresponding bounded multiplier in $\rho$.
The exponent margin is unchanged since $bR=X^{o(1)}$.
The exceptional-conductor deletions there guarantee (5) of that
proof for the **fixed part** $4Wm$ by exactly its argument
for small-radical and excluded factors. Partial summation or
smooth approximation by finitely many intervals gives the
same asymptotic for the smooth test. Consequently (5) of that
proof for the full modulus holds with relative error $o(1)$
**in expected absolute value** over the $P_j$, uniformly
for each admissible $W,m$ and simultaneously over all reduced
classes for that modulus. For each fixed $z$ sum it only over
the compatible classes. Conditional normalization by
$\varphi(4\prod_j P_j)$ cancels the entire pool-prime part of
the denominator, so the error after averaging is
$o(V\prod_{\ell\mid m}g(\ell))$ there. The Bonferroni sum
has bounded total reciprocal weight as before. For omitted
prime factors Brun–Titchmarsh still works for each individual
assignment because the log exponent is bounded below 1.
This proves the needed lower bound (3) there on the averaged
measure. The Fourier comparison concerns the original
unfiltered measure and uses no prime estimates.
