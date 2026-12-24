# Chen's sieve for two unequal polylogarithmic slopes

**Claim.** Fix $A,H>0$ and $0<\delta<1/10$. Let $c,d\le (\ln X)^A$
be coprime positive integers with exactly one even. In any interval
$I\subset[X,2X]$ of length $|I|\ge X/(\ln X)^H$, there are
$$
 \gg_{A,H,\delta}
 \frac{|I|}{cd(\ln X)^2}
 \prod_{\substack{\ell\mid cd\\\ell>2}}
                  \frac{\ell-1}{\ell-2}                         \tag{1}
$$
integers $n=cp\in I$ with $p$ prime and $n+1=dw$, where $w$ is
prime or the product of two distinct primes, each prime factor
exceeding $X^\delta$. Here and below $\ell$ in products is prime.
The result is uniform in the stated ranges, with an ineffective
threshold. It requires no equality of totients. In particular if
$\varphi(c)=\varphi(d)=F$ then
$$
 \varphi(n)=F(p-1),\qquad \varphi(n+1)=F\varphi(w)
$$
for all these $n$, because the large factors are coprime to the
fixed parts at each scale.

We give the details of the reduction to
[Matomäki–Shao, Theorem 6.4 and Appendix A](https://arxiv.org/pdf/1512.03213#page=30).
We follow the proof in the appendix with ordinary absolute
distribution errors. This keeps the multiplicity of prime triples
explicit and allows the interval in (1) to shrink. For the bilinear
estimate we verify the small-conductor case using that one variable
is prime. This supplies the needed estimate at zero phase
directly.

For larger multipliers see [the averaged estimate](chen-average.md)
over families with equal totients. An [individual estimate for
smooth multipliers](chen-large-uniform.md) works up to a small
power of $X$ after excluding at most one prime from the multipliers.

## 1. Linear forms and local densities

Choose $1\le p_0\le d$ with $cp_0\equiv-1\pmod d$ and put
$w_0=(cp_0+1)/d$. Take
$$
 P(t)=dt+p_0,\qquad W(t)=ct+w_0,\qquad d w_0-cp_0=1 .
$$
Thus $cP(t)+1=dW(t)$. Write $x=\lfloor X/(cd)\rfloor$,
$L=\ln x$, and let $J$ be the real interval of $t\in[x,2x)$ with
$cP(t)\in I$, taking half-open endpoints. Its length
$T=|I|/(cd)+O(1)$ is $\gg x/L^{H+1}$. In particular
$c,d\le L^{A+1}$ for large $X$. All sieve sums below are over
integers $t\in J$.

The determinant gives exactly two roots of $PW$ at primes outside
$cd$, and one at primes dividing $cd$. Hence the pair is admissible.
The conditional densities for sieving $W$ subject to $P$ prime are
$$
 h_1(\ell)=
 \begin{cases}
  0&\ell\mid c,\\
  1/\ell&\ell\mid d,\\
  1/(\ell-1)&\ell\nmid cd .
 \end{cases}
$$
For $h_2$ interchange $c,d$. Extend both multiplicatively to
squarefree numbers. Write $V_i(y)=\prod_{\ell<y}(1-h_i(\ell))$.
For $y>cd+2$,
$$
 V(y):=\frac d{\varphi(d)}V_1(y)=\frac c{\varphi(c)}V_2(y)
 =\prod_{\substack{2<\ell<y}}\left(1-\frac1{\ell-1}\right)
   \prod_{\substack{\ell\mid cd\\\ell>2}}\frac{\ell-1}{\ell-2}.
                                                               \tag{2}
$$
The first product is asymptotic to a positive absolute constant
divided by $\ln y$, by Mertens and an absolutely convergent
correction. The dimension-one upper product condition of
[Matomäki–Shao, Lemma A.1](https://arxiv.org/pdf/1512.03213#page=30)
holds with an absolute constant since $h_i(2)\le1/2$ and
$h_i(\ell)\le1/(\ell-1)$ for $\ell>2$. In fact over
$z_1\le\ell<z_2$ the product of $(1-h_i(\ell))^{-1}$ is
at most $(1+O(1/\ln z_1))\ln z_2/\ln z_1$ by Mertens.

Fix a small constant $0<\epsilon<1/100$, and set
$$
 z=x^{1/10},\qquad y=x^{1/3-\epsilon},\qquad
 D=x^{1/2-\epsilon}.
$$
In all distribution estimates an error $O_C(xL^{-C})$ is available
for every fixed $C$, with dependence also on $A,H,\epsilon$.

## 2. Two distribution estimates

Let $\mathcal A$ count $W(t)$ when $P(t)$ is prime and let
$|\mathcal A_r|$ count the members divisible by $r$.
Then
$$
 X_1=\frac d{\varphi(d)}\int_J\frac{dt}{\ln P(t)},\qquad
 \sum_{r\le D}\mu^2(r)\big||\mathcal A_r|-h_1(r)X_1\big|
       \ll_C xL^{-C}.                                          \tag{3}
$$
Indeed if $(r,c)>1$ both terms vanish. Otherwise $r\mid W(t)$
specifies one reduced class of $P(t)$ modulo $dr$ by the determinant,
and $h_1(r)=\varphi(d)/\varphi(dr)$. Use
[Bombieri–Vinogradov in prime-counting form, Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
at both endpoints of $P(J)$ and the prime number theorem with
logarithmic savings. The moduli $dr$ are distinct and
$\le x^{1/2-\epsilon/2}$. Endpoint rounding contributes $O(D)$.

For the switched sums, let $b_j(v)$ count ordered prime triples
$v=p_1p_2p_3$ in the following ranges, with $p_3\ge z$ in both.
$$
\begin{array}{ll}
 j=1:& z\le p_1<y,\quad y\le p_2\le\sqrt{W(2x)/p_1},\\
 j=2:& y\le p_1\le p_2\le\sqrt{W(2x)/p_1}.
\end{array}                                                   \tag{4}
$$
Let $\mathcal B^{(j)}$ count $P(t)$ with weight $b_j(W(t))$.
Put $N_j=\sum_{v\in W(J)} b_j(v)$. We claim
$$
 X_{2,j}=\frac{N_j}{\varphi(c)},\qquad
 \sum_{r\le D}\mu^2(r)
  \big||\mathcal B^{(j)}_r|-h_2(r)X_{2,j}\big|
       \ll_C xL^{-C}.                                         \tag{5}
$$
As before, when $(r,d)=1$ the relevant class of $v=W(t)$
is reduced modulo $cr$ and $h_2(r)=\varphi(c)/\varphi(cr)$.
The complementary moduli give zero on both sides.

Here is a proof of the required distribution for (4). For
$q\le Q=x^{1/2-\epsilon/2}$ sum over $q$ the maximum over
$(a,q)=1$ of the absolute discrepancy of $b_j$ on $W(J)$ in class
$a\bmod q$ from its coprime total divided by $\varphi(q)$.
This sum is $O_C(xL^{-C})$. In fact write $v=mn$, $m=p_1p_2$,
$n=p_3$. The coefficient of $m$ counts allowed ordered pairs
and is at most two. The coefficient of $n$ is the prime indicator
above $z$. Throughout the product interval,
$$
 x^{.29}\le m,n\le x^{.71},\qquad mn\asymp cx .
$$
Indeed $p_1\le W(2x)^{1/3}$ and $m\le W(2x)^{2/3}$, with
$m\ge\min(zy,y^2)$. Partition the two ranges into intervals of
ratio $1+L^{-J_0}$ for a sufficiently large fixed $J_0$.
Boxes crossing either product boundary cost
$O(cxL^{-J_0}\ln Q+Q)$ in the sum of discrepancies. Their
products lie within $O(cxL^{-J_0})$ of an endpoint, each integer
has multiplicity at most six, and one may use the elementary
bounds by length divided by $q$ plus one for a class and
$\sum_{q\le Q}1/\varphi(q)\ll\ln(2Q)$ for the main term.

For each interior box let $M,N$ be upper endpoints and let
$\alpha_m,\beta_n$ be these two coefficients restricted to the box.
Thus $MN\asymp cx$. Orthogonality bounds the discrepancy sum by
$$
 \sum_{ds\le Q,\ d>1}\frac1{\varphi(d)\varphi(s)}
    \sum_{\chi\bmod d}^{*}
    \left|\sum_{(m,s)=1}\alpha_m\chi(m)\right|
    \left|\sum_{(n,s)=1}\beta_n\chi(n)\right| .               \tag{6}
$$
Here $d$ is a conductor local to (6) and the star denotes primitive
characters. We used $\varphi(ds)\ge\varphi(d)\varphi(s)$.
For $d\le L^R$, with $R$ fixed, the second sum inside absolute
values is $\ll_{E,R} N L^{-E}$ for every $E$ by Siegel–Walfisz
at both endpoints, since deleting primes dividing $s$ removes
$O(\ln x)$ terms. Equivalently one can retain the single
modulus $d$ in the prime-counting theorem cited for (3), then sum
against $\chi$ over reduced classes with $R$ extra powers of $L$
in the requested saving. Thus this part is $\ll_{E,R}MN L^{R+1-E}$.
For $d\sim D_0>L^R$ at fixed $s$, Cauchy–Schwarz and the
[multiplicative large sieve, equation (12)](https://terrytao.wordpress.com/2015/01/10/254a-notes-3-the-large-sieve-and-the-bombieri-vinogradov-theorem/)
bound the inner conductor sum, including $1/\varphi(d)$, by
$$
 \ll \frac{\sqrt{(M+D_0^2)(N+D_0^2)MN}}{D_0}
 \ll \frac{MN}{D_0}+M\sqrt N+N\sqrt M+D_0\sqrt{MN}.
$$
This gives any desired logarithmic saving by taking $R$ large
and then $E$ large, even after summing over $s$ with weight
$1/\varphi(s)$, dyadic ranges and the $L^{O(J_0+1)}$ boxes.
Finally, omitting the coprimality condition from the main term
costs $O((cx/z+1)\ln(2Q))$ in total. Indeed each $q$ has $O(1)$
prime factors $\ge z$ and all prime divisors of a represented
$v$ exceed or equal $z$. This proves (5).

For use in the sieve, we also have
$$
 N_j=(\delta_j+o(1))\frac{cT}{L},\qquad
 \delta_j=\iint_{\mathcal R_j}\frac{da\,db}{ab(1-a-b)},       \tag{7}
$$
where $\mathcal R_1$ has $.1\le a\le 1/3-\epsilon$,
$1/3-\epsilon\le b\le(1-a)/2$, and $\mathcal R_2$ has
$1/3-\epsilon\le a\le 1/3$, $a\le b\le(1-a)/2$.
For each pair in (4), the entire interval $W(J)/(p_1p_2)$
is above $z$. The prime number theorem with arbitrarily large
logarithmic savings gives the number of $p_3$ there as
$$
 (1+o(1))\frac{cT}{p_1p_2 L(1-a-b)},\qquad
 a=\ln p_1/L,\quad b=\ln p_2/L .
$$
This is uniform since the interval has relative length
$\gg L^{-H-1}$, $1-a-b$ is bounded below and $\ln c=O(\ln L)$.
Mertens' formula gives the double integral by Riemann sums in
$a,b$ with prime reciprocal weights, since the boundaries change
by $O((\ln L)/L)$ and have measure zero.

## 3. Sieve and numerical margin

Write $S(\mathcal C,v)$ for the weight of members of a sequence
$\mathcal C$ free of primes below $v$, and let $\mathcal A_p$
be the members of $\mathcal A$ divisible by $p$, divided by $p$.
Use the Chen combination from Appendix A,
$$
 S(\mathcal A,z)-\frac12\sum_{z\le p<y} S(\mathcal A_p,z)
              -\frac12 T_1-T_2,\qquad
 T_j=\sum_{t\in J,\ P(t)\ \mathrm{prime}} b_j(W(t)).          \tag{8}
$$
Apart from nonsquarefree $W(t)$ this is a lower bound for the
desired count. Indeed any rough squarefree $W(t)$ with two prime
factors below $y$ contributes at most zero. With three or more
factors and at most one below $y$, there must be exactly three
since $zy^3>W(2x)$. In increasing order they occur in (4) and
the deductions again suffice. The total possible overcount from
squares is $O(cx/z+\sqrt{cx})$ by summing over their prime roots
$\ge z$.

Apply the linear sieve of Lemma A.1 with functions $f,F$ of
that lemma. Its errors can be bounded by a fixed multiple of
the sum of absolute remainders up to the chosen level for any
fixed sieve tolerance, which we may take arbitrarily small.
For the first term take level $D$. For the middle sum take
level $D/p$ at each $p$ with main parameter $h_1(p)X_1$.
The errors summed over all $p$ still satisfy (3) up to a bounded
factor, since $p\ge z$ is coprime to the divisors composed of
primes below $z$ and each resulting modulus $\le D$ has
boundedly many such $p$. If $s=\ln(D/p)/\ln z<2$, sieve only to
$\sqrt{D/p}$ for this upper bound. Then
$V_1(\sqrt{D/p})F(2)=(1+o(1))V_1(z)F(s)$ by (2) and
$F(s)=2e^\gamma/s$ for $1\le s\le3$. This respects the
restriction on the sieve cutoff in Lemma A.1. Finally
$T_j\le S(\mathcal B^{(j)},x^{1/6})$ since $P(t)$ is large,
so apply (5) at level $D$.

Divide (8) by $TV(z)/L$. Equations (2), (3), (5), (7), and
Mertens' formula on the middle sum give the lower bound
$$
 f(5-10\epsilon)
 -\frac12\int_{.1}^{1/3-\epsilon}F(5-10\epsilon-10t)\frac{dt}t
 -\frac35 F(3-6\epsilon)(\tfrac12\delta_1+\delta_2)
 -o(1) .                                                       \tag{9}
$$
Here the sieve tolerance is sent to zero after taking the lower
limit as $x\to\infty$. The ratio $3/5$ is
$\lim V(x^{1/6})/V(z)$.

For a direct verification of positivity, send $\epsilon$ to zero
in the main expression, so $\delta_2\to0$, and divide by
$2e^\gamma$. The differential equations in Lemma A.1 give
$f(5)/(2e^\gamma)\ge\ln(4)/5$. For $1\le s\le4$,
$$
 \frac{F(s)}{2e^\gamma}
 =\frac1s\left(1+\int_2^{\max(2,s-1)}
                            \frac{\ln(u-1)}u\,du\right).
$$
In the integral of (9), before the factor $1/2$, the first term
contributes $\ln(8)/5$ and the correction contributes
$$
 \frac15\int_0^1\frac{\ln(1+v)}{2+v}
                         \ln\frac{4(2-v)}{3+v}\,dv\le\frac1{45}.
$$
Indeed the first fraction is at most $v/2$ and the concave
logarithm is at most $1-5v/6$ by its tangent at zero. Also,
$$
 \delta_1(0)=\int_{.1}^{1/3}\frac{\ln(2-3a)}{a(1-a)}\,da
 \le \ln(10/3)-2\ln(27/20)
 -\frac5{17}\left(\ln(10/3)+4\ln(27/20)-\frac{21}{10}\right)
 <.515,
$$
by $\ln(1+v)\le v-5v^2/17$ on $[0,.7]$. The resulting margin
is at least $\ln(2)/10-1/90-.515/10>.006$. By continuity a
sufficiently small fixed $\epsilon$ works. This proves (1)
since $z>X^\delta$ for all large $X$ and the square error is
negligible.

The argument does not distinguish prime $w$ from a semiprime
$w$. In the latter case $w=rs$ gives $\varphi(w)=w-r-s+1$,
so the error in replacing $\varphi(w)$ by $w$ can be as large
as order $w/z$ in the bounds proved here.
