# Which products of the ordinary harmonics are constant?

Use the [original disjoint comparison](paired-disjoint.md#1-the-statistic)
with both signs and the strict odd pairing. At a single scale
keep $G$ fixed. Allow arbitrary integer weights $w_j$ and let the
admissible step $h_j=3H_j$, remote row $r_j$, reference $i_j$,
cutoff $K_j\in\{L,m\}$ and shift $0\le d_j\le X^{1-\eta}$ vary,
where $0<\eta<1$ is fixed. Write
$$
 A_j(t)=D^{t+d_j}_{K_j}(2r_j)-D^{t+d_j}_m(i_j),\qquad
 U_j(t)=A_j(t)-D^{t+d_j}_\infty(2r_j)+D^{t+d_j}_\infty(i_j).
$$
Define
$$
 \begin{aligned}
   Z(t)&=\prod_j e(A_j(t))^{w_j},\qquad
   Z_o(t)=\prod_j e(U_j(t))^{w_j},\qquad e(x)=\exp(2\pi i x),\\
   P(x)&=\sum_j w_j x^{d_j}(x^{h_j}-1)
   (2^{m-K_j}x^{2r_j h_j+K_j}-x^{i_j h_j+m}).
 \end{aligned}
$$
The common scan consists of all consecutive starts $t$ for which
$t,t+\max d_j$ are in the original scan.

**Theorem.** At every sufficiently large scale, uniformly over
these choices,

1. $Z$ is constant on the common scan if and only if every
   coefficient of $P$ is divisible by $2^{m-1}$. The only
   possible constant is one.
2. For a **fixed step** $h$, if $\sum_j |w_j|<2^L$, a constant
   product requires $P=0$ as a polynomial over the integers.
   Then $Z=Z_o=1$ exactly. The least weight allowing a constant
   actual product with $P(2)\ne0$ is **exactly $2^L$**.
   With varying steps the same exclusion holds below $2^{L-1}$.
3. For any **one trial** at either cutoff, its first harmonics
   at all the consecutive shifts $0\le d\le X^{1-\eta}$ have
   no multiplicative relation constant on the scan except
   those with every exponent divisible by $2^{m-1}$.

Thus every such low-weight constant product of actual phases
transfers exactly to the omitted phases. The theorem
concerns constancy, and does not preclude a quantitative separation
of actual and omitted averages.

## 1. The arithmetic restriction on coefficients

Suppress the index $j$ in summations. Set $E f(t)=f(t+1)$ and $\Delta_g=E^g-1$.
For arbitrary integer weights and a common gap $G$ put
$$
 P(E)=\sum w E^d\Delta_h
       (2^{m-K}E^{2rh+K}-E^{ih+m}),\qquad
 Y(t)=2^m\sum_j w_j\,\operatorname{ctr} A_j(t).
$$
The choices $r,h,K,i,d$ may vary by summand. Changing the centering
does not affect the congruence
$$
        (E-2)Y(t)\equiv\Delta_G P(E)V(t+1)\pmod{2^m}.
$$
Indeed on each finite column the outgoing term is integral
before multiplication by $2^m$, and the entering term has
weight $2^{-K}$. If the product of ordinary harmonics is
constant, the right side is constant on all consecutive pairs
of scan points.

To prove necessity suppose $P\ne0$ and let $v$ be the minimum two-adic valuation of its
nonzero coefficients and put $R=2^{-v}P$. Assume $v\le m-2$. Dividing the constant
congruence is valid since its common residue is divisible by
$2^v$ when $v<m$. Thus $\Delta_G R(E)V(y)$ is constant modulo
$2^{m-v}$, with $y=t+1$.

For an integer $D\ge2$ put
$$
 B(E)=\prod_{\xi^D=1,\ \xi\ne1}R(\xi E),\qquad
 M(E)=B(E)R(E).
$$
Both have integer coefficients by Galois invariance and
integrality. Also $M\in\mathbb Z[E^D]$ by rotation, and
$M\not\equiv0\pmod2$. Indeed reduce the factors modulo any
prime over two in the cyclotomic integers. Each root of unity
reduces to a unit and every factor remains a nonzero polynomial,
even when roots coalesce. Put $T=8D\Pi$ with $\Pi=\prod_{p\le m/10}p$. Applying $\Delta_T B(E)$ kills the constant.
As $T F_{m/10}(y)\in8\mathbb Z$ and $\chi$ is unchanged under $T$,
the [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation) yields
$$
           \Delta_G\Delta_T M(E)\varphi(y)\equiv0
                  \pmod {2^{\min(3,m-v)}} .                  \tag{1}
$$
For this step only $y$ through $y+\deg B+T$ must be in the
consecutive-pair range. The additional $G$ is internal to
the original congruence.

## 2. A single contribution modulo four

Assume $v\le m-2$. Since $Nh=X^{.8+.1/\ln2+o(1)}$,
$\deg P\le X^{1-\delta}$ for $\delta=\min(.02,\eta/2)$
eventually. Choose any fixed even $a>2/\delta$. The prime number theorem
in the single fixed class three modulo four gives a prime
$p\equiv3\bmod4$ with
$$
                  z=p^a\in[2.632X,2.633X].
$$
Use $D=4p$, $T=8D\Pi$, so $D\deg P+T=o(X)$. Write $e_0$ for
the least odd-coefficient exponent of $M$. All its exponents are
multiples of $D$, and $e_0$ has odd coefficient also in
$\Delta_T M$. If $p\mid G$ set $\nu=0$. Otherwise take
$\nu\in\{0,1\}$ with $(-1)^\nu G$ a nonsquare modulo $p$,
possible since $-1$ is a nonsquare. Put $y=z-\nu G-e_0$.
All actual starts needed by the norm argument lie in
$[2.557X-o(X),2.633X+o(X)]$, inside the scan. This remains true
when the common scan is shortened on the right by $o(X)$.

Every input in $\Delta_G\Delta_T M(E)\varphi(y)$ is one modulo four.
For such inputs the totient is two modulo four precisely on even
positive powers of a prime three modulo four. On the chosen side
every argument is a multiple of $p$, so only $z$ can contribute
since all inputs lie in $[2.55X,2.72X]$. The opposite side consists
of nonsquares modulo $p$ when $p\nmid G$. When $p\mid G$ that side
also consists of multiples of $p$, but reaching $z$ there would require
an exponent $e_0-G$ of $\Delta_T M$ whose coefficient is even or
zero by minimality of $e_0$. The left side of (1) is two modulo four.
This contradicts equation (1) of the norm argument.

## 3. Sufficiency and a single trial

Every $h$ is a multiple of $2\Pi$. Thus $E^{2\Pi}-1$ divides
$P$, and also $R$ when $P\ne0$ by monic division. For $y>2$,
$V(y)$ is periodic modulo two with period $2\Pi$, by the
proper-divisor identity and evenness of $\varphi(y)$. Hence
$P=0$ or $v\ge m-1$ implies $(E-2)Y\equiv0\pmod{2^m}$.
The finite-column recurrence is valid also for the $m$ starts
immediately preceding the scan by direct evaluation of the
same lists. Iterating it gives $Y\equiv0\pmod{2^m}$ throughout
the scan, proving the converse.

For a single trial at multiple shifts, $P$ factors into
$\sum_d w_d x^d$ and the trial polynomial at shift zero.
The latter is nonzero modulo two since the reference has unit
weight and the remote endpoints are distinct from its endpoints.
Removing the common power of two from the shift polynomial leaves
a nonzero product over $\mathbb F_2$. This proves assertion 3.

## 4. The least weight that can retain a full phase

Write $q=2^{m-1}$ and $B=2^{m-L}$, so $B\ge2$ eventually.
If the step is fixed, divide $P$ by $x^h-1$ to obtain
$$
       Q(x)=\sum_j w_j(c_j x^{b_j}-x^{a_j}),\qquad
       c_j=2^{m-K_j}\in\{1,B\},\quad
       b_j=d_j+2r_jh+K_j>a_j=d_j+i_jh+m.
$$
Suppose $Z$ is constant. Every coefficient of $Q$ is divisible
by $q$ by monic division. If $W=\sum_j|w_j|<2q/B$, then
$$
             q\mid Q(1)=(B-1)\sum_{c_j=B}w_j
$$
forces the signed sum on the right to vanish, since $B-1$ is
odd and $W<q$. Hence $Q(1)=0$.

Fix any cut $l$. With $A=B/(2(B-1))$, put $f(n)=A$ for $n\le l$
and $f(n)=A-1$ afterwards. For $a<b$ and $c\in\{1,B\}$,
$$
                       |c f(b)-f(a)|\le B/2 .
$$
For $c=1$ the difference has magnitude at most one. For $c=B$
the three possible values are $B/2,-B/2,1-B/2$.
Writing $Q_n=[x^n]Q$ now gives
$$
           \left|\sum_{n\le l} Q_n\right|
             =\left|\sum_n f(n)Q_n\right|\le BW/2<q .
$$
Each prefix is divisible by $q$, so $Q=0$. For variable steps
one still has $|[x^n]P|\le BW$ because the four exponents of
each trial are distinct. Thus $W<q/B$ suffices in general.

The [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives the exact comparison
$$
             Z(t)/Z_o(t)=e\left(-2^{t-m}(2^G-1)P(2)S\right).
$$
Consequently $P=0$ forces identical products. At $W=2q/B$
take two distinct remote rows at length $L$ with the same step,
reference and shift zero, and weights $q/B,-q/B$. Their references
cancel and
$$
           P(x)=q(x^h-1)(x^{2r_1h+L}-x^{2r_2h+L}).
$$
This gives $Z=1$ with $P(2)\ne0$. The unknown $S$ still enters
the omitted product. No separation at this weight follows from
the polynomial alone.
