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
2. Even with **varying steps**, if $\sum_j |w_j|<2^L$, a constant
   product requires $P=0$ as a polynomial over the integers.
   Then $Z=Z_o=1$ exactly. The least weight allowing a constant
   actual product with $P(2)\ne0$ is **exactly $2^L$**.
3. For any **one trial** at either cutoff, its first harmonics
   at all the consecutive shifts $0\le d\le X^{1-\eta}$ have
   no multiplicative relation constant on the scan except
   those with every exponent divisible by $2^{m-1}$.

Below this threshold, constancy of **either** product forces
both products to be identically one. The theorem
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

Write $q=2^{m-1}$, $b=m-L$, $B=2^b$ and $h_0=2\Pi$.
Every step is $h_j=p_j h_0$ with an odd prime
$p_j\in[m^3,2m^3]$. Suppose $Z$ is constant and
$W=\sum |w_j|<2q/B$. The polynomial $F=P/q$ has integer
coefficients by Sections 1–2. We show $F=0$.

View the coefficient list of $x^{u+h_j}-x^u$ as an edge in
the residue class of $u$ modulo $h_0$. Each trial contributes
two such edges, of signed weights $w_j 2^{m-K_j}/q$ at the
remote end and $-w_j/q$ at the reference. The total absolute
weight of the edges before combining them is at most
$$
                       (B+1)W/q<3 .
$$
Each residue class has coefficient sum zero. Within a class
the sum of the positive coefficients of $F$ is bounded by the
absolute edge weight there. It is an integer, so if $F\ne0$
it is supported on at most two classes.

In a class where $F$ is nonzero and the absolute edge weight
is below two, the list must consist of a single $+1,-1$ pair.
Its indices must differ by an allowed edge length $p_j h_0$.
Otherwise the two indices cannot be incident to the same edge,
and each needs incident absolute weight at least one.

For a single occupied class the edge weight there is at most
$BW/q<2$. Indeed the two edges of an $L$ trial lie in different
classes since $0<b<h_0$, and those of an $m$ trial together
cost $2|w_j|/q\le B|w_j|/q$. With two occupied classes, each
uses weight at least one, leaving less than two for the other.
Thus in **every** occupied class there must be just one such pair.

For $0\le a<h_0$ put
$$
 H_a=\sum_{u\equiv a\bmod h_0}\frac{u-a}{h_0}[x^u]F,\qquad
 T_a=\sum_{\substack{K_j=L\\ d_j+L\equiv a\bmod h_0}}w_j p_j.
$$
Each nonzero $H_a$ is an odd signed prime, with exactly one
such entry per occupied class. Taking the first moment of the
edges within each class gives
$$
                         B T_a-T_{a-b}=q H_a                      \tag{2}
$$
with subscripts modulo $h_0$. The $m$ trials give zero here
because their two edges have equal lengths and opposite weights.

Every cycle of subtraction by $b$ has length
$l=h_0/\gcd(b,h_0)\gg h_0/m$. Since at most two $H_a$ are
nonzero, each cycle contains $2m$ consecutive zeros eventually.
Along these zeros (2) multiplies $T_a$ by $B$ at every step.
Since $|T_a|\le 2m^3 W<2^{2m}$, integrality gives $T_{a_0}=0$
at the beginning of such a run. Iterating around the entire
cycle gives
$$
                \sum_{s=0}^{l-1} B^{l-1-s} H_{a_0-sb}=0 .
$$
If any term were nonzero the last nonzero one would have
strictly smaller two-adic valuation than the others. Hence
there are no occupied classes.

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

## 5. Testing constancy on the omitted side

Even without rationality, $Z_o(t+1)/Z_o(t)^2=Z(t+1)/Z(t)^2$
by the exact comparison. If $Z_o$ is constant then the
right side is constant, so the proof in Sections 1–2 again
forces every coefficient of $P$ to be divisible by $q$. Thus
$Z=1$. The exact comparison then gives $Z_o(t+1)=Z_o(t)^2$,
so the constant must itself be one. This proves the reverse
implication below the weight threshold.

Above or at that threshold, when $q$ divides $P$ and $P(2)\ne0$,
constancy of $Z_o$ at even a single scale with at least two
consecutive starts forces rationality of $S$. Conversely under
rationality all such products are constant at every sufficiently
large scale by the gap divisibility. Thus the classification
isolates a case in which the comparison is still unresolved.

## 6. Which products can survive at the threshold?

In fact suppose $Z$ is constant, $P\ne0$, and
$$
                       W<\frac{3q}{B+1}.
$$
This allows nearly $1.5$ times the minimum weight. Then for
some admissible step $h$ used in the product and distinct
nonnegative exponents $u,v$ one necessarily has
$$
                    P=q(x^h-1)(x^u-x^v).                        \tag{3}
$$
In particular **every** such nonzero polynomial has $P(2)\ne0$.

To prove this, repeat the edge count in Section 4. The total
absolute edge weight is below three. Two occupied classes
would each have weight below two, ruled out by the same cycle
argument using (2). For a single occupied class $a$, that
argument forces $H_a=0$ even without oddness, since only one
term can remain in the cycle sum. The positive coefficient
mass of $F$ cannot be one, as the two exponents would be
distinct with zero difference of first moments. Thus the
mass is two. Some contributing edge joins opposite signs,
since otherwise pairing with the sign of $F$ would give
$4\le (B+1)W/q$. Remove one unit of mass of each sign at
these endpoints. The two remaining units have the opposite
displacement by $H_a=0$. This proves (3).

At $W=2q/B$ the absolute edge weight in class $a$ must be
exactly two. Since $B>2$ eventually, every nonzero trial has
length $L$ and its remote edge lies in that class. All the
reference edges cancel exactly in class $a+b$. There is no
cancellation of remote coefficients. The only possible steps
are $h$ and $|u-v|$, by inspecting all opposite-sign pairs in
(3). If just one step $h$ occurs, then $h\mid u-v$. Indeed
after dividing the reference sum by $x^h-1$ the signed list of
reference bases vanishes. Each remote base is its reference
base minus $b$ modulo $h$, so dividing the remote sum by the
same factor gives zero modulo $x^h-1$.

For a fixed reference index $i$, a second distinct step is
impossible at the minimum. If both spans are steps, they are
odd multiples of $h_0$. Order the exponents and orient the
overall sign so the polynomial is
$q x^w(x^h-1)(x^k-1)$ with both $h,k$ steps.
Negative remote weights then start at $w$ and positive ones
at $w+h$ or $w+k$. Moving each remote base back to its reference
adds $b-(2r-i)h_j$, the same residue modulo $2h_0$ for every
term. All signed reference edges therefore point the same
way between two distinct classes modulo $2h_0$, precluding
cancellation. With just one step the preceding divisibility
improves to $2h\mid u-v$ by the same base calculation modulo
$2h$.

### An equality case with two different steps

Assume $1-\eta>.1/\ln2$ so shifts of size $O(h_0m^6)$ fit. Choose
two distinct legal steps $h=h_0p$, $k=h_0l$ with $p,l$ in the same
interval $[m^3,1.2m^3]$, available by the prime number theorem
and the bound on excluded primes. Take a common multiple $C$ of
$2h,2k$ such that $C/h,C/k\in[2.2N,3.8N]$, possible by the ratio
bound and $m^3=o(N)$.

In the following table a row with step $s$, sign $w$, reference
offset $a$ and remote offset $c$ contributes
$w(x^s-1)(Bx^{L+C+c}-x^{m+a})$. All have length $L$.

| Step | Weight | $a$ | $c$ | Range |
|---|---:|---:|---:|---|
| $h$ | $+1$ | $jh+k$ | $k$ | $1\le j<l$ |
| $h$ | $-1$ | $jh$ | $0$ | $1\le j<l$ |
| $k$ | $+1$ | $h$ | $h$ | once |
| $k$ | $-1$ | $lh$ | $0$ | once |

Indeed $z=(C+c-a)/s$ is integral and well inside $[2N,4N)$.
Use $i=z\bmod2$, $r=(z+i)/2$, $d=a-is$. These are all legal.
The row with $a=h,s=k$ has $i=0$ by construction and every other
row has $a\ge s$. All shifts are $O(h_0m^6)$.

After removing $x^m$, the signed reference sum equals
$$
 (x^h-1)(x^k-1)\sum_{j=1}^{l-1}x^{jh}
                  +(x^k-1)(x^h-x^{lh})=0.
$$
The remote sum equals $Bl x^{L+C}(x^h-1)(x^k-1)$ at cost
$W=2l$. Swapping the two steps gives the same formula with $p$
in place of $l$ at cost $2p$. Since $q/B$ exceeds $pl$ and the
primes are coprime, write $q/B=\alpha l+\beta p$ with nonnegative
integers $\alpha,\beta$ by choosing $0\le\alpha<p$ in the needed
residue class. Adding the two constructions with those multiplicities
yields
$$
             W=2^L,\qquad P=q x^{L+C}(x^h-1)(x^k-1).
$$
This is a genuine two-step equality case. It cannot arise with one
step by the divisibility condition following (3).
