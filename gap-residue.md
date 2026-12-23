# Exact interpolation with one short gap and a prescribed binary residue

Let $S=\sum_{n\ge1}\varphi(n)2^{-n}$. We return to **individual**
cancellations in the odd-pairing problem. On the columns
$I=[K+3,K^4]$ set $a_n=\varphi(n)/2$ and
$$
 F_j(y)=\sum_{n\in I} y_n a_{n+j},\qquad
 R_g(y)=\sum_{j=0}^g 2^{g-j} F_j(y) .
$$
Use one gap of $\ell$ consecutive rows, from $u$ to
$g=u+\ell-1$. For an integer $r$ let $H(r)$ be the least peak
coefficient $\|y\|_\infty$ of an integer vector satisfying
$$
 \begin{aligned}
 F_0(y)&=1,\qquad F_j(y)=0\quad(1\le j<u\ \text{or}\ g<j\le K),\\
 R_g(y)&\equiv r\pmod{2^{g+1}} .
 \end{aligned}
 \tag{1}
$$
We assume $1\le u\le g<K$. Full integer span ensures existence
for large $K$, as one may also assign $F_g$ arbitrarily.
Write $H_0=H(0)$ and $H_*=H(2^g)$.

The two targets differ in a single bit. By the
[gap obstruction](parity.md#3-why-this-stops-short-of-irrationality)
rationality would force the zero residue for every sufficiently
small solution. The second target requires the binary weighted
sum on the free rows to vanish modulo $2^{g+1}$. This is the
residue needed to get a contradiction from the exact value $F_0=1$.

## 1. Main consequences

All logarithms without subscripts are natural. Let
$\ell=\lceil(\log K)^2\rceil$ and take any $1\le u\le K/\log^2 K$,
possibly changing with $K$. Then
$$
 H_0\le\exp(O(K/\log K)),\qquad
 H_*\le 2^K K^{O(1)} .
 \tag{2}
$$
For the second target there is a dichotomy:
$$
 \begin{array}{ll}
 S\ \text{rational}:& H_*\ge 2^K K^{-O(1)}
       \quad\text{for all sufficiently large }K,\\
 S\ \text{irrational}:& H_*\le\exp(O(K/\log K))
       \quad\text{for infinitely many }K.
 \end{array}
 \tag{3}
$$
If $S$ is irrational with finite irrationality exponent, the second
bound holds for **all** sufficiently large $K$. In particular one
can take $u=1$, or move the same gap past $K/\log^2 K-O(1)$ exact
rows. For any fixed $0<c<\log 2$, one can also use gaps of length
$O_c(\log K)$ and obtain $H_0\le e^{cK}$ at all large depths and
$H_*\le e^{cK}$ at unbounded depths under irrationality.

Thus the gap argument allows an exact first pairing of one, and
describes the price of the additional bit at the exponential scale.
It does not prove the favorable alternative in (3).

## 2. Quantitative statement and the binary factor

There is a sufficiently large absolute constant $C$ for which the
following works. Write $N=K^4$, $B=K+3$, and take real $L$ with
$$
 C\sqrt K\log K\le L\le 2K,\qquad
 1\le u\le L/(4\log K),\qquad
 \ell\ge b:=\lceil C K\log K/L\rceil,\qquad g<K .
 \tag{4}
$$
Then $H_0\le 4K^3 e^L$. Moreover **all** targets $r$ divisible by
$2^b$ have $H(r)\le4K^3 e^L$, unless there is a positive integer
$D$ with
$$
 D\le 2^K \exp(-L+O(K\log K/L)),\qquad
 \|2^{K+1} D S\|\le
 2^{B-N}\exp(-L+O(K\log K/L)).
 \tag{5}
$$
The notation $\|\cdot\|$ denotes distance to the nearest integer.
For the target $2^g$ we have $g\ge b$.

Here is the key distinction. If a Fourier frequency is almost integral
on every column, its polynomial $P$ has a short rational relation
$QP\approx U$ with integer polynomials. On the free rows $P$ has
geometric coefficients forced by the residue character. A high-order
character forces **exactly** $Q(2)=0$, exposing the obstruction
in (5). When $Q(2)=0$, the character is consistent with the zero
residue and cannot obstruct that target. We give details including
the uniformity for $L=o(K)$.

## 3. The relation at variable precision

Let $E$ be forward shift. Suppose $\deg P\le K$,
$\|P\|_\infty\le1/2$ in coefficient norm and
$$
 \|P(E)a-z\|_{\ell^\infty(I)}\le e^{-L},\qquad z\in\mathbb Z^I .
$$
Then there are $Q,U\in\mathbb Z[x]$, with $Q$ primitive and
$\gcd(Q,U)=1$ over $\mathbb Q[x]$, such that with $d=\deg Q$,
$$
 \begin{aligned}
 d&\ll K\log K/L,\qquad M(Q)\ll K\log K,\qquad
 \|Q\|_1\le 2^d M(Q),\qquad \deg U\le K+d,\\
 Q(E)z&=U(E)a\qquad(B\le n\le N-d),\\
 \|QP-U\|_\infty&\le K^{O(1)}2^d e^{-L}.
 \end{aligned}
 \tag{6}
$$
Here $M$ denotes Mahler measure. We adapt the
[dual structure argument](dual_structure.md) with explicit
parameters to keep the constants independent of $L$.

Take $h=\lceil1000 K\log K/L\rceil$. Choosing $C$ sufficiently
large gives $h\le K$ and $h\log(3K)\le L/100$ for large $K$.
By the pigeonhole step of
[Section 4 of that argument](dual_structure.md) there are integral
$q\ne0,V$ with $\deg q\le h$, $\deg V\le K+h$,
$$
 \|q\|_1\le(h+1)\left\lceil K^{9(K+h+1)/(h+1)}\right\rceil
       \le e^{L/20},\qquad
 \|qP-V\|_\infty\le K^{-9}.
$$
Integrality gives $q(E)z=V(E)a$ through $N-h$ because the
discrepancy is bounded by $e^{-19L/20}+(K+h+1)K^{-9}(N+K+h)<1$.
By [coefficient recovery on the long interval](dual_structure.md#3-recovering-real-coefficients-on-a-long-interval)
the coefficient error is now $\le e^{-9L/10}$. Divide out the
common polynomial and integer content from $q,V$ to write
$q=vQ$, $V=vU$. Division costs at most $(K+h+1)^h$ on coefficient
norms: each linear factor costs at most $K+h+1$ after extracting
its Mahler measure, and $M(v)\ge1$. Consequently
$\|QP-U\|_\infty\le e^{-4L/5}$ and $\|Q\|_1\le e^{L/10}$.
All coefficients of $U$ above degree $K+d$ must vanish since they
are integers of magnitude less than one.
The discrepancy $Q(E)z-U(E)a$ is again integral and less than one
in magnitude on the required interval, hence zero. Primitivity of
$Q$ follows by reducing this identity modulo any prime dividing
the content of $Q$ and using [full rank](interpolation.md#5-linear-support-and-uniform-cost)
of the $K+d+1$ shifts there.

For clarity, the counting step of
[Section 5 of the dual argument](dual_structure.md#5-counting-multiples-of-the-reduced-denominator)
applies with $J=\lceil K\log K\rceil$, $n=K+J+1$,
$H=\lfloor e^L/(4(J+1))\rfloor$ and $l=J+1-d$.
Its torus volume bound and determinant bound for multiplication by
$Q$ give
$$
 (H+1)^{J+1}(C_1 n)^{-n}
 \le \binom{J+1}{l}^{1/2}
       \left(\frac{2(H+\|Q\|_1)}{M(Q)}\right)^l .
$$
Indeed the rows used there end before $32(n+h)+h+J<N$ and
$(J+1)H e^{-L}\le1/4$. Since $\|Q\|_1=o(H)$, this gives
$l\log M(Q)\le n\log n+O(n)$, yielding $M(Q)\ll K\log K$
as $n/l=1+O(1/\log K)$. Expanding the linear factors of $Q$ gives
$\|Q\|_1\le2^dM(Q)$. A final application of coefficient recovery
to $(QP-U)(E)a=Q(E)(P(E)a-z)$ proves (6).

## 4. Separating the prescribed early values from the residue

Take real $\alpha_j\in[-1/2,1/2]$ at the exact rows in (1) and
$t\in\{0,\ldots,2^{g+1}-1\}$. Form the frequency polynomial
$$
 P(x)\equiv\sum_{j<u\ {\rm or}\ g<j\le K}\alpha_j x^j
       +t\sum_{j=0}^{g} 2^{-j-1}x^j
       \pmod{\mathbb Z[x]},
$$
choosing representatives of magnitude at most $1/2$. Suppose
$\max_{n\in I}\|(P(E)a)_n\|\le e^{-L}$, and take (6).
Set $A(x)=\sum_{0\le j<u}\alpha_j x^j$ and
$\delta=K^{O(1)}2^d e^{-L}$ as in (6).
At coefficients through $g$, $QP$ agrees modulo integers with
$$
 QA+tQ/(2-x)
 \tag{7}
$$
expanded at zero. For $u+d\le j\le g$ the coefficient of $QA$
vanishes and the other coefficient is $tQ(2)/2^{j+1}$. All these
numbers are within $\delta$ of an integer. The first one is
integral since $2^{u+d+1}\delta<1/2$ by (4) and (6). Each subsequent
number is half the previous one, so is also integral, by $\delta<1/2$.
Therefore
$$
 2^{g+1}\mid tQ(2).
 \tag{8}
$$

If $Q(2)\ne0$ then
$$
 |Q(2)|\le 3^d M(Q)<2^b
$$
by (6) and the choice of $C$ in (4). Hence $t$ is divisible by
$2^{g+1-b}$ and $t r/2^{g+1}$ is integral for each requested
$r$. In fact all coefficients of $tQ/(2-x)$ through $g$ are
integral. At indices $j\ge d$ use (8). At $j<d$ use
$2^d\mid t$, which follows from
$g+1-\log_2 |Q(2)|\ge d$ by taking $C$ sufficiently large.
If $Q(2)=0$, the quotient $Q/(2-x)$ is already an integer
polynomial, and $t r/2^{g+1}$ is certainly integral for $r=0$.

In both cases all coefficients of $QA$ lie within $\delta$ of
integers, since $\deg QA\le u+d-1$. Write $V_0$ for the resulting
integer polynomial. We claim $Q\mid V_0$ in $\mathbb Z[x]$.
Otherwise remove the greatest common polynomial divisor, obtaining
coprime $Q_1,V_1$ with $\deg Q_1=r_1>0$ and
$$
 \|Q_1 A-V_1\|_\infty\le(3K)^d\delta\le e^{-3L/4}
$$
by the division bound in Section 3. At the roots of $Q_1$ use
this last polynomial to bound $V_1$. Taking the product gives
$$
 1\le|\operatorname{Res}(Q_1,V_1)|
 \le M(Q_1)^{u+d}\big((u+d+1)e^{-3L/4}\big)^{r_1}<1 .
$$
Here the leading coefficient in the resultant is bounded using
$\deg V_1\le u+d$, and $M(Q_1)\le M(Q)\ll K\log K$.
In the last inequality use $u\log K\le L/4$ and
$d\log(3K)\le L/100$. This proves the claim by primitivity.
Dividing $QA-V_0$ by $Q$ now puts each coefficient of $A$ within
$e^{-3L/4}$ of an integer.

We conclude that the target character obeys
$$
 \left\|\alpha_0+\frac{tr}{2^{g+1}}\right\|\le e^{-3L/4}
 \tag{9}
$$
for $r=0$ unconditionally, and for all requested $r$ when
$Q(2)\ne0$.

If $Q(2)=0$, write $Q=(2-x)J$. The integer $U(2)$ is nonzero
since $U$ and $Q$ are coprime. Apply
[the binary factor estimate](binary-factor.md#1-from-a-relation-to-a-scalar-approximation)
with $D=|U(2)|$. In detail,
$D\le2^{K+d+1}\delta$ by evaluating $U-QP$. Put
$z'_n=\sum_{j\ge0}2^{-j-1}a_{n+j}$, so $(2-E)z'=a$ and
$z'_n\equiv2^{n-2}S\bmod1$. The difference
$w=J(E)z-U(E)z'$ doubles at every step through $N-d+1$.
It has magnitude at most
$$
 \|J\|_1 e^{-L}+(K+d+1)(N+K+2)\delta
$$
there, by writing it as $J(E)(z-P(E)a)+(QP-U)(E)z'$.
Since $\|J\|_1\le\|Q\|_1$ and
$\|2^{K+1}DS\|\le |w_B|$, doubling backwards gives (5).
Thus in the absence of (5) we have (9) for every requested target.

## 5. A finite distribution giving the exact vector

Set $R=\lceil e^L\rceil$ and $m=K^3$. For each $n\in I$ take
$y_n$ to be the sum of $m$ independent differences of two independent
uniform integers from $\{0,\ldots,R-1\}$, with independent choices
at different $n$. These have peak at most $mR$.
Use normalized Lebesgue measure over the $\alpha_j$ and uniform
measure over $t$ from Section 4. Fourier orthogonality gives the
probability of (1) as the integral of
$$
 \cos\left(2\pi\left(\alpha_0+\frac{tr}{2^{g+1}}\right)\right)
 \prod_{n\in I}
 \left|R^{-1}\sum_{v=0}^{R-1}
       e^{2\pi i v(P(E)a)_n}\right|^{2m}.
 \tag{10}
$$
If any frequency has distance to the nearest integer greater than
$e^{-L}$, its geometric sum has normalized modulus at most
$1/(2 R e^{-L})\le1/2$, so the absolute contribution from all
such frequencies is at most $2^{-2m}$. Elsewhere (9), when
available, makes the integrand nonnegative.

For a positive lower bound take $t=0$ and
$|\alpha_j|\le K^{-20}/R$ for every exact row. Each column phase
has magnitude $O(K^{-15}/R)$. By the cosine bound the real part
of each geometric sum is at least $1-O(K^{-30})$ after normalization.
There are $O(K^4)$ columns and $2m=2K^3$, so the integrand is
at least $1/2$ here for large $K$. This box has measure at least
$2^{-g-1}(2K^{-20}/R)^{K+1}\ge\exp(-O(K^2))$, which dominates
the outside error. The probability is positive. This proves the
quantitative statement in Section 2.

## 6. Deducing the main consequences

Take $L=A K/\log K$ with a sufficiently large fixed $A$.
Then (4) holds for the choices in Section 1, and the bound for
$H_0$ follows. For an unconditional bound on $H_*$ instead use
$L=K\log 2+A'\log K$ for a sufficiently large absolute $A'$.
The first bound in (5) is then strictly below one, impossible.
This proves (2).

Suppose that for each sufficiently large $K$ there is some
$L=L_K$ in (4) for which (5) holds. The positive denominators
$q_K=2^{K+1}D$ satisfy $q_K\le2^{O(K)}$ and there are integers
$p_K$ with $|q_K S-p_K|\le 2^{-K^4+O(K)}$.
The determinants $p_K q_{K+1}-p_{K+1}q_K$ then vanish eventually,
so $p_K/q_K$ is eventually constant with limit $S$.
Thus irrationality precludes (5) at unbounded depths. If $S$ is
irrational with finite irrationality exponent, even infinitely
many occurrences of (5) are impossible. Indeed these approximation
errors are smaller than every fixed negative power of $q_K$
eventually, and the fractions cannot come from a finite set.
This proves the small-height conclusions for $H_*$. For the
fixed-rate variant in Section 1 use $L=cK/2$ and take, for
example, $\ell=\lceil2C\log K/c\rceil$, $u\le K/\log^2 K$.

Finally let $S$ be rational with odd denominator part $q$.
For sufficiently large $K$, $q z'_n$ is integral for all $n\in I$.
From the individual cancellations in (1),
$$
 \sum_n y_n z'_n
 = 2^{-g-1}R_g(y)+2^{-K-1}\sum_n y_n s_{n+K},
 \qquad s_n=\sum_{j\ge1}2^{-j}a_{n+j}.
$$
With $r=2^g$ the first term times $q$ is a nonintegral
half-integer. The last term times $q$ must therefore have
absolute value at least $1/2$. As $|I|\le K^4$ and
$s_{n+K}\le(N+K+2)/2$, we get $H_*\gg_q 2^K/K^8$.
This completes (3).
