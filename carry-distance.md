# Distance from a shifted tail to the totient rows

For $K$ shifts and $N\ge K^4$, the least Euclidean error in predicting the tail $T_{n+K}$ from $\varphi(n+1),\ldots,\varphi(n+K)$ on $B\le n\le N$, $3\le B\le\lceil N/2\rceil$, is
$$
 \asymp N^{3/2}/\sqrt K .
$$
Both bounds have absolute constants. The predictor uses real coefficients independent of $n$. Section 7 gives the implication for the odd-witness problem. The proof uses reduced fractions with squarefree denominators for the lower bound, and a polynomial with controlled values at roots of unity for the upper bound.

## 1. Fourier samples of the residual

Let $a_n=\varphi(n)/2$ for $n\ge3$ and $E$ be forward shift. Write
$e(\alpha)=\exp(2\pi i\alpha)$. Let $K$ tend to infinity, $N\ge K^4$,
$3\le B\le\lceil N/2\rceil$. Suppose a real vector $G$ on $[B,N]$
and a real polynomial $W$ of degree at most $K+1$ satisfy

$$
 (2-E)G=W(E)a\quad\text{on }[B,N-1].
$$

Use Euclidean norms for vectors and for polynomial coefficient lists.
The following bounds hold with absolute constants:

$$
 \|W\|_2\ll K^{3/2} N^{-3/2}\|G\|_2,
 \tag{1}
$$

$$
 \sum_{q\le K^{3/5}}\frac{\mu^2(q)}{q^4}
 \sum_{h\bmod q}^{*}|W(e(h/q))|^2
 \ll N^{-3}\|G\|_2^2 .
 \tag{2}
$$

The star denotes reduced residues, including $h=0$ for $q=1$.

**Proof.** Put $I=[\lceil N/2\rceil,\lfloor 3N/4\rfloor]\cap\mathbb Z$,
$L=|I|$ and

$$
 g_n=\frac{(W(E)a)_n}{n}\quad(n\in I),\qquad
 F(\alpha)=L^{-1}\sum_{n\in I}g_ne(-\alpha n).
$$

For any set $\mathcal A$ of distinct reduced fractions modulo one with
denominators at most $4K$,

$$
 \sum_{\alpha\in\mathcal A}|F(\alpha)|^2
 \ll L^{-1}\sum_{n\in I}|g_n|^2\ll N^{-3}\|G\|_2^2 .
$$

Indeed the normalized exponentials $L^{-1/2}e(\alpha n)$ have unit
norm and off-diagonal inner products $O(K^2/L)$ by the geometric sum,
since the circular separation is at least $(4K)^{-2}$. There are
$O(K^2)$ fractions, so the Gram matrix has absolute row sums
$1+O(K^4/L)$ and bounded operator norm. This gives the first inequality
by applying the adjoint of the matrix of normalized columns. The
second uses $W(E)a=2G-EG$ on $I$.

Uniformly for $\alpha=h/q$ reduced with $q\le4K$, we have

$$
 F(\alpha)=\frac{\beta_q}{2} W(e(\alpha))
      +O\left(\frac{K+q\log N}{N}\|W\|_1\right),\qquad
 \beta_q=\sum_{q\mid d}\frac{\mu(d)}{d^2}
        =\frac{\mu(q)}{q^2}\prod_{p\nmid q}(1-p^{-2}),
$$

where the product runs over primes. For each shift $j$ replace
$\varphi(n+j)/n$ by $\varphi(n+j)/(n+j)$ at cost $O(K/N)$, and
substitute $m=n+j$. The exponential gains the factor $e(j\alpha)$.
Expand $\varphi(m)/m=\sum_{d\mid m}\mu(d)/d$. On $I+j$ the sum of
$e(-\alpha m)$ over multiples of $d$ equals $L/d+O(1)$ when $q\mid d$
and is $O(q)$ otherwise, by a geometric sum. Summing the errors with
weight $1/d$ for $d\le N$, dividing by $L$ and extending the main
sum to infinity proves the formula. In particular
$|\beta_q|\ge 1/(q^2\zeta(2))$ for squarefree $q$.

First use the fractions $h/p$ for $0\le h<p$, with $p$ a prime
between $K+1$ and $2(K+1)$ by Bertrand's postulate. At $h=0$ use
$\beta_1$. Since $p>\deg W$, discrete Parseval gives
$\sum_h|W(e(h/p))|^2=p\|W\|_2^2$. Thus

$$
 K^{-3}\|W\|_2^2
 \ll N^{-3}\|G\|_2^2
    +\frac{K^4(\log N)^2}{N^2}\|W\|_2^2 ,
$$

using $\|W\|_1\le\sqrt{K+2}\|W\|_2$. The second term can be absorbed
uniformly for $N\ge K^4$, proving (1).

Now use all the reduced fractions in (2) with squarefree denominators.
There are $O(K^{6/5})$ of them. The formula for $F$ and the estimate
on the sum of $|F|^2$ bound the left side of (2) by a constant times

$$
 N^{-3}\|G\|_2^2+
 K^{6/5}\frac{K^3(\log N)^2}{N^2}\|W\|_2^2 .
$$

By (1) the second term is
$O(K^{36/5}(\log N)^2/N^2)\,N^{-3}\|G\|_2^2$, which is negligible.
This proves (2).

## 2. The reversed polynomial

Set $T_h=\sum_{j\ge1}2^{-j}\varphi(h+j)$. For arbitrary real numbers
$v_1,\ldots,v_K$ put

$$
 G_n=T_{n+K}-\sum_{j=1}^K v_j a_{n+j},\qquad
 W(x)=2x^{K+1}-(2-x)\sum_{j=1}^K v_j x^j .
$$

The identity $2T_h-T_{h+1}=2a_{h+1}$ gives $(2-E)G=W(E)a$ as required.
Since $W(2)=2^{K+2}$, the polynomial

$$
 P(z)=z^{K+1}W(1/z)
$$

satisfies

$$
 P(1/2)=2,\qquad |P(z)|=|W(z)|\quad(|z|=1),\qquad
 \|P\|_2=\|W\|_2\ll K^{3/2}N^{-3/2}\|G\|_2 .
 \tag{3}
$$

The equality on the circle uses real coefficients. Thus (2) applies
with $P$ in place of $W$ as well.

## 3. Sampling on most short arcs

We need more than one grid for a sharp lower bound. Here is a covering fact for squarefree denominators. Lengths below refer to the circle $\mathbb R/\mathbb Z$ of length one. For
$$
 100\le t\le K^{1/40},\qquad R=\lceil\sqrt K\,t^2\rceil,
$$
one can choose pairwise disjoint open arcs of lengths at most $t^{1/4}/R^2$, covering all but $O(t^{-1/8})$ of the circle, each containing a reduced fraction with squarefree denominator at most $(t+1)R$.

**Proof.** Use the gaps between successive reduced fractions of denominator at most $R$ in $[0,1]$. If $a/q<b/s$ are neighbors then
$$
 bq-as=1,\qquad q+s>R,\qquad b/s-a/q=1/(qs).
$$
For example these facts follow by starting with $0/1,1/1$ and inserting the mediant exactly when the denominator bound reaches $q+s$. For a pair of determinant one, any interior reduced fraction has its numerator-denominator vector a positive integral combination of the two endpoint vectors, so this procedure misses none.

Discard gaps with either denominator below $R t^{-1/8}$. Their total length is $O(t^{-1/8})$. Indeed each endpoint of denominator $q<R t^{-1/8}$ is in at most two gaps, the other denominator is at least $R(1-t^{-1/8})$, and there are at most $2q$ such endpoints per $q$. All remaining gaps have the required length bound.

In each gap the fractions $(la+b)/(lq+s)$ for $1\le l\le\lfloor t\rfloor$ are reduced by the determinant identity. Put $T=\lfloor t\rfloor$. For any prime $p\le\sqrt T$, at most $T/p^2+1$ of their denominators are divisible by $p^2$, since $q,s$ are coprime. Using $\sum_{j\ge2}1/j^2<0.65$, at least $T/5$ choices survive all these primes.

If none is squarefree, the pair $(q,s)$ therefore contributes at least $T/5$ triples $(q,s,l)$ with some $p^2\mid lq+s$, $p>\sqrt T$. Over all $1\le q,s\le R$ and $1\le l\le T$ the number of these triples is at most
$$
 RT\sum_{\sqrt T<p\le\sqrt{(T+1)R}}(R/p^2+1)
 \ll R^2 T\left(T^{-1/2}+\sqrt{T/R}\right).
$$
For fixed $q,s$ there is at most one gap, since the determinant identity fixes $a$ modulo $q$ and $0\le a<q$. Multiplying the resulting bound on the number of failed pairs by $t^{1/4}/R^2$ bounds the additional length discarded by $O(t^{-1/4})$, since $R\ge t^2$. This proves the covering fact.

## 4. Lower bound by integrating the sizes of level sets

Set $D=\sqrt K\,N^{-3/2}\|G\|_2$. It is positive by (1) and (3). We show $D\gg1$ by proving
$$
 \int_0^1 \log^+\big(|P(e(x))|/D\big)\,dx\ll1,\qquad
 \log^+ u=\max(0,\log u)
 \tag{4}
$$
with $\log^+0=0$. By (3) and Cauchy–Schwarz, the ratio in (4) is at most $O(K^{3/2})$. For $y\ge1$ the set where it exceeds $y$ is a union of $O(K)$ arcs. Indeed its boundary is among the zeros of the trigonometric polynomial $|P(e(x))|^2-y^2D^2$, of degree at most $K+1$, with the constant case immediate.

Apply Section 3 with $t=y^{1/100}$ for $100^{100}\le y\le K^2$ and $K$ sufficiently large. The omitted length is $O(t^{-1/8})$. Gaps touching the boundary cost $O(Kt^{1/4}/R^2)$ more. In each remaining gap inside the set the chosen fraction gives $|P|>yD$. Their denominators are at most $(t+1)R\le K^{3/5}$ for large $K$. By (2) the number of these gaps is
$$
 \ll \frac{((t+1)R)^4}{K y^2},
$$
since $N^{-3}\|G\|_2^2=D^2/K$. Consequently the level set has length
$$
 \ll t^{-1/8}+\frac{Kt^{1/4}}{R^2}
       +\frac{t^{1/4}((t+1)R)^4}{R^2 K y^2}
 \ll t^{-1/8}+t^{33/4}/y^2 .
$$
This is integrable against $dy/y$ uniformly in $K$. Below $100^{100}$ use length at most one, and above $K^2$ the set is empty for large $K$. Integrating proves (4).

By the Poisson inequality for the subharmonic function $\log|P/D|$, its value at $1/2$ is bounded above by the Poisson integral of the nonnegative boundary values in (4). The kernel at $1/2$ is at most three. One can apply the ordinary maximum principle to the harmonic extension of $\log^+|P/D|$ minus $\log|P/D|$, removing small disks around the zeros. Hence $\log(2/D)\ll1$ by (3), proving
$$
 \|G\|_2\gg N^{3/2}/\sqrt K .
 \tag{5}
$$

## 5. Building a polynomial with small values on the low denominators

We now construct a real polynomial $P$ of degree at most $K$ with $P(1/2)=2$, bounded by an absolute constant on the circle, and
$$
 \sum_{q\ge1}q^{-4}\sum_{h\bmod q}^{*}|P(e(h/q))|^2\ll 1/K.
 \tag{6}
$$
For this upper bound we may include all denominators. Exact zeros at every small denominator are unnecessary. A different accuracy in each range avoids a logarithmic loss in degree.

For $s=0,1,\ldots$ with $Q_s=2^{-s}\sqrt K\ge1$, let $\mathcal A_s$ be the set of roots $e(h/q)$ for reduced fractions with $Q_s/2<q\le Q_s$. Write $M_s=|\mathcal A_s|\le Q_s^2$. Put
$$
 m_s=\lfloor K 2^{-s-3}\rfloor,\qquad
 R_s=\exp(10(s+1)/m_s),\quad \rho_s=R_s^{-2},\qquad
 f_s(z)=\prod_{\alpha\in\mathcal A_s}
          \frac{1-\bar\alpha z}{1-\rho_s\bar\alpha z}.
$$
For large $K$ we have $m_s\gg\sqrt K$ throughout and $\sum_s 2m_s\le K$. Each factor has modulus $R_s$ on $|z|=R_s$, so $|f_s|\le R_s^{M_s}$ throughout this disk. The product of these bounds is absolute because
$$
 \sum_s M_s\log R_s\ll\sum_{s\ge0}(s+1)2^{-s}\ll1.
$$
Also $|f_s(1/2)|\ge(2-\rho_s)^{-M_s}$ by comparing the denominator with the numerator of each factor. Since $1-\rho_s\le2\log R_s$, the product of these lower bounds is bounded away from zero.

To replace $f_s$ by a polynomial, write $F_m f$ for the Taylor series of $f$ through degree $m-1$ with coefficient $j$ multiplied by $1-j/m$. On any circle of analyticity centered at zero this has maximum modulus at most that of $f$, by convolution with the nonnegative kernel $m^{-1}|\sum_{j=0}^{m-1}e(jx)|^2$ of integral one. Take
$$
 p_s=2F_{2m_s}f_s-F_{m_s}f_s .
$$
Its first $m_s$ coefficients agree with those of $f_s$. Apply the maximum principle to $(f_s-p_s)/z^{m_s}$ on the larger circle to get
$$
 |f_s(z)-p_s(z)|\le4 R_s^{M_s}(|z|/R_s)^{m_s}\qquad (|z|\le1).
$$
In particular $\prod_s p_s$ is bounded on the unit circle by
$\prod_s R_s^{M_s}(1+4e^{-10(s+1)})\ll1$. Its value at $1/2$ is bounded away from zero since there the additional factors $2^{-m_s}$ make the total error $o(1)$ by telescoping the products. Each polynomial is real by conjugate symmetry. Normalize their product to have value $2$ at $1/2$.

At each $\alpha\in\mathcal A_s$ the factor $f_s(\alpha)$ vanishes. Thus the normalized product satisfies $|P(\alpha)|\ll e^{-10(s+1)}$ there. The contribution of this range to (6) is $O(e^{-20(s+1)}Q_s^{-2})$. The remaining $q>\sqrt K$ contribute $O(\sum_{q>\sqrt K}q^{-3})=O(1/K)$, proving (6).

## 6. From the polynomial to an actual predictor

Take $P$ from Section 5 and let $W(x)=x^{K+1}P(1/x)$. Then $W(0)=0$, $W(2)=2^{K+2}$, and
$$
 V(x)=\frac{2x^{K+1}-W(x)}{2-x}
$$
is a real polynomial of degree at most $K$ with zero constant coefficient. Both $W$ and $V$ are bounded on the unit circle, so their coefficient $2$-norms are $O(1)$ by Parseval. Use the coefficients of $V$ for $v_j$ in Section 2.

Here are the details of the mean-square estimate. Write $f(n)=\varphi(n)/n$. For $0\le i,j\le K+1$ we have
$$
 \frac1N\sum_{n=1}^N f(n+i)f(n+j)
 =\sum_{q\ge1}\beta_q^2\sum_{h\bmod q}^{*}e((i-j)h/q)
    +O((\log N)^2/N)
 \tag{7}
$$
with $\beta_q$ as in Section 1. Indeed expand the two divisor sums with indices $d,l\le2N$. The joint divisibility has density $\mathbf1_{(d,l)\mid i-j}/\operatorname{lcm}(d,l)$ with counting error at most one. After weighting by $1/(dl)$ the errors give the stated bound. Extending the main term to infinity costs $O(1/N)$, since
$$
 \sum_{d>2N,\,l\ge1}\frac{(d,l)}{d^2l^2}
 \le\sum_{a\ge1}a^{-3}\sum_{u>2N/a}u^{-2}\sum_{v\ge1}v^{-2}\ll 1/N .
$$
Replace $(d,l)\mathbf1_{(d,l)\mid i-j}$ in the numerator by the sum of $e((i-j)x)$ over all fractions modulo one of denominator dividing $(d,l)$. This is a geometric sum. Grouping the fractions by their reduced denominators gives (7), with absolute convergence by the same estimate.

Multiply by $W_i W_j$ and sum in (7). By (6), $|\beta_q|\le q^{-2}$ and $\|W\|_1^2=O(K)$,
$$
 \frac1N\sum_{n=1}^N |(W(E)f)_n|^2
 \ll \frac1K+\frac{K(\log N)^2}{N}\ll\frac1K .
$$
Now $2(W(E)a)_n=n(W(E)f)_n+\sum_j j W_j f(n+j)$ on the interval of interest. The second term is $O(K^{3/2})$ uniformly. Hence
$$
 \|(W(E)a)_{B\le n<N}\|_2\ll N^{3/2}/\sqrt K .
$$
By the triangle inequality, $2\|G\|_2\le\|(W(E)a)_{B\le n<N}\|_2+\|G\|_2+2|G_N|$, where $|G_N|\ll N\sqrt K$ by $\|V\|_1\ll\sqrt K$. This proves the matching upper bound.

## 7. Consequence for the lattice

With $A_j=(a_{n+j})_{B\le n\le N}$ and $A$ the matrix of the first $K$ future rows, Sections 4 and 6 give
$$
 \boxed{\displaystyle
 \operatorname{dist}_2((T_{n+K})_{B\le n\le N},\operatorname{rowspan}_{\mathbb R}A)
 \asymp N^{3/2}/\sqrt K .}
$$
In particular every real vector $y\in\ker A$ satisfies
$$
 \left|\sum_n y_n T_n\right|
 \ll 2^{-K} N^{3/2}K^{-1/2}\|y\|_2
$$
by telescoping. This gains $\sqrt K$ over estimating the tail coordinate by coordinate, and the factor is sharp for real vectors.

If $S$ is rational, take $q$ its odd denominator part and assume also the endpoints of [the integral carry argument](carry-lattice.md), for example $B=K+3$ for all sufficiently large $K$. Let $L$ be the integer kernel of $A$ and $L'$ its intersection with the kernel of $(qT_n/2)_n$. Equation (4) there now gives
$$
 \frac{\operatorname{covol}(L')}{\operatorname{covol}(L)}
 \asymp q\, 2^{-K} N^{3/2}/\sqrt K .
$$
Thus every $y\in L$ pairing oddly with $(a_n)_n$ would have
$\|y\|_2\gg 2^K\sqrt K/(q N^{3/2})$. A family with little-oh of $2^K\sqrt K/N^{3/2}$ at unbounded depths on these intervals would prove irrationality. The matching real estimates do not decide the cost of the odd integer vector.
