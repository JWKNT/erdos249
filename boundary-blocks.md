# Predicting one linear-length block from its two ends

The predictor leaves **one consecutive interval** unread. For the
many shorter gaps in an earlier test see [jump predictions](jump-predictions.md). The two
exterior windows may be chosen to have power-saving length with
four signed positions, or logarithmic length with logarithmically
many signs. The latter still allows odd current pairing. The test
does not establish failure of the predictions.

Put $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{t\ge1}2^{-t}a_{i+t}$ and
$S=\sum_{i\ge1}\varphi(i)2^{-i}$. Write
$$
 C_l(e)=\sum_{j=0}^{l-1}2^j a_{e-j}=P_e-2^lP_{e-l}
                              =2^l s_{e-l}-s_e .
$$
In particular $C_0(e)=0$. For large positive integers $X$ set
$$
 a=\lfloor2.45X\rfloor,\quad b=\lfloor2.65X\rfloor,\qquad
 D=b-a,\qquad H=\lfloor .8X\rfloor.
$$

## 1. Result

We predict the **integer** $C_D(b)$ from $O(R)$ half-totients
immediately outside $(a,b]$. We do not predict its individual
terms. The output is a rational number. The following conclusions
hold for all the parameter choices below.

* If $S$ is rational then every prediction is correct for all
  sufficiently large $X$.
* If $S$ is irrational then at unbounded integer scales the
  prediction has reduced denominator divisible by $2^{2R}$.
  This detects a failure without reading or evaluating the
  predicted block.
* At any large scale an incorrect prediction gives a balanced
  nonzero vector $y$ of at most $2k$ signs on distinct endpoints
  $e$ in just one of the two windows such that, writing
  $m=1+v_2(\sum_e y_eP_e)$,
  $$
    h<m\le H,\qquad
    \left|\sum_e y_e s_e\right|\le E,\qquad
    E/2^h=o(1).                                                 \tag{1}
  $$
  If the predicted number has even denominator one can take
  $m\le6R$, using only the right window including its padding.
  In the versions with $w=1$ we also have the exact return
  $$
        \sum_e y_e(2a_{e+1}+a_{e+2})=0.                         \tag{2}
  $$
  At $\gg X/\ln X$ choices of $K\in[X,1.03X]$ the positions
  $e-K$ have odd current pairing. They give a midpoint at depth
  $K$ with normalized error at most $E/2^m$. With (2) they return
  at depth $K+2$ with level $m+2$ and identical normalized error.
  Equation (2) alone does not require an interior drop.

Here are three choices of parameters.

1. For **two positions** put $k=1$, $w=0$. Choose $s,t>0$ with
   $s+t<2\ln2$ and $s+t<\xi\ln 2<2\ln 2$. Take
   $$
     R=\lceil X/(\ln X)^s\rceil,\quad h=\lfloor\xi\ln\ln X\rfloor,
                      \qquad E=2^h/(\ln X)^t .
   $$
2. Fix $w\in\{0,1\}$, $\gamma>0$, $\beta\ge0$,
   $\gamma+\beta>1$. For a fixed integer $k>\gamma+\beta+w$ take
   $$
      h=\lceil\gamma\log_2 X\rceil,\quad E=X^{1-\beta},\qquad
      R=\left\lceil C X^{(\gamma+\beta+w)/k}\right\rceil
   $$
   with $C$ a sufficiently large fixed constant. For example
   four signs suffice for $R=O(X^{.51})$, $E=X^{-.01}$ and
   $h=\lceil.01\log_2 X\rceil$. Six signs suffice with (2)
   and $R=O(X^{2.02/3})$ at the same accuracy.
3. With the same $w,\gamma,\beta,h,E$ as in choice 2 take
   $k=\lfloor c\ln X\rfloor$ and $R=\lceil C\ln X\rceil$.
   Here $c>0$ is sufficiently small and
   $C=c\exp((4+\gamma+\beta+w)/c)$. This gives **logarithmic
   sampling**. Section 4 checks the pairing for growing $k$.

## 2. The exterior relations

Use $F=\lceil (3+\beta)\log_2 X\rceil$ in choices 2 and 3 and
$F=\lceil3\log_2 X\rceil$ in choice 1. In all cases $R\ge F+h$
eventually, increasing $C$ through the choice of $c$ if necessary.
Take $R$ consecutive endpoints in each of
$$
 [a-F-R-1,a-F-2],\qquad [b+5R+1,b+6R].
$$
For an endpoint $e$ use the key
$$
 x_e=\left(P_e\bmod 2^h,\quad
     \left\lfloor \frac{4k}{E}\sum_{j=1}^F2^{-j}a_{e+j}\right\rfloor,
          \quad w(2a_{e+1}+a_{e+2})\right).
$$
The first entry uses just the $h$ terms ending at $e$.
All the entries needed here lie outside $(a,b]$. The real sum
differs from $s_e$ by at most $2X2^{-F}=o(E/k)$.

In each window find two different $k$-element subsets with equal
key sums, adding the first coordinate modulo $2^h$. Take the
difference of their indicators, cancelling shared elements.
Any such choice works. The resulting vector $y$ is balanced,
nonzero, and has
$$
 Z_y=\sum_e y_eP_e\equiv0\pmod{2^h},\qquad
 U_y=\sum_e y_es_e,\qquad |U_y|\le E .
$$
Indeed the floor errors cost at most $E/4$ in the difference.
The last coordinate enforces (2) for $w=1$.

For choice 1, the [divisibility estimate](pair-split.md#1-why-a-pair-always-exists)
on either translated interval gives $P_e\equiv0\pmod{2^h}$
for $(1-o(1))R$ endpoints. Its threshold
$2\ln\ln X-O(\sqrt{\ln\ln X\cdot\ln\ln\ln X})-1$
exceeds $h$, and the same rounding errors apply since
$R=X^{1-o(1)}$. The remaining coordinate has $O(X/E)=o(R)$
values on these endpoints. For choices 2 and 3 the number of
possible sums is
$$
 O(2^h(1+k^2X/E)(1+kX)^w)
                   =O(k^{2+w}X^{\gamma+\beta+w}).
$$
This is less than $\binom Rk$ by taking $C$ large in choice 2.
For choice 3 use $\binom Rk\ge(R/k)^k$ and
$k\ln(R/k)\ge(4+\gamma+\beta+w-o(1))\ln X$.

## 3. Recovery from each relation

With $l=\min\operatorname{supp}(y)$ put
$$
 J_y=\sum_e y_e2^{e-l},\quad
 B_y=\sum_e y_e C_{e-l}(e),\quad
 \widehat s_l=B_y/J_y .
$$
The integer $J_y$ is odd with $|J_y|<2^R$. We have both
$$
    J_y(P_l+\widehat s_l)=Z_y,
       \qquad J_y(s_l-\widehat s_l)=U_y.                        \tag{3}
$$
Propagate this estimate of the tail to the respective end of
the omitted block. On the left put
$\widehat s_a=2^{a-l}\widehat s_l-C_{a-l}(a)$, and on the right
put $\widehat s_b=2^{b-l}(\widehat s_l+C_{l-b}(l))$ using
the respective $l$ in each formula. Only entries outside $(a,b]$
are read. Return
$$
                  \widehat C=2^D\widehat s_a-\widehat s_b .
$$

If $S$ is rational with odd denominator part $q$, then
$P_e+s_e=2^{e-1}(S-3/4)$ gives
$qU_y\equiv-qZ_y\equiv0\pmod{2^h}$ for large $X$.
Since $qE=o(2^h)$ this implies $U_y=0$. Both predictions
of the boundary tails, and hence the prediction of $C_D(b)$,
are exact.

Conversely, suppose $2^H\mid Z_y$ for both relations. Use the
ordinary rational valuation $v_2$, with $v_2(0)=+\infty$.
By (3) the left estimate satisfies
$v_2(P_a+\widehat s_a)\ge H$ and the right estimate satisfies
$v_2(P_b+\widehat s_b)\ge H-6R$. Thus
$$
             v_2(\widehat C-C_D(b))\ge H-6R.
$$
The difference has denominator at most $2^{8R}$, by the two
odd $J_y$ and the factor $2^{l-b}$ on the right.
Its absolute value is at most $(2^{D+3R}+1)E$ by (3).
Since $D=.2X+O(1)$ and $R=o(X)$, its numerator has magnitude
less than $2^{H-6R}$, so the prediction is exact. This proves
extraction of (1) from any failure. In fact $\widehat s_a$
has odd denominator, and on the right
$$
              v_2(P_b+\widehat s_b)=v_2(Z_y)-(l-b).
$$
Hence a prediction with even denominator immediately gives
$m\le l-b\le6R$ on the right.

For completeness, let $S$ be irrational. At unbounded integer
scales,
$$
  \|u2^{b+2R}(S-3/4)\|_{\mathbb R/\mathbb Z}
                \ge 1/(256\cdot2^R)\qquad(1\le u<2^R).
$$
This is the [successive-scale determinant](pair-split.md#3-simultaneous-separation-at-unbounded-scales).
Indeed $R$ changes by zero or one eventually, so the multiplier
$2^{b+2R}$ grows by a factor $d\le32$. If the inequalities fail
eventually, nearest integers $v,v'$ and multipliers $u,u'$ at
two consecutive scales satisfy $|dvu'-v'u|<(64+1)/256<1$.
The approximations $v/(u2^{b+2R})$ are eventually identical
and tend to $S-3/4$, a contradiction.

At each of these scales take any right relation. The integer
$u=|\sum_e y_e2^{e-b-5R-1}|$ lies in $[1,2^R)$ by domination
of its largest power. If $2^{3R}\mid Z_y$, then the identity
for $P_e+s_e$ gives
$$
  \|u2^{b+2R}(S-3/4)\|_{\mathbb R/\mathbb Z}
             \le E2^{-3R}<1/(256\cdot2^R),
$$
a contradiction. Since $l-b\ge5R+1$, this proves the claimed
large power of two in the reduced denominator of $\widehat C$.

## 4. Odd current pairing

The positions $e-K$ stay legal throughout for
$K\in[X,1.03X]$, and truncation at depth $K$ preserves the
residues needed in (1) and (2). Select one endpoint $e_*$ in
the support and require $p=e_*-K$ to be prime $3\bmod4$.
There are $\gg X/\ln X$ choices. Require all other positions
to have even half-totient, as in the
[two-position argument](pair-split.md#4-obtaining-the-odd-pairing).

For bounded $k$ that argument applies directly. For growing $k$
the positions with odd half-totient have the form $p'^j$ or
$2p'^j$ for an odd prime $p'\equiv3\bmod4$, apart from the
bounded exception $4$. Since $p$ is odd and each shift $d$
is fixed when counting $p$, only one of these two forms can
occur at $p+d$. Prime powers of exponent $j\ge2$ cost
$O(k\sqrt X\ln X)$ in total. For $j=1$ the usual two-linear-form
upper-bound sieve as in the [translated-prime bound](halfway.md#2-two-positions-within-42k-of-the-target)
gives
$$
 O\left(\frac{X}{(\ln X)^2}f(|d|)\right),\qquad
 f(n)=\prod_{p\mid n,\ p>2}(1+1/(p-2)).
$$
For odd $d$ apply the sieve to $p',2p'-d$. The odd local
factors are the same. The implied constant is absolute.

For $u\ge3$,
$$
 \frac1R\sum_{n\le R} f(n)^u
 \le \prod_{p>2}\left(1+\frac{f(p)^u-1}{p}\right)
 \le (C_1\ln(2u))^u
$$
with an absolute $C_1$. The first estimate follows by expanding
over squarefree divisors. Up to $2u$ bound the factors by
$f(p)^u$ and use Mertens' theorem. Above $2u$ the log of the
product is $O(\sum_{p>2u}u/p^2)=O(1)$. There are at most two
shifts per absolute value. Hölder's inequality with
$u=\max(3,\lceil\ln(R/k)\rceil)$ bounds the sum of their
$f(|d|)$ by $O(k\ln(2u))$. For the stated $C/c$ this gives
a total prime exclusion of
$O_{\gamma,\beta}(c\ln(1/c)X/\ln X)$, small enough for fixed
$c$ sufficiently small. This proves the pairing claim.
