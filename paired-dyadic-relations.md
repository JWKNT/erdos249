# Excluding reduced poles at two without a bound on polynomial coefficients

Let $f(t)=\varphi(t)/2$ for $t\ge3$, let $E$ denote forward shift
and put $B=K+3$, $T=K^4$. Consider **any** integer row $b$ on
$[B,T]$ with $|b(t)|\le K^6$ and a real polynomial relation
$$
     Q(E)b=U(E)f\quad(B\le t\le T-d),\qquad
     Q\ne0,\quad\deg Q\le d,\quad \deg U\le K+R+d .              \tag{1}
$$
In the ranges below the rational function $U/Q$ has **no pole
at two in reduced form**. There is no height restriction on $Q,U$.
This includes common factors even when both vanish at two.

| Range of $K$ | Allowed $d$ | Additional degree $R$ |
| --- | --- | --- |
| $32$ to $19\,900\,000$ | $1\le d\le K$ | $0$ |
| $32$ to $33\,200\,000$ | $1\le d\le4\lceil\log_2 K\rceil$ | $0$ |
| $32$ to $18\,080\,000$ | $1\le d\le K$ | $0\le R\le K/4$ |
| $32$ to $28\,460\,000$ | $1\le d\le4\lceil\log_2 K\rceil$ | $0\le R\le K/4$ |

One can replace $f$ by $J(E)f$ with any polynomial $J$ of degree
at most $R$ and $J(2)\ne0$ if the corresponding numerator has
degree at most $K+d$. Just absorb $J$ into $U$.
This applies to $J(x)=(x^G-1)(x^h-1)(x^{(2r-i)h}-1)$
when the total degree fits. These are the actual half-totient
differences in the [original comparisons](paired-absolute-tail.md#2-original-labels-and-effective-translations)
with the two signed positions and the odd pairing unchanged.
The relation is required on the stated interval, which may
extend well beyond the starts of a particular scan.

## 1. A general height reduction

Put $A=K+R$. Choose positive integers $\ell,h_0$ and write
$$
  D=d+\ell,\qquad p=A+2D+2,\qquad
  r_0=A+2d+\ell+1,\qquad H=2^{h_0}.
$$
Use $b$ at shifts $0,\ldots,D$ and $-f$ at shifts $0,\ldots,A+D$
on $[B,T-D]$ as the $p$ columns of a matrix. The kernel contains
the $\ell+1$ translates of (1), independent by $Q\ne0$. Its rank
is at most $p-\ell-1=r_0$. Suppose that the entries are bounded by
an integer $F\ge1$, and that
$$
 h_0(\ell+1)>r_0\log_2(3pF),\qquad
                  T-D-d\ge 2B+3(A+D+d).                         \tag{2}
$$
On independent rows there are at most $(3pFH)^{r_0}$ images of the
integer box $[0,H]^p$. Two points have the same image. Their
difference gives a nonzero integral relation $(Q',U')$ with the
enlarged degree bounds and coefficient maximum at most $H$.

Cross multiplication with (1) yields
$(QU'-Q'U)(E)f=0$ through $T-D-d$, starting at $B$.
The [binary rank bound](binary-rank.md) and (2) force the
polynomial identity $QU'=Q'U$. Thus $Q'\ne0$. Under the pole
hypothesis we have $U'\ne0$ and the multiplicity at two in $Q'$
strictly exceeds that in $U'$.

Take $F$ large enough also to bound $b$ on its interval and $f$ and
$z(t)=\sum_{j\ge0}2^{-j-1}f(t+j)$ up through $T+A+1$.
If
$$
                      T-D+1-B>\log_2(pFH),                     \tag{3}
$$
divide out every common $2-x$. Each division preserves integrality
and does not increase coefficient 1-norms, since
$\|(2-x)V\|_1\ge\|V\|_1$. To check the divided equation, its
residual is integral and doubles at each step from $B$ through
$T-D+1$. Its magnitude is at most $pFH$ including the last
position, since both degrees dropped. By (3) it vanishes.
Keep the names $Q',U'$ for the resulting pair.

Now $Q'(2)=0$ and $u=U'(2)$ is a nonzero integer. The
[propagation argument](binary-factor.md#1-from-a-relation-to-a-scalar-approximation)
gives
$$
 \begin{split}
  1\le|u|&\le 2^{A+D}pH,\\
  \|2^{B-2}uS\|_{\mathbb R/\mathbb Z}
    &\le 2^{B-T+D-1} pFH .                                      \tag{4}
 \end{split}
$$
Indeed $(Q'/(2-x))(E)b-U'(E)z$ doubles on the same interval
and has absolute value at most $pFH$ at the last point.
Here $(2-E)z=f$ and $z(B)\equiv2^{B-2}S\bmod1$.

In particular as $K\to\infty$ with $R,d=O(K)$ one can use
$\ell,h_0\asymp\sqrt{K\log K}$ with sufficiently large constants
and $F=K^6$. This gives a multiplier of at most
$K+R+d+O(\sqrt{K\log K})$ bits before the initial binary shift.
The unbounded argument produces the approximation in (4).
The exclusion below needs a separate finite estimate for $S$.

## 2. Finite parameters

Take $F=K^6$ since $z(t)\le(t+1)/2$. Use the
[shift certificate](paired-dyadic-chain.md) at length $N$.
The following rows are in the order of the statement after
the common small range.

| $K$ | $\ell$ | $h_0$ | $N$ | Minimum $h_0(\ell+1)-180r_0$ with the indicated caps |
| --- | ---: | ---: | ---: | ---: |
| $32$ to $84$ | 64 | 1024 | 2000128 | 5720 |
| $85$ to $19900000$ | 110000 | 110000 | 100000128 | 1334309820 |
| $85$ to $33200000$ | 82000 | 82000 | 100000128 | 733285820 |
| $85$ to $18080000$ | 110000 | 110000 | 100000128 | 1503509820 |
| $85$ to $28460000$ | 82000 | 82000 | 100000128 | 305785820 |

In the first row use $d\le K$, $R\le K/4$. In the two logarithmic
rows beginning at 85 use $d\le\min(K,100)$. Throughout $p<2^{27}$ and
$K<2^{25}$, so $3pF<2^{180}$. The last column proves the first
inequality in (2). The other inequality follows already from
$K^4\ge 16K+4\ell+6$ with $d\le K$ and $R\le K/4$.

With $n=N-K-1$ the two remaining comparisons are
$$
 \begin{aligned}
    A+D+h_0+27&\le\lfloor(N-K)/2\rfloor-29,\\
    K^4-K-2-D-h_0-180 &>\lfloor(N-K-1)/2\rfloor+3 .
 \end{aligned}
$$
The first has respective slacks at least $998689$, $30008$,
$35908$, $60008$, $30908$ at the upper endpoints. For the
second use $d\le K$ and the lower endpoints, where already
$32^4=1048576$ and $85^4=52200625$. It also implies (3).
Thus (4) violates the strict separation for this $n$, proving
the table. These ranges give no uniform exclusion for arbitrarily
large $K$.
