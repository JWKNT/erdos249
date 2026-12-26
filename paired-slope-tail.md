# Both signs of the complete real tail on reciprocal starts

For [the intact reciprocal construction](paired-reciprocal-two.md)
we bound the signed real remainder from below after all offsets,
slopes and eight signs are combined. The exponential scale of
the reduction in size is sharp.

## 1. Statement

Use the [original scan](paired-disjoint.md#1-the-statistic) at
$X$, with bit length $m$, $h=3H$, $R=(2r-\iota)h$ for any
remote row $r$ and either reference $\iota$. Take $D=G$ or
[the difference of two strict gaps](paired-reciprocal-two.md#2-the-effective-translation)
with a common auxiliary prime. Assume $D>m^2$. Put
$\Delta_a f(n)=f(n+a)-f(n)$. Fix $A\ge1$, $0<\gamma<1$
and $0<\epsilon<1$. For a sufficiently large fixed $C$ put
$$
 d=\lceil C m/\ln m\rceil,\qquad Z=\lceil(A+1)d\rceil,\qquad
 P_0=\prod_{p\le Z}p.
$$
Use $K$ distinct pairs of positive integer slopes $s$ and integer offsets
$0\le b\le Ad$, with nonzero integer weights $w_{s,b}$. Require
$$
 K\le 2^{\epsilon d/12},\qquad
 \sum_b |w_{s,b}|\le 2^{(1-\epsilon)d}\quad\text{at each }s,
 \qquad \sum_b 2^b w_{s,b}\ne0\quad\text{at some }s.              \tag{1}
$$
Use any progression $n=n_0+Bt$, $B>0$, $0\le t<J$, of positive integers
with $J\ge X^\gamma$, $P_0\mid B$, $\operatorname{rad}(B)\mid h$,
and $2.588X\le sn\le2.592X$, $s(D+h+R)=o(X)$ at all slopes.
In particular one may take **any one** residue class modulo $P_0$
in the interval of permitted parameters with enough members.
Set
$$
 F_j(n)=\Delta_D\Delta_h\Delta_R
                       \sum_{s,b}w_{s,b} V(sn+b+j),\qquad
 T(n)=\sum_{j\ge1}2^{-j} F_j(n).
$$
The differences act on $n$. For each sign independently,
$$
 \boxed{\displaystyle
    \pm T(n)\ge X2^{-\epsilon d/2}
       \quad\text{on at least }\frac{J}{m^{8}K^2}
                                  \text{ members}.}             \tag{2}
$$
At the same parameters the inequality holds for **all** truncations
through any end $l\ge d$. In particular if $\ln K=o(d)$,
the fraction is at least $2^{-o(d)}$. Weights may be chosen
separately on each progression.

Since $Z\le m/10$ for large $X$, $P_0\mid h$. The two differences
$\Delta_h\Delta_R$ kill the affine part of the
[proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
slot by slot. Thus the same assertion holds for $\varphi$ in
place of $V$, with the signs interchanged. These are real values
before taking fractional parts.

## 2. The original comparisons and sharpness in order

Telescope the physical jumps $sD,sh,sR$ in steps of $D,h,R$.
If $D=G_2-G_1$, use $\Delta_D f(t)=\Delta_{G_2}f(t)-\Delta_{G_1}f(t+D)$.
These are the [translates of intact comparisons](paired-reciprocal-square.md#4-the-original-signs-and-the-spline)
with physical starts
$$
 sn+b-m-\iota h+\alpha D+\beta h+\nu R,\qquad
                  0\le\alpha,\beta,\nu<s
$$
and the extra shift by $D$ for $G_1$. All lie inside
$[2.58X,2.60X]$ and each uses the original odd pairing.
The quantity $T$ is the combination of omitted tails multiplied
by $2^m$. Under rationality its negative would equal the corresponding
combination of centered integer labels for all large $X$.

For the example in [the two-gap construction](paired-reciprocal-two.md)
take the coefficients $z_{i,\ell}$ before telescoping and spline weighting. We can insist on $D>m^2$
there. In a sorted list of $\ge X^\rho$ distinct gaps retain
every $\lceil 2m^2\rceil$-th and use a smallest retained spacing.
The upper estimate there still holds after decreasing $\rho$ by a
fixed factor. The weights have total mass
$\exp(O(m/(\ln m)^2))$ by the
[product count](paired-reciprocal-block.md#2-a-small-product-set),
the offsets are positive and $O(m/\ln m)$, and a binary moment
is nonzero. There are $\gg m/\ln m$ initial zeros. The interval
$2.588UX\le Mn\le2.592UX$ there may be shrunk to place $sn$ in
the required range for every $s=M/i$, since $U\le i<1.0001U$.
There are still $X^{1-\delta-o(1)}$ or more points per residue
class for a sufficiently small fixed $0<\delta<1-\gamma$ since $M\le X^\delta$
and $P_0=X^{o(1)}$.

Thus these weights attain $|T|\le X2^{-c m/\ln m}$ everywhere
by the geometric bound and the initial zeros. Equation (2) forces
values of both signs of magnitude $\ge X2^{-C' m/\ln m}$ on
fractions $2^{-o(m/\ln m)}$ in every class. The constants in the
two exponents need not agree.

## 3. Collecting a surviving coefficient

Use the negative totient representation of $F_j$. First truncate
at $d$. For each $k=b+j$ and translation
$a\in\{0,D\}+\{0,h\}+\{0,R\}$ write
$$
 l=(s,k),\qquad v=s/l,\qquad u=k/l,\qquad
 x=v(n+a)+u,\qquad
 \varphi(s(n+a)+k)=c_{s,k,a}\varphi(x),
$$
where
$$
 c_{s,k,a}=\varphi(l)\prod_{p\mid(l,x)}\frac p{p-1}
                   \quad\text{is an integer in }[1,l].
$$
Since $l\le Z$, this multiplier is fixed on the progression
and unchanged by adding $h$ or $R$ to $a$.
Group by the full ratio $\theta=a+k/s$. Equal ratios use
the same primitive form $x_\theta=v n+v\theta$ because the
denominator in lowest terms is $v$.

Write the resulting finite expression as
$$
               T_d(n)=\sum_\theta B_\theta\varphi(x_\theta).
$$
It uses at most $L_0=8Kd$ forms. A base ratio $k/s$ at $a=0$
cannot occur at any positive translation since $D,h,R>Z$.
There is a base ratio with
$$
                       \|B_\theta\|>2^{-\epsilon d/4}.           \tag{3}
$$
Indeed apply the [dyadic coefficient estimate](paired-dyadic-slopes.md#1-a-weighted-sum-on-each-ratio)
with $\delta=\epsilon/4$, $c_{s,k}=c_{s,k,0}$ and polynomial
bound $d^2$. The slope logarithms are at most $\ln(3X)$
while $d\ln d\sim C m$. Choosing $C$ sufficiently large makes
the slope term less than half the lower bound in that estimate.
In fact $\gg d/\ln d$ ratios satisfy (3).

Put $H_*=\max_\theta |B_\theta|x_\theta(n_0)/X$.
Since $X/Z\le x_\theta\le4X$ and the ratio of its maximum to its
minimum is at most two, we have
$$
       H_*\ge Z^{-1}2^{-\epsilon d/4},\qquad
                 |T_d|\le 2L_0 H_* X.                            \tag{4}
$$

## 4. A zero mean and a detectable change of mean

For $x=x_\theta$ let $\pi_p(x)$ be the fraction of $t\bmod p$
with $p\mid x$. This is $1/p$ if $p\nmid vB$, otherwise zero or one.
Then $M(x)=\prod_p(1-\pi_p(x)/p)\gg 1/m$. The unit-slope factors
give at least $1/\zeta(2)$. There are $O(m)$ primes dividing
$vB\ll X$, and even multiplying $1-1/j$ for all integers from
two through one more than that count gives the stated bound.

For a prime $q<J/2$ not dividing $vB$, on a prescribed class
$t\equiv z\bmod q$ put $\eta=\mathbf1_{q\mid x}$. We have
$$
 \begin{aligned}
 \mathbb E\varphi(x)&=(\mathbb E x)M(x)+O(x(n_0)m/J),\\
 \mathbb E_z\varphi(x)&=(\mathbb E x)M(x)
           \frac{1-\eta/q}{1-1/q^2}+O(x(n_0)mq/J).              \tag{5}
 \end{aligned}
$$
Expand $\varphi(x)/x$ in $\mu(e)/e$ for $e\mid x$, removing
the $q$ factor first in the second estimate. A squarefree
divisibility condition is empty or one residue modulo the product
of its unit-slope primes. Counting with linear weight $x$ by partial
summation costs $O(x(n_0)q/J)$ in the class or $O(x(n_0)/J)$
overall. Summing to $4X$ costs a factor $O(m)$. To extend the
main terms split $e=e_0e_1$ where $e_0$ uses primes dividing $vB$.
For each $e_0$ the remaining tail before the linear weight is
$O(e_0^{-1}\sum_{e_1>4X/e_0}e_1^{-2})=O(1/X)$.
There are at most $vB\ll X/J$ choices by the progression length.

The main terms of the full means cancel. At fixed $s,k$ and
either choice of the $D$ translation, $M(x)$ is unchanged by
adding $h$ or $R$ to $a$. For $p\mid v$ the constant term
is a unit, and for $p\mid B$ the translation does not change
the input modulo $p$. Also $c_{s,k,a}$ is unchanged and
$\mathbb E x$ is affine in $a$. Thus $\Delta_h\Delta_R$ gives
zero. Applying the error estimate after grouping gives
$$
                      |\mathbb E T_d|\ll L_0H_*Xm/J .            \tag{6}
$$

Fix a maximizing ratio $\theta_*$ from (4). Take $Q=m^2 L_0$.
For $\gg Q/\ln Q$ primes $q\in[Q,2Q]$ all forms have unit
slope and the root of $x_{\theta_*}$ is different from all
other roots modulo $q$. Indeed the product of slopes and nonzero
two-by-two determinants involving that form has logarithm
$O(mL_0)=o(Q)$. In (5) take $z$ to hit this one root.
The full main term is zero, so the class mean consists of
$$
   -\frac{B_{\theta_*}(\mathbb E x_{\theta_*})M(x_{\theta_*})}
                 {q(1-q^{-2})}
      + O(L_0 H_* X m q/J).
$$
The first term has magnitude $\gg H_*X/(mQ)$ and dominates
the error since $Q=X^{o(1)}$ and $J\ge X^\gamma$.

Each class contains $\gg J/Q$ parameters. Each parameter can
occur for at most $O(m/\ln Q)$ of the primes, as they divide
the same positive integer $x_{\theta_*}\le4X$. Summing absolute
values therefore yields
$$
       \mathbb E |T_d|\gg \frac{H_* X}{m^2 Q}.
$$
By (6) each of the positive and negative parts has the same
lower bound up to an absolute factor. By (4), each sign thus
has magnitude $\gg H_*X/(m^2 Q)$ on a proportion
$\gg1/(m^2 Q L_0)>1/(m^{8}K^2)$.

Finally $H_*X/(m^2Q)\gg X2^{-\epsilon d/3}/m^6$ by (1)
and (4). The sum of the absolute values of all the terms after
$d$ is $O(XK2^{-\epsilon d})$ by (1) and $V(x)\le x$.
This gives (2) simultaneously at all the claimed lengths.

The method does not preclude integer values for the whole sum.
It leaves open both the ordinary first harmonic and the question
of smaller tails at specially selected parameters.
