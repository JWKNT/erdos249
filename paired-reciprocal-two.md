# Longer blocks from two strict pairs at one scale

The multiplier in the [prime-square construction](paired-reciprocal-square.md)
can have a small fixed power of $X$ in place of $X^{o(1)}$.
We realize a short translation using two strict pairs at the
same scale. We also give a way of using a full square-root spline
when the square exclusions cover a much shorter interval.

## 1. Statement

Fix $0<\epsilon<1/10$. For every sufficiently large scale $X$
there are two strict pairs with a common admissible auxiliary prime.
Take any one $N\le r<2N$ and either $\iota=0,1$. With the
[original centered labels of length $m$](paired-reciprocal-square.md#1-result),
there is an integer combination $Z_j(n)$ with the following properties.

* The starts are $s n+b+j$ in $[2.58X,2.60X]$ with positive integer
  slopes. Each label uses one of the two strict pairs, always at
  $r,\iota$ and with the original odd pairing. The sum of the
  absolute coefficients is at most $X^\epsilon$.
* For some $d\gg_\epsilon m/\ln m$ and $0\le a=O(m/\ln m)$,
  at least $X^{1/2-\epsilon}$ distinct $n$ satisfy
  $$
             v_2(Z_j(n))=a+2+j\qquad (0\le j\le d).             \tag{1}
  $$
  The entering combinations of both proper divisors and totients
  vanish identically on $1\le j\le d$.
* With $T=2\lfloor\sqrt X/2\rfloor$ and $w_b$ the alternating cubic
  spline from the same construction, some prime $q\in[m^3,2m^3]$
  gives at least $X^{1-\epsilon}$ distinct $x$ satisfying
  $$
     v_2\left(\sum_{b=0}^{4T}w_b Z_j(x+qb)\right)=a+2+j
                                  \qquad (0\le j\le d).         \tag{2}
  $$
  The coefficient bound above is before applying the spline.

The length and the initial valuation can **both** be taken
$\gg_\epsilon m/\ln m$. The result concerns low digits of intact
labels. The argument makes no assertion of separation at the
ordinary first harmonic.

## 2. The effective translation

The [short strict gap count](paired-reciprocal.md#2-geometry-and-short-strict-gaps)
gives at least $X^\rho$ distinct multiples of $12Q_X$ in $(m^3,o(X)]$
for a fixed $\rho>0$, all strict gaps. Two of them $G_1<G_2$ satisfy
$$
           0<D=G_2-G_1\le 2X^{1-\rho}
$$
by taking a smallest spacing. An auxiliary prime $p_*\in[m^3,2m^3]$
can be chosen avoiding all $G_i+e$ for $|e|\le3m$ for both pairs,
by the [same prime count](paired-disjoint.md#2-disjointness-and-exact-cancellation).
This makes $h=3H$ and $R=(2r-\iota)h$ common to both.
With $\Delta_b f(t)=f(t+b)-f(t)$, the identity
$$
              \Delta_D f(t)=\Delta_{G_2}f(t)-\Delta_{G_1}f(t+D)
                                                                    \tag{3}
$$
uses two legal comparisons whenever the two starts are in range.
There is no requirement that $D$ itself be a strict gap.

Choose a sufficiently small fixed $\delta>0$ depending on $\epsilon$
with $\delta<\min(\rho/2,.01,\epsilon/20)$. A further absolute
upper bound on $\delta$ will be imposed in Section 3. Use
$$
         C=\left\lfloor\frac{\delta\ln X}{40\ln m}\right\rfloor .
$$
Apply [the product set and coefficient isolation](paired-reciprocal-square.md#2-an-isolated-coefficient-in-the-past)
with this $C$ and all the same definitions, including doubling $M$.
These algebraic steps are independent of the gap. We have
$$
 \ln M=(20+o(1))C\ln C,\qquad M\le X^\delta,\qquad
 U,\ \max_v v \le \exp(O(C)),\qquad d=\lfloor C/(10K)\rfloor .
$$
In particular $M(D+R+h+10m^3T)=o(X)$ since
$R\le X^{.8+.1/\ln2+o(1)}$. The full interval
$2.588UX\le Mn\le2.592UX$ therefore works for all our shifts.

Define $F_j=\Delta_D\Delta_h\Delta_R A_j$ as in the
[one-pair proof](paired-reciprocal-square.md#4-the-original-signs-and-the-spline)
with $D$ in place of $G$. To form $Z_j$ there replace $\alpha G$
by $\alpha D$ in the argument $t$, and replace each label by
$$
                   R^{G_2}_{r,\iota}(t)-R^{G_1}_{r,\iota}(t+D).
$$
All starts lie in the stated scan by the preceding estimate.
This operation preserves the signs within each label. The coefficient
sum is bounded by $2C^3|I|M^3\le X^\epsilon$. By (3) the same
congruence holds,
$$
       Z_j(n)\equiv -2^{j+1}P(n)\pmod {2^{j+H_1+2}},\qquad
       P(n)=\sum_v c_v\Delta_D\Delta_h\Delta_R\varphi(u_v(n)).
                                                                    \tag{4}
$$
Here $H_1=\lfloor1.4C\rfloor$, $0\le j\le d$ and $a\le1.2C$.
Centering the two labels separately affects the calculation only by
multiples of $2^m$. The exact zeros follow before centering from the
same telescopes on both functions.

## 3. Large moduli and short exclusions

Write $S_*=M/v_*$ for the index realizing $a=v_2(c_{v_*})$.
We need primes $\ell\equiv-1\bmod 4S_*$ in the interval
specified by $n=(\ell^2-1)/S_*$ above. Its upper endpoint $y$
and length $h'$ are both comparable to $\sqrt{X/C}$.
There are at least $X^{1/2-2\delta}$ such primes for sufficiently
small fixed $\delta$ and large $X$.

Indeed apply [Thorner–Zaman, Theorem 1.1 and (1.2)](https://arxiv.org/pdf/2108.10878v2#page=1)
with theorem parameter $1/50$ and modulus $Q=4S_*\le 4X^\delta$.
Their exceptional-zero factor $\lambda$ is $\gg Q^{-1/2}$,
since $1-\beta_1\gg Q^{-1/2}$ if an exceptional zero is present
and $t\asymp y$ throughout the integration interval.
Thus $\lambda h'/\varphi(Q)\gg y Q^{-3/2}\ge y^{32/37+1/50}$.
The denominator in their error exponent is
$\ln Q+o(\ln y)\le 3\delta\ln y$ for all large $X$.
Choose $\delta$ small enough that the resulting relative error
is at most $1/2$. Dividing the main term by $\ln y$ now gives
the promised count.

Choose $q$ avoiding the seven nonempty sums $\sigma D+\tau h+\eta R$
with binary coefficients, using again the prime number theorem.
Put $L=2\lfloor X^{1/2-4\delta}/2\rfloor$. Exclude other squares
at every shift
$$
       b=\sigma D+\tau h+\eta R+q(4\omega T+k),\qquad
       |k|\le 2L,\qquad \sigma,\tau,\eta,\omega\in\{0,1\}.
$$
Only the zero bits and $k=0$ give $b=0$. For every index $v$ and
shift $b$ except $(v_*,0)$ use
[the congruence and determinant bound](paired-reciprocal-square.md#3-one-prime-square).
It still costs $\exp(O(m/\ln m))$ primes per pair since
$v,v_*\le\exp(O(C))$ and $C=O(m/\ln m)$. The total cost is
$L\exp(O(m/\ln m))=o(X^{1/2-2\delta})$.
This proves (1) by (4). More precisely $2^{a+1}$ divides
$P$ everywhere in our interval of shifts and
$$
  P(n+q(4\omega T+k))\equiv
    \begin{cases}
       2^{a+1} & \omega=k=0,\\
       0 & \text{otherwise}
    \end{cases}
                  \pmod {2^{a+2}}\qquad (|k|\le2L).            \tag{5}
$$

## 4. The ends of the spline

Put $P_w(x)=\sum_b w_b P(x+qb)$. The odd weights occur precisely
at the odd indices between $0$ and $4T$. For each odd $1\le s<L$
the two translates of these indices by $s$ and $-s$ coincide
except at the two ends. Modulo $2^{a+2}$ the intersection contributes
zero by the common divisibility of $P$. Hence
$$
  P_w(n-qs)+P_w(n+qs)\equiv
     \sum_{\substack{|k|<s\\2\mid k}}
          \big(P(n+qk)+P(n+q(4T+k))\big)
       \equiv 2^{a+1}\pmod {2^{a+2}} .
$$
Exactly one of the two parameters works in (2) by (4).
All resulting parameters are distinct. Equality across different $n$
would exhibit a second designated square within $2L$ stride steps,
excluded in Section 3. For the same $n$ the signs and $s$ are
determined by the parameter. This gives at least
$X^{1/2-2\delta}L/4\ge X^{1-\epsilon}$ successes.

Finally, starting the progression at $j_0=\lfloor d/2\rfloor$
increases $a$ by $j_0$ and leaves $d-j_0$ shifts, as claimed.
The same end argument also allows $T=2\lfloor\sqrt X/2\rfloor$
in the one-pair construction, taking $L$ equal to its original
shorter length.

Under rationality the [integer tail constraint](paired-reciprocal-square.md#5-size-still-needed)
applies because $12Q_X\mid D$. The unsmoothed bound is still
$X2^{-d+o(d)}$ up to an absolute factor. Both $a$ and $d$
are $o(m)$, so the bound does not contradict the constraint.
