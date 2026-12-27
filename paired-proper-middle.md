# Middle bits of the full proper-divisor sum

One may read any $o(m)$ middle bits of $V$ at a site chosen
using the prime record. Their joint law is asymptotically uniform,
even with an arbitrary affine twist in the argument. One can also
read bits of $V$ and $\varphi$ at the **same** positions, or bits
of $V$ and the argument itself. These are estimates on the whole
consecutive scan and on the unchanged sum over proper divisors.

## 1. Statements

Use the [disjoint construction](paired-disjoint.md#1-the-statistic)
with the original odd pairing and $P=m/10$. Thus
$$
 V(n)=\sum_{\substack{d\mid n,\ 1<d<n\\(n/d,\Pi)=1}}\varphi(d),
 \qquad \Pi=\prod_{p\le P}p,\qquad m=\lfloor\log_2 X\rfloor+1 .
$$
We write $e(x)=\exp(2\pi i x)$.

Use the [original record](paired-odd-resampling.md#1-the-conditional-law)
on an interval of length $\asymp X$, with $H=o(m)$ input bits
and $\exp(o(m))$ cells. Select $n=t+c(\mathcal R)$ and reveal
$v=v_2(\varphi(n))$ after selection. For fixed
$0<\varepsilon<1/2$, writing $\mathcal D=(\mathcal R,v)$, one has
$$
 \mathbb E_{\mathcal D}\sup_{j,h,\theta}
 \left|\mathbb E\left[e(hV(n)/2^j+\theta n)\mid\mathcal D\right]\right|
 =o(1),\quad
 \varepsilon m\le j\le(1-\varepsilon)m,\quad h\text{ odd},\quad
 \theta\in\mathbb R.                                             \tag{1}
$$
In fact **any $o(m)$ distinct bits** at positions $j-1$ (numbered from zero) in this range
of $\lfloor hV(n)+\alpha n+\beta_0\rfloor$ have mean conditional total
variation $o(1)$ from independent fair bits. All positions, the common
odd integer $h$ and the real $\alpha,\beta_0$ may depend on $\mathcal D$.
Taking a growing sublinear block ending at $j-1$ (with $\varepsilon/2$
in the proof) gives mean conditional interval discrepancy $o(1)$ for
the phase in (1).

For the two-variable assertion take any two of
$n,\varphi(n),V(n)$. Select any $o(m)$ positions in each in this
range with no restrictions on overlap between the two lists.
Each number may be multiplied by its own odd integer and translated
by its own integer, all choices depending on $\mathcal D$.
The whole collection of bits has mean conditional total variation
$o(1)$ from independent fair bits. We also allow a different odd
multiplier and real affine twist for **each** of $o(m/\ln m)$
distinct positions of $V$ alone.

## 2. A multilinear estimate

Use [the large prime exposure](paired-odd-linear.md#3-exposing-the-large-primes)
with $\beta=\varepsilon/20$ and $0<\delta<\beta$ fixed. On the retained set
$n=a\prod_{i=1}^k p_i$, with all prime factors above $X^\delta$
occurring once in distinct intervals of lower endpoints $P_i$.
Here $F_P(a)=\prod_{p\le P,\ p\mid a}(1-1/p)$. Write
$U=\prod_i P_i\asymp X/a$, $a\le X^{\varepsilon/4}$,
$P_1,P_2\le X^\beta$, all $P_i\ge X^\delta$, $3\le k\le 2/\delta$.
Insert arbitrary separate weights of modulus at most one on the integers
in $(P_i,2P_i]$, including prime and box cutoffs. By the
[proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
the phase, up to a constant, is
$$
 f=\lambda\prod_i p_i+
 b\left(\prod_i p_i-\prod_i(p_i-1)\right),\qquad
 b=h\varphi(a)/2^j,\qquad
 \lambda=\theta a+h(a F_P(a)-\varphi(a))/2^j .
$$
The reduced denominator $Q$ of $b$ satisfies
$X^{3\varepsilon/4}\ll Q\ll X^{1-\varepsilon}$.

For a multiaffine phase in $s\ge2$ variables with top coefficient
$\xi$, leave an interval of scale $L$ undifferenced and write $R$
for the product of the other scales. Use the full integer intervals for normalization, with weights
zero outside their supports. The absolute weighted mean raised to $2^{s-1}$ is at most
$$
 \ll_\delta X^{-\delta}
 +\frac{X^{o_\delta(1)}}R
    \sum_{1\le r\ll_\delta R}\min(1,(L\|\xi r\|)^{-1}).          \tag{2}
$$
For each other variable apply Cauchy over everything except that
variable, duplicating it and differencing the phase. This removes all
weights on the undifferenced variable. Take absolute values over
the final pairs. The inner linear slope is $\xi$ times the product of
the differences. Zero differences cost $O_\delta(X^{-\delta})$.
Each nonzero product has $X^{o_\delta(1)}$ signed factorizations by
the divisor bound and each difference vector occurs $O_\delta(R)$
times. If $|\xi-A/d|\le d^{-2}$ with $(A,d)=1$, (2) is bounded by
$$
 X^{o_\delta(1)}
 (X^{-\delta}+d^{-1}+L^{-1}+R^{-1}+d/(LR)).                    \tag{3}
$$
Indeed blocks of $\lfloor d/2\rfloor$ consecutive $r$ give spacing
$\ge1/(2d)$ and sum $O(1+(d/L)\ln(2d))$ for $d\ge2$.

Set $\sigma=\delta/10$ and take a reduced Dirichlet approximation
$|\lambda-A/d|\le 1/(dD)$, $1\le d\le D=\lfloor U X^{-\sigma}\rfloor$.
If $d\ge X^\sigma$, use (3) with $L=P_1$, $LR=U$.
Otherwise fix $p_1$. The new top coefficient is
$\lambda p_1+b$, approximated by $Ap_1/d+b$ with reduced denominator
$Q/d\le d'\le Qd$. Use $L=P_2$, $R=\prod_{i\ge3}P_i$.
The lower bound on $d'$ follows because multiplying the rational
approximation by $d$ leaves $db$ modulo one.
Here $d'/(LR)\ll X^{-3\varepsilon/4+\beta+\sigma}$.
In (2) the perturbation of each linear frequency times $L$ is
$O_\delta(U/(dD))\ll_\delta X^\sigma$. Partial summation therefore
allows the rational bound (3) with $d'$ at cost $O_\delta(X^\sigma)$
on the **powered** mean. Both cases save a power of $X$, uniformly
in all twists. This includes exact cancellation of the top coefficient.

## 3. Adaptive record and bits

Apply the [two-group truncation](paired-odd-resampling.md#2-finding-both-primes-after-selection)
to the bounded test **before** any Fourier expansion. For each candidate
$c$ hold the actual $n=t+c,V(n),v$ fixed as arguments and vary the
formal record, including the selector indicator. Sum the pointwise
error majorant on the original scan, charging $O(T e^{-B^3})$ in
total. The good exposure is a restriction on each candidate independent
of the formal record. At fixed $c,a$, boxes and valuations the cell
and $v$ are fixed. Expand the retained alternating coefficients into
individual formal test values. There are $X^{o_\delta(1)}$ terms
including subset choices and input residues. Each term imposes only
congruences on $t$ of combined modulus $X^{o(1)}$. Splitting the
individual primes into residues there still costs $X^{o_\delta(1)}$.
Thus each formal choice of parameters in (1) uses the box bound with
separate weights. A unit rotation chosen on each record gives the
absolute conditional mean. The supremum is attained by periodicity and continuity.

For the bit claim use any bounded test on the requested bits centered
under fair bits. Expand each formal test in Walsh products. There are
$2^{o(m)}$ terms with bounded coefficients and no constant. For one
nonempty product of signs $(-1)^{\mathrm{bit}_{j-1}}$ with indices $j_1<\cdots<j_s=J$, write $j_0=0$,
$d_i=j_i-j_{i-1}$. Its discrete Fourier coefficients modulo $2^J$
are supported on odd frequencies by flipping the highest bit. Their
absolute sum is at most
$$
 \prod_i C(1+d_i)\le [C(1+m/s)]^s=X^{o(1)}.
$$
Indeed write the input in consecutive blocks of lengths $d_i$.
Each block contributes the normalized geometric sum with opposite
signs on its two halves at frequency $l/2^{J-j_{i-1}}$. Sum in the
highest $d_1$ bits of $l$ first, holding all others fixed. The other
factors are independent of these bits and the first has absolute sum
$O(1+d_1)$ by the geometric bound on a translated grid. Indeed on a grid of $K$
points the bound per point is $O(\min(1,1/(K\|x\|)))$, whose sum
is $O(1+\ln K)$ by spacing. Repeat for the remaining blocks.

The floor of the real twist also costs only $O(\ln X)$ per frequency.
For all integers $0\le n\le4X$ put $r_n=\lfloor\alpha n+\beta_0\rfloor$.
A slope $u$ permits these floors iff
$(r_n-r_l-1)/(n-l)<u<(r_n-r_l+1)/(n-l)$ for every $n>l$.
Choose the midpoint of the intersection and intercept
$w=\max_n(r_n-un)$. Both have common denominator $M\ll X^2$.
Then $e(l r_n/2^J)$ is a linear twist times
$e(-l\{un+w\}/2^J)$. This last factor on the $M$-grid has Fourier
absolute sum $O(1+\ln M)$ by the same translated geometric bound.
Every resulting phase has odd numerator on $V$ and a linear twist.
For $o(m/\ln m)$ distinct positions one may even vary $h,\alpha,\beta_0$
separately at each bit. Expand each Walsh sign individually at cost
$O(m^2)$ in Fourier absolute sum including its floor. In every
nonempty product the highest position still gives an odd numerator
at its own denominator, all other contributions being even there.

Finally each box tuple admits $O(X/U)$ cofactors. The number of
box tuples, labels and valuation choices is $X^{o_\delta(1)}$, so
the power saving absorbs all expansions after dividing by $|I|$.
The discarded probability is
$O(1/\ln(\beta/\delta)+\delta/\varepsilon)+o_\delta(1)$.
Take conditional positive excess sets for the centered bit test,
then let $X$ tend to infinity first and $\delta$ decrease to zero.

## 4. Two numbers at the same site

Apply the Walsh expansion to the two bit lists jointly. The absolute
coefficient costs still multiply to $X^{o(1)}$. For every nonconstant
product take the larger of the two Fourier denominator exponents $j$.
At least one of the two numerators is odd, also after the two odd
multiplications. The translations only contribute constant phases.
With the unused numerator set to zero, the phase is, up to a constant,
$$
 \frac{A\prod_i p_i+C\prod_i(p_i-1)}{2^j},\qquad
 A=a h_n+aF_P(a)h_V,\quad C=\varphi(a)(h_\varphi-h_V).
$$
The map from the two used numerators to $(A,C)$ has nonzero integer
determinant of absolute value at most $a^2$. Applying the adjugate,
$$
 r=\min(v_2(A),v_2(C))\le 2\log_2 a\le\varepsilon m/2 ,
$$
where $v_2(0)=\infty$.

Fix $p_1$. The new top coefficient in the numerator is
$(A+C)p_1-C$. After removing $2^r$, its slope is odd or its
constant term is odd with even slope. Thus divisibility of this
quotient by $2^{\lfloor\varepsilon m/8\rfloor}$ excludes at most
one residue class of $p_1$. Since $P_1\le X^{\varepsilon/20}$,
at most one integer in the interval is exceptional, of normalized
cost $O(X^{-\delta})$. Otherwise the reduced denominator is at least
$X^{3\varepsilon/8+o(1)}$ and at most $O(X^{1-\varepsilon})$.
The remaining interval scales have product
$\gg X^{1-3\varepsilon/10}$. Equation (3) saves a fixed power of
$X$, completing the proof by the same summation as in Section 3.

A [finite check](experiments/paired_proper_middle.py) verifies
the coefficient identities with direct proper-divisor enumeration
and the Fourier support assertion by integer cancellation. The
two numbers here belong to a single argument. We have no estimate
of this strength for two distinct translated arguments.
