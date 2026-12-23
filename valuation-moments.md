# Arbitrary inverse-power bounds for the odd-prime valuations of totient carries

Fix an odd prime $p$, write $\kappa=1/(p-1)$, $L=\ln\ln X$,
$I=(X,2X]\cap\mathbb Z$, and let $X$ be a large integer.
Use exactly the hypotheses of [the odd-prime bound](odd-valuations.md),
including $v_p(0)=+\infty$.
Thus the initial state in $\mathbb Z_p$ is arbitrary, and
$$
 C_n=\lambda_n C_{n-1}-u_n\varphi(n)
$$
with arbitrary $p$-adic units $\lambda_n,u_n$ outside a set of
at most $D X e^{-\kappa L}$ defects in $I$. At a defect the
state is arbitrary. All logarithms are natural and constants
may depend on $p,D$ and a fixed integer $k\ge1$.

**Theorem.** For every fixed $k\ge1$, uniformly in $T\ge1$,
$$
 \frac1X\#\{n\in I:v_p(C_n)>T\}
 \ll_{p,D,k} T^{-k}+L^{-k/2}.
 \tag{1}
$$
In particular any threshold tending to infinity suffices to make
the exceptional proportion tend to zero. The same conclusion
holds after a fixed valuation shift as in [the example with
denominator divisible by $p$](odd-valuations.md).

We prove a short interval estimate separately for each valuation
level. To use this at later stages when the remaining set of starting
points could be very small, we also bound the $k$-th moment of the
number of nearby pairs of low valuations in a short interval.
This is the source of the exponent $k$ in (1).

The short interval argument adapts the Dirichlet polynomial method of
Matomäki and Radziwiłł, following
[Goudout, Sections 2–4, especially Remark (v) after Theorem 12](https://arxiv.org/pdf/1607.08666#page=10).
Our set does not directly satisfy the prime replacement hypothesis
of that theorem. We factor out only primes $\ell\not\equiv0,1\bmod p$,
called **good primes** below. Multiplying by any product of these
primes preserves the exact valuation, even when factors repeat.
Four prime ranges suffice since we need a positive proportion of
the level in a typical interval.

## 1. Counting bounds and the short interval estimate

Put
$$
 v(n)=v_p(\varphi(n)),\qquad
 \delta_j=e^{-\kappa L}\frac{(L/p)^j}{j!},\qquad
 0\le j\le\sqrt L.
$$
For any real interval $J$ of length $X^{1/2}\le |J|\le X^2$
and distinct integer shifts $a_1,\dots,a_r$, $1\le r\le 2k$,
with all arguments positive on $J$, we have
$$
 \begin{aligned}
 \#\{x\in J:v(x+a_i)\le j\ (1\le i\le r)\}
 &\ll |J|\delta_j^r\prod_{i<i'} S(a_i-a_{i'}),\\
 S(d)&=\prod_{\substack{\ell\equiv1\bmod p,\ \ell>2k\\\ell\mid d}}
 (1-2k/\ell)^{-1}\qquad(d\ne0).
 \end{aligned}
 \tag{2}
$$
Here $x$ in the count is integral and $\ell$ denotes a prime.
For every fixed positive integer $m$, expanding the product and
counting multiples gives $\sum_{1\le d\le R}S(d)^m\ll_{k,m}R$,
since $\prod_{\ell>2k}(1+((1-2k/\ell)^{-m}-1)/\ell)$ converges.

To see (2), use the sieve in
[Section 1 of the odd-prime bound](odd-valuations.md#1-simultaneous-bounds-at-all-levels)
with the interval length in place of $X$, ignoring primes $\le2k$
and those dividing $\prod_{i<i'}(a_i-a_{i'})$. At the remaining
primes the $r$ forbidden classes are distinct. The omitted primes
cost at most a constant times the displayed product of $S$'s.
Neither the location of the interval nor the sizes of the shifts
enter the congruence counts. We detail the changes for $r>2$.

* The Selberg sieve calculation there holds with $r$ classes, taking
  the small exponent $\alpha$ there sufficiently small in terms of
  $k$. The error still uses $r^{\omega(l)}\le l$ on squarefree
  products of sieving primes.
* Each recorded product $Q$ has at most $r^{\omega(Q)}$ assignments.
  Their total up to $|J|^{1/8}$ is $O_k(|J|^{1/8}(\ln|J|)^{r-1})$
  by the $r$-fold divisor function. Thus the total errors are
  $o(|J|e^{-r\kappa L})$.
* In the product bound of Section 1.2 there, replacing
  $\ell^{1/\ln y_i}/(\ell-r)$ by $1/\ell$ still costs $O_k(1)$
  in total weight. The loss $2^{ir\kappa}$ over stopping ranges
  is summable against the same factor $\exp(-2^i/(16\alpha))$.
  Thus one obtains $A_j^r$ with the constant in that definition
  sufficiently large in terms of $k$.

For $L'=\ln\ln|J|=L+O(1)$ the generating function there for $A_j$
is majorized coefficientwise by
$$
 e^{-\kappa L'}\exp((L/p)z)
 \exp\left(C_{p,k} z+C_{p,k} Lz^2/(1-z)\right).
$$
Here the primes with $v_p(\ell-1)=1$ have reciprocal sum
$L/p+O_p(1)$ by the [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html)
modulo $p^2$. For the coefficient of degree $j$, each degree $b$
taken from the last exponential contributes at most $(jp/L)^b$
times the corresponding coefficient there, relative to
$[z^j]\exp((L/p)z)$. The last exponential at $jp/L$ is $O_{p,k}(1)$,
since $j^2/L\le1$.
This proves (2).

**Short interval lemma.** For $1\le j\le\sqrt L$ take
$\delta=\delta_j$, $h=\lceil L^{40k}/\delta\rceil$. Uniformly
in $j$, except for $O(X L^{-k})$ integer $x\in I$,
$$
 \#\{x<n\le x+h:v(n)=j\}\gg h\delta .
 \tag{3}
$$

### 1.1. A subset and a long interval lower bound

Take four disjoint ranges $[P_i,P_i^2)$, with
$$
 P_1=L^{15k},\qquad P_2=e^{(\ln L)^2},\qquad
 P_3=e^{L^2},\qquad P_4=e^{(\ln X)^{4/5}}.
$$
Partition each range into cells $[Y,Ye^{1/B})$, starting at
$Y=P_i$ and cutting the last cell short as necessary, where
$B=L^k$. Let $a_n$ be the indicator of $v(n)=j$ and the
following properties.

* In each range $n$ has at least one good prime factor.
* Each cell contains at most one good prime factor of $n$,
  counting multiplicities.

Write $T_0=(\ln X)^{20}$ and $h_2=\lfloor X/T_0^3\rfloor$.
For every real $X\le x\le 2X+1$,
$$
 \sum_{x<n\le x+h_2}a_n\gg h_2\delta .
 \tag{4}
$$
To see this, take $n=m\ell$ with $m\le X^{1/4}$ and
$\ell\equiv2\bmod p$ prime in $(x/m,(x+h_2)/m]$. There are
$\gg_p h_2/(m\ln X)$ choices by the fixed-modulus prime number
theorem with its classical error term. Explicitly
$\pi(y;p,2)=\operatorname{Li}(y)/(p-1)+O_p(y/(\ln y)^{64})$
suffices since $y\asymp X/m\ge X^{3/4}$ and the interval has
relative length $\asymp(\ln X)^{-60}$. They lie above all four
ranges and the representations are unique.

For a small constant $\alpha>0$ construct squarefree $m$ from
primes up to $X^\alpha$, allowing any good primes and exactly
$j$ distinct primes with $v_p(\ell-1)=1$. The sum of $1/m$ before
the size and range conditions is
$$
 \asymp_p (\ln X^\alpha)^{1-\kappa}\frac{(L/p)^j}{j!}
 \tag{5}
$$
for each fixed $\alpha$ and sufficiently large $X$ depending on
$\alpha,p$. Indeed the good primes give their Euler product.
For the other primes take $j$ independent draws weighted by
$1/\ell$, of total weight $W=L/p+O_{p,\alpha}(1)$ per draw.
The probability of a repetition is $O(j^2/W^2)=o(1)$, using
$\sum_\ell \ell^{-2}<\infty$, and $W^j\sim(L/p)^j$.

In the normalized harmonic weights on these $m$, the good primes
are selected independently with probabilities $1/(\ell+1)$. In
each range their reciprocal sum tends to $(1-\kappa)\ln2$, so
having exactly one good prime in each range has probability bounded
below by a positive constant depending only on $p$. All the ranges
lie below $X^\alpha$ for large $X$. Also the unconditional mean
of $\ln m$ is $O_p(\alpha\ln X)$. The good primes give this by
$\sum_{\ell\le y}(\ln\ell)/\ell\ll\ln y$, and the $j$ other draws
contribute $O(j\alpha\ln X/W)$ even after conditioning on no
repetition. Choose $\alpha$ small enough and apply Markov's
inequality. A fixed proportion of (5) meets both $m\le X^{1/4}$
and the range conditions. This proves (4).

## 2. Dirichlet polynomial bounds

We give the estimates used to compare (4) to (3). We use
[Lichtman, *Topics in multiplicative number theory*, Lemmas 3.4.1–3.4.5](https://ora.ox.ac.uk/objects/uuid%3A61089b6c-7a44-4064-a27b-5bcaeca598a4/files/d000000766#page=107)
for the mean value theorem, Halász–Montgomery inequality, sparsity
of large values and a prime sum with Dirichlet characters.
For clarity we state the forms of the inputs. Let
$D(t)=\sum_{n\le N}c_n n^{-it}$ and let $\mathcal W\subset[-V,V]$
be a set of points with mutual distances at least 1. For $V\ge2$,
$$
 \begin{aligned}
 \int_{-V}^V|D(t)|^2dt&\ll(V+N)\sum_n|c_n|^2,\\
 \sum_{t\in\mathcal W}|D(t)|^2
 &\ll(N+|\mathcal W|\sqrt V)\ln(2V)\sum_n|c_n|^2 .
 \end{aligned}
$$
For a prime sum $\sum_{Y\le\ell\le2Y}c_\ell\ell^{-1-it}$
with $|c_\ell|\le1$ and absolute value at least $1/W$ at each
$t\in\mathcal W$, where $Y,W\ge2$, we use
$$
 |\mathcal W|\ll W^2 V^{2(\ln W+\ln\ln V)/\ln Y}.
$$
Finally for fixed $p$, any character $\chi$ modulo $p$,
$\exp((\ln X)^{3/4})\le Y\le Y'\le X$ and $|t|\le X$, we use
$$
 \left|\sum_{Y\le\ell\le Y'}\chi(\ell)\ell^{-1-it}\right|
 \ll_p\frac{\ln X}{1+|t|}+(\ln X)^{-10}.
$$
The same estimate for half-open intervals follows at once by
discarding an endpoint.

Write
$$
 A(t)=\sum_{X\le n\le4X} a_n n^{-1-it}.
$$
Our main estimate, uniformly for $T_0\le U\le X$, is
$$
 \int_{T_0}^U |A(t)|^2\,dt
 \ll B^{-1}\left(\delta^2+\frac{U P_1^2\delta}{X}\right).
 \tag{6}
$$

We first record an elementary mean square bound. If $J\subset[M,2M]$
has length $\ge X^{1/2}$, $2M\le X^2$, and $|b_n|\le\mathbf1_{v(n)=j}$,
then
$$
 \int_{-U}^U\left|\sum_{n\in J} b_n n^{-1-it}\right|^2dt
 \ll\frac{|J|}M\left(\frac{U\delta}M+\delta^2\right).
 \tag{7}
$$
Majorize the integration cutoff by a constant times
$(\sin(t/U)/(t/U))^2$. Its Fourier transform in angular frequency
is $O(U)$ and vanishes outside $[-2/U,2/U]$. Only pairs at
distance $O(M/U)$ enter. Apply (2) to the diagonal and then to
each positive difference, summing $S(d)$. The same reasoning
works with $[M,CM]$ for any fixed $C>1$.

### 2.1. Factoring in a chosen range

For a cell with lower endpoint $Y$ in range $i$, set
$$
 Q_Y(t)=\sum_{\ell\text{ good in this cell}}\ell^{-1-it},
 \qquad
 R_Y(t)=\sum_m\frac{m^{-1-it}}{1+\omega_i(m)} .
$$
Here $\omega_i(m)$ counts good prime factors in range $i$ with
multiplicity. In $R_Y$ use $X/Y\le m\le4X/Y$, $v(m)=j$, no good
factor in this cell, and all the conditions defining $a_m$ except
that the whole range $i$ is allowed to be empty.
For each $i$ separately we have
$$
 A(t)=\sum_{Y\text{ in }i}Q_Y(t)R_Y(t)+E_i(t),\qquad
 \int_{-U}^U |E_i(t)|^2\,dt\ll B^{-1}\left(\delta^2+U\delta/X\right).
 \tag{8}
$$
Indeed the product coefficients sum to at most $a_n$, before
division by $n^{1+it}$. Each admissible decomposition $n=\ell m$
contributes $1/\omega_i(n)$, and all such good factors are admitted
for $Xe^{1/B}\le n\le4X$. The errors are supported in
$[X,Xe^{1/B}]$ and $[4X,4Xe^{1/B}]$. Apply (7) to each.

### 2.2. The first three ranges

Put $\gamma_1=0.15$, $\gamma_2=0.17$, $\gamma_3=0.19$. Call
range $i\le3$ small at $t$ if every cell there satisfies
$|Q_Y(t)|\le Y^{-\gamma_i}$. Partition $[T_0,U]$ by the first
small range, leaving the times with none for Section 2.3. In
each piece use (8) for its own range. The number of cells in
range $i$ is $N_i\ll B\ln P_i$.

On the piece with range 1 small, Cauchy's inequality and (7)
bound the integral of the squared product sum by
$$
 \ll N_1^2 P_1^{-2\gamma_1}
       \left(\delta^2+\frac{U P_1^2\delta}{X}\right).
$$
Here $N_1^2P_1^{-2\gamma_1}\ll L^{-2.5k}(\ln L)^2\ll B^{-1}$.

For the piece with first small range $i=2$ or $3$, fix a cell
$Y$ in that range. Some cell $Z$ in the previous range satisfies
$|Q_Z(t)|>Z^{-\gamma_{i-1}}$. With $r=\lceil\ln Y/\ln Z\rceil$,
we can bound the square of $Q_Y R_Y$ on this subpiece by
$$
 Y^{-2\gamma_i}Z^{2r\gamma_{i-1}}|Q_Z^r R_Y|^2.
 \tag{9}
$$
The coefficients of $Q_Z^r R_Y$ are supported on numbers of
valuation $v(n)=j$, since all the extra primes are good.
They are bounded by $(r+1)!$ in absolute value before division
by $n^{1+it}$. Indeed $m$ in $R_Y$ has at most one good prime
factor from cell $Z$, counting multiplicity, so the $r$ ordered
prime factors can be chosen from at most $r+1$ occurrences. The
support lies in $[X,4XZ e^{r/B}]$ since $Y\le Z^r<YZ$.
Cover this interval by $O(1+\ln Z+r/B)$ consecutive full dyadic
intervals starting at $X$, extending the last if necessary. All
endpoints are $X^{1+o(1)}$. By (7) and Cauchy's inequality,
$$
 \int_{-U}^U|Q_Z(t)^r R_Y(t)|^2dt
 \ll ((r+1)!)^2(1+\ln Z+r/B)^2
       \left(\delta^2+\frac{U\delta}{X}\right).
$$
Cauchy's inequality over the $Y$-cells, followed by summation
over possible $Z$-cells, costs at most $N_i^2N_{i-1}$ times
the maximum bound. Uniformly,
$$
 \ln Z=o(\ln Y),\qquad
 r\ln(r+1)=o(\ln Y),\qquad
 \ln(B N_i N_{i-1})=o(\ln Y).
$$
Indeed $\ln Y$ and $\ln Z$ have respective orders $(\ln L)^2$
and $\ln L$ for $i=2$, and $L^2$ and $(\ln L)^2$ for $i=3$.
Thus (9) saves $Y^{-0.04+o(1)}$ even after all these factors.
This gives the required bound (6) on both pieces.

### 2.3. Times with no small range

Let $\mathcal U$ be the remaining set of times. Every subset
of $\mathcal U$ with mutual separation at least 1 has size
$\le X^{0.4}$ for sufficiently large $X$. For each such time
some cell in range 3 satisfies $|Q_Y(t)|>Y^{-0.19}$. For one
cell, Lichtman's Lemma 3.4.4 with parameters $T=X$, prime scale
$Y$, inverse threshold $Y^{0.19}$, and zero coefficients outside
the good primes of this cell in $[Y,2Y]$, bounds the size by
$$
 \ll Y^{0.38} X^{0.38+2\ln\ln X/\ln Y}=X^{0.38+o(1)}.
$$
Here $\ln Y\ge L^2$ and $N_3=X^{o(1)}$, proving the claim.

Use (8) for range 4. On $[T_0,U]$ its prime sums satisfy
$|Q_Y(t)|\ll_p(\ln X)^{-10}$ by Lichtman's Lemma 3.4.5, applied
with $\theta=3/4$, $K=10$ to characters modulo $p$. The good
indicator on primes is the sum over reduced classes other than
1, expressible by character orthogonality. All endpoints are
between $\exp((\ln X)^{3/4})$ and $X$, and the residual term
$(\ln X)/(1+|t|)$ is at most $(\ln X)^{-19}$.

For each $R_Y$ in this range, partition the time axis into
half-open unit intervals with integer endpoints. In each meeting
$\mathcal U$ choose a point of the intersection where $|R_Y|$
is at least half its supremum over this intersection. The even and odd intervals give two sets with
separation at least 1, each of size at most $X^{0.4}$.
By the Halász–Montgomery inequality, Lichtman's Lemma 3.4.3
with $T=X$ and length $4X/Y$,
$$
 \int_{\mathcal U}|R_Y(t)|^2dt
 \ll \left(X/Y+X^{0.4}\sqrt X\right)(\ln X)\frac{Y}X
 \ll\ln X ,
$$
since $Y=X^{o(1)}$ and the squared coefficients including
$1/m$ sum to $O(Y/X)$. Thus the product sum in (8) contributes
$\ll N_4^2(\ln X)^{-19}\ll B^{-1}\delta^2$ by Cauchy's inequality.
This completes (6).

### 2.4. Passage to short intervals

Use logarithmic intervals and the ordinary Fourier Plancherel
identity. Put $\xi=h/(8X)$, $\eta=(\ln X)^{-60}$, and
$$
 F_\rho(y)=\frac1\rho\sum_{\substack{X\le n\le4X\\
                              y<\ln n\le y+\rho}}\frac{a_n}{n}.
$$
For $\ln X\le y\le\ln(2X+1)$, (4) gives $F_\eta(y)\gg\delta$
since $e^y(e^\eta-1)\ge X\eta\ge h_2$. We claim
$$
 \int_{\mathbb R}|F_\xi(y)-F_\eta(y)|^2dy
 \ll B^{-1}\delta^2 .
 \tag{10}
$$
Indeed the Fourier transform with kernel $e^{-ity}$ is $A(t)$
times the difference of the two multipliers
$(e^{it\rho}-1)/(it\rho)$ for $\rho=\xi,\eta$. The difference is
$O(\min(\eta |t|,1,1/(\xi |t|)))$, since $0<\xi<\eta$. The
contribution up to $|t|=T_0$ is $O(\eta^2 T_0^3)$ by $|A(t)|\ll1$.
Up to $|t|=1/\xi$ use (6) and symmetry, giving
$O(B^{-1}\delta^2)$ since $P_1^2/(h\delta)\le L^{-10k}$.
For the remaining dyadic ranges $U\le|t|\le2U$, $U=2^b/\xi$,
$b\ge0$, use the multiplier square bound $O(2^{-2b})$.
While $2U\le X$, estimate (6) at $2U$ therefore gives a
convergent geometric sum $O(B^{-1}\delta^2)$. For $2U>X$,
the mean value theorem (Lichtman's Lemma 3.4.1) and (2) bound
the integral of $|A|^2$ over this range by $O((U+X)\delta/X)$.
After applying the multiplier bound the sum is $O(\delta/h^2)$.
Together these give (10) since $\delta\ge e^{-\kappa L}$.

For an integer $x\in I$ and $y\in[\ln x,\ln(x+1))$ the short
interval $(e^y,e^{y+\xi}]$ lies in $(x,x+h]$ for large $X$.
Consequently $F_\xi(y)\le (8/h)\sum_{x<n\le x+h} a_n$.
If this last upper bound is below half the uniform lower bound
for $F_\eta$, the whole $y$-interval contributes $\gg\delta^2/X$
to (10). This proves (3).

## 3. Counting close pairs in a short interval

The short interval in (3) might contain clusters of hits.
We need a bound even after restricting to an arbitrary small
proportion of starting points. Let $1\le R\le 1/\delta$ be an
integer with $hR\delta^2\ge1$. For $x\in I$ let $Y(x)$ count
ordered pairs $(a,b)$ with
$$
 1\le a\le h,\qquad 0<|a-b|\le R,\qquad
 v(x+a),v(x+b)\le j .
$$
Then
$$
 \sum_{x\in I}Y(x)^k\ll X(hR\delta^2)^k.
 \tag{11}
$$

Expand the power into $k$ ordered pairs. Identify equal shifts
among the $2k$ entries. Each of the finitely many patterns gives
a graph with $r\le2k$ distinct vertices and $c\le k$ connected
components. Edges join different vertices and every vertex belongs
to an edge, so $r\ge2c$. In each component choose as root one
first endpoint and choose a spanning tree. The root shift has
$h$ choices. Each tree edge can be specified by a signed difference
of absolute value at most $R$. These choices determine all shifts.

The sum of the singular products in (2) over the choices is
$O_k(h^c R^{r-c})$. To verify it, apply Hölder over the
$\binom r2$ factors on the box of root and edge choices, with the
indicator that the vertex shifts are distinct. For two vertices
in the same component, condition on all but one edge on their
tree path. The difference varies in distinct steps of one over
a range of size $O_k(R)$ contained in $[-2kR,2kR]$, so its
$\binom r2$-th moment of $S$ is bounded on averaging, omitting
zero. For two in different components vary one root instead,
using $R\le h$ and differences of absolute value $O_k(h)$.
These estimates bound each Hölder factor using the moment bound
following (2). Other restrictions on the box may be discarded.

By (2) the pattern contributes at most a constant times
$$
 X h^c R^{r-c}\delta^r
 =X(hR\delta^2)^c(R\delta)^{r-2c}
 \le X(hR\delta^2)^k ,
$$
which proves (11).

## 4. Decrease on the surviving set

Let $E_j=\{n\in I:v_p(C_n)>j\}$ and $\beta_j=|E_j|/X$.
Take stages $j=b,2b,3b,\dots$ up to $\sqrt L$, where $b=100k$.
At any such stage let $\beta=\beta_{j-b}$, and use the $h,\delta$
of (3). Besides exceptions to (3) discard $x\in I$ with $x+h>2X$,
with a defect in $(x,x+h]$, or with any $v(n)\le j-b$ there.
By (2) these extra losses are
$$
 \ll h+Xh(e^{-\kappa L}+\delta_{j-b})
 \ll X L^{-10k},
$$
since $\delta_{j-b}/\delta_j\le(jp/L)^b\le (p/\sqrt L)^b$
and $\delta_{j-b}\ge e^{-\kappa L}$.

Suppose $\beta\ge L^{-k/2}$. The total discarded is $o(\beta X)$
uniformly. Let $G$ be the set of remaining $x\in E_{j-b}$. All positions
in $(x,x+h]$ then lie in $E_{j-b}$ by the recurrence. Summing
(3) over these $x$ gives $\gg \beta X h\delta$ occurrences of
$v(n)=j$, counted with multiplicity.

Take $R=\lfloor c_0\beta^{1/k}/\delta\rfloor$ with $c_0>0$
sufficiently small. Uniformly $R\gg\beta^{1/k}/\delta$ since
$\delta=e^{-\kappa L+o(L)}$. Both $R\delta\le1$ and
$hR\delta^2\gg L^{40k-1/2}$ hold. The number of the counted
occurrences within distance $R$ of another position with $v\le j$
is by Hölder and (11) at most
$$
 \sum_{x\in G}Y(x)
 \le |G|^{1-1/k}\left(\sum_{x\in I}Y(x)^k\right)^{1/k}
 \ll \beta^{1-1/k}XhR\delta^2
 \le c_0\beta Xh\delta
$$
up to an implied constant independent of $c_0$. Thus a fixed
positive fraction of occurrences are isolated. Dividing by the
maximum multiplicity $h$ leaves $\gg\beta X\delta$ distinct
$n\in E_{j-b}$ with $v(n)=j$, mutually separated by more than
$R$.

Discard those within $R+1$ of either boundary of $I$, at cost
$o(\beta X\delta)$. Remove also those within distance $R$ of
any defect. This costs at most three positions per defect, a
total of $o(\beta X\delta)$ since $\delta\ge\delta_b
=e^{-\kappa L}(L/p)^b/b!$.

At each remaining $n$ both $C_{n-1}$ and $C_n$ have valuation
above $j-b$, and at least one has valuation at most $j$.
On the latter side all the values retain that valuation out
to distance $\lfloor R/2\rfloor$ from $n$, since every other
increment there is divisible by $p^{j+1}$. This gives disjoint
pieces of $E_{j-b}\setminus E_j$, each of length $\gg R$.
Therefore
$$
 \beta_j\le\beta_{j-b}-c_1\beta_{j-b}^{1+1/k}
 \qquad\text{whenever }\beta_{j-b}\ge L^{-k/2}
$$
for some fixed $c_1>0$. As long as this applies and $\beta_j>0$,
$\beta_j^{-1/k}$ increases by at least $c_1/k$ at each step,
using $(1-z)^{-1/k}\ge1+z/k$ for $0\le z<1$. Below the threshold
the proportions stay below it by monotonicity. Taking all stages
through $\min(T,\sqrt L)$ proves (1), with the trivial bound if
there is no such stage.

## 5. Two translated increments

The same estimate holds if the increment $u_n\varphi(n)$ in the
recurrence is replaced by
$$
 u_n\varphi(n)+u'_n\varphi(n+M),
 \qquad \ln X\le M\le X^A ,
$$
where $A$ is fixed, $M$ integral, and both multipliers are units.
Here constants can also depend on $A$. In particular it applies to
$\sum_{i=1}^M 2^{M-i}\varphi(n+i)$ by taking $\lambda_n=2$,
$u_n=2^M$, $u'_n=-1$.

Use (3) only on the first argument, discarding also windows with
a valuation $\le j-b$ in the second argument by (2). Count as bad
any hit with a low neighbor $v\le j$ in either argument within
distance $R$, allowing distance zero in the second argument.
Then away from defects, an isolated hit has increment of valuation
exactly $j$ and all nearby increments have greater valuation. Section 4
applies once we verify (11) for these enlarged pair counts.

For (11), each vertex now has an offset $a$ and label
$\epsilon\in\{0,1\}$ representing the argument $x+a+\epsilon M$.
Identify equal labeled offsets, with every first endpoint still
having label zero. Since $h+2R=e^{\kappa L+o(L)}=o(\ln X)$, distinct
vertices represent distinct shifts. Root and tree choices use the
offsets alone, allowing a zero difference across labels. There
are only finitely many label patterns. In the Hölder estimate
each shift difference now ranges in an interval possibly translated
by $\pm M$. We need the bound
$$
 \sum_{\substack{d\in J\\d\ne0}} S(d)^m\ll_{p,k,m,A}|J|
 \tag{12}
$$
for fixed $m$ and intervals of length $\gg R$ in
$[-2X^{A+1},2X^{A+1}]$. Here $R$ has the value in Section 4,
so $R=e^{\kappa L+o(L)}$. Truncate the product at $(\ln X)^2$,
at bounded cost by the $O_A(\ln X)$ prime divisors of each
nonzero $d$. Expanding the truncated product and counting multiples
gives main bound $O_{k,m}(|J|)$ as after (2). The errors of one per
modulus cost at most
$\prod_{2k<\ell\le(\ln X)^2}(1-2k/\ell)^{-m}=L^{O_{k,m}(1)}$,
which is $o(R)$. This proves (12) and completes the extension.

## 6. Uniformity and the loss in the odd pairing

Let $z=L/(2000\ln L)$ as in [the modular height formula](modular-height.md),
let $3\le p\le z$ be prime and put $U_p=L/(p-1)$. Then
**uniformly** over these primes, for every fixed positive integer
$k$ the bound in (1) strengthens the earlier estimate to
$$
 \Pr_{X<n\le2X}(v_p(C_n)>T)
 \ll_{D,k} T^{-k}+U_p^{-k/2}\qquad(T\ge1).
 \tag{13}
$$
The allowable number of defects is $D X e^{-U_p}$ as before.
We need only the single increment here. The distinction between
$U_p$ and $L$ matters both in the counting argument and in the
transition between the prime ranges.

### 6.1. Sizes and prime estimates

Use $\delta_j=e^{-U_p}(L/p)^j/j!$ for $0\le j\le\sqrt{U_p}$,
and replace $L$ by $U_p$ in the definitions of $B,h$ and in the
threshold $\beta\ge U_p^{-k/2}$. In particular
$B=U_p^k$, $h=\lceil U_p^{40k}/\delta_j\rceil$.
The parameters $T_0,h_2$ are unchanged. Uniformly,
$U_p\ge 2000\ln L$, $2U_p/3\le L/p\le U_p$ and
$\delta_j=\exp(-U_p+o(U_p))$. In (5) and below we keep
$L/p$ itself in the factorial term.

The [uniform reciprocal prime estimate](modular-height.md#2-uniformity-over-a-growing-set-of-odd-primes)
gives $L/p+O(1)$ for the weight-one sum, with any of the
cutoffs $|J|$, $X$ or $X^\alpha$ of Section 1. The reciprocal
sum over all positive weights is $U_p+O(1)$. Thus in the
coefficient majorant for (2) one can use
$C_k z'+C_k U_p(z')^2/(1-z')$ as the exponent of the last
factor, writing $z'$ for the formal variable. At $z'=jp/L$
this is $O_k(1)$, since $j^2\le U_p$. The sieve constants are
uniform as in the proof of the reciprocal estimate and the
subsequent uniform sieve argument there. The average over
the singular products in Section 3 is bounded even if all
primes above $2k$ are included.

For (4), choose the last prime in any class other than $0,1$
modulo $p$, taking their union. The number available is
$\gg h_2/(m\ln X)$ uniformly by
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
with an error $O(y/(\ln y)^{66})$ per class, since $p\le L$.
The estimate of the harmonic weights in (5) then has absolute
comparison constants for each fixed $\alpha$. The probability
of a repetition in the weighted draws is $O(j^2/U_p^2)=o(1)$,
and replacing their total weight by $L/p$ costs a factor
$1+o(1)$ even after taking the $j$-th power. Their contribution
to the mean of $\ln m$ is $O(j\alpha\ln X/U_p)$. In each of
the ranges below the reciprocal sum over good primes is
$(1-\kappa)\ln 2+o(1)$ uniformly by the reciprocal estimate.
Removing the possible prime $p$ itself costs $o(1)$ because
the lower endpoints tend to infinity. The probability of
exactly one good prime in each range is therefore bounded
below absolutely. Take $\alpha$ sufficiently small as before.

### 6.2. A possible additional prime range

Use the ranges $[P_i,P_i^2)$ with endpoints
$$
 U_p^{15k},\qquad
 \exp((\ln U_p)^2),\qquad
 \exp(L^2),\qquad
 \exp((\ln X)^{4/5}).
$$
When $\ln U_p<(\ln L)^{3/4}$, insert the additional endpoint
$\exp((\ln L)^2)$ between the second and third. The ranges
are always disjoint for sufficiently large $X$. With four
ranges take the original exponents, and with five use
$0.15,0.16,0.17,0.19$ for the four ranges before the last.
The first-range estimate now gives
$O_k(U_p^{-2.5k}(\ln U_p)^2)\ll B^{-1}$.

For any two consecutive ranges before the last, let $Z,Y$
be respective cell endpoints. The estimates needed in (9) are
$$
 \ln Z=o(\ln Y),\qquad \ln\ln Y=o(\ln Z).
$$
Going from the first to second range they follow from
$\ln U_p\to\infty$. Without an insertion, the transition to
$\ln Y\asymp L^2$ has $\ln Z\ge(\ln L)^{3/2}$. With the insertion,
the step to $\ln Y\asymp(\ln L)^2$ has
$$
 (\ln\ln L)^2\le\ln Z\le 2(\ln L)^{3/2},
$$
and then the next step has $\ln Z\asymp(\ln L)^2$.
These bounds imply $r\ln(r+1)=o(\ln Y)$ in (9), and
$\ln(B N_i N_{i-1})=o(\ln Y)$ as well. Every such transition
therefore saves at least $Y^{-0.02+o(1)}$ before absorbing
the factor $B$. All amplified supports still have endpoints
$X^{1+o(1)}$.

For Section 2.3 the last two ranges have not changed. The
sparsity exponent is unchanged. In the final prime sum the
good-prime indicator is
$$
 \chi_0(\ell)-\frac1{p-1}\sum_{\chi\bmod p}\chi(\ell).
$$
The sum of the absolute coefficients is at most two.
[Lichtman's Lemma 3.4.5](https://ora.ox.ac.uk/objects/uuid%3A61089b6c-7a44-4064-a27b-5bcaeca598a4/files/d000000766#page=107)
is uniform for modulus $\le\ln X$, so it gives exactly the
saving used there. Since $B\le L^k$ and $\delta_j\ge e^{-L/2}$,
all the remaining logarithmic savings apply. In Section 2.4
the ratio $P_1^2/(h\delta_j)$ is at most $U_p^{-10k}$, and (3)
has exceptional proportion $O_k(U_p^{-k})$.

Finally $\delta_{j-b}/\delta_j\le (3/(2\sqrt{U_p}))^b$ for
$b=100k$ and $b\le j\le\sqrt{U_p}$. The extra discards in
Section 4 cost $O_{k,D}(X U_p^{-10k})$. The moment bound,
choice of $R$, disjoint intervals and iteration there now
work with $U_p$ in place of $L$, proving (13).

### 6.3. An additive estimate for the minimum width

Take the notation and sampling of
[the height theorem](modular-height.md), in particular $H\ge\ln X$.
For each $p\mid M$ use (13) with $k=6$ in
[the interval sampling argument](modular-height.md#3-sampling-at-prime-starts).
The argument uses the proportion of bad positions with an arbitrary
trajectory in each interval. Its reset count is $O(X/\ln X)$
and hence admissible. Cauchy–Schwarz takes a square root, yielding
$$
 \Pr(v_p(V_0(P,d))>T)\ll T^{-3}+U_p^{-3/2}.
$$
This is uniform for $T\ge1$ and $3\le p\le z$.
Summing to $e_p\le U_p$ gives $\mathbb E\min(e_p,v_p(V_0))\ll1$.
Consequently, by the [prime number theorem](https://dlmf.nist.gov/27.12),
$$
 \mathbb E\ln\gcd(M,V_0)\ll\sum_{p\le z}\ln p\ll L/\ln L.
 \tag{14}
$$
On event (3) of the height theorem, the difference between the
width of the binary digits of $M$ and the shortest width with
odd pairing and height one modulo $M$ is at most
$1+\log_2\gcd(M,V_0)$. This event has probability tending to one,
so the **conditional mean** of the width excess is
$O(L/\ln L)$. The common binary vector can thus lose only about
one part in $(\ln L)^2$ of its width on average on this event.
This comparison still concerns congruences modulo $M$.
