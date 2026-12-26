# Even–odd differences of the actual lists at full length

The [three-prefix theorem](paired-product-actual.md) detects growth
at some short length by testing one entering slot. We can force
growth on the **actual full progression at every large scale**.
The proof uses no estimates on the omitted phases, no avoidance
hypothesis and no extra conditions on the gap. Section 7 explains
why the argument gives the same bound for the omitted phases.

## 1. Statement

Keep the [original odd pair and disjoint lists](paired-disjoint.md#1-the-statistic).
Put $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $N=\lfloor X^{.8}\rfloor$,
and let $I$ be the consecutive interval of $t=3n-3+j$. As in
[the short-prefix argument](paired-product-actual.md#1-statement) use
$$
 3\le K\le 3+\exp(10^{-6}\sqrt B),\qquad D=m^K,\qquad
 b=12\prod_{5\le p\le P}p,\qquad H=bp_*/3 .
$$
Here $K$ is integral and $p_*$ is a prime of $[D,2D]$ dividing none
of the $G+s$ with $|s|\le3m$. In particular $K=3$ gives precisely
the original range. Write $A_t(r)=e(D_L(2r;n,j))$ with
$e(x)=\exp(2\pi i x)$.

**Theorem.** At every sufficiently large scale, for every allowed
gap, every such $K$ and every integer length
$D^{.0041}\le M\le N$, at least a fraction $D^{-.008}$ of the pairs
$(t,p_*)$ satisfy
$$
          \left|\sum_{r=N}^{N+M-1}(-1)^r A_t(r)\right|
                          \ge D^{.0002}.                          \tag{1}
$$
The pairs are sampled uniformly on $I$ times the allowed primes,
and can depend on $M$.
At $K=3$ this gives $m^{.0006}$ for a fraction at least $m^{-.024}$,
including at $M=N$. With growing $K$ the lower bound can exceed
every polynomial in $m$. It remains within the [upper bound under
rationality](paired-product-upper.md).

## 2. An entering slot with more prime factors

Use the [single sequence and entering slot](paired-product-actual.md#2-one-sequence-for-all-the-steps)
with a longer range for $j$ and a separate parameter $k$ for
the number of primes in each test product. Put
$$
 T=\lfloor X^{.83}\rfloor,\qquad k=\lceil6K\sqrt B\rceil,
 \qquad J=\lceil k B\rceil,\qquad Y=X2^{-L}.
$$
Write $p$ for the uniform admissible $p_*$. In the proof $j$ is a
new translation index, independent of $p$, sampled uniformly
on $[0,T)\cap\mathbb Z$. We have $b(T+10ND)=o(X)$ since
$.83+.1/\ln2<1$. For $t\in[2.57X,2.58X]$ take
$$
 \begin{aligned}
 Z(v)&=\sum_{a=1}^L2^{-a}(V(v+G+a)-V(v+a)),\\
 z_j&=e(Z(t+bj)),\qquad z'_j=e(Z(t+1+bj)),\qquad
 a_j=t+bj+L+1,\\
 w(j)&=z'_j\bar z_j^2=e(2^{-L}(V(a_j+G)-V(a_j))).
 \end{aligned}
$$
Extend the unit sequences arbitrarily where necessary. The last
identity follows by dropping one integer term.

By [the correlation calculation](paired-product-actual.md#3-correlation-at-the-entering-slot)
there are $\gg X/k$ such $t$ with a set $\mathcal Q$ of primes
$q\asymp Y$ and unit numbers $\gamma_q$ such that
$$
 \begin{aligned}
 \Phi(j)&=\sum_{\substack{S\subseteq\mathcal Q\\ |S|=k}}
           \prod_{q\in S}\gamma_q(\mathbf1_{q\mid a_j}-1/q),\\
 \psi(j)&=\Phi(j)\mathbf1_{\sum_{q\in\mathcal Q}\mathbf1_{q\mid a_j}\le J}
                     /(1+J)^k,\qquad |\psi(j)|\le1,\\
 |\mathbb E_j\psi(j)w(j)|&\ge \epsilon_0:=D^{-.00002}.           \tag{2}
 \end{aligned}
$$
Here is the selection in detail. On each class of $t\bmod\Pi$,
$F=F_P(a_j)$ is constant. Its average over classes is
$\prod_{p\le P}(1-p^{-2})\ge1/2$, so a positive proportion have
$F\ge1/4$. On each such class, take primes in $[5.145FY,5.155FY]$
after removing divisors of $G$. The prime number theorem gives
$\gg Y/B$ primes since the removal costs $O(m/B)$ and $Y/m\to\infty$.
Split the interval into **$k$ equal pieces** and use the primes in
a piece containing $\gg Y/(kB)$ of them. Take all $t$ in the class
with $2\xi=2tF2^{-L}$ in that piece. This selects an interval of
length $.005X/k$ inside $[2.57X,2.58X]$ before restriction to the
class. Since $k\Pi=o(X)$, summing over classes gives $\gg X/k$ starts.
Choose $\gamma_q$ to make $\gamma_q(e(-\xi/q)-1)$ positive real.
Its value is at least $2\cos(.01/k)$.

In the linked calculation replace the degree throughout by $k$,
independently of $K$. Indeed $k=m^{o(1)}$, $kB^2=o(m)$, and
$1\ge\lambda=\sum_{\mathcal Q}1/q\gg 1/(kB)$, so
$k^2/(Y\lambda)=o(1)$. The change to $T$ still gives
$k(bT+m)/X=o(1)$ and $m^{2k}YB/T=o(1)$, as needed when conditioning
on products of up to $k$ primes. The factorial moment of order $J$
bounds the mean absolute truncation cost before normalization by
$$
          (1+m^2)^k\left(1/J!+m^{2J}/T\right)=D^{-\omega(1)}.
$$
The lower
bound before comparison with $\epsilon_0$ is $(c/(k^3B^2))^k$,
and
$$
  \frac{k\ln(k^3B^2/c)}{K B}\le 18\cdot10^{-6}+o(1).
$$
The increase in degree will handle primes dividing large shifts
at the other end of the progression.


## 3. Comparing two ends of the observed sum

For functions bounded in modulus by one define
$$
 S_R(f,g)(j,p)=\sum_{r=0}^{R-1}(-1)^r f(j+2rp)g(j+(2r+1)p).
$$
At a short even length $2\le R\le D^{.004}$ use the difference
$$
 \begin{aligned}
 B_R(x)(j,p)
 &= S_R(x,\bar x)(j,p)-(-1)^M S_R(x,\bar x)(j+2Mp,p)\\
 &= S_M(x,\bar x)(j,p)- S_M(x,\bar x)(j+2Rp,p).
 \end{aligned}                                                   \tag{3}
$$
This follows by splitting $S_{R+M}$ first at $R$ and then at $M$.
Only $R$ must be even. In particular
$|B_R(x)|\le2R$.

For $|f|\le1$ write $\mathcal C_R(f)$ for the maximum of
$$
 \left|\mathbb E_{j,p}\bar f(j)
       g_1(j+p)g_2(j+2dp)g_3(j+(2d+1)p)\right|
$$
over functions $|g_i|\le1$ and integers
$d\ne0$ with $|d|<R$ or $|d-M|<R$. If $x=z,z'$ or one of their
conjugates and $\|B_R(x)\|_2\le B_0=4D^{.0002}$, then
$$
 |\mathbb E_j x_j\bar f(j)|
  \le 2R\mathcal C_R(f)+B_0\sqrt{1/R+\mathcal C_R(f)}
                                       +D^{-\omega(1)}.           \tag{4}
$$
To see this, expand the mean of $B_R(x)\overline{S_R(f,\bar x)}$.
Translate $j$ by $2sp$ to put $\bar f$ at $j$ in the term indexed
by $r,s$. The first end in (3) gives the diagonal
$R\mathbb E_j x_j\bar f(j)$ and the shifts $d=r-s$ off the diagonal.
The second gives $d=M+r-s$, which never vanishes since $M>R$.
Each interval replacement costs $O(RD/T)$, so the error remains
$D^{-\omega(1)}$ after summing. Expanding the squared norm of
$S_R(f,\bar x)$ gives at most $R+R^2\mathcal C_R(f)+O(R^3D/T)$.
Cauchy–Schwarz now proves (4).

Put
$$
 R_i=2\lceil100 B_0^2/\epsilon_{i-1}^2\rceil,\qquad
 \epsilon_i=\epsilon_{i-1}/(10R_i),\qquad 1\le i\le3 .
$$
Writing $e_i=-\ln\epsilon_i/\ln D$ gives
$e_i=3e_{i-1}+.0004+o(1)$. Thus
$$
 e_3=.00574+o(1),\qquad
 \ln R_3/\ln D=.00396+o(1),\qquad R_i\le D^{.004}.
$$
If the left side of (4) is at least $\epsilon_{i-1}$ and the norm
hypothesis holds at $R_i$, then $\mathcal C_{R_i}(f)\ge\epsilon_i$.
Otherwise the right side is less than $\epsilon_{i-1}/2$ eventually.

Suppose the norm hypothesis holds for both $z$ and $z'$ at all
three lengths. It holds for their conjugates as well. Starting
with (2), use (4) three times, first with $x=z'$ and
$\bar f=\psi\bar z^2$, then with $x=\bar z$ for each remaining
copy of $\bar z$. Each application replaces $x_j$ by a prime
average of three functions on translates, incorporating everything
else into $\bar f$ as a bounded function of $j$. Hence for some
$|g_{ia}|\le1$ and slopes
$(l_{i1},l_{i2},l_{i3})=(1,2d_i,2d_i+1)$ in the range of
$\mathcal C_{R_i}$, we have
$$
 \left|\mathbb E_{j,p_1,p_2,p_3}\psi(j)
             \prod_{i=1}^3\prod_{a=1}^3 g_{ia}(j+l_{ia}p_i)\right|
                \ge D^{-.00574+o(1)}.                            \tag{5}
$$
All three primes are independent. Every slope is nonzero and is
either of magnitude at most $D$ or of the form $2M+e$, $|e|\le D$.

## 4. Seven directions for the translates

The [three-direction estimate](paired-product-actual.md#5-three-applications-of-cauchyschwarz)
for short lengths moves $j$ by products of slopes. At full length
those products can be too large. Instead use these seven integral
directions in the variables $(j,p_1,p_2,p_3)$, with $e_i^*$ the
$i$th coordinate vector of $\mathbb Z^3$,
$$
             (1,-1,-1,-1),\qquad
             (l_{ia},-e_i^*)\quad(1\le i\le3,\ 2\le a\le3).
$$
The first preserves all three arguments $j+p_i$.
Each remaining direction preserves the corresponding $j+l_{ia}p_i$.
Write $L_c$ for the first component of direction $c$, $1\le c\le7$,
and take independent uniform integers $u_{c,0},u_{c,1}$ in $[0,D)$.
Put $h_\omega=\sum_c L_c u_{c,\omega_c}$ for
$\omega\in\{0,1\}^7$. All translations together move $j$ by
$O(ND)=o(T)$ and each $p_i$ by $O(D)$.


Replace $\psi$ in (5) by the normalized $\Phi$ without truncation.
This costs $D^{-\omega(1)}$. Its normalizing multiplier is at most
one, so the unnormalized mean with $\Phi$ satisfies the same lower
bound in (5). Extend $\Phi$ by zero off $[0,T)$. The $128$th power
of the modulus of this last mean is at most
$$
 D^{o(1)}\mathbb E_u\left|\frac1T\sum_{j\in\mathbb Z}
        \prod_{\omega\in\{0,1\}^7}
              \mathfrak c^{|\omega|}\Phi(j+h_\omega)\right|,     \tag{6}
$$
where $\mathfrak c$ denotes conjugation.

Indeed use counting measure divided by $TD^3$, placing each prime
restriction in a weight bounded by $O(\ln D)$ and supported on
$[D,2D]$. In each direction translate the entire sum by a uniform
multiple in $[0,D)$ and average. The factors preserved in that
direction can be pulled outside the new average, even with the
shifts from earlier directions. Discard these bounded factors by
Cauchy–Schwarz over the four original variables and all earlier
shifts. This costs a bounded factor since the translated boxes
have volume $O(TD^3)$, and expanding the square produces the two
independent shifts in that direction. After seven steps, keep
all translated copies of the prime weights until the sum in $j$
has been performed. They are independent of $j$ and their product
is $O((\ln D)^{384})=D^{o(1)}$. Taking absolute values now and
summing over the remaining three coordinates gives (6).

## 5. Bounding the final mean

Expand the $128$ factors of $\Phi$. There are $128k$ positions
for primes, distinct within each vertex. For fixed shifts the
support in $j$ is an interval of length at most $T$. Replace each
product on that interval by its complete mean times the relative
length. Both the period and the number of products are at most
$m^{256k}$, since $q<m^2$. The total rounding error
$O(m^{512k}/T)=D^{-\omega(1)}$ is negligible.

In a complete mean every prime occurring only once gives zero.
Partition the positions by equal primes, at cost at most
$(128k)^{128k}$ choices. The local factor at a prime of multiplicity
$r\ge2$ is bounded by $2^r/q$ in modulus. For any two of its
vertices $\omega,\omega'$ the stronger bound is
$$
     \frac{2^r}{q}\left(\frac1q+
             \mathbf1_{q\mid h_\omega-h_{\omega'}}\right).
$$
Indeed if the shifts differ modulo $q$, the term containing all
indicators vanishes. Every remaining term costs at most $q^{-2}$
by centering.


Use vertex zero and a second occurrence for each prime at that
vertex. Call its prime exceptional when it divides some $L_c$.
Since the product of the seven nonzero slopes has logarithm $O(m)$
and all $q\asymp Y$, the sum of $1/q$ over exceptional primes
is $O(m/(BY))\le\exp(-\sqrt B/5)$ eventually. Use the stronger
local bound on the nonexceptional positions at vertex zero.
For a subset $S$ supplying the divisibility conditions after expanding
the parentheses, their joint probability over $u$ is at most
$$
                       \prod_{q\in S}q^{-1}+O(1/D).
$$
In fact order the fourteen variables and group conditions by the
last variable with a nonzero coefficient. That coefficient is a
unit modulo its prime. Given the earlier variables, the conditions
in each group fix one class modulo the product of its primes.
The conditional probability is at most the reciprocal of the
product plus $1/D$. Multiply these bounds using successive
conditioning, as there are at most fourteen groups.

With $a$ exceptional positions this saves a factor
$O(2^k(m^{-(k-a)}+1/D))$. Sum $1/q$ at the exceptional positions
using the restricted sum above, and at each remaining distinct prime
using $\lambda\le1$. Summing also over the choices of the exceptional
positions, (6) is at most
$$
 D^{o(1)}(128k)^{128k} C^k
 \left((m^{-1}+\exp(-\sqrt B/5))^k+2^k/D\right)
                 \le D^{-1+.000768+o(1)}.
$$
Indeed $k=\lceil6K\sqrt B\rceil$ and
$\ln k\le(10^{-6}+o(1))\sqrt B$, so the first power inside the
parentheses is $\le D^{-1.2+o(1)}$. This contradicts
(5) since $128\cdot .00574<.999232$.

## 6. Counting the full sums

For every $t$ from Section 2 some $x=z,z'$ and some $R=R_i$
have $\mathbb E_{j,p}|B_R(x)|^2>B_0^2$. As $|B_R|\le2R$, a
proportion $\gg D^{.0004-.008}$ have $|B_R|\ge B_0/2$.
By (3) at least one of the two sums of length $M$ has modulus
at least $B_0/4$. This is the modulus in (1) at
$$
        s=t+b(j-2Np+2ap)+c,\qquad a\in\{0,R\},\quad c\in\{0,1\},
$$
by the [translation rule](paired-product-actual.md#2-one-sequence-for-all-the-steps).
All these $s$ lie in $I$. For fixed $j,p$ each output has at most
eight preimages $t$ since $a$ takes at most four values. Summing
over $t$ and allowing all $T$ choices of $j$ proves a fraction
$\gg D^{-.0076}/k\ge D^{-.008}$ as $k=D^{o(1)}$. This proves (1).

## 7. Scope of the argument

Let $Z_\infty(v)$ be the series defining $Z(v)$ with no upper
cutoff. Then
$$
 Z_\infty(v+1)-2Z_\infty(v)=V(v+1)-V(v+G+1)\in\mathbb Z.
$$
Replacing $Z$ by $Z-Z_\infty$ leaves $w(j)$ unchanged. It also
preserves the translation rule, now with
$U_t(r)=e(D_L(2r)-D_\infty(2r))$ in place of $A_t(r)$.
Sections 2–6 therefore give (1) for $U$ as well, possibly on
different pairs $(t,p_*)$. The proof uses no feature that can
distinguish the two discrepancies.

## 8. Finite comparisons on the original odd pair

Take $X=2^{22}$, $m=23$, $L=16$ and the strict pair of centers
$10826222,10822538$ at depth $K_0=4194314$. Thus $G=3684$ and
$g=1228$. Both checks verify the odd pairing and the strict drop and
recovery. Write $s=3n-3+j$ with $4\mid n$ and $0\le j\le11$, and put
$$
 \mathcal A=\left|\sum_{r=N}^{2N-1}(-1)^r A_s(r)\right|,\qquad
 \mathcal U=\left|\sum_{r=N}^{2N-1}(-1)^r U_s(r)\right|.
$$
In each row we use $M=N$. The steps and lengths are finite choices
that fit inside this scan.

| $P$ | $H$ | $N$ | $n$ | $j$ | $\mathcal A$ | $\mathcal U$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2.3 | 628 | 20 | 3580592 | 11 | $\ge8.045$ | $\le3.290$ |
| 2.3 | 628 | 21 | 3579336 | 11 | $\ge8.712$ | $\le2.387$ |
| 7 | 140 | 128 | 3607012 | 1 | $[24.239,24.240)$ | $[.058,.059)$ |
| 7 | 140 | 128 | 3580272 | 3 | $[.979,.980)$ | $[29.584,29.585)$ |

Both methods evaluate $V$ by summing over proper divisors. In $\mathcal U$
replace $D_\infty$ by $D_h$, with $h=48$ or $60$. At every window start
$v$ we have $v+G+h+2<3X$. Since $0\le V(a)\le a$, the tail of a single
list is bounded by $(v+G+h+2)2^{-h}$. This costs at most $6X2^{-h}$
turns per difference and $42NX2^{-h}$ in the modulus of the sum.

### Checking the endpoint formula and the first two rows

Run [the endpoint verifier](experiments/paired_product_actual_full.py)
with `python3 -B experiments/paired_product_actual_full.py`. It tests (3)
coefficient by coefficient on 1,776 choices of $M,R$, the seven
directions and their 128 translated factors on 343 triples of shifts,
and the arithmetic of the leading exponents. For Section 6 take
$t=10817108$, translation index $3$, $b=12$, $p=157,179$,
$N=20,21$, $a=0,2,4,6$ and $c=0,1$. The two values of $c$ take the
offset $j$ from 11 to 0 at the next multiple of four. The script checks
the entering identity using the sieve formula and verifies the conjugation
and $(-1)^N$ term by term using the divisor sums. It certifies
$\mathcal A>1$ on 31 of these 32 tests. The first two rows use $p=157$
and $a=c=0$.

For $0\le x\le1/4$ use
$$
 1-20x^2\le\cos(2\pi x)\le1-16x^2.
$$
The lower bound uses $\pi^2<10$ and the upper uses the chord of
$\sin(\pi x)$ on this interval. Reflection and a half-turn give bounds
everywhere. The largest of 32 lower bounds on projections in equally
spaced directions bounds $\mathcal A$ from below. For the omitted sum
truncated at $h=48$, divide the largest upper projection bound by
$1-20/64^2$, since the nearest direction is within $1/64$ turn.
Add the tail allowance above.

### Certifying the last two rows and counting forced hits

Run [the second verifier](experiments/paired_product_models.py) with
`python3 -B experiments/paired_product_models.py`. It uses the
[finite step and sieve](paired-disjoint.md#6-a-finite-comparison-on-518-disjoint-intervals)
and checks spacing at least 96 through $h=60$. Center the turns in
$[-1/2,1/2)$ and replace $\pi$ by $3.1415926535$, certified within
$10^{-10}$ by Machin's formula and the alternating arctangent series.
Evaluate the degree 19 Taylor polynomial of the exponential, rounding
each component term down to a multiple of $10^{-12}$. Per component
the error is less than
$$
 10^{-10}+42X2^{-60}+(22/7)^{20}/20!+10\cdot10^{-12}<10^{-8}.
$$
For the modulus allow $2N\cdot10^{-8}$ plus $10^{-12}$ for the integer
square root. Both ends of each resulting enclosure give the same floor
in thousandths.

Call $r$ a hit if either start $x_{2r},x_{2r+1}$, with
$x_\ell=n+\ell H$, has a [forbidden output](five-weights.md#1-test-on-the-same-two-positions)
at one of the times $x,x+1,\ldots,x+8$ starting there. Let $F$ count
such $r$ and set $t_x=8^{x-1}(8^g-1)S$. Since $4\mid x,g$,
at every other $r$ each of the two starts $x$ satisfies
$\|t_x\|\le(14/1024)8^{-6}$ by the
[nine-time implication](paired-disjoint.md#4-what-avoidance-requires).
Since $\Pi\mid3H$, the
[affine identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
shows that
$A_s(r)/U_s(r)=e(D_\infty(2r))$ differs from a common rotation $e(\beta)$
by at most $7\cdot2^{j+1}(14/1024)8^{-6}$. At a hit use 2 instead.
The reverse triangle inequality gives
$$
 |\mathcal A-\mathcal U|
 \le 2F+7N\cdot2^{j+1}(14/1024)8^{-6}<2F+.001
$$
for the last two rows. The table gives differences greater than
$24.180$ and $28.604$, respectively. Thus at least **13** and **15**
distinct remote pairs must hit. Direct evaluation finds all 128 pairs
hit in each row. These finite discrepancies go in both directions.
They do not establish separation at unbounded scales.

### All admissible starts for the second step

Run [the census](experiments/paired_product_census.py) with
`python3 -B experiments/paired_product_census.py`. For $P=7$,
$H=140$ and $N=128$, allowing all twelve offsets and requiring room
for the nine readings at every remote start gives $137676$ choices
of $s$. These are enclosures of the means over those choices.

| Cutoff | Mean of $\mathcal A^2$ | Mean of $\mathcal U^2$ |
|---:|---:|---:|
| 16 | $[125.0022,125.0026)$ | $[129.5587,129.5591)$ |
| 22 | $[129.3448,129.3453)$ | $[5.8166,5.8168)$ |
| 23 | $[131.2763,131.2768)$ | $[.7730,.7731)$ |

The census evaluates $V$ by the sieve identity. It splits the first
36 fractional bits of each turn into three blocks of twelve and
multiplies their approximated exponentials in exact fixed-point
arithmetic. By the previous component estimate the complex error
per term is at most
$$
 (1+2\cdot10^{-8})^3-1+7\cdot2^{-36}+42X2^{-60}<7\cdot10^{-8}.
$$
The sum is updated along the step $6H$ using its two endpoints.
At cutoff 16 at least 37,032 starts have $\mathcal A-\mathcal U>4.25$
and at least 39,837 have $\mathcal U-\mathcal A>4.25$. Each forces
three or more hitting pairs since the rotation allowance is below
$1/4$ even at $j=11$. Different choices of $s$ can reuse the same hits.
