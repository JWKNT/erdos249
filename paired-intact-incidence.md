# The leading Fourier exponent at a rank of the intact lists

At every pair of consecutive starts, one of the two intact
lists attains at least the leading exponent of the true
omission, up to any fixed fractional loss, at **some** rank
in a range of powers. We keep the original odd pairing,
the individual first harmonics and the full row interval.
There is a stronger statement for individual coefficient
magnitudes involving several ranks at once.

The proof uses rational frequencies with denominators formed
from many primes. The omission detects almost all of them. We represent
these tests by sums of frequencies of the actual lists.
When we hold one summand fixed and repeatedly sample the
others, the denominators must share many prime factors. This
forces dependence among the summands and gives the lower bound.

## 1. Statements

Use [Wiener §1](paired-intact-wiener.md#1-statement-and-intact-consequences)
at any legal gap $G$ and step $h$ with the original starts and
$N$ rows. Thus
$$
 \begin{gathered}
    m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad T=\sqrt B,
    \quad N=\lfloor X^{.8}\rfloor,\quad N\le b<2N,\\
    j=\left\lfloor\log_2(X/(m\exp(uT)))\right\rfloor,\quad
    Y=X2^{-j},\quad e(y)=\exp(2\pi\mathrm i y),\\
    D_j(x)=\sum_{l=1}^j 2^{-l}\Delta_h\Delta_G V(x+l),
    \quad a_j(t,b)=e(D_j(t+2hb)),\\
    w_J(t,b)=e(D_j(t+2hb)-D_{j+J}(t+2hb)).
 \end{gathered}
$$
Here $u>0$ is fixed and $V$ is the proper-divisor sum.
At $u=1/4$ we have $j=L$. The actual lists at the two
original references are constant rotations of $a_j$.

For a list $g$ write $c_1(g)\ge\cdots\ge c_N(g)$ for the
magnitudes of $\widehat g(s)=\mathbb E_b g(b)e(-sb/N)$
in decreasing order, and use
[Energy §1](paired-intact-wiener-energy.md#1-estimates)
$$
 E_r(g)=\sum_{l>r} c_l(g)^2,\qquad
 R_r(g)=\sum_l \min(l,r)c_l(g)^2 .
$$
Take either of the two factorizations
$$
\begin{array}{c|c|c}
 d&w&(g_1,\ldots,g_d)\\ \hline
 3&w_1(t,\cdot)^2&
       (a_j(t,\cdot),a_j(t,\cdot),\overline{a_j(t+1,\cdot)})\\
 2&w_J(t,\cdot)&(a_j(t,\cdot),\overline{a_{j+J}(t,\cdot)}).
\end{array}
$$
In the first case both starts are in the scan. In the second
$J$ is any positive integer. In both cases $w=\prod_i g_i$
by Wiener §1, using integrality in the first case.
Conjugation preserves all three statistics.

Fix $V_0>0$. For any integer rank $n$ in the following range set
$$
 \exp(m e^{-V_0T})\le n\le N^{1/2},\qquad
 v=T^{-1}\ln(m/\ln n),\qquad q=(u+v)/T,\qquad Q=q\ln n .
$$
For context, [Quantiles (1), §§5,7](paired-intact-wiener-quantiles.md)
give $\tfrac12\ln R_r(w)=q\ln r+o(Q)$, and similarly
$\ln(r c_r(w))=q\ln r+o(Q)$, on $n^\alpha\le r\le n$
for any fixed $0<\alpha<1$. Indeed changing the rank in this
range changes $q$ by $O_\alpha(1/B)$.

**Theorem.** At every legal trial, uniformly in these ranges,
for $0<\delta<1$ we have
$$
 \boxed{\displaystyle
     \max_{1\le i\le d,\ 1\le r\le n}
       \left(\tfrac12\ln R_r(g_i)-(1-\delta)q\ln r\right)
                 \ge(\delta/d-o(1))Q.}                         \tag{1}
$$
In particular some actual list has an integer rank
$n^{\delta/(2d)}\le r\le n$ satisfying
$\tfrac12\ln R_r(g_i)\ge(1-\delta)q\ln r$ at large scales.
If the maximizing rank is smaller, take the ceiling of the
lower endpoint by monotonicity.

**Individual coefficients.** Write $L_i(r)=\ln(r c_r(g_i))$
with $\ln0=-\infty$. Either some $\tfrac12\ln R_n(g_i)>2Q$,
or there are $d$ ranks $1\le r_i\le n$ with
$$
 \boxed{\displaystyle
   \sum_i\ln r_i\ge\ln n-20Q-o(Q),\qquad
   \sum_i L_i(r_i)\ge q\sum_i\ln r_i-o(Q).}                    \tag{2}
$$
In the second inequality one can replace $L_i(r_i)$ at
$r_i\ge2$ by $\tfrac12\ln(s_i E_{s_i}(g_i))$,
$s_i=\lfloor r_i/2\rfloor$, since
$s_i E_{s_i}\ge r_i^2 c_{r_i}^2/6$. Terms with $r_i=1$
can be replaced by zero.

Thus sufficiently small upper bounds on the other ranks
would force a large individual coefficient at a high rank.
More precisely, if for some fixed $0<\eta<1$ and all
$i$, $1\le r\le n$,
$$
            \tfrac12\ln R_r(g_i)\le q\ln r+\eta Q,
$$
then for at least one $i$ and one
$r\ge n^{1/d-o(1)}$ we have
$$
       L_i(r)\ge q\ln r-((d-1)\eta+o(1))Q.
$$
Indeed $L_i(r)\le\tfrac12\ln(2R_r(g_i))$ and one uses the
largest rank in (2). Neither (1) nor (2) proves a departure
from the original omission prediction.

## 2. Smoothed targets

Let $K=\ln n/B$ and choose
$$
    k=\left\lfloor\frac{\ln n-20Q}{B+(2u+v)T}\right\rfloor,
      \qquad Y_0=Y B^{10}.
$$
Thus $k=(1+O(1/T))K$, uniformly.
Use model primes $p\in(Y_0,2Y_0]$ with $p\nmid 2h$ and
the four offsets $0,h,G,G+h$ at least $B^4$ apart in
circular distance modulo $p$. There are $\mathcal L\asymp Y_0/B$
available, by the prime count and the exclusion estimate in
[Constant §2](paired-intact-wiener-constant.md#2-the-prime-weights).
In particular
$$
      \ln(\mathcal L/k)=(u+v)T+O(\ln B),\quad
      \ln\binom{\mathcal L}k=Q+o(Q),\quad
      k\ln Y_0=k(B+uT)+o(Q).
$$
Indeed $\ln k=B-vT-\ln B+o(1)$ and $k\ln B=o(Q)$.

We spell out the input from Quantiles and
[Profile §1](paired-intact-wiener-profile.md#1-a-signed-functional-on-a-large-prime).
Use the slot interval and power of $w$ from the table.
For the four columns and up to $3m$ slots of this interval,
$c_\alpha^0$ denotes the signed radian coefficient of the
Euler factor in Profile, at the first row. The label
$\alpha$ has one hit residue $r_{\alpha,p}$ modulo each
available prime. Define
$$
     F_p(a)=\left|\sum_\alpha c_\alpha^0 e(-a r_{\alpha,p}/p)\right|.
$$
With the column norm $A$ of Profile we have
$$
     A\gg Y/B,\qquad p^{-1}\sum_{a=1}^{p-1}F_p(a)\gg A,
                      \qquad \max_a F_p(a)\ll A\ln B.
$$
Use all nonzero characters with $F_p(a)\ge A/T$. By these
bounds they number at least $p B^{-O(1)}$ at each prime.
For each product $D$ of $k$ distinct available primes take all
fractions with these local characters, i.e. sums of their
$a_p/p$ modulo one. Each has reduced denominator $D$.
The resulting collection $\mathcal T$ satisfies
$$
    \ln|\mathcal T|=\ln\binom{\mathcal L}k+k\ln Y_0+o(Q)
          =\ln n-20Q+o(Q).
$$
Each denominator contributes at most $\exp(k\ln Y_0+O(k))$
fractions. All products are at most
$n\exp(-20Q+o(Q))\le\sqrt N\exp(-19Q)$.
Thus distinct targets have mutual spacing greater than $10m^2/N$.

Use the smoothed tests
$$
 T_f(\xi)=\mathbb E_b \psi(b-N)f(b)e(-\xi b)
$$
of [Energy §§3–4](paired-intact-wiener-energy.md#3-many-separated-tests-after-smoothing).
The weight $\psi$ there is in $[0,1]$, has total variation at
most two and mean $1/2+o(1)$. We use
$$
       |T_1(\xi)|\le (C/m)^m\quad (\|\xi\|>m^2/N),
            \qquad
       \sum_{\xi\in\mathcal T}|T_f(\xi)|^2\ll\|f\|_2^2
$$
with the normalized row norm and circular distance.
For each $\xi\in\mathcal T$ the corresponding smoothed model
coefficient of $w$ has modulus
$$
   \exp(o(K))\prod_{p\mid D}\frac{F_p(a_p)}{p^2}
                 \ge\exp(-k\ln Y_0-o(Q))
$$
by Quantiles (2), since each $F_p(a_p)/p\ge B^{-O(1)}$.
As in Quantiles §7 this estimate holds also below fixed
powers of $N$, since only $k\le K$ primes are selected.
The total absolute error in replacing the model values by
$T_w(\xi)$ is at most
$N^{-1+o(1)}\sum_D D\le N^{-1/2+o(1)}$ by Wiener (4) with
the smoothing cutoff as in Energy §3.

## 3. Restricting the ranks and constructing a law

There is nothing to prove if any $\tfrac12\ln R_n(g_i)>2Q$,
so assume otherwise. Replace each factor by its top $n$
Fourier terms $g_i'$, breaking ties arbitrarily. Then
$$
   \|g_i'\|_\infty\le \|g_i'\|_A\le\sqrt{1+\ln n}\exp(2Q),
   \qquad \|g_i-g_i'\|_2\le n^{-1/2}\exp(2Q).
$$
Here the Wiener norm is the Fourier coefficient sum, bounded
by Cauchy with weights $1/l$ on ranks $l\le n$. Telescoping
the product costs at most $n^{-1/2}\exp(6Q+o(Q))$ in row
$L^2$ norm. Thus by the separated test estimate in §2 and
Cauchy, the error summed in absolute value over all targets
is $o(1)$.

In the test of $\prod_i g_i'$ at $\xi$, expand in tuples
of grid indices $x_1,\ldots,x_d$. We may restrict to
$$
          \left\|\sum_i x_i/N-\xi\right\|\le m^2/N.           \tag{3}
$$
The total error costs at most
$|\mathcal T|(C/m)^m\exp(6Q+o(Q))=o(1)$ by §2.
As $|\mathcal T|\exp(-k\ln Y_0-o(Q))=\exp(Q-o(Q))$,
we have for all but $o(1)$ proportion of $\mathcal T$
$$
        \sum_{(3)}\prod_i|\widehat g_i'(x_i)|
                            \ge\exp(-k\ln Y_0-o(Q)).
$$

For each $i$ group ranks in dyadic intervals
$[r_i,2r_i)\cap[1,n]$. There are $\exp(o(Q))$ choices of
the tuple of intervals. For each target passing the last
bound take a tuple carrying the largest sum, retaining the
same bound with an adjusted $o(Q)$. By averaging there is a
**single** tuple of rank intervals for which a collection
$\mathcal T'$ of $|\mathcal T|\exp(-o(Q))$ targets satisfies
$$
 U_\xi:=\sum_{\substack{(3)\\\text{these rank intervals}}}
        \prod_i|\widehat g_i'(x_i)|\ge\exp(-k\ln Y_0-o(Q)).
$$
Fix these intervals. In particular $\prod_i r_i\ge|\mathcal T'|$
since each tuple of grid indices determines its target
uniquely by (3). This proves the first part of (2).

Choose $\xi$ uniformly in $\mathcal T'$, then sample a tuple
$\mathbf X=(X_1,\ldots,X_d)$ with probabilities proportional
to the products in $U_\xi$. Let $\mathcal D$ be the set of
prime divisors of its target denominator. All entropies use
natural logarithms. We have
$$
 \begin{aligned}
       H(\mathcal D)&=Q+o(Q),\\
       H(\mathbf X)+\sum_i\mathbb E\ln|\widehat g_i'(X_i)|
            &=H(\xi)+\mathbb E\ln U_\xi\ge Q-o(Q).
 \end{aligned}                                                \tag{4}
$$
Indeed at most $\exp(k\ln Y_0+O(k))$ targets correspond to
any one denominator, giving the first assertion together with
the upper bound $\ln\binom{\mathcal L}k$. For the second,
the probability of a sampled tuple is its product divided by
$|\mathcal T'|U_\xi$.

Let $H_i=H(X_i)$ and $\mathcal I=\sum_i H_i-H(\mathbf X)$,
the total correlation of the tuple. Since by Jensen
$$
   H_i+\mathbb E\ln|\widehat g_i'(X_i)|\le \ln\|g_i'\|_A,
$$
we have $\mathcal I=O(Q)$ by (4). The important lower
bound is
$$
             \boxed{\mathcal I\ge q\sum_i H_i-Q-o(Q).}         \tag{5}
$$

## 4. Repeated conditional draws force common prime divisors

Fix $i$ and write $\mathbf Y$ for the other indices.
Conditional on $X_i$, take $a=\lceil B^{1/4}\rceil$
independent draws $\mathbf Y^1,\ldots,\mathbf Y^a$
from the conditional law of $\mathbf Y$. Each draw together
with $X_i$ determines a prime set $\mathcal D_l$. Then
$$
 H(X_i\mid\mathbf Y^1,\ldots,\mathbf Y^a,
                    \mathcal D_1,\ldots,\mathcal D_a)
       \ge H_i-a\mathcal I-a\ln\binom{\mathcal L}k=H_i-o(\ln n).
$$
Indeed the information from the conditionally independent
draws is at most $a I(X_i:\mathbf Y)$ by subadditivity of
their joint entropy, and $I(X_i:\mathbf Y)\le\mathcal I$ by
subadditivity for the other indices. Also $aQ=o(\ln n)$.

Fix the conditioning data and take two possible values
$x,x'$ of $X_i$. Subtract (3) at these values for each draw.
The difference $(x-x')/N$ is within $2m^2/N$ of a rational
of denominator dividing $\prod_{p\in\mathcal D_l}p$ for
each $l$. All these rationals agree modulo one since any
two different ones have distance at least
$(2Y_0)^{-2k}>4m^2/N$ by §2. Thus the common denominator
divides the product over the intersection. With $x'$ fixed
the number of possibilities for $X_i$ is at most
$$
          (4m^2+1)\prod_{p\in\bigcap_l\mathcal D_l}p .
$$
Taking logarithms and averaging gives
$$
         \mathbb E\left|\bigcap_l \mathcal D_l\right|
                  \ge H_i/B-o(k),                            \tag{6}
$$
since $\ln p=B+O(T)$ uniformly, $k\sim\ln n/B$ and
$H_i\le\ln n$.

Set $a_p=\Pr(p\in\mathcal D\mid X_i)$,
$\lambda=a^{-1/2}$ and
$S_i=\{p:a_p\ge1-\lambda\}$. Then
$$
   |S_i|\le k/(1-\lambda),\qquad
   \mathbb E|S_i\setminus\mathcal D|=o(k),\qquad
   \mathbb E|S_i|\ge H_i/B-o(k).
$$
Indeed $\sum_p a_p=k$, the conditional expected intersection
in (6) is $\sum_p a_p^a$, and the terms with $p\notin S_i$
contribute at most $k(1-\lambda)^{a-1}=o(k)$.

Any random subset $S$ of the available primes with expected
size $l\le2k$ satisfies
$$
   H(S)\le l\ln(\mathrm e \mathcal L/l)
                        \le l\ln(\mathcal L/k)+O(k)
$$
by subadditivity and concavity of binary entropy, with zero
cost at $l=0$. Consequently
$$
 \begin{aligned}
     H(S_i\mid\mathcal D)&=o(Q),\\
     H(S_i)&\ge \mathbb E|S_i|\ln(\mathcal L/k)-o(Q)
                                      \ge q H_i-o(Q).
 \end{aligned}
$$
For the first estimate encode the part inside $\mathcal D$
in $k$ bits and then $S_i\setminus\mathcal D$. For the
second use
$H(\mathcal D)\le H(S_i)+O(k)+H(\mathcal D\setminus S_i)$
by encoding the part inside $S_i$ and its complement separately.
The last set has expected size $k-\mathbb E|S_i|+o(k)$, so
(4) and $k\ln(\mathcal L/k)=Q+o(Q)$ give the claim.

Finally $S_i$ is a function of $X_i$ alone. Therefore
$$
 \mathcal I\ge\sum_i H(S_i)-H((S_i)_i)
              \ge q\sum_i H_i-Q-o(Q),
$$
where the first inequality follows by data processing in the
chain expansion $\mathcal I=\sum_i I(X_i:(X_j)_{j<i})$.
For the second use
$H((S_i)_i)\le H(\mathcal D)+\sum_i H(S_i\mid\mathcal D)$.
This proves (5).

## 5. From information to individual ranks

Each chosen interval has at most $r_i$ indices, so
$\Delta_i=\ln r_i-H_i\ge0$. Every selected coefficient
is bounded by $c_{r_i}(g_i)$. By (4) and (5),
$$
 \begin{aligned}
   \sum_i L_i(r_i)
       &\ge Q+\mathcal I+\sum_i\Delta_i-o(Q)\\
       &\ge q\sum_i\ln r_i+(1-q)\sum_i\Delta_i-o(Q).
 \end{aligned}
$$
This gives (2). It also gives
$\sum_i L_i(r_i)\ge Q-o(Q)$ by nonnegativity of total
correlation. Thus if $M$ denotes the maximum in (1) and
$P'=q\sum_i\ln r_i$, then
$$
   d M+(1-\delta)P'\ge\max(Q,P')-o(Q)
                            \ge\delta Q+(1-\delta)P'-o(Q).
$$
Here we used $R_r(g)\ge r^2 c_r(g)^2/2$. This proves (1).

The leading exponent in (1) is compatible with exact agreement.
For example at $u=1/4$ under agreement the two lists of the
first case have the omission predictions at every rank of
the displayed power range. A rank at which either list
actually violates its prediction by a fixed amount at the
scale in Quantiles §5 would yield a strict gain. This proof
does not exhibit such a rank.
