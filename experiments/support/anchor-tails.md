# Low valuations of the actual weighted labels

Use $K+3\le n\le 2K+2$, $a_n=\varphi(n)/2$ and
$$
 W(n)=\sum_{j=1}^K2^{K-j}a_{n+j},\qquad
 L=\ln\ln K,\qquad V(m)=v_2(\varphi(m)).
$$
A **prime anchor** is a prime column $p\equiv3\bmod4$.
Call a column even or odd according to $a_n$. These refer
to the current row, independently of $W(n)$. We will sample
in any fixed proportional subinterval of the column window.

For $0<s<2$ define $z=z(s)\in(0,1)$ and $I(s)$ by
$$
 F(z)=\frac z{2-z},\qquad
 s=zF'(z)=\frac{2z}{(2-z)^2},\qquad
 I(s)=1-F(z)+s\ln z .
$$
Thus $I'(s)=\ln z(s)<0$ and $I$ decreases from one to zero.
For positive integers $v$ with $v/L$ in a fixed compact
subinterval of $(0,2)$ put
$$
                     R_v=\exp(-L I(v/L)).
$$

**Theorem.** The proportion with $v_2(W(n))\le v$ among
all columns, or among prime anchors alone, is
$$
                R_v\exp(O(L^{2/3})).                         \tag{1}
$$
The upper bound holds with $L^{O(1)}$ instead of
$\exp(O(L^{2/3}))$, also among all odd columns.

Fix $0<c<2$, $k=\lfloor cL\rfloor$ and $D=2^k$.
If $v/L$ stays in a compact subinterval of $(0,c)$, we
have two refinements.

* There are at least
  $$
        \frac{K}{\ln K}R_v\exp(-O(L^{2/3}))                   \tag{2}
  $$
  prime anchors $p$ with $v_2(W(p))\le v$ and
  $W(p)\equiv a_{K+p}\bmod D$. In this family each residue
  modulo $D$ occurs at most
  $$
        \frac K{\ln K}R_v\frac{2^v}{D}L^{O(1)}               \tag{3}
  $$
  times.
* Every $r\bmod D$ with $v_2(r)=v$ has at least
  $$
                  K R_v\frac{2^v}{D}L^{-O(1)}                \tag{4}
  $$
  even columns with $W(n)\equiv r\bmod D$. In fact (4) holds
  uniformly through $v=k-1$ provided $v/L$ is bounded below
  by a positive constant. For all $0\le v<k$ we also have
  the simpler lower bound $\gg K/(D\ln K)$ for each such $r$.

The estimates concern the actual series. In particular the
rarity of anchors with few factors of two in the
[scan](anchor_scan.md) has a quantitative counterpart at
large depths.

## 1. A weighted sieve estimate

Here are details that give relative control in the lower tail.
The additive error in an ordinary limit law would be too large.
Use the [prime mark sums](../../prime-poisson.md#1-weighted-prime-sums)
for $w(q)=v_2(q-1)$ at odd primes $q$. They give, uniformly
on compact subintervals of $0<z<1$,
$$
 \sum_{2<q\le T}\frac{z^{w(q)}}{q-1}
              =F(z)\ln\ln T+O(1),
 \qquad
 \sum_{2<q\le T}\frac{w(q)}{q-1}=2\ln\ln T+O(1).             \tag{5}
$$
The estimates persist with $q$ as denominator. On deleting
primes dividing a nonzero integer of size $K^{O(1)}$ the
unweighted reciprocal loss is $O(\ln L)$, by splitting at
$(\ln K)^2$. The same bound holds for the sum weighted by
$w(q)$, using (5) below the split and $w(q)\ll\ln q$ above it.

Let $u$ range over integers in a fixed proportional interval
at scale $X$, $K^{1/2}\le X\ll K$, or over its primes in
one reduced class modulo a power of two $B\le(\ln K)^{O(1)}$.
Consider one or two integral forms $b_i u+h_i$, with
nonzero slopes, coefficients bounded by $K^{O(1)}$ and
nonzero determinant in the two-form case. In a prime sample
require $h_i\ne0$. For the primes
$$
           5\le q\le Y=X^{1/L^5}
$$
omit divisors of the slopes, of the determinant when present,
and in a prime sample of the constant terms. Denote the
remaining set by $\mathcal Q$. Write
$$
        T_i(u)=\sum_{q\in\mathcal Q,\ q\mid b_i u+h_i} w(q),
        \qquad
        H(\boldsymbol z)=
        \prod_{q\in\mathcal Q}
           \left(1+\sum_i\frac{z_i^{w(q)}-1}{g(q)}\right)
$$
with $g(q)=q$ or $q-1$ for integer or prime samples. For
every fixed $A>0$ and the $z_i$ in compact subintervals of
$(0,1)$,
$$
 \mathbb E\prod_i z_i^{T_i}=H(\boldsymbol z)+O_A(e^{-AL}),
 \qquad
 \ln H(\boldsymbol z)=L\sum_i(F(z_i)-1)+O(\ln L).            \tag{6}
$$

Indeed each prime has disjoint root classes, all nonzero in
the prime sample. For a fixed $u$ independently exclude
the root of form $i$ at $q$ with probability $1-z_i^{w(q)}$.
The product in (6) is the probability of survival. Apply the
upper and lower Bonferroni sums to the events of exclusion at
each prime through consecutive orders $m,m+1$ with $m$ the
next even integer above $C_A L$. For the independent residue
model the error is bounded by $(3L)^m/m!$ for large $K$.
Each term imposes one class at a squarefree product
$s\le Y^{m+1}=X^{o(1)}$, with at most $2^{m+1}$ choices of
roots per product. Rounding errors for integers total
$X^{-1+o(1)}$ after normalization. For primes use
[Bombieri–Vinogradov in the counting form](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
for the distinct moduli $Bs$, with arbitrarily large
fixed logarithmic saving, as in
[the prime record estimate](../../prime-poisson.md#2-replacing-the-retained-prime-records).
Normalization costs at most a fixed power of $\ln K$, including
the factor from $B$, and the prime number theorem at $B$
has the same savings. This proves the first estimate.
The second follows by expanding the logarithm and using (5),
since $\ln\ln Y=L+O(\ln L)$.

By $V(b_i u+h_i)\ge T_i(u)$ at positive arguments,
Markov's inequality with $z_i=z(v_i/L)$ gives
$$
 \Pr(V(b_i u+h_i)\le v_i+1\ \text{for each }i)
                            \ll L^{O(1)}\prod_i R_{v_i}.     \tag{7}
$$
The shift by one in the threshold costs only a constant.

Now $v_2(W(n))\le v$ requires $V(K+n-j)\le v+1$ for some
$0\le j\le v$. Apply (7) to integers, or to $n=p,2p$ with
$p$ prime congruent to three modulo four. The other odd
columns are [higher prime powers or twice such powers](../../seven.md#1-prime-endpoints-with-even-current-entries)
and cost $O(\sqrt K\ln K)$. A union bound proves the upper
bounds in (1).

## 2. Lower tail at a shifted prime

Take $X=K$ and $u=p\equiv3\bmod4$ prime. Use (6) with
the single form $p+K$, retained sum $T$ and product $H(z)$.
Give each prime mass proportional to $z^T$ and denote this
probability law by $\Pr_z$. We first prove, uniformly for
$z$ in any fixed compact subinterval of $(0,1)$,
$$
             V(p+K)-T=O(L^{2/3})
                  \quad\text{with }\Pr_z\text{-probability }1-o(1).
                                                               \tag{8}
$$

An omitted odd prime $q\le K^{1/8}$ not dividing $K$
gives the extra condition $p\equiv-K\bmod q$.
Inserting it into the upper Bonferroni sum gives
$$
 \sum_q w(q)\,\mathbb E\big[z^T\mathbf1_{q\mid p+K}\big]
                \le H(z)\sum_q\frac{w(q)}{q-1}+O(e^{-5L})
                \ll H(z)\ln L.
$$
Both sums here are over these omitted primes. To see the
error bound, each modulus $4qs$ determines $q$ uniquely as
the omitted factor, $s$ using only retained primes. All
moduli are at most $K^{1/4}$ eventually and the extra weights
are $O(\ln K)$, so the transfer in (6) applies with a larger
saving. The last sum of weights uses (5) between $Y$ and
$K^{1/8}$ and the possible factor three. Divisors of $K$
in this range cannot divide $p+K$.
For the power of two, a possible exponent
$v_2(p+K)\ge\lfloor L^{2/3}\rfloor$ costs $o(H(z))$ in
weighted expectation by the same argument with the one
class modulo $2^{\lfloor L^{2/3}\rfloor}$, if compatible
with $p\equiv3\bmod4$.

For $q>K^{1/8}$ use $p+K=mq$ with $m\le 4K^{7/8}$.
We record an upper sieve estimate used again below.
For $H_0=K/m\gg K^{1/8}$, the number of primes $q\asymp H_0$
in one odd class modulo $2^a$, $2^a\le(\ln K)^{O(1)}$,
with $mq-K$ prime of size $\asymp K$, is
$$
                 \ll \frac{H_0 L^{O(1)}}{2^a(\ln K)^2}.       \tag{9}
$$
Use [the progression sieve](../../odd-valuations.md#11-a-sieve-in-one-progression)
with two forbidden classes at all odd primes not dividing
$mK$. The omitted product costs $O(L^2)$ by the
[two-residue bound](../../seven.md#1-prime-endpoints-with-even-current-entries),
and the power-saving error is negligible. The estimate works
also for $H_0\gg K^{1/L^5}$, since replacing $\ln H_0$
by $\ln K$ then costs a power of $L$.

If $w(q)\ge a=\lfloor L^{2/3}\rfloor$, use the class one
in (9). The weight $z^T$ now depends only on $m$, and
$$
 \sum_{m\le4K}\frac{z^{\sum_{l\in\mathcal Q,\ l\mid m} w(l)}}m
                      \ll (\ln K)H(z).                         \tag{10}
$$
Indeed factor the Euler product upper bound into
$\prod_{l\le4K}(1-1/l)^{-1}\ll\ln K$ and the retained factors
$1+(z^{w(l)}-1)/l$. Replacing $l$ by $l-1$ in the latter
costs a bounded factor. Thus after summing (9) with weights
and normalizing by the number of primes, the original weighted
expectation of such an event is $\ll 2^{-a} L^{O(1)} H(z)$.
There are at most eight distinct factors above $K^{1/8}$
eventually. Together with Markov's inequality for the omitted
smaller primes and $\mathbb E z^T\sim H(z)$, this proves (8).

Choose $s=(v-C L^{2/3})/L$, $z=z(s)$ with fixed $C$
larger than the implied constant in (8) plus two.
In the tilted law $|T-sL|\le L^{2/3}$ with probability
$1-o(1)$. Indeed for $|t|$ small (6) gives
$$
 \ln\mathbb E_z\exp(t(T-sL))=O(Lt^2+\ln L)
$$
by Taylor expansion. Use $t=\pm c_0 L^{-1/3}$ for a
sufficiently small constant $c_0>0$. Undoing the tilt on
this event intersected with (8) gives
$$
       \Pr(V(p+K)\le v+1)
           \ge H(z)z^{-(sL-L^{2/3})}(1-o(1))
           \ge R_v\exp(-O(L^{2/3})).                          \tag{11}
$$

If $v/L$ is bounded away from $c$ below, require in addition
$V(p+K-j)\ge k+1$ for $1\le j<k$. By (7) applied to the
two forms $p+K,p+K-j$ in the **original** sample, the loss
over these shifts is $\ll R_v R_k L^{O(1)}$, negligible
in (11) since $I(c)>0$. Then $W(p)\equiv a_{K+p}\bmod D$,
and $v_2(W(p))=V(p+K)-1\le v$. This proves (2) and the
prime-anchor lower bound of (1) by taking $c$ above the
compact interval.

## 3. Bounding multiplicity in the prime family

Use the family just retained. Apart from
$O_A(K\exp(-AL))$ exceptions for every fixed $A$, $p+K$
has a prime divisor $q>Y=K^{1/L^5}$ occurring to exponent
one. Indeed multiples of a square of such a prime cost
$O(K/Y)$. The count of $Y$-smooth integers through $4K$
is at most
$$
          (4K)^\beta\prod_{q\le Y}(1-q^{-\beta})^{-1},
                      \qquad \beta=1-1/\ln Y.
$$
The product is $\exp(O(L))$ since $q^{-\beta}\le e/q$,
and the prefactor is $\ll K\exp(-L^5)$.

Write $p+K=mq$. If the residue is $r$ with $v_2(r)\le v$,
then $j=V(m)\le v$, and
$$
             (q-1)\varphi(m)\equiv 2r\pmod{2^{k+1}}
$$
fixes one class of $q$ modulo $2^{k+1-j}$. Use (9) for each
$m$. For $z=z(v/L)$,
$$
 \sum_{\substack{m\le4K\\V(m)\le v}}\frac1m
        \le z^{-v}\sum_{m\le4K}\frac{z^{V(m)}}m
        \ll (\ln K)R_v L^{O(1)}
$$
by (10) and (6), dropping unretained marks. This proves
(3) on summing (9), absorbing the exceptional integers.

## 4. Filling low residues on even columns

Fix $0\le v<k$ and $v_2(r)=v$. Take $m=K^{o(1)}$ with
$V(m)=v$. Set $K+n=mq$, requiring $q$ prime and
$$
                 q\equiv1+2(r/2^v)(\varphi(m)/2^v)^{-1}
                                         \pmod{2^{k+1-v}} .
$$
This is a reduced class congruent to three modulo four.
Keep $n$ in the prescribed proportional subinterval.
For large $K$ the prime $q$ exceeds $m$, and the prime number
theorem in progressions gives
$\gg K 2^{v-k}/(m\ln K)$ choices, uniformly by
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html).
Apply (7) with variable $q$, at scale $K/m$, to the forms
$mq-j$ for $1\le j<k$ and to $mq-K$ individually. All but
$O(R_k L^{O(1)})$ of the **proportion** have $V>k$ on all
these forms. Thus $a_n$ is even, and $W(n)\equiv a_{mq}
\equiv r\bmod D$. Taking $m=2^{v+1}$ gives the simpler bound.

For (4) we use many $m$, with distinct resulting $mq$ since
$q$ is the unique prime factor above $K^{1/2}$. For $v/L$
in a compact subinterval of $(0,2)$ we claim
$$
 \sum_{\substack{m\le K^{1/L^3}\\V(m)=v}}\frac1m
                     \gg (\ln K)R_v L^{-O(1)}.                \tag{12}
$$
Take $z=z(v/L)$ and independent Poisson variables $N_q$ of
means $z^{w(q)}/q$ over primes $(\ln K)^2<q\le K^{1/L^5}$.
By (5) the total mean is $L F(z)+O(\ln L)$.
The marked sum $\sum w(q)N_q$ has mean $v+O(\ln L)$ and
variance $O(L)$ by the same weighted sums (the factors
$w^2 z^w$ decay exponentially for $z$ bounded away from one).
The part with mark one is Poisson of mean $\asymp L$.
With probability at least $1/2$ the remaining independent
sum is within $O(\sqrt L)$ of its mean, by Chebyshev. Then
Stirling's formula gives probability $\gg L^{-1/2}$ that
the first part fills the difference to $v$ exactly.
The probability of any $N_q\ge2$ is
$O(\sum_{q>(\ln K)^2}q^{-2})=o(L^{-1/2})$.
The remaining configurations have at most $v$ primes, product
$m\le K^{1/L^3}$ and probability
$\exp(-L F(z)+O(\ln L))z^v/m$ each. Summing proves (12).
This proves (4).

Finally (4) at a single valuation $v$ summed over its
$D/2^{v+1}$ residues gives the lower bound in (1) for all
columns, even with the restriction to even columns, by taking
$c$ above the given compact interval.
