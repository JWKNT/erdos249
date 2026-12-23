# How many targets can two columns reach?

Use the [actual labels and rate function](anchor-tails.md)
$W(n),L=\ln\ln K,I(s)$, and let
$$
 m=\lfloor 2\log_2 K\rfloor,\qquad M=2^m .
$$
Signs are $\pm1$ and all indices used together must be distinct.
An even or odd column refers to $a_n=\varphi(n)/2$.
For $u\in(-1,2\ln2)$ define $s_u$ and $\alpha_u$ by
$$
              s_u\ln2-I(s_u)=u,\qquad
                         \alpha_u=I(s_u).
$$
The left side is strictly increasing from $-1$ to $2\ln2$.
Two numerical cases are

| $u$ | $s_u$ | $s_u\ln2$ | $\alpha_u$ |
|---:|---:|---:|---:|
| 0 | 0.4815450284 | 0.3337815788 | 0.3337815788 |
| 1 | 1.4800427007 | 1.0258874251 | 0.0258874251 |

## 1. Two unconditional upper bounds

Write $E$ for the subset of $\mathbb Z/M\mathbb Z$ reached by
zero, one or two signed even columns. Let $O$ consist of the
residues reached with one odd column and at most one even column.
Then
$$
     |E|\le M(\ln K)^{-0.3337815787\ldots+o(1)},\qquad
     |O|\le M(\ln K)^{-1.0258874250\ldots+o(1)},               \tag{1}
$$
where the exact exponents are $-s_0\ln2$ and $-s_1\ln2$.
The first bound remains valid for the union over all pairs
without any current restriction. In particular **any one fixed
positive anchor** plus at most two even terms covers a vanishing
fraction of the quadratic residue space, uniformly in the anchor.
The [simultaneous midpoint experiment](midpoints.md) concerns
only $m$ special targets, so this leaves its pattern possible.

For the first bound put $v=\lfloor s_0L\rfloor$. All sums
made entirely from multiples of $2^v$ give at most $M/2^v$
residues. By (1) of [the low-valuation estimate](anchor-tails.md),
only $K\exp(-LI(s_0)+O(\ln L))$ columns are available for
the term of smaller valuation in any other sum. Thus the count
is at most
$$
             M/2^v+O(K^2)\exp(-LI(s_0)+O(\ln L)).
$$
The two terms balance. For the second bound take $s_1$
instead of $s_0$ and gain a further factor $1/\ln K$ in
the second term. Indeed if the low-valuation term is odd we
use the upper estimate among odd columns, and otherwise the
partner must be one of $O(K/\ln K)$ odd columns. This proves
(1), with logarithmic errors $O(\ln L)$ in the exponents
on the exponential scale.

## 2. The number of candidates for a fixed prime anchor

Fix $0<c<2$, $k=\lfloor cL\rfloor$ and $D=2^k$. Let $C(r)$
count the expressions in the definition of $E$ that give
$r\bmod D$, **before** testing any higher bits. Each signed
unordered expression counts once even if the weighted values
coincide. For a prime anchor $p\equiv3\bmod4$ put
$$
                      \Lambda_p=\frac{D}{M}C(-W(p)).
$$
The low congruence is necessary at every midpoint of precision
greater than $k$. This quantity counts available expressions
per possible high word. It is a deterministic statistic
computed directly from the totients.

**Theorem.** Uniformly for sampling primes in any fixed
proportional subinterval of the column range, for each
fixed $-1<u<c\ln2$,
$$
       \Pr_p(\Lambda_p\le(\ln K)^u)
                       =(\ln K)^{-\alpha_u+o(1)}.             \tag{2}
$$
In particular the fraction with at most one candidate per
high word on average is $(\ln K)^{-0.3337815787\ldots+o(1)}$
if $c>s_0$. Most anchors have a much larger supply,
$\Lambda_p=(2+o(1))K^2D/M$, because all but a vanishing
fraction of the anchors and even columns have label divisible
by $D$. This follows from the upper bounds in
[the low-valuation estimate](anchor-tails.md).

For the proof put $b_\pm=\lfloor s_uL\pm L^{3/4}\rfloor$.
If $v=v_2(W(p))$ is between $b_+$ and $k-1$, take one
even column of residue $-W(p)\bmod D$ in a fixed subinterval,
and another of residue zero in a disjoint subinterval.
By (4) of [the residue count](anchor-tails.md) and the
abundance of zeros,
$$
                 \Lambda_p\gg 2^v R_v L^{-O(1)},
                 \quad R_v=\exp(-LI(v/L)).
$$
This exceeds $(\ln K)^u$ since the derivative of
$s\ln2-I(s)$ is at least $\ln2$. At $v\ge k$ two zero
residues suffice for the same conclusion. The upper bound
on the remaining fraction follows from (1) there with
$v=b_+$.

For the reverse bound take the prime family in (2) of that
estimate with $v=b_-$. Denote it by $\mathcal P$.
If a signed sum of even columns gives $-W(p)$ modulo $D$ for
$p\in\mathcal P$, it needs at least one term of valuation
$\le v$. Over **all** the relevant residues there are at most
$K^2 R_v L^{O(1)}$ expressions. Multiply by the maximum
number of these anchors in one residue, as in (3) there, and
divide by the lower bound for $|\mathcal P|$. We get
$$
       \frac1{|\mathcal P|}\sum_{p\in\mathcal P}\Lambda_p
               \le 2^v R_v\exp(O(L^{2/3}))
               \le (\ln K)^u\exp(-\Omega(L^{3/4})).
                                                               \tag{3}
$$
By Markov's inequality all but $o(|\mathcal P|)$ of the
family count in (2), proving the lower bound.

This gives the lower tail of the number of available expressions,
not the fraction failing to hit the prescribed high word.
Even $\Lambda_p$ tending to zero still permits many candidates
for a particular midpoint. Deciding whether high bits exclude
all of them here remains open.
