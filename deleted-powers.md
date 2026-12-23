# Testing the full sum by deleting prime powers

Write
$$
 S=\sum_{n\ge1}\frac{\varphi(n)}{2^n},\qquad
 C_p=S-\frac12-\sum_{r\ge1}\frac{\varphi(p^r)}{2^{p^r}} .
$$
Thus $C_p$ omits $1$ and the powers of one prime $p$, as in
[the finite support theorem](smooth.md#5-removing-sparse-sets-of-terms-from-the-original-series).
Adding back $1/2$ has no effect on any conclusion below.

Write $\mu(x)$ for the irrationality exponent of an irrational
number, the supremum of $t$ such that $|x-a/q|<q^{-t}$ for
infinitely many reduced rationals $a/q$. A Liouville number has
$\mu(x)=\infty$. We state irrationality separately in the tests
to avoid any convention for rational arguments.

## 1. A two-way test

The following are equivalent.

1. $S$ is irrational with finite irrationality exponent.
2. For **some** prime $p\ge3$, $C_p$ is irrational and $\mu(C_p)<p$.
3. For **all sufficiently large** primes $p$, $C_p$ is irrational
   and the exponents $\mu(C_p)$ are bounded by a single constant.

More precisely, the following bounds hold.

* If $S$ is rational, $C_p$ is transcendental and $\mu(C_p)=p$
  for every prime $p\ge3$.
* If $S$ is Liouville, $C_p$ is irrational and $\mu(C_p)\ge p$
  for every prime $p\ge3$.
* If $S$ is irrational with $M=\mu(S)<\infty$, then for every
  prime $p>M$, $C_p$ is irrational and
  $$
    \mu(C_p)\le M\left(1+\frac{pM}{p-M}\right).
    \tag{1}
  $$
* If $S$ is algebraic irrational then for every prime $p\ge3$,
  $C_p$ is transcendental and
  $$
    \mu(C_p)\le 3+\frac{2}{p-1}.
    \tag{2}
  $$

For example, proving $\mu(C_5)<5$ for irrational $C_5$ would
prove irrationality of $S$. An exponent strictly between $7/2$
and $5$ would even prove transcendence. We have no such bound
for an individual $C_p$. The effective estimate for the
**differences** of the deleted sums in [Section 7](smooth.md#7-effective-power-bounds-for-prime-powers-alone)
does not give one for a single $C_p$.

## 2. The deleted part

Set $D_p=S-C_p$ and let $D_{p,N}$ include $1/2$ and terms through
$N=p^r$. For fixed $p$,
$$
 2^{-pN}\le D_p-D_{p,N}\ll_p N2^{-pN}.
 \tag{3}
$$
The first omitted term gives the lower bound. The tail is bounded
above by $\sum_{n\ge pN}n2^{-n}$. The reduced denominator of
$D_{p,N}$ is $2^{N-O_p(\log N)}$ since the last numerator
$(p-1)p^{r-1}$ has 2-adic valuation $O_p(\log N)$ and all earlier
terms over $2^N$ have numerators divisible by $2^{N-N/p}$ for
$r$ large.

For $p\ge3$, $D_p$ is transcendental by [the smooth sum argument](smooth.md)
and these truncations give $\mu(D_p)\ge p$. For the reverse
bound, given a large denominator $q$, take the smallest $N=p^r$
with $(p-1)N\ge(1+\epsilon)\log_2 q$. If $a/q\ne D_{p,N}$,
then (3) gives
$$
 |D_p-a/q|\ge(2q2^N)^{-1}
 \ge\tfrac12 q^{-1-p(1+\epsilon)/(p-1)}.
$$
For equality with the truncation in lowest terms, the denominator
estimate and (3) give $|D_p-a/q|\ge q^{-p-o(1)}$. Since
$1+p/(p-1)\le p$ for $p\ge3$, letting $\epsilon\downarrow0$
proves $\mu(D_p)=p$. A rational translation or sign change preserves
the exponent, as the reduced denominators change by at most a fixed
factor in either direction. This proves the rational case and rules
out rational $C_p$ if $S$ is Liouville or has finite exponent $M<p$.

For Liouville $S$ take $a/q$ with $|S-a/q|<q^{-A}$ along a sequence
with both $A,q\to\infty$. Use the largest power $N=p^r$ with
$pN\le A\log_2 q$, so $N/\log_2 q\to\infty$. Then $a/q-D_{p,N}$
approximates $C_p$ to within $O_p(N2^{-pN})$ with denominator
at most $q2^N=2^{(1+o(1))N}$. Irrationality of $C_p$ ensures
infinitely many distinct fractions. Thus $\mu(C_p)\ge p$.

## 3. Transferring lower bounds

Suppose $S$ is irrational with finite exponent $M<p$. Fix
$M<t<p$. Then for any integers $u,v$ with $v>0$,
$|S-u/v|\gg_{S,t} v^{-t}$, including unreduced fractions.
For a proposed approximant $a/q$ to $C_p$ take the smallest
power $N=p^r$ satisfying
$$
 N\ge\frac{t+\epsilon}{p-t}\log_2 q .
$$
Apply the lower bound to $a/q+D_{p,N}$ with denominator $q2^N$.
The tail (3) is $o((q2^N)^{-t})$. Consequently
$$
 |C_p-a/q|\gg_{S,t}(q2^N)^{-t}
 \ge q^{-t(1+p(t+\epsilon)/(p-t))}
$$
for all sufficiently large $q$. Take $\epsilon\downarrow0$
and $t\downarrow M$ to get (1). This proves the equivalences
since the right side tends to $M(1+M)$ as $p\to\infty$.

For algebraic irrational $S$, [Ridout's theorem, Theorem 4.7 in
Adamczewski and Bell](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=14)
with the prime 2 yields
$$
 |S-u/v|\gg_{S,\epsilon}
   \frac1{v^{1+\epsilon}v_{\rm odd}},
$$
where $v_{\rm odd}$ is the odd part of $v$. This again extends
to unreduced fractions since reduction can only decrease both
denominators on the right. At $v=q2^N$ the lower bound is at
least a constant times $q^{-2-\epsilon}2^{-(1+\epsilon)N}$.
Choose the smallest power $N=p^r$ with
$$
 N\ge \frac{2+2\epsilon}{p-1-\epsilon}\log_2 q
$$
for small $\epsilon>0$. The tail is again of smaller order. Write $A=1+2/(p-1)$.
Along approximants with $N\le A\log_2 q$ this already gives
$$
 |C_p-a/q|\gg_{S,\epsilon} q^{-2-\epsilon-(1+\epsilon)A}.
$$
We now improve on the loss for larger $N$.

## 4. Using the last prime power as a third coordinate

Take $N>A\log_2 q$ with the same choice of $N$ as above, so
$N/p<(2+2\epsilon)\log_2 q/(p-1-\epsilon)$. For the integer vector
$$
 x_1=q2^N,\qquad
 x_2=a2^N+q2^N D_{p,N/p},\qquad
 x_3=q\varphi(N),
$$
apply [the Subspace Theorem, Theorem 4.10 in Adamczewski and Bell](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=16)
with the independent real forms $x_1,x_3,Sx_1-x_2-x_3$ and
coordinate forms at two. As $2^{N-N/p}$ divides $x_2$, the
product of the six absolute values is at most
$$
 q^3 N2^{N/p}\left|S-\frac aq-D_{p,N}\right|.
 \tag{4}
$$
In fact the real product is at most $q^3 N2^{2N}$ times that
error, and the 2-adic product is at most $2^{-2N+N/p}$.

Suppose there are infinitely many approximants here with error
$|C_p-a/q|\le q^{-t}$ for fixed $t>3+2/(p-1)$. Take $\epsilon$
sufficiently small in terms of $t,p$. The contribution of this
error to (4) is at most
$$
 N q^{3+(2+2\epsilon)/(p-1-\epsilon)-t},
$$
which decays as a fixed negative power of $q$. The contribution
of (3) is $O_p(q^3 N^2 2^{-(p-1/p)N})$, also decaying as a fixed
negative power since $(p-1/p)A=(p+1)^2/p>3$.
The vector height is polynomial in $q$ because $N=O_p(\log q)$.
The theorem therefore gives a fixed nonzero rational relation on
an infinite subsequence. Divide it by $x_1$. Since
$x_2/x_1\to S$ and $x_3/x_1\to0$, irrationality of $S$ forces
the first two coefficients to vanish, and then $x_3\ne0$ forces
the third to vanish as well. This contradiction, together with
the smaller-$N$ bound as $\epsilon\downarrow0$, proves (2).
Transcendence of $C_p$ in this case follows already from
$C_p=S-D_p$ and transcendence of $D_p$.
