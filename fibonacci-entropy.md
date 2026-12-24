# A Fibonacci bound for the entropy step

The [affine graph argument](affine-entropy.md) and
[shorter tuple](shorter-tuple.md) give a slightly better exponent
if we accumulate by adding the last two wires. Use the same tuple,
scales and notation, including $h_0=H(U)$ and
$d=H(U-V)-h_0$ for independent copies $U,V$ of a finitely supported
integer random variable. All the output coefficients of that tuple
satisfy $0<a,b<3\cdot2^{31190}$.

## Circuit

Write $F_0=0,F_1=1,F_{j+2}=F_{j+1}+F_j$.
For each integer $|q|<3\cdot2^{31190}$ we have a representation
$$
          q=\sum_{j=0}^{3210}q_j F_{1+14j},
          \qquad |q_j|\le421.
$$
In fact $F_{44941}>6\cdot2^{31190}$ and
$F_{t+14}<843 F_t$ for every positive odd $t$.
The second inequality follows from
$F_{t+14}=843 F_t-F_{t-14}$ by using the recurrence backwards
and $F_{-r}=(-1)^{r+1}F_r$. Start at the largest index and
round the residual divided by the current weight to the nearest
integer. After subtraction, the residual is at most half that
weight in magnitude. Thus a quotient before rounding is always
less than $421.5$ in magnitude. The last weight is one.

Use these digits for $a$ and $-b$. Precompute all positive
multiples from 1 to 421 of each input by successive additions.
Start with two distinct zero wires $W_{-1},W_0$. For
$i=1,\ldots,44941$, form $W_{i-1}+W_{i-2}$ on a new wire.
When $44942-i=1+14j$, add or subtract the appropriate digit
multiples of $U,V$, skipping zeros. Call the final wire of this
step $W_i$. A digit added at step $i$ contributes with coefficient
$F_{44942-i}$ to $W_{44941}$, so the output is $aU-bV$.

Use the [entropy circuit bound](affine-entropy.md#2-an-addition-circuit).
Each initial zero wire can be assigned a fresh independent copy $M$
with record $-M$. These two records have entropy exactly $h_0$ each
and cost nothing above the fresh-copy entropy. Only the first doubling
in each table requires a repeated input. All subsequent operations
have distinct input wires, including the Fibonacci steps, even if the
true value of one of their inputs is zero. We get
$$
 H(aU-bV)-h_0\le Cd,\qquad
 C=2(44941+2\cdot3211+2\cdot419)+3\cdot2=104408 .
$$

This method applies to arbitrary positive $a,b<2^n$ with
$C=(2/\log_2((1+\sqrt5)/2)+o(1))n$ as $n\to\infty$.
Indeed take an even step $w\to\infty$ with $w=o(\log n)$
in place of 14, and stop at the first weight exceeding $2^{n+1}$.
The largest index is $n/\log_2((1+\sqrt5)/2)+O(w+1)$ by Binet's
formula. The ratios of successive weights are $O(2^w)$ by the
recurrence, so table generation costs $o(n)$ gates and digit
additions also cost $o(n)$.

## Substitution

Since $12(1+C)=1252908<1253000$, the label count on every subset
of the selected centers holds with
$$
                         \theta=1/2+1/1253000.
$$
In [the matching proofs with the shorter tuple](shorter-tuple.md#4-substitutions-in-the-two-matching-proofs)
keep all parameters including the shift unchanged except for
$\alpha=1/1294000$. Indeed
$$
       \alpha+20\cdot10^{-9}+10^{-9}+4\cdot10^{-9}<1/1253000,
       \qquad \alpha+20\cdot10^{-9}>1/1262000.
$$
This gives absolute error at most $Y^{1/2-1/1294000}$ and normalized
error less than $Y^{1/2-1/1262000}$ in the same statement with both
depth guarantees. The normalized error bound is still growing.

All finite inequalities specific to the circuit can be checked in Python.

```python
from fractions import Fraction as F
f = [0, 1]
for t in range(2,44942):
    f.append(f[-1] + f[-2])
assert f[44941] > 6 << 31190
assert all(f[t+14] < 843*f[t] for t in range(1,44941,14))
C = 2*(44941 + 2*3211 + 2*419) + 6
assert C == 104408 and 12*(1+C) == 1252908
assert F(1,1294000) + F(25,10**9) < F(1,1253000)
assert F(1,1294000) + F(20,10**9) > F(1,1262000)
```

## A limitation of this entropy reduction

Even before imposing a circuit, every universal inequality
$H(aU-bV)-h_0\le Cd$ for **coprime** positive integers $a,b$
and all finitely supported integer laws needs
$$
                         C\ge\log_2(a^2+b^2).
$$
Thus the leading coefficient of the Fibonacci bound is within a
factor $1/\log_2((1+\sqrt5)/2)<1.45$ of the best possible for
this step. A uniform gain independent of the coefficient height
would have to use something beyond this universal inequality.

For details, let $f$ be a continuous compactly supported probability
density. Take $\mathbb P(U=i)$ proportional to $f(i/L)$ for large
integers $L$. Then $H(U)=\log L+h(f)+o(1)$ by Riemann sums, with
$h(f)=-\int f\log f$. For $aU-bV$, the density in the same formula
is
$$
                 g(z)=\frac1b\int f(x)f((ax-z)/b)\,dx .
$$
Indeed $ai\equiv j\pmod b$ specifies one residue class for $i$,
so $L\mathbb P(aU-bV=j)=g(j/L)+o(1)$ uniformly, by Riemann sums
of mesh $b/L$ and uniform continuity on a common compact support.
Continuity of $t\log t$ at zero, with value zero, yields the entropy
formula. Apply this also with $a=b=1$.

Now take $f$ to be the standard normal density times a continuous
cutoff equal to one on $[-R,R]$, zero outside $[-R-1,R+1]$ and
between zero and one elsewhere, normalized to mass one. Let
$R\to\infty$ after $L\to\infty$. These densities and the corresponding
$g$ converge pointwise to the appropriate normal densities and
are bounded by fixed multiples of them. Their differential entropies
converge by dominated convergence, using $|t\log t|\ll\sqrt{t}$
on bounded intervals. By scaling normal densities the two entropy
increases tend respectively to $\tfrac12\ln(a^2+b^2)$ and
$\tfrac12\ln2$. This proves the bound.

The ratios in the totient application really can have unbounded
height when the multipliers vary. For instance take $u=2p$ for
an odd prime $p$ and $v=1$ in $r/s=u\varphi(v)/(v\varphi(u))$.
The resulting $a=p,b=2p-1$ are coprime. This example is about
coefficients only and does not require any conjecture on the
simultaneous primality of the corresponding linear forms.
