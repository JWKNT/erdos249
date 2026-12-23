# Unconditional exact midpoints with matched future factors

Let $a_n=\varphi(n)/2$ for $n\ge3$, $s_e=\sum_{u\ge1}2^{-u}a_{e+u}$
and
$$
       A_m(e)=\sum_{v=0}^{m-1}2^v a_{e-v}\pmod {2^m}.
$$
An integer in a formula for $A_m$ denotes its residue class.

**Theorem.** Fix $0<\eta<1$. There is $c=c(\eta)>0$ such that
for every sufficiently large integer $X$ the following holds with
$d=\lfloor c\sqrt{\ln X}\rfloor$. There are integers $p$ and $g$
such that $p$ is prime $3\bmod4$ in $[2.5X,2.55X]$,
$1\le g\le X^\eta$, and
$$
                \prod_{\ell\le(\eta/8)\ln X}\ell\ \mid\ g
$$
over primes. For **all** $1\le m\le d$, put
$e_m=p+m-1$, $f_m=p+g+m-1$. Then
$$
 \begin{aligned}
   A_m(e_m)&=2^{m-1}, & A_m(f_m)&=0,\\
   |s_{e_m}-s_{f_m}|&\le X2^{-2d}.
 \end{aligned}                                                   \tag{1}
$$
In fact $p+u$ and $p+g+u$ have the same prime divisors through
$2^{4d}$ for every $1\le u\le5d$.

For $\gg X/\ln X$ starting depths $K$ the **same two positions**
$p-K,p+g-K$ have odd current pairing with coefficients $+1,-1$
and give the exact midpoint at every precision $m$ at depth
$K+m-1$. The first position is prime $3\bmod4$ and the second
has even half-totient. There is no assumption on the series.

The [adjacent-position result](experiments/adjacent/adjacent.md)
gives smaller gaps. Here the gap matches the future prime factors
and stays fixed throughout the list. The bound $X2^{-2d}$ in
(1) is $o(X)$ but still much larger than $2^d$. To prove
irrationality with these exact midpoint pairs we would need
$|s_{e_m}-s_{f_m}|=o(2^m)$ along some unbounded sequence.

## 1. One progression for the prime endpoint

Write $L=\ln X$, $H=5d$, $y=\eta L/8$ and $Y=2^{4d}$.
Use [the prime-center construction](prime-center.md#1-the-prime-choices)
at scale $2X$ with parameter $d$, shifts $1\le j<d$,
$e_j=j+2$, and prime class $3\bmod4$. For small enough $c$
the exponent sum $\sum_{j<d}(j+2)=O(d^2)$ meets its hypothesis,
say with $\delta=1/10$. Its proof supplies **one** reduced class
$a\bmod Q$ with
$$
   4\mid Q,\quad Q\le X^{\eta/16},\quad a\equiv3\bmod4,\qquad
   \#\{p\in[2.5X,2.55X]:p\text{ prime},\ p\equiv a\bmod Q\}
        \gg \frac{X}{QL}.                                      \tag{2}
$$
Every positive integer $n$ in that class has
$2^{j+2}\mid\varphi(n+j)$ for $1\le j<d$, since each $n+j$
has a forced prime divisor $P_j\equiv1\bmod 2^{j+2}$.
Indeed take one retained choice before summing the prime counts
in [Section 3](prime-center.md#3-primes-in-the-retained-classes).
Its modulus has $\ln Q=O(d^2+d\ln d)$ by (5) there, giving the
size bound after shrinking $c$. The analytic input there for the
prime count is [Chen, Gupta and Li, Corollary 1.4](https://arxiv.org/pdf/2507.08296v2#page=4).

## 2. The medium primes hitting a short list of shifts

For $n$ in the progression let $R(n)$ be the squarefree product
of the primes $y<\ell\le Y$, $\ell\nmid Q$, that divide at least
one of $n+1,\ldots,n+H$. We can choose a prime in (2) with
$$
                          R(p)\le X^{\eta/8}.                    \tag{3}
$$
The point is that the exception bound must save more than a
factor $L$ even when we count exceptions among all integers.

Put $\sigma=1/\ln Y$, $D=X^{\eta/8}$ and
$w(b)=\prod_{\ell\mid b}(\ell^\sigma-1)$ on squarefree products
of eligible primes. If $R(n)>D$ then some subproduct $b_0$ is
in $[D^{1/2},D]$ by multiplying until first crossing $D^{1/2}$
and using $Y<D^{1/2}$. Consequently
$$
       \sum_{\substack{b\mid R(n)\\b\le D}}w(b)
          \ge\sum_{b\mid b_0}w(b)=b_0^\sigma\ge D^{\sigma/2}.
$$
For each such $b$ the number of $n$ in the interval and progression
with $b\mid R(n)$ is at most
$$
            H^{\omega(b)}(X/(Qb)+1)\le 2H^{\omega(b)}X/(Qb)
$$
by the Chinese remainder theorem. Thus the number of exceptions
is bounded by
$$
 \frac{2X}{Q}D^{-\sigma/2}
      \prod_{y<\ell\le Y}
        \left(1+\frac{H(\ell^\sigma-1)}{\ell}\right)
 \le \frac{2X}{Q}\exp\left(-\frac{\eta L}{16\ln Y}+C_1 H\right).
$$
The product estimate uses $\ell^\sigma-1\ll(\ln\ell)/\ln Y$
and $\sum_{\ell\le Y}(\ln\ell)/\ell\ll\ln Y$. Since $H=5d$
and $\ln Y=4d\ln2$, choosing $c$ small makes this
$o(X/(QL))$. This proves (3).

## 3. Reproducing the prime divisors at a composite endpoint

Choose distinct primes $t_1,t_2\in(Y,2Y]$ not dividing $Q$.
There are enough by the prime number theorem, since $Q$
has $O(L)$ prime divisors. Put
$$
        B=\operatorname{lcm}\left(Q,R(p),\prod_{\ell\le y}\ell\right).
$$
Impose
$$
                  g\equiv0\bmod B,\qquad
                  g\equiv-p\bmod t_1t_2 .                      \tag{4}
$$
This gives one progression modulo $B t_1t_2\le X^{5\eta/16+o(1)}$
by (2), (3) and the prime number theorem.
For every prime $y<\ell\le Y$ not dividing $B$, forbid the
$H$ residues $g=-p-u\bmod\ell$, $1\le u\le H$. They are distinct
for large $X$, and (3) with the definition of $B$ ensures that
none of $p+u$ has such a prime divisor.

The [block sieve for clean representatives](rescaled-pairs.md#2-finding-clean-representatives-in-every-short-interval)
gives a surviving $1\le g\le X^\eta$. To spell out the parameter
change, use its blocks $(Y^{2^{-i-1}},Y^{2^{-i}}]$ restricted to
the primes still being sieved, and even cutoffs of size
$C_2(H+i+1)+O(1)$ for a sufficiently large constant $C_2$.
All these primes are coprime to the progression modulus.
The lower main term from (5) there is at least
$$
       \frac{X^\eta}{Bt_1t_2}\exp(-O(H\ln L))
                    \ge X^{11\eta/16-o(1)}.
$$
The total rounding error is at most
$\exp(O(H\ln Y)+o(L))=\exp(O(d^2)+o(L))$.
Choosing $c$ sufficiently small in terms of $\eta$ makes it
negligible. This proves existence. Every prime through $Y$ now
has identical divisibility at $p+u$ and $p+g+u$ for $1\le u\le H$,
either by (4) or by the forbidden residues.

## 4. Both labels and the tails

The first half-totient $a_p$ is odd. The other $a_{p+g}$ is
even because $p+g$ has two distinct odd prime divisors $t_1,t_2$.
By (4) both starting points are in the progression of Section 1,
so for $1\le j<d$ both $a_{p+j}$ and $a_{p+g+j}$ are divisible
by $2^{j+1}$. In $A_m$ these terms have weights $2^{m-1-j}$,
so they all vanish modulo $2^m$. This proves the exact labels.

By multiplicativity, for $1\le u\le H$,
$$
              |a_{p+u}-a_{p+g+u}|\ll g+XL/Y .
$$
The small Euler products are identical and each integer has
$O(L)$ distinct prime factors, so discarding the larger primes
costs $O(L/Y)$ in each product. At each $1\le m\le d$ the
first $4d$ terms of the two tails involve only shifts through
$5d$. Thus their difference is
$$
           O(X^\eta+XL2^{-4d}+X2^{-4d})\le X2^{-2d}
$$
for large $X$, as claimed.

Finally choose $K\in[X,1.04X]$ with $p-K$ prime $3\bmod4$
and $a_{p+g-K}$ even. The
[prime and even splitting estimate](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices, since $g\ne0$. The two positions stay
in $[K+m-1+3,2(K+m-1)+2]$ and the depths $K+m-1$ stay in
$[X,1.05X]$. At those depths the last $m$ terms of the two
weighted columns give exactly the two labels in (1).
