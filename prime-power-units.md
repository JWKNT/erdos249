# Unit weights and a second pair at powers of the same prime

Let $a_n=\varphi(n)/2$, $s_n=\sum_{i\ge1}2^{-i}a_{n+i}$,
$V_n=2s_n/n$ and $A_m(n)=\sum_{i=0}^{m-1}2^i a_{n-i}\bmod2^m$.
Fix any $m\ge1$ and $v\bmod 2^m$. Use $n=b^j$ with $b$ prime.

**Theorem.** There are infinitely many choices of $b$ such that
on a progression $j\equiv1\bmod H$ we have
$$
 \begin{array}{rcl}
   A_m(n-1)=A_m(2n-1)&=&0,\\
   A_m(n)=A_m(2n)&=&v.
 \end{array}                                                     \tag{1}
$$
Each of the following errors **separately** enters both strict
windows $(0,\epsilon n)$ and $(-\epsilon n,0)$ for a positive
lower density of exponents in this progression, for every
$\epsilon>0$ with the same $b$:
$$
                 D_1=3s_n-2s_{n-1},\qquad D_2=s_{2n}-s_{2n-1}. \tag{2}
$$
Moreover, for any **given** $\epsilon>0$ and two independently
chosen signs, infinitely many such $b$ give both signed windows
**simultaneously** for a positive lower density of exponents.
In this last assertion the base may depend on the tolerance and
the signs.

In particular $v=2^{m-1}$ gives the exact midpoint in both tests,
since $3v=v\bmod 2^m$. The second uses **height one**. At either
endpoint $t=n,2n$ separately, take $t-K$ prime $11\bmod20$
with $K\in[0.4t,0.42t]$. Then $t-K-1$ is divisible by five,
its half-totient is even and that of $t-K$ is odd. Thus there
are $\gg t/\ln t$ legal depths with odd current pairing by the
prime number theorem in a fixed progression. The two depth
intervals are different.

These are relative error statements. They do not bound the
absolute errors as the exponent grows. In particular they do
not produce the vanishing error divided by $2^m$ that would
contradict rationality.

## 1. Why the two targets agree

Write $f(k)=\varphi(k)/k$ and $T_b=(1-1/b)/2$. For odd $b$,
multiplicativity gives $a_n=a_{2n}=nT_b$. Hence
$$
              D_1/n=V_n-T_b,\qquad D_2/n=(V_{2n}-T_b)/2.       \tag{3}
$$
Use the [joint limit theorem for powers](power-limits.md) with
$c=1,2$. In its notation
$$
 U_c(b)=\sum_{i\ge1}2^{-i} f(cb+i),\qquad
 W_c(b)=2^{-c} f(c(b+1)).
$$
Each neighborhood of each point
$$
       (U_1(b)-(1-z)W_1(b),\ U_2(b)-(1-z)W_2(b)),\quad 0\le z\le1,
                                                                    \tag{4}
$$
is visited by $(V_n,V_{2n})$ on a set of positive lower density
of exponents even with $j=1\bmod H$ for any fixed $H$.
We choose $b$ to place the desired targets on or near this segment.

## 2. The two limiting coordinates as the base varies

Start with formal residues for the base, one modulo two, two
modulo three, and one at every prime at least five. For $c=1,2$
let $F_{c,i}$ be the product of $1-1/r$ over primes $r$ where
$cb+i=0$ in these residues. These are finite products because
$r\ge5$ requires $r\mid c+i$. Write
$$
 U=\sum_{i\ge1}2^{-i}F_{1,i},\qquad
 P=\sum_{i\ge2}2^{-i}F_{2,i},\qquad W=\tfrac12 F_{1,1}=1/6 .
$$
We have $F_{2,1}=1$ and $\tfrac14 F_{2,2}=W/2$. In particular
$$
      U-W\le5/12,\qquad
      U\ge1/6+1/4+1/16+1/30>1/2,\qquad W/2\le P<1/2 .
$$
The upper bound on $U-W$ follows by bounding even arguments
by $1/2$ at the odd shifts $i\ge3$.

For any $\tau\in(0,1)$ we can make the tuple
$$
          (U_1(b),W_1(b),U_2(b),W_2(b),T_b)
$$
arbitrarily close to
$$
                     (U,W,\tau/2+P,W/2,1/2)                   \tag{5}
$$
at arbitrarily large primes $b$, also satisfying
$$
 \begin{gathered}
 b\equiv1+2v\pmod{2^{m+1}},\\
 cb\equiv i\pmod {r_{c,i}}
                 \qquad(c=1,2,\ 1\le i\le m)
 \end{gathered}                                                  \tag{6}
$$
for distinct auxiliary primes $r_{c,i}>m+2$ congruent to
$1\bmod2^{m+1}$.

Here are details of the approximation. Truncate the two series
at a fixed large $J>m+2$ and take the starting residues through
a large cutoff $Y>4J$. At larger primes force $2b+1=0$
until their product of local factors first drops below $\tau$.
This takes finitely many primes by divergence of prime
reciprocals and overshoots by at most $1/Y$. They cannot affect
any other retained term since $2i-c\ne0$ there.
Choose the primes in (6) still larger using Dirichlet's theorem.
They do not divide any retained forward argument since
$c'i+ci'>0$ is smaller than the prime for $c,c'\le2$,
$i\le m$, $i'\le J$.

These conditions specify a fixed reduced progression modulo
some $R$. For primes $B<b\le2B$ in it, the mean of the total
unprescribed reciprocal loss in the retained products is
$O(J/Y)+o_{B\to\infty}(1)$. Indeed for $Y<r\le\sqrt B$,
$r\nmid R$, each divisibility condition either is impossible
or gives a reduced class modulo $Rr$. By
[Brun–Titchmarsh](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=44)
and the prime number theorem for the fixed progression its
relative frequency is $O(1/(r-1))$ for sufficiently large $B$
depending on $R$. Sum with weight $1/r$. Each larger prime
divisor costs at most $1/\sqrt B$ and each argument has $O(1)$
of them. This proves (5) by choosing $J,Y,B$ in order.

For such a base take $H$ to be a common multiple of the
multiplicative orders of $b$ modulo $2^{m+1}$ and all $r_{c,i}$.
Then $b^j\equiv b$ at these moduli if $j=1\bmod H$.
Since $a_n=b^{j-1}(b-1)/2$ and $2^m\mid a_{cb^j-i}$ by the
prime-power formula, (6) gives (1).

## 3. Choosing the signs

There is a unique $z_0\in(0,1)$ with
$U-(1-z_0)W=1/2$. Put
$$
                 \tau_0=1-2P+(1-z_0)W .
$$
Since $P\ge W/2$, $P<1/2$ and $0<z_0<1$, also
$0<\tau_0<1$. Thus at the limiting tuple (5) both coordinates
of (4) equal $1/2$ at an interior parameter. Both individual
intervals still contain $T_b$ strictly for all sufficiently
close approximations. This gives the separate assertions with
one fixed base, by (3) and (4).

Finally the two limiting coordinates in (4) have derivatives
$(W,W/2)$ with respect to $z$ and $(0,1/2)$ with respect to
$\tau$. The two vectors are independent. Hence arbitrarily
small changes of these two interior parameters put both
differences in (3) strictly inside the requested signed windows
after division by $n$. Choose a close enough approximation in
(5) to keep the strict inequalities, then apply (4) at this
fixed base. This proves the simultaneous assertion.

## 4. Explicit bases for the separate windows

Here are sufficient bases for $v=2^{m-1}$. The margin column is
a lower bound for the distance of $T_b$ to **both ends of both**
individual intervals $[U_c(b)-W_c(b),U_c(b)]$.

| $m$ | $b$ | Margin |
|--:|--:|--:|
| 1 | 31 | 0.039466 |
| 2 | 157 | 0.043360 |
| 3 | 1,753 | 0.022603 |
| 4 | 14,737 | 0.045462 |
| 5 | 24,097 | 0.031799 |
| 6 | 1,580,737 | 0.053126 |

The [exact check](experiments/adjacent/power_bases.py) uses
trial division and rational sums through 26 terms with a
$2^{-26}$ remainder bound. For the labels it verifies
$2^m\Vert b-1$ and $2^m\mid 2^{i-1}\varphi(cb-i)/2$
for $1\le i\le m$, $c=1,2$. Take
$$
 H=\operatorname{lcm}(2^m,\ \varphi(cb-i): c=1,2,\ 1\le i\le m).
$$
Then $cb-i\mid cb^j-i$ for $j=1\bmod H$ by Euler's theorem.
Since $d\mid e$ implies $\varphi(d)\mid\varphi(e)$, each
weighted contribution to $A_m(cb^j-1)$ vanishes modulo $2^m$.
The exponent condition also gives $b^{j-1}=1\bmod 2^{m+1}$.
For example $b=31$ permits $H=120$. These checks certify the
hypotheses of the separate-window argument, without any claim
that the two errors approach zero together at a listed base.
