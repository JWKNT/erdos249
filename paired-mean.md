# Mean square and signed average of the odd proper-divisor residues

The [boundary maximum](paired-boundary.md) is of order $X$.
Here the scale for the root mean square is **$o(X)$**, with a
computable leading term depending on the gap. An unconditional
lower bound meets the upper bound forced by avoidance. The same
bounds hold after reducing the observation to a modulus smaller
than $X$ by a factor tending to infinity.

The signed mean has a different scale. Avoidance prescribes a
negative average of order $G$, the gap, even though the root
mean square is much larger.

## 1. The tests

Use exactly the [starts and strict pair](paired-boundary.md) there.
In particular $X=2^{m-1}$, $G=3g$, $12\mid G$,
$D=2^{v_2(G)}\ge m^{1.08}$ and $2m\le J\le m^{1.04}$ is a
multiple of twelve. Average uniformly over the set $\mathcal I$
of $n\equiv0\bmod4$ for which $n,\ldots,n+J+2\in[.85X,.88X]$
and $D\nmid 3n+i$ for $-2\le i\le J$. Put
$$
 \begin{aligned}
 U(2^v r)&=\varphi(2^v)\sum_{f\mid r,\ 1<f<r}\varphi(f)
                    \qquad(r\text{ odd}),\\
 N_J(n)&=\sum_{i=-2}^J2^{J-i}
               \big(U(3n+G+i)-U(3n+i)\big).
 \end{aligned}
$$
Write $B_J=2^{J+3}$ and let $R_M(n)$ be the representative of
$N_J(n)\bmod M$ in $[-M/2,M/2)$, for powers of two $M\le B_J$.
Thus $R=R_{B_J}$ is the original signed residue. Put
$$
 w=\min\{p\text{ prime}:p\nmid G\},\quad
 C_G=\sum_{p\nmid G}p^{-3},\quad
 A_2=\frac1{.03}\int_{.85}^{.88}(3x)^2\,dx .
$$
All sums and products indexed by $p$ are over primes.

For the [gaps with controlled prime divisors](paired-gap-primes.md)
from the [prescribed grouping](paired-one.md#3-paying-for-the-larger-gap-divisor),
we use
$$
 w\to\infty,\qquad w\ll(\ln m)^4,\qquad
 w^{-3}\le C_G\ll w^{-2},\qquad G/X\ll m^{-1/24}.             \tag{1}
$$
Indeed the prescribed divisor contains all primes through
$\lfloor\sqrt{\ln\ln X}\rfloor$. Among primes in
$((\ln m)^4,2(\ln m)^4]$ only $O(\ln m)$ divide $G$, by the
gap estimate at shift zero, whereas the prime number theorem gives
many more. The final estimate follows from the grouping interval.
Only (1), the stated divisibilities and the size of $D$ are needed.

**Mean square.** Section 2 defines a positive number $V_G\asymp C_G$.
For any fixed $0<\epsilon<1$, uniformly over the indicated powers
of two,
$$
 \begin{gathered}
    X w^{-1+\epsilon}\le M\le B_J,\qquad
    \mathbb E_{\mathcal I}\frac{R_M(n)^2}{X^2}
                      \ \ge\ (A_2-o(1))V_G
                      \qquad\text{unconditionally},\\
    \mathbb E_{\mathcal I}\frac{R_M(n)^2}{X^2}
                      \ =\ (A_2+o(1))V_G
                      \qquad\text{under avoidance}.
 \end{gathered}                                               \tag{2}
$$
Avoidance means no forbidden output in the
[five-weight scan](five-weights.md). In particular take
$$
 M=2^{m-1-\lfloor(1-\epsilon)\log_2 w\rfloor}.
$$
Only the last $\log_2 M$ slots of each proper-divisor list are
then needed, since earlier coefficients vanish modulo $M$.
A fixed excess in the ratio in (2) at unbounded scales would
prove irrationality, using just these two lists and the known gap.

**Signed mean.** For the full residue, avoidance also requires
$$
           \frac{\mathbb E_{\mathcal I}R(n)}{G}
                    =\frac{149}{21\pi^2}-\frac56+o(1).          \tag{3}
$$
This test is sensitive to the sign. The estimates below do not
establish a violation of either prediction.

## 2. The gap-dependent coefficient

Set
$$
 \begin{aligned}
 u_h&=2^{-h}\prod_{p\mid (h,6)}(1-1/p) \qquad(h\ge1),\\
 P(s)&=\prod_{p>3}\big(1-2/p^2+\mathbf1_{p\mid s}/p^3\big),\\
 V_G&=\sum_{h,k\ge1}u_hu_k
        \big(2P(h-k)-P(h-k+G)-P(h-k-G)\big).
 \end{aligned}                                               \tag{4}
$$
Every prime divides zero. The shifted terms in (4) keep possible
coincidences between different slots of the two windows.

There is a positive formula. Put
$$
 P_*=\prod_{p>3}(1-2/p^2),\qquad
 c(t)=\prod_{p\mid t}(p^3-2p)^{-1},\qquad
 U_{t,j}=\sum_{h\ge1,\ h\equiv j\bmod t}u_h .
$$
Expanding $P(s)=P_*\sum_{t\mid s} c(t)$ over squarefree $t$
coprime to six, including $t=1$, gives
$$
     V_G=P_*\sum_{\substack{t\ge1\ \mathrm{squarefree}\\(t,6)=1}}
                c(t)\sum_{j\bmod t}(U_{t,j}-U_{t,j+G})^2 .     \tag{5}
$$
All expansions converge absolutely. The inner sum is bounded
and vanishes for $t\mid G$. For the upper bound charge each
other $t$ to a prime $p\mid t$ with $p\nmid G$ and use
$\sum_t c(t)<\infty$ over this support. For the lower bound
keep just $t=p\nmid G$. Then $U_{p,1}\ge1/2$ whereas
$U_{p,1+G}\le\sum_{h\ge2}u_h\le3/8$, using $u_2=1/8$.
This proves $V_G\asymp C_G$.

For example one can calculate (4) to error $o(C_G)$ by keeping
$h,k\le\lceil20\log_2\ln m\rceil$ and primes through $(\ln m)^{20}$.
The omitted geometric tails and the bound
$\sum_{j>(\ln m)^{20}}j^{-2}\ll(\ln m)^{-20}$ suffice by (1).

## 3. Two moments of the actual boundary

Write $A=3n+J$, $c_i=G$ for odd $i$ and $c_i=G/2$ for even $i$.
Use
$$
 T(n)=\sum_{h\ge1}2^{-h}
      \big(\varphi(A+G+h)-\varphi(A+h)-c_{J+h}\big).
$$
We show
$$
 \mathbb E_{\mathcal I}(T/X)^2=A_2 V_G+o(C_G),\qquad
 \mathbb E_{\mathcal I}(T/X)^4\ll C_G/w^2 .                    \tag{6}
$$
For the moment calculations first use all multiples of four
in the scan range, without the exclusions at $D$. The excluded
fraction is $O(J/D+J/X)=O(m^{-.04})$. Since $T/X$ is bounded,
this change costs $o(C_G/w^2)$ by (1).

Let $f(a)=\varphi(a)/a$. Uniformly on the enlarged set,
$$
 \frac{T(n)}X=\frac AX\sum_{h=1}^m 2^{-h}
          (f(A+G+h)-f(A+h))+O((G+1)/X).
 \tag{7}
$$
This follows by bounding $f$ by one and the omitted tails
geometrically. For $a=A+h$ or $A+G+h$ we have
$$
 f(a)=2^h u_h
       \sum_{\substack{d\le4X\\(d,6)=1}}\frac{\mu(d)}d
                      \mathbf1_{d\mid a}
$$
since $A,G$ are multiples of twelve. For two such arguments
with offsets $h,k$ and difference $s$, the mean of their product
times $(A/X)^2$ is
$$
             A_2\,2^{h+k}u_hu_k P(s)+O((m^2+J)/X).
$$
Indeed the pair of divisibility conditions for $d,e$ is
consistent exactly when $(d,e)\mid s$. If so it cuts out one
class modulo $[d,e]$ in the variable $n/4$. Its weighted mean
is $A_2/[d,e]+O((1+J/[d,e])/X)$ by summation by parts and the
length of the scan. The errors of one count per class cost
$O(m^2/X)$ after summing $1/(de)$. The main series converges
absolutely and the tail with $\max(d,e)>4X$ costs $O(1/X)$,
since $[d,e]\ge\sqrt{de}$ bounds the full series, and more
precisely
$$
 \sum_{e\ge1}\frac1{de[d,e]}
       =\frac1{d^2}\sum_{e\ge1}\frac{(d,e)}{e^2}
       \ll \frac1{d^2}\sum_{a\mid d}\frac1a .
$$
Summing this over $d>4X$ gives the stated bound by swapping
the divisor sum. The Euler factor at $p>3$ is
$1-2/p^2+\mathbf1_{p\mid s}/p^3$. Expanding (7) now gives
the first part of (6).

For the fourth moment use
$$
 |f(A+G+h)-f(A+h)|
  \le \sum_{\substack{p\le4X\\p\nmid G}}\frac1p
       (\mathbf1_{p\mid A+h}+\mathbf1_{p\mid A+G+h}).
$$
All factors at primes dividing $G$ agree. Consider just one
of the two lists of indicators. Its fourth moment after weighting
by $1/p$ is bounded by the independent Bernoulli fourth moment
with probabilities $1/p$, plus $O(m^4/X)$. In the expansion each
tuple of primes specifies one class modulo the product of its
distinct primes, and $\sum_{p\le4X}1/p=O(m)$ suffices for the errors.
Write $H_G=\sum_{p\nmid G}p^{-2}$. By separating primes at
$C_G^{-1/2}$ we have $H_G\ll\sqrt{C_G}$, since the smaller primes
cost at most $C_G^{-1/2}C_G$ and the rest are bounded by the
corresponding sum over integers. Grouping the four indices by
multiplicity bounds the independent moment by a constant times
$$
 H_G^4+H_G^2 C_G+C_G^2+H_G C_G/w+C_G/w^2\ll C_G/w^2.
$$
The same argument applies to the other list. Convexity with
weights $2^{-h}$ in (7), and (1), finish (6).

## 4. Passing to the residue, including at shorter lengths

Under avoidance the [pointwise estimate (3)](paired-boundary.md#1-the-constant-and-a-computable-upper-bound)
gives
$$
                    |R(n)-T(n)|\le (14/1024)B_J 8^{-J}.
 \tag{8}
$$
Since $|R_M|\le|R|$, (6) gives the required upper bound.

For the unconditional lower bound take
$r=12\lfloor \epsilon(\log_2 w)/24\rfloor$, which tends to
infinity and satisfies $2^r\le w^{\epsilon/2}$.
Restrict to $\mathcal I'$ consisting of starts in $\mathcal I$
for which $n+r/3$ is still in the scan range with its required
padding, and $D\nmid3n+i$ for $-2\le i\le J+r$.
The lost fraction is $O((J+r)/D+(J+r)/X)=O(m^{-.04})$.
In the rest of this section take the $L^2$ norm over $\mathcal I$
with the uniform probability measure, writing $\mathbf1'$ for
the indicator of $\mathcal I'$.

Let $T_r$ be $T$ stopped at $h=r$. The
[finite shift identity (4)](paired-boundary.md#2-a-finite-identity-giving-a-lower-bound)
is exact also for this growing $r$. Reducing it modulo $M$ gives
$$
 R_M(n+r/3)\equiv 2^r\big(R_M(n)-T_r(n)\big)\pmod M
                              \qquad(n\in\mathcal I').
$$
Consequently, for $W=M/2^r$,
$$
 \mathbf1'\operatorname{dist}(T_r,W\mathbb Z)
       \le\mathbf1'\big(|R_M(n)|+2^{-r}|R_M(n+r/3)|\big).
$$
The norm of the right hand side is at most
$(1+2^{-r})\|R_M\|_2$ by injectivity of translation. Also
$T_r(n)=T(n)-2^{-r}T(n+r/3)$ since $12\mid r$. As distance
to $W\mathbb Z$ is Lipschitz with constant one, this yields
$$
 (1+2^{-r})\|R_M\|_2
    \ge \|\mathbf1'\operatorname{dist}(T,W\mathbb Z)\|_2
                     -2^{-r}\|T\|_2 .                         \tag{9}
$$
The square of the first norm on the right differs from
$\|T\|_2^2$ by at most
$$
 O(X^2m^{-.04})+\mathbb E_{\mathcal I}
                    T^2\mathbf1_{|T|\ge W/2}
 \ll X^2m^{-.04}+W^{-2} X^4 C_G/w^2=o(X^2 C_G),
$$
using (6) and $W\ge Xw^{-1+\epsilon/2}$. Thus (9) and (6)
give the lower bound in (2).

There is a further distinction between a typical size and the
root mean square. In the bound for the fourth moment one can
instead take first moments to get
$\mathbb E_{\mathcal I}|T|/X\ll H_G+(G+m)/X$. In fact
$H_G=o(\sqrt{C_G})$. Split the sum at
$(C_G\ln(1/C_G))^{-1/2}$ and bound the upper tail by
$O(1/(y\ln y))$ at cutoff $y$ by the prime number theorem.
Thus under avoidance, uniformly for the moduli in (2),
$$
                 \mathbb E_{\mathcal I}|R_M|/X=o(\sqrt{V_G}).
$$
In particular a set of $o(|\mathcal I|)$ starts must carry
$1-o(1)$ of the sum of squares. For instance take those with
$|R_M|\ge X\sqrt{V_G}$. Their fraction tends to zero by Markov,
and below this cutoff the sum of squares is bounded by the
cutoff times the sum of absolute values.

## 5. A signed calculation at the two ends

Put $F(a)=\sum_{h\ge1}2^{-h}\varphi(a+h)$. Then
$$
                       T(n)=F(A+G)-F(A)-5G/6
$$
since $J$ is even. The following estimate holds on any interval
of $g/4$ consecutive multiples of four in or immediately adjacent
to the scan. If $x$ is its left endpoint in the $n$ variable, then
$$
         \frac4g\sum_n F(3n+J)
            =3x\,\frac{149}{21\pi^2}
                   +O(G+J+1+X m/g).                          \tag{10}
$$
Indeed truncate at $h=m$ at bounded cost and use the single
divisor expansion of Section 3. For each $h$, counting a class
modulo $d$ in $n/4$ gives
$$
       \frac4g\sum_n f(3n+J+h)
        = 2^h u_h\prod_{p>3}(1-p^{-2})+O(m/g+1/X).
$$
Replacing $3n+J+h$ outside $f$ by $3x$ costs $O(G+J+1)$
after summing with weights $2^{-h}$. The product is $9/\pi^2$
and
$$
             \sum_{h\ge1}u_h
                 =1-\frac16-\frac1{21}+\frac1{378}
                 =\frac{149}{189}.
$$
This proves (10).

The exclusion at $D$ is invariant under $n\mapsto n+g$
because $3g=G$. Therefore on summing $F(A+G)-F(A)$ over
$\mathcal I$ all interior terms cancel, leaving the added
interval after the right endpoint minus the first interval
at the left, each of $g/4$ multiples of four with the same
exclusion rule. The period in the variable $n/4$ is $D/4$,
which divides $g/4$ since $D\mid g$. In either interval the
discarded fraction is $O(J/D)=o(1)$, at a cost $o(X)$ in
the mean normalized as in (10). Moreover $g\ge D\ge m^{1.08}$,
so all errors in (10) are $o(X)$.

If the full scan with its padding has $N_0$ multiples of four
before the exclusion, the left endpoints of these two intervals
differ by $4N_0$. Hence
$$
 \sum_{n\in\mathcal I}(F(A+G)-F(A))
        =\frac g4\left(12N_0\frac{149}{21\pi^2}+o(X)\right).
$$
Since $|\mathcal I|=(1-o(1))N_0\asymp X$, the claimed signed
mean (3) follows from (8). The cancellation at the ends is
important here. Discarding an $o(1)$ proportion in the original
average with just an $O(X)$ bound per summand need not give
an error $o(G)$.
