# Six signed positions via growth of a sumset

We combine [Chen's sieve](chen-uniform.md) with the
[double fiber from partial smoothness](partial-smooth.md)
and the repeated coefficient identity of
[the replacement argument](strict-replacements.md).
Two different constant multipliers in Chen's sieve give nearly
$X^2$ sums of pairs of neighboring totients at every large scale.
A sumset argument then gives a strict return with vanishing
normalized error on **at most six unit signs**.
We cannot yet show that its entering level is visible.

## 1. Statement

Put $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$W_i=2a_i+a_{i+1}$. Use
$$
 (W(y),P(y),T(y),A(y))=\sum_i y_i (W_i,P_{i-1},s_{i-1},a_i).
$$
Take $\lambda=1/64$ and fix $b,t\ge0$ satisfying
$$
                  b+t<1+\lambda/2.                              \tag{1}
$$
At every sufficiently large integer scale $X$, set
$h=\lceil b\log_2 X\rceil$. There are $X^{1-o(1)}$
vectors with pairwise disjoint supports in $[2.4X-1,2.7X]$
satisfying
$$
 \begin{gathered}
 y_i\in\{0,1,-1\},\qquad \sum_i y_i=0,\qquad
                 2\le|\operatorname{supp}(y)|\le6,\\
 W(y)=0,\qquad 2^h\mid P(y),\qquad
              0<|A(y)|\le 12X,\qquad |T(y)|\le X^{1-t}.        \tag{2}
 \end{gathered}
$$

* Taking $b=1+\alpha$, $t=\beta$ with $\alpha,\beta>0$ and
  $\alpha+\beta<1/128$ gives the unconditional **strict drop**.
  The three prefix sums are $P(y),2P(y)+A(y),4P(y)$, with
  levels $m,1+v_2(A(y)),m+2$ where $m=1+v_2(P(y))$.
  The entering level exceeds the middle one by at least
  $\alpha\log_2 X-O(1)$. The three real errors are
  $T(y),2T(y)-A(y),4T(y)$, so the normalized error at both
  ends is at most $X^{-\alpha-\beta}/2$.
* Taking $b=\gamma$, $t=1+\epsilon$ with $\gamma,\epsilon>0$
  and $\gamma+\epsilon<1/128$ gives **vanishing absolute
  error** $|T(y)|\le X^{-\epsilon}$. We retain the nonzero
  interior increment. Here the middle level need not be below
  the entering one. If $m>\lfloor .8X\rfloor$, the same size
  inequality on $A(y)$ gives a strict drop.

## 2. Nearly quadratic growth for neighboring totients

Even after deleting any $X^{1-\rho}$ indices for fixed $\rho>0$,
one can find two disjoint sets of centers in $[2.4X,2.7X]$
giving $X^{2-o(1)}$ distinct sums
$$
                (a_i,a_{i+1})+(a_j,a_{j+1}),
$$
one term from each set. Equivalently one may sum $(W_i,a_i)$,
an invertible linear change of coordinates.

Take $d\in\{2,6,10,14,22\}$. For each $d$ apply the
[fixed-multiplier Chen estimate](chen-uniform.md)
with $c=1$, scale $2X$ and $\delta=.09$. We obtain
$\gg X/(\ln X)^2$ primes $p\in[2.4X,2.7X]$ with $p+1=dv$,
where $v$ is prime or a product of two distinct primes above
$X^{.09}$. The five families are disjoint since the part of
$p+1$ supported on primes below $X^{.09}$ is exactly $d$.
Deleting the prescribed indices has negligible cost.

Keep a most frequent type in each family. The four types are
$v$ prime and $v=tq$ with $t<q$ in the three ranges
$$
 (X^{.09},X^{.17}],\qquad (X^{.17},X^{.32}],\qquad
 (X^{.32},2X^{1/2}]
$$
for $t$. Choose two different multipliers $d,e$ with the same
retained type. Put $f=\varphi(d)$ and $g=\varphi(e)$. We have
$dg-ef\ne0$ by the explicit list. In the prime case the vectors
$(2a_p,2a_{p+1})$ are $(dv-2,f(v-1))$ and analogously for $e$.
The two independent directions recover the two input parameters
from the sum, proving the claim.

In the semiprime case pass to a most frequent dyadic interval in
each family. The smaller factors are then of sizes $T,U$,
respectively. Both families still have $\gg X/(\ln X)^3$ centers.
Importantly $T\ll U^2$, $U\ll T^2$, since each upper exponent
in the three ranges is less than twice the corresponding lower
exponent. Also $T,U\to\infty$ and $T,U\ll X^{1/2}$.

For the two families the vectors of doubled entries are
$$
        (d t Q-2,\ f(t-1)(Q-1)),\qquad
        (e v R-2,\ g(v-1)(R-1)).
$$
From now on $t,v$ denote the smaller factors and $Q,R$ the
larger ones, of sizes $X/T,X/U$. Compare their sum with the
same expression using factors $u,Q',w,R'$ in place of
$t,Q,v,R$, respectively. We bound the number of ordered
collisions by $O(X^2(\ln X)^2)$, allowing all the factors to
be integers in the specified ranges. This suffices by
Cauchy–Schwarz.

Fix $t,u\asymp T$ and $v,w\asymp U$. Divide the $(Q,R)$ box
into $O(X^2/(T^2U^2))$ cells of side lengths at most $T,U$.
In each occupied cell fix one solution and take differences of
any other solution from it in the coordinates $(Q,Q',R,R')$,
writing the differences as $(x,y,z,r)$. Including the fixed
solution itself, this is an injection into solutions of
$$
 \begin{aligned}
     d(tx-uy)+e(vz-wr)&=0,\\
     f(tx-uy)+g(vz-wr)&=f(x-y)+g(z-r).
 \end{aligned}                                                  \tag{3}
$$
Here $|x|\le T$, $|z|\le U$. The matrix for $y,r$ has columns
$(du,f(u-1))$ and $(ew,g(w-1))$. Its determinant is
$(dg-ef)uw+O(T+U)$ of magnitude $\asymp TU$. In Cramer's
rule for $y$ the coefficient of $z$ in the numerator is only
$eg(w-v)$, and for $r$ the coefficient of $x$ is $df(t-u)$.
Thus
$$
 |y|\ll |x|+|z|/T\ll T,\qquad |r|\ll |z|+|x|/U\ll U .
$$

Sum the count of these homogeneous solutions over $t,u,v,w$.
For fixed $x,y,z,r$, equation (3) determines both $tx-uy$
and $vz-wr$, since $dg-ef\ne0$. If $(x,y)\ne(0,0)$ the
number of $t,u$ is at most
$$
        O\left(1+\frac{T\gcd(|x|,|y|)}{\max(|x|,|y|)}\right).
$$
This is the step size bound on the integer line and covers
a single zero coordinate. Summing over $x,y$ costs
$O(T^2\ln(2T))$. Indeed for each primitive direction of
maximum norm $m$ there are $O(T/m)$ multiples and
$O(1+T/m)$ choices per multiple, and there are $O(m)$ such
directions. The pair $(0,0)$ contributes at most $O(T^2)$.
For $z,r$ use the same estimate with $U$. The two bounds
multiply because they are uniform in the two prescribed
right sides. Multiplying by the cell count gives the asserted
collision bound. This proves the quadratic growth claim at
every large $X$. The symbol $t$ resumes its meaning from (1)
from here on.

## 3. Growth forced by the two neighboring values

The argument gives (2) while avoiding any prescribed set of
at most $X^{1-\rho}$ indices, for fixed $\rho>0$. Use bin width
$r=X^{1-t}/3$ and define
$$
 x_i=\big(W_i,\ P_{i-1}\bmod 2^h,\ \lfloor s_{i-1}/r\rfloor\big),
 \qquad d_i=(x_i,a_i).
$$
All coordinates add in the integers except the indicated cyclic
coordinate. Write $\pi(d_i)=x_i$ for the projection dropping
the last coordinate.

By [partial smoothness](partial-smooth.md) there are
$X^{1-o(1)}$ indices $n$ in $[2.4X,2.7X]$ with distinct $a_n$
and at most $X^{1-\lambda+o(1)}$ pairs $(a_{n-1},a_{n+1})$.
Discard the indices for which $n-1$ or $n$ belongs to the
prescribed deletion set. By pigeonholing there is a set
$\mathcal I$ of starts $i=n-1$, of size $X^{\lambda-o(1)}$
after truncation, with common $a_i$ and common $a_{i+2}$,
but distinct $a_{i+1}$. Keep one parity. On this set
$$
    2W_i-W_{i+1}=4a_i-a_{i+2},\qquad
    2P_{i-1}-P_i=-a_i,\qquad 2s_{i-1}-s_i=a_i.
$$
In the last identity, replacing the tails by their bins gives
$2\lfloor s_{i-1}/r\rfloor-\lfloor s_i/r\rfloor$ in
$(a_i/r-2,a_i/r+1)$. Retain one value at a cost of at most
three. Now
$$
               2x_i-x_{i+1}\quad(i\in\mathcal I)
                        \quad\text{is constant}.                \tag{4}
$$

Use Section 2 with the prescribed deletions together with all the
indices $i,i+1$ for $i\in\mathcal I$. This is still an allowed
number of deletions after decreasing $\rho$ if necessary.
The resulting pair sums $d_j+d_l$, one term from each family, form
a set $\mathcal B$ of size $X^{2-o(1)}$, by that section.
Put $\mathcal D=\{d_i,d_{i+1}:i\in\mathcal I\}$.

Suppose there is no vector (2) on the available indices.
Then $\pi$ is injective on $\mathcal B+\mathcal D$.
Indeed each element is a sum at three distinct indices.
Two elements with the same projection and different final
coordinates give (2) by subtraction. Each sign occurs at
most once at any index before cancellation, $|A(y)|\le12X$,
and equality of the bin sums gives $|T(y)|\le3r$.
In particular
$$
                |\mathcal B+\mathcal D|\ll X^{1+b+t}            \tag{5}
$$
by counting the three projected coordinates.

For any subset $\mathcal V\subseteq\mathcal B$, the sets
$$
                     \mathcal V+2d_i\qquad(i\in\mathcal I)
$$
are pairwise disjoint. Here $2d_i$ means doubling one vector.
If $v+2d_i=v'+2d_j$ for $i\ne j$, then (4) gives
$\pi(v+d_{i+1})=\pi(v'+d_{j+1})$. Injectivity gives equality
without projection. But the last coordinates of $v,v'$ were
equal since $a_i=a_j$. This would give $a_{i+1}=a_{j+1}$,
a contradiction. Thus
$$
        |\mathcal V+\mathcal D+\mathcal D|
                            \ge|\mathcal I|\,|\mathcal V|.      \tag{6}
$$

For completeness, choose a nonempty $\mathcal V\subseteq\mathcal B$
minimizing $K=|\mathcal V+\mathcal D|/|\mathcal V|$.
The elementary minimum-growth argument of Petridis gives
$$
        |\mathcal V+\mathcal D+\mathcal D|\le K^2|\mathcal V|.
$$
Indeed add the translates of $\mathcal V$ by the elements of
$\mathcal D$ one at a time, and simultaneously the translates
of $\mathcal V+\mathcal D$ in the same order. If the next
translate of $\mathcal V$ by $d$ overlaps the previous union
in $\mathcal U+d$, then $\mathcal U+\mathcal D+d$ is already
in the second union. The new contributions are therefore
$|\mathcal V|-|\mathcal U|$ and at most
$K|\mathcal V|-|\mathcal U+\mathcal D|\le K(|\mathcal V|-|\mathcal U|)$.
Sum over the translates to get the bound.

By (5) and (6),
$$
 X^{\lambda/2-o(1)}\le K\le
      |\mathcal B+\mathcal D|/|\mathcal B|
          \ll X^{b+t-1+o(1)}.
$$
This contradicts (1). Greedy deletion now gives at least
$X^{1-\rho}/6$ disjoint choices for each fixed sufficiently
small $\rho>0$. Taking a maximum family proves the stated count.

## 4. The missing bit

Let $S=\sum_{i\ge1}2^{-i}\varphi(i)$. The identity
$$
                  P(y)+T(y)=(S-3/4)\sum_i y_i2^{i-2}
$$
shows $P(y)\ne0$ for large $X$ since the nonzero integer sum
of distinct signed powers has magnitude at least
$2^{\min\operatorname{supp}(y)-2}$ and $|T(y)|\le X$. For rational $S$, write
$S-3/4=2^d c/q$ with $c,q$ odd integers and $q>0$.
In either regime of Section 1 the integer $qT(y)$ is divisible
by $2^h$ and has magnitude less than $2^h$ for large $X$.
It follows that $T(y)=0$ exactly and
$$
                 v_2(P(y))=\min\operatorname{supp}(y)-2+d.
$$
Thus any occurrence of $m\le\lfloor .8X\rfloor$ at unbounded
scales would suffice for irrationality. If this occurs, the
[translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg X/\ln X$ depths
$K\in[X,1.03X]$, using positions $i-1-K$. The entering and
exit levels are both below the respective depths. In the
strict regime so is the interior level.

Conversely, if $S$ is irrational, the
[simultaneous visibility argument](strict-replacements.md#3-visibility-and-the-rational-obstruction)
applies without changes. It uses every integer scale and gives
unbounded scales on which **all** the vectors in either regime
have $m\le\lfloor .8X\rfloor$. The count of disjoint supports
then gives $\gg X/\ln X$ common depths with $X^{1-o(1)}$ vectors
of odd current pairing, by counting incidences. This leaves
visibility as the unresolved condition.

## 5. Finite tests

The [search](experiments/adjacent/returns/six.cpp) groups triples
by $W$ and the entering prefix modulo $2X$, then looks for two
disjoint triples close in their real tails. This searches directly
for (2), allowing arbitrary centers in the interval. We imposed
the stronger finite conditions $A(y)$ odd, $m\le .8X$ and
$0<|T(y)|<1/X$. The [independent check](experiments/adjacent/returns/six.py)
uses the finite columns at the indicated depth and 80 terms
with an integer remainder bound for the tails.

| $X$ | $K$ | Odd current pairing | $A(y)$ | Levels | Upper bound for $\lvert T(y)\rvert$ |
| ---: | ---: | ---: | ---: | --- | ---: |
| 128 | 128 | $-1$ | 35 | $9,1,11$ | 0.0049685451 |
| 256 | 259 | $-205$ | $-9$ | $10,1,12$ | 0.0034192979 |
| 512 | 513 | $-27$ | $-17$ | $12,1,14$ | 0.0002500402 |
| 1024 | 1024 | 355 | $-107$ | $12,1,14$ | 0.0008104337 |
| 2048 | 2049 | 703 | $-587$ | $13,1,15$ | 0.0000814150 |
| 4096 | 4100 | 1745 | 369 | $14,1,16$ | 0.0000206221 |

For example the last row has signs $+1$ on centers
$10194,10564,10820$ and $-1$ on $10062,10886,10974$.
Its normalized entering error is below $1.26\cdot10^{-9}$.
The table records one hit per scale, with no claim of optimality
or of visibility beyond the tested scales.

Run from the repository root. The search prints $X,K$ followed
by three positive centers and three negative centers per row.

~~~sh
c++ -O3 -std=c++17 experiments/adjacent/returns/six.cpp -o /tmp/erdos249-six
/tmp/erdos249-six
python3 -B experiments/adjacent/returns/six.py
~~~
