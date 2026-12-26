# An interior band together with both ends of each totient

The [two-end construction](edge-bits.md) allows a high block and a low block. We can also keep consecutive bits **in the middle**, with their full place values. For example the series is irrational if on $2^m\le n<2^{m+1}$ we retain

* the top $1+\lfloor m^{1/3}\rfloor$ bits of $\varphi(n)$, including leading zeros,
* the two bits at $\lfloor m/4\rfloor$ and $\lfloor m/4\rfloor+1$, and
* the bottom $\lfloor\sqrt m/3\rfloor$ bits.

The units bit is numbered zero. For the finitely many small blocks with overlaps use any convention that gives integer coefficients. The proof prescribes enough low divisibility to leave a short **missing arc** for the contribution of the middle band. Independent changes of the high floors move that arc around the whole circle. We do not need prime centers or independence of the retained bits.

## 1. Result

Write $m=\lfloor\log_2 n\rfloor$, $\theta=.4736$. Consider the series
$$
 S_* = \sum_{n\ge1} 2^{-n}
 \left(
  2^{m-k}\left\lfloor\frac{\varphi(n)}{2^{m-k}}\right\rfloor
       + 2^j b_n + w_n
 \right),
 \qquad k=k_m,\quad j=j_m,\quad r=r_m.
$$
The desired middle band has
$$
 b_n=\left\lfloor\varphi(n)/2^j\right\rfloor\bmod 2^r .
$$
In fact we allow any integers $0\le b_n<2^r$ such that for $1\le s\le r$
$$
        2^{j+s}\mid\varphi(n)\quad\Longrightarrow\quad 2^s\mid b_n.
                                                        \tag{1}
$$
Thus one may delete arbitrary bits of the band, even differently at each index. For the low contribution allow any integers
$$
 |w_n|\le 2^{\lambda\sqrt{m+1}},\qquad
 v_2(w_n)\ge v_2(\varphi(n)),\qquad v_2(0)=+\infty
$$
with $\lambda\ge0$ fixed.

**Theorem.** Fix $0<\eta<1$. There is a $\delta=\delta(\eta)>0$ with the following property. Suppose that on infinitely many blocks, with $k\to\infty$, we have $1\le r\le k\le\delta\sqrt m$, $0\le j\le m-k-r$ and
$$
 j+r+\frac{1}{\theta}\left(\frac{\lambda^2 m}{2}
             +(r-1)j+\frac{r(r-1)}2\right)\le (1-\eta)m .       \tag{2}
$$
Assume the displayed coefficient conditions on these blocks. On every other block any integer coefficients of size $O(n)$ are allowed. Then $S_*$ is irrational.

More precisely, for each sufficiently large indicated block let $X=2^m$. There is one class modulo $\operatorname{lcm}(1,\ldots,k)$ with the following property. For any prescribed phase $z\in\mathbb R/\mathbb Z$, at least $X^{\eta/3}$ integers $N$ in that class in $[1.3X,1.7X]$ satisfy
$$
        \|2^N S_*-z\|\ge 2^{-r-2}                               \tag{3}
$$
Here $\|\cdot\|$ is distance to the nearest integer. For a rational number, $2^N$ times that number modulo one is eventually periodic, with period dividing this least common multiple for large $k$. This proves the irrationality conclusion from (3).

For $j/m\to\alpha$ and fixed $r$, the strict cost condition is
$$
    \alpha(1+(r-1)/\theta)+\lambda^2/(2\theta)<1.
$$
In particular one can keep a single bit at any fixed fraction $0<\alpha<1$ with both end blocks growing like small multiples of $\sqrt m$. One can also take $j=\lfloor m^{2/3}\rfloor$, $r=\lfloor m^{1/3}/4\rfloor$, $k=\lfloor m^{1/3}\rfloor$ and $\lambda=1/3$.

## 2. The arc left by the low and middle terms

Put $K=\lceil\lambda\sqrt{m+1}\rceil+r+10$, $H=k+r+10$, $d=H+\lceil\log_2 m\rceil$ and $y=2^{8d}$. We impose
$$
 \begin{aligned}
  2^i&\mid\varphi(N+i) &&(1\le i\le K),\\
  2^{j+s}&\mid\varphi(N+j+s) &&(1\le s\le r).
 \end{aligned}                                                \tag{4}
$$
The scaled low terms through $N+K$ are integral. The rest in this block cost at most $2^{-r-10}$ in absolute value. Similarly all middle terms through $N+j+r$ are integral by (1). The remaining middle sum in this block lies in
$$
    \left[0,(2^r-1)\sum_{s>r}2^{-s}\right]=[0,1-2^{-r}].       \tag{5}
$$
For the high terms only the slots
$$
 U_i=N+m-k+i,\quad 1\le i\le H,\qquad
 Z(N)=\sum_{i=1}^H2^{-i}\left\lfloor2^k\varphi(U_i)/X\right\rfloor
$$
are needed. The earlier terms are integral after scaling and the later high terms in this block cost at most $2^{k+1-H}=2^{-r-9}$. The whole contribution from later blocks is $O(X2^{-.3X})$. All estimates apply throughout our interval of $N$ for large $m$. Consequently
$$
       2^N S_*\in Z(N)+[0,1-2^{-r}]+[-2^{-r-7},2^{-r-7}]
                            \pmod1 .                            \tag{6}
$$

For the last slot of the middle prescription take $N\equiv-j-r\pmod{2^{j+r+1}}$. This works by the prime-power formula for $\varphi$. Extend this residue to modulus $2^{\max(j+r+1,\lceil\log_2(40H)\rceil)}$ and take $N\equiv0$ modulo the odd part of $\operatorname{lcm}(1,\ldots,40H)$. These choices fix our common class and the small prime factors needed later.

For each remaining distinct offset $v$ in (4), use one different odd prime $p_v>y$ with
$$
             2^v\mid p_v-1,\qquad \log_2 p_v\le a(v+5d)
$$
and set $N\equiv-v\pmod{p_v}$. Here $a>1/\theta$ is sufficiently close to $1/\theta$ in terms of $\eta$. Indeed [Harman's bound in the power-of-two case](harman.md#1-the-prime-input-including-powers-of-two) with modulus $2^{v+5d}$, class one and upper limit $2^{a(v+5d)}$ gives such a prime even in its restricted range (3). Its lower endpoint exceeds $y$ since $5a>10$ and $v+5d=O(m)$. The prime supplies exceed the number of choices needed. All offsets are positive and (4) follows even in case of overlaps.

The modulus $M$ so far satisfies
$$
 \log_2 M\le j+r+a\left(K(K+1)/2+(r-1)j+r(r-1)/2\right)
                +O((K+r+1)d+d\log d).
$$
By (2), $\lambda\le1$. Choosing $a$ first and then $\delta$ sufficiently small gives $M\le X^{1-3\eta/4}$ eventually. In particular the contributions $O(\sqrt m(k+\log m))$ are affordable.

## 3. Moving the high contribution

The fixed residues determine
$$
   R_i=\prod_{p\le40H,\ p\mid U_i}(1-1/p),
   \qquad (40H)^{-1}\le R_i\le1.
$$
The lower bound follows by including every integer factor in the telescoping product. Choose an interval $J\subset [1.4,1.6]$ of length $\gg 2^{-k}/H$ such that throughout $J$
$$
              \|2^k R_i u\|\gg H^{-2}\qquad(1\le i\le H).
$$
Indeed start on a subinterval of length $2^{-k-1}$. Each affine function crosses at most one integer there. Take the middle half of a longest remaining piece, which also keeps away from crossings just outside the starting interval. Write $u_0$ for the midpoint of $J$ and shorten $J$ by a fixed factor if necessary so that each function varies by at most $1/16$.

For $1\le i\le r+3$ choose distinct primes $q_i$ such that
$$
 \left|\frac{2^k R_i u_0}{q_i}
   -\left(\{2^k R_i u_0\}+\tfrac12\right)\right|<1/16.
$$
Here $\{\cdot\}$ denotes fractional part. These are intervals of fixed relative length at scales between constant multiples of $2^k/H$ and $2^k$. By the prime number theorem they have more than $H$ choices each, with $40H<q_i<y$ eventually since $H=O(k)$.

For any word $(\epsilon_1,\ldots,\epsilon_{r+3})\in\{0,1\}^{r+3}$, take $U_i\equiv0\bmod q_i$ if $\epsilon_i=1$. Otherwise pick one residue of $N$ modulo $q_i$ avoiding all $H$ slots. A prime hitting $U_i$ cannot hit any other slot. Extend $\epsilon_i=0$ for $r+3<i\le H$. Exclude all remaining primes in $(40H,y]$ from every $U_i$.

For $u=N/X\in J$ satisfying these rules, multiplicativity gives
$$
 \frac{2^k\varphi(U_i)}{X}
 = 2^k R_i u - \epsilon_i \frac{2^k R_i u}{q_i}
                         +O\left(2^k m/y+2^k m/X\right)
$$
with the second term omitted for $i>r+3$. Indeed only $O(m)$ prime factors above $y$ were ignored. The error is $o(H^{-2})$. Each indicated subtraction decreases the floor by exactly one, by the choice of $q_i$ and the variation bound on $J$. Without subtraction the original floor is unchanged. Thus for a common constant $Z_0$ we have
$$
              Z(N)= Z_0-\sum_{i=1}^{r+3}2^{-i}\epsilon_i.        \tag{7}
$$
Choose the word placing $Z(N)-2^{-r-1}$ within $2^{-r-4}$ of $z$ modulo one. This places $z$ near the midpoint of the missing arc in (5). By (6) the asserted bound (3) follows.

## 4. The count and the full phase

The extra congruences modulo the $q_i$ cost $O(k^2)$ bits. Since $|J|\gg2^{-k}/H$, on decreasing $\delta$ the number $Z$ of candidates in $XJ$ before exclusions exceeds $X^{\eta/2}$. The [relative sieve for high floors](edge-bits.md#4-finding-both-centers) applies to the remaining primes. Specifically each such prime $p$ forbids $H<p/2$ roots in our progression. Group primes in $(y^{2^{-i-1}},y^{2^{-i}}]$ and intersect with the remaining set. The independent mean of hits in each group is $O(H)=O(d)$ by Mertens' estimate. As in the linked proof, even Bonferroni cutoffs $\asymp d$ with a sufficiently large constant give a lower count
$$
 Z(1-o(1))\prod_p(1-H/p)-O(\exp(Cd^2)).
$$
Indeed the next factorial moment per group is at most $e^{-d}$ times its independent survival probability. The number of groups is $O(\log d)$, and the expanded terms cost at most one each by CRT, with logarithmic count $O(d\sum_i 2^{-i}\ln y+d(\ln d)^2)=O(d^2)$. The survival product is at least $\exp(-O(d\ln d))$. Decrease $\delta$ once more to make $\exp(Cd^2)\le X^{\eta/4}$ eventually. This proves the count in (3), uniformly in the word.

For the original totients, let $D=S-S_*$ be the series of the omitted bits when using disjoint masks. If $S$ is rational then for every large block under consideration, taking $z$ to be its common scaled residue forces
$$
                 \|2^N D\|\ge 2^{-r-2}
$$
at all the starts counted for that choice of $z$. Even unconditionally the same starts cannot have both $\|2^N S-z\|$ and $\|2^N D\|$ below $2^{-r-3}$. The construction controls an interior band of real totient digits, but leaves the other omitted bits free to supply this discrepancy. It does not prove irrationality of $S$.

## 5. Longer periods

If $k\ge2\log_2 m$, one may include a prescribed period $D_0\le X^{\eta/8}$ in the common modulus, keeping (3) with at least $X^{\eta/4}$ starts. Indeed extend the class modulo $M$ to one modulo $[M,D_0]$. At every new prime in $(40H,y]$ choose the extension avoiding all $H$ slots. These primes then need no sieving. Choose the $q_i$ away from $D_0$. This costs at most $m$ candidates per interval, whereas each interval supplies $\gg2^k/(Hk)\gg m^2/(\log m)^2$ candidates by $k\ge2\log_2 m$ and $H=O(k)$. The progression retains at least $\tfrac12 X^{3\eta/8}$ members before the sieve, which suffices for Section 4.

In particular every rational $a/b$ with $1\le b\le X^{\eta/8}$ obeys
$$
                       |S_*-a/b|>2^{-2X}.
$$
Take for $D_0$ the order of two modulo the odd part of $b$, using one if this part is one. On the common class the phase $2^N a/b$ is constant modulo one, while $2^{1.7X-2X}<2^{-r-2}$. This also excludes agreement of the binary digits at positions $X$ through $2X$ with any word of period at most $X^{\eta/8}$. Indeed at a fixed residue of $N$ modulo that period the first $\lfloor .29X\rfloor$ digits of $\{2^N S_*\}$ would agree for all the tested starts.
