# Ternary witnesses for arbitrary cuts into weighted blocks

Let $a_n=\varphi(n)/2$ for $n\ge3$, $S=\sum_{n\ge1}\varphi(n)2^{-n}$ and $F_j(y)=\sum_n y_n a_{n+j}$. Given $0\le h<l\le K$, write
$$
 W_{h,l}(y)=\sum_{j=h+1}^l 2^{l-j} F_j(y).
$$

**Theorem.** Fix a positive integer $b$ and $\delta>0$. The following are equivalent.

* $S$ is irrational.
* At unbounded depths $K$, **every** partition $0=j_0<j_1<\cdots<j_b=K$ admits a vector $y_n\in\{-1,0,1\}$ supported on $K+3\le n\le (2+\delta)K$ such that
  $$
  F_0(y)\ \text{is odd},\qquad
  W_{j_{i-1},j_i}(y)=0\quad (1\le i\le b).
  \tag{1}
  $$

For example, at $b=2$ one can require
$$
 F_1(y)=0,\qquad \sum_{j=2}^K 2^{K-j}F_j(y)=0.
$$
The witness can depend on the cuts. The forward implication also works along any prescribed unbounded sequence of depths with bounded gaps. This extends [the single weighted equation](ternary-scalar.md). Section 6 allows all partitions into at most $(1/2-\epsilon)\log_2\log K$ blocks and takes $\delta=\exp(-\sqrt{\log K})$. For [equal blocks](growing-blocks.md) a different argument permits more cuts. Neither result proves irrationality.

The key ingredient is a sum over a Boolean cube of affine changes of index. Paired vertices cancel every coordinate except one chosen contribution at a prime multiple. This works for arbitrary distinct shifts, including adjacent ones.

## 1. A subset sum result for arbitrary shifts

Fix $d\ge1$ and any $0<a<b$. For a sufficiently large integer $Y$, choose any distinct integers $0\le j_0,\ldots,j_{d-1}\le Y$. Set $\Delta=(b-a)/5$, $c_1=a+\Delta$, $c_0=a+3\Delta$, and put
$$
 \mathcal M=\bigcup_{\sigma=0,1}
 \{m\in[c_\sigma Y,(c_\sigma+\Delta)Y]:m\equiv\sigma\pmod2\},\qquad
 v_m=(a_{m+j_i})_{0\le i<d}.
$$
The pairs $\{m-1,m\}$ for $m\in\mathcal M$ are disjoint and contained in $[aY,bY]$. For every choice of signs $\epsilon_m\in\{-1,1\}$ set $b_m=-\epsilon_m v_m$. We suppress dependence on the fixed interval endpoints $a,b$ throughout the proof of the lemma.

**Lemma.** There is a constant $C_d$ such that the subset sums of the $b_m$ contain every integer point $z\in\mathbb Z^d$ with
$$
 \left|z-\tfrac12\sum_{m\in\mathcal M}b_m\right|
 \le Y^2(\log Y)^{-C_d}.
 \tag{2}
$$
Here $|\cdot|$ is the Euclidean norm. In the proof write $L=\log Y$. All powers $L^{O_d(1)}$ may depend on $d$, uniformly in the shifts and signs.

We will use [Siegel–Walfisz, Theorem 11.5 of Kedlaya's notes](https://kskedlaya.org/ant/chapter-11.html). In particular, if $Y/L^{O_d(1)}\le X\ll Y$, a reduced class modulo $q\le L^{O_d(1)}$ contains $\gg X/(\varphi(q)\log X)$ primes in an interval of length $\gg X$ at scale $X$. This follows by choosing a sufficiently large fixed power saving in the logarithm. We also use [Linnik's least prime theorem](https://arxiv.org/abs/0906.2749) in Section 3.

## 2. Isolating a coordinate by the cube

For $\xi=(\xi_i)_{i<d}\in\mathbb R^d$ put $L_m=\xi\cdot v_m$. Let $|x|_*$ denote either ordinary absolute value or distance to the nearest integer, using the same convention throughout an inequality. For each $i$ we construct an integer $1\le B_i\le L^{O_d(1)}$ and a set $\mathcal P_i$ of at least $Y/L^{O_d(1)}$ distinct odd primes in $[Y/L^{O_d(1)},(b+1)Y]$ with
$$
 \sum_{\ell\in\mathcal P_i} |B_i\xi_i a_\ell|_*^2
 \le L^{O_d(1)}\sum_{m\in\mathcal M}|L_m|_*^2 .
 \tag{3}
$$

Let $P$ be the product of primes through $\max(2^d,d+1)$. Choose a prime $p\in[L^2,2L^2]$ dividing none of the nonzero differences $j_h-j_i$. This is possible by the prime number theorem, since the differences have $O_d(L)$ distinct prime divisors in total. For each vertex $v\in\{0,1\}^d$ define
$$
 e_v=p+P\sum_{h=0}^{d-1}2^h v_h,\qquad
 D=\prod_v e_v,\qquad m_v=D/e_v .
$$
The $e_v$ are pairwise coprime. They are coprime to $P$ and any prime dividing a difference would divide $P$ by the range of the binary sums. Every prime dividing $D$ exceeds $d+1$. All of $D,m_v$ are at most $L^{O_d(1)}$ for fixed $d$. The zero vertex is written $\mathbf0$, so $e_{\mathbf0}=p$.

Choose $0\le B<D$ by the Chinese remainder theorem such that
$$
 y_v=B-P\sum_{h=0}^{d-1}2^h v_h j_h\equiv0\pmod{e_v}
 \quad\text{for every }v.
$$
For an integer $n$ use the indices
$$
 M_v(n)=m_v n+y_v/e_v,\qquad A_{v,h}(n)=M_v(n)+j_h .
$$
For a fixed $h$ the argument $e_v A_{v,h}=Dn+y_v+e_v j_h$ is unchanged by flipping bit $h$. Pairing those vertices gives
$$
 \sum_v(-1)^{|v|}\sum_h\xi_h a_{e_v A_{v,h}}=0 ,
 \tag{4}
$$
where $|v|$ counts the ones. We take $n$ large enough that every argument is positive and at least three.

### 2.1. Making just one multiplication noncoprime

Fix the target $i$. As $p\mid B$, write
$$
 g=(m_{\mathbf0},B/p+j_i),\qquad
 r=m_{\mathbf0}/g,\qquad c=(B/p+j_i)/g,\qquad
 A_{\mathbf0,i}=g(rn+c).
$$
We have $(r,c)=1$ and $p\nmid m_{\mathbf0}$. Impose
$$
 rn+c\equiv p\pmod{p^2},\qquad rn+c\equiv1\pmod2.
$$
Both conditions fix a residue because $r$ is odd and coprime to $p$. At $p$ exactly the $i$-th argument of the zero vertex is divisible by $p$, by the choice of $p$.

For each prime $q\mid m_{\mathbf0}$ there is exactly one other vertex $v$ with $q\mid e_v$. Require
$$
 q\nmid A_{v,h}\quad(0\le h<d),\qquad q\nmid rn+c .
$$
The first requirements forbid at most $d$ residues of $n\bmod q$ since $q\nmid m_v$. The last forbids at most one since $(r,c)=1$. As $q>d+1$, we may select a residue. This fixes a progression of $n$ modulo $2p^2\operatorname{rad}(m_{\mathbf0})$, where $\operatorname{rad}$ is the product of distinct prime factors. Then
$$
 \ell=(rn+c)/p
$$
runs through a reduced progression modulo $2pr\operatorname{rad}(m_{\mathbf0})$. Indeed $\ell$ is odd, is one modulo $p$, and is coprime to $m_{\mathbf0}$.

### 2.2. The two parity bands and the surviving term

Choose $\sigma\in\{0,1\}$ congruent to $1-j_i$ modulo two. Take
$$
 (c_\sigma+\Delta/3)Y\le m_{\mathbf0}n\le(c_\sigma+2\Delta/3)Y .
$$
For large $Y$ all $M_v(n)$ lie in $[c_\sigma Y,(c_\sigma+\Delta)Y]$. In fact $m_v/m_{\mathbf0}=p/e_v=1+o_d(1)$ and
$|y_v/e_v|\le m_v+P2^d Y/p=o_d(Y)$. They all have the same parity since $m_v,e_v$ are odd and $y_v\equiv B\bmod2$. As $M_{\mathbf0}+j_i=g p\ell$ is odd, they all belong to $\mathcal M$.

The interval for $\ell$ has length $\Delta Y/(3gp)$ and endpoints of order $Y/(gp)$ since $A_{\mathbf0,i}\asymp Y$. Siegel–Walfisz therefore gives a set $\mathcal P_i$ of primes as required. For each such $\ell$ the integer $n$ is uniquely determined.

Except at $(\mathbf0,i)$ we have $a_{e_v A_{v,h}}=\varphi(e_v)a_{A_{v,h}}$. At the exceptional position $a_{p A_{\mathbf0,i}}=p a_{A_{\mathbf0,i}}$ since $p\mid A_{\mathbf0,i}$. Substitution in (4) gives
$$
 \sum_v(-1)^{|v|}\varphi(e_v)L_{M_v(n)}
 =-\xi_i a_{A_{\mathbf0,i}}
 =-\xi_i\underbrace{(p-1)\varphi(g)}_{B_i}\,a_\ell ,
$$
since $g,p,\ell$ are pairwise coprime. The weights are integers of size $L^{O_d(1)}$, and $M_v(n)$ is injective in $n$ for each $v$. The triangle inequality and Cauchy–Schwarz prove (3) in both conventions.

## 3. Removing rational frequencies

First use (3) over the reals. Since $a_\ell=(\ell-1)/2$ for prime $\ell$, the Gram matrix $G=\sum_m b_m b_m^{\mathsf T}$ satisfies
$$
 Y^3 L^{-O_d(1)} I\ \le\ G\ \le\ O_d(Y^3)I .
 \tag{5}
$$
The lower bound follows by choosing a largest coordinate of any $\xi$ in (3), and the upper bound is immediate.

Let $\|x\|$ denote distance to the nearest integer. Suppose $\xi\in[-1/2,1/2]^d$ satisfies
$$
 \mathcal E(\xi)=\sum_{m\in\mathcal M}\|\xi\cdot b_m\|^2\le L^2 .
$$
We claim
$$
 |\xi|\le Y^{-3/2}L^{O_d(1)} .
 \tag{6}
$$
For each $i$, put $\theta=B_i\xi_i$. By (3) there are at least $Y/L^{O_d(1)}$ distinct positive integers $u=(\ell-1)/2\ll Y$ with
$$
 \|\theta u\|\le\eta=Y^{-1/2}L^{C'_d}
$$
on choosing $C'_d$ large enough. Indeed the count failing this bound is at most $L^{O_d(1)}/\eta^2$. Two good integers have difference $1\le h\le L^{O_d(1)}$, so $\theta=b'/h+\delta$ for an integer $b'$ with $|h\delta|\le2\eta$. If $\delta\ne0$ then $\|h\delta u\|\le h\eta$ for all the good integers. The number of such integers up to $(b+1)Y$ is
$$
 O\big((Y|h\delta|+1)(1+\eta/|\delta|)\big)
 =O(Yh\eta+1+\eta/|\delta|).
$$
This counts possible nearest integers and the interval at each. The first two terms are negligible compared with the number of good integers. Thus $|\delta|\le Y^{-3/2}L^{O_d(1)}$, also true when $\delta=0$. Dividing by $B_i$ and taking a common denominator across the fixed number of coordinates gives
$$
 \xi_i=b_i'/Q+O(Y^{-3/2}L^{O_d(1)}),\qquad
 1\le Q\le L^{O_d(1)},\quad b_i'\in\mathbb Z .
 \tag{7}
$$

Suppose some $Q\nmid b_i'$. For every $h\ne i$ choose a distinct prime $q_h\equiv1\bmod 2Q$ of size $L^{O_d(1)}$ with $q_h\nmid j_h-j_i$. To justify this uniformly, choose an auxiliary prime $s\in[L^2,2L^2]$ coprime to $2Q$. For each nonzero residue modulo $s$, impose it together with $1\bmod 2Q$. Linnik's theorem gives a prime $\ll(2Qs)^{O(1)}$ in each of these distinct reduced classes. Only $O_d(L)$ primes divide the nonzero differences, so there are enough choices.

Now take $\sigma\equiv1-j_i\bmod 2$ in $\{0,1\}$ and $m$ in the band $[c_\sigma Y,(c_\sigma+\Delta)Y]$ with $P'=m+j_i$ prime satisfying
$$
 P'\equiv-1\pmod{2Q},\qquad P'\equiv j_i-j_h\pmod{q_h}\quad(h\ne i).
$$
These form one reduced class of modulus $L^{O_d(1)}$. Siegel–Walfisz supplies at least $Y/L^{O_d(1)}$ such $m$, and their parity places them in $\mathcal M$. We have $a_{P'}\equiv-1\bmod Q$ and $Q\mid a_{m+j_h}$ for $h\ne i$ by the factor $q_h-1$ in the totient. By (7), $\|\xi\cdot b_m\|\ge 1/(2Q)$ for large $Y$. This contradicts $\mathcal E(\xi)\le L^2$. Hence every $b_i'/Q$ is integral, and (6) follows from the chosen fundamental domain.

## 4. Exact subset sums

We finish the lemma by the Fourier argument of [the two-coordinate case](ternary-scalar.md#13-exact-integer-adjustment). For $z$ as in (2), put $t=z-\tfrac12\sum_m b_m$ and
$$
 p_m=\tfrac12+b_m^{\mathsf T}G^{-1}t .
$$
By (5) and $|b_m|\ll_d Y$, a sufficiently large $C_d$ ensures $1/4\le p_m\le3/4$. Also $\sum_m p_m b_m=z$. For independent Bernoulli variables $X_m$ of these means, the probability of $\sum_m X_m b_m=z$ equals
$$
 \int_{[-1/2,1/2]^d}\prod_{m\in\mathcal M}
 \mathbb E\,e\big((X_m-p_m)\,\xi\cdot b_m\big)\,d\xi ,
 \qquad e(t)=\exp(2\pi i t).
$$
Each factor has squared modulus $1-4p_m(1-p_m)\sin^2(\pi\xi\cdot b_m)$, so the product has modulus at most $\exp(-c\mathcal E(\xi))$ with $c>0$ absolute. The part with $\mathcal E>L^2$ is negligible compared with $Y^{-3d/2}$. On the remaining set (6) gives $|\xi\cdot b_m|\le Y^{-1/2}L^{O_d(1)}$, and Taylor expansion gives the product as
$$
 \exp\left(-2\pi^2\sum_m p_m(1-p_m)(\xi\cdot b_m)^2
       +O(Y^{-1/2}L^{O_d(1)})\right).
$$
The error bounds the sum of the absolute cubic remainders and tends to zero. The real part is positive throughout this set, and bounded below by a positive constant on $|\xi|\le c_d Y^{-3/2}$ by (5). This ball lies in the set for large $Y$. The probability is therefore positive, proving (2).

## 5. One adjustment for each cut

Return to the notation of (1) with $b$ the number of blocks and put $d=b+1$. Let $B=K+3$, $Y=K$, and use the lemma on the interval $[2K,(2+\delta)K]$ with shifts $j_0,\ldots,j_b$. Put
$$
 s_n=\sum_{r\ge1}2^{-r}a_{n+r},\qquad
 z_n=\tfrac12(a_n+s_n)\equiv 2^{n-2}S\pmod1\quad(n\ge4).
$$
The congruence follows by expanding $2^{n-2}S$ and using that $\varphi(n-1)$ is even. On the pairs $(m-1,m)$ set the initial digits of $y$ to $(\epsilon_m,0)$. Select the signs so that
$$
 \left|\sum_{m\in\mathcal M}\epsilon_m
 \left((s_{m-1+j_i})_{i<d}-\tfrac12 v_m\right)\right|\ll_d Y .
 \tag{8}
$$
Indeed these vectors have norm $O_d(Y)$. Start with coefficients zero in $[-1,1]$ and move along real dependences of the interior vectors, keeping the sum zero and reaching an endpoint each time. Round the at most $d$ remaining interior coefficients to signs.

Suppose $S$ is irrational. By [Section 4 of the single-block proof](ternary-scalar.md#4-only-k-free-digits-are-needed-at-unbounded-depths), at infinitely many depths in the prescribed bounded-gap sequence the points
$$
 2^{K+1}U S\bmod1,\qquad 0\le U<2^K,\quad U\in\mathbb Z,
$$
come within $O(K2^{-K})$ of every point of the circle. This property is independent of the cuts and signs. After fixing (8) choose $U$ so that representing it by signed binary digits of $y$ starting at $B$ gives
$$
 2\sum_n y_n z_n=2k+1+\tau,\qquad |\tau|\ll K2^{-K}
 \tag{9}
$$
for an integer $k$, using $2^{B-2}=2^{K+1}$. Take all unused digits zero.

The signed representation on $[B,B+K]$ can have
$$
 \left|\sum_{n=B}^{B+K}y_n (s_{n+j_i})_{i<d}\right|\ll_d K^{3/2}.
 \tag{10}
$$
As in the same section, scan the $K$ bits of $U$ with an incoming carry initially zero. For even bit plus carry use digit zero, and for odd bit plus carry use equiprobable signs. Pass half the difference to the next bit and append the final carry. This preserves $U$ and keeps each carry zero or one. The first $K$ signed digits have conditional mean zero, so the expected squared norm before the final digit is $O_d(K^3)$. The last digit adds $O_d(K)$ to the norm. This proves (10) and preserves (9).

Define the integer targets
$$
 x=F_0(y)-(2k+1),\qquad x_j=2^j x+W_{0,j}(y),\qquad W_{0,0}=0 .
$$
By (9) and $W_{0,j}(y)=2^j\sum_n y_n s_n-\sum_n y_n s_{n+j}$,
$$
 x_j=-\sum_n y_n s_{n+j}+2^j\tau .
$$
Thus (8) and (10) place $(x_{j_i})_{i<d}$ within $O_d(Y+K^{3/2})$ of $-\tfrac12\sum_m\epsilon_m v_m$. This is within the radius (2) for large $K$, even with its power of $\log Y$ lost.

Take a subset realizing these targets and set $u_{m-1}=-\epsilon_m$ on the selected pairs, zero elsewhere. Then $F_{j_i+1}(u)=x_{j_i}$. Let $(Du)_{n+1}=u_n$ and replace $y$ by $y'=y+2u-Du$. Each selected pair becomes $(-\epsilon_m,\epsilon_m)$, so all digits remain ternary. We have
$$
 F_0(y')\equiv F_0(y)-x\equiv1\pmod2,\qquad
 W_{0,j_i}(y')=W_{0,j_i}(y)+2^{j_i}x-x_{j_i}=0 .
$$
Subtracting the appropriate powers of two times the preceding prefixes gives (1). The free digits end at $2K+3$, and the pairs start at least $\delta K/5-1$ beyond $2K$, so these supports are disjoint.

Conversely (1) gives $W_{0,K}(y)=0$ by combining all the blocks. If $S$ were rational with odd denominator part $q$, then $q\sum_n y_n z_n$ would be integral for large $K$. Hence $q\sum_n y_n s_n$ would be an odd integer. But its absolute value equals
$q2^{-K}|\sum_n y_n s_{n+K}|\ll qK^2 2^{-K}<1$, a contradiction. This completes the equivalence.

## 6. A growing number of arbitrary cuts

Fix $0<\epsilon<1/2$. The equivalence at the beginning holds with
$$
 \delta=\exp(-\sqrt{\log K})
$$
and with the requirement that **all** partitions into $1\le b\le (1/2-\epsilon)\log_2\log K$ blocks admit witnesses at each of the unbounded depths. Again the choices are separate for each partition. We detail the uniform estimates because the prime moduli grow with the dimension.

### 6.1. Size of the cube and the prime progressions

In the subset sum lemma take $L=\log Y$ and
$$
 1\le d\le1+(1/2-\epsilon)\log_2 L,\qquad
 T=\exp(L^{1-\epsilon}).
$$
Allow the two interval endpoints $a,b$ there to stay in a fixed compact subinterval of $(0,\infty)$ with $b-a\ge\exp(-\sqrt L)$. We prove that the radius in (2) can be taken to be $Y^{7/4}$, uniformly. Notice that $T^{O(d^2)}=Y^{o(1)}$.

Use the same cube, now choosing $p$ between $\exp(2\sqrt L)$ and $2\exp(2\sqrt L)$ avoiding the $O(d^2 L)$ prime divisors of the nonzero shift differences. Since $\log P=O(d2^d)=o(\sqrt L)$ even by the factorial bound, we have
$$
 \log D\ll 2^d\sqrt L\ll L^{1-\epsilon},\qquad
 P2^d/p=\exp((-2+o(1))\sqrt L)=o(\Delta).
$$
In particular $D\le T^{O(1)}$, and the slope and additive errors in Section 2.2 are $o(\Delta Y)$ in the indices. All the congruences of Section 2.1 are unchanged. The modulus for $\ell$ and the factor $B_i$ are at most $T^{O(1)}$, and the interval for $\ell$ has length at least $Y/T^{O(1)}$.

We use the prime estimate from [Section 3 of the growing equal-block proof](growing-blocks.md#3-small-energy-forces-small-frequencies), with an explicit account of the losses. For any $V=T^{O(d^2)}$ tending to infinity, if $q\le V$, $Y/V\le h\le x\ll Y$, then any reduced class modulo $q$ contains
$$
 \gg \frac{h}{q^{3/2}\log Y}
 \tag{11}
$$
primes in $(x-h,x]$, for large $Y$. We can halve $h$ first to ensure $x-h\ge x/2$, and for $q=1$ use the odd class modulo two. Indeed [Thorner and Zaman, Theorem 1.1 and (1.2)](https://arxiv.org/pdf/2108.10878v2#page=1) give a main term $\lambda h/\varphi(q)$ for the log-weighted count. Without an exceptional zero $\lambda=1$. Otherwise $1-\beta_1\gg q^{-1/2}$ and the average defining $\lambda$ is at least a constant times $q^{-1/2}$ since $t\ge x/2$ there. Thus the main term is $x^{1+o(1)}$, above $x^{32/37+1/20}$. The denominator in their error exponent is $o(\log x)$ since $\log q$ and $\log(x/h)$ are $o(\log x)$, so the relative error tends to zero. This proves (11).

Consequently $\mathcal P_i$ contains at least $Y/T^{O(1)}$ primes, each $\ge Y/T^{O(1)}$. Equation (3) holds with $T^{O(1)}$ on the right in place of the logarithmic power, since the number of vertices and maximum coefficient are both $\le T^{O(1)}$. In particular (5) holds with eigenvalues between $Y^3/T^{O(1)}$ and $Y^3 T^{O(1)}$.

### 6.2. Rational approximation and the final adjustment

On $\mathcal E(\xi)\le dL^2$ the prime argument of Section 3 gives at least $Y/T^{O(1)}$ good values $u$ for each $i$, now with $\eta=Y^{-1/2}T^{C'}$ for a sufficiently large fixed $C'$. The difference $h$ of two such values can be taken $\le T^{O(1)}$, and the same count gives a rational approximation to $\xi_i$ with denominator $\le T^{O(1)}$ and error $\le Y^{-3/2}T^{O(1)}$. The common denominator $Q$ in (7) is therefore at most $T^{O(d)}$.

For the isolated primes of Section 3 one can still choose $s\in[L^2,2L^2]$ coprime to $2Q$, since $\log Q=o(L)$. We need to avoid at most $O(d^2 L)$ prime divisors of differences, fewer than the $s-1$ candidate primes. Linnik's theorem gives each auxiliary $q_h\le T^{O(d)}$, so the final modulus $2Q\prod_{h\ne i}q_h$ is at most $T^{O(d^2)}$. Equation (11) supplies $Y^{1-o(1)}$ centers. A nonintegral rational coordinate in (7) would cost at least $Y^{1-o(1)}/(4Q^2)>dL^2$ in energy, since the total approximation error in each row is $Y^{-1/2+o(1)}$. Hence $|\xi|\le Y^{-3/2+o(1)}$ on the small-energy set.

The Fourier proof in Section 4 now applies as in [the growing-dimensional inversion](growing-blocks.md#5-exact-adjustment-and-uniformity). At radius $Y^{7/4}$ the probabilities differ from $1/2$ by at most $Y^{-1/4+o(1)}$ by the eigenvalue bound. On $\mathcal E\le dL^2$ the absolute cubic remainders sum to $Y^{-1/2+o(1)}$ and the real part of the integrand is positive. It is at least $1/2$ on $[-Y^{-2},Y^{-2}]^d$, where the sum of squared arguments is $Y^{-1+o(1)}$ or less. The contribution from outside the small-energy set is at most $\exp(-c d L^2)$, negligible compared with $(2Y^{-2})^d$. This proves the asserted subset sum radius.

Use $Y=K$ and the interval $[2K,(2+\delta)K]$ in Section 5. Its first band starts at $2K+\delta K/5$, still above $2K+4$ for large $K$. Rounding at most $d$ coefficients costs $O(d^{3/2}K)$ in (8). The signed-digit bound (10) is $O(\sqrt d\,K^{3/2})$ by the same second moment. Including $2^j\tau$ costs $O(\sqrt d\,K)$. Their sum is less than $K^{7/4}$ for large $K$, proving the claimed equivalence for all these partitions.

### 6.3. Translating the witness support

The subset sum result needs only the two disjoint parity bands inside the prescribed interval. The witness construction additionally uses $K+1$ free digit positions. In particular it works on any fixed $[aK,bK]$ with $0<a$ and $b-a>1$, including the growing range of cuts. To see this, begin the free digits at $B_K=\lceil aK\rceil$ and put the pairs inside $[(a+1+\eta)K,bK]$ for some fixed $0<\eta<b-a-1$.

The grid argument then uses $x_K=2^{B_K-2}S$. Choose reduced $p_K/q_K$ with $1\le q_K\le2^K$ and $|q_K x_K-p_K|<2^{-K}$. At depths with $q_K\ge2^K/K$ the points $U x_K$ for $0\le U<2^K$ approximate every target modulo one within $O(K2^{-K})$. If this fails eventually along the prescribed bounded-gap sequence, two successive depths $K,K'$ have bounded $K'-K$ and $B_{K'}-B_K$, so
$$
 |2^{B_{K'}-B_K}p_K q_{K'}-p_{K'}q_K|
 <2^{B_{K'}-B_K-K}q_{K'}+2^{-K'}q_K=O(1/K).
$$
The integer vanishes, forcing the rational numbers $p_K/(2^{B_K-2}q_K)$ to be eventually constant with limit $S$. This contradicts irrationality. All subsequent steps use just the size $O(K)$ of the indices and the separation of the pairs from the free digits. The converse still applies since $B_K\to\infty$.
