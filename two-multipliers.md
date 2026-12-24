# Exact adjacent recovery with two prime multiples

Let
$$
 H(n)=\varphi(n)+\varphi(n+1)-2\varphi(n-1).
$$
Thus $H(n)$ here is twice the weighted sum in
[adjacent recovery](adjacent-recovery.md). The condition $H(n)=0$
gives an exact return. If all three totients coincide, the strict
intermediate drop is impossible.

Fix two of the three indices $i\in\{-1,0,1\}$ and write
$n+i=m_i p_i$ at these two indices, with $p_i$ prime and $m_i\le M$.
The third index $j$ is unrestricted. Put $L=\ln X$ and $B=\ln L$.

* For fixed multipliers, the number of solutions of $H(n)=0$ in
  $[X,2X]$ is $O_{m_i}(\sqrt X B^2/L^{.043})$. Even allowing all
  $M=X^{o(1)}$ gives at most $X^{1/2+o(1)}$ solutions.
* If both multipliers are powers of
  two including one and $M\le L$, all solutions for
  sufficiently large $X$ have
  $n-1=2p$, $n+1=4q$ and all three totients equal.
* More generally the unrestricted argument must have at least
  $(1-o(1))\log_2 L$ distinct prime factors for $M=L^{O(1)}$.
  This also gives a necessary $2$-adic congruence test for any
  fixed multipliers.

The divisor argument sharpens the exceptional-set estimate in the
[related affine reduction](return-obstructions.md#3-the-remaining-cofactor-is-usually-a-third-prime-hit)
for this particular adjacent equation.

## 1. No zero slope difference

Write $y=n+j$, $f(u)=\varphi(u)/u$ and
$(w_{-1},w_0,w_1)=(-2,1,1)$. Assume $1\le M\le X^{1/16}$
so $p_i>M$ and $p_i>3$ for large $X$. Since
$\varphi(n+i)=f(m_i)(y+i-j-m_i)$, the equation is
$$
 a\varphi(y)=by+d,\qquad
 a=|w_j|\prod_{i\ne j}m_i,\qquad
 \frac ba=-\sum_{i\ne j}\frac{w_i}{w_j} f(m_i),\qquad
 \frac da=\sum_{i\ne j}\frac{w_i}{w_j}f(m_i)(m_i+j-i).                 \tag{1}
$$
All three coefficients are integers with $a\ll M^2$ and
$|d|\ll a M$. We have $b>0$ for solutions at large $X$ by
$\varphi(y)\gg\sqrt y$.

For every $u\mid y$ with the same parity as $y$,
$$
                    a\varphi(u)-bu\ne0.                              \tag{2}
$$
Indeed, suppose $w_j f(u)+\sum_{i\ne j}w_i f(m_i)=0$.
If any of these arguments has an odd prime divisor, consider
the largest such prime $r$. It divides just one argument since
the indices differ by at most two. It survives in the reduced
denominator of that term, as it divides none of the numerator
factors $p-1$ or the weight. This is impossible. Otherwise the
three $f$ values are $1$ at odd positions and $1/2$ at even
positions, again giving a nonzero weighted sum.

Taking $u=y$ shows $d\ne0$. Also
$$
              y/\operatorname{rad}(y)\mid\gcd(y,\varphi(y))\mid d .   \tag{3}
$$

## 2. Divisors at every scale

Let $s=\omega(y)$ count the distinct prime divisors and put
$D=2+as+|d|$. List the prime factors of $y$ in increasing order
with repetitions. For each prime $p$ on the list let $u$ be the
product before that occurrence. Then
$$
                            p\le Du .                                 \tag{4}
$$
For the first factor $2$ this is immediate. Otherwise $u$ has
the parity of $y$ and by (1) and (2)
$$
 1\le |a\varphi(u)-bu|
     \le au\big(f(u)-f(y)\big)+|d|u/y
     \le (as+|d|)u/p .
$$
Here each Euler factor still to be inserted changes the product by
at most $1/p$.

It follows that for any $1\le U\le y$ there is a divisor in
$[U/D,U]$. Indeed the divisors of every successive product have
consecutive ratios at most $D$. In adjoining a factor $p$ to $u$,
take the union of the old divisor set and its multiple by $p$.
The two ranges overlap or their gap ratio is at most $p/u\le D$.

Grouping repeated primes gives a second consequence. If $u_i$
is the product through the first $i$ distinct prime powers, then
$u_i\le D|d|u_{i-1}^2$ by (3) and (4). Thus
$$
                \ln y\le (2^s-1)\ln(D|d|).                            \tag{5}
$$
For $M=L^{O(1)}$, we have $D=L^{O(1)}$ and
$s\ge \log_2 L-O(\ln B)$. In particular when the multipliers
are fixed the rational $r=-d/b$ must satisfy
$$
                   v_2(r+i-j)=v_2(m_i)\qquad(i\ne j)                 \tag{6}
$$
for arbitrarily large solutions to exist. In fact $2^{s-1}$
divides $\varphi(y)$, so $v_2(y-r)\ge s-1+v_2(a)-v_2(b)$
tends to infinity. Meanwhile $y+i-j=m_i p_i$ with $p_i$ odd.

## 3. Counting with a complementary power of two

Suppose in a group of solutions $D\le D_0$ and $s\ge h+1$
for a fixed nonnegative integer $h$ depending on $X$.
Take a divisor $U/D_0\le u\le U$ as above and write $y=uv$.
Even without coprimality,
$$
          a\varphi(u)2^{\max(0,h-\omega(u))}\mid buv+d
$$
because each odd prime in $y$ missing from $u$ contributes a
factor of two to $\varphi(y)/\varphi(u)$. For fixed $u$ this puts
$v$ in a single class modulo at least
$a\varphi(u)2^{\max(0,h-\omega(u))}/|d|$ if soluble, since
the gcd with $bu$ divides $d$.

For $0\le\theta\le1$, put $z=2^\theta$. We have
$2^{-\max(0,h-\omega(u))}\le2^{-\theta h}z^{\omega(u)}$
and
$$
 \sum_{u\le V} z^{\omega(u)}\frac{u}{\varphi(u)}
 \le V\prod_{p\le V}\left(1+\frac{zp/(p-1)-1}{p}\right)
 \ll V (\ln(2V))^{z-1}.
$$
The inequality expands a nonnegative divisor sum, and the last
bound uses Mertens' estimate for reciprocal primes. Thus summing
the progression bounds in dyadic intervals gives at most
$$
        \ll U+\frac{|d|XD_0}{aU}\,2^{-\theta h}L^{z-1}                 \tag{7}
$$
solutions whenever $1\le U\le X-1$.

For $s>100B$, take $D_0=2+3aL+|d|$, $h=\lfloor100B\rfloor$,
$\theta=1$ and $U=\sqrt X/L$. This costs $O(M^4\sqrt X/L)$.
For $s\le100B$, use $D_0=2+100aB+|d|$. By (5) one can take
$$
 h=\max\left(0,\left\lfloor\log_2\frac{L}{2\ln(D_0|d|)}\right\rfloor-1\right)
$$
and hence $2^{-h}\ll\ln(D_0|d|)/L$. Choose
$$
 z=1/\ln2,\qquad \theta=\log_2 z,\qquad
 \xi=(1+\theta-z)/2=.04303566\ldots,\qquad U=\sqrt X/L^\xi .
$$
Since $|d|D_0/a\ll M^4 B$, (7) is at most
$$
            \ll M^4 B (\ln(3MB))^\theta\sqrt X/L^\xi .
$$
Summing over the $O(M^2)$ choices of multipliers and three
orientations proves the claimed bounds.

## 4. Powers of two

Assume $M\le L$ and both known multipliers are
powers of two. Then $3\mid y$ since both known primes exceed $3$.
Hence $f(y)\le2/3$, or $f(y)\le1/3$ if $y$ is even.
The possible values of $b/a$ in (1) are
$$
\begin{array}{c|ccc}
 & j=-1 & j=0 & j=1\\\hline
 n\text{ even} & 3/4 & 1 & 3/2\\
 n\text{ odd}  & 3/4 & 1/2 & 0
\end{array}
$$
and $f(y)=b/a+O(M/X)$. As $b>0$, only $j=0$ with $n$ odd
remains. Write $n-1=2^\alpha p$, $n+1=2^\beta q$.
Then $\min(\alpha,\beta)=1$, $\max(\alpha,\beta)\ge2$ and
$$
                  2\varphi(n)=n-2^{\alpha+1}+2^\beta-3.
$$
If $\beta=1$ the right side is $2^\alpha(p-2)$ and has
valuation $\alpha$. If $\alpha=1$ and $\beta\ge3$, the
right side $2^\beta(q+1)-8$ has valuation three. The latter
contradicts (5), since $v_2(2\varphi(n))\ge s\to\infty$.

To exclude $\beta=1$ up to the stated bound, use
$2\varphi(n)=n-(2^{\alpha+1}+1)$ directly. In particular
$2^s\le 2^\alpha\le M$, so $s=O(B)$. The radical of $n$
is at least $n/(3M)$ by (3) with these reduced coefficients.
Write $p_1=3<p_2<\dots<p_s$ for the distinct prime factors of
$n$ and $u_i=\prod_{k\le i}p_k$. We claim that whenever
$1\le i<s$ and $u_i<n/(100M)$, there exists some
$1\le k\le s-i$ with
$$
 \ln u_{i+k}+C\le 2^k(\ln u_i+C),\qquad C=\ln(12/5).                  \tag{8}
$$
Indeed $2\varphi(u_i)-u_i$ is odd and positive, since it is
at least $-(2^{\alpha+1}+1)u_i/n>-1$. Using
$f(u_i)\le 2/3$ we obtain
$$
 \frac{97}{100}
 \le 2u_i(f(u_i)-f(n))
 \le \frac43\sum_{k=1}^{s-i}\frac{u_i}{p_{i+k}} .
$$
Take $c_1=12/5$, $c_2=6$, and $c_k=2^{k+2}$ for $k\ge3$.
Since $\sum_{k\ge1}1/c_k=31/48<3\cdot97/400$, some
$p_{i+k}\le c_k u_i$. Thus $u_{i+k}\le c_k^k u_i^{k+1}$,
which implies (8) because
$$
 k\ln c_k\le (2^k-1)C+(2^k-k-1)\ln3 .
$$
This last inequality follows by direct substitution for $k=1,2,3$.
From $k=3$ onwards the left side grows by a factor less than
two at each step and the right side by a factor greater than two.

Start at $u_1=3$ and iterate (8) until reaching $n/(100M)$,
which is possible by the bound on the radical. This yields
$$
    L-O(B)\le 2^{s-1}(\ln3+C)\le \tfrac12 M\ln(36/5) .
$$
As $\ln(36/5)<2$, this contradicts $M\le L$ for all large $X$.

Thus $\alpha=1,\beta=2$ and $p=2q-1$, giving
$\varphi(n-1)=p-1=2(q-1)=\varphi(n+1)$. The equation forces
the middle totient to coincide as well. This case really occurs,
for example at $n=5187=3\cdot7\cdot13\cdot19$, with $p=2593$,
$q=1297$ and all three totients equal to $2592$.
