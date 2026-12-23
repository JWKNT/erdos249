# Height one on support ending at $(2+\epsilon)K$

Use the notation of [the weighted equation](ternary-scalar.md). Thus
$a_n=\varphi(n)/2$ for $n\ge3$, $F_j(y)=\sum_n y_n a_{n+j}$ and
$W_K(y)=\sum_{j=1}^K2^{K-j}F_j(y)$.

**Theorem.** For every fixed $\epsilon>0$, irrationality of
$S=\sum_{n\ge1}\varphi(n)/2^n$ is equivalent to the existence, for
unbounded integers $K$, of vectors satisfying
$$
 y_n\in\{-1,0,1\},\qquad
 \operatorname{supp}(y)\subseteq[K+3,(2+\epsilon)K],\qquad
 W_K(y)=0,\qquad F_0(y)\text{ odd}.
$$
In particular, under irrationality one can take the upper endpoint
$(2+o(1))K$ along a sequence of depths. The theorem concerns only the
single weighted equation. It does not prove that these witnesses exist.

The converse and the signed digit construction are in
[Sections 2–4 of the weighted equation](ternary-scalar.md#2-a-choice-of-signed-digits-with-two-exact-corrections).
What we need is the following freedom to place the correcting pairs.

**Lemma.** Fix any $2<\ell<r$. There is an infinite arithmetic
progression of depths $K$ such that, for every sufficiently large $K$
on it, there is a set $\mathcal M$ of integers with disjoint pairs
$\{m-1,m\}\subset[\ell K,rK]$, $m\in\mathcal M$, having the following
property. For arbitrary signs $\epsilon_m$ put
$$
 v_m=(a_m,a_{m+K})^{\mathsf T},\qquad b_m=-\epsilon_m v_m.
$$
The subset sums of the $b_m$ contain every integer point in
$$
 \left|z-\tfrac12\sum_{m\in\mathcal M} b_m\right|\le c K^2
 \tag{1}
$$
for a constant $c>0$ depending only on $\ell,r$. We use Euclidean
norms. All implied constants below may depend on this fixed interval.

To deduce the theorem take $\ell=2+\epsilon/2$, $r=2+\epsilon$.
For irrational $S$, [Section 4](ternary-scalar.md#4-only-k-free-digits-are-needed-at-unbounded-depths)
provides unbounded $K$ on this progression where the first $K$ free
digits starting at $K+3$ approximate any prescribed phase within
$O(K2^{-K})$ modulo one. They can be written with signs, using one
extra position, at cost $O(K^{3/2})$ in the two coordinates. These
positions end at $2K+3<\ell K$. Balancing the initial signs on the
pairs costs $O(K)$ by (6) of that note, since the vectors have length
$O(K)$. Thus the integer target in its Section 2 is within $O(K^{3/2})$
of the center in (1), including the $O(K)$ error from the phase.
The selected pairs give the required corrections. The assertion with
$o(1)$ follows by taking successively smaller fixed $\epsilon$.

## 1. Four nearby dilations

Choose a sufficiently large fixed integer $R\equiv1\bmod3$ and set
$$
 u=R+1,\qquad v=R,\qquad w=3R+4,\qquad z=3R+1,\qquad
 D=2\operatorname{lcm}(u,v,w,z).
$$
Then $3\nmid D$ and $2\mid D$. Put
$$
 C=D\prod_{p\mid D}p(p-1)
$$
where $p$ runs over primes. Choose a fixed prime $q\equiv1\bmod 2C$
by the prime number theorem in progressions. Our progression is
$$
 K=D L,\qquad L\equiv1\bmod 3q .
 \tag{2}
$$

Choose a fixed interval $I$ of positive length inside $(\ell,r)$.
For every $n\equiv5\bmod6$ with $t=n/(uL)\in I$, include the following
four even indices $m$ in $\mathcal M$,
$$
 \frac{D}{u}n,\qquad \frac{D}{v}(n+L),\qquad
 \frac{D}{w}3n,\qquad \frac{D}{z}3(n+L).
 \tag{3}
$$
Also include all odd $m$ with $m/K$ in a second fixed interval $J$
of positive length. We can make all five bands disjoint with positive
margins inside $(\ell,r)$ in units of $K$. Indeed, the four ratios
$m/K$ in (3) are
$$
 t,\qquad t+\frac{t+1}{R},\qquad
 t-\frac{t}{3R+4},\qquad t+\frac{2t+3}{3R+1}.
$$
At the midpoint of $(\ell,r)$ these are distinct and strictly inside
that interval for large $R$. Take $I$ sufficiently short around the
midpoint, then choose $J$ in a remaining gap. Within each band the
indices differ by at least two. This verifies the condition on pairs.

## 2. Recovering one coordinate

For real $\alpha,\gamma$ let
$$
 E_m=\alpha a_m+\gamma a_{m+K},\qquad
 B_x=\alpha a_x,\qquad A_x=\gamma a_x.
$$
Let $|x|_*$ denote either absolute value or distance to the nearest
integer, using the same choice throughout. For the $n$ in (3) we claim
$$
 \sum_n |C\alpha a_n|_*^2
 \ll \sum_{m\in\mathcal M}|E_m|_*^2 .
 \tag{4}
$$
The integer $C$ is fixed independently of $K$. It will take an
additional prime argument to remove this multiplier modulo one.

Write
$$
 h_p(x)=p-1+\mathbf1_{p\mid x},\qquad
 H(x)=\prod_{p\mid D}h_p(x),\qquad
 g_d(x)=\prod_{p^a\parallel d}p^{a-1}h_p(x).
$$
Then $a_{dx}=g_d(x)a_x$ by the totient formula. For $d\mid D$ put
$s=K/d$. Every prime dividing $D$ but not $d$ divides $s$, so
$$
 \frac{H(x)}{g_d(x)}=\frac{H(x+s)}{g_d(x+s)} .
$$
Consequently the bounded positive **integer** $D H(x)/g_d(x)$ gives
$$
 \frac{D H(x)}{g_d(x)} E_{dx}
 =D\big(H(x)B_x+H(x+s)A_{x+s}\big).
 \tag{5}
$$
Integrality holds since $\prod_{p^a\parallel d}p^{a-1}$ divides $D$.

For the first two indices in (3), the arguments $x+s$ in (5)
coincide because $u-v=1$. For the other two they coincide because
$w-z=3$. Subtract within each pair to obtain
$$
 \begin{aligned}
 U&=D\big(H(n)B_n-H(n+L)B_{n+L}\big),\\
 V&=D\big(H(3n)B_{3n}-H(3(n+L))B_{3(n+L)}\big).
 \end{aligned}
$$
Since $3\nmid D$, $H(3x)=H(x)$. Also $h_3(n)=2$ and $h_3(n+L)=3$
by (2) and $n\equiv5\bmod6$. Thus $3U-V=D H(n)B_n$.
Multiplying by the bounded integer $C/(D H(n))$ proves (4), by the
triangle inequality and disjointness in (3).

For the real absolute value this gives, with $G=\sum_m b_m b_m^{\mathsf T}$,
$$
 c_1 K^3 \operatorname{Id}\le G\le c_2 K^3\operatorname{Id}.
 \tag{6}
$$
Indeed $\sum_n a_n^2\gg K^3$ on the progression in (3), and
$\sum_{m/K\in J,\ m\text{ odd}}a_{m+K}^2\gg K^3$ since $K$ is even.
On each of these progressions the mean of $1-\varphi(x)/x$ is at most
$\sum_{p\ge3}p^{-2}+O(\log K/K)<1/2$ by counting prime multiples.
This gives the bounds by Cauchy–Schwarz. Now (4) controls $K^3\alpha^2$,
and $\gamma a_{m+K}=E_m-\alpha a_m$ on the extra band controls
$K^3\gamma^2$. The upper bound follows from $|v_m|\ll K$.

## 3. Excluding other frequencies

Write $\|\cdot\|$ for distance to the nearest integer. We record the
prime estimate used twice below. In any fixed interval $[aK,bK]$
with $0<a<b$, take primes $P\equiv-1\bmod f$, where $f=2$ or $6$.
For $j=1$ or $3$ we have
$$
 \sum_P\|\theta a_P\|^2\ll\log^{2j} K
 \quad\Longrightarrow\quad
 \|\theta\|\ll K^{-3/2}\log^{j+2}K .
 \tag{7}
$$
In fact $\gg K/\log K$ of the integers $t=(P-1)/2$ have
$\|\theta t\|\le\eta=K^{-1/2}\log^{j+1}K$, since there are at most
$O(K/\log^2 K)$ exceptions. Two such integers differ by $O(\log K)$,
giving $\theta=b_0/h+\delta$ in lowest terms with $h\ll\log K$ and
$|h\delta|\le2\eta$. If $\delta\ne0$, all the good $t$ satisfy
$\|h\delta t\|\le h\eta$. Counting integers in the possible intervals
gives at most
$$
 O\big((K|h\delta|+1)(1+\eta/|\delta|)\big)
 \ll Kh\eta+1+\eta/|\delta|
$$
such integers. Hence $|\delta|\ll\eta\log K/K$, also true if
$\delta=0$. For $h>1$ take primes $P\equiv-1\bmod\operatorname{lcm}(f,2h)$
in the given interval. There are $\gg K/\log^2 K$ by the
[Siegel–Walfisz theorem, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html)
since the modulus is $O(\log K)$. Each has $t\equiv-1\bmod h$, so
$\|\theta t\|\ge1/(2h)$ for large $K$, a contradiction. This proves (7).

Take $\xi=(\alpha,\gamma)\in[-1/2,1/2]^2$ and suppose
$$
 \mathcal E(\xi)=\sum_{m\in\mathcal M}\|E_m\|^2\le\log^2 K .
$$
By (4) and (7) with $f=6$, $j=1$, applied to the primes among $n$,
$$
 \|C\alpha\|\ll K^{-3/2}\log^3 K .
$$
On the extra band we have
$\|C\gamma a_{m+K}\|\le C\|E_m\|+a_m\|C\alpha\|$.
Summing squares costs $O(\log^6 K)$, so (7) with $f=2$, $j=3$
for the primes $m+K$ gives $\|C\gamma\|\ll K^{-3/2}\log^5 K$.
Consequently
$$
 (\alpha,\gamma)=(a/C,b/C)+O(K^{-3/2}\log^5 K)
 \tag{8}
$$
for integers $a,b$.

To prove $C\mid a$, take primes $m$ in the extra band satisfying
$$
 m\equiv-1\bmod 2C,\qquad m\equiv-K\bmod q .
$$
These prescribe a unit class modulo $2Cq$ since $K\equiv D\bmod q$
and $q>D$. There are $\gg K/\log K$ such primes. For these,
$a_m\equiv-1\bmod C$ while $C\mid a_{m+K}$ since $q\mid m+K$
and $2C\mid q-1$. If $C\nmid a$, (8) gives $\|E_m\|\ge 1/(2C)$
for all these primes, contradicting the energy bound. Interchanging
the roles, take primes $P=m+K$ with $P\equiv-1\bmod 2C$ and
$P\equiv K\bmod q$. Then $m$ is odd and $C\mid a_m$, which proves
$C\mid b$ in the same way.

Thus (8) is close to zero in our fundamental domain, with
$|E_m|<1/2$ for every $m$. Now $\mathcal E(\xi)=\xi^{\mathsf T}G\xi$
and (6) gives
$$
 \mathcal E(\xi)\le\log^2 K
 \quad\Longrightarrow\quad
 |\xi|\ll K^{-3/2}\log K .
 \tag{9}
$$

## 4. Exact subset sums

For the integral target $z$ in (1) put
$$
 p_m=\tfrac12+b_m^{\mathsf T}G^{-1}
 \left(z-\tfrac12\sum_i b_i\right).
$$
By (6) we have $1/4\le p_m\le3/4$ for small enough $c$ and
$\sum p_m b_m=z$. Use independent Bernoulli variables $X_m$ of
means $p_m$. The probability that $\sum X_m b_m=z$ is the integral
over $[-1/2,1/2]^2$ of
$$
 \prod_m \mathbb E\exp\big(2\pi i(X_m-p_m)\xi\cdot b_m\big).
$$
Its modulus is bounded by $\exp(-c_3\mathcal E(\xi))$ with $c_3>0$,
since $|1-p+pe^{2\pi i x}|^2=1-4p(1-p)\sin^2(\pi x)$.
Thus the part with $\mathcal E(\xi)>\log^2 K$ contributes $o(K^{-3})$.
On the remaining set, by (9), Taylor expansion gives the product as
$$
 \exp\left(-2\pi^2\sum_m p_m(1-p_m)(\xi\cdot b_m)^2
       +O(K^{-1/2}\log^3 K)\right).
$$
Indeed every scalar argument is $O(K^{-1/2}\log K)$ and there are
$O(K)$ terms. The real part is positive there for large $K$ and
bounded below by a positive constant on a ball of radius $c_4 K^{-3/2}$
by (6). This gives a probability $\gg K^{-3}$ and proves (1).
