# Equal totients and ordered first splits in every short interval

Fix $7/12<\gamma<1$, an integer $r\ge2$ and $0<\epsilon<1$.
Write
$$
 L=\ln X,\qquad \lambda=\ln\ln X,\qquad
 a_n=\varphi(n)/2,\quad P_2=0,\quad P_n=2P_{n-1}+a_n,\quad
 s_n=\sum_{j\ge1}2^{-j}a_{n+j}.
$$
Constants may depend on these fixed parameters. The proof uses
[Maynard's short-interval theorem and its proof](https://arxiv.org/pdf/1405.2593#page=12)
and the multiplication in [Ford's equal-totient construction](https://arxiv.org/pdf/2002.12155#page=5).
We space the multipliers unevenly and control the valuations at
the other positions. No smooth shifted prime assumption is needed.

## 1. Result

Every interval $[Y,Y+X^\gamma]$ in $[2.4X,2.7X]$ contains
$\gg X^\gamma/L^{k+1}$ disjoint groups
$n_1<\cdots<n_r$ for some fixed $k$. Within each group,
$$
 \varphi(n_1)=\cdots=\varphi(n_r),\qquad
 n_j-n_i\asymp\lambda\quad (i<j).
$$
There are **strictly increasing** integers
$$
 (2-\epsilon)\lambda<m_1<\cdots<m_r<2\lambda
$$
common to all groups, with $v_2(P_{n_i-1})=m_i-1$.
In particular for every $i<j$ the pair has first split at $m_i$.
Writing $\Delta$ for the difference between these two centers,
$$
 \begin{aligned}
  v_2(\Delta P_{-1})&=m_i-1,& \Delta P_0&=2\Delta P_{-1},\\
  |\Delta s_0|&\ll X/\ln\lambda,& \Delta s_0&=2\Delta s_{-1}.
 \end{aligned}                                                   \tag{1}
$$
We can keep one common list of gaps too. Every gap is divisible
by $\operatorname{lcm}(1,\ldots,\lfloor(\ln\lambda)/3\rfloor)$. For $\gg X/L$ depths
$K\in[X,1.03X]$, at least $\gg X^\gamma/L^{k+2}$ groups have
$a_{n_1-1-K}$ odd and **all** the other $a_{n_j-1-K}$ even.
Thus at each such depth the same anchor works with $r-1$ partners,
using signs $+1,-1$ at depths $K,K+1$ with exact doubling.
Any one prescribed member can play the odd role, with the depths
selected accordingly.

The normalized error bound in (1) still grows with $X$.
The gain here is location and the short gap. In Section 6
these give a sublinear delay in an equivalent irrationality test.

[Varying the common residue](every-depth-clusters.md) gives an
alternative with either odd role at almost every exact depth.
It changes the divisibility cutoff and allows the lists of gaps
and levels to depend on the depth.

## 2. Choosing the multipliers

We use the following consequence of Maynard's argument. Take $k$
sufficiently large depending on $r,\gamma$. For distinct fixed
positive integers $b_i$, $1\le i\le k$, put $p_i(t)=b_i t+1$.
Take an interval of length $H\asymp X^\gamma/\lambda$ at
$x\asymp X/\lambda$. There is a fixed $\rho>0$ such that
$\gg H/L^k$ integers $t$ in the interval satisfy both conditions.

* At least $r+1$ of the $p_i(t)$ are prime.
* All $k$ of them have no prime divisor through $X^\rho$.

Indeed the system is admissible by taking $t=0$ modulo each
prime. Use [Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
with a smaller exponent strictly between $7/12$ and $\gamma$.
For the second property retain the positive summands in
[(6.2)–(6.10)](https://arxiv.org/pdf/1405.2593#page=8) in the proof
of Theorem 3.1, with the parameter $B=1$ from the
[proof of Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=12).
Take the prime threshold there to be $m=r$, increasing $k$
as necessary. Positivity requires at least $r+1$ primes and
excludes small factors of every form by the penalty in (6.2).
The positive sum is $\gg H(\log x)^k$ and each term is
$O((\log x)^{2k})$ by (6.3). Decrease the roughness exponent
to pass from $x$ to $X$. The displayed prime count alone in
Theorem 3.4 omits this useful extra property.

Choose fixed integers $h_i=iD+i^2$ for $1\le i\le k$, where
$D$ is a large constant. Write $d_i=h_i-h_{i-1}$ for $i\ge2$.
These are strictly increasing, and $d_k/d_2$ can be made
arbitrarily close to one. Hence we can choose a constant $c>0$
so that
$$
       2-\epsilon<c d_2<c d_k<2-\epsilon/2 .
$$
Take $Q=2\operatorname{lcm}(h_1,\ldots,h_k)$ and $b_i=Q/h_i$.
Put $z=(\ln\lambda)/3$. Choose $U=(c+o(1))\lambda$ divisible
by $Q$ and the least common multiple of all integers through $z$.
This is possible by rounding to a multiple of
$Q\operatorname{lcm}(1,\ldots,\lfloor z\rfloor)=\lambda^{1/3+o(1)}$
by the prime number theorem.
Use the centers
$$
        N_i=U(Qt+h_i)=U h_i p_i(t).
$$
There is an interval as above of $t$ for which all these centers
lie in $[Y,Y+X^\gamma]$. The groups for different $t$ are disjoint
since $h_k<Q$. Whenever $p_i(t)$ is prime it exceeds $U h_i$, so
$$
      \varphi(N_i)=\varphi(U)h_i b_i t=\varphi(U)Qt .           \tag{2}
$$
Here $\varphi(U h_i)=h_i\varphi(U)$ uses that every prime of
$h_i$ divides $U$. The same factorization of the totient holds
for composite $p_i(t)$ with $\varphi(p_i(t))$ replacing $b_i t$
on the rough set.

## 3. The valuations on the candidate forms stay small

Call $t$ rough when it satisfies the second condition in Section 2.
We will discard fewer than half of the lower bound there.
On a progression of step $m$ in the $t$ interval, with
$H/m\ge X^\xi$ for a fixed $\xi>0$, suppose $m$ has at most one
distinct odd prime factor through $X^\kappa$. The number of rough
$t$ in it is
$$
                    \ll_\xi (H/m)L^{-k},                      \tag{3}
$$
where $\kappa$ is sufficiently small in terms of $\xi,k,\rho$
and below $\rho$. Indeed sieve the interval in its progression
parameter through $X^\kappa$. Outside the primes dividing
$2m\prod b_i\prod_{i<j}(b_i-b_j)$ there are $k$ distinct forbidden
classes. Use the [elementary upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with interval length $H/m$. The proof applies unchanged to at most
$k+1$ classes per prime after dropping primes $\le k+1$ and taking
a smaller cutoff. The mean logarithm of a sieve divisor is
$O_k(\kappa\ln X)$ and the rounding error $O((H/m)^{6/100})$
is absorbed. Mertens' product gives (3). Skipping one extra prime
changes the bound by at most a constant factor.
In every application one can take $\xi=(\gamma-1/2)/2$.

Fix a large constant $B$. For a given form discard the rough
$t$ for which some prime $\ell\mid p_i(t)$ satisfies
$\ell\equiv1\bmod 2^B$. If $\ell\le\sqrt X$ then $\ell>X^\rho$.
Use (3) on the progression modulo $\ell$ and sum. The bound is
$$
 \ll \frac H{L^k}
       \sum_{\substack{X^\rho<\ell\le\sqrt X\\
                       \ell\equiv1\bmod 2^B}}\frac1\ell
 \ll 2^{-B}\frac H{L^k},
$$
by the prime number theorem in fixed progressions, for $X$
large depending on $B$. If $\ell>\sqrt X$ write
$p_i(t)=w\ell$. Then $w\ll\sqrt X$ has no prime divisor through
$X^\rho$ and $(w,b_i)=1$. The condition
$p_i(t)\equiv w\bmod 2^Bw$ gives at most one progression of
step $2^B w/(2^B,b_i)$. Apply (3) again, including the sieve
on $p_i$ itself. The same bound follows since
$$
       \sum_{\substack{w\ll\sqrt X\\p\mid w\Rightarrow p>X^\rho}}\frac1w
       \le\prod_{X^\rho<p\ll\sqrt X}(1-1/p)^{-1}\ll_\rho1 .
$$
The constants multiplying $2^{-B}$ are independent of $B$.
Take $B$ sufficiently large for all $k$ forms. Each remaining
$p_i(t)$ has $O_\rho(1)$ prime factors and each has valuation
$v_2(\ell-1)<B$. As all factors are odd, we have simultaneously
$$
           v_2(a_{N_i})=v_2(\varphi(U)h_i)-1+O(1)
                        =O(\ln\lambda).                       \tag{4}
$$
For fixed $X$, each of these valuations has only a bounded
number of possibilities.

## 4. The other positions have high valuations

Set $R=\lfloor(2-\epsilon/3)\lambda\rfloor$.
For $1\le l\le R$ and $i\le k$ write $F(t)=N_i-l$.
Exclude from consideration here any $F$ identically equal to a
candidate $N_j$. Each remaining $F$ has slope $UQ$ and is
nonproportional to every $p_j(t)$, since proportionality requires
$Uh_i-l=Uh_j$. The determinants have magnitude $O(\lambda)$.

Except for $o(H/L^k)$ rough $t$ we have **simultaneously**
$$
                       2^R\mid a_{F(t)}                       \tag{5}
$$
for all these forms. Here are the details. Fix a large integer
$J$ and at an odd prime $\ell$ put $w_\ell=\min(J,v_2(\ell-1))$.
At every $C\lambda<\ell\le X^\kappa$, with $C$ sufficiently
large, the root of $F$ exists and differs from all $k$ roots of
the candidate forms. Independently forbid this extra root with
probability $1-\exp(-\alpha w_\ell)$ for small fixed $\alpha>0$.
Keep the original $k$ exclusions at all the primes used for (3).
For a rough $t$, its probability of survival is $\exp(-\alpha V(t))$
with $V(t)$ the sum of $w_\ell$ over primes in this range dividing
$F(t)$. Apply the upper sieve before averaging, to obtain
$$
 \sum_{t\ {\rm rough}}\exp(-\alpha V(t))
 \ll H L^{-k}
      \exp\left(-\sum_{C\lambda<\ell\le X^\kappa}
                         \frac{1-e^{-\alpha w_\ell}}{\ell}\right).
$$
Indeed the extra local factor is $1-(1-e^{-\alpha w_\ell})/(\ell-k)$.
The logarithmic savings absorb the sieve remainder.

By the prime number theorem in the fixed classes modulo $2^J$,
the exponent sum is $(c_J(\alpha)+o(1))\lambda$, where
$c_J(\alpha)$ is the average of $1-e^{-\alpha w_\ell}$
on odd classes modulo $2^J$. We have
$$
       c_J(0)=0,\qquad c_J'(0)=\sum_{b=1}^J1/\varphi(2^b)
                           =2-2^{1-J}.
$$
Take $J$ large and then $\alpha$ small so that
$c_J(\alpha)>(2-\epsilon/3)\alpha$. Failure of (5) requires
$V(t)\le v_2(\varphi(F(t)))\le R$. Thus the number of failures
for each form is $O(H L^{-k-\eta})$ for some $\eta>0$.
There are $O(\lambda)$ forms, proving the assertion.

## 5. Reading the levels and transferring parity

For each $i\ge2$, expanding $P_{N_i-1}$ modulo $2^R$ leaves
only the preceding candidate $N_{i-1}$. Indeed its distance
$U d_i$ is below $R$ by a positive multiple of $\lambda$,
and any earlier candidate has distance at least $2U d_2>R$.
By (4) and (5),
$$
   1+v_2(P_{N_i-1})=U d_i+v_2(a_{N_{i-1}}).
$$
These levels are strictly increasing since consecutive gaps $U d_i$
differ by $2U\gg\lambda$ and (4) costs $O(\ln\lambda)$.
They all lie strictly between the bounds in Section 1.

We give the tail estimate before making the final selection.
For each $i$ and $1\le l\le\lceil\log_2 z\rceil$, the factors
through $z$ of $\varphi(N_i+l)/(N_i+l)$ give exactly
$\varphi(l)/l$, since $U$ is divisible by every such prime.
The absolute error is at most the sum of $1/p$ over primes
$p>z$ dividing $N_i+l$. For $z<p\le\sqrt X$ the divisibility
is either impossible or one class modulo $p$. In fact if
$p\mid UQ$ it divides $U$ and cannot divide $l$. Applying (3)
with $m=p$, the sum of these errors over rough $t$ is
$\ll (H/L^k)\sum_{p>z}p^{-2}\ll H/(z L^k)$. Larger primes
contribute $O(X^{-1/2})$ per argument. Weight by $2^{-l}$,
sum over $i,l$ and apply Markov's inequality with a suitably
large constant. We can keep $\gg H/L^k$ surviving prime clusters
with weighted error $O(1/z)$ each. The remaining geometric tail
costs $O(X/z)$ and the argument differences cost $O(\lambda)$,
giving the real bound in (1).

Omit index 1 and select $r$ of the prime indices among the rest.
Pigeonhole on these indices and their levels, at bounded cost
by (4). Relabel the chosen $N_i$ in order as $n_1,\ldots,n_r$.
This gives at least the asserted count. Equation (2) supplies the
equal incoming values. Distinct prefix valuations give the smaller
one on subtraction, and both differences double by the recurrences.

For a fixed group the [prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices of $K$ making the prescribed position
prime $3\bmod4$ while all other current half-totients are even,
by a union bound over the fixed nonzero shifts. All positions are
legal at both depths. Counting incidences and discarding depths
below a sufficiently small multiple of the mean proves Section 1.

## 6. Two fixed order parameters and one short testing window

Put $Y=5X/2$ and take any pair from the groups in Section 1.
Write $e=n_i-1$, $f=n_j-1$, $d=f-e$. We have
$d\le C\lambda$ for a fixed $C$, and **every fixed integer divides
all these gaps eventually**. Thus the gap itself handles the odd
denominator in the [block criterion](short-block-pairs.md).
We can keep the two order parameters fixed at 1 and 2.

Let
$$
 \begin{split}
 E&=\lceil Y+X^\gamma\rceil,\quad
 H_*=\lceil C\lambda\rceil+20,\quad
 J=2\lceil(\log_2 X+12)/2\rceil,\quad M=2^J-1,\\
 B_d(b)&=\sum_{l=1}^J 2^{J-l}
          \big(\varphi(E+b+d+l)-\varphi(E+b+l)\big).
 \end{split}
$$
The test asks for a **single** $0\le b\le H_*$ with
$$
             \|B_d(b)/M\|\ge1/8,\qquad
             \|3B_d(b)/M\|\ge1/8.                            \tag{6}
$$
The inputs for **all gaps and all offsets combined** lie in a single
interval of $\log_2 X+O(\ln\ln X)$ consecutive totients. A hit for
one of the selected gaps on unbounded scales proves irrationality.
Conversely under irrationality, at unbounded scales every
$1\le d\le C\lambda$ works, with $b$ allowed to depend on $d$.

Indeed put $S=\sum_{n\ge1}2^{-n}\varphi(n)$ and
$x_b=(2^d-1)2^{E+b}S\bmod1$. By the
[block identity](short-block-pairs.md#1-what-would-settle-the-problem)
the two fractions in (6) are within $1/128$ modulo one of $x_b,3x_b$
respectively, since $21X/M<1/128$ for large $X$. If $S$ is rational,
$2^d-1$ absorbs the odd part of its denominator for the gaps of
Section 1, so both norms are eventually below the threshold.

If $\|3x_b\|\ge1/3$, we obtain (6) at $b$ or $b+1$.
Indeed, unless $\|x_b\|<17/128$ we are done at $b$.
Otherwise $1/9\le\|x_b\|<17/128$, so
$\|x_{b+1}\|\ge2/9$ and $\|3x_{b+1}\|>1-6(17/128)>17/128$.
Suppose now that every large integer $X$ has a gap $d_X\le C\lambda$
failing throughout. Then $\|3x_b\|<1/3$ for $0\le b<H_*$.
Signed errors double exactly, their integral defect being
strictly less than one. With $w_X=3(2^{d_X}-1)$ this gives
integers $p_X$ such that
$$
       |S-p_X/(2^Ew_X)|<2^{-E-H_*}/w_X.
$$
Successive $E$ differ by at most four. Divide the error at $X$ by
the minimum separation $2^{-\max(E,E')}/(w_X w_{X+1})$ for distinct
successive fractions. The quotient is at most
$2^{4-H_*}3\cdot2^{C\ln\ln(X+1)}<1/4$ eventually. The same holds
for the next error, so the fractions stabilize. This proves the
converse by contradiction.

For a selected gap the common testing endpoint $E+b$ is reached
from $e$ after a delay $t=E+b-e\le X^\gamma+O(\lambda)$.
The positions $e-K,f-K$ stay fixed. Both are legal through
depth $K+t+J$, and odd pairing is unchanged. All groups with
the same gap use the **same successful block**, possibly at
different depths. The equal-totient doubling is at $K,K+1$.

## 7. A sufficient test at the initial split

Here is an alternative with **no delay**. Use a pair in (1)
with first level $m=m_i$ and put
$$
    J_0=\lceil\log_2 X\rceil-m+5,\qquad
    V=\sum_{l=1}^{J_0}2^{-l}(a_{e+l}-a_{f+l}).
$$
If $S$ is rational, then eventually every such pair satisfies
$$
                \|V/2^m-1/2\|<1/16.                           \tag{7}
$$
To see this, $s_v\equiv2^{v-1}S\bmod1$ and the gap is a multiple
of the period. Thus $s_{e-m}-s_{f-m}$ is integral.
Since $P_v+s_v=2^m(P_{v-m}+s_{v-m})$, the first split forces
$(s_e-s_f)/2^m\equiv1/2\bmod1$. The omitted tail in $V/2^m$ has
magnitude at most $(3X+2)2^{-J_0-m-1}<1/16$ for large $X$.
Thus a violation at unbounded scales would suffice. Once the
level is known, this comparison uses fewer than
$\log_2 X-(2-\epsilon)\ln\ln X+6$ forward terms per endpoint.
The gap can cause overlap between the two lists. We have not
proved a violation on unbounded scales.

A [three-form experiment](experiments/adjacent/local_clusters.md)
checks the preceding-candidate calculation and both tests in a
fixed-gap model.
