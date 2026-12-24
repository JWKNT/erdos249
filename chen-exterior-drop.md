# A one-sided prediction at an unconditionally visible drop

The [exterior test](chen-exterior.md) can use only the **right**
side of each of the two omitted centers. There is an unconditional
choice with a visible strict drop at the missing term, followed by
a rise of one bit per step for a prescribed length. The prediction
starts only after this rise. The same two physical positions have
odd pairing throughout.

Writing $N$ for the gap between the two large centers, we save
$\asymp\sqrt{\log N}$ terms below $\log_2 N$ in the length of
each window. The rise also gives a gain of that many bits in
the absolute precision required for the tail measurement.
We force recovery **of the level** after several steps. We do
not impose the adjacent identity $2A_0+A_1=0$ of the original
[strict returns](two-unit-return.md).

## 1. Parameters and claims

Here $\log$ is base two. Use the same $n,j,Q=Q_n,H,a_i,T_i,S$
as in the exterior test. Set
$$
 X=2^{\lfloor n/16\rfloor},\qquad h=\lfloor c\sqrt n\rfloor,
 \quad t=3h,\quad d=h
$$
for a sufficiently small absolute $c>0$. Choose a prime
$X<w\le2X$, $w\equiv3\bmod4$, as specified below. Put
$$
 N=6nw,\qquad
 \lambda=6(w-1)\prod_{p\mid 6,\ p\nmid n}(1-1/p).
$$
For $P_2=0,\ P_i=2P_{i-1}+a_i$ write
$$
 \begin{aligned}
  A_i&=a_{9N+i}-a_{8N+i},\\
  C_i&=P_{9N+i-1}-P_{8N+i-1},\qquad
  U_i=T_{9N+i}-T_{8N+i}.
 \end{aligned}
$$
In particular $A_0=a_N=\lambda a_n$ and $v_2(\lambda)\le3$.
The increment at the two centers encodes the target $a_n$.

For every sufficiently large $n$ there are choices such that
$$
 \begin{aligned}
 &h\le v_2(C_0)\le 2h+o(h),\\
 &2^{4h}\mid A_i \qquad(1\le i\le 3h),\\
 &1+v_2(C_{i+1})=b+i \qquad(0\le i\le 3h),\qquad
           b=1+v_2(A_0)\le \log n+4 .                          \tag{1}
 \end{aligned}
$$
Thus if the entering level is $m=1+v_2(C_0)$ the sequence
starts $m,b,b+1,\ldots,b+3h$ and passes through $m+2$.
All these levels are visible. Indeed, as in
[the geometry of the two sites](chen-exterior.md#3-the-inputs-and-odd-pairing),
choose $u$ prime $3\bmod4$ in $[5.4N,5.5N]$ with $a_{u-N}$
even. The signs $+1,-1$ on $u,u-N$ have odd pairing.
At depths $K+i$ with $K=9N-1-u$, $0\le i\le t+1$, the
positions lie in $[K+i+3,2(K+i)+2]$ and the depth is much
larger than the level.

## 2. The shorter observation

Take
$$
 D=\lceil\log(128QN)\rceil-t,\qquad
 E_n=\frac Q{2^t}\sum_{i=0}^{D-1}2^{-1-i}A_{t+1+i}.             \tag{2}
$$
Use the one test
$$
           \operatorname{dist}(E_n+Q\lambda b_n,\,
                       2^d\mathbb Z)\le 1/8,\qquad
             b_n\in[1,n/2]\cap\mathbb Z .                     \tag{3}
$$
There is at most one candidate for large $n$. Indeed $Q$ is
odd and $2^{d-v_2(\lambda)}>n$, so the predictions for
different integers in this interval are distinct integers
modulo $2^d$. If the sum is rational the true $a_n$ is a
candidate eventually.

To prove the last assertion, the two recurrences give
$$
 C_{t+1}\equiv 2^t A_0\pmod{2^{t+d}}.
$$
Here we use $2^d\mid C_0$ and $2^{t+d}\mid A_i$ for
$1\le i\le t$. Also
$$
     C_{t+1}+U_{t+1}=(2^{9N+t-1}-2^{8N+t-1})(S-3/4).
$$
Rationality makes this last quantity times $Q$ a multiple
of $2^{t+d}$ eventually, hence
$$
           Q U_{t+1}/2^t\equiv -Q\lambda a_n\pmod{2^d}.
$$
The error replacing the left side by $E_n$ is at most
$Q(9N+t+D+2)2^{-D-t}<1/12$ for large $n$. This proves (3).
Equivalently the unscaled observation of $Q U_{t+1}$ needs
only absolute precision $2^t/8$, including truncation error.

The two windows in (2) have length
$\log N-\Theta(\sqrt{\log N})$, with offsets from $t+1$
through $t+D<n$. Neither uses any multiple of $n$.
Every exact argument is at least $X$, so the total set
of queries in (2) up to $Y$ has size $O((\log Y)^2)$
after fixing one multiplier per $n$.

**Criterion.** A missing candidate in (3) at unbounded $n$
implies irrationality. In particular $\|E_n\|>1/8$ suffices.
Adding the [two consistency checks and the test on the predicted
sequence](chen-exterior.md#4-two-multiplicativity-checks-suffice-to-identify-the-sequence)
gives an equivalence. We have no proof of infinitely many
failures. For the criterion alone the lower divisibility bounds
in (1) suffice, so one can select the **first** prime in the
classes of Section 3. No information about the exceptional
predecessor in Section 4 is then needed.

## 3. Choosing multipliers by congruences

Choose a prime $i_0$ in $(h,2h)$ not dividing $6n$. There
are enough by the prime number theorem since $6n$ has at most
$\log(6n)$ prime factors. We impose
$$
   2^{4h}\mid a_{eN+j}\qquad
     e=8,9,\quad -4h\le j\le3h,\quad j\ne0,\quad
                       (e,j)\ne(9,-i_0).                       \tag{4}
$$
Use a different prime $\ell\equiv1\bmod 2^{4h+1}$ of size
$2^{O(h)}$ per condition. We will need two disjoint lists.
For instance take distinct odd classes $1+2^{4h+1}v$ modulo
$2^{8h+2}$ with $1\le v\le 30h$. Use
[Linnik's theorem](https://arxiv.org/pdf/0906.2749#page=4)
to obtain a prime in each. All primes exceed $1000n$ eventually.
Prescribe
$$
                   6enw+j\equiv0\pmod\ell .
$$
The class for $w$ is a unit. It also keeps $54nw-i_0$ nonzero
modulo $\ell$, since a collision would give $9j+e i_0=0$
as integers. For $e=9$ that case was omitted, and for $e=8$
it is impossible since $3\nmid i_0$. Each assigned prime
contributes at least $4h+1$ factors of two to the totient.

Let $R_1,R_2$ be the two products of assigned primes and
$R=4R_1R_2$. Each of the two prescriptions on its own, with
$w\equiv3\bmod4$, gives one class modulo $4R_i$. We allow
either prescription. We claim that at least one of these classes
contains $\gg X/(R_i\ln X)$ primes in $(X,2X]$.

Indeed $\log R=O(h^2)$. Choose $c$ so small that
$R\le X^\delta$ for a sufficiently small absolute $\delta>0$.
Apply [Thorner and Zaman, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
with modulus $R$, endpoint $2X$ and interval length $X$.
In the absence of an exceptional character we may impose the
first prescription and leave the second list free. If there
is an exceptional character, its primitive conductor must
involve an odd prime for large $X$, since the characters of
conductor dividing four are fixed and nonvanishing near one.
Leave the list containing that prime free, imposing just the
other prescription. On half the reduced extensions the real
character has value $-1$, by varying the free component.
On every selected extension the theorem's main term factor
is at least one. The size condition holds since
$X/\varphi(R)\ge X^{1-\delta}$ and the worse exponent in the
theorem is $32/37$. Its relative error is below $1/2$ for
$\delta$ sufficiently small, by the displayed exponential
bound there. Summing over the selected extensions gives the
claim. This argument requires no determination of whether
an exceptional character exists.

For **every** prime satisfying either prescription, (4) gives
$2^h\mid C_0$. Also $C_{i+1}=2C_i+A_i$ and $v_2(A_0)<h$
give every stated level after the first by induction.
It remains to make the entering level finite and visible.

## 4. Just one untreated predecessor

Write $F(w)=54nw-i_0$. For either class of the preceding
section, all but a proportion $O_A(n^{-A})$ of the **integers**
$w$ in that class in $(X,2X]$ satisfy
$$
                      v_2(\varphi(F(w)))\le (\log n)^4          \tag{5}
$$
for each fixed $A>0$ and large $n$. This loss is negligible
even after passing to the primes in the class with the guaranteed
lower bound of Section 3. Each modulus has size at most $X^\delta$.

Here are details uniform in the class. Parametrize $w$ by
$a+4R_i l$ on a consecutive interval of length $T\gg X^{1-\delta}$.
Then $F=Bl+C$ is odd, bounded by $Z=110nX$, and
$(B,C)=1$ by (4)'s congruences and $(i_0,6n)=1$.
Moreover $v_2(B)=O(\log n)$. Set $s=\lfloor(\log n)^2\rfloor$.

* If $F$ has at least $s$ distinct prime factors, the product
  of its smallest $b=\lfloor s/2\rfloor$ distinct primes is
  at most $\sqrt Z$. A given such product $v$ divides $F$ on
  a proportion at most $1/v+1/T\le2/v$. Summing and using
  the prime reciprocal sum gives an upper bound
  $2(O(\ln\ln Z))^b/b!=O_A(n^{-A})$.
* If any prime divisor is $1\bmod 2^s$ and at most $\sqrt Z$,
  the analogous sum is $O(2^{-s}\ln Z)$ by summing over all
  integers $1+2^s j$ with $j\ge1$. For a larger such prime
  write $F=v p$ with $v\le\sqrt Z$ odd. Then
  $F\equiv v\bmod v2^s$. In a soluble class $(B,v)=1$, so
  its proportion is at most $2^{v_2(B)-s}/v+1/T$. Sum over
  $v$ to get $O(2^{v_2(B)-s}\ln Z+\sqrt Z/T)=O_A(n^{-A})$.

Outside the exceptions the odd number $F$ contributes
less than $s^2$ factors of two to its totient, proving (5).
Since $\ln X\asymp n$, at least one prescription has primes
satisfying (5). At any such prime the unique exceptional term
in the low $4h$ bits of $C_0$ gives
$$
     1+v_2(C_0)=i_0+v_2(a_{F(w)})\in[h,2h+o(h)] .
$$
All other terms vanish modulo $2^{4h}$, and this level is
strictly below $4h$. This proves (1).

For a fixed choice with visibility one can screen the prime
candidates for (5) by divisibility at this one predecessor
per candidate. This selection cost is separate from (2).
For random selection **without** screening, choose the class
maximizing the ratio of its prime count to $X/R_i$ and draw
uniformly among its primes. The number of exceptional primes
in that class is at most $O_A(n^{-A}X/R_i)$. The failure probability is
then $O_A(n^{1-A})$. By summability almost surely all but
finitely many chosen pairs are visible, with no predecessor
queries. The prediction proof works for every draw.

## 5. Three finite checks

The [integer checker](experiments/adjacent/returns/exterior_drop.py)
first computes the observation, then separately verifies the
omitted increments, physical positions and prefix levels.
For small examples we choose $d,t$ directly. The sufficient
conditions are $2^d\mid C_0$ and $2^{d+i}\mid A_i$ for
$1\le i\le t$, by expanding $C_{t+1}$.

| $n$ | $w$ | $d$ | $t$ | levels | lower bound on $\|E_n\|$ | error at most |
| ---: | ---: | ---: | ---: | :--- | ---: | ---: |
| 69 | 8291 | 3 | 4 | 4, 3, 4, 5, 6, 7 | .309753 | .057542 |
| 81 | 6199 | 2 | 4 | 3, 2, 3, 4, 5, 6 | .129983 | .050505 |
| 57 | 5167 | 3 | 3 | 4, 3, 4, 5, 6 | .466057 | .059248 |

All three use $Q=1$ and $D=25$. In the first row $N=3432474$,
the two positions are $18535411,15102937$ and the entering
depth is $12356854$. The distances in the table all exceed
$1/8$, ruling out every candidate in (3) without needing
uniqueness. These examples use neither the asymptotic choice
of $h$ nor the large-$n$ prime supply. The conclusion under
rationality is eventual and does not exclude the examples.
