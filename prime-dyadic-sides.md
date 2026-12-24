# Separating the two midpoint precisions at a large power of two times a prime

Write
$$
 a_v=\varphi(v)/2,\quad P_v=\sum_{i=3}^v 2^{v-i}a_i,\qquad
 s_v=\sum_{i\ge1}2^{-i}a_{v+i}.
$$
At a center $n$ consider the two neighboring unit pairs
$$
 D_i=s_{n+i}-s_{n+i-1},\quad
 m_i=1+v_2(P_{n+i}-P_{n+i-1}),\qquad i=0,1 .
$$
The smaller precision in [the dyadic test](dyadic-splits.md#6-testing-the-other-side)
can give the larger normalized error. We force a growing separation
for centers $n=2^j p$ where $p$ is prime, even when the smaller
precision gives the better **absolute** error.

## 1. Statement

There are absolute constants $c>0$ and $C>0$. At every sufficiently large $X$ set
$d=\lfloor c\sqrt{\ln X}\rfloor$ and $\delta=2^{-d}$.
Take **any**
$$
       300d\le j\le (\log_2 X)/5,\qquad
                |x_0|, |x_1|\le\delta ,\qquad
       C\ln\ln X\le b_1<b_0\le180d,\quad b_0-b_1\ge C\ln\ln X ,
$$
with $j,b_0,b_1$ integral. There are at least $X^{0.99}$ primes
$p\in[2.45X,2.65X]$ for which $n=2^j p$ satisfies
$$
 \begin{gathered}
      b_i+1\le m_i\le b_i+O(\ln\ln X),\\
      |D_i/n-x_i|\le\delta^3\qquad(i=0,1).
 \end{gathered}                                                  \tag{1}
$$
The two precisions can be taken the same throughout this prime
sample for each choice of the parameters. Both pairs give exact
midpoints at their indicated bits. At
$\gg n/\ln n$ common depths $K\in[0.38n,0.40n]$ both have
odd current pairing. Indeed take $n-K$ prime $11\bmod20$ as
in [the dyadic test](dyadic-splits.md). The two adjacent
current neighbors have even half-totients, and $m_i<K$.

For example take $b_0=160d,b_1=40d$ and $x_0=\pm\delta$, $x_1=\pm\delta^2$ with signs
chosen independently. Then
$$
 \frac{|D_0|}{|D_1|}\sim 2^d,\qquad
 \frac{|D_0|/2^{m_0}}{|D_1|/2^{m_1}}
             = 2^{-119d+O(\ln\ln X)}.
$$
One can also interchange the two absolute scales. In this example
even the smaller normalized error tends to infinity. The result
controls the comparison between the two sides.

## 2. The real targets and the auxiliary factors

Write $f(v)=\varphi(v)/v$, $V=2s_{n+1}/(n+1)$,
$\rho=1/2$. Since $f(n)=(1-1/p)/2$,
$$
 D_0/n=(f(n+1)+V-1)/8+O(1/X),\qquad
 D_1/n=(V-f(n+1))/4+O(1/X).
$$
Consequently we seek
$$
 f(n+1)=\rho+4x_0-2x_1+o(\delta^3),\qquad
         |V-(\rho+4x_0+2x_1)|<\delta^3 .                       \tag{2}
$$

Use the smooth prime average of [prime transfer](prime-transfer.md)
with support in $(2.45,2.65)$, and the charges
$H_r$ from [adjacent runs, (4)](adjacent-runs.md#1-choosing-the-small-factors-of-the-neighboring-integers).
These are the sums of absolute primitive twists of conductor
$\le X^{1/100}$ whose largest odd prime factor is $r$.
In particular $\sum_r H_r\ll1$.

Put $Y=2^{90d}$. Force $n\equiv-1$ at 3 and 5. Starting with
the product $8/15$, tune $f(n+1)$ down to the first target of
(2) by forcing the same residue at further primes $r\equiv3\bmod4$.
Let $F$ be the product of these primes including 3 and 5.
We can arrange
$$
 0\le\ln\frac{f(F)}{\rho+4x_0-2x_1}\le2^{-9d},\quad
 v_2(\varphi(F))=O(\ln d),\qquad r\mid F\text{ prime}\implies r\le 2^{12d}.
$$
Here is the choice in detail. For sufficiently small log excess $y>2^{-9d}$
write $z=1/y$ and take $r\in[z+z^{4/5},z+2z^{4/5}]$
with $H_r\le r^{-1/2}$. In the class $3\bmod4$ the
[prime-power modulus theorem, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
gives $\gg z^{4/5}/\ln z$ choices on this interval
(higher powers cost $O(\sqrt z\ln^2 z)$ in the weighted count).
The charge bound loses $O(z^{1/2})$.
The new excess $y+\ln(1-1/r)$ lies between
$y^{6/5}/2$ and $3y^{6/5}$. In particular it is at most
$y^{11/10}$ for sufficiently small $y$.
Initialize with a fixed sequence of primes $3\bmod4$ greater than
five and above a sufficiently large fixed cutoff, stopping just
before the product would fall below $1/2$. Divergence of the
reciprocal sum gives such a stop and an odd denominator prevents
equality. For all large $X$ the perturbed target keeps the same
stop. The first geometric choice exceeds the last initial prime,
since the skipped prime $r'$ satisfies $y<-\ln(1-1/r')$.
Thus there are $O(\ln d)$ choices after initialization, each adding just
one to the valuation. Their growth is geometric, so beyond the
fixed initial primes the sums of $1/r$ and $H_r$ over the forced
primes above $z$ are respectively $O(1/z)$ and $O(z^{-1/2})$.

Choose distinct auxiliary primes $q_+,q_-,q_i$ for
$2\le i\le 200d+1$ (one $q_i$ at each such $i$), all in
$(2^{2000d},2^{2000d+1}]$, with $H_q\le2^{-100d}$ and
$$
 v_2(q_+-1)=b_1-v_2(\varphi(F)),\quad v_2(q_--1)=b_0,\quad
                   v_2(q_i-1)=200d+1.
$$
Here $b_1-v_2(\varphi(F))\ge 2$ for large enough $C$.
An exact valuation $b$ asks for the class $1+2^b$
modulo $2^{b+1}$. Apply
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
at $U=2^{2000d}$ on $(U,2U]$ since $U/2^b>U^{17/30+1/10}$.
Higher powers cost $O(\sqrt U\ln^2 U)$ in the weighted count
and at most $O(2^{100d})$ primes fail the charge bound.

We need two more distinct primes $\ell_+,\ell_-$ in the same
interval and with the same charge bound, both $3\bmod4$.
Set
$$
       B_+=Fq_+\ell_+,\qquad B_-=q_-\ell_- .
$$
Put $h=\lceil H\ln\ln X\rceil$ for an absolute sufficiently large
$H$ chosen below. Choose them to satisfy the additional conditions
$$
         B_\pm s\not\equiv \pm1\pmod{2^{2h}}
                    \quad (1\le s\le 2^h) .                \tag{3}
$$
For each odd $s$ at most one residue of the corresponding
$\ell_\pm$ is excluded, for even $s$ none. Thus the loss
$O(2^h(U/2^{2h}+1))$ is negligible. This precaution
will control large prime divisors despite the factor $2^j$.

Prescribe one class of $p$ modulo
$Q=B_+B_-\prod_i q_i$ by
$$
        B_\pm\mid n\pm1,\qquad q_i\mid n-i .
$$
All these conditions are reduced at the odd primes involved,
since $2^j$ is invertible there. We have $\ln Q=O(d^2)$.
Take $c$ small enough that $Q\le X^{1/400}$.
At each odd prime $r\le Y$ outside $Q$, require $r\nmid n+1$.
These conditions give the assertion on $f(n+1)$ in (2)
deterministically, since all omitted primes together cost
$O((\ln X)/Y)$ in reciprocal sum.

## 3. The prime count at the second real target

The count of primes satisfying the preceding conditions and
(2) is
$$
                  \gg \frac{X\delta^3}{Q d\ln X}.              \tag{4}
$$
We detail the changes to the conditional local law of
[adjacent runs, Sections 2–5](adjacent-runs.md#2-forcing-the-labels-and-counting-the-sample).
Use its parameter $3d$ in place of $d$, its number of positions
$h=2$ and the single avoidance condition $n+1$ at each unforced
odd prime through $Y$. The independent survival probability is
$\prod_{r\le Y,\ r\nmid 2Q}(1-1/(r-1))\asymp 1/d$
over primes, by Mertens and the bound for the forced reciprocals.

* At every odd prime multiplication of the prime variable by
  $2^j$ permutes the units and multiplies each character by
  a constant of absolute value one. At two the center is even.
  Thus the model on $n$ is uniform on the units other than
  $-1$ at unforced odd primes and fixed at $-1$ at divisors
  of $F$. The growth of $j$ neither increases the number of
  hit classes nor enters the conductor cutoff. The polynomial
  comparison there uses $J=96d+2$ and $Y=2^{90d}$, with
  $Q\exp(CJ\ln Y)\le X^{1/100}$ after reducing $c$.
  Auxiliary primes above $Y$ cost $O(d2^{-100d})$ in the
  primitive twist sum. The other forced charges beyond any
  large fixed $z$ cost $O(z^{-1/2})$ and the unforced tail
  costs $O(1/z)$ as there. With the odd primes above $z$
  removed, the modulus is bounded, so the prime number theorem
  in fixed progressions suffices uniformly for all $j$.
  This gives total normalized mass tending to $\int w$ and
  the conditional finite-residue comparison of their (6).
* The deterministic error in truncating $V$ to $96d$ shifts
  and primes through $Y$ is $O(1/X+2^{-96d}+(\ln X)/Y)$
  since $n\ll X^{6/5}$. The maximum twisted coefficient
  estimate of their Section 3 applies unchanged. The only
  inputs at band primes are the conditional unit law above,
  at most one hit for a specified shift, and geometric
  sparsity of the extra forced primes. Thus under the
  conditioned prime law the Fourier bound is
  $O((1+|t|)^{-4})$ for $|t|\le 2^{6d}$.
* On any subsequence pass to a further one where all fixed
  local prescriptions on $n$ stabilize. The weak limit is
  $\sum_{i\ge1}2^{-i}f_i$, where $f_i$ is the product of the
  Euler factors at the hits on $n+1+i$ in this limiting model.
  As in their Section 4 the mean omitted reciprocal sum at any
  fixed shift above $z$ is $O(1/z)+o(1)$, using the geometric
  forced tail and hit probability $O(1/(r-2)+de^{-2J})$ at
  unforced primes through $Y$. To see that the limit exceeds
  $\rho$ with positive probability, require the unforced primes
  through a large fixed cutoff to avoid $n+2,n+3,n+4$.
  They are at least seven, so this is possible. The first three
  products up to the cutoff are $1/2,1,1/3$, with weighted
  sum $1/4+1/4+1/24>1/2$. This uses $3,5\mid n+1$.
  Independent larger primes have arbitrarily small mean effect.
  The crossing argument of their Section 4 now gives continuous
  density positive at $\rho$. In detail one can damp the first
  fixed number of products by a common factor from zero to one,
  then realize that change in the limit by assigning disjoint
  intervals of unforced large primes to those shifts. Such
  residues avoid $0,-1$, and the uniform density proof skips
  the affected shifts and prime intervals exactly as there.

Finally apply their Section 5 with scale $\delta^3$ and the
center $\rho+4x_0+2x_1\to\rho$. In the Fourier integral the
translation has modulus one and converges at every fixed
frequency, so the same positive limiting density applies.
Every sequence admits the indicated subsequence, giving a
uniform lower bound. Converting smooth weights to counts and
using $\varphi(Q)\le Q$ proves (4).

## 4. The two residual valuations

We can retain a logarithmic valuation window **after** imposing the
exponentially small real tolerance. Put $L=\ln X$. First observe
that for a uniform integer $p$ in **any** arithmetic progression
inside $[2.45X,2.65X]$ containing at least $X^{1/10}$ consecutive
members, with no primality restriction, we have
$$
              \Pr(|V-v|\le\delta^3)\ll \delta^3 L^{C_0}          \tag{5}
$$
uniformly in $v$. Here $C_0$ is absolute.

Indeed use [the marked prime estimate](carry-density.md#3-rapid-decay-in-the-independent-residue-model)
with $A=3$ at frequencies $L^{C_0}\le t\le\delta^{-3}$ and with
the progression of arguments $n+1=2^jp+1$. Truncate to
$J=\lceil 7\log_2 t\rceil$ shifts and $y=t^7$ as there. The
error in $V$ is $O(1/X+2^{-J}+L/y)$ even pointwise. In the
[record comparison (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
the progression step may be arbitrary. Its prime divisors have
fixed residues and the CRT rounding per prescription at the
other primes is the reciprocal of the number of members. Thus
the error is $O(t^{-4}+X^{-1/10}\exp(C'(\ln t)^2))=O(t^{-3})$
by decreasing $c$. In the independent model omit the prime
divisors of the step from the band $(t^\alpha,t^{1/2}]$, retaining
their fixed Euler factors. There are $O(L)$ such primes. For
$C_0>3/\alpha$ the cost in reciprocal sum is $O(t^{-\alpha/2})$,
so the early-hit estimate there still holds (take spare margin
in choosing $\alpha$). In their single-prime sum (9) the loss
is also $O(t^{-\alpha/2})$ by absolute values. The product
lower bound includes every fixed factor, and no other change
is needed in the marking proof. This yields
$|\mathbb E e(tV)|\ll t^{-3}$, with $e(z)=\exp(2\pi i z)$.
Majorizing the interval by a constant times
$(\sin(\pi w)/(\pi w))^2$ with $w=(V-v)/(2\delta^3)$ gives (5)
by Fourier inversion, using the trivial bound below $L^{C_0}$.

For either sign put $B=B_\pm$, $N=(2^jp\pm1)/B$, $R=X/Q$.
Now allow all integers $p$ in the class modulo $Q$ and stated
interval satisfying just the restriction on $V$ in (2). We claim
$$
           \#\{p:v_2(\varphi(N))>4h\}
                     \ll R\delta^3 L^{-4}.                     \tag{6}
$$
All $N$ are odd. Also $(N,Q/B)=1$ since the other forced
residues are distinct from the one in question at their
respective primes. For any potential divisor $s$ of $N$ the
progression step $2^jQ/B$ is coprime to $s$. Hence imposing
$s\mid N$ before restricting $V$ leaves an arithmetic progression
of $\asymp R/s$ prime candidates for $s\le X^{0.85}$.
It has length at least $X^{1/10}$, so the real restriction
reduces this upper bound to $O(R\delta^3 L^{C_0}/s)$ by (5).

For odd $s$ put $W(s)=\sum_{r\mid s}v_2(r-1)$ over primes.
By Brun–Titchmarsh and partial summation,
$\sum_{r\le X,\ 2^l\mid r-1}1/r\ll (1+l+\ln L)2^{-l}$ for
$l\ge1$ over primes. Up to $2^{2l}$ use all candidates
$1+2^l k$ with $k\ge1$, and above it use
$\pi(y;2^l,1)\ll y/(2^l\ln y)$. Thus
$$
 \sum_{s\le X,\ s\text{ odd}}2^{W(s)/2}/s
 \le\prod_{2<r\le X}\left(1+\frac{2^{v_2(r-1)/2}}{r-1}\right)
 \ll L^{C_1}
$$
for an absolute $C_1$, by summing the reciprocal bound against
$2^{l/2}$.
Thus cases with a divisor $s\le X^{0.85}$ and $W(s)>2h$
contribute $\ll R\delta^3 L^{C_0+C_1}2^{-h}$.
Since $N\ll X^{6/5}$ we have $X^{0.85}>N^{2/3}$.
Start with the prime factors of $N$, counting multiplicities.
Merge the two smallest entries repeatedly until only two entries
remain, padding with ones if needed. Whenever all starting primes
are $\le X^{0.85}$, the two survivors are $\le X^{0.85}$ since
every merge costs at most $N^{2/3}$. If a prime $P>X^{0.85}$
occurs use $P$ and $N/P$. Thus by subadditivity of $W$ the only
cases left in (6) have $P>X^{0.85}$ with $v_2(P-1)>2h$.

Write $N=sP$, so $s\le X^{0.36}$ for large $X$.
As $j\ge300d>2h$ this requires $Bs\equiv\pm1\bmod 2^{2h}$,
and (3) guarantees $s>2^h$. Summing the bound from (5)
over this one residue class costs
$$
           O(R\delta^3 L^{C_0}(2^{-h}+2^{-2h}L)).
$$
Choosing $H$ sufficiently large proves (6), negligible compared
with (4). Neither $C_0$ nor $C_1$ depends on $H$.

## 5. Reading both bits

Take $C>5H$ sufficiently large also for the tuning step above.
For any remaining prime put $t=v_2(a_{n-1})$ and $r=v_2(a_{n+1})$.
Repeated odd prime factors do not change their contributions
to $v_2(\varphi)$, so (6) and the forced primes give
$$
        b_0\le t\le b_0+4h,\qquad b_1\le r\le b_1+4h<t.
$$
The $q_i$ force $2^{200d}\mid a_{n-i}$ for $2\le i\le200d+1$.
Consequently $v_2(P_{n-1})=t$. Also $v_2(a_n)\ge j-2>t$.
The two prefix differences are $P_{n-1}+a_n$ and
$2P_{n-1}+a_n+a_{n+1}$, of valuations exactly $t$ and $r$.
Hence $m_0=t+1$ and $m_1=r+1$. There are only $(4h+1)^2$
possible pairs of precisions. Restrict to the most frequent one.
By (4), (6) and $Q\le X^{1/400}$ this leaves at least
$X^{0.99}$ primes. This proves (1).
