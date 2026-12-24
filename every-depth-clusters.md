# Equal totients and an odd pairing at almost every exact depth

We strengthen the depth conclusion of
[the local construction](local-equal-clusters.md). The obstacle there is
that the centers are multiples of many small primes. For instance if
$3\mid n$ and $K\equiv2\bmod3$, the intended prime $n-1-K$ is a
multiple of three. We put the small prime powers into the **differences**
of the multipliers. This leaves the common center residue free to vary.

## 1. Statement

Fix $7/12<\gamma<1$, $r\ge2$ and $0<\epsilon<1$. Put
$$
 L=\ln X,\qquad \lambda=\ln L,\qquad
 z=\left\lfloor\frac{\ln\lambda}{10k}\right\rfloor,\qquad
 W=\operatorname{lcm}(1,\ldots,z),\qquad \eta=\frac1{z\ln z},
$$
where $k=k(r,\gamma)$ is a sufficiently large fixed integer. Write
$a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$ for $n\ge3$, and
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$.

For every sufficiently large $X$ and every interval
$[Y,Y+X^\gamma]\subset[2.4X,2.7X]$, all but $O(\eta X)$ integer
depths $K\in[X,1.03X]$ have the following property. The exceptional
set can depend on the interval.

There is one list of gaps and one list of levels
$$
               (2-\epsilon)\lambda<m_1<\cdots<m_r<2\lambda .
$$
For **each** choice of $j\in\{1,\ldots,r\}$ there are
$\gg X^\gamma/L^{k+3}$ disjoint groups of centers
$n_1<\cdots<n_r$ in the interval, with these same gaps and levels,
satisfying
$$
\begin{aligned}
 \varphi(n_1)&=\cdots=\varphi(n_r),&
 W&\mid n_i-n_{i'} ,& |n_i-n_{i'}|&\asymp\lambda\quad(i\ne i'),\\
 v_2(P_{n_i-1})&=m_i-1,&
 |s_{n_i}-s_{n_{i'}}|&\ll \eta X,\\
 u_i&=n_i-1-K,& u_j&\text{ is prime }3\bmod4,&
 a_{u_i}&\text{ is even for }i\ne j .
\end{aligned}                                                     \tag{1}
$$
Thus the odd member can be on either side of the same signed
two-position pattern. The groups used for different choices of $j$
are different. The lists can depend on $K$.

For $i<i'$ with one of them equal to $j$, put signs $+1,-1$ at
$u_i,u_{i'}$. The current pairing is odd. At depths $K,K+1$
the first differing bits are exactly $m_i,m_i+1$, respectively,
and **both** the prefix difference and the real tail difference
double. Indeed the incoming half-totients cancel. All current positions
remain in the legal range $[K'+3,2K'+2]$ for $K'=K,K+1$.
Every fixed positive integer divides all gaps eventually, so the
[two tests with a hypothetical rational denominator](local-equal-clusters.md#6-two-fixed-order-parameters-and-one-short-testing-window)
still apply. The normalized real bound $O(\eta X/2^{m_i})$ grows.

A [finite check with four gaps](experiments/adjacent/cluster_depths.md)
isolates the small-prime obstruction and tests two families that
change the available residues.

## 2. Moving the common residue

Choose $g_i=iD+i^2$ for $1\le i\le k$, with $D$ a sufficiently
large fixed integer. Write $d_i=g_i-g_{i-1}$ for $i\ge2$ and fix
$c>0$ such that
$$
                2-\epsilon<c d_2<c d_k<2-\epsilon/2.
$$
For one integer $1\le A\le z^2$ put
$$
 h_i=1+W(A+g_i),\qquad Q=2\operatorname{lcm}(h_1,\ldots,h_k),
 \qquad M=\prod_{p\le z}p .
$$
Choose $A$ so that
$$
             \sum_{p\mid\prod_i h_i}\frac1p\ll_k\eta.          \tag{2}
$$
All prime factors exceed $z$. For $z<p\le z^2$, a uniform $A$ gives
$p\mid h_i$ with probability at most $1/p+1/z^2$. The sum of
$p^{-2}$ over primes above $z$ is $O(\eta)$ by partial summation,
and $z^{-2}\sum_{z<p\le z^2}1/p=O(z^{-2})$. Above $z^2$ each
$h_i$ has $O(z/\ln z)$ prime factors since $\ln h_i=O(z)$. This
proves (2) by averaging.

For each desired common center residue $l\bmod4$ take $a=0$ for
odd $l$, $a=1$ for $l=2$, $a=2$ for $l=0$. Choose a prime $P$ so that
$$
 U=2^a P\prod_i h_i,\qquad UW=(c+o(1))\lambda.
$$
Indeed $W=\exp((1+o(1))z)$ and $\prod_i h_i\le\lambda^{1/10+o(1)}$.
The target for $P$ exceeds $\lambda^{3/4}$ eventually, so the prime
number theorem suffices. In particular
$$
 UQM\le\lambda^2,\qquad
 \sum_{p>z,\ p\mid UQM}1/p\ll_k\eta .                          \tag{3}
$$
Use the candidates and forms
$$
         N_i=U(Qt+h_i),\qquad f_i=(Q/h_i)t+1,\qquad N_i=Uh_i f_i .
$$
When $f_i$ is prime it exceeds $Uh_i$, so
$\varphi(N_i)=\varphi(U)h_i(f_i-1)=\varphi(U)Qt$.
The gaps are $UW(g_i-g_{i'})$.
Groups for different $t$ are disjoint since $h_k<Q$.

Besides $l$, prescribe any unit residue modulo the odd part of $M$.
Denote this joint choice by $b$. At each odd prime $p\le z$ the
$N_i$ all reduce to $U(Qt+1)$ with $UQ$ invertible, so exactly one
class of $t$ gives the prescribed residue. All $f_i$ are then units.
Since $Q$ is twice an odd number and $h_i\equiv1\bmod4$, one
parity of $t$ works for odd $l$ and either works for even $l$.
Fix one such progression $t=t_0+Ms$ with $0\le t_0<M$.

Requiring all candidates in the given interval leaves an interval
of $s$ of length $T\sim X^\gamma/(UQM)$ at $x\asymp X/(UQM)$.
The forms $f_i=\alpha_i s+\beta_i$ are distinct, primitive and
admissible. Indeed $\alpha_i=(Q/h_i)M$ has valuation two at 2,
$\beta_i=(Q/h_i)t_0+1$ is coprime to $\alpha_i$, small primes have
no roots, and each prime $p>z$ has at most $k<p$ roots in total.
All coefficients are $\le\lambda^2$ eventually.

## 3. Uniform counts on each progression

Let $\nu_p$ count roots of $\prod_i f_i$ modulo $p$. Put
$$
 \mathfrak S=\prod_p(1-\nu_p/p)(1-1/p)^{-k},\qquad
 N_*=\mathfrak S T/L^k.
$$
We need constants independent of $b,z$. Here $\mathfrak S\gg_k 1$
since $\nu_p=0$ for $p\le z$ and for larger primes the factors are
at least $1-O_k(1/p^2)$. All but finitely many have $\nu_p=k$
for each system of forms.

For some fixed $\rho>0$ call $s$ rough if no $f_i$ has a prime
factor $\le X^\rho$. We have the following bounds.

* There are $\gg N_*$ rough $s$ with at least $r+1$ prime forms.
* In any one class modulo $d$ with $T/d\ge X^\xi$,
  $\xi=(\gamma-1/2)/2$, the number of rough $s$ is at most
$$
           C\frac{N_*}{d}
                  \prod_{p\mid d,\ p>z}(1-k/p)^{-1}.           \tag{4}
$$

For the first bound use [Maynard, Proposition 6.1 and (6.2)–(6.10)](https://arxiv.org/pdf/1405.2593#page=8)
as in [the local proof](local-equal-clusters.md#2-choosing-the-multipliers).
Keep the singular series in (6.10). With $B=1$, $\theta=1/60$,
prime density parameter $1/2$ and threshold $r$, the sum is
$\gg\mathfrak S T L^k$ for sufficiently large fixed $k$. Positive
summands have all forms rough (decrease $\rho$ once), at least
$r+1$ prime forms, and weight $O_{k,\gamma}(L^{2k})$ by (6.3).

For uniformity, take the exponent margin in
[Maynard's (6.28)](https://arxiv.org/pdf/1405.2593#page=12)
smaller than both $\gamma-7/12$ and $1/120$. Apply it at
$\alpha_i x+\beta_i$ with interval length $\alpha_i T$ and
moduli $\alpha_i q$ for $q\le x^\theta$. The coefficients are
$L^{o(1)}$. The prime number theorem in these short intervals
and (6.28) at $q=1$ give the required prime density after
multiplication by $\varphi(\alpha_i)/\alpha_i$. The main term for
a progression in $s$ uses
$\varphi(\alpha_i q)/\varphi(\alpha_i)$ as in Hypothesis 1.
Replacing the total prime count by that for the form costs at most
an extra $O(\ln x)$ factor in the error since
$\sum_{q\le x^\theta}\varphi(\alpha_i)/\varphi(\alpha_i q)\ll\ln x$.
Taking extra logarithmic savings gives uniform constants in that
hypothesis. The interval conditions on the integers are immediate.

For (4) apply the [elementary upper sieve](odd-valuations.md#11-a-sieve-in-one-progression)
in the progression variable with length $T/d$, cutoff $X^\kappa$,
and $\kappa$ small in terms of $\xi,k,\rho$. Use the actual $\nu_p$
classes for $p\nmid d$ and skip $p\mid d$. The proof there works
for variable counts through $k+1$, dropping primes with zero roots.
The mean log divisor is $O_k(\kappa\ln X)$ and the remainder
$O((T/d)^{6/100})$ is absorbed. Mertens' product bounds the full
sieving product by $O(\mathfrak S/L^k)$ since the omitted singular
series tail is bounded below uniformly. Skipping the indicated
primes gives (4).

## 4. Keeping the levels and real comparison

We spell out the changes to
[Sections 3–5 of the local proof](local-equal-clusters.md#3-the-valuations-on-the-candidate-forms-stay-small).
All losses here are measured relative to $N_*$.

First discard rough $s$ where a prime $p\mid f_i$ has
$p\equiv1\bmod 2^B$, for a sufficiently large fixed $B>2$.
For $p\le\sqrt X$ apply (4) with $d=p>X^\rho$, then sum
$1/p$ in that class. The cost is $O(2^{-B}N_*)$ by the prime
number theorem in fixed progressions. For $p>\sqrt X$ write
$f_i=wp$. Then $w\ll\sqrt X$ is rough, $(w,\alpha_i)=1$, and
$f_i\equiv w\bmod 2^B w$ gives at most one class of step
$2^{B-2}w$. In (4) the product is bounded since $w$ has
$O_\rho(1)$ prime factors all above $X^\rho$. The sum of $1/w$
is $O_\rho(1)$ by the Euler product over $X^\rho<p\ll\sqrt X$.
Again the cost is $O(2^{-B}N_*)$, with constants independent of
$B$. On the remaining set
$$
 v_2(a_{N_i})=v_2(\varphi(U))-1+v_2(\varphi(f_i))=O(\ln\lambda),
 \qquad 0\le v_2(\varphi(f_i))\ll_{B,\rho}1.                  \tag{5}
$$
Here $h_i$ is odd and $f_i$ coprime to $Uh_i$ by roughness.

Put $R=\lfloor(2-\epsilon/3)\lambda\rfloor$. For every
$F=N_i-v$ with $1\le v\le R$ that is not another candidate,
we can impose $2^R\mid a_F$ simultaneously at cost $o(N_*)$.
In fact the slopes, intercepts and nonzero determinants of the forms
are bounded by $\lambda^{10}$ eventually. Above this bound $F$ has a
root distinct from all $k$ roots. Apply (4)'s sieve for $d=1$ with
the extra root independently forbidden with probability
$1-\exp(-\alpha w_p)$ at $\lambda^{10}<p\le X^\kappa$, where
$w_p=\min(J,v_2(p-1))$. As in
[the valuation estimate](local-equal-clusters.md#4-the-other-positions-have-high-valuations),
the count failing for one $F$ is
$$
 \ll N_*\exp\left(\alpha R-
      \sum_{\lambda^{10}<p\le X^\kappa}\frac{1-e^{-\alpha w_p}}p\right)
 \ll N_* L^{-\delta}
$$
for some fixed $\delta>0$. The derivative of the mean in the prime
sum at zero is $2-2^{1-J}$. First choose $J$ large and then
$\alpha>0$ small. Removing primes through $\lambda^{10}$ costs
$o(\lambda)$ in the exponent. Sum over $O(\lambda)$ forms.

For the real comparison all $N_i+v$ at fixed $v$ have identical
prime divisors through $z$, counting each only once. For each $i,v$
with $1\le v\le\lceil\log_2(1/\eta)\rceil$,
$$
 \sum_{s\ {\rm rough}}\ \sum_{p>z,\ p\mid N_i+v}1/p\ll \eta N_* .
$$
Primes dividing the slope cost this much by (3) and (4) at $d=1$.
For the others up to $\sqrt X$, apply (4) at $d=p$ and sum
$O(N_*/p^2)$. Larger primes contribute $O(X^{-1/2})$ per argument.
Weight by $2^{-v}$ and sum over $i,v$. Markov's inequality leaves
$\gg N_*$ good clusters with total weighted loss $O(\eta)$ each.
The omitted tail costs $O(\eta X)$ and the argument differences cost
$O(\lambda)$. The product formula for $\varphi(n)/n$ now gives
the real bound in (1).

For $i\ge2$, only $N_{i-1}$ survives in $P_{N_i-1}\bmod 2^R$,
since $UW d_i<R$ with room for (5), and $2UW d_2>R$. Thus
$$
                 1+v_2(P_{N_i-1})=UW d_i+v_2(a_{N_{i-1}}).
$$
These levels are in the claimed range and increase strictly, since
successive spacings differ by $2UW\asymp\lambda$.

Drop index 1 and take $r$ prime indices from those remaining.
Pigeonhole on their indices and the valuations in (5). This costs
a bounded factor independent of $z$. For this $b$ we now have
$N\asymp N_*$ groups with the same gaps and levels. In particular
$N\gg X^\gamma/L^{k+1}$ by (3). At each rank their centers $n$
are a single affine function of the selected parameters $s$,
with slope $UQM$. The count in each class of $s\bmod d$ still
obeys (4) with $N$ in place of $N_*$, up to a constant.

## 5. Averaging prime translates at one rank

Fix $b$ and one rank $j$, and let $n$ range over its $N$ centers.
Put $y=\lfloor Y\rfloor$ and $D_z=M/\varphi(M)$. For $X<m\le2X$ set
$$
 F(m)=\sum_n \mathbf1_{\mathbb P}(m+n-y)\ln(m+n-y),\qquad
 \mathcal A=\{m:(m+n-y,M)=1\}.
$$
The definition of $\mathcal A$ is independent of the chosen $n$.
Its size in the interval is $X/D_z+O(M)$ and $F$ vanishes outside it.
The prime number theorem gives $\sum_m F(m)=NX(1+O(L^{-3}))$.
We claim
$$
     \sum_m |F(m)-ND_z\mathbf1_{\mathcal A}(m)|^2
                   \ll \eta D_z XN^2.                          \tag{6}
$$

Use [Matomäki, Radziwiłł and Tao, Theorem 1.3(i)](https://arxiv.org/pdf/1707.01315#page=8)
with $H=\lceil X^\gamma\rceil+1$, $h_0=0$ and log saving $A=k+10$.
The exponent $\gamma$ lies strictly between $8/33$ and one.
For each off-diagonal pair, majorize the product of prime weights by
the corresponding von Mangoldt product. Shifting the interval back
to $(X,2X]$ costs $O(HL^2)$ per pair. There are $O(HL^{-A})$
exceptional differences, each used at most $N$ times and costing
$O(XL^2)$ per occurrence. The diagonal costs $O(NXL^2)$.
With the lower bound for $N$, this gives
$$
    \sum_m F(m)^2\le X\sum_{n\ne n'}\mathfrak S_2(n-n')
                                    +O(XN^2L^{-3}),
$$
where $\mathfrak S_2$ is the ordinary prime-pair singular series.

Every nonzero difference $h=n-n'$ is divisible by $M$. Thus the
local factors through $z$ give exactly $D_z$, and
$$
 \mathfrak S_2(h)=D_z\prod_{p>z}\left(1-\frac1{(p-1)^2}\right)
                   \prod_{p>z,\ p\mid h}\left(1+\frac1{p-2}\right).
$$
In the last product the primes dividing the slope $UQM$ cost
$1+O(\eta)$ by (3). Expand the rest over squarefree divisors
$d\mid h$ with weight $\prod_{p\mid d}1/(p-2)$. Those above
$X^{1/10}$ contribute $X^{-1/10+o(1)}$ per difference by the
divisor bound. For $1<d\le X^{1/10}$, after fixing $n$, the other
parameter $s'$ lies in one class modulo $d$. Applying (4), the
sum of these nonempty products over pairs divided by $N^2$ is at most
$$
 C\left(\prod_{p>z}
       \left(1+\frac1{p(p-2)(1-k/p)}\right)-1\right)\ll\eta.
$$
The empty product costs at most one. Consequently the second moment
is at most $(1+O(\eta))D_z XN^2$, which proves (6) on expanding
the square.

## 6. Almost every depth

For a given $K$ use $m=y-1-K$, which lies in $(X,2X]$. Call $b$
eligible when $l\equiv K\bmod4$ and $m\in\mathcal A$.
For such $K,b$ all current positions are $3\bmod4$. At fixed $b$,
by (6) at most $O(\eta X/D_z)$ eligible $K$ have
$F(m)<ND_z/2$. At every other eligible depth at least
$ND_z/(4L)$ of the groups have their rank-$j$ position prime.

We can discard groups with another odd half-totient. For an odd
argument $3\bmod4$ this requires a prime or a higher prime power,
by the product formula. For each group and each other rank,
the [two-prime upper sieve](pair-split.md#4-obtaining-the-odd-pairing)
at the fixed nonzero shift $|n_i-n_j|\ll\lambda$ gives
$O(X\lambda/L^2)$ such depths when the rank-$j$ position is
prime. This loose bound also absorbs $O(\sqrt X L)$ higher powers.
After summing over groups, the number of depths losing more than
$ND_z/(8L)$ groups is $O(X\lambda/(LD_z))=o(\eta X/D_z)$.
Take a union over all $r$ ranks. For each $b$, at most
$O(\eta X/D_z)$ eligible depths fail for even one rank.

Finally there are $4\prod_{2<p\le z}(p-1)$ choices of $b$.
Each $K$ permits at least $\prod_{2<p\le z}(p-2)$ of them,
since at most one unit residue at each odd prime conflicts with
$K+1$. The eligible fraction is at least
$$
   \frac14\prod_{2<p\le z}\frac{p-2}{p-1}\gg\frac1{D_z}
$$
by convergence of $\prod_{p>2}(1-1/(p-1)^2)$ to a positive number.
Sum the failure counts over $b$ and divide by this minimum number
of eligible choices. Only $O(\eta X)$ depths fail for every
eligible $b$. At each remaining depth pick one successful $b$ for
all ranks. The retained count $ND_z/(8L)$ is more than sufficient
for (1). This proves the assertion.
