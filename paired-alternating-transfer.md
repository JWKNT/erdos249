# Separating the two contributions to alternating sums

Keep the interval $I$, operators $\mathcal W_r$ and sums $A=A_M$, $E=E_M$ of
[the alternating estimates](paired-alternating.md#1-statement). In particular
$A$ is the sum of the individually centered proper-divisor differences.
Write $Z=A-E$ and average over $t\in I$.

**Theorem.** For each fixed $\epsilon>0$ there is $c=c(\epsilon)>0$ such
that, uniformly for all the specified gaps, steps, operators, lengths and
references,
$$
 \left|\mathbb E A^2-\mathbb E E^2-\mathbb E Z^2\right|
         \le \epsilon\,\mathbb E Z^2+O_\epsilon(X^{-c}).       \tag{1}
$$
In particular $\mathbb E A^2\ge\mathbb E E^2-O(X^{-c_0})$ for some
absolute $c_0>0$. This compares the actual integer labels after scaling
with the tail energy, including at scales where $1/(m\ln m)$ would be too
large an error. Rationality implies $Z=0$ eventually. The proof gives
no positive lower bound on $\mathbb E Z^2$.

The other unconditional estimate used here is that for every fixed $\eta>0$
there is $c_1=c_1(\eta)>0$ such that
$$
                    \Pr(|E|>\eta)\ll_\eta X^{-c_1}.           \tag{2}
$$
This saves a power for fixed thresholds even though the root mean square
bound in the alternating estimates only saves logarithms.

## 1. Doubling and the cross term

The weights in $\mathcal W_r$ are integral and sum to zero. Reducing
$A-E$ modulo one therefore gives
$$
 Z(t)\equiv\mathcal W_r D_\infty(2r)\pmod1.
$$
The [affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
in $D_\infty$ gives a term constant in $r$ and a fixed multiple of $2^t$.
Consequently $Z(t+1)\equiv 2Z(t)\pmod1$ throughout the interval. The
availability of all twelve offsets $j$ lets us advance one exponent at a
time.

When $|Z(t)|<1/4$, we have $2|Z(t)|=\|Z(t+1)\|\le |Z(t+1)|$,
where $\|\cdot\|$ denotes distance to the nearest integer. Otherwise
$|Z(t)|\le4Z(t)^2$. Summing, allowing $1/4$ for a final small entry,
gives
$$
              \sum_I |Z|\le8\sum_I Z^2+1.                    \tag{3}
$$
On $|E|\le\eta$ bound $2|EZ|$ by $2\eta|Z|$. On the complement use
$2|EZ|\le(\epsilon/2)Z^2+2E^2/\epsilon$. By
[the uniform estimate (3)](paired-alternating.md#1-statement),
$|E|\ll m$. Thus (2) and (3), with $\eta=\epsilon/32$, give (1) by
expanding $A^2=(E+Z)^2$ and decreasing the exponent to absorb $m^2$.

## 2. A shorter divisor sum

Use $R=X^{1/32}$ in [the truncation estimate (4)](paired-alternating.md#1-statement).
As $N=\lfloor X^{.8}\rfloor$, this gives
$\|E-E_{M,R}\|_2\ll X^{-1/65}$, enough for (2) by Chebyshev's inequality.
For each of the $4m$ slots of $E_{M,R}$ write
$$
 u=t+m+h+\delta,\qquad 1\le h\le m,\qquad
 \delta\in\{0,G,3H,G+3H\}.
$$
The factor $F_U(u+6Hr)=F_U(u)$ is constant in $r$, with $U=\Pi p_*$.
We can replace $(u+6Hr)/2^m$ by $u/2^m$ at total cost
$O((HN/X)\ln(2R))=o(1)$ pointwise. Indeed
$$
 W_d(u)=\mathcal W_r\mathbf1_{d\mid u+6Hr}
$$
has magnitude at most one for $(d,U)=1$, including on each prefix of
the operator, since the alternating progression selects at most one class of odd modulus $d/(d,q)$, and in the difference operator both progressions select a class modulo $d$ by smoothness of $q$. In particular
$|\mathcal W_r[r\mathbf1_{d\mid u+6Hr}]|\ll N$ by partial summation.
For the difference operator, use a common weight $a+qk$ and bound
the extra term by $M|a-b|\ll N$. This proves the stated cost after
summing $1/d$ through $R$ and using $\sum_h 2^{-h}\le1$.

As $|u/2^m|\le4$, it suffices to prove for each fixed $\rho>0$,
uniformly in the slot, that
$$
 \Pr\left(\left|B(u)\right|>\rho\right)\ll_\rho X^{-c_2(\rho)},
 \qquad B(u)=\sum_{\substack{1<d\le R\\(d,U)=1}}
                    \frac{\mu(d)}d W_d(u).                     \tag{4}
$$
Indeed take $\rho=\eta/64$ and sum the probabilities over the $4m$
slots, decreasing the exponent if necessary.

## 3. Divisors made up mostly of smaller primes

Fix $0<\alpha<1$ to be chosen in terms of $\rho$ and put
$Y=m^{1+\alpha}$. Write a squarefree $d$ as $bc$, with all primes of
$b$ in $(P,Y]$ and all primes of $c$ above $Y$. For $b\ge c$ we must
have $b>1$. By Mertens' product estimate,
$$
 \sum_{c\le b}\frac1c\ll 1+\frac{\ln b}{\ln Y},
$$
where the sum retains the prime restrictions on $c$. Indeed if $b>Y$
one can use $\prod_{Y<p\le b}(1+1/p)$. Also, keeping the indicated
prime support and squarefreeness on $b$ but dropping its size cutoff,
$$
 \begin{aligned}
 \sum_{b>1}\frac1b
       &=\prod_{P<p\le Y}(1+1/p)-1\le O(\alpha)+o(1),\\
 \sum_b\frac{\ln b}b
       &=\prod_{P<p\le Y}(1+1/p)
                  \sum_{P<p\le Y}\frac{\ln p}{p+1}
          \ll \alpha\ln m+1.
 \end{aligned}
$$
Here $P=m/10$, and the last bound follows by summing the prime counting
upper bound on dyadic intervals. The constants are absolute. Hence the
total absolute contribution from $b\ge c$ is $O(\alpha)+o(1)$. Choose
$\alpha$ small enough that this is below $\rho/2$ for large $X$.

## 4. High moments for the remaining divisors

In the rest of (4) we have $c>\sqrt d$ and $d>Y$. Denote the contribution
from $D<d\le\min(2D,R)$ by $B_s$, where $D=2^{s-1}Y$ and $s\ge1$.
Let $k$ be the largest even integer at most $\ln X/(4\ln(2D))$.
Since $D<R$, we have $k\ln D\gg\ln X$ and $k=O(m)$.

In the expansion of $\mathbb E B_s^k$ each product of $k$ functions
$W_{d_i}$ has period dividing $[d_1,\ldots,d_k]\le(2D)^k$, where
brackets denote least common multiple. Replacing each average by its
mean on a full period costs in total
$$
       \ll \frac{(2D)^k}{X}\left(\sum_{D<d\le2D}\frac1d\right)^k
           \le X^{-3/4+o(1)}.
$$
In the complete mean the residues of $u$ at distinct primes are independent.
If a prime $p>Y$ occurs in just one of the $d_i$, averaging over that residue
replaces $W_{d_i}(u)$ by $W_{d_i/p}(u)/p$. This follows term by term
from the divisibility test, with $W_1=0$. Even if $p\mid q$ for the alternating operator, each fixed term selects one residue of $u$ modulo $p$. Perform all such averages
and bound the remaining functions by one.

Put $\gamma=\alpha/(4(1+\alpha))$. For each divisor insert the majorant
$1\le c^\gamma D^{-\gamma/2}$, then drop all remaining restrictions
except prime support and squarefreeness. The absolute sum of weighted
complete means is bounded by
$$
 D^{-k\gamma/2}
 \prod_{P<p\le Y}(1+1/p)^k
 \prod_{p>Y}\left(1+\frac{k}{p^{2-\gamma}}
      +\sum_{l=2}^k\binom{k}{l}p^{-l(1-\gamma)}\right).        \tag{5}
$$
The extra $1/p$ in the singleton term is the gain from averaging.
Since $kY^{-1+\gamma}=o(1)$, the sum over $l\ge2$ at any prime is
$O(k^2p^{-2+2\gamma})$ by the binomial bound. The logarithm of the
products in (5) is
$$
             O(k)+O(k^2Y^{-1+2\gamma})=O(k)
$$
since $kY^{-1+2\gamma}\ll m^{-\alpha/2}$. In particular
$$
         \mathbb E |B_s|^k
             \le D^{-k\gamma/2}\exp(O(k))+X^{-3/4+o(1)} .
$$
Apply Markov's inequality at threshold $\rho/(4s^2)$. The logarithm of
the loss is $O_\rho(k(1+\ln s))=o(k\ln D)$ uniformly, since
$\ln D=\ln Y+(s-1)\ln 2$. Thus the exceptional probability in every
band is $O_\rho(X^{-c_3})$ for some $c_3=c_3(\rho)>0$. There are
$O(m)$ bands and the thresholds sum to less than $\rho/2$. Together
with Section 3 this proves (4), and hence (2) and the theorem.
