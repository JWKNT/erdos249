# Concentration at a marked forward offset

Use the notation and progression of [successive ties](successive-ties.md#3-preparing-the-marked-offsets).
Take a set $\mathcal I$ of $J_0\sim s$ positive offsets through
$h$, and exclude divisibility of every $cu+i$ for $i\in\mathcal I$ by primes
$z<p\le Y$ outside the slope. Thus $L=\ln X$, $B=\lceil\ln L\rceil$,
$h=\lfloor\sqrt L/B\rfloor$, $Y=e^{2h}$, $s=\lfloor h^{.62}\rfloor$,
$z=L/B$. Fix a multiplier $c$, write $a=cW$, and use the $N_0$
consecutive progression parameters for $u$. Write **hit** for
$cu-1$ prime together with these exclusions, of
model weight $\mu=\prod_{z<p\le Y}(1-J_0/(p-1))$ up to a factor $1+o(1)$ conditional on the prime. We use only
$a=X^{o(1)}$, $N_0=X^{1-o(1)}$ and the same sieve conditions
through $Y$. In particular the marked auxiliary primes above
$Y$ can belong to $a$.

For each $i\in\mathcal I$ put $w(p)=v_2(p-1)$. Except on
$$
                    \ll N_0\mu(B/L)B^{-6}
$$
hits, uniformly for each fixed choice of $i$,
$$
 \left|\sum_{\substack{Y<p\le X^{.01}\\ p\nmid a,\ p\mid cu+i}}
             w(p)-B\right|\le C\sqrt{B\ln B}.
$$
The cutoffs leave the forced slope factors and primes above
$X^{.01}$ to be counted separately. The same proof gives any
fixed power of $B^{-1}$ in the exception bound by increasing $C$.

## Sieve factors

Put $Z=X^{1/B^3}$. Use independent uniform parameter residues
at each prime. We use three nonnegative upper bounds.

* On $z<p\le Y$ impose the exclusions and avoidance of the predecessor
  root. The even Bonferroni polynomial $U_1$ through order
  $C_1sB+O(1)$ has mean $\ll\mu B/\ln Y$, by the single-list
  version of [Section 6](close-prime-ties.md#6-occupancy-and-selection).
  Indeed the product away from the slope is
  $\prod(1-(J_0+1)/p)$, which factors as the conditional avoidance
  product times $\prod(1-1/p)$. The omitted slope primes cost
  $1+o(1)$. With $C_1$ sufficiently large the last symmetric sum
  is smaller than the product by the factorial bound.
* On $\mathcal P=\{Y<p\le Z:p\nmid a\}$ forbid the predecessor
  root. Let $R$ count these roots hit and $U_2$ be the even
  Bonferroni polynomial through order $\ell=100B$.
  Then
  $$
       1_{R=0}\le U_2\le 1_{R=0}+\binom R\ell,\qquad
       \mathbb E\binom R\ell\le (2B)^\ell/\ell!\le e^{-10B}.
  $$
  In particular $\mathbb E U_2\ll\ln Y/\ln Z$ by Mertens.
* On $Z<p\le X^\epsilon$, $p\nmid a$, forbid the predecessor
  root with the [Selberg upper square](odd-valuations.md#11-a-sieve-in-one-progression)
  $U_3$ using one root, cutoff $N_0^{.01}$ and sufficiently
  small fixed $\epsilon>0$. Its mean is $\ll\ln Z/L$.
  We may further omit primes dividing any one $d\le X^{.1}$
  here at cost $1+o(1)$ in the product bound, by the number
  of slope and omitted factors above $Z$.

Thus $\sum_u 1_{\rm hit}\ll N_0\mu B/L$. More generally this
bound gains a factor $1/d$ on any one extra progression of
step $d\le X^{.1}$ supported above $Z$, by omitting its primes
from $U_3$. In fact the model means multiply by independence.
Replacing model expectations times $N_0$ by actual sums costs
at most $N_0^{.06}X^{o(1)}$ by expanding and rounding each
progression. The first two polynomials have absolute coefficient
sums at most
$$
      (1+(J_0+1)Y)^{O(sB)}(1+Z)^{O(B)}=X^{o(1)}
$$
in progression indicators, and for the square use the cited
rounding bound. This error is negligible even with the $1/d$
factor. We may also insert any nonnegative polynomial of
absolute coefficient sum $X^{o(1)}$ in indicators at $\mathcal P$,
keeping the product with $U_2$ inside one expectation.

## Centered moment on the first range

Write $S_i=\sum_{p\in\mathcal P}w(p)1_{p\mid cu+i}$ and put
$\lambda=\sum_{p\in\mathcal P}w(p)/(p-1)$.
By [the weighted prime sums](prime-poisson.md#1-weighted-prime-sums),
$$
 \lambda=2(\ln\ln Z-\ln\ln Y)+O(1)=B-4\ln B+O(1),
 \qquad \sum_{p\in\mathcal P}\frac{w(p)^2 2^{w(p)/8}}{p-1}\ll B .
$$
Omitting slope primes costs $o(1)$ in the first sum since
there are $O(L)$ of them with individual cost $O(L/Y)$.

In the model conditional on $R=0$, the indicators in $S_i$
are independent Bernoulli variables of means $1/(p-1)$,
since $0<i+1<p$. Conditional instead on any $\ell$ specified
predecessor roots being hit, the indicators there vanish
and the rest are independent with means $1/p$. In this
second model the total mean differs from $\lambda$ by $o(1)$,
using $\ell O(L/Y)+\sum_{p>Y}O((\ln p)/p^2)=o(1)$.

In either model, for $|\theta|\le (\ln 2)/8$ the exponential
moment of $\theta(S_i-\lambda)$ is at most
$\exp(O(B\theta^2)+o(1))$ by expanding each centered factor
and using the weighted bound above. With $r=\lceil\ln B\rceil$
and $\theta=\sqrt{r/B}$, use both signs and
$|x|^{2r}\le(2r)!\theta^{-2r}(e^{\theta x}+e^{-\theta x})$.
The conditional moment of $(S_i-\lambda)^{2r}$ is
$\le(C_2Br)^r$ in each case. Expanding $\binom R\ell$ over
the specified roots now yields
$$
   \mathbb E[U_2(S_i-\lambda)^{2r}]
                 \ll(\ln Y/\ln Z)(C_2Br)^r .
$$
The moment polynomial has absolute coefficient sum at most
$(O(B+LZ))^{2r}=X^{o(1)}$. Hence the sieve bounds give
$$
      \sum_{\rm hits}(S_i-\lambda)^{2r}
                       \ll N_0\mu(B/L)(C_2Br)^r .
$$
Markov's inequality gives the stated exceptional count at
threshold $C_3\sqrt{B\ln B}$ for large enough $C_3$.

## Remaining primes through the power cutoff

Partition the distinct nonslope factors of $cu+i$ in
$(Z,X^{.01}]$ greedily into groups of product at most $X^{.1}$.
Every completed group except the last has product greater
than $X^{.09}$, so at most 13 groups suffice. If their total
weight exceeds $13C_4\ln B$, some squarefree divisor $d$
with these prime factors and $d\le X^{.1}$ has
$\sum_{p\mid d}w(p)>C_4\ln B$. Each such divisibility imposes
one progression of step $d$. By the preceding sieve bound
the exceptional count is at most
$$
 \ll N_0\mu(B/L)\,2^{-C_4\ln B/4}
       \prod_{Z<p\le X^{.01}}\left(1+\frac{2^{w(p)/4}}p\right).
$$
The logarithm of the product is $O(\ln B)$ by the same weighted
prime sums, since $\ln\ln(X^{.01})-\ln\ln Z=3\ln B+O(1)$.
Taking $C_4$ large concludes the proof.
