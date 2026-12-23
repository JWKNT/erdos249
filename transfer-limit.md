# A limit of transfer by small conductors

The [prime transfer estimate](prime-transfer.md) uses conductors up
to $\exp(O((\ln T)^2))$ to examine tails at relative resolution
$1/T$. If the logarithm of the conductor cutoff is
$o((\ln T)^2)$, even exact agreement with the uniform character
averages cannot guarantee a hit. This holds for many possible
gaps at once.

## 1. Statement

Fix $0<\epsilon<1$ and $C>0$. For $T\to\infty$ put
$$
 Y=T^4,\qquad J=\lceil4\log_2 T\rceil,\qquad
 R=4\prod_{2<r\le Y}r,\qquad G=(\mathbb Z/R\mathbb Z)^\times,
$$
where $r$ denotes a prime. Give $G$ uniform probability $\mu$ and
write $U_r$ for the residue modulo $r$. Put
$$
 F_j=\prod_{r\le Y:\ U_r=-j\bmod r}(1-1/r),\qquad
 Z=\sum_{j=1}^J 2^{-j}F_j,\qquad
 W_g=(1-2^{-g})Z-\sum_{j=\max(0,g-J)}^{g-1}2^{j-g}F_{-j}.
$$
In particular $F_0=1$. For $g\ge1$ this models
$2(s_p-s_{p-g})/p$ at a prime $p$, with
$s_n=\tfrac12\sum_{j\ge1}2^{-j}\varphi(n+j)$.
Indeed the recurrence gives the same expression with $2s_p/p$
in place of $Z$, $\varphi(p-j)/p$ in place of $F_{-j}$ and
the full sum from zero. For $p>Y$ and $g\le p/2$ the error at
$U=p\bmod R$ is $O(2^{-J}+(g+1)/p+(\ln p)/Y)$ by counting
prime factors greater than $Y$.

Take at most $T^{1-\epsilon}$ pairs $(g,z)$ with $g$ a positive
integer at most $\exp(C(\ln T)^2)$ and $z$ any real number. Let
$$
            E=\bigcup_{(g,z)}\{|W_g-z|\le1/T\}.
$$
**Theorem.** For some $c=c(\epsilon,C)>0$ and all sufficiently
large $T$ there is a probability measure $\sigma$ on $G$ with
$$
 \sigma(E)=0,\qquad
 \mathbb E_\sigma\chi=\mathbb E_\mu\chi
      \quad(\mathrm{cond}(\chi)\le \exp(c(\ln T)^2)),\qquad
 \frac{d\sigma}{d\mu}=1+O(T^{-\epsilon/2})\quad\text{off }E.
                                                               \tag{1}
$$
These character equalities still hold after conditioning both
laws on any fixed nonempty class modulo four and finitely many
fixed odd primes.

Consequently no real linear combination $P$ of these characters
satisfying $P\le1_E$ has positive uniform mean. In fact even for
complex combinations,
$$
                 \mathbb E_\mu|1_E-P|\ge\mu(E).
$$
For the latter integrate the difference against $1-d\sigma/d\mu$,
bounded in absolute value by one. The former follows from
$\mathbb E_\mu P=\mathbb E_\sigma P\le0$.

This is nonvacuous already for $g=2,z=0$. On the class in
[the gap-two proof](gap-two.md#3-strict-positivity-at-zero)
the corresponding infinite model for $4W_2$ has continuous
density strictly positive at zero. The mean absolute truncation
error is $O(T^{-4})$ by summing $1/(r(r-1))$ for $r>Y$ and the
geometric remainder. Thus the finite model gives the window
probability $\gg1/T$ there by Markov's inequality.

When $\ln T/\sqrt{\ln X}\to\infty$, (1) includes every character
of $G$ of conductor at most $X^a$ for any fixed $a$.
For instance, if also $\ln T=o(\ln X)$ and $p\asymp X$,
the truncation error above is $o(1/T)$ for all $g\le T$.
Even replacing the prime character
averages up to that cutoff by exact uniform averages would not
force a hit among such probability laws. This does not construct
a prime sample or rule out arguments using additional arithmetic
information, the actual discrepancies of prime character averages,
or larger conductors.

## 2. Small probabilities after fixing some blocks

Choose a sufficiently small absolute $0<\alpha<1/2$. Partition
the primes of $(T^{\alpha\epsilon/4},T^{1/2}]$ into dyadic
blocks, cutting the two end blocks as needed. There are at most
$2\ln T$ blocks. Fix all residues outside them, including the
residue modulo four, and also all residues in any set of at most
$k=\lfloor\kappa\ln T\rfloor$ blocks. Here $\kappa>0$ is
sufficiently small in terms of $\alpha,\epsilon$. We claim,
uniformly for the remaining independent residues, that
$$
                 \Pr(|W_g-z|\le1/T)\ll T^{-1+\epsilon/4}.
                                                               \tag{2}
$$

Write $e(x)=\exp(2\pi i x)$. For $T^{\epsilon/4}\le t\le T$
we show $|\mathbb E e(tW_g)|\ll t^{-4}$. Use the band
$t^\alpha<r\le t^{1/2}$, discarding the fixed blocks and all
prime divisors of any nonzero shift or nonzero difference of
shifts in $W_g$. The latter deletions cost
$O_C(t^{-\alpha}(\ln T)^4)$ in reciprocal sum by the bound on $g$.
The fixed blocks cost $O(\kappa/(\alpha\epsilon))$ since each
has reciprocal sum $O(1/(\alpha\epsilon\ln T))$ by the prime
counting upper bound. Choose $\alpha$ so that the full band
has reciprocal sum above $70$ for large $t$ by Mertens' theorem.
Then take $\kappa$ small enough to leave more than $60$.
Fix all residues outside the remaining band.

We detail the changes in [the marked-prime estimate](gap-two.md#2-fourier-decay).
Each remaining prime can hit just one of the $N\le2J$ nonzero
shifts, with specified-hit weight $w_r=1/(r-1-N)$ relative to
a blank. Put $J_1=\lfloor(\log_2 t)/4\rfloor$. For any fixed
$l$, the probability of fewer than $l$ occupied shifts among
$1,\ldots,J_1$ is
$O_l(J_1^l)\exp(-60(J_1-l))\ll_l t^{-10}$.
The total hit count is $O_{\alpha,\epsilon}(\ln t)$ outside
probability $O(t^{-10})$, by the factorial moment bound for a
sum of independent indicators of mean $O_{\alpha,\epsilon}(\ln t)$.

Mark one prime uniformly at each of the first $l$ occupied early
shifts. After erasing the marks to blanks, restoring one at $j$
contributes the factor
$$
 w_r e(-v_j/r),\qquad
 v_j=t(1-2^{-g})2^{-j}F_j^{\rm rest},\qquad
 t^{3/4}/(C_1\ln t)\le v_j\le t .
$$
Here $F_j^{\rm rest}$ omits the restored factor. The bounds follow
from Mertens' product estimate through $Y$ and $\ln T\ll_\epsilon\ln t$.
No restored label can affect another shift. For any fixed list
of marked shifts and residual record, the marking probabilities
and the conditions on hit counts are independent of the distinct
labels used for restoration.

By [the reciprocal prime sum bound](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation, the sum of each factor over available
primes is $O(t^{-\beta})$ for some $0<\beta<\alpha/2$.
Indeed the fixed blocks remove only whole dyadic pieces apart
from endpoints. On each remaining piece at scale $P$ we have
$v_j/P\gg_\epsilon t^{1/4}/\ln t$ and $v_j/P\le P^{O_\alpha(1)}$.
There are $O(\ln t)$ pieces. Deleting the exceptional divisors,
omitting occupied primes and replacing $w_r$ by $1/r$ cost
$O_{C,\epsilon}(t^{-\alpha}(\ln t)^4)$ altogether.
Inclusion-exclusion for distinctness costs at most
$\sum_r w_r^a\ll_a t^{-\alpha(a-1)}\le t^{-a\beta}$
for a block of $a\ge2$ coincident labels. The residual record
probabilities sum to at most one for each list of marked shifts.
Thus the bound is $O_l(t^{-10}+J_1^l t^{-\beta l})$, as required
on choosing $\beta l>10$.

Finally $1_{|x|\le1/T}\ll (\sin(\pi Tx/2)/(\pi Tx/2))^2$.
The majorant has Fourier transform supported on $[-T/2,T/2]$
and bounded by $O(1/T)$. Fourier inversion with the trivial bound
below $T^{\epsilon/4}$ proves (2). The conditional probability
of $E$ is therefore $O(T^{-3\epsilon/4})$.

## 3. Exact preservation of small conductors

Let $M$ be the number of blocks. For a subset $S$ of the blocks
let $P_S$ be conditional expectation retaining the outside
residues and the blocks in $S$. The orthogonal projection onto
characters nontrivial on at most $k$ blocks is
$$
       \Pi=\sum_{|S|\le k}\ \sum_{U\subseteq S}
                          (-1)^{|S|-|U|}P_U .
$$
Indeed on a character the inner sum is one if its block support
is exactly $S$, and zero otherwise. All characters in (1) occur
in this projection if $c<\kappa\alpha\epsilon/4$, since each
nontrivial block contributes a prime exceeding $T^{\alpha\epsilon/4}$
to the conductor.

Write $M_E$ for multiplication by $1_E$. By (2) and the union
bound,
$$
 \|\Pi M_E\|_{\infty\to\infty}
  \ll T^{-3\epsilon/4}\sum_{j=0}^k 2^j\binom Mj
  \ll T^{-\epsilon/2}.
$$
For the last inequality decrease $\kappa$ so that
$\kappa\ln(4\mathrm e/\kappa)<\epsilon/4$, using $M\le2\ln T$.

Let $u=(I-\Pi M_E)^{-1}1$ by the convergent geometric series.
It is real and $u=1+O(T^{-\epsilon/2})$ uniformly. Set
$d\sigma/d\mu=(1-1_E)u$. This is nonnegative and
$$
               (1-1_E)u=1-(I-\Pi)M_Eu .
$$
Hence its projection is exactly one. The constant character
ensures mass one, proving (1). Multiplying any retained character
by an indicator depending only on outside residues leaves it in
the range of $\Pi$, giving the conditional assertion as well.
