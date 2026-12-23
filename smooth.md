# Algebraic independence for all finite prime supports

Fix an integer $b\ge 2$, and let $\operatorname{supp}(n)$ denote the set
of prime divisors of a positive integer $n$. For every finite nonempty
set $J$ of primes and every integer $k\ge0$, put
$$
 X_{J,k}=\sum_{\operatorname{supp}(n)=J} n^k b^{-n}.
$$

**Theorem.** The whole family $(X_{J,k})_{J,k}$ is algebraically
independent over $\overline{\mathbb Q}$. Equivalently, the family
$$
 Y_{E,k}=\sum_{\substack{n>1\\ \operatorname{supp}(n)\subseteq E}}
              n^k b^{-n}
 \qquad (\varnothing\ne E\text{ finite},\ k\ge0)
$$
is algebraically independent. Indeed
$Y_{E,k}=\sum_{\varnothing\ne J\subseteq E}X_{J,k}$ is a triangular
change of variables with diagonal one on the subsets of any finite
union of primes. The statement is for each fixed base.

In particular the restricted totient sums
$$
 \sum_{\substack{n>1\\ \operatorname{supp}(n)\subseteq E}}
             n^k\varphi(n)b^{-n}
 \qquad (\varnothing\ne E\text{ finite},\ k\ge 0)
$$
are jointly algebraically independent. For a fixed prime support $J$,
$\varphi(n)=n\prod_{p\in J}(1-1/p)$, so this is another invertible
triangular transformation of the subfamily with second index $k+1$.

For $b=2$, the $Y_{E,0}$ are exactly the differences
$s_E^{(0)}-s_E^{(1)}$ in [the omission argument](omissions.md).
Thus all finite nonempty sets can be used simultaneously in its
independent selection result. Section 4 gives details.

## 1. Two consequences of the Subspace Theorem

Fix a finite prime set $P$. Call a nonzero integer $P$-smooth if its
absolute value has no prime factor outside $P$. The signs may vary.
We use two facts for each fixed number $m$ of summands.

* Among $P$-smooth tuples with $x_1+\cdots+x_m=0$ and no nonempty
  proper zero subsum, all ratios $x_i/x_j$ belong to a finite set
  depending only on $P,m$.
* If a $P$-smooth tuple has no nonempty zero subsum, then for every
  $0<\delta<1$
  $$
    |x_1+\cdots+x_m|\gg_{P,m,\delta} \big(\max_i |x_i|\big)^{1-\delta}.
    \tag{1}
  $$

The first fact is the [generalized unit equation theorem of Evertse
and van der Poorten–Schlickewei, as stated by Waldschmidt, slide 37](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/DiophantineApproximationDynamicalSystemsVI.pdf#page=10).
Divide by $-x_m$ to obtain a sum of $m-1$ elements of the finitely
generated group $\langle -1,p\ (p\in P)\rangle\subset\mathbb Q^*$
equal to one with no vanishing subsum. There are only finitely many
such tuples. The case $m=1$ is vacuous.

Here is a derivation of (1). Induct on $m$, proving the claim for
every finite $P$ at each step. For $m=1$ it is immediate. Suppose
it fails on a sequence with $M=\max_i|x_i|=|x_1|$ after reordering
and $|\sum_i x_i|=o(M^{1-\delta})$. Necessarily $M\to\infty$. Apply
[the $p$-adic Subspace Theorem in Adamczewski and Bell, Theorem 4.10](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=16)
in dimension $m$ to the independent real forms
$\sum_i x_i,x_2,\ldots,x_m$, taking the coordinate forms at the primes
in $P$. With $|p|_p=p^{-1}$ the product in the theorem is
$$
 \left|\sum_i x_i\right|\prod_{i=2}^m |x_i|
       \prod_{p\in P}\prod_{i=1}^m |x_i|_p
     = \frac{|\sum_i x_i|}{M} < M^{-\delta}
$$
eventually, by smoothness. The theorem places the solutions in
finitely many proper rational subspaces. Thus some fixed nonzero
integer relation $\sum_i a_i x_i=0$ holds along an infinite
subsequence.

Choose a minimal nonempty zero subsum of this relation among indices
with $a_i\ne0$, passing to a further subsequence to fix the indices.
It has at least two terms. Enlarge $P$ by the prime factors of the
nonzero $a_i$. The first fact applied to the terms $a_i x_i$ in the
subsum gives a pair $i,j$ with $x_i/x_j$ constant along another
infinite subsequence. Replace the two entries by $x_i+x_j$. This is
nonzero, since the original unweighted sum has no zero subsum. It
is smooth for a fixed finite enlargement of $P$, since it is a fixed
nonzero rational multiple of $x_j$. The new maximum is comparable
to $M$, the sum is unchanged and there is still no zero subsum.
This contradicts induction in dimension $m-1$, proving (1).

## 2. An isolated exponent

Fix $d\ge1$ and positive $P$-smooth integers $n_1,\ldots,n_d$
depending on a parameter $T\to\infty$, with $n_1\gg T$ and
$n_{i+1}/n_i\to\infty$ for all adjacent indices. Set $N=\sum_i n_i$.
For large $T$, the only way a sum of at most $d$ positive $P$-smooth
integers can lie in $[N-T^{1/3},N+T^{1/3}]$ is to use exactly the
multiset $\{n_1,\ldots,n_d\}$.

Indeed let the other sum be $m_1+\cdots+m_e$, with $0\le e\le d$.
From the tuple
$$
 (n_1,\ldots,n_d,-m_1,\ldots,-m_e)
$$
remove minimal nonempty zero subsums one by one until none remain.
No removed group can contain two of the $n_i$ for large $T$, since
their ratios escape every finite set and the first fact in Section 1
applies at all lengths up to $2d$. If any $n_i$ remained, the residual
tuple would have sum of absolute value $\gg \sqrt T$ by (1),
contradicting the interval condition, using $\delta=1/2$.
Thus $d$ separate groups
contain the $d$ positive entries. Each needs at least one negative
entry, and there are at most $d$ available. Each group must therefore
be an equal and opposite pair, proving the claim.

In fact it suffices that $n_1\ge T$ and each consecutive ratio
exceed a constant $A=A(P,d)>1$ larger than the absolute values of
all the finitely many ratios from the first fact in Section 1 at
lengths up to $2d$. In this case the same proof works with interval
radius $T^\gamma$ for any fixed $0<\gamma<1$, taking
$\delta=(1-\gamma)/2$ in (1).

## 3. Proof of the theorem

It suffices to rule out nonzero polynomials over $\mathbb Z$ that
vanish at the $X_{J,k}$. Indeed a relation over algebraic numbers
would give one over the rationals by taking the product of the
conjugate polynomials in a finite Galois extension, followed by
clearing denominators.

Suppose $Q$ is such a polynomial of total degree $d\ge1$. Let $P$
be the finite union of the prime sets appearing and $K$ the largest
second index. Choose a monomial of degree $d$ with nonzero coefficient,
and list its $d$ prime sets with multiplicity as $J_1,\ldots,J_d$.
Put $B=K+2$, $r_i=B^{i-1}$ and $a_i=\prod_{p\in J_i}p$. Take
$$
 n_i=a_i^{\lfloor r_i\log T/\log a_i\rfloor}.
$$
Then $n_i\asymp T^{r_i}$, and for large $T$ the $n_i$ are distinct
and have supports exactly $J_i$. Section 2 applies, and
$N=\sum_i n_i\asymp T^{r_d}$.

Expand the absolutely convergent products in $Q$ and collect powers
of $b^{-1}$. We obtain
$$
 0=Q(X)=\sum_{m\ge0} c_m b^{-m},\qquad
 c_m\in\mathbb Z,\quad |c_m|\ll_Q(1+m)^{d(K+1)} .
$$
Indeed a monomial of degree at most $d$ uses at most $(1+m)^d$
ordered representations of $m$ and each weight is bounded by
$(1+m)^{Kd}$. By Section 2, $c_m=0$ for $0<|m-N|\le T^{1/3}$, and
$c_N$ receives contributions only from degree $d$ monomials having
the chosen multiset of prime sets.

More explicitly $c_N=R(n_1,\ldots,n_d)$ for a fixed nonzero integer
polynomial $R$ of degree at most $K$ in each variable. To see this,
regard each monomial as a product of labelled slots. Assign the $n_i$
bijectively to slots having the matching prime set, multiplying
$n_i^{k}$ when its slot has second index $k$. Sum these products
with the monomial's coefficient. The exponents assigned to positions
with a given prime set recover the multiset of second indices for
that set. Hence different monomials give disjoint exponent vectors,
and repeated assignments from the same monomial have equal sign.
The chosen monomial gives at least one assignment.

For each exponent vector $\nu$ occurring in $R$ the corresponding
term has absolute value $\asymp T^{\sum_i r_i\nu_i}$. These powers
are distinct by uniqueness of base $B$ expansions, since
$0\le\nu_i\le K<B$. The largest one dominates for large $T$, giving
$c_N\ne0$.

Take $h=\lceil(d(K+1)+2)\log_b N\rceil$. Then $h<T^{1/3}$ for
large $T$ and $1\le |c_N|<b^h/2$. Multiply the alleged zero series
by $b^{N-h}$. Terms before $N$ contribute an integer by the gap.
The term at $N$ has distance at least $b^{-h}$ from the integers.
All terms after $N$ contribute in absolute value at most
$$
 b^{-h}\sum_{j>T^{1/3}} O_Q\big((1+N+j)^{d(K+1)}\big)b^{-j}
   =o(b^{-h}),
$$
since $N$ is polynomially bounded in $T$. This contradiction proves
the theorem.

## 4. The two omission values for each finite set

Use the functions $G_E,A_E$ of [the omission argument](omissions.md),
and let $D=x\,d/dx$. For every $E,k$ considered above,
$$
 (D^k G_E)(1/b)-(D^k(A_E+x))(1/b)=Y_{E,k}.
$$
Indeed the difference of the two power series before differentiation
is $\sum_{n>1,\ \operatorname{supp}(n)\subseteq E} x^n$ by the
Möbius divisor identity. For $b=2$ and $k=0$ the two candidates
on the left are precisely $s_E^{(0)}$ and $s_E^{(1)}$.

Consequently one can choose **one candidate per pair $(E,k)$**,
omitting at most one pair, so that all chosen numbers are
algebraically independent over $\overline{\mathbb Q}(S)$, where
$S=\sum_{n\ge1}\varphi(n)2^{-n}$. If $S$ is algebraic there is no
exception. To see this, take a maximal subfamily of the $Y_{E,k}$
independent over $\overline{\mathbb Q}(S)$. Any two omitted members
would be algebraic over that field and a finite list of $t$ retained
members, putting $t+2$ independent numbers in a field of
transcendence degree at most $t+1$ over $\overline{\mathbb Q}$.
For algebraic $S$ all members can be retained. Every $j$ retained
pairs generate a field of relative transcendence degree at least $j$
because it contains their differences. Apply the independent
selection proof in [Section 5 of the omission argument](omissions.md#5-separating-the-two-normalizations).
The index set is countable, since the finite subsets of a countable
set form a countable set.

This gives no prescribed choice of normalization. At $E=\varnothing$
the difference is zero.

## 5. Removing sparse sets of terms from the original series

There is a direct application that uses no normalization choices.
For each finite nonempty set $E$ of primes put
$$
 C_E=\sum_{\operatorname{supp}(n)\not\subseteq E}
             \frac{\varphi(n)}{2^n}.
$$
The retained indices have natural density one. Indeed the excluded
indices up to $N$ number at most $(1+\log_2 N)^{|E|}$, by counting
the exponent of each prime separately. All these series keep the
original coefficients at every retained index.

**Corollary.** The $C_E$, with at most one exception, are jointly
algebraically independent over $\overline{\mathbb Q}(S)$. If $S$
is algebraic there is no exception. Thus any nontrivial polynomial
relation over $\overline{\mathbb Q}$ between finitely many distinct
$C_E$ would imply the transcendence of $S$.

In fact
$$
 S-\tfrac12-C_E
    =\sum_{\substack{n>1\\ \operatorname{supp}(n)\subseteq E}}
               \varphi(n)2^{-n}.
$$
The right sides are jointly algebraically independent by the theorem
and its triangular totient transformation. Passing to
$\overline{\mathbb Q}(S)$ costs at most one member as in Section 4,
and the affine change to $C_E$ is invertible over this field.

For any fixed finite set $E_0$, possibly empty, the differences
$C_E-C_{E_0}$ for finite nonempty $E\ne E_0$ are jointly algebraically
independent over $\overline{\mathbb Q}$ without an exception or a
hypothesis on $S$. Indeed $S$ cancels in the difference, leaving
independent linear forms in the restricted sums. For empty $E_0$
the corresponding restricted sum with $n>1$ is zero.

No polynomial relation of the required kind has been obtained.
The excluded case $E=\varnothing$ would give $C_E=S-1/2$ directly.
These results leave the irrationality of $S$ open.

## 6. A quantitative form

Fix a finite subfamily $X$ of the $X_{J,k}$, a degree bound $d\ge1$
and $\epsilon>0$. There is an ineffective constant $C$ depending only
on these choices and $b$ such that for every nonzero integer polynomial
$Q$ of total degree at most $d$ and coefficient height
$H=\max|\operatorname{coeff}(Q)|$,
$$
 |Q(X)|\ge \exp\big(-C(\log(2H))^{1+\epsilon}\big).
 \tag{2}
$$
This also applies to a fixed finite subfamily of the restricted
totient sums or the differences $C_E-C_{E_0}$ of Section 5 by their
injective rational linear substitutions and clearing fixed denominators.
If $S$ is algebraic, the same conclusion holds for every fixed finite
family of the $C_E$, with constants also depending on $S$. Indeed,
after the affine substitution of Section 5, take the product of the
polynomials under the embeddings of $\mathbb Q(S)$ into $\mathbb C$.
The product is nonzero by injectivity, has bounded degree and after
clearing a bounded denominator is integral of height
$O(H^{[\mathbb Q(S):\mathbb Q]})$. The denominator is bounded because the degree
is fixed and a fixed positive integer times $S$ is an algebraic
integer. Apply (2) and divide by the upper bound $O(H)$ for the
absolute value of each other factor at the fixed point $X$.

To prove (2), the case of constants is immediate. Use Section 3 with
the actual degree $e$ between one and $d$, the maximum second index
$K$ from the fixed family, and the constant $A$ at the end of Section
2 for $P$ the union of the supports in that family. Choose
$$
 \frac1{1+\epsilon}<\gamma<1,
 \qquad T=C_0(\log(2H))^{1+\epsilon}.
$$
Here $C_0$ will be sufficiently large and independent of $Q$. For
each slot $i=1,\ldots,e$, take the first $K+1$ powers of
$a_i=\prod_{p\in J_i}p$ at least $L_i T$, where $L_1=1$ and
$L_{i+1}=2A L_i(\prod_{p\in P}p)^{K+1}$. Every choice of one
$n_i$ per slot gives $n_i\asymp T$ with adjacent ratios exceeding
$A$, hence $N=\sum_i n_i\asymp T$ and a gap of radius $T^\gamma$
as in Section 2. The polynomial $R$ in Section 3 is nonzero of
individual degrees at most $K$ and independent of the chosen
$n_i$. It cannot vanish on the full product of these grids, by
univariate interpolation in each coordinate. Fix a choice with
$c_N\ne0$.

Uniformly $|c_m|\le C_1 H(1+m)^{d(K+1)}$ for a fixed $C_1\ge1$,
since the number of possible monomials is bounded. Use
$$
 h=\big\lceil\log_b(4 C_1 H(1+N)^{d(K+1)})\big\rceil.
$$
For $C_0$ sufficiently large, $h<T^\gamma$ and
$$
 \sum_{j>T^\gamma} C_1 H (1+N+j)^{d(K+1)} b^{-j}<1/2
$$
uniformly, since $\log H+\log(2T)=o(T^\gamma)$ as $C_0$ grows,
uniformly for $H\ge1$. Therefore $b^{N-h}Q(X)$ has distance at
least $b^{-h}/2$ from the integers by the same gap argument as
before. This gives $|Q(X)|\ge b^{-N}/2$, proving (2).

## 7. Effective power bounds for prime powers alone

When every $J$ is a singleton, the estimate of Section 6 improves to
$$
 |Q(X)|\ge (2H)^{-C}
 \tag{3}
$$
with a **computable** constant depending on the finite family, $b$
and $d$. This version has an elementary proof. It gives the same
bound for restricted totient sums at singleton sets, and for their
independent differences as in Section 5. Under algebraicity of $S$
it also gives this bound for the prime-power-deleted sums $C_{\{p\}}$
by the norm argument in Section 6, with dependence on $S$.

Here is the separation step. Write $P$ for the finite nonempty set of
primes used and $R=\max P$. Fix any numbers $1\le c_p\le p$ and use
the labelled numbers
$$
 (p,r)\longmapsto c_p p^r,\qquad p\in P,\quad r\in\mathbb Z.
$$
For a given list of $e\le d$ primes with repetitions, we will choose
$K+1$ possible labels for each slot, using its specified prime.
Their values lie in $(0,1]$. After $j$ slots, every choice of one
label from each of the first $j$ lists has sum separated by at
least $g_j>0$ from every sum of at most $j$ labelled numbers,
except permutations of exactly its own labels. Repetitions are
allowed in the competing sums. All selected exponents are bounded
in absolute value uniformly over the $c_p$.

Start at $j=0$ with $g_0=1$. Suppose the first $j-1$ lists have
been built, set $g=g_{j-1}$, and let $p$ be the next prime. Try
$L$ consecutive powers scaled by $c_p$, starting with the largest
below $g/8$ and decreasing. Each candidate $\alpha$ satisfies
$$
 g/(8R^L)\le\alpha<g/8 .
$$
Set $\eta=1/(10R^L)$. For an old sum $u$ consider a competitor
within $\eta\alpha$ of $u+\alpha$, padded with zeros to $j$ slots.
If some slot has value below $g/2$, deleting it leaves a sum within
$g$ of $u$. By induction the other slots are exactly the old labels.
The deleted value must therefore be within $\eta\alpha$ of $\alpha$.
It cannot be zero. For the same prime only the identical label works.
Each other prime $q$ rules out at most one candidate by this test.
Indeed two such coincidences give ratios $p^a$ and $q^b$ with
$1\le a<L$, $b\ge1$ and $|p^a-q^b|\le3\eta p^a<1$, impossible.

If every competitor slot has value at least $g/2$, its sum differs
from $u$ by less than $g/4$. Enumerate the terms in nonincreasing
order. At any stage with terms left, subtract the terms already
chosen from $u$ to obtain $w$. The remaining total is at least
$g/2$ and within $g/4$ of $w$, so $w\ge g/4$ and the next largest
term lies in $[w/(2d),2w]$. This gives at most
$$
 Z=\left(|P|\big(1+\lceil\log_2(4d)\rceil\big)\right)^j
$$
sorted tuples per old sum, independently of $g$.
For each old sum, each such tuple excludes at
most one candidate because the intervals
$[\alpha(1-\eta),\alpha(1+\eta)]$ are disjoint. Take
$$
 L=Z(K+1)^{j-1}+|P|+K+1 .
$$
There remain at least $K+1$ candidates working for all old sums.
Use these and put $g_j=\eta g/(8R^L)$. This proves the induction,
including the uniform bound on the exponents since all chosen
values are at least $g_j$. It also excludes duplicate labels
between different slots of the same prime. In fact the new
values are smaller than every old one.

Apply this construction with $T=C_0\log(2H)$ and
$c_p=p^{\lceil\log_p T\rceil}/T$. The actual prime powers divided
by $T$ are among the labelled numbers. For sufficiently large
computable $C_0$ every selected label is an actual positive power
divided by $T$, since $Tg_d>1$. At each grid point the exponent
$N$ of Section 6 lies in $[g_d T,dT]$, with no competing sum
within $g_d T/2$. As there, interpolation on the grids gives
a point with $c_N\ne0$. The tail argument of Section 6 now uses
$g_d T/2$ in place of $T^\gamma$. The bound on $c_m$ is elementary,
and taking $C_0$ sufficiently large makes
$\log_b(4 C_1 H(1+dT)^{d(K+1)})+1<g_d T/2$ and the indicated tail
less than $1/2$, uniformly in $H$. These inequalities can be ensured
effectively. Write $D=d(K+1)$ and bound $(1+dT+j)^D$ by
$(1+dT)^D(1+j)^D\ll b^{g_d T/8} b^{j/4}$ with computable constants.
Take $C_0$ large enough for $H\le b^{g_d T/8}$. Summing the
geometric tail now gives $O(b^{-g_d T/8})$ uniformly.
Thus $|Q(X)|\ge b^{-N}/2$ gives (3).
