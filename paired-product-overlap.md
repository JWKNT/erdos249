# A proper-divisor component with different actual and omitted phases

On the [original disjoint progression](paired-disjoint.md#1-the-statistic),
select one interior argument $z$. Keep **every** contribution in the
comparison whose totient argument divides $z$, including occurrences at
other slots. For a positive fraction of the remote pairs this component
of the actual phase is equidistributed, whereas the same component of
the omitted phase tends to zero uniformly. The distinction is for a
component only. Rationality would require the complementary component
of the actual comparison to cancel it.

## 1. The projection and the sample

Keep the strict pair, both signs, original odd pairing, and all
parameters $G,P,\Pi,H,N,L,m$ of the linked construction. Put
$$
 t=3n-3+j,\qquad h=6H=X^{.1/\ln 2+o(1)},\qquad
 .60m\le \ell\le .70m,\qquad z=t+hr+\ell .
$$
Here $\ell$ is an integer, and $t$ ranges over the consecutive interval $I$ in the construction.
For each $r\in[N,2N)$ replace $V(a)$ at **every** occurrence by
$$
 V_z(a)=\sum_{\substack{d\mid a,\ d\mid z,\ 1<d<a\\(a/d,\Pi)=1}}
                                      \varphi(d).
$$
Denote the resulting lists and differences by $Z_k^z$ and $D_k^z$.
For $i=0,1$ let
$$
 \begin{aligned}
 F_i(r)&=D_L^z(2r)-D_m^z(i),\\
 U_i(r)&=F_i(r)-D_\infty^z(2r)+D_\infty^z(i).
 \end{aligned}
$$
The theorem also holds with $L$ replaced by $m$ throughout.

Use primes in two bands
$$
 X^{.43}<p\le X^{.44},\qquad
 X^{.445}<q\le X^{.45}.
$$
Select $r$ if $z=pqv$ with some prime factor of $v$ above $P$ and
if $pq$ divides no other argument of the full progression through
slot $2m$, including the three references. Explicitly these arguments
are
$$
 t+3Hj'+b+k,\qquad
 j'\in\{0,1,2\}\cup[2N,4N),\quad b\in\{0,G\},\quad 1\le k\le2m .
$$
The primes are unique and occur to the first power since three
such factors would exceed $4X$. Write $S_0,S_1$ for the selected sets
of even and odd $r$. Put
$$
 \lambda=\ln(.44/.43)\ln(.45/.445)>0.
$$

**Theorem.** Outside a fraction $O(X^{-.01})$ of $t\in I$, for both
parities $a=0,1$ one has
$$
 |S_a|=(\lambda+o(1))N/2 .
$$
The exceptional starts may depend on the parameters. On these sets, for either reference, the following hold.

* $|U_i(r)|\le X^{-.43+o(1)}$ for every selected $r$.
* For every circle interval $J$ and every real function $f$ of the
  divisor, fixed over $S_a$,
  $$
  \frac1{|S_a|}\#\left\{r\in S_a:
   F_i(r)+\sum_{\substack{d\mid z\\ d\le X^{.58}}} f(d)
                        \bmod 1\in J\right\}
                   =|J|+O(X^{-.005}).
  $$

All estimates are uniform in the permitted parameters. The weights
$f(d)$ can depend on $t$. For example each $f(d)$ can be an arbitrary
weighted sum of contributions of that divisor at arguments of the
progression. Indeed every divisor of $z$ occurring at another
argument through slot $2m$ is at most $X^{.58}$ on the selected set.
This permits linear measurements of the shared divisors, without
a claim about arbitrary functions of their joint record.

## 2. Counting in each parity

Fix $a$ and let $R$ be the $M=N/2+O(1)$ remote indices of that parity.
First count just the condition $pq\mid z$. Write $\mathcal D$ for the
products $pq$ and put $W(\alpha)=\sum_{r\in R} e(hr\alpha)$,
$e(x)=\exp(2\pi i x)$. The count at $t$ minus
$M\sum_{d\in\mathcal D}1/d$ is
$$
 \sum_{b>1} c_b
   \sum_{\substack{1\le j<b\\ (j,b)=1}}
   e((t+\ell)j/b) W(j/b),
 \qquad c_b=\sum_{d\in\mathcal D,\ b\mid d}1/d .
$$
This is finite Fourier expansion followed by reducing the fractions.
The prime reciprocal sum gives $\sum_{d\in\mathcal D}1/d=\lambda+o(1)$,
$\sum_{b>1} c_b\ll 1$ and $c_b\ll 1/b$ since $b$ is a prime in
one band or a product from both. Also $(2h,b)=1$. Remove complete
periods of length $b$ from $R$ in order along its step two.
Orthogonality on the remainder gives
$$
   \sum_{(j,b)=1,\ 1\le j<b}|W(j/b)|^2\le b M.
$$
The sum of squared Fourier coefficients is thus $O(M)$.
Distinct reduced frequencies are separated on the circle by at least
$X^{-1.78}$. In the square summed over $t\in I$ each row of absolute
geometric sums is $O(X+X^{1.78}\ln X)$ by this spacing. Using
$2|u v|\le |u|^2+|v|^2$ gives mean square
$O(M X^{.78}\ln X)$ over $t$. Hence the count is within $MX^{-.003}$
of its main term outside a fraction $O(X^{-.014}\ln X)$ of $I$.

For each fixed $r$, each other argument differs from $z$ by a nonzero
integer $\Delta$ independent of $t$. Nonvanishing follows by
disjointness, which applies through $2m$ since the auxiliary prime
avoids all $G+s$ with $|s|\le 3m$. Each $|\Delta|\le4X$ admits at
most one product from $\mathcal D$ as a divisor, again by the sizes
of three primes. Thus $O(Nm)$ products can violate the exclusion,
and each divides $z$ at a fraction $O(X^{-.875})$ of $t$. The total
cost in proportion is $X^{-.075+o(1)}$. Also $v\gg X^{.11}$ and
there are $X^{o(1)}$ integers up to $4X$ supported on primes through
$P$. Indeed their exponent vectors have sum $O(m)$ and length
$\pi(P)=O(m/\ln m)$, so the count is at most
$\binom{O(m)+\pi(P)}{\pi(P)}=X^{o(1)}$. Even summing over the
$O(X^{.89})$ products, such $v$ cost $X^{-.11+o(1)}$ in proportion.
By Markov's inequality the two exclusions discard at most $M X^{-.03}$
indices outside a fraction $X^{-.045+o(1)}$ of $t$. This proves the
size assertion.

## 3. The large divisors of the marked argument

A divisor of $z$ missing $p$ or $q$ is at most $4X^{.57}$, and all
others are multiples of $pq$. At any argument except $z$ through
slot $2m$, the selected set therefore gives
$V_z\ll X^{.57}\tau(z)=X^{.57+o(1)}$. As $\ell<L$ and
$2^{-L}=X^{-1+o(1)}$, this proves the bound for $U_i$ by geometric
summation, using $V_z(y)\le y$ after slot $2m$.

In $F_i$ the coefficient of $V_z(z)$ is $+2^{-\ell}$. Its part
from multiples of $pq$ is exactly
$$
        2^{-\ell}(p-1)(q-1) C(v),\qquad
 C(v)=\sum_{\substack{e\mid v,\ e<v\\(v/e,\Pi)=1}}\varphi(e).
$$
Indeed $p,q$ are coprime to $v$, and this follows from
multiplicativity. We have $1\le C(v)\le v\ll X^{.125}$ since $v$
has a prime factor above $P$.

For an estimate over $r$, temporarily allow every $pq\mid z$ with
such $v$, dropping the exclusion at other arguments. Use the displayed
term at $z$ and omit multiples of $pq$ everywhere else. This agrees
with the desired statistic on $S_a$. Put $D=2h$ and fix $v$ and
the two residues of $p,q$ modulo $D$. The remaining contributions
to the statistic, including the additional $f$ sum, are a sum of a
function of $p$ and a function of $q$. Here are the details.

All remaining divisors have the form $e,ep,eq$ for $e\mid v$ and
are smaller than every slot argument. At the references the argument
is fixed, so each test of a divisor involves at most one variable.
At a remote argument $z+\Delta$ the shift $\Delta$ is fixed, including
$\Delta=0$. For $d=ep$ the test $d\mid z+\Delta$ means $ep\mid\Delta$.
When it holds, the quotient is $(v/e)q+\Delta/(ep)$ whose residue
modulo $\Pi$ depends only on $p$ since $\Pi\mid D$ and the residue
of $q$ is fixed. For $eq$ reverse the roles. For $d=e$ the quotient
test uses just the two fixed residues. Thus the claimed separation
holds even with the complementary-divisor sieve.

## 4. Bilinear cancellation on each progression

Take an integer $1\le k\le X^{.005}$. In each dyadic box
$p\asymp A,q\asymp B$, use residue representatives $p=p_0+Dx$,
$q=q_0+Dy$, and write $A'=A/D,B'=B/D$. Absorb the remaining phase,
prime tests, and all linear terms of the displayed large-divisor
phase into two weights of modulus at most one. We need the sum
$$
    \sum_{x,y} a_x b_y e(\gamma xy)
             \mathbf1_{pqv\in J_t},\qquad
    \gamma=k2^{-\ell} C(v)D^2 ,
$$
where $J_t$ is the interval of possible $z$ and the congruence
$p q v\equiv t+\ell+ha\bmod D$ is imposed on the residues.
The two intervals have lengths $O(A'),O(B')$. Uniformly on
contributing boxes,
$$
 A', B'\gg X^{.28},\qquad 0<\gamma\le X^{-.181+o(1)},\qquad
                     \gamma A'B'\gg X^{.175}.
$$
For the middle bound use $.005-.60+.125+.2/\ln 2<-.181$.

Cauchy–Schwarz in $x$ followed by summation over $x$ for each
$y,y'$ bounds the squared sum by
$$
 \ll A' B'\left(A'+
      \sum_{1\le j\ll B'}\min(A',1/\|\gamma j\|)\right).
$$
The restrictions in $x$ intersect in an interval. Grouping $\gamma j$
in unit intervals gives the last sum at most
$O((1+\gamma B')(A'+\gamma^{-1}\ln X))$ since the spacing within
each is $\gamma$. Hence the absolute sum is
$\ll A'B' X^{-.087+o(1)}$.

Finally let $g=(t+\ell+ha,D)$. Since $p,q$ are units modulo $D$,
we require $(v,D)=g$. There are $O(X/(ABg))$ choices of $v$ in the
box. For each, after choosing the residue of $p\bmod D$, that of
$q$ is fixed modulo $D/g$. Thus at most $Dg$ residue pairs occur.
The total cost over all boxes is
$$
  \ll (X/D) X^{-.087+o(1)}\ll N X^{-.03}.
$$
Restoring the exclusion costs $O(NX^{-.03})$ at the starts from
Section 2. The Erdős–Turán inequality through $X^{.005}$ proves the
interval estimate, including its uniformity in $f$.

## 5. What this leaves open

Write $F_i^{\mathrm{rest}}$ and $U_i^{\mathrm{rest}}$ for the
corresponding parts with $d\nmid z$. Under rationality the
[full phase identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
would give
$$
        F_i^{\mathrm{rest}}-U_i^{\mathrm{rest}}
                 \equiv -F_i+U_i\pmod1
$$
eventually for all these $r$. The estimate shows how much variation
the remaining terms would then have to reproduce. It does not
exclude that cancellation or give a separation for the complete
lists.
