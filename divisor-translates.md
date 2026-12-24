# A common divisor on one or both columns of a rectangle

Here is a refinement of [the four-center test](middle-translates.md#2-what-arithmetic-input-would-suffice)
at the unconditional exponents $\alpha=39/64$, $\beta=3/8$,
$\lambda=1/64$. It uses the sample of [partial smoothness](partial-smooth.md),
so no smooth-predecessor assumption is needed. It does not establish
a larger saving without an additional counting bound.

Fix $0<\eta<7/384$ and $\rho=1/128+\eta$. Choose a sufficiently
small $\sigma>0$ and put
$$
   \theta=4\eta+\sigma,\qquad \kappa=3/8-2\eta-\sigma,
   \qquad \kappa>1/3,\qquad 6\eta+\sigma/2<7/64 .
$$
These inequalities can hold throughout the stated range.
One of the following holds, with exponents understood along any sequence of sufficiently
large scales, passing to a subsequence for the alternatives.

* We get the favorable comparison in
  [Section 1 of the test](middle-translates.md#1-a-consequence-of-failing-to-split)
  at real saving $\rho$.
* **Four multiples.** For some $\theta\le\gamma\le \kappa$,
  there are $X^{\gamma-o(1)}$ distinct $w=X^{\gamma+o(1)}$,
  each with at least $X^{2-3\gamma-4\eta-o(1)}$ rectangles
  as below in which $w$ divides all four centers.
* **A pair with a common slope.** For some
  $\kappa\le\gamma\le1/2+\theta/2$ there are
  $X^{\gamma-o(1)}$ distinct $w=X^{\gamma+o(1)}$, each with at least
  $X^{2-2\gamma-4\eta-o(1)}$ rectangles as below satisfying
  $$
     n_1=wQ_1,\quad n_3=wQ_3,\qquad
     \gcd(\varphi(w),\varphi(n_i))< X^{\theta}\quad(i=2,4),
  $$
  where $Q_1,Q_3$ are different primes coprime to $w$.
  In particular
  $$
   \varphi(n_2)-\varphi(n_4)
    =\varphi(w)(Q_1-Q_3)
    =\frac{\varphi(w)}{w}(n_1-n_3).
  $$
  Each of the four centers has the form $m p Q$ with $m<X^{\theta}$
  and distinct primes $Q>p>X^{\kappa}$. In the first column
  $mp=w$ is common.

A rectangle consists of distinct centers $n_1,n_2,n_3,n_4$
in $[2.4X,2.7X]$, with distinct middle totients, satisfying
$$
 \begin{gathered}
   \varphi(n_1)-\varphi(n_2)=\varphi(n_3)-\varphi(n_4),\\
   L_{n_1}=L_{n_2}\ne L_{n_3}=L_{n_4},\qquad
   R_{n_1}=R_{n_3}\ne R_{n_2}=R_{n_4},\qquad
   L_n=\varphi(n-1)/2,\quad R_n=\varphi(n+1)/2 .
 \end{gathered}
$$
All chosen $w$ have $\omega(w)=O(\ln\ln X)$. For comparison,
at $W=X^\gamma$ the two lower bounds summed over $w$ are
$X^{2-4\eta-o(1)}/W^2$ and $X^{2-4\eta-o(1)}/W$ respectively.
Thus the first threshold gains a factor $W$ over applying
the graph argument to centers marked by each $w$ separately.
The second threshold requires an exact linear relation while
limiting the common factors on the opposite column.
A uniform upper bound beating both thresholds for the respective
configurations would improve the unconditional saving $1/128$.

## 1. Assigning a divisor to every center

Work on scales where the favorable conclusion fails. Use
$X^{1-o(1)}$ centers with distinct middle totients from the partial
smoothness argument. Retain the auxiliary $j\mid n-1$ in that
proof and its restriction $\omega(n)=O(\ln\ln X)$.
If $X^{1-o(1)}$ centers have a prime factor larger than $X^{3/4}$,
[the cofactor test](middle-translates.md#3-an-arithmetic-test-using-the-middle-cofactor)
applies with $\omega=1/4$, since
$\rho<13/128-1/16=5/128$. Thus we may suppose
$P^+(n)\le X^{3/4}$.

If $X^{1-o(1)}$ centers have a divisor in
$[X^{\theta},X^{\kappa}]$, take such a divisor $w$ for each.
Otherwise keep $X^{1-o(1)}$ centers with no such divisor.
The product of all prime factors below $X^{\theta}$, with
multiplicities, is then $m<X^{\theta}$. Indeed the first partial
product reaching that size would be $<X^{2\theta}<X^{\kappa}$.
There are exactly two other prime factors. Three are impossible
since $3\kappa>1$, and one would exceed $X^{3/4}$.
Discard repeated large primes, costing at most
$O(X^{1/2+\theta})$ centers. Write $n=mpQ$ with $p<Q$,
and take $w=mp\le\sqrt{mn}$, giving the second range.

In both cases choose a single dyadic interval for the selected $w$
by pigeonholing. Pass to a subsequence to write $w=X^{\gamma+o(1)}$.
For any fixed $h$, the number of assigned $w$ with $\varphi(w)=h$
is $X^{o(1)}$, uniformly, by
[the ordered factorization argument](double-fiber-count.md#3-counting-and-keeping-the-middle-argument-simple).
In particular, for any fixed nonzero integer $d=O(X)$,
$$
          \#\{w:\varphi(w)\mid d\}\le X^{o(1)}.                 \tag{1}
$$

## 2. Lifting the vertex labels

Apply the spacing, low-bit and unmatched-edge argument of
[the translation test](middle-translates.md#1-a-consequence-of-failing-to-split)
to this subset. Use $A_n=P_{n-2}\bmod 2^D$ and
$B_n=P_n\bmod 2^D$. Pass to one fixed bounded integer carry $c$
so that each edge between row $v=(L_n,A_n)$ and column
$u=(R_n,B_n)$ has the exact difference
$$
  \varphi(n)=U(u)-V(v),\qquad
  U(u)=2(B_n+c2^D),\quad V(v)=2(4A_n+2L_n).
$$
The projected labels $U,V$ need not be distinct among all vertices,
but are distinct on the neighbors of each fixed vertex by middle
injectivity. They have size $O(X)$.

Put
$$
 a=\alpha+\rho=79/128+\eta,\qquad b=\beta+\rho=49/128+\eta.
$$
We have $X^{1-o(1)}$ edges, at most $X^{a+o(1)}$ rows and
$X^{b+o(1)}$ columns. There are at most $X^{\rho+o(1)}$
vertices for each given $L$ or $R$ on its respective side.
Prune rows of degree below the original edge count divided by
four times the original row count, and likewise columns, iterating
with the thresholds fixed. At least half the edges survive, with
row degrees $\ge X^{1-a-o(1)}$ and column degrees
$\ge X^{1-b-o(1)}$. In particular the multiplicity of a projected
row label $V$ is at most $X^{a+b-1+o(1)}=X^{2\eta+o(1)}$,
since rows with the same label have disjoint neighborhoods.
The same multiplicity bound holds for a projected column label
$U$, using the column degree lower bound.

Each edge is marked by its assigned $w$, dividing $n$.
Since $\varphi(w)\mid\varphi(n)$, its vertex labels
satisfy $U\equiv V\pmod{\varphi(w)}$. Each mark occurs on at most
$O(X/w)$ edges. Thus $X^{\gamma-o(1)}$ marks have
$E_w\ge X^{1-\gamma-o(1)}$ surviving edges each.
In either case below we keep this many marks after one further
averaging.

## 3. Four multiples

For fixed $w$ count ordered pairs of columns, allowing repetitions,
whose $U$ labels are equal modulo $\varphi(w)$. On summing over
$w$, unequal integer labels contribute at most $X^{2b+o(1)}$
by (1). Equal labels contribute at most
$X^{\gamma+b+2\eta+o(1)}\le X^{2b+o(1)}$ since
$\gamma\le\kappa<b-2\eta$. Consequently for $X^{\gamma-o(1)}$
popular marks the count is at most $X^{2b-\gamma+o(1)}$.

Fix one such $w$. Count ordered pairs of marked edges with a
common row and different right values. Their number $T$ is at
least $X^{2-2\gamma-a-o(1)}$ by Cauchy–Schwarz, since the cost
of equal right values is at most $E_w X^{\rho+o(1)}$ and
$1-\gamma-a-\rho=\beta-\gamma-2\eta\ge\sigma$.
Both columns in such a pair must have the same $U$ residue
modulo $\varphi(w)$. Thus the number of pairs of these two-edge
stars with the same ordered columns is at least
$$
             T^2 X^{-2b+\gamma-o(1)}
               \ge X^{2-3\gamma-4\eta-o(1)} .
$$
The pairs with equal left values cost at most $T X^{\rho+o(1)}$,
which is negligible since $2-\gamma-a-2b-\rho
=\alpha-\gamma-4\eta>0$. Each remaining rectangle has four
different centers and the lifted label identity gives the exact
equality of differences.

## 4. A pair with a common slope

For fixed different projected integers $U,U'$ there are at most
$X^{\gamma-\theta+o(1)}$ marks with
$\gcd(U-U',\varphi(w))\ge X^{\theta}$. Indeed take a divisor
$h\ge X^{\theta}$ of $U-U'$, use $\varphi(w)\ll X^{\gamma+o(1)}$
to count the multiples of $h$, then use the multiplicity bound
preceding (1). Summing over the projected integers shows that
for $X^{\gamma-o(1)}$ popular marks at most $X^{2b-\theta+o(1)}$
ordered pairs of different projected integers have this property.
For every $h\mid\varphi(w)$ with $h\ge X^{\theta}$, any single
residue modulo $h$ therefore contains at most
$X^{b-\theta/2+o(1)}$ distinct projected integers. There are
$X^{o(1)}$ such divisors.

For such a $w$, in column $u$ consider every row $v$ whose edge
there has mark $w$. Count incidences $(u,v,u')$ where $u'$ is
any other surviving neighbor of $v$, keeping only
$$
    R(u')\ne R(u),\qquad
    \gcd(U(u')-U(u),\varphi(w))<X^\theta .
$$
Each starting edge has at least $X^{1-a-o(1)}=X^{b-2\eta-o(1)}$
choices before the exclusions. Equal right values cost at most
$X^{\rho+o(1)}$. For the gcd condition use the residue bound above,
since $U$ is injective along a row. It costs at most
$X^{b-\theta/2+o(1)}$, negligible since $\theta>4\eta$.
The exclusions are made **before** applying Cauchy–Schwarz.
For the remaining incidence count $S_w$ we get
$$
                 S_w\ge E_w X^{b-2\eta-o(1)}.
$$
Pair incidences sharing $(u,u')$. There are at least
$S_w^2 X^{-2b-o(1)}\ge X^{2-2\gamma-4\eta-o(1)}$ such pairs.
The loss from equal left values is at most $S_w X^{\rho+o(1)}$,
which is negligible since
$$
       1-\gamma-b-2\eta-\rho=\alpha-\gamma-4\eta
             \ge 7/64-6\eta-\sigma/2>0 .
$$
On each row $U(u)\equiv V(v)\bmod\varphi(w)$, so the gcd test
is exactly the asserted condition on each opposite middle
totient. Finally, the two marked centers are $wQ_i$ with
primes $Q_i$ coprime to $w$. Their totients therefore have the
asserted difference.
