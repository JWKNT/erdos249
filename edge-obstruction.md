# A limitation of the three-label argument at a prescribed scale

The [joint Dickman argument](joint-edges.md#1-a-dense-graph-at-every-scale)
finds many pairs
$$
 n=mp,\qquad n+1=m'p',\qquad p,p'\text{ prime}.
$$
Could one use all multiplier classes together, keeping their precise distribution
and exact totient outputs, to get a uniform power gain for three labels?
There is an obstruction for the subpower multipliers in that argument.

Fix $2.1<\alpha<\beta<3$ and let $a_i=\varphi(i)/2$. The following
is a model for the **local** equalities only. We do not impose the recurrence
in the gaps between selected centers.

* At every large $X$ there is a cutoff $Y=X^{o(1)}$ for which the set
  $S$ of all $n\in(\alpha X,\beta X)$ as above with $m,m'\le Y$ has size
  $X^{1-o(1)}$.
* For all but $o(|S|)$ centers in $S$ one can choose integers $u_n,v_n,w_n$
  from a **single** set of size $X^{1/2+o(1)}$ with
  $$
                   v_n-2u_n=a_n,\qquad w_n-2v_n=a_{n+1}.       \tag{1}
  $$
  There is no thinning or loss of distribution among the remaining multiplier
  classes in this assertion. The same labels work after reduction modulo any
  dyadic $M\ge X$.
* On a subfamily of size $X^{1-o(1)}$ one can additionally arrange disjoint
  four-position windows, separate injectivity of each of the three actual
  outputs $a_{n-1},a_n,a_{n+1}$ modulo every such $M$, and a fourth label
  $z_n$ in the same set such that $u_n-2z_n$ is separately injective as well.
  The latter output is synthetic. We do **not** assert $u_n-2z_n=a_{n-1}$.
  Even after this thinning the empirical distribution of $(m,m')$ can be
  kept within $o(1)$ in total variation of that on $S$.

In particular one may place the three labels on a single array at
$n-1,n,n+1$ for these disjoint windows. An argument based only on the
two recurrences there, the other injectivities above and the multiplier
distribution up to $o(1)$ in total variation cannot give a power gain.
This leaves open approaches using the recurrence at more positions, or
detecting an exceptional thin class of bounded height. The
[Maynard construction](consecutive-growth.md#1-a-supply-of-consecutive-integers)
does the latter at one of finitely many scales.

## 1. Discarding low heights

For $Y=X^\epsilon$ with any fixed sufficiently small $\epsilon>0$, the
joint Dickman law as applied in [the dense graph construction](joint-edges.md#1-a-dense-graph-at-every-scale)
gives $|S|\gg_\epsilon X$ (use threshold exponent $1-\epsilon/2$).
We may take $\epsilon$ decreasing to zero sufficiently slowly that
$|S|\ge X/\sqrt{\log X}$. The factorizations are unique at each center
and $(p,m)=(p',m')=1$.

Write $f(m)=\varphi(m)/m$, let $r/s=f(m')/f(m)$ be in lowest terms
and put $H=\max(r,s)$. Then $H\le Y^2$. The largest prime $P$ of
$mm'$ satisfies $P\le H$ if $mm'>1$. Indeed $(m,m')=1$, so the
factor $P$ occurs on precisely one side of the quotient of the Euler
products and cannot cancel against any $q-1$ with $q\le P$. In particular
a class with $H<\log X$ has $m$ supported on primes below $\log X$.
Summing the prime counting upper bound over these $m\le Y$ gives at most
$$
  \ll \frac{X}{\log X}\prod_{p\le\log X}(1-1/p)^{-1}
  \ll \frac{X\log\log X}{\log X}=o(|S|)
$$
centers by Mertens' product estimate. Discard these classes. The same
product estimate up to $H$ gives
$$
      \min(r,s)\gg H/\log(2H).                                 \tag{2}
$$

## 2. A digit construction for an entire class

Fix $(m,m')$. On this class $s a_{n+1}=r a_n+c$ with a constant integer
$c$, by $2a_n=f(m)n-\varphi(m)$ and the analogous identity for $n+1$.
Put
$$
       C=2s+r,\quad B=16H^2,\quad d=\lfloor\log_B X\rfloor,
       \quad L=\lfloor r/8\rfloor,
       \quad E=\left\{\sum_{i=0}^{d-1} e_i B^i:0\le e_i<L,\ e_i\in\mathbb Z\right\}.
$$
For the retained classes $L\to\infty$ and $d\to\infty$ uniformly.
The map
$$
        (e,f)\in E^2\longmapsto 2r f-2C e
$$
is injective. The coefficient differences at each digit have absolute
value below $B$, so equality forces $r(f_i-f_i')=C(e_i-e_i')$ at
every digit. Since $\gcd(r,C)\le2$, the allowed digits force both
differences to vanish. Likewise $C e+2r f$ is injective on $E^2$
since $\gcd(C,2r)\le4$. Both expressions have absolute value less
than $X$, by $2(r+C)(L-1)< B-1$.

The first image $D$ has
$$
           |D|=L^{2d}=X^{1-o(1)},\qquad |E-E|\le(2L)^d\le\sqrt X.   \tag{3}
$$
Indeed $2\log L=2\log H+O(\log\log H)$ by (2), while
$\log B=2\log H+O(1)$ and $\log H=o(\log X)$ uniformly.
There are $O((X/|D|)\log X)=X^{o(1)}$ integer translates $t+D$ covering
all integers of $[0,2X]$. Choose the translations independently and
uniformly in $[-X,3X]\cap\mathbb Z$. Each target is covered with
probability $|D|/(4X+1)$ per translation for integer $X$, and the union
bound suffices. We take $X$ integral throughout.

For each actual $a_n$ choose such a translate and digits with
$a_n=t+2r f-2C e$. Set
$$
       u_n=C e,\qquad v_n=t+2r f,\qquad z_n=-r f,\qquad
       w_n=2v_n+a_{n+1}.
$$
These satisfy (1). Moreover
$$
                  s w_n=C t+c+2r C(f-e),                           \tag{4}
$$
so the values of $w_n$ per translate number at most $|E-E|$.
There is no modular division, since the actual matched outputs give
integers by construction. Also $u_n-2z_n=C e+2r f$ is in $[0,X)$
and is distinct within this translate, since $a_n$ is strictly
increasing within a multiplier class. Taking the union of the four
label sets over $X^{o(1)}$ translates and at most $Y^2=X^{o(1)}$
classes proves the second assertion.

For comparison, if $Y=X^\epsilon$ with $0<\epsilon<1/8$ fixed,
this proof handles a positive density of centers with label set
size $\le X^{1/2+6\epsilon+o(1)}$. In (3) the floor in $d$ costs at
most $2\log L\le4\epsilon\log X$ in $\log|D|$ and the loss from
$2\log L/\log B$ is $o(1)$ in the exponent. The number of classes
costs another $2\epsilon$. This does not obstruct an exponent gain
depending on fixed $\epsilon$ and smaller than this cost.

## 3. Simultaneous thinning

Discard $o(|S|)$ further points so that each of the three actual outputs
has multiplicity $X^{o(1)}$ modulo the least dyadic $M_0\ge X$.
Indeed the [ordered factorization estimate](joint-edges.md#1-a-dense-graph-at-every-scale)
there discards $O(X(3/2)^{-20\log\log X}(\log X)^{3/2})$ at each index.
The synthetic output $u_n-2z_n$ has multiplicity at most the total number
of class-translate pairs, also $X^{o(1)}$. Discard classes now having fewer
than $X^{1/2}$ points, losing $X^{1/2+o(1)}$ points.

Join centers whose windows $[n-2,n+1]$ intersect or that clash at
one of these four outputs modulo $M_0$. The maximum degree $D_0$ is
$X^{o(1)}$ or smaller. Take an independent Bernoulli sample of probability
$\theta=1/((D_0+1)\log X)$ per vertex. In each class the number selected
is $(1+o(1))\theta$ times its size, simultaneously with probability
$1-o(1)$ by Chebyshev and the union bound (relative tolerance $1/\log X$
suffices). The expected number of sampled vertices having a sampled
neighbor is at most $\theta^2 D_0|S|=o(\theta|S|)$. By Markov's inequality
one can have both the class estimates and $o(\theta|S|)$ such vertices.
Deleting these vertices gives the final assertions, since $M_0$ divides
each larger dyadic modulus. The discarded proportion of the original
population before sampling and of the sample after sampling both tend
to zero, giving the claimed total variation bound.

## 4. Even the true low digits can be retained

Fix any dyadic $Q=X^{o(1)}$ and a reference array $A_i$ satisfying the
true recurrence modulo $Q$ on the whole interval, with arbitrary starting
value. The model can be required to agree with this array modulo $Q$
everywhere. Before thinning, choose $0\le h_n,k_n<Q$ such that
$u_n+h_n\equiv A_{n-1}$ and $z_n+k_n\equiv A_{n-2}$ modulo $Q$.
Adjust $(z_n,u_n,v_n,w_n)$ by
$$
                           (k_n,h_n,2h_n,4h_n).
$$
The exact equalities (1) persist, so the other two labels agree too.
The size cost is at most a factor $Q$ and the multiplicity bound for
the synthetic output grows by at most $3Q$, from the range of
$h_n-2k_n$. Apply the same thinning and fill positions outside the
disjoint windows with representatives of $A_i$ in $[0,Q)$. Thus all
recurrences hold modulo $Q$ throughout the interval, with both
equalities at the chosen centers holding at full precision.

## 5. Finite algebra checks

Run `python3 -B experiments/adjacent/check_graph.py`. The
[script](experiments/adjacent/check_graph.py) checks 625 digit pairs
on each of 84 centers where $n=22p$, $n+1=5q$ with $p,q$ prime.
Here $(r,s)=(44,25)$ and $c=180$, so this checks the constant term
as well as the low-bit adjustment. It lets the translation vary
freely and does not test the asymptotic covering estimate.
It also checks the [two neighborhood inequalities](neighbor-energy.md#1-keeping-all-neighborhoods)
on 19,600 nonempty subsets across 256 finite graphs, including 158
with nonzero lift.
