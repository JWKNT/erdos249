# Two and three signed columns with odd pairing

Let $a_n=\varphi(n)/2$ for $n\ge3$, $I_K=[K+3,2K+2]\cap\mathbb Z$,
$W_n=\sum_{j=1}^K 2^{K-j}a_{n+j}$, and take any $M=2^m$ with
$4K\le M\le 2^K$. All labels are in $\mathbb Z/M\mathbb Z$.
Let $D_d$ count the sums of **exactly** $d$ signed labels at
distinct positions in $I_K$ with one positive term at a prime
$n\equiv3\pmod 4$ and all other terms at positions $t$ with
$a_t$ even. Thus every such sum has odd current pairing.

**Theorem.** For all sufficiently large $K$, with an absolute $C$,
$$
        D_2\gg K^{3/4}(\ln K)^{-C},\qquad
        D_3\gg K(\ln K)^{-C}.                                  \tag{1}
$$
In both bounds one may insist that all other signs are negative.
Section 4 improves the logarithmic loss for many depths.
Section 3 gives additional bounds from the binary words of
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. The arguments count distinct
residues and do not prescribe a target. Compare the linear bound
for [four signed terms](../../four-count.md).

## 1. A graph estimate

Suppose $\mathcal P$ is a nonempty set of primes $n\equiv3\pmod4$
in $(5K/4,7K/4]$ with $a_{n-1}$ and $a_{n+1}$ even.
Write $b_n=W_n$, $\ell_n=W_{n-1}$, $r_n=W_{n+1}$. Assume the
two maps
$$
 p_n=b_n-2\ell_n=a_{K+n},\qquad
 q_n=r_n-2b_n=a_{K+n+1}                                      \tag{2}
$$
are **each injective** on $\mathcal P$. The equalities hold modulo
$M$ since $M\mid2^K$. For $P=|\mathcal P|$, and $B,L,R$ the
respective sets of $b,\ell,r$ labels, we have
$$
   D_2\ge D:=\max(|B-L|, |B-R|)\gg P^{3/4},\qquad D_3\ge P/2. \tag{3}
$$

First, for finite nonempty sets $A,C$ in an abelian group there
exists a nonempty $X\subseteq A$ with
$$
   |X+C+C|\le (|A+C|/|A|)^2|X|.
$$
Indeed minimize $\kappa=|X+C|/|X|$ among nonempty subsets of $A$.
Form $X+C$ by adjoining translates $X+c$ successively, and form
$X+C+C$ in tandem by adjoining $X+c+C$. If the first translate
overlaps the previous union in $Y+c$ with $Y\subseteq X$, the
second overlaps its previous union in at least $Y+c+C$, of size
at least $\kappa |Y|$. Each second increment thus has size at most
$\kappa$ times the first. This proves the claim by
[Petridis's minimal growth argument](https://gowers.wordpress.com/2011/02/10/a-new-way-of-proving-sumset-estimates/).

Join $b_n$ to $r_n$ in a bipartite graph on $B,R$. The $P$ edges
are distinct by $q$-injectivity. In either part, order vertices
by decreasing degree, and denote the $j$-th degree by $d_j$.
We claim $d_j\le D^2/j^2$. In the $B$ part apply the preceding
inequality to the top $j$ vertices and $C=-L$. All edges incident
to $X$ give distinct $p_n$ in $X-L-L$, so
$d_j|X|\le |X-L-L|\le(D/j)^2|X|$. The $R$ part uses $C=-B$
and the $q_n$ instead.

Put $\Delta=2\sqrt P$. At most $P/4$ edges join two vertices of
degree greater than $\Delta$ since there are at most $P/\Delta$
such vertices in each part. In each part the edges incident to
vertices of degree at most $\Delta$ number at most
$$
  \sum_{j\ge1}\min(\Delta,D^2/j^2)\le 2D\sqrt\Delta
$$
by integral comparison. This gives the pair bound.

For the triple bound, if at least $P/2$ indices have a second
index $n'\ne n$ with $\ell_{n'}=\ell_n$, they realize distinct
$p_n=b_n-\ell_n-\ell_{n'}$. Otherwise $|L|\ge P/2$, and for
a fixed $u\in\mathcal P$ use $b_u-r_u-\ell_n$ for all $n$.
These positions are distinct since the three types have different
residues modulo four. This proves (3).

## 2. Finding the primes

We construct $\mathcal P$ with $P\gg K/(\ln K)^{C_0}$ for an
absolute $C_0$. We can additionally require $a_{n-2}$ even,
for use in Section 3.

Put $Q=(2\cdot3\cdot5\cdot7\cdot11)^4$. Choose a reduced class
modulo $Q$ with
$$
  n\equiv3\pmod4,\qquad n\equiv1\pmod{15},\qquad
  n\equiv2\pmod{77},
$$
in which neither $n+K$ nor $n+K+1$ is divisible by the fourth
power of any prime dividing $Q$. At each prime at least four
lifts are available and at most two forbidden. Then $n-1,n-2$
have at least two distinct odd prime factors, and $4\mid n+1$.
These imply all three required even parities for large $n$.

Among primes $n$ in this class in $(5K/4,7K/4]$, sieve out the
events $p\mid (n+K)(n+K+1)$ for primes $11<p\le z=K^\delta$
with small fixed $\delta>0$. If $\nu(p)$ is the number of
nonzero forbidden residues, $g(p)=\nu(p)/(p-1)\le 2/(p-1)$.
Consequently the sieve product is $\gg(\ln K)^{-2}$ by
Mertens' theorem, with the ratio of the products at $w$ and $z$
bounded by $O((\ln z/\ln w)^2)$ for $2\le w\le z$. Take a
large fixed sieve parameter $s$, then $\delta$ with
$z^s\le K^{1/4}$. The
[fundamental lemma, Corollary 19](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/)
gives $\gg K/(\ln K)^3$ survivors, as justified next.

Let $T$ be the number of primes in the interval divided by
$\varphi(Q)$, so $T\asymp K/\ln K$. For squarefree $d\le K^{1/4}$
supported on the sieving primes, the count lying in every event
at $p\mid d$ has main term $T\prod_{p\mid d}g(p)$ and error
at most $2^{\omega(d)} E_d$, with $E_d$ the maximum absolute
discrepancy of a reduced class modulo $Qd$ from
$T/\varphi(d)$. Here $n>z$, so only reduced classes occur.
By [Bombieri–Vinogradov, Theorem 13 in Maynard's *Counting primes*](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
at the two endpoints, $\sum_d E_d\ll_A K/(\ln K)^A$ for
each fixed $A$. Trivially $E_d\ll K/\varphi(d)$. Thus
$\sum_d 4^{\omega(d)}E_d\ll K(\ln K)^4$ by the Euler product,
and Cauchy–Schwarz gives $\sum_d 2^{\omega(d)}E_d=o(T/(\ln K)^2)$.
This verifies the lower bound.

For a survivor, each $v=n+K,n+K+1$ has $\Omega(v)\le R_0$
for a fixed integer $R_0$, since all prime factors except those
dividing $Q$ exceed $K^\delta$, and the exponents at $Q$ are
bounded. Here $\Omega$ counts with multiplicity. The number of
integers $v\le 4K$ divisible by a prime $p$ with
$\Omega(p-1)>20\ln\ln K$ is at most
$$
 4K (3/2)^{-20\ln\ln K}
     \sum_{u\le4K}\frac{(3/2)^{\Omega(u)}}{u}
  \ll K(\ln K)^{3/2-20\ln(3/2)}
  =o(K/(\ln K)^3)
$$
by the Euler product. Discard such $v$ for either shift. The
remaining $v$ satisfy $\Omega(\varphi(v))\ll_{R_0}\ln\ln K$.

For a fixed remaining value $t=\varphi(v)$, record the number
$h\le R_0$ of distinct prime factors, and the ordered factorization
$$
  t=(v/\operatorname{rad}(v))\prod_{i=1}^h(p_i-1),
  \qquad p_1<\cdots<p_h .
$$
The data recover $v$. There are at most
$(R_0+1)^{1+\Omega(t)}=(\ln K)^{O(1)}$ possibilities, by
assigning each prime factor of $t$ separately. Thus each value
in either shift has at most polylogarithmic multiplicity.
All values $a_v$ are strictly below $M$. Greedily keeping one
index and deleting those agreeing with it in either map (2)
constructs the desired $\mathcal P$. This proves (1).

## 3. Dependence on the leading binary words

Suppose $h=2^{\lceil\log_2 K\rceil}$, $T=M/h$. For any position
$n$ in the prime interval write
$$
 t_n=\left\lfloor T\{2^{K+n-m-2}S\}\right\rfloor
     \in\mathbb Z/T\mathbb Z .
$$
This is a word of $\log_2 T$ bits. Let $J$ be the set of all
$t_u$ from primes $u\equiv3\pmod4$ in that interval with
$a_{u-1},a_{u-2}$ even. Put $P_i=|\{n\in\mathcal P:t_n=i\}|$
and $I_s=\{i:P_i\ge s\}$ for $s\ge1$.
Then
$$
 \begin{aligned}
  D_2 &\gg \sum_i P_i^{3/4},\\
  D_2 &\gg s^{1/2}|2\cdot I_s-J|,\\
  D_3 &\gg s^{3/4}|2\cdot I_s-J|,                         \tag{4}
 \end{aligned}
$$
where $2\cdot I_s=\{2i:i\in I_s\}$ and the last bound uses
both signs for the even terms.

Indeed set $s_v=\sum_{j\ge1}2^{-j}a_{v+j}$. From
$W_{n-1}=2^K s_{n-1}-s_{K+n-1}$ and $s_{K+n-1}=O(K)$,
we have
$$
  \ell_n=h t_n+O(h),\qquad b_n=2h t_n+O(h),\qquad
  r_n=4h t_n+O(h)\pmod M .
$$
The first uses $s_{n-1}\equiv2^{n-2}S\pmod1$, valid here
since all the subtracted initial terms are integral. The other
two follow from (2), regardless of injectivity. For $u$ giving
$j\in J$ one also has $2W_{u-2}=h j+O(h)\pmod M$.
Any fixed label can be within $O(h)$ of $ahv$ modulo $M$ for
only $O(1)$ values of $v\bmod T$ when $a=\pm1,\pm2$.

Use subscripts $i$ for the sets $B_i,L_i,R_i$ corresponding
to the $P_i$ indices. By (3), either $B_i-L_i$ or $B_i-R_i$
has size $\gg P_i^{3/4}$. Their centers are $hi,-2hi$,
respectively, so bounded overlap proves the first bound of (4).
For $v=2i-j$ with $i\in I_s$, $j=t_u\in J$, either
$|B_i|\ge\sqrt s$ or $|R_i|\ge\sqrt s$ by $q$-injectivity.
The first gives $B_i-\ell_u$ centered at $hv$ and the second
gives $b_u-R_i$ centered at $-2hv$. Taking one representation
for each $v$ proves the second bound by bounded overlap.

For the third bound, if $B_i-L_i$ is the large set, translate
it by $-W_{u-2}$. The **doubled** resulting labels are within
$O(h)$ of $hv$. Otherwise translate $B_i-R_i$ by $\ell_u$,
giving labels near $-hv$. The overlap bound applies in either
case, since in the first case a fixed output also fixes its
double. The three positions have different residues modulo four
in both constructions. This proves (4).


## 4. Many depths with stronger triple counts

Put $H=\ln\ln X$. For $\gg X/H^2$ integers $K\in[X,1.1X]$,
simultaneously at every dyadic $4K\le M\le 2^K$,
$$
   D_3\ge \frac{X}{\ln X}
          \exp\big((C_*+o(1))(\ln H)^2\big),
       \qquad C_*=0.8178146464008\ldots.                    \tag{5}
$$
Here the signs are $(+,+,-)$, with the first positive position a
prime with odd current pairing. For a **positive proportion** of
$K$ in the interval one has
$$
                      D_3\gg X/(H^2\ln X).                   \tag{6}
$$
The proof uses progressions of endpoint labels at one common
precision. We vary $K$ after choosing those progressions.

Take $M_0=2^{\lfloor\log_2(4X)\rfloor}$. For $e\in[2.4X,2.7X]$
write $R_e=W_{e-K}$, $L_e=W_{e-K-1}$, now modulo $M_0$.
All positions are in $I_K$ and labels are independent of $K$ since
only the last $\log_2 M_0$ entries of the column matter. We have
$$
                 R_e-2L_e=a_e\pmod{M_0}.
$$
Choose any family $\mathcal E$ of $P\ge X/(\ln X)^2$ endpoints
in this range with distinct $a_e$. These values stay distinct
modulo $M_0$. We will use many identities
$$
           L_f+L_g-R_e=-a_e\pmod{M_0},\qquad
              f,g,e\in\mathcal E.                            \tag{7}
$$
Require $f,g,e$ all distinct and $f,g\ne e+1$, so
that all three positions are distinct.

### Matching the endpoints

There exist $t=\lfloor\eta\ln X/H^2\rfloor$ rounds of triples
$(e,f,g)$ satisfying (7), each round using disjoint endpoints
and having $\gg P$ triples. Moreover no two triples have the
same ordered pair $(e,f)$. Here $\eta>0$ is a sufficiently small
fixed constant to be chosen.

Construct each round greedily until fewer than $P/2$ vertices
remain. For a given candidate center $e$ we exclude $e,e+1$
and all its previous partners from both outer slots. This
excludes at most $2+2t$ vertices. A label $L_e$ with multiplicity
at least $5+2t$ in the remaining set gives an immediate triple.
Otherwise at least $P/(10+4t)$ distinct labels remain. Take one
representative per label and call the label set $A$. By the
[progression count in Eight signed columns, Section 2](../../eight-split.md#2-representing-the-doubled-label-at-both-precisions),
there are more than $X^{3/2}$ ordered progressions
$L_f,L_e,L_g$ of distinct labels, with $L_f+L_g=2L_e$.
To specify the application, one embeds the labels in a prime
field of order between $2M_0$ and $4M_0$, samples progressions
of length $\lfloor X^{1/8}\rfloor$, and applies
[Bloom and Sisask, Theorem 1](https://arxiv.org/pdf/2309.02353#page=1)
at density $\gg(\ln X)^{-3}$. The count is
$\gg M_0 |A|/X^{1/4}$, which gives the assertion also at this
slightly smaller density. At a fixed middle label each excluded
partner prevents at most two progressions. Hence only
$O(X(1+t))$ progressions are blocked and another triple exists.

### Marking positive positions

Choose $K$ uniformly among the integers in $[X,1.1X]$. Mark $f$
if $f-K-1$ is a prime congruent to $3\pmod4$.
The prime number theorem in fixed progressions gives each mark
probability $\gg1/\ln X$. Two distinct $f,f'$ have joint
probability $O(H^2/(\ln X)^2)$ by the
[prime-pair sieve in Seven signed terms, Section 1](../../seven.md#1-prime-endpoints-with-even-current-entries).
The same bound holds for the event that $f$ is marked and either
$a_{g-K-1}$ or $a_{e-K}$ is odd for a triple $(e,f,g)$.
Indeed, besides $O(\sqrt X\ln X)$ possible higher prime powers,
each of the latter positions must be prime or twice prime.
Calling it $du$ with $d\in\{1,2\}$ and $u$ prime gives the
second prime $du+v$ with $v=f-g$ or $f-e-1$, both nonzero.
These upper bounds use $G(v)\ll H^2$ from the linked sieve.

Call a center $e$ successful if at least one of its triples has
a marked $f$ with the other two positions even in current
pairing. The expected number of marked triples is $\gg Pt/\ln X$,
the expected number lost to wrong parities is
$O(PtH^2/(\ln X)^2)$, and the expected number of pairs of
marked triples sharing a center is $O(Pt^2 H^2/(\ln X)^2)$.
The last estimate uses the nonrepetition of $(e,f)$. Fixing
$\eta$ sufficiently small, the number $U$ of successful centers
thus satisfies
$$
              \mathbb E U\gg Pt/\ln X\asymp P/H^2.
$$
Since $U\le P$, a proportion $\gg1/H^2$ of $K$ achieve
$U\gg P/H^2$. Every such center gives a distinct legal residue
via (7), also at every higher precision because $M_0\mid M$.

For (5), use the localized distinct totients from
[Eight signed columns, Section 3](../../eight-split.md#3-the-number-of-available-corrections).
Its argument using [Ford's Theorem 1](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=2)
gives $P\ge (X/\ln X)\exp((C_*+o(1))(\ln H)^2)$ in this interval.
The factor $H^2$ does not change that estimate.

For (6), take $\mathcal E$ to consist of the primes in the
interval, so $P\asymp X/\ln X$. Write $Z$ for the number of
marked primes in this set. Then $U\le tZ$, since a given $f$
occurs at most once per round. The prime-pair upper sieve gives
$Z\ll XG(K+1)/(\ln X)^2$, where
$G(v)=\prod_{p\mid v,\ p>2}(1-2/p)^{-1}$ over primes.
As in [Seven signed terms, Section 2](../../seven.md#2-removing-the-coefficient-two),
$\sum_{1\le v\le2X}G(v)^2\ll X$ by expanding over squarefree
divisors. Consequently $\mathbb E U^2\ll (Pt/\ln X)^2$.
Cauchy–Schwarz gives $U\gg P/H^2$ for a positive proportion
of $K$, as claimed.
