# A short signed sum of gaps between strict returns

A gap is the positive distance between the two centers of a
strict return. We show that a bounded number of **large** gaps
can add with signs to a nonzero integer of size at most a fixed
power of $\ln\ln X$. The common divisor used to match the
weighted totients need not divide their gaps.

## 1. Result

Write $L=\ln X$, $B=\ln L$ and
$$
 a_i=\varphi(i)/2,\qquad P_2=0,\quad P_i=2P_{i-1}+a_i,
 \quad T_i=\sum_{j\ge0}2^{-1-j}a_{i+j},\quad W_i=2a_i+a_{i+1}.
$$
For an edge $[n]-[v]$ write
$$
 d_e=n-v,\quad A=a_n-a_v,\quad P=P_{n-1}-P_{v-1},
 \quad T=T_n-T_v,\quad m=1+v_2(P),\quad r=1+v_2(A).
$$
There are absolute constants $k,C,C_0$ such that for every
large integer $X$ we can choose $2\le l\le 2k$ edges on
disjoint centers $2.4X\le v<n\le 2.7X$ and signs $\sigma_i$
with
$$
                1\le d=\sum_{i=1}^l\sigma_i d_{e_i}\le B^C.    \tag{1}
$$
Each edge has
$$
 \begin{gathered}
  X/B^{C_0}\le d_e=o(X),\quad W_n=W_v,\quad A\ne0,\\
  r\le R_0-B/3,\quad R_0<m\le .9X,\quad
                       R_0=\lfloor 2B-B^{4/5}\rfloor,\\
  X/(4L)<|T|\le 2X,\qquad
             |T-J|\le 1/B,\quad J\in2\mathbb Z\setminus\{0\}.  \tag{2}
 \end{gathered}
$$
The original levels are $m,r,m+2$. All the two-position
patterns can use a single common positive position with
odd half-totient and an even half-totient at every
negative position. Their depths may differ. The signs in (1) only
specify which direction to traverse each gap.

The small quantity in (1) is a distance between indices.
Section 6 uses it to shorten a test on the actual tails.

## 2. A family of strict pairs

Use **one** of the [two supplies](chen-sums.md#3-two-supplies-with-coprime-odd-factors)
and [its progression calculation](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope).
Take $s=\lfloor B/8\rfloor$, $G=2^s G_o$ and change the
extra prime $\ell\equiv3\bmod4$ to the range
$$
                Y<\ell<2Y,\qquad Y=B^a
$$
with $a$ a sufficiently large fixed number. The reciprocal
sum is $\asymp1/\ln Y$ by the prime number theorem in the
fixed progression. Omit the possible exceptional prime.
Write $d_0=2\ell d_1$ for the multiplier called $d$ there.
The other multiplier is $c$. The auxiliary primes are
$z_1,z_2,z_3$, and $\mathfrak P$ is the sum of $1/(cd_0)$
over the multiplier pairs.

This change costs at most $O(\ln B)$ in the logarithm of the
mass. In particular the [surplus (3)](chen-sums.md#3-two-supplies-with-coprime-odd-factors)
still gives $G\mathfrak P/L^2$ larger than every fixed power
of $B$ and $\mathfrak P\ge\exp(-O(B^2))$. Each individual
$\ell$ contributes $O((\ln Y)/Y)$ of the mass. The ordinary
slot primes have rough residuals with no prime factors through
$L^{100}$. Thus $\ell-1$ introduces no odd common factor with
them or with $\varphi(c)/G$. Take $a>10$ so $\ell$ lies above
all allocation primes and the small predecessor offsets.
It lies below the lower end $L^{20}$ of the
predecessor record range. The auxiliary exclusions for $\ell$
cost $O(1/Y)$. The conductor and size restrictions are unchanged.

There are $\gg X\mathfrak P/L^2$ centers of one type with
$2^{R_0}\mid P_{n-1}$, $n=cp$ and
$n+1=d_0z_1z_2z_3w$ as in the supply. Group them by $W_n$
and $\lfloor4B\{T_n/2\}\rfloor$. The tail coordinate may use
the first $\lceil 2\log_2 X\rceil$ terms with error $O(1/X)$.
Since $G\mid2W_n$, the number of keys is $O(BX/G)$. The
off-diagonal count by Cauchy–Schwarz, orienting with $n>v$, is
$$
             \gg E_0/B,\qquad E_0=XG\mathfrak P^2/L^4
                                       =X^{1+o(1)}.            \tag{3}
$$
This gives the rounding in (2). Remove the exceptional lines,
the cases $2^{\lfloor B\rfloor}\mid 2A/G$ and the cases
$|T|\le X/L$ by [the estimates (4) and (5)](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope)
at $U=1$. The latter two costs are
$O(E_0(2^{-\lfloor B\rfloor}+1/L)L^{o(1)})=o(E_0/B)$.
The changes to the regularity tests use only
$O(\ln Y)=O(B)$ prime divisors of the extra factors. For
finite comparisons one may instead remove truncated differences
of magnitude at most $X/(2L)$, giving the stated lower bound.
In fact $4T=T_{n+2}-T_{v+2}$ and $T_i\le(i+1)/2$
give $|T|\le X$ on these matches, as needed for $U=1$. These removals
give $r\le s+\lfloor B\rfloor$ and $J\ne0$.

For equal $\ell$ on the two sides we need a specified
polynomial loss in $B$. Before any tail tests the
[length sum](chen-bounded-sums.md#2-the-two-samples-and-the-majorants)
and the four-form upper sieve give
$$
        O\big(E_0 B^{C_1}(\ln Y)/Y\big)+O(X^{1-\delta_1})
$$
for some absolute $C_1,\delta_1>0$. Indeed on the remaining
lines the sum over the last two free primes of the gcd weights
is $B^{O(1)}$ at fixed earlier tuples. The sieve cost per
length is $L^{-4} B^{O(1)}$ since the product of the nonzero
slopes and determinants has log size $O(L)$, and its exceptional
prime reciprocal sum is $O(\ln B)$. The restricted earlier
tuples contribute the sum of the squared masses for individual
$\ell$. All these powers of $B$ are independent of $a$,
since $Y<L$ eventually. Take $a>C_1+4$. Finally the
[visibility deletion](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope)
costs $X^{1/2+o(1)}$ or less, by the bound on edges through a
site and the two-approximant estimate for $m>.9X$.
Thus $\gg E_0/B$ edges remain, with incidence probability
$O(X^{-.2})$ per site for the uniform distribution.

## 3. The step of the gap

Use the notation
$$
 \begin{gathered}
 c p+1=u t q,\quad u=d_0\prod_{i\le j}z_i,\quad
 C_*=\varphi(c)/G,\quad b_*=\varphi(u)/G,\\
 H=(2C_*u+cb_*)t-cb_*,\qquad
 g=(H,H'),\qquad V=Xg/(GHH').
 \end{gathered}
$$
For the prime type $j=2,t=z_3,q=w$. For the other type
$j=3,w=tq,t<q$. Primes on letters refer to the second
center. The common $2W/G$ has step $HH'/g$.
Consequently the gap has integer step $E/g$, where
$$
 \begin{aligned}
 E&=cut H'-c'u't'H=A_0tt'-B_0t+C_2t',\\
 A_0&=cu(2C_*'u'+c'b_*')-c'u'(2C_*u+cb_*),\\
 B_0&=cuc'b_*',\qquad C_2=c'u'cb_* .
 \end{aligned}                                                \tag{4}
$$
Here $A_0\ne0$. In fact
$$
 \frac{G H}{cut}
   = 2\frac{\varphi(c)}c+\frac{\varphi(u)}u(1-1/t)
   = 2+(1-1/\ell)/2+O(s/X^{\epsilon_0/s}).
$$
The same asymptotic holds on omitting $1/t$ in the middle
expression. The two main terms for different extra primes
are separated by $\gg Y^{-2}$ and differ by $O(1/Y)$.
Thus
$$
             Y^{-2}GHH'\ll|E|\ll GHH'/Y .                     \tag{5}
$$
Likewise $2W_n/n$ equals this main term up to
$O(s/X^{\epsilon_0/s})$ since the remaining $p,q$ are large.
As $W_n=W_v$, this gives $X/Y^2\ll d_e\ll X/Y$, proving
the size assertion of (2), for example with $C_0=2a+1$.

The essential difference from the increment step is that
there is no outside factor $G/2$ in $E/g$. We verify the
counting details for this change next.

## 4. A moment bound for gaps

Let $\mu$ be the probability distribution of $d_e$ from
Section 2. Use the nonnegative [four-form sieve on each line](chen-bounded-sums.md#3-fourier-estimate-on-one-line)
on an interval of length $O(V)$, and normalize the total by
$E_0$. Denote this measure on integer gaps by $\nu$. One
may extend each interval, using the affine formula for the
gap throughout. We have $\mu\ll B\nu$ by (3). We claim that
for a fixed integer $k_0$
$$
                   \int_0^1|\widehat\nu(\alpha)|^{2k_0}
                                  \,d\alpha\ll B^{O(1)}/X .    \tag{6}
$$
Hats use the kernel $\exp(2\pi i\alpha d_e)$.

### 4.1. Reduction to almost integral steps

Use the [bounds on the earlier factors](chen-sums.md#4-matching-lines-with-a-nonnegligible-slope)
with a fixed sufficiently small $\delta>0$. In particular
$t,t'\ge T_{\min}$, with $T_{\min}$ a fixed positive power
of $X$ at most $X^{\delta/10}$. For each fixed pair of tuples
before $t,t'$ the gcd $g$ divides a nonzero integer $D_0$
independent of these two primes, and $4\Vert g$. By the
hierarchy we can take
$$
 |D_0|,\ |A_0|,\ B_0,\ C_2,\ G\le T_{\min}^{.001},
                 \qquad HH'\le X^{1-3\delta/2}.
$$
Indeed in the prime type these quantities before $t,t'$
are $X^{O(\epsilon_2)}$ except for $G=X^{o(1)}$, with
$T_{\min}=X^{\epsilon_3}$. In the other type the earlier
data cost $X^{O(\epsilon_3)}$ with $T_{\min}=X^{\delta/10}$.
We have $V\ge X^\delta$ and $\sum V\ll E_0L^4 B^{O(1)}$
by the length sum already used.

Take $0<\gamma<\delta/20$. Apply the
[line Fourier bound (4)](chen-bounded-sums.md#3-fourier-estimate-on-one-line)
at $\theta=\alpha E/g=h_0/h+\zeta$, with a reduced
approximation of denominator $h\le V/X^\gamma$ and
$|\zeta|\le 2X^\gamma/(hV)$. Its bound is
$$
  \ll V L^{-4} B^{O(1)} h^{-1/2}(1+V|\zeta|)^{-1}
                                      +O(VX^{-\gamma/2}).
$$
The indicated polynomial dependence follows since the independent
mean is bounded by $L^{-4} B^{O(1)}$ as in Section 2, and the
remaining factor for prescribed primes dividing $h$ is
$O(C_3^{\omega(h)}/h)\ll h^{-1/2}$. Thus $\nu$ has mass
$B^{O(1)}$.

Let $2\le R\le X^\rho$ for a sufficiently small fixed $\rho>0$.
All lines except those with $h,V|\zeta|\le R^{1/64}$ cost
$O(B^{O(1)}R^{-1/128})$ in the transform. On the remaining
lines
$$
        \|h\alpha E\|\le R^{1/32}GHH'/X,\quad h\le R^{1/64},    \tag{7}
$$
since $g/V=GHH'/X$. Choose one reduced approximant
$z/Q$ to $\alpha$ with $Q\le X^{1-\delta/2}$ and error
$\le 2/(Q X^{1-\delta/2})$.

### 4.2. Large denominators

For $Q\ge T_{\min}^{.1}$ fix the earlier factors and take
dyadic boxes $t\asymp T_1,t'\asymp T_2$. Put
$Z=T_{\min}^{.005}T_1T_2$ so that $|E|,GHH'\ll Z$
and $Z\le X^{1-3\delta/2}$ after reducing the hierarchy.
Each fixed $E$ occurs at most $X^{o(1)}$ times by
$$
        (A_0t+C_2)(A_0t'-B_0)=A_0E-B_0C_2.
$$
Neither factor vanishes by size, and $A_0\ne0$. By (7),
$\|hz E/Q\|\ll R^{1/32}Z(1/X+1/(QX^{1-\delta/2}))=:\Delta$
where the implied constant is included in $\Delta$.
Counting periods gives $O((1+Zh/Q)(1+Q\Delta))$ integers
$E$ for each $h$. Dividing by $T_1T_2$, the four terms are
bounded up to constants by
$$
 \frac1{T_1T_2},\quad
 \frac{T_{\min}^{.005}h}Q,\quad
 T_{\min}^{.005}R^{1/32}(X^{-\delta/2}+X^{-1+\delta/2}),\quad
 T_{\min}^{.005}hR^{1/32}Z(1/X+1/(QX^{1-\delta/2})).
$$
Choose $\rho$ with $X^\rho\le T_{\min}^{.001}$, also small
relative to $\gamma$. These save at least $T_{\min}^{.07}$,
absorbing the sum over $h$, the divisor loss, dyadic boxes
and $g\le T_{\min}^{.001}$. This bounds the sum of $g/(tt')$
under (7) by $O(T_{\min}^{-.05})$ at fixed earlier factors.
Use $V\asymp XGg/(cuc'u'tt')$ and sum their reciprocal weights
to get a contribution $\ll B^{O(1)}R^{-1/128}$.

### 4.3. Small denominators

For $Q<T_{\min}^{.1}$ multiply (7) by $Q$ and substitute the
approximation. The error is $o(1)$ using $GHH'\le X^{1-\delta}$
and the bounds on $Q,h$. Hence $Q\mid hE$. Also
$|hE(\alpha-z/Q)|=o(1)$, so (5) and (7) give
$$
                   |\alpha-z/Q|\ll Y^2 R^{1/32}/X.             \tag{8}
$$
If $Q\le R$, we leave this arc as exceptional. Otherwise fix
$h$, and put $Q_*=Q/(Q,h)>R^{63/64}$.

Here are details of the cost of $Q_*\mid E$. Fix an odd
$m\mid D_0$ and impose $m\mid H,H'$, fixing each variable
modulo $m$ when possible, by the coprimalities on the lines.
For a prime power dividing $Q_*$ remove the common power
of that prime from $A_0,B_0,C_2$ up to the required exponent.
If a constraint remains and $B_0$ is now a unit,
$(A_0t+C_2)t'=B_0t$ fixes $t'$ given $t$ in unit classes.
If $C_2$ is a unit, reverse the variables. If neither is a
unit, $A_0$ is a unit and there are no solutions. Thus the
conditional fraction among unit residues is at most
$$
   \frac{Q_*}{\varphi(Q_*)}
   \frac{(Q_*,B_0,C_2)(m,Q_*)}{Q_*}.
$$
Indeed at each prime the prescribed class loses at most the
shared power in the modulus of the determined variable.
The moduli are $\le T_{\min}^{.101}$. Brun–Titchmarsh on
dyadic intervals therefore gives the same bound up to a fixed
constant times $1/\varphi(m)^2$ for the prime reciprocal sums.
Take $m=g/4$ and sum with weight $4m$ by
[the divisor calculation](chen-sums.md#small-denominators).
This bounds the sum of $g/(tt')$ by
$$
             B^{O(1)}\tau(Q_*) (Q_*,B_0)/Q_* .
$$

Average over earlier factors with weights
$1/(\mathfrak P^2 c u c'u')$. We have
$$
              \mathbb E (q_0,B_0)^{1/2}\ll Y q_0^{.01}
                      \quad(q_0\ge1).
$$
In [the uniform divisor average](chen-bounded-sums.md#4-a-uniform-divisor-average)
the product was $C_*u c'b_*'$ and here it is $cu c'b_*'$.
Thus each slot of $c$ contributes its prime in place of
its rough residual. The proof covers both, with only one
contribution from each independent slot. To spell out the
bound, remove $\ell,\ell'-1$ and the bounded powers of two,
costing $O(Y)$ after the square root. In the remaining
product a prescribed divisor $l_0$ has reciprocal probability
$O(l_0^{-.9})$. Indeed for an ordinary slot a nontrivial
divisor $l$ assigned to it costs at most $l^{-.97}$, using
the reciprocal slot bounds and $l>L^{100}$. The assignment
count for the ordinary part $l_1$ is at most
$(O(s))^{\Omega(l_1)}\le l_1^{.01}$, where $\Omega$ counts
prime factors with multiplicities. For an auxiliary prime or
its predecessor the cost is $O(l^{-.98})$ by the same
Brun–Titchmarsh and integer estimates as in the linked proof.
Splitting between the ordinary part and boundedly many
auxiliary factors costs $O(l_0^{.01})$. Summing with weight
$l_0^{1/2}$ over the divisors of $q_0$ proves the claim.

Bound $(Q_*,B_0)/Q_*$ by its square root, use
$\tau(Q_*)\ll Q_*^{.01}$ and sum over $h\le R^{1/64}$.
As $Y=B^a$, the contribution is $\ll B^{O(1)} R^{-1/128}$
by the line estimate. We have proved
$$
 |\widehat\nu(\alpha)|\ll B^{O(1)} R^{-1/128}
$$
outside arcs of total measure $O(Y^2 R^{2+1/32}/X)$ by (8).
Use the trivial mass bound on the arcs for $R=2$, then double
$R$ up to $X^\rho$, taking the measure estimate at the upper
end of a band and the transform estimate at the lower end.
For $k_0=\lceil1000/\rho\rceil$ the dyadic series converges
and the last complement costs $o(X^{-1})$. This proves (6).

## 5. Disjoint pairs and the short distance

Take $k=k_0+40$. Draw $N=\lceil X^{.05}\rceil$ independent
edges with the law of Section 2. With probability $1-o(1)$
all sites are distinct, by the incidence bound. Conditionally
on the draws, form a sum of gaps over a uniform $k$-subset
of the slots. The expected conditional collision probability
of two independent such sums is $\ll B^{O(1)}/X$. Indeed
more than 40 shared slots have probability $O_k(N^{-41})$.
Otherwise, after fixing only the index sets and cancelling
the common terms, retain $k_0$ unmatched slots per side.
Condition on all other draws. By positivity and $\mu\ll B\nu$,
the probability of any prescribed difference is bounded by
$O(B)^{2k_0}$ times (6), by Fourier inversion.

Thus there is a site-disjoint draw giving $\gg X/B^{O(1)}$
distinct sums, by Markov and Cauchy–Schwarz. They lie between
zero and $kX$. Subtract two consecutive distinct sums at
minimum distance, cancelling common terms. This proves (1),
increasing $C$ if necessary. Remove any zero subsums to
make the partial sums distinct. A single edge cannot remain
by (2).

Choose a prime $u_0\equiv3\bmod4$ in $[1.46X,1.48X]$ with
$a_{u_0-d_e}$ even on every edge used. The
[translated-prime bound](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices since the list has bounded length.
Use positions $+u_0,-(u_0-d_e)$ and depth $K=n-1-u_0$ for
each original edge. Then $.92X-O(1)\le K\le1.24X$, the
positions are legal through $K+2$, and $m+2$ must be visible.

## 6. Testing two depths in a short prescribed window

The width of the window is a fixed power of $B$. Its location
can be a distance of order $X$ from the original return.
It depends on the walk and the scale, and can be specified
**before** measuring the translated tails. No translated
weighted-sum equality is required.

Fix a list in (1)–(2) and let
$$
 x_0=0,\quad x_i=\sum_{j\le i}\sigma_j d_{e_j},\quad
 M=\lceil 2.8X\rceil,\quad
 t_i=M+\max(x_{i-1},x_i)-n_i .
$$
Thus $x_l=d$. Write $U_i(t)=T_{n_i+t}-T_{v_i+t}$.
At offset $t_i$ the two centers are $M+x_{i-1},M+x_i$ in
some order. Put
$$
        J_X=\lceil B^{C+1}\rceil,\qquad
        F_X=\lfloor J_X/(100k)\rfloor .
$$
Here we may take $C\ge2$. Abbreviate these by $J,F$.
Use the same two positions $+u_0,-(u_0-d_{e_i})$ from
Section 5 at depths $K_i+t_i+s$ for $J\le s\le9J$.
These depths are between $1.32X-o(X)$ and $1.34X+o(X)$
since $k$ is fixed and the gaps are $o(X)$. Thus the two
positions remain legal and the current pairing stays odd.

**Test.** Ask whether some edge and $J\le s<s+p\le9J$,
$p\le F$, satisfy
$$
 \operatorname{dist}\big(U_i(t_i+s+p)-U_i(t_i+s),
                             \mathbb Z+1/2\big)\le 1/(2F).      \tag{9}
$$
This compares the same unit signs at two depths. There is
also a one-depth version. For any prescribed integer
$2\le G_1\le2^F$ ask for some edge, $J\le s\le9J$ and odd
$1\le h\le G_1$ with
$$
 \operatorname{dist}\big(hU_i(t_i+s),\mathbb Z+1/2\big)
                                       \le 1/(2G_1).           \tag{10}
$$
One can take $G_1=2^F$, or let it grow arbitrarily slowly.
The multiplier preserves odd pairing.

**Equivalence.** If $S=\sum\varphi(i)2^{-i}$ is irrational,
there are unbounded $X$ such that at every integer scale
from $X$ through $X+J_X$, using that scale's parameters,
(9) and (10) succeed for every such list and every allowed
$G_1$. The successful edges may differ. Conversely, success
in (9) at unbounded scales, or in (10) with $G_1\to\infty$,
forces irrationality. Indeed if the odd denominator part were
$q$, all late tails would belong to $q^{-1}\mathbb Z$ and
the distances would be at least $1/(2q)$.

### Proof by telescoping

Write $\theta=S-3/4$ and
$$
  Z_i=\sigma_i(2^{M+x_i-2}-2^{M+x_{i-1}-2})\theta .
$$
This equals the sum of prefix and tail differences of edge
$i$ at offset $t_i$. At offset $t_i+s$ that sum is $2^s Z_i$.
In particular
$$
            \sum_{i=1}^l\sigma_i Z_i=(2^d-1)2^{M-2}\theta.      \tag{11}
$$
For (9) place the $F+1$ points
$\{2^{8J+a}Z_i\}$ for $0\le a\le F$ on the circle.
Two have circular distance at most $1/(F+1)$. Thus for
$L_i=2^a(2^p-1)$ with $0\le a<a+p\le F$ there is an integer
$V_i$ with
$$
                   |L_i 2^{8J} Z_i-V_i|\le 1/(F+1).
$$
For (10) use the points $\{b2^{8J}Z_i\}$ for
$0\le b\le G_1$ instead. We get $L_i=2^a h\le G_1$ with
$h$ odd, $a\le F$ and error $\le1/(G_1+1)$.

If $2^{7J}\nmid V_i$, set $r=v_2(V_i)<7J$ and divide the
approximation by $2^{r+1}$. Removing the integer prefixes
gives the desired half-integer test at $s=8J+a-r-1$,
with the second depth $s+p$ for (9). Both bounds on $s$
are satisfied. Consequently a failure of either version gives,
for every edge, a positive $L_i\le2^F$ with
$$
                       \|L_i2^J Z_i\|\le 2^{-7J}.
$$
Use (11) and multiply by $\prod_i L_i$. Since
$2kF+d\le J$ eventually, we have
$$
 \|q_X 2^{A_X}\theta\|\le 2^{-6J},\qquad
 q_X=(2^d-1)\prod_i L_i\in[1,2^J],\qquad A_X=M-2+J .           \tag{12}
$$
Here $d>0$ rules out the zero coefficient. The large gaps
have disappeared from the bound on $q_X$.

If every sufficiently late $[X,X+J_X]$ contains a failure,
take consecutive failing scales $X<Y$. Then
$Y-X\le 1+J_{X+1}$ and $J_Y\sim J_X$. In particular
$0\le A_Y-A_X\le(2.8+o(1))J_X$. The two approximating
rationals in (12) have denominators $q_X2^{A_X}$ and
$q_Y2^{A_Y}$. If different, their distance is at least
$1/(q_X q_Y2^{A_Y})$. Multiplying the sum of error bounds
by $q_X q_Y2^{A_Y}$ gives at most
$$
       q_Y2^{A_Y-A_X-6J_X}+q_X 2^{-6J_Y}=o(1).
$$
Thus the approximants eventually agree and their limit is
rational. This proves the simultaneous assertion.

### A restriction on the original roundings

There is a separate necessary condition for rationality
before any additional measurements. If $S$ is rational
with odd denominator part $q$, the bound $|T-J|\le1/B$
in (2) implies $T=J$ on every edge eventually. The identity
$$
         P+T=2^{v-2}(2^{d_e}-1)(S-3/4)
$$
then gives $q\mid 2^{d_e}-1$ on each edge. Consequently
$q\mid 2^d-1$ for every positive signed distance $d$ in
(1), by invertibility of two modulo $q$. For instance, if
a distance four persisted indefinitely it would force
$q\mid15$. This observation gives no restriction on the
power of two in the denominator and (1) alone allows $d$
to grow without bound.

### What has to be read

Once the list is fixed, use
$D=\lceil\log_2 X\rceil+3F+10$ terms for each forward
tail. The omitted error at $i$ is at most
$(i+D+1)2^{-D-1}$. Even after multiplying by $2^F$ the
error is $O(2^{-2F})$. Thus the same equivalences hold
using truncated tails and doubling the tolerances, since
the enlarged errors still tend to zero. For each visited
vertex of the walk the union of the required consecutive
indices has length at most $D+8J=\log_2 X+O(B^{C+1})$.
The search uses a bounded number of these intervals. The
earlier [two-depth criterion](chen-four-digits.md#2-a-parity-test)
also uses unit signs, with a much longer range of possible
translations and a smaller tolerance. The present proof gives
no unconditional hit at unbounded scales.

## 7. Two checked edges four apart in gap

At $X=2^{23}$ take the following two edges from the
[wide search](chen-frequency.md#6-three-observed-returns-on-one-fixed-pair)
at $R=5$. Both use the same positive position $12247423$.
The negative position is obtained by subtracting the gap.

| $n$ | $v$ | Gap | Original depth | Levels | Original rounding |
|---:|---:|---:|---:|:---:|---:|
| 21759906 | 21735506 | 24400 | 9512482 | 7, 4, 9 | −191520 |
| 20680680 | 20656284 | 24396 | 8433256 | 12, 4, 14 | 10686 |

Traverse the first gap forwards and the second backwards.
The visited indices are $23488103,23512503,23488107$ and
$d=4$. Take the finite parameters $J=32,F=12$ for the tests
in Section 6, independently of the asymptotic choice. Both
edges have the same upper translated center $23512503+s$.
The [exact check](experiments/adjacent/returns/gap_walk.py)
finds, in particular, the following results.

| Gap | $s,p$ in (9) | Distance to half-integer at most | $s$ for an odd rounding with unit signs | Rounded value | Error at most |
|---:|:---:|---:|---:|---:|---:|
| 24400 | 223, 3 | 0.000107223 | 287 | −782541 | 0.002455240 |
| 24396 | 36, 9 | 0.000003884 | 75 | −238099 | 0.002192432 |

The prefix difference is even at each of the last two
roundings. The code also checks (10) at $G_1=4096$. It uses
trial division and 112-term integer sums. In units of
$2^{-112}$ each omitted positive tail at $i$ is bounded by
$(i+113)/2<3X$. The search chooses small errors within the
window and does not estimate a frequency. Run from the root
with `python3 -B experiments/adjacent/returns/gap_walk.py`.
