# Nearly uniform words in a growing interval of late slots

At **every physical start** of the [disjoint trial](paired-disjoint.md),
a consecutive suffix of order $\sqrt m$ slots gives order
$\sqrt m$ nearly uniform bits of the angle, with exponentially
small error in $\sqrt m$. This holds for the four actual columns
at their original weights. It includes the finite and infinite
endpoints and allows conditioning on prime incidences that
determine the true omissions to exponential accuracy.

There is also a joint statement. After recording which slots
contain a prime in a specified band, we get independent uniform
words to exponential accuracy at **all** the slots with such
a hit. The probability of missing the band at a slot can be made
an arbitrarily small fixed constant. The joint statement controls
the entire family of masks deleting slots from this interval.
If the unmodified modulus reaches $.832$, every nonempty mask
in the family has both moduli below $.4193$ at that same start.
This leaves open whether the unmodified modulus can be large.

## 1. The trial and the suffix

Let $X$ be a positive integer and write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad h=2p_*\Pi,\quad
 N=\lfloor X^{.8}\rfloor,\\
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor,
 \qquad e(x)=\exp(2\pi\mathrm i x).
 \end{gathered}
$$
Use any legal gap $G$, step prime $m^3\le p_*\le2m^3$
and physical start $t$ of
[the original test](paired-disjoint.md#1-the-statistic).
Thus $t=3n-3+j_0$ for $4\mid n$ in $[.852X,.878X]$ and
$0\le j_0\le11$. In particular $0<G\le .075X$ and $p_*\nmid G+d$ for $|d|\le3m$.
All probabilities for the trial use $r$ uniform over the
integers $N\le r<2N$. Put
$$
 \begin{aligned}
 V(y)&=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi)=1}}\varphi(d),
 & y_{uvj}&=t+2rh+uh+vG+j,\\
 T_j&=2^{-j}\sum_{u,v=0}^1(-1)^{u+v}\varphi(y_{uvj}),
 & Q_j&=2^{-j}\sum_{u,v=0}^1(-1)^{u+v}V(y_{uvj}).
 \end{aligned}
$$
For $i=0,1$ let $Q_{ij}^{\rm ref}$ be $Q_j$ with $2rh$
replaced by $ih$. For a deletion mask $B\subseteq[1,L]$
the finite and complete comparison turns are
$$
 \begin{aligned}
 A_i^B&=\sum_{j\le L,\ j\notin B}Q_j
               -\sum_{j\le m,\ j\notin B}Q_{ij}^{\rm ref},\\
 Y_i^B&=\sum_{j\ge1,\ j\notin B}(Q_j-Q_{ij}^{\rm ref}),
       & U_i&=A_i^B-Y_i^B .
 \end{aligned}                                                   \tag{1}
$$
The true omissions $U_i$ are independent of the mask.
The [proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives $V(y)=yF_P(y)-\mathbf1_{(y,\Pi)=1}-\varphi(y)$, where
$F_P(y)=\prod_{p\le P,\ p\mid y}(1-1/p)$.
Since $\Pi\mid h$, $Q_j+T_j$ is independent of $r$.
Indeed differencing $yF_P(y)$ in $h$ gives $hF_P(y)$ and
the indicator has zero difference. The same affine contribution
occurs at the references.

Write $[x]_k=\lfloor2^k\{x\}\rfloor$, let $\mathcal U_k$
be the uniform law on the $2^k$ words and use the conditional
modulus
$$
       H_{\mathcal R}(Z)=\mathbb E|\mathbb E[e(Z)\mid\mathcal R]|.
$$

**Suffix theorem.** Fix
$$
 0<\gamma<\sqrt{.8/6},\quad D=\lfloor\gamma\sqrt m\rfloor,
 \qquad 0<\tau<1,\quad 0<\lambda<\tau/2.
$$
Use the integer slots
$$
 \mathcal J=[m-D,m-\tau D],\qquad
 \mathcal B=[m-D,m+\lceil\epsilon D\rceil],
$$
where $\epsilon>0$ is sufficiently small depending on $\gamma$.
All of $\mathcal J$ is in $[1,L]$ for large scales.
The following conventions specify the joint record.

* At each $j\in\mathcal B$ take the incidences $p\mid y_{uvj}$
  at all four addresses for every prime
  $p\le 2^{b_j}$, where $b_j=(m-j)_++\epsilon D$.
  Only divisibility is recorded.
* Let $\mathcal Q$ consist of primes
  $2^{\lambda D}<q\le 2^{\tau D/2}$
  except divisors of $2h$ and divisors of any nonzero
  difference of two addresses of $\mathcal B$.
  For $S\subseteq\mathcal J$ let $\mathcal R_S$ be the
  record after hiding only incidences at $q\in\mathcal Q$
  in the slots of $S$. In particular the record retains
  all the incidences just specified at every other slot.
  Write $\mathcal R=\mathcal R_{\mathcal J}$.

For any $a=L,m,\infty$ take
$$
                      Z=\sum_{j=m-D}^a Q_j .
$$
One may add either true omitted turn with either sign or include
the reference suffix at its original length. There is a constant
$c>0$ depending only on the fixed parameters such that for
$k=\lfloor cD\rfloor$ and any $\mathcal R$-measurable rotation
$\theta$,
$$
 \boxed{
 H_{\mathcal R}(Z)+
 \mathbb E\left\|\mathcal L([Z+\theta]_k\mid\mathcal R)
                              -\mathcal U_k\right\|_{\rm TV}
                          \ll 2^{-cD}.}                         \tag{2}
$$
All estimates are uniform in the legal trial.
Any prescribed sum over $S\subseteq\mathcal J$ with
$|S|\ge c_0 D$ for fixed $c_0>0$ has the same conclusion,
even with arbitrary signs and the larger record $\mathcal R_S$.
The constant $c$ can then depend also on $c_0$.

## 2. Records and words for arbitrary packets

Here are the more general hypotheses used in the proof.
They allow shorter packets farther from the end. Fix
$0<\tau<1$, $0<\lambda<\tau/2$, $0<\delta<.8/3$,
$0<\nu\le1$ and $C\ge1$. Take integer $D$ with
$$
      20\lambda^{-1}\log_2m\le D=o(m),\qquad
                        E=\min(D,m/D).
$$
Let $\mathcal J$ be any nonempty set of integer slots in
$[m-D,m-\tau D]$. Let $\mathcal B$ contain $\mathcal J$
and be a set of $o(m/\ln m)$ slots in $[m-D,m+CD]$.
Give these slots caps $2^{b_j}$, with
$$
 0\le b_j\le CD,\qquad
 4\sum_{j\in\mathcal B} b_j\le(.8/3-\delta)m,\qquad
 b_j\ge m-j+\nu D\quad(j\in\mathcal J).                     \tag{3}
$$
Use the record rule of §1 with these caps and sets.
For nonempty $S\subseteq\mathcal J$, let $A\subseteq S$
be the random set of **active** slots, meaning those with
at least one hidden hit among their four addresses. Put
$$
                p_D=\prod_{q\in\mathcal Q}(1-1/q)^4
                           =(2\lambda/\tau)^4+o(1).
$$

**Packet theorem.** There are constants $c,\xi>0$ depending
only on the fixed parameters with the following properties.

1. The joint law of $(\mathcal R_S,A)$ is within
   $O(2^{-cE})$ in total variation of the actual record
   marginal times independent activity indicators of
   parameter $1-p_D$. Given $\mathcal R_S,A$, take arbitrary
   rotations $\theta_j$ and nonzero integers $l_j$ of magnitude
   at most $2^{\xi D}$ determined by these data. For
   $k=\lfloor cD\rfloor$,
   $$
      \mathbb E\left\|\mathcal L\left(
          ([l_j T_j+\theta_j]_k)_{j\in A}\mid\mathcal R_S,A
                         \right)
                 -\mathcal U_k^{\otimes |A|}\right\|_{\rm TV}
                         \ll 2^{-cE}.                         \tag{4}
   $$
   One may use $Q_j$ instead at any slot and include any
   reference contribution.
2. For the same choices of multipliers on **all** of $S$ let
   $Z=\theta+\sum_{j\in S} l_j T_j$ where $\theta$ is
   determined by $\mathcal R_S,A$. Then
   $$
       \boxed{H_{\mathcal R_S}(Z)
                         =p_D^{|S|}+O(2^{-cE}).}              \tag{5}
   $$
   The expected conditional total variation of $[Z]_k$
   given $\mathcal R_S$ from $\mathcal U_k$ is at most
   $p_D^{|S|}+O(2^{-cE})$. Both estimates remain valid
   if one also conditions on the indicators, using the
   expectation over the indicators as well.
3. An additional turn known from the disclosed data to
   $O(2^{-aE})$ in mean absolute circular error, for fixed
   $a>0$, may be inserted in (5) and its word bound, with
   $k=\lfloor cE\rfloor$ and $c$ reduced as needed.
   Accuracy $O(2^{-aD})$ allows $k=\lfloor cD\rfloor$.
   This permits true unhidden terms and omissions whenever
   their records give the indicated precision, as specified
   in §6. It does not supply their exact values as data.

All these statements also hold with the smaller word lengths
obtained by dropping final bits. Under the preceding hypotheses
$|\mathcal J|=O(E)$, since $|\mathcal J|\le D+1$ and
$4|\mathcal J|\tau D\le(.8/3-\delta)m$.

## 3. A comparison for growing records

We extend [the comparison in Neighbors §3](paired-intact-neighbors.md#3-a-comparison-of-residue-records)
to the number of hit classes needed here, and keep its error
quantitative. The model samples independent uniform residues
at all primes outside the stride. At any one prime its record
consists of the hit class, if any, and otherwise a miss.
Coincident classes are merged, so this is equivalent to the
full incidence pattern. Primes dividing $2h$ have deterministic
incidences throughout.

Let $a_p$ count the distinct hit classes at a prime $p\nmid2h$
under all caps in $\mathcal B$. Ignore primes with $a_p=0$.
Since $p>P$ and $a_p\le4|\mathcal B|$,
$$
  \max_p a_p/p=o(1),\qquad \sum_p a_p/p
          \ll |\mathcal B|\ln m=o(m).
$$
Write $U=\log_X b$ for the actual product $b$ of hit primes
and $U'=\log_X b'$ for a model copy sampled independently
of the actual row.
Take $\beta=.8-\delta$ and $D_*=X^\beta$.
For the total variation of the full records we have
$$
  \|\mathcal L_{\rm act}-\mathcal L_{\rm mod}\|_{\rm TV}
           \le \Pr(U+2U'>\beta)+X^{-\delta+o(1)}.            \tag{6}
$$

We recall the upper sieve in Neighbors §3 to specify where
the growing class counts matter. For a prescribed record with
$b\le D_*$ take $W=(D_*/b)^{1/2}$ and use squarefree indices
on the remaining primes. The majorant requires the specified
positive classes at $b$ and multiplies their indicator by
the square of the sum of $\lambda_d$ over $d\le W$ made
of additional hit primes. With $f(p)=a_p/p$,
$g(p)=f(p)/(1-f(p))$ extended by multiplication and
$G_W=\sum_{d\le W}g(d)$, the coefficients are given by
$$
 \sum_{d\le W,\ q\mid d}\lambda_d f(d)
                  =\mu(q)g(q)/G_W\qquad(q\le W).
$$
As proved there by inversion and expanding the square,
$\lambda_1=1$, $|\lambda_d|\le1$ and the model expectation
of this majorant is $1/(bG_W)$. These identities require
only $0<f(p)<1$. Multiplication by $\Pr(b'\le W)$ makes the
model expectation at most the exact record mass
$b^{-1}\prod_{p\nmid b}(1-f(p))$, since
$G_W\prod_{p\nmid b}(1-f(p))$ is the probability that
the remaining model hits alone have product at most $W$.

For growing class counts we bound the rounding errors
in aggregate. Write
$a(d)=\prod_{p\mid d}a_p$ on all squarefree indices
of the prime set. For each $b$ there are at most $a(b)$
positive class choices and each pair $d,l$ costs at most
$a(d)a(l)/N$ in rounding. The bounds
$$
 \sum_{d\le W} a(d)\le W\prod_p(1+a_p/p)=W X^{o(1)},
        \qquad \sum_b a(b)/b=X^{o(1)}
$$
give total error $\le (D_*/N)X^{o(1)}$ over all records.
The weight is zero for $b>D_*$. Thus on every record event
the weighted actual probability is at most its model probability
plus this error. Dropping the weight costs at most
$\Pr(U+2U'>\beta)$, proving (6).

For the tail put $v=CD/\log_2 X=o(1)$. The model has
$$
  \mathbb E U'=\sum_p \frac{a_p}p\log_X p
      \le \frac{4\sum_j b_j}{\log_2 X}
               +O(|\mathcal B|/\ln X)\le .8/3-\delta+o(1)
$$
by $\sum_{p\le x}(\ln p)/p=\ln x+O(1)$ for $x\ge2$.
For $t_*=c_*/v$ with $c_*>0$ sufficiently small, independence
and $0\le\log_X p\le v$ give
$$
 \ln\mathbb E\exp(sU')\le s(1+O(c_*))\mathbb E U',
                        \qquad 0\le s\le2t_* .
$$
For the actual product put $U_0=\min(U,\beta-v)$.
Expand $\exp(t_*U)$ in divisors $l\mid b$ with coefficients
$\prod_{p\mid l}(\exp(t_*\log_Xp)-1)$. Keeping $l\le D_*$
majorizes $\exp(t_*U_0)$. Indeed if $U>\beta-v$, take
successive hit primes to the first crossing of that threshold.
Their product is at most $D_*$ and all subproducts are retained.
The actual probability of each divisor is within relative
error $O(D_*/N)$ of its model probability by CRT. Thus
$\mathbb E\exp(t_* U_0)\le(1+O(D_*/N))\mathbb E\exp(t_* U')$.
On the tail event $U_0+2U'\ge\beta-v$. Exponential Markov
and the strict slack $\beta-3\mathbb E U'\ge 2\delta-o(1)$
give
$$
         \Pr(U+2U'>\beta)\ll 2^{-\Omega(m/D)}.               \tag{7}
$$

## 4. Independence inside the band and the actual turns

All the addresses of $\mathcal B$ are distinct. A collision
on one side of the gap would require a nonzero slot difference
of magnitude at least $h$, unless the two indices coincide.
Across sides it would imply $p_*\mid G+d$ for $|d|\le3m$.
All differences are constant as $r$ varies. Their nonzero
product in absolute value has logarithm $O(m^3)$ by the
number of pairs and the $O(X)$ sizes. This bound also
allows a factor $2h$. Thus the excluded band primes have
reciprocal sum
$$
                 O(m^3 2^{-\lambda D})=2^{-\Omega_\lambda(D)}.
$$
Mertens' product formula now gives the estimate for $p_D$.

At a prime $q\in\mathcal Q$ every address with cap reaching
$q$ has its own hit class. In the independent residue model
the distribution is categorical, with probability $1/q$ at
each such address and the remaining probability at no hit.
Replace it by **independent Bernoulli hits** of probability
$1/q$ at these addresses, including the disclosed ones.
At one prime the sum of the changes in the singleton
probabilities and the probability of multiple successes
are $O(|\mathcal B|^2/q^2)$. The resulting total variation
cost over the band is
$$
               O\left(m^2\sum_{q>2^{\lambda D}}q^{-2}\right)
                            =2^{-\Omega_\lambda(D)}.
$$
Call this the decoupled model. Together with (6) and (7)
this gives a coupling of the actual and decoupled full
records in which they agree except with probability
$O(2^{-c_1 E})$ for some $c_1>0$.

In the decoupled model the hidden hits are independent of
the disclosed data and of each other. Each hidden slot
reaches the full band at all four addresses. Its probability
of inactivity is exactly $p_D$. Conditioning further on $A$
leaves the hidden data independent across slots. This proves
the assertion on the activity indicators after transfer,
since replacing the model record marginal by the actual one
costs at most the original distance again.

For $j\in\mathcal B$ let $z_{uvj}$ be the address at $r=N$
and define a function of the full record by
$$
 R_{uvj}=\prod_{\substack{p\mid y_{uvj}\\p\le2^{b_j}\ {\rm or}\ p\mid2h}}
                      (1-1/p),\qquad
 T_j^*=2^{-j}\sum_{u,v}(-1)^{u+v}z_{uvj}R_{uvj}.
$$
The stride factors are always known. In the model each
divisibility means the corresponding hit. On actual rows
the expected sum of reciprocals of the neglected factors
at any one address is bounded by
$$
 \sum_{2^{b_j}<p\le 4X}\frac1p\left(\frac1p+\frac1N\right)
                         \ll 2^{-b_j}+m/N,
$$
since each neglected prime has invertible stride. Also
$|y_{uvj}-z_{uvj}|\ll Nh$ and $Nh/X\le X^{-.055}$
for sufficiently large $X$ by the prime number theorem.
As $z_{uvj}\asymp X$, telescoping the product gives
$$
 \mathbb E|T_j-T_j^*|
     \ll 2^{m-j}\left(2^{-b_j}+m/N+Nh/X\right).              \tag{8}
$$
In particular, for $0<\xi\le\min(.01,\nu/4)$,
$$
        2^{\xi D}\sum_{j\in\mathcal J}\mathbb E|T_j-T_j^*|
                                    \ll 2^{-\Omega_\nu(D)}.
$$
These estimates require no uniform bound on the number of
prime factors of a row with prescribed hits.

## 5. From one hidden hit to joint words

Work in the decoupled model at a slot $j\in S$ conditional
on the disclosed data. Let $K_j$ count hidden hits there.
Uniformly for integers $1\le |l|\le 2^{2\xi D}$,
$$
        \left|\mathbb E\left[\mathbf1_{K_j>0}e(lT_j^*)\right]\right|
                                     \ll 2^{-\Omega(D)}.     \tag{9}
$$
To prove this, distribute the indicator as $1/K_j$ over
the hits. Remove the chosen hit and sum over configurations
after its removal. The probability ratio for adding a hit
at one address is $1/(q-1)$. The expectation inside (9)
therefore equals
$$
 \mathbb E\left[\frac{e(l T_j^*)}{K_j+1}
        \sum_{u,v}\ \sum_{\substack{q\in\mathcal Q\\
                         q\ {\rm unhit\ at}\ (u,v,j)}}
                            \frac{e(W_{uv}/q)}{q-1}\right],
 \qquad
 W_{uv}=-(-1)^{u+v}l2^{-j}z_{uvj}R_{uvj}.
$$
Here $K_j,T_j^*,R_{uvj}$ are computed on the configuration
after removal. In each prime sum the numerator $W_{uv}$
is fixed. Completing the four sums to the entire band costs
$O(2^{-\lambda D})$ for the $K_j$ missing hits after division
by $K_j+1$, plus $2^{-\Omega_\lambda(D)}$ for excluded primes.

We use the [reciprocal prime sum, Lemma 1](carry-density.md#2-an-exponential-sum-over-primes).
For any fixed $0<\eta<B_0$ there is $\sigma>0$ such that
$$
  \sum_{q\in I,\ q\ {\rm prime}} e(W/q)\ll_{\eta,B_0}U^{1-\sigma}
   \quad\text{for intervals } I\subseteq[U,2U],
   \qquad U^\eta\le |W|/U\le U^{B_0}.
$$
Every $R_{uvj}$ here lies between a fixed multiple of $1/D$
and one by Mertens' bound, since the cap is at most $2^{CD}$
and all stride primes are below $2^{\lambda D}$. Thus
$|W_{uv}|\gg 2^{\tau D}/D$ and $|W_{uv}|\ll 2^{(1+2\xi)D}$.
On every dyadic piece of the band,
$$
                   U^{1/2}\le |W_{uv}|/U\le U^{4/\lambda}
$$
for large scales. Partial summation with $1/(q-1)$ saves
$O(U^{-\sigma})$ on each piece, proving (9) after summation
over the $O(D)$ pieces.

Divide (9) by $1-p_D$, bounded away from zero. Given
$\mathcal R_S,A$ in the model, the active angles $l_j T_j^*$
have all Fourier coefficients at nonzero frequencies through
$2^{\xi D}$ of size $O(2^{-\Omega(D)})$. The estimate is
uniform even when $l_j$ depends on these data. The
one-dimensional Erdős–Turán inequality bounds the discrepancy
on intervals by a constant times
$$
             H^{-1}+\sum_{a=1}^H
              |\mathbb E[e(a l_j T_j^*)\mid\mathcal R_S,A]|/a,
                       \qquad H=\lfloor2^{\xi D}\rfloor .
$$
This is $O(2^{-\Omega(D)})$. By the quantile coupling on
$[0,1)$, an angle of interval discrepancy $\Delta$ can be
coupled to a uniform angle at distance at most $\Delta$.
Indeed its distribution function differs from the identity
by at most $\Delta$, so the same holds for the generalized
inverse.

Consequently there is one coupling with model angles $X_j$
for $j\in S$ having the following properties.

* Given the model $\mathcal R_S,A$, the $X_j$ for $j\in A$
  are independent Haar angles. For $j\notin A$ in $S$ we
  take $X_j=l_j T_j^*$ modulo one, determined by the
  model data since all the hidden hits there are absent.
* Except on an event of probability $O(2^{-c_2 E})$ the
  disclosed records and activity sets agree and
  $$
              \max_{j\in S}\|l_j T_j-X_j\|\le 2^{-c_2D}      \tag{10}
  $$
  for some $c_2>0$, where $\|\cdot\|$ is circular distance
  from zero.

In fact the quantile couplings can be made independently
at the active slots by their conditional independence.
Join this coupling to the record coupling in §4 and apply
Markov's inequality to (8) summed over selected slots.
Data-dependent choices may be extended arbitrarily within
their allowed ranges on records of zero actual probability.

After the rotations in (4), the probability that any active
model angle is within $2^{-c_2D}$ of a word boundary is
at most $2|S|2^{k-c_2D}$. This proves (4) for small $c$.
Here the expected conditional distance is the joint distance
from the law with the same conditioning marginal and the
specified uniform words. Replacing the model conditioning
marginal costs at most one extra coupling error.

For (5), on every nonempty active configuration the model sum
$\theta+\sum_{j\in S}X_j$ is Haar. On the empty configuration
it is a deterministic rotation given the disclosed record.
The conditional modulus in the model is therefore exactly
$p_D^{|S|}$, also after averaging over the activity indicators
if supplied. For transfer use
$$
 H_{\mathcal D}(Z)=\sup_{|f|\le1}
                  |\mathbb E[f(\mathcal D)e(Z)]|,
$$
where $f$ ranges over functions of the indicated data.
By (10), every such test changes by $O(2^{-\Omega(E)})$.
The word claim follows by the same boundary argument for
the sum on nonempty configurations, charging the entire
probability $p_D^{|S|}$ otherwise. Inserting any extra turn
of the stated accuracy costs its mean error times $2\pi$
in the modulus. For words, first replace the extra turn
by its predictor outside an event of probability
$O(2^{-aE/2})$ with error at most $2^{-aE/2}$ by Markov.
Enlarge the boundary neighborhoods accordingly and reduce $c$.
The same argument with $D$ in place of $E$ gives the higher
precision assertion. This completes the packet theorem.

## 6. Suffixes, farther packets and the true omissions

For the suffix in §1 we have
$$
             4\sum_{j\in\mathcal B} b_j
                      =(2+O(\epsilon))D^2+O(D).
$$
Since $2\gamma^2<.8/3$, choose $\epsilon$ small enough to
satisfy (3) with fixed slack, $\nu=\epsilon$ and $C=2$.
Here $E=D$. On the record $\mathcal R_S$ every $T_j^*$
for $j\in\mathcal B\setminus S$ is disclosed. The sum of
the errors in (8) over the whole of $\mathcal B$ is
$O(D2^{-\epsilon D}+X^{-.055+o(1)})$. Beyond the final slot
of $\mathcal B$ the sum of absolute values of the remaining
turns is $O(2^{-\epsilon D})$ by $V(y),\varphi(y)\le y$.
This covers both true omissions, since
$$
             U_i=-\sum_{j>L} Q_j+\sum_{j>m} Q_{ij}^{\rm ref}
$$
and $S\subseteq[1,L]$. Thus in (5) we may add any signed
combination of the unhidden late slots, the references and
the two omissions. Integer coefficients up to $2^{\xi D}$
in magnitude depending on the disclosed data are allowed,
reducing $\xi$ if necessary.

Use $S=\mathcal J$ for the entire suffix, retaining the
unhidden terms through the desired endpoint. The probability
$p_D^{|\mathcal J|}$ is exponentially small in $D$, as is
$p_D^{|S|}$ for any prescribed $|S|\ge c_0D$. This proves
(2), including its assertion for signed sums.

Here are several other forms of the packet theorem.

* **Uniform cap.** Fix $0<\lambda_0<1/2$ and take
  $20\lambda_0^{-1}\log_2m\le D_0\le\sqrt m/200$. Use all
  slots $[m-2D_0,m+2D_0]$ through $2^{4D_0}$, and select
  any nonempty subset of $[m-2D_0,m-D_0]$. The hidden band
  runs from $2^{\lambda_0D_0}$ to $2^{D_0/2}$ with the same
  exceptions. These are the parameters $D=2D_0$, $\tau=1/2$,
  $\lambda=\lambda_0/2$, $C=2$ and $\nu=1$. The cost in (3)
  is $64D_0^2+O(D_0)$. Thus (4) and (5) apply with
  $p_D=(2\lambda_0)^4+o(1)$, exponential error in $D_0$
  and multipliers through $2^{.01D_0}$. The unhidden terms
  and omissions are allowed as above by (8) and the tail
  beyond $m+2D_0$.
* **Shorter packets farther inside.** Let $D/\ln m\to\infty$
  and $D=o(m)$. One may select any slots with
  $\tau D\le m-j\le D$ satisfying
  $$
            4\sum_{j\ {\rm selected}}(m-j)
                                 \le(.8/3-\delta)m .
  $$
  Take $b_j=m-j+\nu D$ at these slots. Choosing $\nu$ small
  in terms of $\delta,\tau$ costs at most half the slack.
  Further prescribed slots and their incidences can be
  included subject to (3) with a reduced positive margin.
  The error in (5) is $O(2^{-\Omega(\min(D,m/D))})$.
* **Including the omissions farther inside.** With any fixed
  slack remaining in the preceding case, include slots
  $L+1$ through $m+\lceil aE\rceil+\lceil5\log_2m\rceil$
  and give them caps with
  $$
                      b_j=(m-j)_++aE+8\log_2m
  $$
  or keep a higher existing cap. This includes all hits
  through $m^6$ at the first $\lceil5\log_2m\rceil$ omitted
  slots of each comparison. The additional cost in (3)
  is $O((aE+\ln m)^2)$, which fits for small fixed $a>0$
  since $E\le\sqrt m$. The cap exponents are $O(D)$ and the
  total number of slots is still $o(m/\ln m)$. By (8) and
  the geometric tail, the actual omitted turns are then
  known in mean absolute error $O(2^{-aE})$. In particular
  the rate in (5) persists with either or both omissions
  added, decreasing its exponent as needed.

For example, at any $D_0/\ln m\to\infty$, $D_0=o(m)$,
one can select up to $\lfloor10^{-5}m/D_0\rfloor$ slots of
$[m-2D_0,m-D_0]$ and as many extra slots of
$[m-2D_0,m+2D_0]$, with cap $2^{4D_0}$ throughout these
slots and the uniform-cap band. Their combined cost is at
most $.00032m$ before including the omissions. Thus packets
of length comparable to $m/D_0$ are allowed when
$D_0\gg\sqrt m$.

For a fixed number of selected slots with $D/\ln m\to\infty$,
one can dispense with activity conditioning for a limiting
statement. Use a common smaller record, hiding at those slots
all incidences in $(2^{d(m)},2^{\tau D/2}]$ for any prescribed
$0\le d(m)=o(D)$. It is a function of every $\mathcal R_S$
with fixed $\lambda>0$ for sufficiently large scales.
Given this smaller record, the joint words at all selected
slots converge to independent uniform words in expected
conditional total variation for any fixed word length.
Indeed (4) applies on full activity and the probability of any
inactive slot has upper limit at most $|S|(2\lambda/\tau)^4$.
Send $\lambda$ to zero after the scale limit. This allows
rotations depending on the smaller record, and a sufficiently
slowly growing word length by diagonalization.

## 7. Two masks at the same start

Use the suffix parameters of §1, or the general packet of
§2 with the omissions known from $\mathcal R$ to mean
circular error $O(2^{-aE})$ as in §6. Every selected slot
is common to the two lengths since $\tau D\ge40\log_2m$.
On the common record $\mathcal R=\mathcal R_{\mathcal J}$
write
$$
      h_B=\max_{i=0,1}\max\{H_{\mathcal R}(A_i^B),
                       H_{\mathcal R}(Y_i^B)\},
                        \qquad B\subseteq\mathcal J .
$$
These quantities bound the ordinary first-harmonic moduli,
by the triangle inequality. For $\lambda=.005\tau$ and
all sufficiently large scales,
$$
 \boxed{h_B\ge .832\quad\Longrightarrow\quad
               h_{B'}<.4193\qquad(B'\ne B).}                 \tag{11}
$$
In particular the same conclusion holds for every nonempty
deletion if the original unmodified modulus reaches $.832$.
The bound does not identify which mask, if any, is exceptional.

To prove this, take maximizing turns and rotate the two
conditional means separately to be nonnegative real.
Their difference in turns is a signed sum of $T_j$ over
$S=B\triangle B'$ up to a rotation known on the common
record to error $O(2^{-aE})$ in mean. Indeed the references
and the affine parts are deterministic, and the two lengths
differ only by the true omissions. The larger record
$\mathcal R_S$ may be used for this pair. By (10) the sum
after rotation is coupled on nonempty model activity to
a uniform angle, with exponentially small mean circular
error in $E$ including any coupling failures. Therefore for
any fixed $0<w<1$,
$$
 \begin{aligned}
       h_B+w h_{B'}&\le (1-p_D^{|S|})I(w)
                  +p_D^{|S|}(1+w)+O(2^{-cE}),\\
       I(w)&=\int_0^1 |1+w e(x)|\,dx .
 \end{aligned}                                                \tag{12}
$$
Indeed take the modulus of the sum of the two rotated units
with weights $1,w$ before averaging. The integrand is Lipschitz
and bounded by $1+w$.

At $w=.76$ we have $I(w)<1.150609$ by expanding the two
square roots and integrating the constant coefficient,
$$
                 I(w)=\sum_{j\ge0}\binom{1/2}{j}^2 w^{2j}.
$$
Sum through $j=99$ and bound the tail by its first term
divided by $1-w^2$. Since $p_D\to10^{-8}$, the bound in
(12) is strictly below $.832+.76\cdot .4193=1.150668$.
This proves (11). For $\lambda=\tau/4$ one can use $.4695$
in place of $.4193$ by $p_D<.063$ and $I(.78)<1.159070$.

A fixed threshold has a simple count on the smaller record
at the end of §6, now hiding the enlarged band on all of
$\mathcal J$ and assuming $D/\ln m\to\infty$. For fixed
$0<h_*\le1$ at most $\lfloor h_*^{-2}\rfloor$ masks can
have $h_B\ge h_*$ on this record at large scales. For any
fixed number $b$ of distinct masks take their maximizing
rotated units. The Gram matrix has diagonal entries one and
off-diagonal entries of modulus at most $p_D+O(2^{-cE})$
by (5) applied to the differences, for each fixed $\lambda$.
The common smaller record is contained in each required
$\mathcal R_S$. Letting $\lambda$ decrease after the scale
limit shows that the Gram operator norm is at most $1+o(1)$.
Testing the units against the constant one bounds the sum
of the $b$ squared moduli by $1+o(1)$. Take
$b=\lfloor h_*^{-2}\rfloor+1$.

## 8. Exponentially small thresholds on the whole mask family

Return to the common record $\mathcal R$ of §7. Put
$K=|\mathcal J|$ and assume $K\asymp E$, as for the suffix
in §1. For each fixed $\eta>0$ choose $\lambda>0$ sufficiently
small. For some $c_0>0$, uniformly at every start,
$$
       \boxed{\#\{B\subseteq\mathcal J:h_B>2^{-c_0 K}\}
                                      \le 2^{\eta K}.}         \tag{13}
$$
A single coupling for all masks gives this estimate without
summing the transfer error over mask pairs.

In (10) use $S=\mathcal J$ and $l_j=1$. Let $\mathcal F$
consist of the model record and activity set, and write
$u_j=e(X_j)$. There is an event $F$ of probability
$1-O(2^{-cE})$ on which the actual and model records agree
and
$$
                e(T_j)=u_j(1+\delta_j),\qquad
                          |\delta_j|\le C_1 2^{-cD}.
$$
Set $\delta_j=0$ off $F$. No independence of the intact
turn from these variables is required.

Put $Z=e(A_0^\varnothing)$. From (1) and the omission
approximation, each $h_B$ differs by $O(2^{-aE})$ from
$$
       \mathbb E\left|\mathbb E\left[
                   Z\prod_{j\in B}e(T_j)\mid\mathcal R\right]\right|.
$$
Indeed deleting $Q_j$ contributes $T_j$ plus a deterministic
reference and affine rotation. Test this expression against
a maximizing function of the actual record. On $F$ the same
function of the model record agrees with it. Thus, decreasing
$c$ if necessary,
$$
 \begin{aligned}
 h_B&\le C_2 2^{-cE}+\mathbb E H_B,\\
 H_B&=\left|\mathbb E\left[\mathbf1_F Z
         \prod_{j\in B}u_j(1+\delta_j)\mid\mathcal F\right]\right|.
 \end{aligned}
$$
Given $\mathcal F$, the products $\prod_{j\in B}u_j$ on
distinct active subsets are orthonormal by independence
of the Haar angles. Adding the inactive slots gives fixed
rotations and multiplicities at most $2^{K-|A|}$.
Expand the perturbations over $J\subseteq B$. For each $J$
the weight $\mathbf1_F Z\prod_{j\in J}\delta_j$ is common
to all $B\supseteq J$ and bounded by $(C_1 2^{-cD})^{|J|}$.
Apply conditional Bessel to that weight against the conjugate
products. Then the triangle inequality in the Euclidean norm
over all masks gives
$$
 \left(\sum_B H_B^2\right)^{1/2}
     \le 2^{(K-|A|)/2}\sum_{J\subseteq\mathcal J}
             (C_1 2^{-cD})^{|J|}
     =2^{(K-|A|)/2}(1+C_1 2^{-cD})^K .
$$
By Jensen and the independent model indicators,
$$
          \sum_B(h_B-C_2 2^{-cE})_+^2
                 \le (1+o(1))\,\mathbb E 2^{K-|A|}
                 =(1+o(1))(1+p_D)^K .
$$
Choose $\lambda$ so that $\log_2(1+(2\lambda/\tau)^4)<\eta/3$.
Take $c_0<\eta/4$ small enough that $c_0K\le cE/2$.
The last bound proves (13).
