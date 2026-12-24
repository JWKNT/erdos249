# Many prime multipliers on the same exterior progression

The [one-sided exterior prediction](chen-exterior-drop.md) can
be made simultaneously in **every odd class of the multiplier
minus one divided by two**, on one fixed progression at all the
odd primes of the construction. This gives a test comparing
two exterior sums without using the target half-totient, even
to choose the second multiplier. There is a prescribed nonzero
midpoint for the difference.

We also give a way to share exterior windows among many targets.
It reduces the number of distinct indices queried. The predictions
in such a group are highly dependent. Section 5 describes the
additional arithmetic information and its cost.

## 1. The family and a comparison independent of the target

All logarithms in this note are base two. Let $H$ be a sufficiently
large integer. Put
$$
 X=2^{\lfloor H/16\rfloor},\qquad h=\lfloor c\sqrt H\rfloor,
 \qquad t=3h,\qquad
 Q=\text{odd part of }\lfloor\sqrt{\log H}\rfloor!
$$
for a small absolute $c>0$. Let $m$ be a multiple of six with
$$
  \log m\le H^{2/3},\quad P^+(m)\le 2H,\quad
  v_2(m)\le 3\log H,\quad e=v_2(\varphi(m))\le h/3 .          \tag{1}
$$
Here $P^+$ denotes the greatest prime factor. For the original
single target take $m=6H$, which satisfies (1) for large $H$
with $e\le\log(6H)$.

There are an odd squarefree modulus $R_*$ and one reduced class
modulo $R_*$ with the following property. For **every**
$0\le u<2^{h-1}$ choose a prime
$$
        X<w_u\le2X,\qquad w_u\equiv3+4u\pmod{2^{h+1}}
$$
in that class. In each case there are
$\gg X/(2^h R_*\log X)$ choices giving all the conclusions
below. The choices are independent between classes.
Use the notation
$$
 \begin{gathered}
  N=mw_u,\quad a_i=\varphi(i)/2,\quad
  A_i=a_{9N+i}-a_{8N+i},\quad
  C_i=P_{9N+i-1}-P_{8N+i-1},\\
  P_2=0,\quad P_i=2P_{i-1}+a_i,\qquad
  T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}.
 \end{gathered}
$$
The entering and following levels satisfy
$$
 \begin{aligned}
  h&\le v_2(C_0)< 2.8h,\\
  2^{4h}&\mid A_i\qquad(1\le i\le3h),\\
  A_0&=a_N=\varphi(m)(w_u-1)/2,\\
  1+v_2(C_{i+1})&=1+e+i\qquad(0\le i\le3h).
 \end{aligned}                                                    \tag{2}
$$
Thus all rows have the same landing level. There is a visible
strict drop followed by a rise past the entering level plus two.
The [two physical positions](chen-exterior.md#3-the-inputs-and-odd-pairing)
have unit signs and odd pairing on each row.

For this choice of $w_u$ form
$$
 D=\lceil\log(128QN)\rceil-t,\qquad
 E(u)=\frac Q{2^t}\sum_{i=0}^{D-1}2^{-1-i} A_{t+1+i},
 \qquad J(u)=\operatorname{nint}(E(u)),
$$
where nearest integer ties are resolved downwards. If
$S=\sum_{i\ge1}2^{-i}\varphi(i)$ is rational then eventually
for **every** such row
$$
 |E(u)-J(u)|<1/12,\qquad
 J(u)\equiv -Q\varphi(m)(1+2u)\pmod{2^h}.                      \tag{3}
$$
In particular, among any complete list of rows, every residue
of valuation $e$ occurs exactly $2^e$ times. Equivalently,
dividing by $2^e$ and reducing modulo $2^{h-e}$ gives the
uniform distribution on odd classes. These assertions are
necessary conditions under rationality.

Here is an adaptive two-row test requiring **no evaluation of**
$\varphi(m)$, $e$ or any target. Start with $u=0$. Reject if
$|E(0)-J(0)|>1/12$ or $e'=v_2(J(0))\notin[0,h/3]$, taking
$v_2(0)=+\infty$. Otherwise take
$$
                  u'=2^{h-e'-2}.
$$
Require
$$
  \operatorname{dist}\left(E(u')-E(0),
                 2^{h-1}+2^h\mathbb Z\right)\le 1/6.           \tag{4}
$$
Indeed under rationality $e'=e$ and the congruence (3) gives
$J(u')-J(0)\equiv2^{h-1}\pmod{2^h}$. In particular
$|E(u')-E(0)|<2^{h-1}-1/6$ would suffice for rejection.
Any rejections at unbounded $H$ imply irrationality.
We do not prove they occur. This test uses a pair of windows
on each of two rows. If $m=6H$, no exact argument read by
either row is a multiple of $H$.

## 2. A common prescription at the odd primes

Choose an odd prime $i_0\in(h,1.5h)$, using the prime number
theorem. We allow $i_0\mid m$. Prescribe
$$
   2^{4h}\mid a_{bN+j}\quad
   (b=8,9,\ -4h\le j\le3h,\ j\ne0,\ (b,j)\ne(9,-i_0)).
$$
As in [the two-list construction](chen-exterior-drop.md#3-choosing-multipliers-by-congruences),
use distinct primes $l\equiv1\pmod{2^{4h+1}}$ of size
$2^{O(h)}$, one per condition, and make two disjoint lists.
They exist by [Linnik's theorem](https://arxiv.org/abs/0906.2749)
applied to distinct lifts modulo $2^{8h+2}$. Every $l$ exceeds
$1000H$ eventually, so is coprime to $m$ even though it need
not exceed $m$. Impose $bmw+j\equiv0\pmod l$.
The exceptional predecessor $F=9mw-i_0$ is a unit there,
since otherwise $9j+b i_0=0$, impossible as in the linked
construction.

Let $R_1,R_2$ be the two odd products. Apply the
[prime interval estimate used there](https://arxiv.org/pdf/2108.10878v2#page=1)
to modulus $2^{h+1}R_1R_2$ at endpoint $2X$ and length $X$.
Its logarithm is $O(h^2)$, so by choosing $c$ sufficiently
small the modulus is at most $X^\delta$ for any needed small
fixed $\delta$. In the notation of that argument the exponent
$32/37$ has fixed slack and the relative error on classes
with main term factor at least one is below $1/2$.
A possible exceptional primitive real conductor must contain
an odd prime for large $H$. Indeed real primitive conductors
supported on two divide eight, a fixed set.
Leave the list containing such an odd prime free, fixing
the other list with product $R_*$. In the absence of an
exceptional character fix the first list. For **each fixed**
dyadic class at least half the reduced extensions over the
free list have main term factor at least one, by varying
the free character component. Summing gives the claimed prime
lower bound before checking $F$. The chosen odd list does not
depend on $u$.

## 3. Visibility on every dyadic class

The [single predecessor estimate](chen-exterior-drop.md#4-just-one-untreated-predecessor)
needs a change since the step now contains $2^{h+1}$.
Write $g=(m,i_0)\in\{1,i_0\}$ and $F'=F/g$.
On parametrizing a single class by $w=a+2^{h+1}R_*v$,
the value $F'=Bv+C$ is odd and
$$
    (B,C)=1,\qquad v_2(B)\le h+1+3\log H .
$$
Indeed $(9m/g,i_0/g)=1$, the extra assigned primes avoid
$F$, and $g$ is odd. The parameter interval has length
$T\asymp X/(2^{h+1}R_*)\gg X^{1-\delta}$, and
$F'\le Z=20mX=X^{1+o(1)}$.

Set $s=\lfloor(\log H)^2\rfloor$. As in the linked estimate,
except on a proportion $O_A(H^{-A})$ of the integer parameters
for every fixed $A$, there are fewer than $s$ distinct prime
factors of $F'$ and none through $\sqrt Z$ is $1\bmod 2^s$.
Indeed if there are $s$ factors, the product of the least
$\lfloor s/2\rfloor$ is at most $\sqrt Z$. A given product
$d\le\sqrt Z$ occurs on a proportion at most $2/d$ using
$(B,C)=1$, so the bound follows from
$2(O(\ln\ln Z))^{\lfloor s/2\rfloor}/\lfloor s/2\rfloor!$.
The small prime exception costs $O(2^{-s}\log Z)$ even
summing over integers in that progression.

For the at most one prime factor $p>\sqrt Z$, exclude
$p\equiv1\pmod{2^b}$ only at $b=\lceil1.2h\rceil$.
Writing $F'=dp$ gives $d\le\sqrt Z$ odd and
$F'\equiv d\pmod{d2^b}$. In a soluble class $(d,B)=1$.
The cost in proportion summed over $d$ is at most
$$
         O(2^{v_2(B)-b}\log Z+\sqrt Z/T)=O_A(H^{-A}).
$$
This larger cutoff is essential to account for the prescribed
low bits of $w$. Thus $v_2(\varphi(F'))\le s^2+1.2h$.
Reinserting $g$ costs at most $\log i_0$ even if $i_0\mid F'$.
Consequently the exceptional predecessor has level
$$
        1+v_2(C_0)=i_0+v_2(a_F)<2.8h
$$
for large $H$, since all other terms in the low $4h$ bits
vanish. The lower bound $v_2(C_0)\ge h$ follows from
$i_0>h$. Each class separately loses a negligible number
of primes compared with its own lower bound. No union bound
over $2^{h-1}$ classes is needed.

The remaining parts of (2) follow from multiplicativity and
$C_{i+1}=2C_i+A_i$. Finally, as in
[the one-sided prediction](chen-exterior-drop.md#2-the-shorter-observation),
$$
 C_{t+1}\equiv2^t A_0\pmod{2^{t+h}},\qquad
 C_{t+1}+T_{9N+t+1}-T_{8N+t+1}
       =(2^{9N+t-1}-2^{8N+t-1})(S-3/4).
$$
Rationality gives (3) since $Q$ absorbs the fixed odd
denominator part and truncating costs at most
$Q(9N+t+D+2)2^{-D-t}<1/12$ eventually. This prediction uses
only the lower bound on the entering valuation, so it holds
also for primes chosen without screening $F$.

## 4. Sharing one-sided windows

For all targets $n\in[H,2H)$ at a dyadic $H$ we can share
$O(\sqrt H/\log H)$ one-sided pairs of windows. In addition
to the windows this uses **one auxiliary exact value per
target** in the version below.

Take $m_0$ to be the product over primes $p\le\sqrt{2H}$
of the greatest power of $p$ at most $2H$. Each target divides
$m_0$ times at most one larger prime $p\le2H$. For $z\ge3$,
$$
            \sum_{p\le z}v_2(p-1)\ll z/\log z
$$
over primes. Indeed sum the progression counts modulo $2^j$
using Brun–Titchmarsh through $2^j\le\sqrt z$ and count
integers trivially above. Hence
$v_2(\varphi(m_0))=O(\sqrt H/\log H)$, including the
$O(\log H)$ contribution from two. Partition the larger
primes greedily into groups of total weight $v_2(p-1)$
at most $h/4$. Each weight is $O(\log H)$, so every
completed group except possibly the last has weight
at least $h/5$. There are $O(\sqrt H/\log H)$ groups.
For each group take $m$ equal to $m_0$ times its product.
The weight bound gives (1), since each group contains at
most $h/4$ primes and $\log m=O(\sqrt H\log H)$.
Assign each target to one $m$ divisible by it.

One row $u=0$ per group suffices for prediction.
For each assigned $n$ write $m/n=ab$ where $a$ is supported
on primes dividing $n$ and $(b,n)=1$. This splitting uses
only repeated gcds with $n$. Obtain the multiplier
$\lambda=a\varphi(bw_0)$ from one exact query at $bw_0$.
Then $a_N=\lambda a_n$ since $N=nabw_0$, and
$v_2(\lambda)\le e+1$. Require
$$
     J(0)+Q\lambda b_n\equiv0\pmod{2^h},
              \qquad b_n\in[1,n/2]\cap\mathbb Z .
$$
At most one integer works since $2^{h-e-1}>2H$, and
rationality gives the correct one by (3). The auxiliary
index is coprime to $n$. The window indices have nonzero
offsets below $H$ from multiples of $n$, so none is a
multiple of $n$. All queried indices are at least $X$.
The $O(H)$ auxiliary indices and $O(H^{3/2}/\log H)$ window
indices per dyadic block give
$O((\log Y)^{3/2}/\log\log Y)$ distinct indices through $Y$.

## 5. Two-sided count and information used

With [two-sided observations](chen-exterior.md#1-the-two-sites)
one can instead group the larger primes by total log size
at most $H/16$. The prime number theorem gives $O(1)$
groups. Now $\log m\le H/16+o(H)$, and no bound on
$v_2(\varphi(m))$ is needed. Choose any prime $w\in(X,2X]$
and take $N=mw$. Use formula (2) there with
$r=\lceil\log(32QN)\rceil$ and length $r+\lceil4\log H\rceil$,
omitting the two centers. Its prediction replaces the omitted
term with $Q\lambda b_n/2^{r+1}$, using the auxiliary query
above with $w$ in place of $w_0$. The coefficient lies between
$1/(128n^2)$ and $1/(64n)$ since
$N/n^2\le\lambda\le N/n$. Indeed
$\lambda/(N/n)$ is at least $(1-1/w)$ times the product
of $1-1/p$ over primes through $2H$, which is
$\gg1/\ln H$ by Mertens and exceeds $1/n$ eventually.
The truncation error is $O(H^{-4})$.
Thus distance to the nearest integer at most $H^{-3}$ gives
at most one candidate, correct eventually under rationality.
The offsets are below $H$, so the same exclusion of multiples
holds. The total number of exact indices is now $O(\log Y)$
through $Y$, including the auxiliary queries.

These counts are for one prediction per target, or a bounded
number of rows per group. They exclude the optional search
for visible choices. For the predictions one may simply use
the first prime satisfying either list and the specified dyadic
class, without testing the exceptional predecessor. Finding
primes, computing products and taking gcds cost additional
arithmetic. The grouping uses a prime list through $2H$,
with $O(H)$ bits in total, and the individual multiplier
queries require $O(H)$ more indices per block. In particular
the prime list already enables direct factorization of every
target by trial division. Even the ratios of the multipliers
within one group determine all ratios of its target totients.
An auxiliary query for one target may be a multiple of another.
The improvement concerns the size of the index set, not a
way to conceal the targets jointly. The direct obstruction
(4) with $m=6H$ uses neither the grouping nor any multiplier
query.
