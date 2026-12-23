# Square-root height and error at the same prescribed bit

Put $a_n=\varphi(n)/2$, $s_n=\sum_{i\ge1}2^{-i}a_{n+i}$ and
$A_m(n)=\sum_{i=0}^{m-1}2^i a_{n-i}\bmod 2^m$.
Here the two positions are always **adjacent**.

**Theorem.** There are absolute constants $m_0,C,k$ such that
for every fixed $m\ge m_0$ and every sufficiently large $X$,
at least $\gg_m X/(\ln X)^k$ distinct $n\asymp X$ admit
$i=n-1$ or $n+1$ and positive coprime $A,B$, with $A$ odd
and $B$ even, satisfying
$$
 \begin{aligned}
 A A_m(n)-B A_m(i)&\equiv2^{m-1}\pmod{2^m},\\
 \max(A,B,\ |A s_n-Bs_i|)&\le e^{C m}\sqrt n .                 \tag{1}
 \end{aligned}
$$
For every $\eta>0$ the same bounds hold at at least $X^{1-\eta}$
centers for **each** $m_0\le m\le c_\eta\sqrt{\ln X}$.
In particular both height and error are $O_m(\sqrt n)$ at
fixed bits and at most $n^{1/2+o(1)}$ throughout the growing
range. There are $\gg n/\ln n$ legal depths with odd current
pairing for each pair: take $K\in[0.4n,0.42n]$ with $n-K$
prime $3\bmod4$. The other coefficient is even.

The constants in this construction can be very large. For low
bits including the first, [rough neighbors](rough-neighbors.md)
give a different tradeoff. The present theorem does not give
vanishing error divided by $2^m$.

## 1. The local mechanism

We seek consecutive integers
$$
                n=U p,\qquad n+1=V q                            \tag{2}
$$
with $p,q$ large primes, $U$ odd, $V$ even, both $\le e^{O(m)}$,
and $p,q$ larger than both multipliers. Require
$$
 \begin{aligned}
 v_2(p-1)=v_2(q-1)&=t,\qquad v_2(\varphi(U))=w,\qquad t+w=m,\\
 v_2(\varphi(V))&\le w+v_2(V)-1,\\
 2^m&\mid a_{n-h}\qquad(1\le h\le m).
 \end{aligned}                                                   \tag{3}
$$
Thus $A_m(n-1)=0$ and $A_m(n)=2^{m-1}$. Set
$a=a_n$, $b=a_{n+1}$, $G=\gcd(U\varphi(V),V\varphi(U))$ and
$$
             R=U\varphi(V)/G,\qquad P=V\varphi(U)/G.
$$
The first two lines of (3) ensure **$R$ odd and $P$ even**.
The key identity is
$$
  Pb-Ra=\frac{\varphi(U)\varphi(V)}{2G}(1+U-V)=:\Delta ,
                  \qquad |\Delta|\le e^{O(m)}.                 \tag{4}
$$
Indeed $2a=\varphi(U)(p-1)$ and $2b=\varphi(V)(q-1)$.
In particular $2^m\mid Pb$, and $v_2(\Delta)=m-1$.
This nonzero offset distinguishes (4) from the
[proportional construction](consecutive-growth.md#1-a-supply-of-consecutive-integers).

Put $x=s_n$. Closest spacing of the first $\lceil\sqrt n\rceil$
multiples of $x/a$ on the circle, starting at zero, gives after
reduction coprime $u,v$ with
$$
          1\le u<\sqrt n,\qquad |D|=|ux-va|\le a/\sqrt n.
$$
We have $v>0$ and $v\le e^{O(m)}\sqrt n$: the prime-power
formula gives $s_n,s_{n+1}\gg n^{3/4}$, while $x\ll n$ and
$a\gg n/U$. Use one of two representations.

| Condition | $i$ | $A$ | $B$ | $As_n-Bs_i$ |
|:--|:--|--:|--:|:--|
| $u+v$ odd | $n-1$ | $u+v$ | $2v$ | $D$ |
| $u,v$ odd | $n+1$ | $2Pv-Ru$ | $Pv$ | $-RD+v\Delta$ |

These follow from $2s_{n-1}=x+a$ and $s_{n+1}=2x-b$.
The forward first coefficient is positive since
$A x=Pv s_{n+1}+O(e^{O(m)}\sqrt n)>0$.
In either row $A$ is odd, $B$ even. The label on the second
position contributes zero in the first row by (3) and in the
second since $A_m(n+1)\equiv b$ and $2^m\mid Pb$. Dividing out
any gcd (necessarily odd) preserves the midpoint and can only
decrease height and error. This proves (1) from (2)–(3).

## 2. Offsets for all possible pairs of prime hits

Fix a sufficiently large **constant** tuple length $k$ for two
prime hits, as specified in Section 4. We first choose fixed
positive integers $d_1<\cdots<d_k$ with these properties.

* $d_i\equiv 2^i\bmod 2^{i+2}$ and $d_{i+1}>2d_i$.
* For each odd prime $\ell\le k$, $v_\ell(d_i)=k+1-i$.
* Every prime $\ell>k$ divides at most one positive difference
  $g_{ij}=d_j-d_i$ with $i<j$.

Choose the $d_i$ in order by CRT. At the next step avoid every
residue of a previous $d_i$ at each prime $>k$ dividing an old
difference. There are fewer than $k$ residues to avoid, and
two new differences cannot share a prime unless it divides an
old difference. Impose the first two conditions and take the
next representative large enough.

We will use a common shift $B_0$ and moduli $D_i$ with
$D_i\mid B_0+d_i$. At all odd primes $\ell$ dividing any of the
differences, fix the exact valuations of $B_0+d_i$ as follows.

* For $\ell\le k$ take $B_0=0\bmod\ell^{k+1}$.
* Otherwise $\ell$ belongs to a unique $g_{ij}$. If
  $h=v_\ell(g_{ij})$, take $B_0+d_i=\ell^{h+1}\bmod\ell^{h+2}$.
  Then $v_\ell(B_0+d_j)=h$ and all other valuations are zero.

Let $E_i$ be the odd product with these exact exponents at
index $i$. For $i<j$ the odd part of $g_{ij}$ divides both
$E_i,E_j$, and **each of its prime factors still divides**
$E_i$ after this division. Also $v_2(g_{ij})=i$. These two
asymmetric conditions are why either hit of any pair can be
handled in one construction.

Choose a fixed $w\ge 2+\max_i v_2(\varphi(E_i))$. Append to
$E_i$ exactly $w-1-v_2(\varphi(E_i))$ distinct new primes
$3\bmod4$, all larger than $k$ and all differences, using
disjoint lists. One new prime may be squared so that the result
$J_i$ is $3\bmod4$. Impose the exact exponents at the added
primes on $B_0+d_i$ by CRT. They divide none of the other
$B_0+d_j$. We have $v_2(\varphi(J_i))=w-1$.

## 3. The linear forms

Take $m\ge m_0$ with $t=m-w\ge2$. Enlarge $m_0$ as needed
below. Require $B_0\equiv0\bmod2^{k+t+1}$. Choose distinct
primes $r_i$ in $[2^{40m},2^{40m+1}]$ satisfying
$$
         J_i r_i(1+2^t)\equiv d_i/2^i\pmod{2^{t+1}}.            \tag{5}
$$
These classes are $3\bmod4$. Choose $m_0$ large enough that
the primes exceed all fixed moduli and differences. Existence
follows from [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
as in [the auxiliary prime estimate](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums).
Set
$$
             D_i=2^i J_i r_i,\qquad B_0+d_i=0\bmod r_i.
$$
At any pair $i<j$, both $D_i,D_j$ are multiples of $g=g_{ij}$.
The multipliers $U=D_i/g$, $V=D_j/g$ satisfy
$$
  U\text{ odd},\qquad v_2(V)=j-i,\qquad
  v_2(\varphi(U))=w,\qquad v_2(\varphi(V))\le w+j-i-1.
$$
Indeed no odd prime in $D_i$ is lost when dividing by $g$.
At $D_j$ some odd primes can disappear, which can only decrease
their contribution.

For every $i<j$ and $1\le h\le m$ choose a separate large
prime $\ell_{ijh}=1\bmod 2^{m+1}$, distinct from the $r_i$
and larger than all $|h g_{ij}+d_l-d_i|$.
Impose $B_0=h g_{ij}-d_i\bmod\ell_{ijh}$. Then $\ell_{ijh}$
divides no $B_0+d_l$: for $l<i$ use $d_i-d_l<g_{ij}$, and
for $l\ge i$ positivity suffices.

Let $F$ be a common multiple of all the CRT moduli, all $D_i$,
and $\prod_{\ell\le k,\ \ell\ {\rm prime}}\ell$, using their
least common multiple. Choose $0\le B_0<F$ in the prescribed
class. The forms
$$
             L_i(z)=\frac{F z+B_0+d_i}{D_i}
$$
are integral and primitive by the exact exponents above. At
$r_i$ the modulus $F$ has exponent one, so no exact condition
at that prime is needed. At primes $\le k$ all the forms are
units for every $z$. Larger primes forbid at most $k$ classes.
Thus the forms are admissible and are pairwise nonproportional.
By (5), $L_i(z)=1+2^t\bmod2^{t+1}$.

Whenever $p=L_i(z)$ and $q=L_j(z)$ are both prime, $i<j$,
put
$$
             n=(Fz+B_0+d_i)/g_{ij}.
$$
This gives exactly (2), and each $\ell_{ijh}\mid n-h$ gives
$2^m\mid a_{n-h}$. All the conditions in (3) follow.

## 4. Two prime hits

Take $x=\lfloor X/F\rfloor$ and $x\le z<2x$.
Then the centers $n$ are comparable to $X$ since the $g_{ij}$
are fixed. A given $n$ arises at most once per pair $i,j$.
For fixed $m$ choose all auxiliary primes fixed. Apply
[Maynard, Dense clusters of primes in subsets, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
with two prime hits and fixed $\epsilon=1/10$, using a subtuple
of its specified length if necessary. This gives $\gg_m X/(\ln X)^k$ choices of $z$ as needed.

For the uniform claim choose $k$ also large enough for
[Maynard's Theorem 3.1 and (6.2)–(6.12)](https://arxiv.org/pdf/1405.2593#page=8)
at $\theta=1/4$, coefficient bound $x^1$, density $\delta=1/2$,
and at least two prime hits. Both length requirements hold
for sufficiently large fixed $k$ by that proof. Take all
integers, all primes and exceptional modulus one in his notation.
Put
$$
  L=\ln X,\quad d=\lfloor c_\eta\sqrt L\rfloor,\quad
  0<\epsilon<\min(1/1000,\eta/2).
$$
Use the $r_i$ as before and take all $\ell_{ijh}$ in
$[2^{40d},2^{40d+1}]$. We describe a selection below.
There are $O_k(m)$ variable primes, so $\ln F=O_k(d^2)$
and $F\le X^\epsilon$ by reducing $c_\eta$. Thus all
coefficients are within the stated bound.

For a form $L_i(z)=az+b_0$ use
$Y=X/2^{40m}$. We have $ax\asymp Y=X^{1-o(1)}$ and its
values lie in $[c_*Y,4Y]$ with fixed $c_*>0$ common to all
the forms. Let $\pi(I;h,b)$ count primes in $I$ in a unit
class $b\bmod h$ and write $\pi(I)$ for the total in $I$.
For $A=1000k^2$ we will arrange
$$
 \sum_{l\le x^{1/4}}\max_{(b,al)=1}\ \sup_{I\subset[c_*Y,4Y]}
   \left|\varphi(a)\left(\pi(I;al,b)-\frac{\pi(I)}{\varphi(al)}
      \right)\right|\ll Y L^{-A},                              \tag{6}
$$
with $I$ running over intervals.

This suffices for Maynard's Hypothesis 1. The integer counts
follow by rounding. The prime count at $l=1$ is
$(1+o(1))ax/(\varphi(a)\ln Y)$ by (6), so the normalized
density is sufficient for $\delta=1/2$ since $\ln Y\asymp\ln x$
and $\ln x/\ln Y\ge1-\epsilon-o(1)$.
A reduced prime condition on a class
of $z\bmod l$ gives a unit class modulo $al$ on the image.
Replacing $\pi(I)/\varphi(al)$ by the count in the form
divided by $\varphi(al)/\varphi(a)$ costs an extra factor
$O(L)$ in (6) since $\sum_{l\le x^{1/4}}1/\varphi(l)\ll L$.
Thus the required relative saving $(\ln x)^{-100k^2}$ holds.
We get $\gg x/(\ln x)^k$ choices of $z$, enough for the uniform
claim.

## 5. Selecting the variable primes

Set $Q_0=X^{1/100}$, $B=4A+100$. For primitive $\chi$ put
$$
  M(\chi)=Y^{-1}\sup_{I\subset[c_*Y,4Y]}
                     \left|\sum_{p\in I,\ p\ \mathrm{prime}}\chi(p)\right|.
$$
By [Vaughan's maximal mean value bound, Akbary–Hambrook, Theorem 1.2](https://arxiv.org/pdf/1309.2730#page=2),
for $1\le T\le X^{1/3}$,
$$
 \sum_{f\le T}\sum_{\chi\bmod f}^* M(\chi)
   \ll L^4(1+Y^{-1/2}T^2+Y^{-1/3}T^{3/2}+Y^{-1/6}T).           \tag{7}
$$
Indeed apply partial summation after removing prime powers,
which costs $O(T^2Y^{-1/2}L^2)$. The right side through $Q_0$
is $O(L^4)$. Charge each such term to all prime divisors of
its conductor. The total charge is $O(L^5)$. Exclude primes
with charge greater than $L^{-B}$, at most $O(L^{B+5})$ primes.

Take all the $\ell_{ijh}$ outside this excluded set. Also take
the $r_i$ outside it if $2^{40m}>L^{4B}$. This is possible by
the same prime-power progression estimate as for (5): at scale
$2^{40s}$ with $s=m$ or $d$ we have $\gg 2^{39s}/s$ choices
before exclusions in any of the needed classes. When $2^{40m}$
is smaller, keep the $r_i$ without exclusions. Call the primes
chosen with exclusions the selected primes. The part of $F$
away from them is a power of two times an odd integer at most
$L^{O_k(B)}$, since only fixed factors and at most $k$ unselected
$r_i$ remain.

For (6) expand each class using characters. All sampled primes
exceed $al$, so induced characters agree there with their
primitive representatives. Each nonprincipal character has
coefficient magnitude $\varphi(a)/\varphi(al)\le1/\varphi(l)$
after normalization. For conductor $f>1$ put $v=f/(f,a)$.
Summing this weight over $l$ with $f\mid al$ gives
$O(L/\varphi(v))$, by summing over multiples of $v$.

* For $f>Q_0$ on a dyadic range $T<f\le2T$, the weight is
  $\ll L^2 X^\epsilon/T$ using $v\ge f/a$. Thus (7) gives
  a power saving after division by $Y$ in (6), since
  $Q_0/2\le T\le X^{1/4+\epsilon}$ and $\epsilon<1/1000$.
* For $f\le Q_0$ meeting a selected prime the normalized
  cost is $O_k(Ld L^{-B})$. For $v>L^B$ in this conductor
  range use $\varphi(v)\gg\sqrt v$ and (7), giving
  $O(L^{5-B/2})$.
* It remains to treat small $v$ without a selected prime in
  $f$. Remove all selected primes from $a$ to get $a_0$.
  For fixed $l$ and $v\mid l$, $v\le L^B$ with no selected
  factor, sum the characters of conductor $f$ satisfying
  $f/(f,a_0)=v$ **before** taking absolute values. The
  conductor cutoff is automatic since $a_0v=X^{o(1)}$.
  By Möbius inversion the sum of the twisted prime counts
  with their class phases, omitting the principal character,
  equals
  $$
   \sum_{h\mid v}\mu(v/h)\left(
        \varphi(a_0 h)\pi(I;a_0h,b)-\pi(I)\right).
  $$
  Indeed $f\mid a_0h$ is equivalent to $f/(f,a_0)\mid h$.
  Each parenthesis is $O_D(Y L^{-D})$ for every fixed $D$ by
  [Thorner–Zaman, Corollary 1.4](https://arxiv.org/pdf/2108.10878v2#page=3)
  and partial summation. The modulus has logarithm $O(\sqrt L)$,
  and every real primitive conductor dividing it is
  $\le L^{O_k(B)}$ since the two-part divides eight.
  [Siegel's bound](https://kskedlaya.org/ant/chapter-11.html)
  therefore gives $1-\beta\gg L^{-1/2}$ for a possible
  exceptional zero, with ineffective constants. Taking
  $D>A+2B+5$ absorbs the sums over $v,h$ and the weight
  $\sum_l 1/\varphi(l)$.

This proves (6), completing the construction.
