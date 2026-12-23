# Two positions at the first allowed midpoint

For $X=2^j$, $10\le j\le20$, take **every** integer depth
$X\le K\le1.05X$ and the single precision
$$
       m=1+\lceil\log_2(X\ln\ln X)\rceil .
$$
This is the first allowed bit in [the six-position criterion](../../frequent-midpoints.md).
Restrict both endpoints $K+p,K+n$ to $[2.4X,2.7X]$. Ask for
$$
        W_K(p)-W_K(n)\equiv 2^{m-1}\pmod{2^m}
$$
with $p$ prime $3\bmod4$ and $\varphi(n)/2$ even. This uses
the smallest possible nonzero balanced support and has odd pairing.

At the eight tested scales $8192\le X\le1048576$, all **104,452**
depths succeed. The largest minimum gap $|p-n|$ is 1,631.
At $X=4096$ one of 205 depths fails, and at $X=1024$ six of 52
fail. See the [complete table](first_bit.tsv). These finite
checks do not establish a bounded gap or unbounded successful
scales. Success even once per scale on an infinite subsequence
would imply irrationality by the rational bound in the criterion.

Run `python3 -B experiments/adjacent/first_bit.py` with Python 3.10+.
The [scanner](first_bit.py) lists unordered endpoint pairs with
the required midpoint before imposing current parity. Global
sign reversal preserves the midpoint. Bit masks test both
orientations at all depths. Sorting pairs by distance makes the
first gap giving complete coverage the maximum of the individual
minimum gaps. A dash means incomplete coverage. The first three
scales also have a direct check without the recurrence or masks.
