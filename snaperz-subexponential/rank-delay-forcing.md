# Distinct rows at both signs of a legal delay

The [legal shift test](rank-support-offset.md) requires many
different states on both sides of one site. We can demand
these differences **at every tick of a common interval, at
both signs of the same shift**. This applies even when only
one sign gives legal splices. The [single-mask counter](rank-mask-clock.md)
also leaves a second possibility, where a collision word
drifts relative to its own reflection. In that case the
prefixes at two reflected sets of dates must both be
injective.

Use the inverse packed trajectory with initial root and
without wrapping. Number sites from zero. At a receiving
site j write
\[
        P=P_j=\sum_{v<j}x_v,\quad R=P_{j+1},\qquad
        S=[x_j>0],\qquad U=[x_{j+1}>0].
\]
Exterior supports are zero. Strict prefixes and suffixes
exclude the site j itself.

## Physical shifts

Take the [cut or support test](rank-support-offset.md#the-legal-shifts-of-one-stretch)
with stretch \([0,2k)\), tested interval
\(J=[k/4,7k/4)\) and core \(I=[3k/8,13k/8)\).
The set D of accepted shifts, including zero, lies in
\([0,k/16]\). For each \(s\in D\) the common surplus words
agree at v and \(v+s\) on J. The strict prefix at v and
strict suffix at \(v+s\) combine by total mass into a legal
trajectory throughout J. On I neither P nor R has a period
equal to any positive difference in D, or the analogous
condition holds on S and U.

**Claim.** For every \(t\in[3k/4,5k/4]\), all four maps
\[
     s\mapsto x_{<j}(t+s),\quad s\mapsto x_{>j}(t+s),
     \quad s\mapsto x_{<j}(t-s),\quad s\mapsto x_{>j}(t-s)
\]
are injective separately. More generally, at any fixed
\(v\in J\) the two positive-shift maps are injective.

Compare two shifts s and r at \(v+s,v+r\). Suppose the
strict prefixes agree. The [modified prefix](rank-prefix-input.md)
stores these same sites and the terminal pile \(j+B_j-P\),
where \(B_j\) is the common surplus changing only at births.
Thus the modified states agree. On the two shifted copies
of J their entire inputs agree since each input is the first
difference of \(B_j\). The evolution for any fixed input
is a partial injection. Consequently these states agree both
forwards and backwards throughout the shifted copies. This
would give \(|s-r|\) as a period on I of both P and S,
since \(I\subseteq (J+s)\cap(J+r)\).

If the strict suffixes agree instead, join them to the
same prefix at v. The resulting rows coincide there, since
total mass fixes the remaining site. By invertibility of
the sweep they coincide throughout J. Hence R and U both
have the forbidden period. Finally for the negative-shift
comparison take \(v=t-s-r\in J\), so that the two times
are \(v+r,v+s\). This last argument is pairwise. It
does not assume that D is closed under differences.

The same claim holds for the [difficult binary test](rank-disjoint-offset.md#what-to-count),
using \(t\in[-2k,2k]\) there and its own J and I. The two
comparisons would identify the left and right query masks
respectively, since even the next-tick fields are supplied
throughout I.

## Shifts against the reflection of one edge

Let \(M_j=S_{j-1}S_j\) and \(N_j(t)=M_j(-t\bmod p)\), where
p is the packed period. Take two fixed length-\(2k\) patterns,
in M and N respectively, with middle k-words of least period
greater than \(k/8\). For each distinct \(d=y-x\) with
\(|d|\le k/32\) choose one pair of starts x and y. Require
\(k>8n\). Discard any pairs with either start zero, losing
at most two by the period restrictions. Write
\[
           z=p-y-2k+1,\qquad z'=p-x-2k+1 .
\]
Then \(z'-z=d\), and the M and N patterns at z and
\(z'\) respectively are the reversals of the original N
and M patterns. In particular **the sums of the two dates**
\(x+z=p-2k+1-d\) are all different.

**Claim.** At every \(0\le t\le k/4\) both maps
\[
               d\mapsto x_{<j}(x+t),\qquad
               d\mapsto x_{<j}(z+t)
\]
are injective. Here x in an argument is a start date and
\(x_{<j}\) denotes the strict prefix row.

Indeed the strict prefix evolves deterministically from
its initial state and **just M**. At the final site of this
prefix the term \(x_{j-1} S_j\) in the positive-pile
update equals \(x_{j-1} M_j\). An empty site needs no
right data. Thus equal prefix states at the indicated
offset t in two M occurrences give equal P from t through
offset \(2k\). Hence their emissions to the
[reflected clock](rank-mask-clock.md#a-bounded-clock-comparison)
coincide from \(t+n-P(t)\) until \(2k+n-P(2k)\), using
relative coordinates and corresponding mass readings.
This covers \([k/2-k/32,3k/2+k/32)\) since \(k>8n\).
In particular both copies of the middle N pattern occur
in the same relative word, at displacement at most \(k/16\).
This is impossible for different d. Apply the same argument
to the reversed patterns for the z dates.

## Which cases must occur?

Write E for the largest individual M factor ratio, G for
the largest individual P ratio, and B for the largest ratio
of adjacent collision masks together. Suppose E grows
subexponentially and \(B\ge2^{\epsilon n}\) on a subsequence.
Then at each sufficiently large such width one of the
two claims above applies to a family of \(2^{\Omega(n)}\)
parameters, and k is itself exponential.

Indeed the ratio of adjacent masses is at least \((B-1)/2\),
since \(M_j=[P_j'=P_j+1]\). The [witnessed delay bound](rank-support-offset.md#requiring-witnesses)
therefore gives the first case unless G exceeds an exponential
threshold with sufficiently small fixed positive exponent.
In that event the [equivalence of mass and reflected mask
ratios](rank-support-offset.md#reading-the-cut-masses) up to
polynomial factors in n and the [offset test with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
give the second case. The length bound follows from the
number of different offsets. This is a necessary condition
for exponential B. A general growth estimate remains open.
