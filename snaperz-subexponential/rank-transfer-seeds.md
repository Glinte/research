# Individual long profiles suffice under endpoint prediction

The [one-site bound](rank-factor-transfer.md) charges a factor
ratio pooled over **all** long 01 intervals. Here it suffices to
bound the ratio of **one interval at a time**. No upper bound on
the number of intervals or on their total duration is needed.

Take the original prediction radius \(R\ge1\). Let \(D_0\) be
the cyclic head factor ratio and E the prediction exceptions.
On each long interval at each site of the packed orbit take its
profile, the word of \(1-s_{i+1}\) at \(s_{i-1}s_i=01\). Write
a for the maximum of one and all the individual profile factor
ratios, using nonwrapping factors inside each profile.

**Consequence.** If \(R,D_0,1+E,a\) are subexponential in n,
then the period, midpoint bit and physical pulse count take
deterministic subexponential bit work from n alone. This is a
sufficient condition. The growth of these parameters remains open.

The proof also permits [finite selected rectangles](rank-transfer-windows.md)
and an extra ambiguity parameter B. At a long source starting
at t at physical site i write

\[
      \lambda=W_{i-1}[t-R,t),\qquad
      M=\sum_{v<i} x_v(t).
\]

Here \(W_v=(x_v,s_{v+1})\) has **no transmitted tuple**. Call
\(\lambda\) an opening key. Pool the original packed sources by
\((i,M,\lambda)\), omitting exempted left ends. Require at most B
prefix-maximal distinct profiles in each group. Take \(B=1\)
for the one-site predictions. This also suffices if the
top-level left prediction in the rectangle bound uses just
\(\lambda\), since a selected initial row fixes the observed
profile until the end of the source. When using augmented keys
one can instead bound B separately. There is no restriction
here on which keys are used in smaller rectangles.

## Quantitative version

Set \(h=n+2R+2\) and choose an independent integer scale \(S\ge h\).
Put \(d=\lceil\log_4 S\rceil\). The bit cost is bounded by

\[
       \operatorname{poly}(n,S,D_0,1+E)
                    (n a B)^{O(1+n/d)}.                      \tag{1}
\]

Here and below \(n\ge2,\ B\ge1\). In (1) one can restrict a to
individual ratios at factor lengths at least S and B to sources
lasting at least S. Shorter lengths are covered at the end.
The proof of (1) assumes the rectangle hypotheses with the stated
E, or just the one-site hypotheses with no selections and the
last physical site included. In the latter case the last site
has constant profile one and needs no exceptions.

To obtain the consequence when even B is subexponential, take

\[
       S=\max\{h,\ 2^{\lceil\sqrt{n\log_2(n a B)}\rceil}\}.
\]

The counting algorithm needs none of these parameters. The
scale serves only to analyze the existing [site counter](local-history.md).

## One charge per key from S different factors

Let \(K_i(M)\) be the number of opening keys of sources at i
of length at least S and mass M, including exceptions. Put
\(F_m=\sum_{i=1}^{n-1}\sum_{M=1}^{m}K_i(M)\) and put
\(F_m=0\) for \(m\le0\).

For each such key choose one start t. Use the S length-\(3S\)
factors of \(W_{i-1}\) beginning at

\[
                       t-R-r,\qquad 0\le r<S .
\]

They contain the preceding key and at least S observations
from t. From each factor one can recover both the key and r.
Indeed the source opening is the only start of at least S
consecutive 01 ticks at offsets in \([R,R+S)\), requiring the
previous tick to differ. Two such starts are more than S ticks
apart, and the previous tick is visible since \(R\ge1\).
Thus the factors for fixed i and M number exactly \(S K_i(M)\).

For later use the head observations \(W_b\) on original sources
of length at least S and mass at most m have pooled factor
count at each length \(\ell\ge S\) at most

\[
                    n a \ell (B F_m+n E).                    \tag{2}
\]

Indeed the profiles are prefixes of at most \(B F_m\) maximal
ones plus the exceptions. There are at most \(nE\) exceptional
left ends on the original lap, since every global row there is
different. Each profile factor and an initial positive pile of
at most n determine the whole factor of \(W_b\) by the inverse
update at 01.

## A long source covering an opening costs mass

Suppose \(0<b<i\), and a 01 interval at b contains times
\(t-1,t,\ldots,t+S-1\) for one of the chosen openings t at i.
Its mass \(M_b\) is constant throughout the interval, because
the site immediately before b stays empty. Then

\[
                             M_b\le M-d.                      \tag{3}
\]

Consider the row on sites \([b,i)\) at t of mass \(q=M-M_b\).
From t through \(t+S-1\) its final site is empty. The inverse
sweeps between those observations are exactly the closed sweeps
on that row. The site before b is empty and the last empty site
makes the right boundary gate inert.

The **closed predecessor** in inverse time has a positive final
site. To see this first note that \(x_{i-1}(t-1)>0\). Otherwise
the right support at i would persist across an empty left site,
contradicting the opening. Apply an ordinary sweep at t to get
back to \(t-1\). At the gate just before b an empty output on the
left requires an empty input there, so the gate does nothing.
The internal sweep on \([b,i)\) thus agrees exactly. Its last
pile must be positive before the gate at \(i-1,i\), since that
gate cannot make a zero left entry positive. This is the requisite
test on the closed predecessor, even though its pile size can
differ from the physical one.

The closed row may have width greater than q. Cut it after its
last permanently empty site, if any, and retain the terminal
piece. This piece is nonempty by the predecessor test. It evolves
independently since at every ordinary sweep a permanently empty
output requires the corresponding gate to be inert. Its width
is at most its mass, hence at most q. Otherwise the first negative
prefix surplus inside it would be a zero after a Catalan prefix
and would stay empty forever, as in the
[permanent cut decomposition](periodic-tree.md#1-factor-a-state-at-permanently-empty-cells).
This argument also handles a zero at the first site via the
empty Catalan prefix.

The S observed states of the terminal piece are distinct. A
repeat would make its entire cycle have empty terminal, in
contradiction with the positive predecessor. Its number of
possible states is at most \(\binom{2q}{q}\le4^q\) by stars
and bars. This proves (3). No estimate of the number of empty
sites between the two openings was used.

## Transferring the charged factors

Apply the [finite rectangle transfer](rank-transfer-windows.md#bound)
only to the chosen length-\(3S\) factors for fixed i and M.
In every child reached retain just the starts descending from
these factors. The transfer proof applies to subsets of starts.
When pooling the same width and target across paths, retain the
union of the corresponding occurrences, with their actual times
and positions. Resumption and descent never change the absolute
target site \(i-1\) or any target letters.

The initial head of a smaller rectangle on such a path and
every interior long interval supplying head words are at
physical sites \(b<i\). Each time window supplying these words
contains the entire length-\(3S\) target. For \(b>0\) the
window lies in an original source at b, so (3) applies.
The head charge at each step can therefore use (2) with
\(m=M-d\), plus the count at the original head. Specifically
the head factor ratio needed at lengths from \(3S\) to
\(L=3S+2nh\) is at most

\[
                       D_0+n a (B F_{M-d}+nE).
\]

All other charges in the rectangle bound are unchanged. Since
\(L\le(3+2n)S\), summing over at most \(n^2\) width and target
pairs gives, for an absolute polynomial P,

\[
 S K_i(M)\le S P(n)\big(D_0+1+E+a(B F_{M-d}+nE)\big).
\]

The S on the left cancels the scale on the right. After summing
over at most \(n^2\) choices of i and M, increasing the polynomial
if necessary, we have

\[
              F_m\le P(n)aB (D_0+1+E+F_{m-d})
                    \qquad(1\le m\le n).
\]

Iterating through at most \(\lceil n/d\rceil\) levels bounds
\(F_n\) by \((D_0+1+E)(naB)^{O(1+n/d)}\). In particular no
factor S is raised to the recursion depth.

Finally apply the rectangle proof to arbitrary targets of length
\(k\ge S\), using (2) at \(m=n\) for the head charge. Every
head window then has length at least S. At \(k<S\) each cyclic
factor extends to length S, costing at most an extra factor S in
the ratio. The resulting occupancy ratios and the polynomial
work of the site counter give (1).

## Checks

The [tests](rank_transfer_seeds_tests.py) decode the shifted
opening factors on all Catalan cycles through width eight, for
scales below the period through eight and radii one and S.
They check the closed predecessor and mass bound through width
nine. This includes a genuinely deficient intervening row. At
the inverse step

    3 1 0 1 0 1 1 2 0   ->   4 0 0 1 0 2 1 0 1

take \(b=3,\ i=8,\ S=2\). The intervening row has five sites
and only four particles.

    python3 -m unittest rank_transfer_seeds_tests
