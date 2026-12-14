# Delaying the entire suffix at a fixed tick rate

If the mass before **each separate site** has small factor
ratio but adjacent supports have large ratio, one actual
stretch of the packed lap admits many delays of its right
side. Each delay gives a legal Catalan trajectory, preserving
the entire left prefix and the support of the central site.
The delays here are measured in ticks. Unlike the
[episode test](rank-prefix-splice.md), they can shift the
right side past visits that leave no trace on its incoming
flux. There is also a version that bounds the counting time
directly.

## Reading the cut masses

Read inverse time from the packed root through the tick before
its return. Use exterior zero support. For a site j with
\(1\le j<n\), write
\[
 P=P_j=\sum_{v<j} x_v,\qquad R=P_{j+1},\qquad
 S=[x_j>0],\qquad U=[x_{j+1}>0].
\]
The word \(P_n\) is constant n. Use g for the largest
number of distinct k-tick factors divided by k, without
wrapping, maximizing over positive k and taking at least one.
Set
\[
  G=\max_j g(P_j),\qquad E=\max_j g(S_j),\qquad
  D=\max_j g(S_j,S_{j+1}),\qquad Q=\max_j g(x_j).
\]

Up to polynomial factors in n, G can equally use **one flux**
\(F_j=P_j-P_j'\) at a time, with prime denoting the next
tick. Indeed one initial mass suffices to integrate the flux,
and one extra tick suffices to difference P. It can also
use the collision bit on one edge jointly with its own
reflection. The [reflection rule](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
reads fluxes from those two bits with the initial mass and n
extra ticks. Conversely \(F_j=-1\) detects the collision, and
each nonnegative flux emits a zero followed by that many ones
in the reflected mask, starting at clock \(t+n-P_j(t)\).
To read k ticks of that mask from tick t, start the emissions
at \(t-n\) and continue through \(t+k-1\). These cover the
target because the clock stays between the true time and n
ticks ahead. At most \(n+1\) boundary starts need separate
treatment. These comparisons do not give a bound using
unreflected collision bits alone.

For each j let C be the pair of [common surplus words](rank-column-flux.md)
\(A_j,B_j\). They record \(P-j\) on empty ticks and hold
its values from before and after the run on occupied ticks.
At even widths include also the indicator of visible runs
of site j, those with nonzero outgoing flux somewhere.
Then
\[
       g(P,S,C),\ g(R,U,C) \le O((n+1)^3 G).
\]
Indeed a k-tick cut mass factor and one further letter give
the corresponding fluxes. The common-word calculation needs
at most \(O((n+1)^3)\) choices for boundary data on each
side. The incoming flux to a site gives its support with
two extra bits. A positive flux sets the next support to
one, zero preserves it, and negative flux sets it to one
exactly when followed by another negative flux. Supply the
first support and the final lookahead. In particular
\(E=O(G)\).

## The legal shifts of one stretch

Fix a dyadic \(k\ge32\) and one stretch of \(2k\) ticks at j.
With indices relative to the start, put
\[
            J=[k/4,7k/4),\qquad J'=[3k/8,13k/8).
\]
Require that both S and U on \(J'\) have least period greater
than \(k/8\). The cut version instead asks this of P and R.

Count shifts \(0\le s\le k/16\) with both properties below.

* \(C(t)=C(t+s)\) throughout J.
* Keep sites strictly before j at t, take those strictly
  after j at \(t+s\) and set the central pile to
  \(R(t+s)-P(t)\). Throughout J require Catalan rows,
  support S at j and the inverse update between successive
  rows.

Take the maximum count over eligible stretches and sites,
using one if absent. Write H for the support version and
L for the cut version. Zero always works on an eligible
stretch. The new trajectories need not be on the packed lap.

Here is an exact scalar test for the second property. At
each t in J the difference \(R(t+s)-P(t)\) must be positive
when \(S(t)=1\) and zero otherwise. For consecutive ticks
\(t,t+1\in J\) require
\[
 \begin{array}{ll}
 U(t+s)=0: & R(t+s+1)=P(t)+S(t),\\
 U(t+s)=1: & S(t+s)=S(t).
 \end{array}                                                     \tag{1}
\]
Indeed Catalan inequalities before j come from the original
prefix and those through j and farther right from the donor's
suffix sums. The preserved S gives the original incoming
flux. The donor's outgoing flux is fixed by the change of R.
When U is zero, subtracting the new pile minus S from R
gives the first row of (1). When U is one, this flux equals
minus S, giving the second row. Matching the two boundary
fluxes suffices for every site, including the center by
conservation of mass.

## Counting theorem

With absolute exponents,
\[
 \begin{split}
   D &\le \operatorname{poly}(n,G)\,H,\\
   g_{\rm cuts} &\le \operatorname{poly}(n,G)\,L,
 \end{split}
 \qquad g_{\rm cuts}=\max_j g(P_j,P_{j+1}).
\]
In particular from n alone the [occupancy counter](local-history.md)
finds the exact period and pulse count in deterministic
\(\operatorname{poly}(n,G,L)\) bit work, since \(Q\le g_{\rm cuts}\)
by subtraction. No masses, shifts or patterns are needed as
input. The growth of these parameters is open.

Apply the [offset test with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
to S and U, or to P and R. Each individual ratio is \(O(G)\).
The head pair in the support case needs only the right word.
For a fixed pair of length-\(2k\) patterns at starts x and y,
both middle k-words having least period above \(k/8\), take
one witness per distinct offset \(d=y-x,\ |d|\le k/32\).
Smaller k need only offset zero.

Annotate the x pattern by \(P,S,C\) and the y pattern by
\(R,U,C\). In each case there are only \(\operatorname{poly}(n,G)\)
possible annotated words over the specified pattern. Indeed
the [factor bound](local-history.md#4-bounding-the-number-of-phrases)
gives a binary concatenation grammar of polynomial size for
each reading, since the lap has logarithm \(O(n)\). In the
lowest rule containing an occurrence, the window crosses the
rule seam. Its starting positions within that rule span less
than \(2k\). Two distinct ones at distance at most \(k/8\)
would give a forbidden period on the middle anchor word.
Hence at most 17 annotated words arise per rule.

Group by both annotations. In one group take the witness
with largest offset \(d_0\) and its x window as our single
stretch. Each d gives a shift \(s=d_0-d\). At every
\(t\in J\), x position t in the d witness is y position
\(t-d\). In the chosen stretch this same y position is x
position \(t+s\). Hence C matches. The spliced readings
\(P(t),S(t),R(t+s),U(t+s)\) agree exactly with a real
trajectory in the d witness, so (1) and the pile condition
hold. Also \(J'\) contains both middle anchor words in the
chosen stretch. Thus H or L bounds the group size. Summing
over groups proves the theorem.

Each shift produced by this argument even has a witness
on the packed lap with the same four spliced
readings on J. This does not imply membership of the
spliced rows themselves. The definitions of H and L allow
shifts without such witnesses.

### Requiring witnesses

Let \(H_*,L_*\) further require that for each accepted s
the word
\[
               (P(t),S(t),R(t+s),U(t+s))_{t\in J}
\]
occurs on the original packed lap without wrapping. The
upper bounds still hold with these smaller quantities,
and conversely
\[
               H_* = O(D),\qquad L_* = O(g_{\rm cuts}).
\]
In each witness take factors of length \(11k/8\) starting
at offsets 0 through \(k/32\) from the start of J, in the
two fields used for the respective period tests. The
first field forces the starting offset. Two different offsets
yielding equal factors would give that difference as a period
of the first field on \(J'\), since its two sampled intervals
both contain \(J'\). Then the second field forces s by the
same argument. Its sampled interval in the original stretch
starts at most \(k/4+k/32+k/16<3k/8\) and ends at least at
\(13k/8\). Thus every accepted shift contributes at least
\(k/32\) distinct factors.

## Both halves must supply many states

Take a qualifying stretch with \(h>1\) legal shifts in
either test. Their least positive spacing d is at most
\(k/(16(h-1))\). The common word C on J has period d.
Indeed for shifts \(s,s+d\), compare positions t and
\(t+d\) through \(t+s+d\). Thus the [modified prefix](rank-prefix-input.md)
receives a periodic input, the difference of the second
common surplus word, on every internal step.

At the starts \(k/4+v\), for multiples v of d from zero
through \(k/8\), the modified prefix states are all
distinct. Otherwise determinism with that periodic input
would repeat both P and S through the common part of J
with a period at most \(k/8\) on \(J'\). At the starts
\(k/4+s\) over the h accepted shifts, the **strict suffix**
states are also all distinct. If two coincided, splicing
them to the same prefix at \(k/4\) would give identical
complete rows and hence identical evolutions on J. This
would repeat both R and U with a forbidden period on \(J'\).
Consequently exponentially many shifts require linearly
many sites on each side, since states on w sites with mass
at most n number at most \(\binom{n+w}{w}\).

At even widths the visible schedule also has period d on J.
In the support test this implies that the singleton indicator
of invisible visits to j has no period d on \(J'\). Indeed
all invisible runs there have length one, and their union
with the visible schedule gives S. For shifts \(s,s+d\), take
a mismatching pair of S ticks at \(t,t+d\in J'\).
Then \(t-s\in J\), so the two donor trajectories differ
there by the presence of an invisible singleton. This condition
uses the actual packed rows, and allows arbitrarily long
empty gaps.

## If only the individual supports are bounded

The support conclusion does not need G on nearly periodic
support windows. Define W as follows. At a single site i and
a single dyadic \(k\ge32\), fix the support word of length
\(2k\) with middle k-word of least period above \(k/8\).
Count the distinct \(P_i\) words on these occurrences. Take
the maximum, with minimum one. Then
\[
                    D\le O((n+1)^8 E^2 W^2 H_*).
\]
Indeed in each annotation step there are now W choices for
the mass. Supply its next value, wrapping at the returning
root if necessary, with at most n additional choices. This
gives the entire flux window and hence at most
\(O((n+1)^3)\) choices for C. Apply the same grouping and the bound
\(O(E^2)\) for the number of template pairs.

Thus even if one assumes only small separate support ratios,
an exponential D still needs one of two phenomena. Either
the same varying support window admits exponentially many
different incoming mass histories, or one stretch admits
exponentially many witnessed legal delays. W is polynomial
in n and G by the annotation argument. Its growth under just
a bound on E is open.

## Checks

The [checker](rank-support-offset.py) compares (1) and the
pile condition against direct sweeps on all 1,482,897 pairs
of one-step intervals at the same receiving site on packed
laps through width 15, with no restriction on the shift.
Of 507,754 legal pairs, 87,060 have different center supports
at the two initial ticks. It also scans all eligible windows
and delays through width 25.

| Width | H | L | \(H_*\) | \(L_*\) |
|---:|---:|---:|---:|---:|
| 2–22 | 1 | 1 | 1 | 1 |
| 23 | 1 | 2 | 1 | 1 |
| 24–25 | 1 | 3 | 1 | 1 |

At width 24, site 16, \(k=32\), start the stretch at inverse
tick 869 counting the root as zero. On ticks 877 through
924 all three delays 0, 1, 2 work in the cut test. The site
is occupied throughout these ticks and P starts increasing
only near the end. Neither nonzero delay has a witness for
the four readings on the packed lap. Thus imposing the witness
condition can strictly improve the test.

    python3 rank-support-offset.py
