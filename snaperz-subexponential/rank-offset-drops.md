# Many offsets force frequent visible drops

Use the [offset test with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
for the left and right collision masks \(B=LS,\ C=SU\)
at a receiving site j. Here L,S,U are the left, center and
right support bits in inverse time. Missing sites are empty.

We can discard every pair of patterns with **no visible drop
in the middle**. At the remaining pairs, many offsets force
densely recurring visible drops throughout a long interval after
the first one. This restriction uses the actual particle law.

## What to count

Take a dyadic \(m\ge32n\), and fix words X and Y of length
\(2m\) in B and C respectively. Each middle m-word, at indices
\([m/2,3m/2)\), must have least period greater than \(m/8\).
Form the set of offsets
\[
  \Delta=\{y-x:\ B[x,x+2m)=X,\quad C[y,y+2m)=Y,\quad
                       |y-x|\le w=\lfloor m/32\rfloor\}.
\]
Thus t in Y aligns with \(t+d\) in X for \(d\in\Delta\).
A **visible drop** F is the middle position of 100 in Y.
Require at least one F in
\[
                         I=[m/4,7m/4].
\]
Write H for the maximum size of these sets at any site, taking
at least one. Let E and D denote the largest single and paired
collision factor ratios as in the [measurement](rank-local-pairs.md#measuring-the-remaining-parameter).

**Theorem.** With absolute constants,
\[
                 H=O(D),\qquad D=O(E^2(n^2 E^2+H)).
\]
Consequently the existing packed counter takes polynomial bit
work in n, E and H. We still need to bound the growth of E and
H. The following restrictions apply to **every** qualifying pair.

* Distinct offsets differ by at least three. In fact if the
  smallest difference is s, every cluster of Y ones separated
  by single zeros and ending just before an F in I spans at most
  \(s-2\) ticks from first to last one inclusive.
* If \(\alpha<\beta<\gamma\) belong to \(\Delta\), every F
  in I is followed by another F within
  \(\max(\beta-\alpha,\gamma-\beta)\) ticks. The next F may
  be outside I but is inside Y. With h offsets, \(h\ge3\),
  the bound can be taken to be \(4w/(h-2)\).
* At even widths **every** positive difference of offsets is
  a period of the F indicator on I.

In particular, when h is large there is a stretch of at least
\(m/8\) ticks with gaps \(O(m/h)\) between successive visible
drops. We prove the slight extension past I below. The windows
need not have similar initial or terminal particle rows.

## Two types of drop

Call the last tick of a B run a drop J. It is the last tick of
a positive S episode. Indeed a positive pile x updates to
\(1-L+xU\), and L persists while S is positive. Thus at a drop
C is zero and stays zero on the next tick since S becomes empty.
Every B run has length at most n, as each tick increases the
mass to the left of the site by one.

From the [single-mask rule](rank-single-reflect.md#which-discharges-can-a-single-mask-see)
we have
\[
       J_2\ \subseteq\ F\ \subseteq\ J ,
\]
where \(J_2\) denotes the ends of B runs of length at least two.
Moreover **if a visible drop ends a singleton B run, the next
drop is visible**. To see this, the preceding C hit with B zero
raises the pile to at least two. The drop sends a positive
amount right. That neighbor stays occupied until the next S
episode, so the episode has a C hit. After such a hit, if a C
zero is not a drop it must be followed by a C one. Indeed L is
then absent, the preceding hit raised the pile, and the zero
tick sends a positive amount while keeping S occupied. This
proves the rule and shows that each cluster of C hits separated
by single zeros ends immediately before its episode's drop.

## Bounding the offsets without a visible drop

Two numbers suffice, even if the left neighbor empties and
refills many times between successive drops.

1. In B record the distance T between consecutive drops, cyclically.
2. In C record the span \(\ell\) of each cluster from its first
   hit through its last hit, including single intervening zeros.

There are only \(O(nE)\) distinct values of each. For the first
list use the binary J indicator, recognizable with one tick of
lookahead in B. For the second fill every isolated zero between
two ones in C, then take lengths of maximal one-runs. Both
transformed words have circular factor ratio \(O(E)\), since
a length-k factor uses at most \(k+2\) raw ticks, and wrapping
adds only \(O(k)\) possible starts per length.

For completeness, in a circular binary word of length p with
factor ratio G there are \(O(G)\) distinct lengths of maximal
zero runs in \([k,2k)\). Pick one occurrence per length and
take k windows of length \(4k\) containing it with both flanking
ones, at different offsets. Each distinct window occurs in this
count at most four times since the recorded runs inside it are
disjoint and each has length at least k. If \(4k>p\), there
are at most three such runs to begin with. Include a possible
constant word separately. Apply this bound to J and to the
complement of the filled C, over \(O(n)\) dyadic scales since
\(p<4^n\). A unit inter-drop distance would add just one value.

Now omit the requirement of an F in I, and suppose none is
present. Both cores contain ones by the period requirement.
Fix the last J of X in
\[
                  [m/2,3m/2+w+n]
\]
and call its position e. It exists since every B hit reaches
a drop in at most n ticks. Fix the first one of Y in I at f.
For each alignment d the positions \(e-d,e-d+1\) lie in I
and are both zero in Y. Thus \(f>e-d\), since a preceding
one inside I would force a 100 there. Also \(f\le3m/2\), so
there is no further J through the hit at \(f+d\) in X.

That first hit belongs to the S episode ending at the very
next J after e, possibly far beyond the windows. The cluster
begins exactly there since the preceding two ticks have C zero.
Its last hit is one tick before that next J. Hence
\[
                           f+d=e+T-\ell .
\]
This gives only \(O(n^2 E^2)\) offsets. This argument uses spans
on the genuine lap, without needing a bound on the time until
the next visible drop.

Apply the [offset theorem with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
using the least-period version. Its upper proof only uses words
satisfying that stronger mark condition. Scales \(m<32n\) have
\(O(n)\) possible offsets directly. The preceding argument covers
the remaining patterns without F, and H covers all others. This
proves the stated bounds.

## What three different offsets force

The following arguments also work for F at t in
\([m/4,15m/8]\), leaving room for displacements at most \(2w\)
and the single ticks used to detect drops.

First take \(d<d'\) in the offset set. There are J marks at
\(t+d,t+d'\) in X. In the alignment with \(d'\), the latter
is the visible drop under consideration. Its S episode has an
empty tick after the previous drop and must contain the entire
cluster ending one tick before it. This proves
\(\ell+2\le d'-d\), even if initially only part of the cluster
was visible. In particular every difference is at least three.

Next take three offsets as in the statement. There is a J at
\(t+\beta\) in X.

* If the B run there has length at least two, that same drop
  is visible under alignment \(\alpha\). Thus Y has F at
  \(t+\beta-\alpha\).
* Otherwise, in alignment \(\beta\) the next J must be visible
  by the singleton rule. There is a J at \(t+\gamma\), so the
  next F in Y is at most \(\gamma-\beta\) ticks away.

Among h sorted offsets some consecutive triple has span at most
\(4w/(h-2)\), since each successive difference is counted at
most twice and their sum is at most \(2w\). Use that same triple
at each F. Starting at any F in I, the argument iterates until
at least \(m/8\) more ticks have been covered.

Finally at even widths \(F=J_2\) by the
[parity rule](rank-single-even.md#what-c-alone-gives). For
\(d<d'\), identifying F with the same \(J_2\) in X reads its
value at t in the \(d'\) alignment and at \(t+d'-d\) in the d
alignment. This proves the period assertion.

## Finite checks

The [scanner](rank-offsets.cpp) with the option below measures
an upper bound on H. It checks all dyadic m starting at 32 and
allows isolated occurrences even if a core has short period.
It filters the Y starts by the presence of F **before** testing
whether all copies can move left by one. This matters when an
F would pass out of the allowed interval.

    g++ -O3 -std=c++17 -Wall -Wextra -pedantic rank-offsets.cpp -o /tmp/offsets
    /tmp/offsets --drops --check $(seq 2 21)
    /tmp/offsets --drops 35 37 39 41 45

The four widths through 42 with more than one
[unfiltered offset](rank-offsets.md#measuring-the-offsets)
all give one after this filter. At width 45 the unfiltered
maximum is three, but two offsets survive the filter at site
41, with \(m=128\). Both 256-tick patterns have hits exactly at
\(191,196,\ldots,251\). The starts 357203 and 357207 give offset
four, and 485023 and 485022 give minus one. The second offset
activates the right cluster one whole spacing earlier. This
example is below the asymptotic test's cutoff \(32n\).
The unfiltered maximum is one at widths 44, 46, 48 and 50.
