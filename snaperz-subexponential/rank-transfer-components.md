# Carrying an isolated component past prediction errors

The [one-site bound](rank-factor-transfer.md) charges a wrong
short prediction for every occurrence. These errors can be numerous
even inside one small periodic orbit. We show how to transmit such
an orbit through several spatial sites at once. There is no cost
per occurrence of a covered error, no cost per occurrence of a
correctly predicted orbit and no multiplier on the incoming factor
count.

Use inverse time on the packed lap, occupancies \(x_i\), supports
\(s_i\) and \(W_i=(x_i,s_{i+1})\), with exterior support zero. A
source at i is a maximal interval with \((s_{i-1},s_i)=(0,1)\). Write
\(B=1-s_{i+1}\) for its profile. As in the one-site bound fix a
radius R and call a source long when its length exceeds R.

## An isolated block

Take a finite collection of rows
\[
                  z=(z_0,\ldots,z_{c-1},0),\qquad c\ge1 .
\]
Require \(z_0>0\) and require the collection to be closed under
the inverse sweep I of each row's own length. Let N be the
number of rows. The sweep permutes them, since its local gates
are invertible. In particular every row in the collection has an
empty terminal throughout its orbit.

At the start of any long source at j we may select a matching
row, with its first coordinate at j. The final zero must match
as well, allowing the fixed exterior zero at n. The choice can
vary by occurrence. We may also select nothing.

**Isolation.** The actual \(c+1\) entries continue to match the
successive rows in the selected cycle throughout the source. The
empty terminal shields the segment from its right neighbor in
the inverse sweep. The preceding zero at \(j-1\) shields it from
the left. The internal sweep thus gives exactly the next row,
whose terminal is again zero. The same proof works at the
exterior zero. Every state of the cycle specifies all the letters
\(W_j,\ldots,W_{j+c-1}\) at that tick.

Two useful collections are available without any hypothesis on
the packed trajectory.

* Include all Catalan rows of width at most u with perpetually
  empty terminal. There are fewer than \(4^{u+1}\) states. This
  allows a balanced prefix of a suffix even when it is followed
  by another balanced component.
* Include all Catalan rows of width at most u followed by one
  zero, again fewer than \(4^{u+1}\) states. The last site of
  the Catalan row is at most one, so the extra zero stays empty.
  This covers every [first negative prefix](rank-factor-transfer.md#a-smaller-closed-orbit-behind-each-profile)
  component of width at most u.

One can also take any subset of cycles in these collections or
their union. Only distinct cycle states count towards N.

## Transmitting the row

Define an auxiliary word \(M_i\) of tuples at each site. The
empty tuple denotes no information. Set \(M_0\) empty throughout.
For each tick propagate from left to right.

* On a long source at i, use the selected row at its current
  phase, omitting the final zero. Use the empty tuple if nothing
  was selected. This rule takes precedence over all earlier rows.
* Else remove the first entry of \(M_{i-1}\), keeping the tuple
  empty if it was already empty.

Every nonempty tuple consists of the actual entries from i up
to, and excluding, a known zero. In particular it fixes \(W_i\),
including its right bit even when the tuple has length one.
A short source at i is **covered** if at every tick of that
source \(M_{i-1}\) has at least two entries. There is then no
prediction to make on the source.

Use the same keys as in the one-site bound. At a source
\([a,c)\) take the preceding and following R letters of
\(W_{i-1}\), called l and r. The following predictions must hold
outside a set of \(E_i\) exceptional sources at site i.

* On uncovered short sources, \((l,c-a,r)\) determines B
  throughout the source.
* On long sources l determines B read forward, and r determines
  B read backward. As before this means agreement through the
  shorter profile length. In addition l determines the selected
  row at the **first** tick or its absence. Likewise r determines
  the row at the **last** tick or its absence.

Equivalently the long prediction concerns just the row or its
absence at the visible end, with the old profile prediction
required only in the absence case. The contexts can also use
\((W_{i-1},M_{i-1})\) in place of \(W_{i-1}\). In either version
all selected sources, including exceptions, transmit their tuples.

## Bound

Write \(d_i^*(k)\) for the number of cyclic length-k factors of
\((W_i,M_i)\). Let H bound the number of distinct length-k
profile factors pooled over all long sources **without** a
selected row at each site, divided by k, for all k. Include
exceptional sources in this pool. Set \(h=n+2R+2\). Then
\[
 d_i^*(k)\le d_{i-1}^*(k+2h)+2+nHk+N+(2k+n+R)E_i .       \tag{1}
\]
With no selected rows this recovers the original bound. For
\(1\le b<n\), apply it through \(m=n-b-1\). If \(D_0\) bounds
the ordinary factor ratio of \(W_0\) without wrapping, the
period, midpoint bit and physical count take deterministic
\[
       \operatorname{poly}(n,1+R,4^b,1+D_0,1+H,1+N,1+\sum_{i=1}^m E_i)
\]
bit work from n alone. The auxiliary rows need never be found by
the algorithm.

### Proof

Consider a target \([t,t+k)\) and read the augmented preceding
site with h extra letters on both sides. A target wholly inside
a long source at i with a selected row gives at most N words,
since its starting row fixes the entire word. For the other
long interiors \(M_i\) is empty and the starting pile and
profile factor give at most \(nHk\) words.

For remaining targets charge all exceptional sources meeting
\([t-n,t+k)\). A short source costs at most \(k+n+R\) starts.
A long one costs at most \(2k+n\), since a target wholly inside
has already been treated. This gives the last term of (1).

The extended input identifies all other short sources meeting
the required range, including their two contexts and whether
they are covered. On a covered short source the incoming tuples
supply B directly. On the others apply the short prediction.
Every long source meeting the range has at least one endpoint
visible there, with the outside context and \(R+1\) inside
letters available in the extended input. Predict from this end.
The selected row, if present, can be swept in either direction
and supplies both B and \(M_i\) wherever needed. Otherwise the
profile prediction supplies B. The remaining \(M_i\) letters
are copies of incoming tuples with their first entry dropped.

Thus the input specifies \(M_i\) on the target and the right
support U at each positive site-i tick in the required range.
Indeed on 11 ticks U is the next \(s_i\). As in the
[one-site proof](rank-factor-transfer.md#proof-of-the-transfer),
the last n ticks before t include one with \(s_i=0\) or \(U=0\),
since a string of positive sites starting at i shortens by one
on each tick with both bits one. Such a tick fixes the next
pile, and the known positives then suffice to compute all piles
on the target. During a stretch of zeros U is constant up to the
first positive tick, so a target with any positive tick now has
a unique output. For a terminal stretch of zeros use the fact
that a positive pile vanishing leaves U equal to the test that
the pile exceeded one.

If the entire target has \(s_i=0\), any nonempty tuple on it
fixes U for the entire target. If all tuples are empty as well,
there are only two constant words in total. This proves (1).

Iteration increases lengths by at most \(2mh\). The head
contributes at most \((D_0+1)(k+2mh)\) factors including the
cyclic seam. The final b sites have at most \(4^b\) starting
states by the Catalan suffix mass bound and are driven
deterministically by \(W_m\). Dropping tuples can only reduce
factor counts. The [site counter](local-history.md) proves the
claimed cost including discovery.

This is a way to control an entire family of prediction errors
using the surrounding component. A growth bound on the head,
the unselected long profiles and the remaining exceptions is
still open.


## All width-69 short errors at radius 4096

Take \(b=1\) and \(R=4096\). The [original scanner](rank_factor_transfer.cpp)
counts 10,505 short exceptions, all at site 51. It also finds 77
long sources, four long exemptions at site 42 and a largest pooled
ratio \(4344/108\) at site 35. Keep the four long exemptions and
select a single 12-state cycle. This brings the short exception
count down to **zero** over the full range of sites.

Indeed site 48 has exactly two long sources

\[
      [1884,73107), \qquad [1051884,1123107).
\]

Their entry rows on sites 48 through 55 are
\((2,0,2,1,3,0,0,0)\) and its eighth inverse iterate.
This width-eight cycle has period 12 and terminal zero throughout.
Use it on both sources. Their preceding contexts differ and their
following contexts differ, so the two predictions at site 48
require no exceptions. No other selected rows are needed.

Within each source \(W_{50}\) has period six and the site-51
profile on successive fully contained length-three sources
alternates between 001 and 100. No long source at 49 or 50
interrupts transmission.
A single short key at site 51, the key at time 5985, has 10,505
covered occurrences of **each** profile. This accounts for the
entire old cost. All uncovered occurrences at 51 now admit
consistent predictions, including those near the ends of the
two selected intervals.

The [focused check](rank-transfer-components.py) verifies the
cycle, coverage and exact count at 51 from the packed root.
It compares the repeated key literally for the lower bound.
For the upper bound it groups keys by hash, which can only
increase the required number of exceptions. The original scan
checks the other sites. Both use a literal lap.

    python3 rank-transfer-components.py
    g++ -O3 -std=c++17 rank_factor_transfer.cpp -o /tmp/transfer
    /tmp/transfer 69 4096 1200000
