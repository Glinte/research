# Reading all erasure events from a paired orbit

Start in either [even sector](paired-layers.md) at ordinary width
\(2m\). Let \(d_1,\ldots,d_r\) be the times when the eroder sweeps
and deletes a last singleton. Use the paired image at the same phase
and [supply ones](paired-clamp.md) to its first \(B=3m\) sites. Let
\(e_j\) be the time when the j-th vacancy exits this prefix. Both
lists count the first update as time one.

**Theorem.** Exactly r vacancies exit, with
\[
                       e_j=d_j+j-1.
\]
This holds even when part of the row never erases. In particular
the time to fill all \(3m\) sites from an erodible state x is
\(H(x)+2m-1\). For the packed start the time to refill just the
[first m sites](paired-erasure-bound.md) at a positive even time
is \(H(R_{2m})\).

The whole list can be read from the **unmodified** paired orbit
with at most \(9m\) queries. Each asks for the first mark at one
site on rows of one parity starting at a specified time. This
separates reading the erasure clock from producing the histories.

## Removing a site

Here B can be any positive width, with arbitrary initial bits.
Keep any reference evolution on those sites, even one using
varying right inputs. Number the input rows from time zero.
Start with \(i=B-1\). At each site find the earliest remaining
input row t satisfying both conditions.

* The bond starting at i is scheduled.
* At least one of the sites \(i-2,i-1,i\) is occupied.

Sites below zero are vacant. If no such row exists, stop. If i is
vacant on this row, record \(t+B-i\). In either case decrease i by
one and resume at row \(t+1\), stopping when no sites remain.
The recorded times give precisely the clamped exits at B.

To prove this, consider the smaller clamp through site i, starting
at the row where the search resumes. Up to the selected row it
agrees with the reference because every scheduled crossing lacks
a control. On that row the clamped output at i is one. An exit
occurs exactly if the input there was zero. All earlier sites
still agree with the reference on the output.

From then on the prefix strictly before i behaves as if supplied
with ones. Indeed i supplies a one the next row. If a vacancy
arrives at i from the left it leaves in the following row, since
the mark it just exchanged with controls its outward bond.
Thus i supplies one at every opportunity, and adds one tick to
each later exit. This proves the recursion, including the offset
of \(B-1-i\) at each recorded exit. Failure of the search leaves
the boundary disabled forever. Each iteration takes the minimum
of at most three single-site queries, breaking ties in favor of i.

For example, given separate straight-line grammars for one
phased lap at each site, store length and first mark of each
parity per variable. A suffix query descends one parse path,
using the summaries on its right siblings, then wraps if needed.
This takes polynomial work in the separate grammar sizes, even
if the joint history is large. Constructing those grammars remains
a cost, as in [local history counting](local-history.md).

## The first two exits

Write \(c=3m-3\) and use sites starting at zero. No mark of the
ordinary paired tape lies beyond c. The first possible entry at
the outer bond \(c+2,c+3\) is exactly the first update with a
mark at c and bond parity c. By the
[paired decoding](paired-layers.md#one-row-is-one-round) this
is the first ordinary terminal-one output. If it never occurs,
neither list has an event.

Otherwise put \(a=d_1\) and let the ordinary output then be
\(v\Vert1\Vert1\). By [paired erasure](paired-erasure-clocks.md)
the next deletion is at \(a+1\), leaving \(A v\), with A the
ordinary sweep. At time a the paired clamped row, written from
left to right, is
\[
                         V\Vert101,
\]
where V is the paired image of \(A v\) at width \(2m-2\).

Indeed the mark at c cannot move since earlier marks are at most
\(c-3\), and the clamped supply adds the mark at \(c+2\).
For \(0\le j\le m-2\) the paired site is j plus the position
of ordinary particle \(2j+1\), numbered from one, sampled
\(m-j\) sweeps after \(v\Vert1\Vert1\). The first sweep agrees
on all particles of v with a sweep of v alone. The extra particle
is strictly beyond them. Each further sweep can affect one
additional rank from the right by the
[particle rule](controlled_peak.py). Since
\(2j+1+(m-j-1)\le 2m-2\), the same sample comes from \(A v\)
after \(m-1-j\) sweeps. The smaller width parameter and the head
parity both change by one, so the bond phase agrees as well.

At time a site c supplies one to V. The vacancy at \(c+1\)
advances to \(c+2\), then exits at \(a+2\). All later exits
from V cross the final three sites in three more ticks each.
Indeed they start at least two ticks apart, and each departing
vacancy leaves a mark immediately behind it, enabling its next
move. Thus V keeps receiving ones whenever its boundary is
scheduled. This argument includes empty V at \(m=1\).

The first two exits are \(a,a+2\), as claimed. Subsequent
deletions are shifted by \(a+1\) from the code of \(A v\), and
subsequent exits by \(a+3\) from the exit list of V. Induction
on m proves the formula and equality of the list lengths.

## Every shorter packed cut

At width \(B=m+s\) from the packed m marks there are s exits
for \(1\le s\le 2m\). When \(s=1\) the only exit is at \(2m\).
Otherwise let \(n=2\lceil s/2\rceil\) and take the ordinary code
d of \(R_n\). Then
\[
       e_1=s-1,\qquad
       e_j=2m-n+d_{j+n-s}+j-1\quad(2\le j\le s).
\]

Here is the calculation using the
[diagonal and coalescence](paired-erasure-bound.md#sample-a-diagonal).
The initial wave gives the first exit for \(s\ge2\). At least j
exits have occurred exactly when mark \(m+j-1\) has at most
\(s-j\) vacancies before it. This is the diagonal test
\(x_{m+j-1}(t)\le s-j\) at row
\(2m-s-2+2j+2t\). This row is one tick after the possible crossing,
and the next update can change that mark count. For \(j\ge2\)
the test fails initially and through \(t<n/2\), by the explicit
wave and tail formulas. From then on the tested rank agrees with
the clamped end of \((0,1,\ldots,n/2-1,n)\), which also stays
at n before \(n/2\). For \(s=1,j=1\) the initial test fails
and coalescence holds from \(t=1\).

By the [folded clock](docs/notes/pulses/pulse-lift-clock.md#4-folding-the-even-sectors)
the first success at level \(s-j=n-(j+n-s)\) is at
\(2t=d_{j+n-s}-(j+n-s)+2\). Subtracting one from the sampled
row gives the formula, including the single exit for \(s=1\).

Run `python3 -m unittest test_paired_exits`. The
[tests](test_paired_exits.py) compare the [site queries](paired_exits.py)
with literal clamps and ordinary erasure on both sectors through
\(m=6\), including stalled trajectories. They check arbitrary
boundary histories for ten rows through six sites and the shorter
packed formulas through \(m=20\).
