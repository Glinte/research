# Exact Snaperz counting and the remaining bounds

The input is one length n. Let A be the ordinary left-to-right
sweep on n nonnegative occupancies of total mass n with at least j
particles in every prefix of j sites. Start at the packed root
`(n,0,...,0)`. Let p be its first positive return time. For even p,
epsilon is one if the last site is occupied halfway around the lap
and zero otherwise. For odd p it is zero. The physical pulse count is

    T = (1 + epsilon) p - n + 1.

For n at least two the parity of the number of positive last-site
visits per lap is also epsilon. [The scalar reference](snaperz.py)
implements the sweep and midpoint test. The answer has O(n) bits,
since there are fewer than 4^n Catalan rows. **An exp(o(n)) general
counter remains open.** All costs must include construction of
subproblems, tables and any intermediate trajectory data.

## Where a speedup could come from

The full row cannot repeat before the return. Smaller parts of the
row can repeat many times. Two exact algorithms exploit this.

* **Repeat a stretch of time at one site.** One site might replay
  ticks 80 through 99 while its neighbor replays ticks 35 through
  54. Check that they agree about the particles crossing their
  boundary. Compressed comparisons can check an entire stretch
  together. At the first disagreement the [site counter](local-history.md)
  calculates the next row directly and updates the histories.
  It cannot skip the return. The first site holds all n particles
  only at the packed root, and the counter never copies that value.
  The cost depends on how much new material appears on the most
  complicated individual site.
* **Reuse a group of particles.** When two neighbors are at
  least two sites apart, the groups on either side can advance
  separately until contact. The [merge counter](rank-merge.md) remembers the positions
  when groups finish joining. If the same arrangement recurs
  shifted along the row, the same computation applies again.

For a concrete example, run [Local](local_history.py) at width
21, numbering sites from zero and taking the packed start as
tick zero in inverse time. At tick 870 it proposes 61 ticks
of motion assembled from two earlier stretches.

| Sites | Earlier ticks used | New ticks verified |
|---|---|---|
| 0 through 15 | 403 through 451 | 870 through 918 |
| 16 through 20 | 550 through 598 | 870 through 918 |

These are 49 ticks. The next proposed tick fails at the join.
At time 452 the left block sees an empty site 16. At time 599
the right block has two particles there. The counter computes
tick 919 directly and finds one particle there. It goes on to
reuse 1,315 ticks in total before the first return at 1,874.
The [comparisons](local-history.md) operate on compressed
strings, so a long match can be checked in one operation on
those strings. At this small width direct simulation is faster.

### A short route from repeats to a time bound

On each edge record a one when both neighboring sites are
occupied and a zero otherwise. At each site read its two
edges together. At width 21, site 10 reads `00 01 11 10 00`
on inverse ticks 45 through 49. Count each different stretch
of length k just once at that site, however often it occurs. Divide
by k and take the largest result over sites and lengths,
calling it \(D_{\rm pair}\).

The [two-edge theorem](rank-local-pairs.md) proves that
the [support history counter](support-mirror.md) takes
polynomial work in n and \(D_{\rm pair}\). The counter
discovers the repeats itself.
The score bounds how much it will have to learn, so we
can analyze the score on the complete lap without having
to generate that lap first. Proving
\(\log D_{\rm pair}=o(n)\) would finish this approach.
The 49-tick example illustrates the copying step. The proof
that just two collision bits suffice to bound its cost also
uses the reflection symmetry of the packed lap.

### Sampling widely spaced edges

A [head repetition test](rank-mask-head.md) uses one number
per return to the section where the head is followed by
sixteen zeros. Record the head minus sixteen at each visit.
Let J be the largest number of consecutive copies of a block
in that list, ending the list at the packed return.

Sample edges at multiples of \(\lceil\sqrt n\rceil\).
At each sampled edge read its collision bits between successive
visits as one letter, keeping the whole string including its
length. Score each edge separately by the usual distinct
k-word count divided by k, now in section time. If the
maximum score and J are both subexponential, counting takes
subexponential time. A [second version](rank-mask-head.md#two-binary-comparisons-per-sampled-edge)
uses just two binary XORs per sample and one shared XOR,
all on ordinary ticks.

The reason is that two copies of a head history in a short
window can overlap at many different shifts only if the
head repeats many times. Its maximum repetition count is
exactly the larger of four and a version of J allowing one
final rise to continue. At width 63 the [section scan](rank-mask-head.md#a-smaller-exact-scan)
gives twelve on a lap of 209,109,131 ticks. Both growth
estimates are open. At the same width, edge 24 already
has [401,821 distinct strings](rank-mask-head.md#how-many-strings-occur-between-visits)
over 445,970 sections. A short bound on head repetitions
alone would leave a large cost in this test.

The [bound on consecutive visits](rank-mask-head-wedge.md)
limits the mean head to \((1+o(1))n/\log_2 n\) in every
window of \(\lfloor\log_2 n-\log_2\log_2 n\rfloor\) visits.
Windows with head sum \(n-o(n)\) occur only subexponentially
often on a packed lap. This leaves smaller heads open.

### Sparse samples in time

At sample times at most B ticks apart, record the gap to the
next sample and the mass in a spatial interval. Score each
interval separately. If the mean \(\mu\) of \(\log_2(2E)\)
satisfies \(B^2\mu=o(n)\), the [snapshot theorem](rank-block-snapshots.md)
gives subexponential counting. A [stronger version](rank-block-snapshot-rows.md)
can save a factor B by averaging at each cut first. Both
use a [bound per neighbor](rank-charge-star.md). There are
also [clipped parity tests](rank-mask-snapshots.md).

At width 63 [four visits](rank-block-snapshots.md#measurements-at-sixteen-zero-visits)
already distinguish 434,217 records on one interval. The
growth bound is open. [Gaps alone](rank-block-snapshot-gaps.md)
can miss exponential complexity with an open right boundary.

Alternatively [one bit per strip per visit](rank-mask-hash.md)
suffices if its score is subexponential for a fraction at
least \(2^{-n}\) of the stated rules. A rule reads overlapping
windows of boundary data. The [binary window bound](rank-charge-hash.md)
controls the loss even for large alphabets.
The [shorter-window test](rank-mask-hash.md#a-test-on-shorter-windows)
gives an explicit target for a \(2^{O(\sqrt n\log n)}\) count
using \(9\lceil\sqrt n\rceil\) visits per window.

### Other ways to bound the local histories

The [lag test](rank-mask-lags.md) separates the individual
mask scores from the extra cost of reading two masks together.
At each lag record how long two prefixes can agree while
still allowing all four combinations of next bits at the two
different times. With small individual scores, an exponential
joint score requires exponentially many lags with exponentially
long agreement. One can require the four witnesses to agree
on the starting row of any prescribed \(o(n)\) sites.

There is an [unconditional bound at linear time](rank-trace-capacity.md).
Even if we pool all Catalan starts and watch every site except
one interval of length at least a fixed fraction of n, the
number of different histories through Cn ticks has a strictly
smaller exponential base than the ambient row count for every
fixed C. Two boundary currents describe the interaction with
the omitted interval. The bound still allows exponential growth.
Using [two moving cuts](rank-trace-prefix.md) extends the
saving to a factor of \(\exp(n^{1-o(1)})\) for any polynomial
time horizon with the same linear hidden interval.
The [local version](rank-trace-width.md) saves
\(\exp(\Omega(m))\) for any m consecutive hidden sites and
\(O(m)\) ticks. It uses a [bound on net transport](rank-current-window.md)
at one cut. Moving u units of mass across that cut within
\(O(u)\) ticks costs a factor of \(\exp(\Omega(u))\) in
the number of possible starts, regardless of the total width.

At even widths the [entropy tradeoff](paired-critical.md)
gives a stronger statement about typical starts if the packed
period approaches the full sector rate. In that case the
history of any interval of \(o(n)\) ranks through \(O(n)\)
ticks has Shannon entropy \(o(n)\) under a uniform packed
phase. This leaves open how many rare histories occur.
For full exponential growth at even widths a separate
[attachment test](paired-launch.md) requires a ratio above
2.4069 of delayed attachments to observed shorter tapes, for
arbitrarily large shorter sizes. The ratio is taken over
distinct tapes from recursive splits on packed laps.
The [density bound](paired-launch-density.md) also forces
many splits where the same left tape admits every one of
the first K possible attachment positions, for each fixed K.
This statement extends to prescribed bounded sequences of
attachments. In fact [a single packed prefix](paired-launch-wave.md)
can realize all those choices at spatially disjoint splits
of the same starting phase. The number of phases missing
one of the choices has a strict exponential saving for fixed
parameters. This leaves open how many of the remaining phases
occur on the packed lap.

There is a [stopping test](rank-mask-transport.md) for reading
the current at an edge from a finite past of ordinary masks.
If the test needs more than T ticks, a positive pile must
have survived at least \(T-2\) steps. For a given site the
number of Catalan rows requiring more history is at most
\(C\alpha^n e^{-cT}\), with \(\alpha=4\) in general and
\(\alpha=\sqrt{27/4}\) on the even sectors. The packed lap
can be a small fraction of these sectors.
When all masks are observed for \(T+3\) ticks at even width,
the [multiplicity bound](rank-mask-fibers.md) limits the
number of compatible phases to twice the Fibonacci number
of index \(\max(1,n-\lceil T/2\rceil)\). Exponential ambiguity
requires linearly many paths surviving together.

There is a [deterministic error bound](rank-mask-errors.md)
when the decoder starts with zero excess. After T updates
all missed particles are paid for by surplus mass in disjoint
intervals of length at least \(1+\lceil T/2\rceil\).
On the infinite line this gives almost sure recovery of all
currents from the masks for a stationary law whose spatial
density is at most one almost surely. For an even packed lap
near the full sector rate, any growing number of full mask
rows already contains all but \(o(n)\) bits of the phase
entropy. This conclusion concerns all sites taken together.

We can also study [separate binary readings](rank-mask-parity.md).
For one site take the XOR of its two edge bits at three
different relative delays, for example zero, one and two.
If each of these three words at each site has subexponential
score, so do the joint edge histories. The same method
allows five separate binary readings per strip.

There is a [one-bit test on distant edges](rank-mask-xor.md)
as well. Let \(M_i(t)\) be the collision bit on edge i at
inverse tick t, with the packed root at tick zero. Score
\(M_i(t)\oplus M_j(-t)\) separately for each pair, once
with two distinct edges and once with the same edge twice.
If the average logarithm of the score is \(o(n)\) in each
case, counting takes subexponential work. Either test can
also be replaced by the ordinary XOR at distinct edges.
The [strip proof](rank-mask-bidirectional.md) can start
from either end of a time interval.

For a maximum over nearby edges one can drop reflected
readings altogether. [Ordinary unshifted XORs](rank-mask-orientation.md)
at distances **two through fourteen** suffice. Six consecutive
masks read up to a common complement can be oriented by one
final bit. This gives bounds on individual masks, and
[backward interpolation](rank-mask-interpolation.md) then
recovers adjacent pairs using ordinary joint scores at
distances two through six. Whether an average over ordinary
comparisons suffices remains open.

There is a [necessary pattern](rank-mask-passages.md) if
ordinary comparisons are simple on average but the adjacent
score is exponential. On any fixed strip width, exponentially
many disjoint windows must have **identical masks** and
currents at the middle cut that are pairwise exponentially
far apart in edit distance. This must occur at almost every
cut in an interval of linear width. Each difference follows
a pile across the strip. Exponentially many stretches must
have exponentially large least periods, even when collision
ticks are deleted. The [width 49 example](rank-mask-centered.md)
hides 52 current differences in 555 ticks, but both currents
repeat every 21 ticks there.

### Which hidden transfers matter

An [open strip](rank-mask-open.md) admits the large current
families above with simple mask histories, exact rank reflection
and zero net current. Its exterior updates are unrestricted.
Two further tests use different features of the actual paths.
Each also assumes small average log score of ordinary mask pairs.

* The [diagonal test](rank-mask-diagonals.md) keeps the minimum
  amount over \(2b+1\) successive transfers on one path. A
  descending diagonal of ordinary collision runs gives these
  amounts in the opposite direction. Even after discarding
  short paths, exponential adjacent complexity forces high
  joint scores of the minimum word and its reversal for every
  fixed b. One may discard the most common amount for each
  shape, then use [binary probes](rank-mask-lag-probes.md)
  and [one rectangle per reflection center](rank-mask-lag-centers.md).
  There is also a [sparse difference record](rank-mask-survival.md)
  common to all cuts and all radii above a given threshold.
* The [endpoint test](rank-mask-endings.md) ignores transfers
  passing all the way through a strip. For the other incoming
  paths it suffices to know where they end. The
  [conflict condition](rank-mask-conflicts.md) requires many
  windows agreeing on the boundary observations in which every
  two windows have some entry differing in **both** amount and
  last site at the same tick. Of the 52 differing amounts at
  width 49, only [26 also differ in last site](rank-mask-centered.md#where-the-incoming-paths-stop).
  A [predictor with memory](rank-mask-conflicts.md#allowing-a-predictor-with-memory)
  can choose which field to predict afresh on each entry.
  The resulting test charges its number of states, observation
  radius and total errors. It requires no prediction table as
  input to the counter.

A [test on one ordinary mask](rank-mask-powers.md#a-test-on-one-ordinary-mask)
uses the run lengths themselves, still assuming small average
log score of ordinary pairs. Exponential adjacent complexity
requires long intervals where the lengths of the gaps between
collision runs repeat exactly while the collision lengths
keep breaking the pattern. In the stronger version the same
must happen in [both directions at once](rank-mask-powers.md#simultaneous-breaks-and-the-open-examples)
in exponentially many disjoint intervals, with nearby path
endings. The [scanner](rank-mask-powers.md#exact-measurements)
tests the one-direction condition and
[simultaneous failures](rank-mask-powers.md#scanning-simultaneous-failures)
without the ending requirement.

The two boundaries of a strip must also admit
[the same elapsed time](rank-mask-synchrony.md) for all
the shifts between the aligned windows. Either the two
lists of shifts in zero indices are exactly proportional
or the product of their local periods has a stronger bound.
For paths crossing a strip, [missing intersections](rank-mask-incidence.md)
in the two time directions bound changes in transferred amounts.
On the ordinary clock the same growth hypotheses force a
[common period at both ends](rank-mask-exterior.md) of
the full row. An entire linear number of piles at each end
must repeat together exponentially many times. The proof
can also use comparisons against just eight chosen edges.

Two examples show why the extra requirements matter. An
[open seven-site strip](rank-mask-device.md) can have
exponential predictor cost and many simultaneous conflicts.
It allows only linearly many disjoint intervals with the
two period failures on the indicated cuts. A different
[pair of pulse periods](rank-mask-lag-open.md) gives exponential
reflected scores. A [sparser construction](rank-mask-lag-shifts.md)
keeps that separation even if the ordinary observations use
any prescribed subexponential number of simultaneous time
shifts. Its paths traverse the rigid interior without ending.
Both constructions leave exterior updates free.

### Further ordinary comparisons

One can also skip distance two at both parities. The
[branch count](rank-mask-branching.md) uses ordinary
unshifted XORs at distances **three through twenty-two**.
It counts the first disagreements of histories read backward.
Each disagreement away from the boundary forces another
nearby one, and their projections bound the number of
possible common histories. This gives a sufficient test
without having to decode every missing bit in isolation.
On general paired rows that second disagreement can be
[the only additional one](rank-mask-localized.md) for
linearly many ticks in both directions around the event.

For comparison, directly filling two missing masks at even
width leaves [one bit at certain births](rank-mask-two-holes.md).
The [later discharge test](rank-mask-relay.md) resolves all
but 86 of 60,922 such candidates at width 50. Two width 36
sector rows show that a residual bit can differ even with
22 identical ticks on the four observed masks.

### A route through three occupied sites

Give site i a bit \(T_i(t)\) when it and both neighbors
are occupied. The [triple test](rank-triple-xor.md)
works at both parities. It suffices that the two separate
binary words
\[
             T_i(t)\oplus T_j(t),\qquad T_i(t)\oplus T_j(-t)
\]
have average log-score \(o(n)\) over distinct pairs. At a
chosen scale m, the reflected comparison is needed only at
distances m and \(2m+9\).

The [mixed test](rank-triple-backward.md) uses just one
distance m for reflected comparisons. Take ordinary XORs
between collision masks and compare \(M_i(t)\) with
\(T_{i+m}(-t)\) by XOR. It suffices that the two kinds
of words have sublinear average log-score over the pairs
as in that test. The proof replays a strip backwards from
changes in the mass at its right cut plus an adjustment
that vanishes when the receiving site is empty.

The triple tells us when a collision continues on the next
tick. At the left boundary of a strip, one triple and its
reflection give the changes of the mass before that site
plus its occupancy bit. A [counter](rank-triple-stream.md)
passes these changes to the next site using just its ordinary
triple. Omitting the counter's initial state can affect at
most three output ticks, and width 27 attains three.
[Four consecutive cuts](rank-triple-predict.md) now determine
the physical boundary mass given initial values. Two suffice
at even widths. A single ordinary triple at the other end
then completes the strip.

For arbitrarily wide even strips, errors in the entering
changes [do not grow](rank-triple-chain.md) in total absolute
value when the intervening triples agree and time parities
match. A [shortest path calculation](rank-triple-min-plus.md)
also bounds the factor score after adjoining the exit changes.
With fixed inputs, [prefix minima](rank-triple-gates.md) give
at most \(n(b-a)\) exceptional ticks for cuts a through b. Outside
that common set all rows give the same exit changes. At odd
widths the same calculation can use an extra bit for an
isolated occupied pair. A [width-25 example](rank-triple-gate-obstruction.md)
needs opposite choices of a path edge despite five identical
rows of triple readings.

### A route through charges at births

When an empty site receives h particles, count the b ticks
in that occupied run on which the left neighbor is present.
Record the signed charge \(b-h\) on the transition into the
run and zero otherwise. A zero can hide the entire run.

The [seven-site theorem](rank-clock-charges.md) recovers the
mass to the left of a cut from the charges on that site and
the six sites just before it, together with a single initial
state. It works across arbitrarily many charges. The
[decoder](rank_charge_decode.py) does this directly on
compressed words. When the charges vanish, a simpler
[predictor](rank-clock-predict.md) works through both ends
of the interval.

For a strip add just the charge at its right boundary.
[These eight histories together](rank-charge-bands.md#a-strip-costs-eight-charge-words)
and the starting piles suffice to replay the strip. A cover
by strips of width \(o(n)\) with subexponential joint scores
of their respective inputs would give a subexponential counter.
The counter itself takes only n.

**One number per pair suffices.** Choose two distinct
receiving sites i and j uniformly. Score the word of sums
\(u_i+u_j\) over all lengths. If the average logarithm
of this score is \(o(n)\), the counter takes subexponential
work. This allows every pair at distance \(o(n)\) to be
exceptional. The [sum theorem](rank-charge-sums.md) allows
any comparison where either charge and the result determine
the other charge. For [differences](rank-charge-differences.md)
only a bounded number of distances need testing at one scale.

The proof uses [two ways of enclosing each site](rank-charge-pairs.md).
Either strip suffices to replay it, so we can restrict
attention to pairs taken from different strips. Near the head,
one initial prefix forces a known zero charge in each adjacent
pair at the first disagreement. This lets us undo the sums.
For [arbitrary words](rank-sum-words.md) every pair sum can
have bounded score while each individual score is exponential.
On a [suffix with an external input](rank-charge-strip.md)
every individual charge score can be bounded while all seven
output collision scores are exponential.

**We can also omit every negative birth.** Write
\(B_i=\max(0,u_i)\) and \(\bar B_i(t)=B_i(-1-t)\).
The [reflected clock](rank-birth-positive.md) uses positive
births to detect decreases at the ends of runs. A
[seven-site proof](rank-birth-mixed.md) shows that the later
timing of these decreases still permits replay. It suffices
that each of the [two differences](rank-birth-differences.md)
\(B_i-B_j\) and \(B_i-\bar B_j\) have average log-score
\(o(n)\) over distinct pairs. Each is scored separately.
Two neighboring sites cannot both receive particles on one
tick. This identifies the missing absolute level when only
differences are available.

Alternatively, mark only the [last \(b-h\) collisions](rank-birth-tail.md)
when \(b>h\). This [binary test](rank-birth-xor.md) needs two
XOR scores per pair at even widths and a third with a single
directed lag at odd widths. The marks close exactly the
[particle excursions](rank-birth-excursions.md) across the cut
that include a vacancy at the receiving site. Erasing only
the shortest returning excursion at each birth gives the
triple test above. The proof also allows intermediate choices.
The [density bound](rank-birth-density.md) limits positive
births to \(np/10\) per lap and \(3np/52\) at even widths.
[Following a marked rank](rank-birth-weight.md) to the right
eventually finds an unmarked return in an episode with a wait.
Different starting cuts can share that return.

The [reset argument](rank-charge-reset.md) also gives an
unconditional restriction on long stretches without repeated
rows. On an exponentially long stretch, a
[band of linear width](rank-charge-periods.md) must contain
a charge word of exponentially large least period in every
twelve consecutive sites. A long period by itself says little
about the number of different short patterns.
At both ends of a lap the [first three charges](rank-duration-charges.md)
are within fixed distances of the ramps for every site through
\(n-15\), for \(n\ge64\). Site 48 has a particularly long
gap of 366,637 uncharged transitions after its first charge.

On stretches of \(2n\) transitions the growth question
[reduces to a single bit](rank-charge-bands.md) recording
whether one particular nonzero charge occurred at a site.
It suffices to handle [each fixed positive value](rank-birth-differences.md#short-factors-need-only-positive-indicators)
separately as n increases. Exponential growth would force linearly many
sites to exhibit different timings of small charges on the
same exponentially many stretches. Both this short bound
and the longer history bound remain open.

For example, at width 43 the [first seven charge histories](rank-charge-spectrum.md)
together score 167 through length 86 and peak above 649 at
length 2,783. The [first sixteen sites](rank-charge-head.md)
reduce to the excess in the head pile at visits to the
sixteen-zero section. At [site seventeen](rank-charge-seventeen.md)
a fixed number of extra collision bits per visit suffices.
With at least 64 zeros after the head, a visit
[forces the next 935 section masks](rank-section-restarts.md)
and the 935 neighboring visit records on each side.
Skipping the nested repetitions changes the factor score
of the decorated visits by at most a polynomial factor.
The [section count](rank-section-capacity.md) bounds the
number of simultaneous k-words through site seventeen by
\(\operatorname{poly}(n)1.252410^k\) at even widths and
\(\operatorname{poly}(n)1.429685^k\) in general. Across
different starting rows both rates are nearly attained.
On the packed lap at width 43 the [positive difference](rank-charge-spectrum.md#comparing-positive-birth-differences)
with site one has 4,281 distinct 86-tick words at site
sixteen and 1,942,978 at site seventeen.

The [cross-width filter](rank-section-filters.md) replaces
matches to earlier section openings and removes forced margins.
A subexponential bound on the resulting factor scores is
equivalent to one on the unfiltered packed section scores.
The dictionaries use only smaller packed widths.
Alternatively count [new cycles](rank-section-cycles.md)
in the graph of possible left and right neighbors of each
section word. The total over all lengths and widths through
n is polynomial in n and the largest section score, and
bounds that score up to an additive n.
For any sublinear prefix, two consecutive section rows with a
sublinear number of piles retained determine the intervening
prefix history.

The [open prefix construction](rank-section-root.md) tests
how much the actual right boundary matters. Even a single
63-site prefix returning through all ones with every packed
rank reflection can have exponentially many site-17 patterns
if given a free input bit at its right edge. [The same obstruction](rank-triple-section.md)
holds for the triples and survives every choice of erasures
at the pair 16,17. This supplies no such lower bound on
an actual packed lap.

A [125-site example](rank-section-connector.md) respects the
first 935 compulsory section masks. At large even widths its
first site-17 disagreement at tick 439,354 is as early as the
native pair rules permit for 64 through 125 retained sites.

### What the physical suffix forces on binary section gaps

On certain stretches of 468-tick sections the vacancies at
site 17 have two possible spacings after a fixed adjustment
at the join. Following their discharges to the right costs
[a known amount of mass](rank-section-current.md). With only
one discharge per occupied run, this gives a delay s of at
most \(n-17\) in gap entries. When both endpoint gaps are
short, [every sufficiently long stretch](rank-section-binary.md)
has identical sections.

With [free endpoints](rank-section-endpoints.md), even the
same delay can permit exponentially many choices. For gaps
of three and four the [next support test](rank-section-endpoints-physical.md)
still forces a period of at most linear length on long
physical stretches. For gaps of four and six,
[different Catalan starts](rank-section-carry.md) can encode
arbitrary choices at delay thirteen using width proportional
to the duration.

To sustain this last construction periodically, the suffix
must allow [extra discharges](rank-section-second-stop.md).
For [opposite double discharges](rank-section-double.md)
separated by sole discharges, the two endpoint counts
either both equal two or both exceed two. In the first
case there is at most one intervening sole discharge.
A [second comparison](rank-section-links.md) restricts how
the shortest pairs can follow each other. Periodic closure
with extra discharges remains open.

Two conditional algorithms work directly on compressed lists
of section data. Both decide whether the given block can
repeat under the delay equation and find the exact period
in copies of the block.

| Supplied data per section | Bound on the additional period |
|---|---|
| [Number of gaps](rank-section-linear.md) | [\(\exp(O(\sqrt{s\log(2s)}))\)](rank-section-lift.md) |
| [First and last gap](rank-section-tape.md) | At most s |

These periods describe gap words. We still need to control
the supplied data and the sections outside these families
on the packed lap.

### A route through a partition of the row

Divide the row into m nearly equal blocks. For each block
record its total particle count at each tick. Count distinct
stretches of length k and divide by k, then maximize over k.
It suffices to show that **for each fixed m**, the m
individual scores grow subexponentially with n. We can
even restrict m to powers of two.

The [first disagreement bound](rank-block-breaks.md)
starts with a known complexity bound for the mass before
a block. The ordinary block total lets us carry that bound
to the next cut. The proof counts histories that have
more than one continuation. It uses reflection to show that
when two histories first disagree, a second reading must
show the disagreement within n ticks.

Start at the empty prefix and repeat this step m times.
Only after reaching a chosen block do we pay for its
possible starting piles. Their cost in bits is
\(O(n\log(2m)/m)\) for fixed m and large n. Taking m
arbitrarily large makes this contribution arbitrarily small
relative to n. The [path bound](rank-block-paths.md)
gives the details and allows a different delay at each cut.
For partitions with many blocks an
[additive bound](rank-block-cycles.md) counts the extra
cost of carrying a branch more than once.

This leaves the growth of the ordinary scores open. A
[six-site example with open boundaries](rank-block-strip.md)
shows why the starting boundary matters. A four-site block
there has a simple total throughout the cycle, even though
its first pile has exponentially many patterns. Even the
[extra cost of repeated branches](rank-block-cycle-strip.md)
can be exponential in both directions on an open strip.
That construction fails when extended one site farther.

### A route through typical groups of sites

Take an interval of neighboring sites and write down just its
particle total at each tick. Use the same score, counting
distinct stretches of length k and dividing by k. For every
fixed positive c, suppose the fraction of intervals scoring
above \(\exp(cn)\) tends to zero. The [interval mass theorem](rank-block-mass.md)
shows that this alone gives subexponential counting at all
widths.

The reason is conservation. Split a short block in half.
The [addition theorem](additive-history.md) lets us combine
the histories of the two halves cheaply if those histories
and their sum all compress well. The starting piles give
the flow across the middle. Changes to the two totals then
give the two exterior flows, so we can replay the entire
block. There are only subexponentially many possible starting
lists on a block of sublinear width. An unusually complicated
site would therefore force complicated totals in many
overlapping blocks. Proving the required frequency bound
remains open.

We can also work around one site at a time. Pick two cuts
on each side and measure the four intervals that cross
the site. If all four totals compress well, the
[four-interval theorem](rank-block-shifts.md) controls the
site. Conversely an exponential score at one site forces
exponential scores on almost all nearby crossing intervals.
This remains true [with short time delays](rank-block-grid-shifts.md)
between the observations at the two ends.
In fact, [one length and one set of starting ticks](rank-block-frequency.md)
witness the complexity together. At each of these starts,
for each crossing interval in two nearby bands, all but at
most two delays give a pattern that occurs nowhere near
any other chosen start on any of the sampled intervals or
delays.

For just one block, [three different delays](rank-block-grid.md)
can recover the two boundary histories. Another test uses
the [total and its reflection](rank-block-reflection.md)
read together. On blocks of width \(o(\sqrt n)\), this pair
has subexponential score exactly when the full list of
piles in the block does. A [vacancy bound](rank-block-runs.md)
limits how many different departure times the replay needs
to remember at the start.

For a partition of the row we can use **any maximum block
width of \(o(n)\)**. At a given tick, among K neighboring
blocks at least one contains at most \(n/K\) particles.
We can [start the replay there](rank-block-anchor.md) and
add the intervening totals to recover a short history at
the desired boundary. This controls the cost of starting
each long replay. The remaining question is whether the
largest score of a block total read jointly with its
reflection grows subexponentially for some such partition.
The site counter needs only n as input.
When using [two neighboring blocks](rank-block-mixed.md)
we can also read one total in each time direction and
recover both blocks given a short history at their shared cut
and their starting piles.

### What the current counter has to prove

The [all-width counter](rank-flux-visible.md) splits a site's
history further. It keeps a tick record and three shorter
lists giving arriving piles, transfers and the ends of
occupied runs. A long stretch may recur on each list at a
different earlier position. The counter learns these repeats
as it goes. It checks a proposed copy before advancing the
clock by its length. At width 21 this version computed 737
ticks directly and copied 1,137, with a longest copy of
73 ticks. It recovered the same period of 1,874 and the
physical count of 3,728 pulses.

Here is the longest copy in ordinary particle counts.
For each of the 73 rows from tick 1,680 through 1,752,
take the first 16 sites from a row 936 ticks earlier
and the last five from a row 1,400 ticks earlier.

| Sites | Earlier rows that give the same piles |
|---|---|
| 0 through 15 | 744 through 816 |
| 16 through 20 | 280 through 352 |

Neither earlier row gives the entire new row. In fact
this split works for 172 rows. The counter discovers
shorter copies on its own separate lists. The
[replay test](test_rank_visible.py) checks the split
and assembles the 73-tick extension on every list
from pieces already available at tick 1,680.

Why should this help? One collision record gives the lengths
of the final parts of occupied runs. A symmetry of the packed
lap gives the arriving piles from those same lengths in
reverse order. The proof uses this symmetry to bound how many
new patterns the counter has to learn. The checks themselves
use the local update rules, so a wrong prediction cannot
change the answer.

The simplest target for a proof is now **one number D**.
At each edge write 1 when both ends are occupied and 0
otherwise. Call an episode visible if the receiving site
starts with more than one particle or its right neighbor is
occupied at that moment. On the first 1 of each run,
[record two bits](rank-flux-tokens.md). The first records
whether that neighbor was occupied at the start. The
second records whether the episode was visible and
discharged more than once. No separate mark is needed
for a lone particle that waits silently. Put
\[
 D(n)=\max_{\text{edges }e,\ k\ge1}
 \frac{\#\{\text{distinct length-}k\text{ stretches on edge }e\}}{k},
\]
with a minimum of one and no wrapping around the return.
Dividing by k allows for the k possible positions of a
join in a stretch. For example, a history consisting of
two constant runs has at most \(k+1\) different stretches
of length k, however long those runs are.

The counter takes \(\operatorname{poly}(n,D(n))\) bit
operations. **D is a way to analyze the counter.** It
starts with n alone and never needs to simulate the lap
first to discover D. A proof that \(D(n)=\exp(o(n))\)
would suffice even if the period itself is exponential.
The [measurements](local-history-measure.md#erasing-silent-waits)
also give a lower bound on D by erasing both bits. For
example, at width 43 the plain score already exceeds 30,000.
We have no general subexponential bound on either score.

### Checking nearby repetitions

We can sometimes forget whether a site discharged once
or several times. Use the same score with [labels E](rank-flux-tokens.md#results)
that describe the duration of a visible episode in the two
directions of time. These labels suffice for the repeated
pieces that the counter tries to copy. One check still
involves both the wait until the first collision and the
multiple-discharge flag. They come from different histories,
so checking every combination could be expensive.

For this check, compare the schedules of visible episodes.
Two entries d places apart are linked if they have identical
surroundings out to distance \(Ld\) on both sides. Include
the episode index modulo four in each entry. In each group
connected by links, ask whether the wait is constant or the
relevant discharge flag is constant. Either one suffices,
and different groups can use different answers.

With L the least scale where this works at every site, the
[alignment theorem](rank-product-alignment.md#counting-the-packed-period)
gives deterministic \(\operatorname{poly}(n,E,L)\) work
from n alone. The comparison runs on compressed pieces
without building the groups. We found \(L=1\) at [59 widths](rank-product-alignment-census.md)
including every width through 48. A proof still has to
control both E and L as n grows.

### What if only a few stretches are hard to check?

The [window counter](rank-product-windows.md) lets each
stretch pass a separate test. It can use short periods,
align nearby repetitions using either of two schedules
or reuse a previously checked pair of inputs. A stretch
that still resists verification gets split in half. This
matters when a few exceptions would otherwise force
the whole lap to use a large scale.

There are two checks across a boundary. If an isolated
particle occupied a gap, the site on the right must be
empty at the start of the next visible episode.
The other check verifies how many particles crossed on
the last transfer. Each involves two records that may
have been copied from different times.

Write F for the [prediction score](rank-flux-erasure.md).
For a trial scale L, count distinct pairs of input patterns
on stretches still difficult for one check, divide by the
stretch length and maximize over powers of two, sites and
checks. Call the result \(R_L\), with a minimum of one.
The work is polynomial in \(n,F,L,R_L\), **including
discovery of the copies from n alone**. Proving F and the
least L with \(R_L\le L\) subexponential would suffice.

* **Prediction.** We can [separate the wait lengths](rank-flux-erasure-split.md)
  from the collisions. On each edge mark the first tick of
  each collision run with two bits. Did the receiver wait
  before the first hit? Was its episode visible and longer
  than one tick? At even widths both bits follow from the
  run length. Separately keep just the [positive waits
  on visible episodes](rank-wait-positive.md), with one
  integer per wait. Bounding both
  [pattern scores](local-history-measure.md#separating-the-wait-list)
  suffices for F. A [rounded gap test](rank-wait-rounded.md)
  allows some silent waits to go unmarked, at the cost of
  labeling certain one-tick gaps and transfers.
  Alternatively keep [two unmarked numerical lists](rank-wait-two-lengths.md)
  of wait lengths and occupied durations, including zero
  waits. Then only a subset of single-hit collisions needs
  a mark. At even widths no marks remain in this version.
  At all widths [two inter-drop counts](rank-hit-counts.md)
  and site support also suffice. A [ten-site open strip](rank-hit-counts-strip.md)
  shows how the missing marks can carry information even
  when the unmarked records are simple.
* **Verification.** At [59 sampled widths](rank-product-windows.md#measurements-and-checks),
  including all widths through 48, both checks passed with
  \(R_{16}=1\). On some stretches the hidden discharge
  pattern has a [quadratic period bound](rank-schedule-period.md).
  Other [chains of episodes](rank-schedule-period-chains.md)
  can share one or two discharge marks even across long gaps.
  If prediction stays subexponential and the required scale
  grows exponentially, then [many different shifts](rank-window-delays.md)
  must preserve both schedules and the number of particles
  to the left on the same stretch. The final transfer amount
  can still shift separately. A [further argument](rank-window-correction.md)
  removes that shift by charging only changes in waits on
  multiple discharges within a repeated schedule. Neither
  growth bound is proved.
  The [nested repetition test](rank-power-windows.md) can
  group episodes by the timing fields common to both
  schedules. In each group only the two product operands
  need repetition bounds. The [summands](rank-power-sum.md)
  can have arbitrary patterns in their separate grammars.

### Can prediction use the collision masks alone?

There are now two ways to dispense with the wait list
under additional conditions. Neither requires guessing
the waits. The first uses [the spacing between successive
ends of long episodes](rank-wait-sender.md). Two adjacent
edges observe the same spacing. If the waits introduce
exponential complexity while the masks stay small, one
stretch must allow [many different shifts](rank-wait-sender.md#counting-shifts-on-one-stretch)
of the two readings, even after imposing the particle
transfer rules.

The second uses [the masks in both directions](rank-wait-context.md).
The two readings agree on much of the episode structure.
For each block, the outgoing edge supplies a list of
gaps and durations, with one optional entry. The issue
is whether the list boundaries can be recovered while
keeping the histories compressed. A [prefix code argument](rank-prefix-code.md)
shows that it suffices to recognize the optional entry
from a short neighborhood. Looking one step to either
side on each list resolved all 568 ambiguous patterns at
[44 widths](rank-wait-context.md#measurements), including
every width from 2 through 43. The asymptotic question
can be restricted further to [two long repetitions of
the same pattern](rank-wait-powers.md).

There is a [test using one marked mask](rank-wait-phases.md#a-test-using-only-one-marked-mask)
and its reversal. Among occurrences with matching surroundings
count the different ways the optional entries appear on
each list. Only the smaller count matters. With surroundings
nine times the central length, the maximum was one through
width 40 and three at width 42.

At odd widths the two marks themselves can be read from
[nearby ends of collision runs](rank-mask-marks.md).
The wait test looks two ticks earlier and two edges to the
left. The visibility test looks at the edge immediately to
the right. The [ambiguity bound](rank-mask-ambiguity.md)
charges positions where repeated stretches of plain masks
leave these answers uncertain. This still requires a bound
on the plain masks themselves.

### Separating the gap check

Another sufficient route trades some labels for
[two quantities](local-history-measure.md#marked-masks-and-retained-gaps-at-every-width).
On each edge count distinct stretches of k collision bits
with a few events marked, then divide by k. Do the same on
a shorter list of gaps. Its two bits record whether a particle
waited silently and whether an earlier transfer would have
made that impossible. Maximize each score over edges and k.
The total work is also polynomial in n and these two maxima,
including finding and verifying the copies.

### Other ways to bound the cost

The [two-bit bound](#two-collision-bits-per-site-suffice-at-every-width)
below uses a variant that predicts occupancy and checks transfers
with the help of reflection. The key question is how often the
counter needs genuinely new pieces as the width grows.

Particle groups can help bound the cost of copying. Inside
a long gap a site reads from just one group. Repeated group
histories can therefore explain many stretches of the site's
history at once. The [finite recursion](rank-gap-finite.md) and
[individual period test](rank-gap-escape.md) make this precise.
The unresolved step is to bound the number of different histories
encountered on the orbit from the packed start.

A [joint test](rank-gap-phrases.md) uses both ideas. At a fixed
site end a phrase as soon as its nonconstant support word is
new anywhere on the lap so far. A phrase belongs to a group of
particles. When that group next meets a neighbor, the resulting
interaction must itself be new. This lets us keep just the
branches producing new phrases for that site. At width 69 at
most 3116 of 969867 interaction types survive for any one site.

Two bounds together would suffice. Inside one isolated group,
bound the number of disjoint blocks of phrases in which every
internal cut meets. Also bound how many times the same kind of
split at [two nearby cuts](rank-gap-phrases.md#a-single-rectangle-and-two-cuts-near-its-right-edge)
recurs with many new phrases on both branches. The first score
reaches 619 at width 39. The second never exceeds one through
width 42 or at widths 50 and 69. It [reaches four](rank-gap-forks.md)
at width 49, with two occurrences before the midpoint. The
general growth of both scores is open.

A [single test on repeated meetings](rank-rate.md) also works.
Look for m disjoint stretches at one site, each split into two
parts in which exactly the same group of particles connects.
Each part must supply at least mk new length-k words, all
distinct across the 2m parts. Use one power of two k ≥ 2 and
one group throughout. The parts can share up to the square
root of k ticks, outside the counted words, with the same
overlap length in every pair. If H is the largest such m,
the log of the support factor ratio differs from
twice the log of H by at most O(√(n log n)). Bounding H
subexponentially is equivalent to the desired support bound.
The first-occurrence version reaches 22 at width 31.

A [more restrictive test](rank-spread-pairs.md) asks for the
repeated meetings inside one isolated trajectory. The participating
particles must cover nearly the same sites each time, leaving a
short periodic group on the right. Exponential support complexity
would force many such meetings at multiple scales in the same
interval, each contributing fresh words.

The [tree bound](rank-spread-tree.md) strengthens this to a
binary tree of nested meetings. At each split two stretches
visit the very same sites and involve the very same particles.
Exponential complexity would require linearly many levels
with matching ranges across each level. Even a growing subtree
where all omitted particles share a [common short period](rank-spread-period.md)
would be necessary. At width 37 a three-level example has the
last three particles repeating every five ticks below the root.

Two more conditions would have to hold on the same packed lap.
At [two times a fixed delay apart](rank-spread-visit.md),
every combination of two pile sizes at each of linearly many
sites must occur in each of exponentially many disjoint
intervals. The strip between the samples must repeatedly
carry particles in both directions. Also, across many trees,
either the [omitted particles](rank-spread-tail.md) share one
periodic motion through a growing number of levels or many
disjoint short strips realize independent binary choices of
motion.

## Two collision bits per site suffice at every width

At each tick, write one bit on each edge. It is one precisely
when both ends are occupied. Each site reads its left and right
bits **together**, giving a history with four possible letters.
Keep the initial root, omit its return and use zero outside the
row. Read time in inverse sweep order.

For each site and length k, count how many different k-tick
windows occur in that history, without wrapping. Divide by k
and take the maximum over sites and lengths, with a minimum
of one. Call this ratio \(D_{\rm pair}\). The [two-mask theorem](rank-local-pairs.md)
gives **deterministic polynomial bit work** in n and \(D_{\rm pair}\)
for the period and pulse count. A proof that
\(D_{\rm pair}=\exp(o(n))\) would settle the counting problem.

The [algorithm](support-mirror.md#discovery-and-cost) starts
from n alone. It predicts which sites are occupied by copying
previous stretches, using different starting times at different
sites. It also checks a reflected version of the same motion
that reveals the sizes of particle transfers. It verifies
whole stretches on compressed strings, shortens a prediction
when it fails and stops at the first return. The collision
histories serve to bound the work. We never need to enumerate
the lap to supply them.

Why do the bits suffice? Two zeros could mean an empty site
or a particle waiting between empty neighbors. Group collisions
into runs. The [neighboring edge](rank-gain.md) and a
[reflection of the lap](rank-gap-odd.md) give two ways to infer
the missing transfers, each needing only one bit at the end
of a block. The [alignment argument](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
shows that combining the records costs only a polynomial.
If the same blocks match at many offsets, their shared fields
repeat periodically, and the original pair record limits how
many different relative positions those periods can have.
This removes the extra [ambiguity score](rank-ambiguity.md)
and [isolated waits](rank-isolated.md) from the bound at odd
widths. At even widths a [local rule](rank-gap-signal.md#even-widths-need-just-the-two-masks)
already suffices.

At width 69, [all sites and lengths](rank-local-pairs.md#measuring-the-remaining-parameter)
give \(D_{\rm pair}\) below 7934 on a lap of 1,125,011 ticks. At
width 43 it exceeds 37,000. These measurements leave the growth
rate open.

It also suffices to read the two edges in [opposite
directions](rank-clock-opposite.md). Pair the left bit at t
with the right bit at \(-t\) around the packed root. The
resulting ratio V bounds the four readings of both edges
in both directions up to a polynomial in n and V. The key
is that the first left collision, shifted by a known mass,
lands **inside** the corresponding reflected occupied run.
Its distance from the end gives the arrival amount.

### Can we bound each edge independently?

Let E be the same ratio for one edge at a time. Two simple
histories can become complicated together if the same two
patterns recur at many different **timing offsets**. The
[offset test](rank-offsets.md) makes this precise. Choose one
pattern per edge. Count the different small offsets at which
they occur together, requiring the surrounding histories to
match too. Ignore copies with another identical pattern very
close by. The maximum is at most two through width 42 and
reaches three at width 45. A subexponential bound on this
maximum and on E would suffice.

We can restrict the test to [visible drops](rank-offset-drops.md),
where one occupied site empties just after a collision on
its right. Three close offsets force more visible drops at
short intervals. At even widths each offset difference is
a period of the drop pattern in the middle of the window.

There are now two possibilities for exponential growth of
the pair ratio. An individual edge could have exponential
complexity. Otherwise one fixed pair of patterns must meet
at exponentially many offsets on **both sides of every split**
in the tree above. [Both cases](rank-offset-forest.md) force
exponentially many disjoint trees of logarithmic height with
matching motion of the omitted particles. Neither case has
been ruled out on packed laps.

### At even widths a few marked collisions suffice

The [positive counter](rank-positive.md) uses each edge
separately. Select occupied runs that start with an empty
left neighbor. On the first collision with that neighbor
mark the following records where applicable.

* Mark the right edge if the site discharges only once.
* Mark the left edge if the preceding run was also selected
  and the right neighbor was occupied at the new run's start.

Each mark lands on a one. Measure the two markings on
separate copies of an edge. With \(D_+\) the largest ratio
on these records, work is polynomial in n and \(D_+\).
Reflection recovers the omitted marks on runs with multiple
discharges. An [eleven-site construction](rank-positive-strip.md)
has simple marked histories and exponentially complicated
adjacent pairs. Its left boundary prevents extension to a
packed lap.

The [singleton counter](rank-singletons.md) can omit the
left marking if one more check is cheap. After each selected
run, look for a group of one-tick piles that send nothing.
Such a group cannot occur if the right neighbor stays
occupied across the gap. This gives one pair of binary
lists per site. Both read the same backwards and forwards
apart from their final letters. Only windows resisting the
[arithmetic overlap test](rank-disjoint.md) enter the extra
cost.

This check has an [exact physical interpretation](rank-silent-splice.md).
When the visible runs, their starting piles and the mass on
the left agree, the check decides whether we can exchange
the two sides of the row. The same exchange works in the
reflected motion.

Here are [complete-lap measurements](local-history-measure.md#collision-masks-and-episode-lists-on-a-complete-lap)
rounded to the nearest integer. E uses a single unmarked
edge. \(E_s\) keeps only the right marking. The final column
counts **all** windows of the two gap bits, giving an upper
bound before the arithmetic test. Dashes mark results limited
to even widths.

| Width | E | \(D_{\rm pair}\) | V | \(D_+\) | \(E_s\) | Gap pair |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 20 | 24 | 44 | — | — | — |
| 31 | 1096 | 1352 | 2022 | — | — | — |
| 36 | 138 | 166 | 264 | 143 | 140 | 32 |
| 39 | 9621 | 12076 | 19388 | — | — | — |
| 42 | 1900 | 2361 | 3749 | 2019 | 1961 | 323 |
| 50 | 3340 | 4150 | 7410 | 3559 | 3442 | 549 |

These are sufficient conditions. The growth rates on the
packed laps remain open.

### Counting only runs that affect the next site

The [visible episode counter](rank-visible.md) uses just the
left collision history with a bit recording whether each
arriving pile exceeds one. Much of that bit is already
implied by the collisions. At width 36 [two local rules](rank-visible.md#deleting-marks-using-only-a)
leave 659 marks among 159,952 occupied runs. Write \(E_v\)
for the maximum ratio over these individually marked
histories, using the original 2,309 marks or the reduced
set for a polynomially equivalent bound.

The right neighbor sees every run except a single particle
that stays for one tick and sends nothing. Compare the
lengths of the visible runs with their lengths in the
reflected motion. The two remaining tests have a simple
[exchange rule](rank-visible-splice.md). Take the left side
of one stretch and the right side of another with matching
lengths and boundary mass.

* In the gap between visible runs, a one-tick pile on the
  left cannot face an occupied neighbor on the right.
* When the run on the right discharges more than once, the
  two stretches must agree on when the first left collision
  occurs within that run.

The work is polynomial in n, \(E_v\) and the number of
different delays passing both tests on one stretch with
varying patterns. The counter can also handle some large
delay counts by arithmetic. On [two open strips](rank-sole-strip.md)
the earlier right marking is exponentially costly and the
new arithmetic tests stay easy. At width 28 the counter
reuses 4,770 of 7,520 ticks and recovers 7,493 pulses.
Direct simulation is faster on these samples.

There is a second way to supply the prediction bound.
[Flag a run](rank-multiple.md) on the left collision
history if it discharges more than once. The right
collision history sees every such run and misses some
one-tick runs. Between consecutive flags the reflected
history can locate all the longer runs except possibly
the very first one. [Three successive additions](additive-layers.md)
resolve that ambiguity and recover the original marks.
The resulting bound is polynomial in n, the largest
individually flagged ratio and the cost parameter for
the binary gap test. The full flags also settle the
last-discharge test. [Removing interior flags](local-history-measure.md#multiple-discharges)
preserves the prediction bound but raised the largest
ratio slightly on all six samples.

The [all-width version](rank-flux-visible.md) also handles
a lone particle waiting with neither neighbor present.
Mark the start of each such wait and classify the first
left collision of other runs that begin without a left
neighbor. The verifier can now [restrict the gap check](rank-multiple-gaps.md)
to consecutive visible runs that **both** discharge more
than once. At width 26 this leaves 3,628 of 11,850 adjacent
pairs. The [individual marked ratio](local-history-measure.md#marked-masks-and-retained-gaps-at-every-width)
exceeded the remaining gap ratio in all eight samples.
There is a reason to use the packed boundaries in trying
to prove a bound. On [eleven open sites](rank-gap-strip.md)
the gap scanners can require exponential scale even with
bounded individual ratios.

We can [move the wait mark](rank-flux-waits.md) to the
first hit even when the particle waited thousands of ticks.
To get the [earlier score B](local-history-measure.md#first-hit-labels), mark whether the right
neighbor was present at the start of each occupied run that
discharges multiple times. This tells us which gaps
carry transfers. A [block reconstruction](rank-flux-blocks.md)
allows us to omit a different label on long collision runs.
[Short gaps and known transfers](rank-flux-sole.md) remove
more labels. On [open strips](rank-flux-separation.md) B
can be exponentially smaller than the neighboring pair
score or exponentially larger than both separate scores.
The [two readings of the empty gaps](rank-flux-tokens.md)
allow us to erase all silent wait marks. Before using
the alignment test we can also [keep extra discharge flags
only where both readings vary](rank-flux-multi.md).
At even widths [two sites to the right](rank-gap-return.md)
sometimes determine the gap outcome, with a specific
limit to that rule on the packed lap at width 60.

With the original marking, the last-discharge check
can now charge [only difficult factors of one pair](rank-product-sum.md#application-to-visible-episodes).
On each visible run read the multiple-discharge bit with
either the initial absence length or the final collision
length. The [reflection test](rank-visible-amount.md)
gives another choice with small integer letters.

If the plain edge ratios are small but \(E_v\) is
exponential, [three offsets](rank-visible-triangle.md) must
vary together. Fix one left collision pattern. Its reflection
and its right neighbor must shift relative to it and to
each other, changing the surviving birth bits across
exponentially many disjoint windows. The [reflected
neighbors](rank-visible-align.md) must shift relative to
one another on the same windows too.

### How widely would the difficulty have to spread?

A [strip of sites](rank-spread-edges.md) can be reconstructed
from its initial piles, the mass to its left and three records.
Read its left edge forward and backward from the root, and its
right edge forward. The two left readings give the amounts
entering the strip. Its rightmost pile and the right reading
give the amounts leaving it. For strips of width \(\sqrt n\)
there are only \(\exp(o(n))\) initial choices. This lets us
study just the edges on a grid with that spacing.

Exponential growth of the pair score would give a
[common list of disjoint windows](rank-spread-code.md)
on a whole interval of linearly many edges. Choose one
direction of time at each edge. At each of them the single
collision bit must distinguish all the windows even after
exponentially many edits. If the large score already occurs
at a length proportional to n, the same argument gives
linear edit distance on linear windows and
[positive temporal entropy](rank-spread-code.md#a-stationary-limit-of-packed-windows)
in a stationary limit sampled from the packed laps.

The [block rank bound](rank-block-rigidity.md) gives another
test on individual edges. When the single records are simple
but adjacent pairs are exponentially complex, cut each record
into equal blocks and stack them as matrix rows. On linearly
many consecutive edges the rows must have exponential rank
at a common band of linearly many consecutive dyadic lengths,
even with exponentially many edits per row. The proof uses
the [linear independence of shifted windows](rank-block-span.md).

For short windows, a [specific infinite trajectory family](rank-native-collision.md)
can carry one independent bit per 24 ticks at every edge while
keeping the cumulative current bounded. Its appearance as a
positive-entropy component of a packed limit would require
[changes of message aligned on arbitrarily many edges](rank-native-census.md).
The longest such alignment in the sample spans four edges.

There is a [restriction on all such sources of entropy](rank-native-excess.md)
in stationary limits at even widths. If on 28 consecutive
rows every interval has at most four more particles than
sites, every fixed finite group of sites has periodic
motion almost surely on that event. This uses a
[finite height calculation](rank-native-height.md) with
period 60. A [quantitative bound](rank-native-excess-scale.md)
gives a finite interval size at which five excess particles
must occur with positive probability for a given positive
entropy rate.

Suppose all but \(o(n)\) edges have subexponential individual
ratios. If \(D_{\rm pair}\) still grows exponentially along a
subsequence, many pairs must change their offsets during
[the same intervals](rank-spread-simultaneous.md). In fact
either a growing number of edges must each do this with their
own reflection, or it must happen for
[every crossing pair](rank-spread-rectangle.md) between two
growing sets of edges, possibly reflecting the left set.
For each pair fix two patterns. Every interval on one common
exponentially long list must realize a different displacement
of those patterns, for every pair at once.

A single complicated edge imposes a [global restriction](rank-clock-global.md)
at every width. Either many nearby cuts have complicated
mass histories or, on a single stretch, every sufficiently
narrow surrounding strip bounded by simple cuts admits many
legal exchanges. The strip itself must reproduce an actual
packed history. Near the head, even a scan that moves
inward between edges must distinguish the same large
collection of collision windows.

There is a [restriction on exponentially long intervals](rank-clock-quiet.md)
even without any assumption about compression. Mark a site
whenever the pile at birth differs from the eventual number
of collisions with its left neighbor in that run. If only
\(o(n)\) sites are marked anywhere on an interval before
the first return, its length is subexponential. In fact,
seven consecutive unmarked sites force a short period on
the local mass history away from the interval ends.

In fact there must be [one contiguous interval of sites](rank-clock-return.md)
with no seven successive unmarked sites. Its width is
linear in n on exponentially long stretches. Even on
every stretch of \(12(n+2)\) rows before the first
return, that width must be at least
\((1-o(1))\log n/\log\log n\). The marks can also be
forced [close together in time](rank-clock-bursts.md).
For any growing \(K\le n\), some K rows in every stretch
of \(40n\) distinct consecutive rows give a chain of
width at least \((1-o(1))\log K/\log\log K\).

Even one simple incoming mass history imposes a
[two-sided restriction](rank-clock-waves.md). If a nearby
cut is complicated, every outward edge must distinguish
the same large collection of samples. The earliest
differences move earlier in time at each step outwards,
and the latest reflected differences move later.

How could we rule out that behavior? Local constraints already
exclude the [first example of drifting patterns](rank-single-reflect-obstruction.md).
The [right-hand test](rank-column-delay.md) bounds the delay
between a small arriving pile and a short run of occupied
ticks. A [left-hand test](rank-column-even.md) uses the mass
available before the site at even widths. A modified example
still passes the local constraints across
[eleven sites](rank-column-left.md). Its chosen leftmost
column fails to extend one site farther. This leaves open
whether independent timing can persist all the way to the
boundaries on a packed lap.

For the left side there is now an [exact list of possible
gaps](rank-column-gaps.md) across all even alternating
trajectories. If the prefix is balanced at the next arrival,
an empty gap of \(2r+1\) ticks and arriving pile h are possible
exactly when \(r+h\) is odd or \(r\ge5\). Starting at the
preceding drop, a [test on that row](rank-column-launch.md)
either predicts the next gap and pile or gives a lower bound
on the wait. The constructions realizing the list allow
arbitrary starting rows in those sectors.

### Counting directly from single-edge histories

The [collision counter](rank-mask-clock.md) predicts exactly
one bit per edge in each direction of time. Match the first
zero on one record with the first zero on the other, the second
with the second, and so on. The time difference at the next
match tells us how many particles are on the right of that
edge. The match is always within n ticks. Subtract the counts
at neighboring edges to recover a pile. This lets the counter
check the sweep and exclude an early return using only four
readings at a time. It can start with n alone.

Work is polynomial in n, the single-edge ratio E and a
scale L. The [compressed check](rank-disjoint.md) handles
regularly spaced occurrences by arithmetic and reuses earlier
matches for the rest. L bounds the variety of joint windows
that resist the arithmetic check. Even if E is small, L might
be large. This would require [many shifts on one stretch](rank-disjoint-offset.md#two-offsets-suffice-for-the-four-collision-readings),
all observed on the lap and all difficult on the same interval.
Three readings determine the fourth up to polynomially many
choices, so two relative offsets suffice for this bound.
Both growth questions remain open.

The [nested repetition counter](rank-power-clock.md) can
omit more windows from that charge. Each of the four records
may consist of repeated pieces whose contents are themselves
repetitions, with independent periods and some edits.
The counter [finds the repetitions](rank-power-words.md)
and uses [integer equations](rank-power-box.md) to check
whether forbidden letters can ever fall on the same tick.
On [eleven open columns](rank-power-strip.md) this removes
an exponential charge to difficult factors. That example
does not extend to a packed lap.

A bound on E will require information from across the
row. Leaving even the last one percent of sites open
allows [exponentially complicated histories](rank-clock-head.md)
at the first edge, despite exact updates in both directions
on the entire observed prefix and exact particle reflection
there. The example uses an unconstrained suffix.

At width 21 this counter copied 1,094 of 1,874 ticks. Its
longest copy was 153 ticks. It recovered the same 3,728 pulses
as the scalar reference.

    from rank_mask_clock import MaskClock
    counter = MaskClock()
    print(counter.packed(21))
    print(counter.work)

### Can one side of the row move ahead in time?

At one site, record the length of each occupied run and of
the gap before it. Add the total mass strictly to its left
before and after the run. [Either incident flow](rank-column-flux.md)
reveals the two masses at the run boundaries. Their difference
is the only external input needed to evolve the
[modified prefix](rank-prefix-input.md). It enters on the
tick that creates the pile.

Suppose these records repeat. Keep the left side of the row
and take the right side from a later copy. The total mass
fixes the pile at the join. The [exact test](rank-prefix-splice.md)
asks how long the left neighbor stays empty at the start of
the run. That length must agree between copies whenever the
later copy discharges more than once. With just one discharge
the amount sent at the end already agrees.

The [pair counter](support_pairs.py) costs **poly(n,D,T)**.
Here D measures the variety of windows in each adjacent pair
of occupied-or-empty bits, taken separately. T counts how
many delays pass the test on **one stretch** where both the
left absence lengths and the multiple-discharge bits have
no short period. Neither quantity is needed as input. On the
50 widths measured, including width 69, only delay zero can
pass under these conditions. Proving subexponential growth
of both D and T would suffice. Both bounds remain open.

On the width-21 example above, the pair counter copies 1,099
ticks and calculates 775 directly. Its longest copy spans 96
ticks. It agrees with the scalar reference on the period of
1,874 and the physical count of 3,728 pulses. The pair counter
predicts different histories from the occupancy counter, so
their copy lengths differ. Direct simulation is faster here.

    from support_pairs import Pairs
    counter = Pairs()
    print(counter.packed(21))
    print(counter.work)

An alternative [mass counter](rank-mass-cuts.md) predicts
the number of particles on one side of each cut, with local
support and one step of lookahead. Here we pay for the
separate mass histories and for difficult windows of two
binary tests at a time. If the first cost is subexponential
and the second exponential, one stretch must admit exponentially
many [legal delays of its whole suffix](rank-support-offset.md).
The two cut readings at each delay must occur together on
the lap and [defeat the same arithmetic test](rank-disjoint-offset.md).
The spliced full row need only be legal. It need not occur
on the packed lap.

In fact these delays must contain a [cube of legal
splices](rank-delay-forcing.md#a-difficult-query-on-every-edge)
of dimension proportional to n. Choose a subset of the
delays and add them to obtain a date on the packed lap.
Changing any one choice must give a legal splice. Each
resulting pair of cut readings occurs on the lap and
resists the same test on the same interval. Ruling out
such cubes would suffice under the subexponential mass
history hypothesis.

## Counting distinct substrings at one site

The [local history counter](local-history.md) takes **poly(n,D)**
bit work from n alone. Write down one site's occupancies between
the departure from the packed root and the first return, omitting
both copies of the root. For each k divide the number of different
length-k substrings by k. D is the maximum of one and all these
ratios over all sites and lengths.

    from local_history import Local
    table = Local()
    print(table.packed(21))
    print(table.work)

Each site predicts its own continuation by copying a past interval.
The counter checks the predictions against each other using the inverse
sweep. It discovers the copies and the first return deterministically.
Thus **a subexponential size bound for separate concatenation grammars
of each site's occupancies would settle the problem**. The algorithm
needs neither the grammars nor the period as input.

This growth bound remains open. In a [complete measurement](local-history-measure.md)
at n=69 the head's maximum ratio is about 153. At site 26 it exceeds
9206. The rank bound below implies the site bound, and the converse
on packed laps is unknown.

The [transfer from the head](rank-factor-transfer.md) passes a
factor bound to the next site with coefficient one. It charges
for prediction errors at intervals where the left site is empty
and the current site occupied, plus the factor ratio inside long
intervals. Charging every long interval separately would already
require a bound on the period itself.

An [isolated cycle](rank-transfer-components.md) can explain
many errors at once. At width 69 and radius 4096 a single
12-state cycle covers all 10,505 short errors. Four long
exceptions remain. A different choice, adding the [time modulo
four](rank-transfer-phase.md) to the predictions, removes
all the errors and exemptions at this width and radius.

The [recursive bound](rank-transfer-descent.md) follows only
the target site. [Counting each target once](rank-transfer-union.md)
makes the cost polynomial in n, the prediction radius, the pooled
head factor ratio and the number of exceptions. The recursion
can use just [finite intervals of the actual lap](rank-transfer-windows.md)
and predictors can [retain the prefix](rank-transfer-prefix.md).
With the original endpoint predictions, subexponential bounds
on the head, radius, exceptions and [each individual isolated
profile](rank-transfer-seeds.md) suffice. Their growth remains
open. The even parity sectors alone cannot imply the head bound.
[Other inputs in those sectors](frontier-native.md) have
exponential head factor ratios with all occupancies at most 20.

[Reflection of the packed sources](rank-source-reflection.md)
reduces prediction at both ends of a long interval to prediction
at its opening, including prefix keys with a phase and no child
selections. A source paired with itself cannot start with the
native feedback scanner. Two obstructions explain why the rest
of the packed history still matters. [Replacing the isolated
segment](rank-source-grafting.md) preserves the exterior during
the gap and can produce exponential profile complexity given
enough time and mass. Even [delaying just the second particle](rank-source-steering.md)
at two gate inputs outside the measured interval lets a relaxed
packed path visit every smaller orbit behind a fixed prefix.

The [height clock counter](level-history.md) gives another way to
bound construction. Each site keeps the support of itself and its
right neighbor at every tick. At height b it records four bits only
when it has at least b particles. Separate small grammars for these
words suffice even without the times of the higher records. The
ordinary site bound implies this condition. The
[split variant](level-history.md#splitting-empty-and-occupied-intervals)
also separates empty ticks from occupied ticks at each site. At
n=69 this reduces the largest measured ratio from about 7652 to 6436.

The [remainder counter](local-history-residues.md) instead copies
the two support bits and the pile size modulo q, separately for
each q in a range of order sqrt(n). A signed sum of counts certifies
agreement without combining the words. Here too separate small
grammars suffice.

The [support reflection](support-mirror.md) reads pile transfers
from the lengths of occupied runs at the same edge in reversed time.
The [edge counter](idle-history.md#hiding-every-11-pair) can therefore
omit all ticks at which both sites are occupied. At n=69 its largest
ratio is 168196/34, about 4947. A [further reduction](carry-return-gaps.md#constant-alphabet-including-the-gain-clocks)
uses separate binary words, with the growth bound still open. One
useful [addition theorem](additive-history.md) lets three separately
compressed integer words satisfying A+B=C be combined and checked
in polynomial time. Independent words need not combine cheaply.

The [positive gain counter](rank-single-reflect.md) checks
individual collision masks with separate records of particle
gains and episode totals. At even widths a [split verifier](rank-single-reflect-even.md)
needs just the masks and two separate records per occupied
episode. An [alternative](rank-single-even.md) marks selected
ticks on each mask. A [one-column example](rank-single-reflect-obstruction.md)
obeys the local update, contact and reflection constraints yet
has simple individual masks and exponentially complicated
pairs. The example leaves open whether packed laps can
exhibit that separation.

The [support pair bound](support-repeat.md) costs **poly(n,D,K)**
where D measures separate adjacent support pairs and K counts
pieces of a repeated run pattern. On each piece one neighbor's
records and at most one boundary bit must determine both transfer
marks by a fixed rule per phase. Runs lasting at most three ticks
always have a common backward rule. All 51 measured widths had
K at most two. The growth of both D and K remains open.

The [product test](support-product.md) gives another counter
using **only the adjacent supports** in the two time directions.
Its work is polynomial in n, D and a scale L. Link run records
with matching neighborhoods of lengths and record phases. In
each connected component one of the two marks must be constant.
Different phases can use different marks. All 1,305 receiving
sites at the [51 measured widths](support-product-census.md)
pass with scale and phase modulus at most three. A general
subexponential bound on L remains open.

The [boundary test](support-boundary.md) summarizes any stretch
of two- and three-tick runs at the following record. It requires
two product checks only at runs of length at least four. Scale
two and modulus two suffice at every site in the same census.

The [arithmetic progression test](rank-product-progressions.md)
can also verify marks that repeat at long independent periods.
It counts intersections of progressions without expanding
their joint period. A [five-tape counter](rank-product-even.md)
at even widths can check the same relationship on two shorter
lists. On the eleven-site example it verifies the central
column's \(4(2^{64}+1)(2^{64}+3)\) episodes in one such check.
The [general product check](rank-product-barrier.md) on
arbitrary compressed proposals is coNP-complete even with one
periodic control. These examples have open boundaries.

On [four compressed cut profiles](support-strip.md) the central
transfer test is coNP-complete even with correct neighboring site
equations, bounded runs and both edge reflections. The construction
leaves the outer boundaries open. It gives no hardness result for
the packed period.

    from support_unmarked import Unmarked
    print(Unmarked().packed(15))

The [binary encodings](support-alphabet.md) preserve factor
ratios up to constant factors. At even widths one bit per site
and tick covers the full support observation. At all widths
one bit per tick suffices for adjacent supports from length 43
onwards. The original pair counter adds a transfer list. A
[five-state decoder](support-constant.md#five-states) recovers
the marks on repetitions of one empty and four occupied ticks.
With five occupied ticks a nonpacked example needs p/18 pieces
under the original repetition rules.

The [pattern counter](carry-return-patterns.md) uses one binary
indicator per observed pattern and position in the Fredkin sweep.
Its work is polynomial in n, the number of such pairs and the
largest individual substring ratio. All three are charged.
Longer patterns can reduce the ratio and increase the pair count.

Away from the packed start, the [site period algorithm](site-periods.md)
needs fewer than four times the largest individual period in literal
sweeps. It solves a family of [interacting examples](local-history-spectrum.md)
in polynomial time even though the joint period and the rank count J
are both exponential. On the packed lap the site periods form a
divisibility chain. The [prefix alignment bound](carry-return-alignment.md)
gives the full period at the first 29 sites when present, at every
site for n through 52, and throughout a [growing logarithmic prefix](giant-activation.md).

For the [gap and tie words](carry-return-ties.md) or the
[two parity words](carry-return-patterns.md#two-parity-bits-per-gate),
the [stride counter](carry-return-strides.md) learns a sampling
interval separately for each word. With maximum interval M and
maximum substring ratio Z on the separate residue classes it takes
poly(n,M,Z) bit work, with no supplied intervals.

At each rank the [set of permutation values already seen](subset-promotion.md)
walks on a tree. Its visit totals determine all neighboring pair
totals. At every multiple of 16 from 32 onwards, [deleting 264
phases](subset-trade.md) keeps exactly the same directed moves
available, their parities, the balance in both directions and the
terminal count. Thus minimizing the number of phases under these
constraints can give a wrong period.

## Learning linear combinations of time histories

The [binary rank counter](time-tensor.md#the-packed-counter) groups
the digits of elapsed time by any supplied binary tree. A split
puts the digits on one side on the rows of a matrix and the rest
on the columns. Fill it with one shifted occupancy bit over a
single inverse lap, padding later times by zero. Let r be the
largest binary rank across these splits and bits. The counter
learns the histories in **poly(n,r)** bit work, including the
search for the first incorrect prediction at each step.

    from time_tensor import packed
    print(packed(10, binary=True))

There are synthetic words containing every k-bit substring where
the rank is only k. The packed data are less encouraging. At
[widths 31, 35, 50 and 69](time-tensor.md#the-best-possible-layout-on-four-packed-inputs)
even the best common digit tree has the worst-case rank for its
word length. These are finite calculations.

## Learning first visit times from the state

The [phase counter](phase-rows.md) learns a table whose input is
the whole state. For a block of cells list all possible assignments
outside the block, each marked by elapsed time since the first visit
to that block value. Block values with identical lists can share
a label. Group neighboring cells by an ordered binary tree and
let d be the largest number of labels at a node.

The counter discovers an optimal tree and [gate order](phase-rows.md#searching-all-fixed-gate-orders-at-once)
in **poly(n,d)** bit work from n alone. The simpler prefix version
uses the original gate order and groups cells left to right.

    from phase_rows import packed
    print(packed(13).period)

At [width 31](phase-rows.md#measurements-by-literal-enumeration)
the prefix table needs 35705 labels, the best interval tree 8786,
and optimizing both tree and order gives 8782. A subexponential
bound on the label count remains open.

There is a [rank version](phase-series.md) with a different
criterion. Fill each prefix versus suffix matrix with zero for
an absent state and the monomial z^t for a first visit at t.
Fix the prefix mass. Let r be the greatest rank over GF(2)(z)
and s the most terms surviving cancellation in a minor of size
at most r+1, including minors of every time prefix. Learning
the whole function and computing both counts costs **poly(n,r,s)**
bit work. In particular r = o(n/log n) alone would suffice.
The [implementation](phase_series.py) still learns every visit
on small inputs. At [width 69](phase-series.md#rank-bounds-from-a-literal-lap)
the rank is between 97192 and 126547. Neither growth estimate
is established.

The [union](carry-return-union.md) and [parity](carry-return-xor.md)
learners instead combine paths that agree on their predicted
time for any shared input. They avoid the determinant cost and
pay for their own diagram sizes. A [stopping test](carry-return-halt.md)
lets the parity learner leave predictions after the first certified
hit unchecked.

## Counting visits by a particle to a position

The [particle visit counter](rank-history.md) stores a separate
word for each particle at each position. It checks long separations
by matching one particle's wait to its neighbor's excursion, including
the time spent on smaller excursions inside it. If Z is the largest
substring ratio for these words, with a minimum of one, the cost is
**poly(n,Z)** including discovery.

    from rank_history import RankHistories
    print(RankHistories().packed(21))

At n=69 the largest ratio is 42178/13, about 3244, on visits by
particle 32 to site 24. The rank merge bound below implies this
criterion. Its relation to the site criterion on packed laps is open.

The [split excursion counter](rank-factor.md) keeps the depth of
an excursion separate from the type of its opening step. The new
ratio is bounded by the previous four-symbol ratio and by
\(O(n\log(p+1)D)\) for the single-site ratio D. It also inherits
the bound from rank visits with starting gaps and elapsed times.

    RankHistories().packed(21, gaps="split")

The [sibling verifier](rank-siblings.md) drops stays from the
depth record and omits the separator for a parent without children.
It checks each wait by adding the durations of nested excursions
on separate compressed histories. The split bound implies this one
with polynomial loss.

    RankHistories().packed(21, gaps="siblings")

The [excursion bound](rank-fringes.md) starts from the motion
of the last particle. While a particle waits, its left neighbor
can make a hidden excursion. At either parity the cost is
polynomial in n, a chosen radius R, the number of constant
intervals where prediction from the two ends fails, and the
pooled substring ratio of the top motion and excursions longer
than R. At width 35 and radius 140, setting aside 16 intervals
suffices for the predictions. The growth of the exception count
and substring ratio remains open.

The [sparse rank bound](rank-anchors.md) uses individual position
histories at spaced ranks to cover long excursions. It can group
many prediction failures when a nearby rank repeats a short word.
At width 31, two intervals with period three at rank 27 cover
170 flagged plateaus at rank 25.

The [short peak counter](rank-peak-bits.md) uses adjacent position
paths and one bit per short peak. At even widths it suffices to
bound the individual position histories of the even ranks and the
extra bit lists. Each peak has three possible outcomes. Within
a group the bit can be predicted from one side with at most as
many errors as occurrences of the rarest outcome. At width 50,
grouping peaks by the preceding 50 positions leaves 169 exceptions
across 192,086 groups. The work bound charges for the groups as well.
The [periodic context variant](rank-peak-context.md) can remember
the last few departures from a repeating pattern across a long run.

One can also [start at a chosen rank](rank-follower.md) and
transfer factor bounds in either direction. A single split bit
suffices on certain [chains of two-tick peaks](rank-follower-chain.md)
even with varying heights. The general cost still includes the
factor ratio at the chosen rank and the errors and long intervals
needed for both directions.

For [mixed bottom durations](rank-follower-mixed.md), cut a
chain of two-tick peaks at each straight valley with at least
three bottom visits and peak heights differing by at least two.
With q cuts at most \(1+\lfloor q/2\rfloor\) bits suffice.
The [matching rule](rank-follower-bridge.md) can link valleys
across intervening low motion. After a straight valley ending
below its starting height, [smaller packed orbits](rank-follower-reset.md)
of at most half the width predict an initial part of a stay.

The [position counter](rank-separation.md) eliminates the peak bit
histories. It costs **poly(n,W,L)**, with W the largest substring
ratio of adjacent position paths, or just individual even ranks
at even widths. The [alignment test](rank-alignment.md) uses L
to separate two incompatible events in repeated neighborhoods of
the shared particle. In the [census](rank-alignment-census.md)
L was one or two at all 51 measured widths. No general bound is
proved for either parameter. At even widths the [binary walk
description](paired-history.md) gives another way to bound W
through prediction from a single mark.

On each walk the [peak records](paired-arch.md) cut time into
climbs and descents. Keep two separate lists, one of tagged
climbs and one of spacings between valleys. Reflection gives
the descents and a three-term sum aligns them to the climbs.
Changes in valley height can replace elapsed times. With three
possible labels at each peak this controls the full counting
cost, including the distinction between blocked and free stays.

The [rounded gap counter](paired-gap.md) instead keeps the
distances between marks in separate histories. It also needs
either one parity at most interior marks or two binary records
of contacts that omit which side touched. Only marks 1, 3 and
7 have the property that every contact on the right blocks a
straight move at every larger even width. For these the parity
record can be dropped.

A [counter using just the individual gaps and phase](paired-verify-colors.md)
learns which neighboring gap determines a contact bit from short
contexts. Its cost also depends on the radius and how often the
lap needs splitting for that test to work. At radius n the worst
mark takes three intervals at width 36 and seven at width 42.
The [width-16 obstruction](paired-verify.md) explains why simply
testing linear identities on separate recent gaps can miss a
wrong turn. A bound in terms of just n and the individual gap
ratios remains open.

A [weaker contact test](paired-factor-drift.md) predicts which
contacts would have reversed the motion even without a neighbor.
An incorrect prediction forces a detectable error within O(n²)
ticks. Counting previous zero gaps modulo four on each side lets
one interval at radius n pass for every even width from 6 to 48.
At width 50, mark 14 already requires three intervals with these
settings.

The [paired counter](paired-signal.md) works directly on the
binary tape at even widths. It copies each site's bits independently
and checks them with two extra signals at each bond. At width 26
it copies 3338 of the 4691 rows before the first return. This
measures how often the predictions work. Finding and checking
the copies still costs time, and the growth of the number of
distinct substrings in the extra signals is open.

The [gap pair counters](rank-gap-pairs.md) use two observations
of each particle gate related by reflection. On the plain gap
pairs the analogous L can be large, reaching 28365 at width 69.
Adding a bit about unit gaps on consecutive ticks removes the
scale from the cost. The enlarged word's ratio still needs a bound.

A different condition suffices on each repeated stretch of the
shared particle. The [joint history theorem](rank-factor-runs.md)
needs just one of the two marks or their common absence to repeat
on each piece. Its [one-piece version](rank-repeat.md) costs
**poly(n,W,H)**. On a period-d interval trim Hd ticks at each
end and require either mark to have period qd for some q at most H.
The same 51 widths give H at most two. A reversible sweep argument
shows that sublinearly many variable ranks on a suitable section
of each long repetition would suffice for subexponential H.
Two further sufficient conditions on either side of the repeated
rank use [order of the site updates](rank-wall.md) and the
mean prediction error on [adaptive support queries](rank-wall-support.md).

The [forbidden shift counter](rank-shifts.md) instead computes
which offsets of two compressed words would place both marks at
the same time. It can handle a [native prefix](rank-alignment-orbits.md)
where L grows linearly with an exponential period. Even an erodible
orbit outside the packed case needs L equal to five at width 30.
Through period six, [only one pattern](rank-periodic-valleys.md#the-only-exception-through-period-six)
can need H above one at either width parity. It has four high
visits and two visits one site lower. In the [even sectors](rank-periodic-six.md),
six followers force unsplit peaks
in a mixed chain to occur at spacings three or five. Including
the [whole prefix](rank-periodic-left.md) bounds the blocked
peak period by 24 at heights through 18 when at least 299
complete blocks remain after dropping the first peak.

The [sampled version](carry-return-stars.md) records extra information
about particles on the right, separating visits to the same position.
The work is polynomial in n, the largest ratio and the number of
nonempty words. Sampling every eighth rank at n=69 gives 63242
words and reduces the largest ratio to 82523/49, about 1684.
Sampling o(n) ranks suffices to keep the number of words
subexponential. The remaining ratio has no such proof.

The [binary path counter](path-history.md) records three bits at
each lattice point the path visits. On returning to the same point,
the incoming motion reverses the previous departure. This allows
verification without storing excursion lengths. The same polynomial
cost holds with the substring ratio of these individual three-bit
words, about 3925 at n=69.

The [linear path equations](path-potential.md) permit a separate
scale on every directed reflection path. A weighted automaton
on the particle gaps gives an exact counter in polynomial time
in its size and n if its features support a solution. The
[locality bound](path-locality.md) rules out sums of terms
reading fewer than \(\lfloor(n-1)/4\rfloor\) Dyck bits or prefix
parities. The cost of finding suitable features remains open.

## Counting distinct subrows at marked pulls

The [forward wall counter](mass-kernel-debit.md) uses local records
at pulls from singleton piles. Two consecutive pulls at the same
site each send a marker left. Which earlier sites let the markers
meet before an outside interaction determines which shorter subrows
the recursion can reuse. Let U count the distinct subrows passing
the [precise marker test](mass-kernel-blocks.md).

Construction takes **poly(n) (1+U)** bit work, including failed
attempts to reuse a smaller problem. The [outer traversal](mass-kernel-groups.md)
costs at most a subexponential factor per erasure completion.
The [completion image bound](rank-completion-pruning.md)
limits the number of distinct completions across the whole
sector to the same upper bound as for J below.
At n=35 the 136 outer moves hide 28874 distinct required subrows.
The [comparison theorem](mass-kernel-rank.md) shows that U and
the particle count J below are within a subexponential factor.
Their growth remains open.

## Counting distinct configurations of interacting particles

The [rank merge counter](rank-merge.md) runs in
**poly(n) (1+J(n))** bit operations from n alone. To define J, number
particles in order. Neighboring particles make contact if the sweep
leaves them at most one site apart. Watch an interval of adjacent
particles while neither exterior boundary makes contact. At the first
time every internal boundary has had a contact, record the particle
positions relative to the first. J counts distinct recorded rows over
all ranges and starting times in one packed lap.

    from rank_merge import Merge
    table = Merge()
    print(table.packed(28))
    print(len(table.frames), table.work)

The algorithm discovers just the joins required by the packed orbit.
Its charge includes the searches, partial results and binary powers.
A [sufficient set of rows](rank-merge.md#what-would-suffice-to-prove-sparsity)
of subexponential size would settle the counting problem by this route.
Conversely any small description built by joining trajectories in
time and across free cuts gives such a set. This leaves other
approaches to the scalar period open.

**The outstanding issue is the number of smaller configurations.**
At n=69 only 85 of the 204806 recorded rows have full width. The
22-particle ranges alone give 30401. The [literal measurements](rank-merge.md#measuring-j-independently)
include J=5749345 at n=47, whose period is 21589350. No subexponential
growth estimate for J follows from these data.

The [projection counter](rank-shadow.md) predicts the first
m minus one particles with a closed system of m. The remaining
particles check the prediction using one compressed motion word.
At even n and m that word needs just one bit per tick. Starting
from one particle per site, widths 50 and 69 agree on the first
49 particles for 366648 steps despite 11989 disagreements on
particle 50. For widths m and m+k, the first disagreement on
the first m minus one comes by step 366883 whenever m is at
least three and k is positive and different from six. The
exceptional family with six extra particles remains open.
Even there the [comparison lasts at most two shorter laps](rank-shadow-tail.md).
An early return can only have period \(p_m+k\) or \(2p_m+k\).
At even widths with even k it can be tested using just the
smaller last particle's walk to the midpoint, if available.

At widths 146 and 152 the first 145 particles agree for over
3.64 billion sweeps. From sweep 3618 the [last six particles](rank-shadow-gap.md)
repeat a 14-step cycle independently of the smaller system
until its next terminal visit.
More generally, suppose a match starts at a smaller terminal
visit and we know both initial segments through the match.
The smaller period and visit count tell us whether the gap to
the next smaller visit spans its midpoint. If so, the k extra
particles suffice to test for a larger return centered in that
gap. The cost of getting the smaller totals and handling later
returns remains open.

The cost bound for restarting after failures also pays for
distinct tail configurations. Proving that bound subexponential
would already give a subexponential bound on J.

One can [test for the midpoint at any rank cut](terminal-growth.md)
by waiting for the smaller left side to reach a specified set
of final sites. The right side evolves independently in the
meantime. Discovering its independent cycles takes polynomial
work in n and the smallest possible largest block period.
At width 178 one suffix with period 5403300 takes 604 discovery
sweeps. The number of queries and the work of reaching the
thresholds on the left still need bounds. On the width-146
lap a suffix of period 174 excludes a midpoint and gives
\(p_{146}\ge7280178112\) and \(p_{152}\ge7280178126\).

The [two-cut test](terminal-growth.md#using-two-cuts-on-the-same-interval)
can use one cut to determine how long the groups stay apart
and another to exclude a return by reflection. At widths 178
and 210 it gives \(p_{178}\ge6000734008\) and
\(p_{210}\ge6000734724\). The left searches at widths 102
and 116 each still scan three billion sweeps. These are lower
bounds on the period, with no asymptotic speedup established.

On [arbitrary starting rows](terminal-front.md) comparing the
left waiting time with a supplied bound is PSPACE-complete.
Even given the duration, recovering the endpoint is PSPACE-hard.
Both constructions are excluded on the packed lap. A separate
family has exponentially long waits with polynomial-time jumps.

The [forest of first occurrences](rank-gap-forest.md) gives
a test on one packed lap for J itself. Mark the cut that makes
the last required contact. Use the longest witness for that cut,
record the whole component there, and keep just the first use of
each normalized mark. The first subsequent exterior contact is
itself a first use. These links form a tree after attaching one
root. Select common levels of branching with equal particle
ranges, contact cuts, sites and dyadic time scales at each level.
The largest number of terminals is subexponential exactly when
J is. At n=69 it is 84 among 969867 different marks.

There is a [smaller sufficient test](rank-gap-forest.md#a-test-with-one-group-and-one-binary-tree).
Bound the number of first marks with equal geometry and time
scale inside one interval with free exteriors. Also bound the
durations of a fixed depth of binary branching within a narrow
range of widths. Taking only prefixes gives a test for M.
The [spatial test](rank-gap-density.md#two-consequences-for-local-tests)
instead checks independent choices of whether particle gaps
reach a fixed threshold. Exponential growth would force linearly
many such choices with every combination occurring on the lap.
Both routes still require growth bounds.

For the one-step count G, [edge contacts](rank-gap-edge.md)
either give a large interior group or lead to disjoint covers
on shorter ranges, possibly on different cycles. When individual
rank words have small factor ratios, a large G also forces
[many histories with common boundary motions](rank-gap-drive.md).
[Narrow binary trees](rank-gap-narrow.md) of every fixed depth
exist on connected laps away from the packed start. Their
construction does not show exponential terminal durations.

The [sliding window theorem](rank-window.md) gives an equivalent
factor ratio for J. Join neighboring particles whenever they have
had contact in the last k outputs. Count the different normalized
rows of the resulting components and divide by k. The largest
ratio over powers of two is within a polynomial factor of J.
The [head prediction hypotheses](rank-window-transfer.md)
bound this ratio, including with individual profile bounds.

One can focus on the component starting at the first particle.
At n=66 only 877842 of the 10792051 distinct endpoints start
there. The [relative timing bound](rank-prefix-reach.md) controls
the other endpoints by comparing their witness durations to the
time needed to reach the first particle. A separate [duration
bound](rank-prefix-duration.md) controls p itself using first
components and the multiplicity of repeated prefixes at the end
of long gaps. Both approaches still require growth bounds.

The [excursion bound](rank-prefix-excursions.md) removes nested
and repeated prefix histories before counting disjoint intervals
in which every internal cut meets. At n=69 the 346573 active gaps
reduce to 3383 maximal histories, including the full lap.
At cuts 2, 4, 8 and 16 the [kernel calculation](rank-prefix-kernel.md)
bounds repeated closures inside a larger gap by counting returns
below the peak of a smaller cycle.

**It now suffices to bound the number of prefix rows in any one
gap.** A gap is a maximal stretch with no contact at one cut.
Start the prefix immediately to its right. Include the whole lap
as the case starting at particle one. If A is the largest of
these separate endpoint counts, [gap descent](rank-gap-descent.md)
gives

    A <= J <= exp(O(sqrt(n log(n A)))).

At n=66 the whole lap contributes 877842 prefix rows. Among 314779
other gaps lasting at least 128 ticks, the largest individual count
is 7844. No asymptotic estimate follows from these numbers.

An equivalent [single word](rank-gap-word.md) keeps the widest
qualifying prefix row at each tick, using the isolated cycle for
the earlier history. One widest letter and its offset recover an
entire factor of given length. Thus the factor ratio equals the
alphabet size. A [head observation test](rank-gap-visibility.md)
allows a different clock for every gap and every scale, and
charges ambiguity only where matching heads can hide different
first components.

The [width band bound](rank-gap-bands.md) restricts the count to
long witnesses on prefixes close to the size of their enclosing
group. Pay once per band, plus one count of full-range endpoints
in a single isolated group. At n=66 the largest of the latter
counts is 10567. For bands of 12 ranks and at least 58786 ticks
the other six maxima are 0, 0, 0, 1, 12 and 247. The growth of
the product and the separate full-range count remains open.
The [sparse observation bounds](rank-gap-peaks.md) control the
full-range count from low visits or sections sampled at different
times for different ranks.
Counting completion ticks at the original left edge gives a
related bound on p itself.

The [root graph](rank-gap-root.md) represents each tick by a
path through marked prefix rows. At n=69 there are 1125011 paths
on M=8821 productive vertices. The [chronological grammar](rank-gap-leaves.md)
groups the ticks into consecutive blocks and contracts the graph
to 6517 letters. Its size, M and the root prefix count are within
polynomial factors of one another. The [indexed builder](rank-gap-extract.md)
finds the graph from rows and last contact times in polynomially
many queries per vertex. It queried 77031 distinct times at n=69.
The [width query variant](rank-gap-sensors.md#a-smaller-alphabet-bound-and-a-width-oracle)
can use first-component widths on windows in place of contact
times. Both need row access, and the work to answer those queries
must also be counted.

The [renewal test](rank-gap-renew.md) uses the single bit that
the first pile has size one. If its factor ratio is subexponential
but M grows exponentially, exponentially many different active
prefixes must share one exponentially long bit history. The
first differing particle can be studied by locating the times
when its follower separates from it.

Several exact counters start with just n. Each would run in
subexponential time if M and one further cost are subexponential.
The [prefix counter](rank-gap-queries.md) needs the factor ratio
at one site on the tail of one gap, maximized over sites and gaps.
The [leaf interval bounds](rank-gap-tapes.md) instead isolate
the particles omitted by each graph block. For the site counter
it suffices to bound the factor ratio of one site in one such
group. For the merge counter one can use the number of contact
endpoints in one group. At n=69 no such group visits more than
5686 distinct rows during its block. [Predicting ranks on paths](rank-gap-exposure.md)
bounds this cost by the number of incorrect predictions. The
growth of M and these local costs is open.

The [strip counter](rank-strip-queries.md) needs only a
polynomial number of calls per productive type. Each call
advances an isolated group of particles to a deadline or
the first time the last particle reaches a specified height.
The [collision algorithm for these calls](rank-clip-clock.md)
works from any Catalan row. It reverses time while preserving
the last particle's position, so it can check the height
limit throughout a copy. This localizes the nested repetition
bound to the right of a free prefix cut, on the part of its
gap after all lower cuts have met. Scores are computed on
each such interval separately. A subexponential bound on
these scores and on M is still needed for this route.

One [restriction on large M](rank-strip-lifts.md) compares
prefixes across packed widths. If instantaneous prefixes
and the continuations of a fixed excursion are few, then
exponential M forces many successive choices of histories
on disjoint groups to the right of that excursion.

At even widths the [twenty-cut theorem](rank-native-columns.md)
gives a [local height condition](rank-clip-columns.md)
for the collision scores, also applicable to full laps.
On an isolated group in the alternating sectors, a long
enough stretch at [height at most four](rank-native-wall.md)
forces period dividing 12. A [pile bound of five](rank-native-cap.md)
through \(214m+181\) consecutive rows of width m forces
period dividing 180. Long queries outside these classes
must repeatedly exceed the corresponding bounds.
For a prefix alone, [the same calculation](rank-native-cap.md#a-prefix-with-unrestricted-sites-on-the-right)
still controls sites a short distance inside its right end.
A [four-site test](rank-native-drift.md) at every width
bounds the number of failures of a six-tick repeat in the
outgoing prefix mass by the accumulated pile excess above
two. At even packed widths a four-tick test allows piles
up to three. A [sharper test](rank-native-discharges.md)
charges large piles only when they release mass. On the
first three cuts it suffices to count transfers of exactly
two particles, or three for the even-width test. The outgoing
cut still pays for the size of large transfers.

For histories of length \(2n+1\), one can instead count
[large releases and long collision runs](rank-native-mixed.md)
in windows of comparable length. The
[interleaving argument](rank-native-interleave.md) lets us
use different cuts in each window and count only releases.
With [separate boundary decoders](rank-native-boundaries.md),
the maximum spacing between these cuts and the number of large
releases near each cut can each be sublinear independently.
These estimates still require a bound on how frequently the
events occur, and longer histories need a separate argument.

There is a [test for repeated prefixes](rank-gap-products.md#the-cost-of-the-merge-counter-from-just-a-pair)
that restricts the remaining cost to pairs of vertices.
Look for two copies of the same x inside a larger z. On each
copy the extra particles in z must finish a cycle. In addition
some larger enclosing vertex must have at least the square of
the duration of z in distinct states on its right. Let B be
the longest x passing both tests, using one if none passes.
Then \(\log J\le4\log B+O(\sqrt{n\log(nM)})\). Neither
growth bound is proved. At width 92 the
[exterior construction](rank-gap-exterior.md) verifies that
99540 erodible starting rows pass the test with bottom span
seven. Their common 44-particle prefix never occurs on the
packed lap. This leaves B on packed inputs open.

There is a [stronger repetition requirement](rank-gap-ladder.md)
if M is subexponential and the packed period p is exponential.
Two copies of the same prefix history of length \(p^{1-o(1)}\)
must occur in a history only \(o(n)\) particles wider.
In fact [almost every phase](rank-gap-ladder.md#almost-every-phase-must-participate)
of an exponentially long stretch must participate in
simultaneous choices on many narrow strips.

The [collision decoder](rank-strip-entropy.md) recovers
all pile sizes above one after \(2m-3\) inverse updates
on a periodic strip of \(m\ge2\) particles. Under the
[productive graph and strip size assumptions](rank-strip-entropy.md#a-counting-test-strictly-to-the-left-of-the-observed-site),
short observations on the left of a free cut recover
the exponential growth rate of the two-mask score from
first occurrences on its right.

The [spacing theorem](rank-strip-density.md) also
requires frequent returns through the same complete
excursion on many nested intervals. This applies when
counting only new occurrences at a site. At width 29
there are [twelve copies](rank-strip-density.md#finite-checks)
inside the same parent with a different motion of the
last thirteen particles on each copy.

The [next ranks beyond a repeated excursion](rank-strip-clocks.md)
give another restriction. Under the same small graph
hypothesis either a whole neighboring block can stay fixed
across many copies or a small subset of its collision edges
must distinguish many different phases. Only sufficiently
large prime powers in the periods of these blocks contribute
to the second possibility.

By [counting overlapping groups of particles](rank-strip-capacity.md)
we can also allow arbitrary periods. Under the small graph
hypothesis, an exponential period forces many copies of a
complete excursion with the same motion of the particles
just beyond the changing strip. Here the copies can occur
in different larger excursions. A subexponential bound on
their number at every fixed ratio of strip to buffer widths
would suffice along with the small graph hypothesis.

Across different erodible starts, a [chain of twelve-particle
groups](rank-gap-branch.md) allows independent choices of phase
at successive contacts, even with the past of the exposed prefix
and the closing times known. The construction leaves open how
many choices occur on one packed lap.

The [finite recursion](rank-gap-finite.md) repeats the graph
construction on those groups. For subexponential J it suffices to
bound the largest prefix count in any one selected interval at
each fixed depth. The bound can depend on the depth. Following
the recursion to the end and pooling equal labels gives a second
test within a polynomial factor of J. The maximum possible
[depth](rank-gap-depth.md) is \(O(n/\log n)\). Some connected
trajectories with empty terminal attain this order.

One can now test only exponentially spaced samples. On each pair
of adjacent time blocks keep the first connected group and cover
its final rows by [short arcs of isolated orbits](rank-window-arcs.md).
At n=69 with blocks of 1024 ticks the whole lap needs 302 centers
for 1097 sampled rows. Alternatively the [majority test](rank-window-majority.md)
keeps only a group occupying more than half of a given rank range.
Either test characterizes subexponential J using fixed positive
exponents for the block lengths. The general growth estimates
remain open.

For the [support counter](support-mirror.md) one can
[discard samples](rank-gap-escape.md) at block length K
if every individual occupancy indicator on
their isolated cycle has period below the cube root of 2K.
In particular the combined period of many short clocks need
not be charged. The [factor test](rank-gap-simple.md) goes
further. Even a long-period block can be discarded if it
contains few different words at the site and length being
tested. A bound on the number of representatives needed for
the remaining words is equivalent to the site support criterion.

One can also [bisect the time interval](rank-gap-novel.md).
At each split count the distinct support words of one length
seen only on the left and those seen only on the right, at a
common site. The smaller count divided by length suffices,
testing only splits where the two halves keep the parent's
left boundary and lose a bounded number of ranks at the right.

A [reduced permutation](rank-gap-kernel.md)
gives an equivalent alphabet bound on the kernel section. The
[width observation](rank-gap-widths.md) shows one reason the
actual rows matter. In genuine gaps at n=43 and 50 even the head
history and every window's first-component width together repeat
in half the period of the marked word.

The [pruning argument](rank-cover-pruning.md) for simultaneous
maxima gives an unconditional upper bound on J and on the
bit cost of the merge counter. Using natural logs, it gives

    J(n) <= alpha^n exp(-a log² n + O(log n log log n)),
    a = 1/(4 log 2),
    alpha = sqrt(27/4) for even n, 4 otherwise.

It saves more than any fixed power of n over the corresponding sector
bound. The exponential base is still greater than one.

The [duration bound](rank-cover-window.md) saves a factor
of \(\exp(n^{1-\sqrt{c/a}-o(1)})\) over the sector bound
for endpoints witnessed within \(\exp(c\log^2 n)\) outputs,
for any \(0<c<a\). For polynomial durations the factor is
\(\exp(n^{1-o(1)})\). The proof combines
[initial waits](rank-erasure-scales.md) and
[cuts on different time grids](rank-erasure-weights.md)
with the [finite contact induction](rank-gap-capacity.md).
Reaching the displayed upper bound within its error term
would require \(p\ge\alpha^n\exp(-O(\log n\log\log n))\).

To approach the sector bound
within a factor \(\exp(c n^{1/4})\) for sufficiently small c,
the witnesses would need to contain
[every small isolated phase](rank-gap-tail.md) repeatedly
across both space and time.

Related reductions explain how much freedom there is in choosing
which interactions to count.

* [Longest free jumps](rank-release-adaptive.md) minimize the number
  of outer jumps. The earlier [recursive cover](rank-cover.md) bound
  also pays for work inside them.
* [Repeated contacts](rank-release-images.md) and
  [ordered rises](rank-release-order.md) restrict the required rows.
  [One chain per isolated interval](rank-cover-chains.md) suffices to
  test the resulting bounds. The choice of order leaves the asymptotic
  criterion unchanged after adjusting its parameters.
* [Two forward searches](rank-release-dual.md) enumerate the resulting
  packets. At n=69 there are nine. The [stopped prefix](mass-kernel-cover.md)
  gives a separate description of ordered contact times.
* For [descending covers](rank-ordered-capacity.md) by tick h the
  saving in the exponent is at least
  \(cn\exp(-C\sqrt{\log(2+h/n)})\) for the full band of n particles.
  At any fixed linear deadline even a scan omitting \(o(n)\)
  particles at the ends has a strictly smaller exponential base.
  The proof splits the reverse record at pushes and applies the
  [erasure estimate](rank-release-renewal.md) between them.
  The long links in the packed counter remain uncontrolled.

## Extracting the period from the last particle

For any word of h motions of the last particle, the generating series
counting Catalan rows with these motions, divided by the series for
all nonempty Catalan rows, is an integer polynomial of degree at most h.
The [coefficient formula](peak-gap-moments.md#an-exact-coefficient-for-the-packed-period-and-the-pulse-bit)
uses h = n+L−2. Sum the polynomials for words containing a run of n−1
right moves. The coefficient at degree n−1 is exactly min(L,p). A
second sum gives the terminal visit count for L >= p. Computing the
polynomials by enumeration still costs exponential work in h.

There is a separate [entropy bound for random rows](mass-kernel-launch.md#critical-geometric-occupancies).
With independent initial occupancies of law P(X=j) = 2^(-1-j) on
the integer line, the entropy of b sites through h inverse sweeps
is O(b + exp(O(sqrt(log(h+2))))) bits. This average over initial
rows gives no bound on the complexity of the specific packed lap.
The [critical gap law](terminal-critical-tail.md) bounds the
probability of a long string of active cuts over a finite horizon.

## Counting on one path with short moves

The [first-release test](terminal-release.md) reads a deletion record
until zeros first outnumber ones. The preceding balanced word gives
the first maximum length of the last prime and the state when it
shrinks. At residual width seven only 220 of 429 Catalan words are
possible, even allowing arbitrary larger sources.

The [turn counter](terminal-turns.md) treats each later change from
growth to shrinkage as another vertex. Two involutions join these
vertices into a graph. Starting from the packed vertex, sum the
weights on its component to get both counts.

    from terminal_component import packed
    print(packed(16))
    # period 466, two visits and 44 vertices

Each move needs O(n²) coordinate work, including any smaller return
it uses. The period weight is between one and 3n−4. Consequently
enumerating individual vertices still needs at least p/(3n−4) steps.

The [marked section](terminal-section.md) also works on every ordinary
cycle. Each move of the second matching has a [unique atom](terminal-atoms.md)
after [two independent removals](terminal-lifts.md). At width 69, the
168,414 directed moves on the packed component use 1,187 atoms.
Only two need the full width. Knowing an atom and the sizes of both
removed parts does not determine the next atom. Over all starting
rows the [atom alphabet grows exponentially](terminal-atom-growth.md).
Its exact rate β [exceeds 2.622027](erasure-join.md#a-bound-from-forty-observations).
One can [characterize 1/β](erasure-law.md)
as the largest possible leading deletion probability under a
stationary law with a specified conditional distribution.
A [row version](erasure-intervals.md) samples independent prefixes
as a time window grows in either direction. A local exchange of
two prefixes implements a sweep on the activation blocks.
The [same rate](erasure-traffic.md) counts width-n rows that
erase within n log n sweeps, and 1/β is the threshold in input
odds above which a randomly driven queue grows at least linearly.
For reverse erasure starting from [any initial row](erasure-uniform.md)
the minimum number of schedules of m growths has an exponential
rate \(\alpha\) with \(2.53615<\alpha\le\beta\).
The [deletion recurrence](erasure-polynomials.md) computes the
diagonal activation counts through width n in O(1.47^n poly(n))
work for fixed allowance.

A [given word of atoms](terminal-word.md) has independent tests for
the two exteriors. Their [generating function](terminal-word-series.md)
counts all realizations at every width, including cases with several
smallest realizations. The [last prime cut](terminal-profile.md)
records all the used code digits at both ends of each move. Even on
erodible examples it can hide part of the atom on the left.
[Counts for T prescribed displacements](terminal-cut-series.md)
take exponential work in T and polynomial work in the bit
length of the displacements.

For a [whole passage](terminal-passage.md), two integers specify the
tests that allow reuse at larger widths. The [table counter](terminal-table.md)
discovers these passages and includes failed tests in its cost bound.
Take a fixed range of sites and disjoint windows of length L/2 in one
packed lap, with the range starting at a mark and evolving independently.
Run each range by itself to the first mark at or beyond L. A subexponential
bound on the number of different shortened starts, uniform over the range
and long L, would suffice. The [silent site test](terminal-barrier.md)
allows more shortening, cutting the table from 327,786 to 166,947
entries at width 69. The [aligned counter](terminal-aligned.md)
uses every possible removal and needs polynomial work in n,
the length cutoff and the number of distinct shortened starts.
[First contacts of ranks](terminal-rank-transfer.md) describe
both removals and relate the bound to the rank merge count.
The required growth bound remains open.

## Running the exact counters

From this directory use

    g++ -O3 -march=native -std=c++17 layer_clock.cpp -o /tmp/snaperz-layers
    /tmp/snaperz-layers 50
    /tmp/snaperz-layers 69
    /tmp/snaperz-layers 224 1000000

The first two results are

| n | Packed rows examined | p | epsilon | T |
|---:|---:|---:|---:|---:|
| 50 | 219911 | 439822 | 0 | 439773 |
| 69 | 1125011 | 1125011 | 0 | 1124943 |

The third command reaches its cap and returns the last packed row.
The [layer method](layer-clock.md) uses successive disjoint
rank gates. The first idle layer certifies the period. At even
width [pairing particles](paired-layers.md) packs two layers into
one row. At odd width a [parity encoding](parity-layers.md)
implements a layer by Boolean operations. Work is O(np) bit
operations with O(n) working bits.

The [best unrestricted boundary supply](binary-clamp.md) at a
proper binary cut gives at most packed erasure time. At even
widths the [paired exit list](paired-exits.md) recovers every
ordinary deletion time from individual site queries. The
[descending jump counter](docs/notes/pulses/pulse-lift-dual.md)
accounts for the entire additional time in the actual period
using first hits on fewer ranks. At width 50 the first jump
accounts for 2,372 of 439,822 sweeps and the next 42 account for
the rest. A [shared table at ties](docs/notes/pulses/pulse-lift-ties.md)
charges both jumps and hits to distinct normalized positions
at a sequence of ties. Bounding their number is equivalent up
to polynomial factors to the rank merge problem.

For a first visit in either direction from an arbitrary state use
the [event counter](event-clock.md). It returns an ordinary row
at the hit or cap, so it can be restarted or composed with a
different method. It can also certify a permanently empty tail.

    g++ -O3 -march=native -std=c++17 event_clock.cpp -o /tmp/snaperz-events
    printf '3 0 0\n1 2 1 0\n' | /tmp/snaperz-events
    python3 wall_wait.py /tmp/snaperz-events run 24 395
    python3 wall_reflection.py /tmp/snaperz-events solve 56

An idle layer can also complete a return from one tail visit
to the next by reflection. The [cut 120 certificate](wall-reflection.md)
uses this symmetry to count an exceptional wait of 371237019715
sweeps for pile 392. Its balanced input lies on a separate erodible
orbit with period 371237020808 and 58 terminal visits. The proof
of disjointness from the packed root uses only the gap and the
two fixed points of the reflection.

The [independent pairs construction](reflection-packets.md) includes
this example. There are exponentially many erodible candidates for the
other end of the [two-return path](peak-gap-pair.md), even with the
sixteen-zero section and both known colors. They pass the even-sector
test at even widths. The [ramp tests](ramp-invariants.md) also force
any invariant linear score using two invertible letter matrices of
dimension o(n^0.25) to be constant on these promised inputs, even
when fitted anew at each width.

## Counting the beginning of a packed trajectory

The [rank reflection verifier](carry-return-layers.md) shows that
p is at least n+877222 for every n >= 64 and at least n+200006156
for every n >= 224. A [center search](carry-return-centers.md) uses
at most one candidate per constant-width erasure stage. Computing
the terminal gaps for these stages can still be expensive.

The [first two pulls](wall-opening.md) occur at every cut by
phase n+908 from the packed root, sharp at n=28, cut 16. Their
histogram over all cuts takes O(log(n+1)) bit operations. At
cut 120 these initial pulls can never supply pile 392.

The [window counter](wall-window.md) counts visits and transfers
over a specified number of sweeps from the all-ones phase n-1.
For 246317 sweeps and n >= 5376, increasing n by 64 adds exactly
1823111 active pulls. The entire sequence of terminal visits
in that window has period 32 in n. Both
steps are minimal for their respective rules. The two fixed
horizons have [lookup tables](results/wall-window.jsonl) with
explicit construction costs. The general construction still
depends on the sweep horizon.

    python3 wall_totals.py lookup 1000000000000000000 246317
    g++ -O3 -march=native -std=c++17 wall_window.cpp -o /tmp/snaperz-window
    python3 wall_window.py /tmp/snaperz-window 512 475 --site 120

## Two recursive approaches to the packed problem

**Fix a site and vary the mass.** At a pull of a positive pile
through a cut the earlier cells have a [stopped code](peak-gap-code.md)
ending in one. The gaps between its ones form an address. Each
address has a minimum mass, a length at that mass and a partner
under time reversal. These three data are independent of the
incoming pile. The [wall recurrence](wall-stacks.md) builds the
data one site at a time and counts a packed lap by summing
interval lengths along a path between reflection-fixed ends.

* [An integer register](wall-ports.md) contracts repeated short
  moves by division. At width 34 the 3492 positive runs use 103
  outer ports. The recursive searches are additional work.
* [Even masses](wall-even.md) allow half-sized digits and need no
  register on the diagonal, including inside the recursive queries.
* [Every physical cut](wall-cut.md) gives a return composed of
  a free run of the tail, a run of injections and a free run
  of the whole suffix. [Low address masses](orbit-method-wall.md)
  give a direct crossing in a restricted range. A separate
  [moving-cut recurrence](orbit-method-cut.md) assembles both
  forward and inverse jumps from smaller powers and first events.
* In the [forward passage recursion](terminal-projection-passages.md)
  every smaller passage starts at a projection of an actual packed
  phase. With cut m, no passage of rank j with 3j < m+2 occurs.
  The number of distinct projections near m and the number of
  releases still need bounds.
* Allowing every positive arriving pile gives a finite prefix
  set exactly at [cuts 1, 2, 3, 4, 7, 8 and 16](wall-kernels.md).
  Even with only one extra pair, [cut 27](wall-control.md)
  reaches 35416 of 35430 minimum-mass targets starting with
  the sixteen-site code. The other 14 lie on a single erodible
  native orbit. Arbitrary choices at successive pulls can
  overestimate what one real suffix supplies.
* With d hidden cells, the [projected component](prefix-thresholds.md)
  uses the same labels at all surpluses. [Last-digit intervals](prefix-stacks.md)
  compress this closure. A [32-level descent](prefix-blocks.md)
  proves exponential growth at any fixed positive ratio of hidden
  to visible cells. With sublinear but growing d the
  [alternating lifts](prefix-allowance.md) give at least
  \((27/4)^{d+o(d)}\) labels. The [physical lift](prefix-lift.md)
  selects the actual lap and reduces to five possible slots per
  label with two hidden cells.

For example these independent forms give the same diagonal count.

    from wall_cut import Cut
    from wall_even import Even
    from wall_ports import Ports
    n = 28
    print(Ports().count(n), Even().count(n))
    print(Cut().count(n, n, 16))

**Grow a tree by adding particles.** The [two Dyck orders](terminal-recursion-dyck.md)
match steps in the stopped tree and in ordinary time.
There are [sparse queries](terminal-recursion-sparse.md) at even
mass and an [all-mass construction](terminal-recursion-growth.md)
with explicit durations for stationary steps. The
[weighted seed](terminal-recursion-family.md) includes the
sixteen-site reduction with exponents 31 and 435.
[Translation of a suffix](terminal-recursion-translation.md)
skips entire periods. [Local margins](terminal-recursion-local.md)
also allow [maximal partial jumps](terminal-recursion-intervals.md)
using ordered searches.

The [work bound](terminal-recursion-bound.md) isolates a specific
unresolved count. At ordinary width n let D=n-2 and choose a cut
after k digits with h=D-k+1 at least three. In the specified
memoized algorithm count the distinct queried names truncated
to k digits, including shorter names, over **all** types of
main recursive queries. Call this count P_k. The total work is
at most

    poly(n) P_k exp(O(h)).

Thus it would suffice to prove P_k=exp(o(n)) for some h=o(n).
The existing bound controls only the work per truncated name.
At [width 40 with h=7](terminal-recursion-bound.md#where-the-queries-occur),
the packed loop touches 1384 projected names. The full recursion
uses 825357, including 801108 shorter than the cut.
For the weighted family of dimension M, the dependence on arbitrary
binary exponents d,q is polynomial in log(2+d+q), with an
exp(O(M)) factor.

## Where a subexponential bound does hold

The [colex sweep](colex-sweep.md) is a cyclic increment followed
by ordered corrections. For a word of L corrections, let w be
the longest consecutive run of ranks in its support, ignoring
the first two identity corrections. The
[separated carry algorithm](colex-carries.md) computes the period
and number of terminal visits in

    poly(n+L) binom(n+w,w)^2

bit operations, counting table construction. This is subexponential
for w=o(n) and polynomial L, including the modification that
omits every ceiling(sqrt(n))-th rank. Some such variants have
[exponentially long laps](colex-split.md). The actual correction
word has w=n-3 for n at least three. At n at least four,
[one packed transition](colex-seams.md) requires every correction
in increasing order as a subsequence, even when the schedule may
depend on the current state. This leaves open computing only the
period and visit count or handling many corrections in one operation.

## What other families establish

The following results delimit several ways to extrapolate from
simpler inputs. The hypotheses on the states matter in each case.

| Result | Scope |
|---|---|
| [Fixed-width dichotomy](orbit-method-mass.md) | At fixed width and growing mass the packed period is eventually affine or its ratio to the mass diverges. Width 12 is the first example of the latter. |
| [Support reconstruction](support-wave.md) | At n at least six, 2n-6 consecutive support masks suffice and are optimal on all Catalan states. For n at least seven, the unique pair causing the final ambiguity is silent. |
| [Two-clock minimum](orbit-method-margin.md) | The minimum margin for positive erasure marginals is zero at widths 2 and 4 and one elsewhere. There are exponentially many unrestricted witnesses. |
| [Base-four dividers](frontier-divider.md) | [Many labelled erodible cycles](divider-growth-labels.md) have periods of order n^(23/5) via an [alternating clock](divider-growth-clock.md#an-alternating-clock). A separate [cubic family](divider-growth-access.md) has polynomial-time random access in binary width and time. |
| [Silent computation](frontier-six.md) | Occupancy at most six allows iterated reversible circuits, even within the [stopped basin](scanner-basin.md) with a [bounded range of stopped clocks](scanner-clock.md). |
| [Period spectrum](period-spectrum.md) | Exponentially many distinct primitive periods coexist at the same width. An [interval pairing bound](interval-spectrum.md) therefore excludes small simultaneous encodings by that method in every state order. |
| [Local clocks](clock-locality.md) | On the whole even Catalan domain an exact additive phase potential needs terms involving at least (n-2)/4 augmented cells. [Canonical data alone](clock-window.md) already rule out pair clocks in three residue classes. |

These are restrictions on particular methods or results about other
cycles. None proves an exponential lower bound on counting the one
packed orbit at each width.
