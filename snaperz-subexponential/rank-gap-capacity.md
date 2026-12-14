# A subpower loss in the exponential rate for finite rank covers

Let \(C_n(h)\) count normalized Catalan rows of n particles on
which **every rank cut** meets somewhere in ordinary times
\(0,\ldots,h\). We may instead use inverse time. Put \(\alpha=4\)
for unrestricted rows, or \(\alpha=\sqrt{27/4}\) when restricting
to the [two even sectors](paired-layers.md). With absolute positive
constants c and C, write
\[
                        B_h=\exp(C\sqrt{\log(h+2)}).
\]
Constants in this notation can increase between estimates.

**Theorem.** Uniformly for \(n\ge1,\ h\ge0\),
\[
                C_n(h)\le C\alpha^n\exp(-c n/B_h).             \tag{1}
\]
The same bound holds at width n for distinct normalized
[merge endpoints](rank-merge.md) having a witness of at most
\(h+1\) outputs. Pool over all ambient widths and trajectories
in the chosen class. This saves \(\exp(n^{1-o(1)})\) at every
polynomial horizon. It permits arbitrary terminal slack, extending
the [balanced activation bound](erasure-operators.md).

The [sharper duration estimate](rank-cover-window.md) allows
\(B_h=\exp(2\sqrt{\log 2\ \log(3+h)})\log^{O(1)}(3+h)\)
in (1). The argument for the weighted tail below squares
this scale.

For independent critical geometric gaps, let \(N_h\) be the index
of the first cut still free throughout these observations. Then
\[
       \Pr(N_h\ge k+1)\le C\exp(-c k/B_h),\qquad
       \mathbb E\exp(c N_h/B_h)\le C.                          \tag{2}
\]
The [rank transfer matrix](terminal-rank-transfer.md#counting-activated-neighborhoods-at-arbitrary-excess)
at any slack weight from zero through two has spectral radius
at most \(4\exp(-c/B_h)\). This improves the previous losses
\(h^{-1/2-o(1)}\) at weight one and
[\(h^{-2/3-o(1)}\)](terminal-critical-tail.md) at weight two
to \(h^{-o(1)}\).

The proof repeatedly removes a terminal segment near the **last
visit to the largest level**. A long segment supplies a growth
record in the sense of [reverse erasure](rank-release-renewal.md).
Short segments with no level drop are primitive balanced words.
They have total normalized weight strictly below one. This
permits multiplying the savings through many level changes.

## Maximal span and reusing a prefix

Take h+1 ordinary outputs \(x(0),\ldots,x(h)\) and number sites
from zero. The first particle is at zero. Let m be one plus the
largest site ever occupied on these outputs, and \(d=n-m\).
Coverage of every rank cut is equivalent to positive occupancy
somewhere on the interval at **each** of the first m sites. A
missing interior site permanently separates two positive masses
over this window. Conversely if a rank cut stays free then its
right head stays fixed and the preceding site stays empty.
All intermediate sites traversed by a particle are occupied
somewhere since it moves by at most one.

Let \(F_{n,d}\) count last rows with this coverage and this d,
fixing h. Include \(F_{0,0}=1\). With
\[
   H_i(t)=\sum_{j<i}(x_j(t)-1),\qquad d_i=\min_t H_i(t),
\]
we have \(0=d_0\le\cdots\le d_m=d\).
A **visit** \(H_i(t)=d_i\) for \(i<m\) implies \(x_i(t)>0\).
Indeed on a maximal run of zeroes at i the preceding surplus
is constant. At a transition into the run the preceding gate
absorbs a positive pile, so the surplus was smaller just before
the run. At a transition out it sends one unit, again giving a
smaller surplus. At least one of these transitions exists by
coverage. Evaluating \(H_{i+1}\) at every time now gives the
monotonicity, as in the
[excess argument](terminal-critical-tail.md#activated-prefixes-with-excess).

Here is the observation allowing induction. At **any** time t
keep the first j sites, of mass \(j+e\), and pad them with e
zeroes. This is a Catalan row. Run it in isolation over the same
time interval, forwards and backwards from t. It still visits
all j sites. A site empty at t has its first positive time in
either direction determined by the prefix through that site.
While empty its right gate is idle, and on forward activation
that gate preserves positivity. In reverse it is idle on the
empty input. Thus any required first hit survives the projection.
The new sites beyond j were initially empty, so no hole can lie
between j and any of them that becomes occupied. Consequently
the isolated last row is counted by
\[
                         \sum_{f=0}^e F_{j+e,f}.              \tag{3}
\]
The prefix at t is recovered from this row, t and j. In
particular the new span may grow beyond j. Keeping the same
horizon in (3) is important.

In the even sectors use only cuts of **even prefix mass**.
The projected row is then still in a sector. At each pair of
the form \((0,\mathrm{even})\) or \((\mathrm{odd},\mathrm{odd})\),
the cumulative mass before and after the pair is even. A cut
of even prefix mass inside a pair has left cell zero, which
allows zero padding. The possible unpaired even head causes
no exception.

## Three removals

Write \(b=1\) in the unrestricted case and \(b=2\) in the
paired case. Choose an integer scale \(L\ge6\) below. Work at
the last constant level starting at
\(u=\min\{i:d_i=d\}\). Among \(u\le j<m\) with \(j+d\)
divisible by b, take the rightmost final visit \(H_j(h)=d\)
if one exists. Otherwise take the smallest \(j\ge u\) with that
divisibility, provisionally allowing \(j=m\). A final visit
of odd prefix mass in the paired case can occur at most one
site beyond j. Indeed the preceding pile is odd. If the site
is strictly beyond u, then the preceding surplus is at least d,
forcing that pile to be one and giving a visit of even prefix
mass one site earlier.

### Short balanced suffix

When \(m-j<L\) and j was a final visit, cut there at time h.
The suffix on \(j,\ldots,m-1\) is balanced Catalan. It has no
internal balanced cut at a multiple of b. Let \(P_k\) count
such primitive suffixes of length k. Then
\[
                       \sum_{k\ge1} P_k\alpha^{-k}\le 2/3.     \tag{4}
\]
In the ordinary class the value is \(1/2\), by unique splitting
at all balanced cuts and the Catalan sum two. In the paired
case the suffix is in one of the two sectors, since its endpoints
have even cumulative mass. Within either sector one splits freely
at even balanced cuts. In the staggered sector the cell before
such a cut is zero and the next is positive even. The generating
series for the entire sector, including empty, has coefficients
\(\binom{3r}r/(2r+1)\) at width \(2r\). Its value at \(4/27\)
per pair is \(3/2\), so the primitive series has value \(1/3\)
in each sector. This proves (4). A suffix and the projected
prefix in (3), with \(e=d\), recover the row directly.

### Short level drop

If \(m-j<L\) but there was no final visit of the required
parity, then \(u>0\). Move the cut to \(j=u-1\) at a visit
there, at some time t. Its surplus is now strictly below d.
In the paired case, if the prefix mass is odd, move j one
further site left at this same time. Its last pile was odd and
positive, so the surplus cannot increase and the prefix mass
is now even. With \(e=H_j(t)\), put \(r=d-e\ge1\) and
\(k=m-j\le L+2\).

Give t and the k removed cells, of total mass \(k+r\), and use
(3). There are at most \(C\alpha^k C^r\) choices for these
cells. In ordinary units evaluate the independent pile series
at \(1/2\). In the paired case each complete pair has mass
series \(1/(1-z^2)^2\), by the
[sector count](mass-kernel-rank.md#counting-at-many-simultaneous-maxima).
Evaluate at \(z=1/\sqrt3\), allowing arbitrary boundary cells
at bounded cost. All sites beyond m are zero at t. Sweep the
recovered row to h.

### Long crossing

If \(m-j\ge L\), increase j by two in the paired case only.
Now \(k=m-j\ge L-2\). There is no final visit strictly between
j and m. Start at a visit to \(i=m-1\). The pile there is one
since the first i sites already contain \(n-1\) particles.
Follow the [ordinary marker](rank-release-speed.md#heights-and-the-marker)
leftwards to j. At each visit to \(i>j\) the effective pile
immediately to its left is \(1+d-H_{i-1}(t+1)\), hence zero
or one. At zero the marker stays. At one it moves left.
Either way it stays at a visit. It must reach j by h.

Give the first time t of arrival at j, the prefix in (3) with
\(e=d\), and the moves in reverse order. A reversed move
appends a singleton to the current unpadded prefix and applies
the inverse sweep. A reversed stay applies the inverse to a
prefix ending in zero. This starts with a move and recovers
the first \(m-1\) cells at the initial visit. The last pile
there was one, and all later sites were zero. The record length
gives the visit time from t, allowing recovery of the final row.

In the paired case the first forward move is forced, and all
subsequent moves or stays occur in equal pairs. To see this,
let P be the parity of the first sites of the good pairs.
It alternates each tick. A visit with odd prefix mass is inside
a pair, requiring \(P=d\bmod 2\). At such a visit the preceding
pile is one. An even carry enters that preceding pair, so the
effective pile before the marker is positive and the move is
forced. Here even carry follows by propagation through complete
good pairs. At a visit of even prefix mass when \(P=d\bmod 2\),
moving would land at an odd-mass visit in the wrong phase.
Thus after the initial odd-mass visit and forced move, the next
two ticks either both move or both stay. Stopping at j of even
prefix mass completes a pair. In reverse omit just the last
forced move for counting.

Apply the [uniform growth record estimate](rank-release-renewal.md#multiplying-the-savings)
to the **arbitrary** supplied prefix. There are \(k-1\)
growths, or \((k-2)/2\) paired growths with the forced step
omitted. With \(B=\exp(C_0\sqrt{\log(h+2)})\) and \(L\ge K B\)
for sufficiently large fixed K, the record count is at most
\[
                       C\alpha^k \exp(-c k/B).               \tag{5}
\]
This counts all possible durations together. The paired
normalization is \(27/4\) per pair.

## Summing the recursion

Choose
\[
 L=\lceil K B\log(h+2)\rceil,\qquad
 Q=K'(h+1)(L+2),\qquad \theta=\eta/L,
\]
with small fixed \(\eta>0\) and sufficiently large K and \(K'\).
We claim
\[
                         F_{n,d}\le\alpha^n e^{-\theta n}Q^d. \tag{6}
\]
Induct on n. The possible deficits in (3) cost at most
\(Q^e/(1-1/Q)\). After dividing by the claimed bound and
leaving the common factor \(1/(1-1/Q)\) outside, the three
contributions are bounded by
\[
\begin{aligned}
 &e^\eta(2/3),\\
 &C(h+1)(L+2)e^{2\eta}\sum_{r\ge1}(C/Q)^r,\\
 &C(h+1)\sum_{k\ge L-2}\exp(-ck/B+\theta k).
\end{aligned}
\]
Indeed the drop removes \(k+r\) particles and loses r units of
deficit. The other cases remove k particles. The choices of
length already specify the cut. In the last case the starting
visit time need not be paid separately. Choose \(\eta\) to
keep the first term below \(3/4\), K to make the last below
\(1/16\), and \(K'\) to make the middle below \(1/16\)
and absorb the common factor. This proves (6).

At \(d\le\theta n/(2\log Q)\) sum (6) by a geometric series.
For larger d count all rows supported on the first \(n-d\)
sites by the same pile series as at a short drop. The cost is
\(C\alpha^n 2^{-d}\) or \(C\alpha^n(2/3)^d\), respectively.
Since \(L\log Q\le\exp(C\sqrt{\log(h+2)})\) after enlarging C,
this proves (1).

A witness ending at the row to be counted gives contact coverage
on the isolated inverse orbit through time h. Additional earlier
outputs do not hurt. The normalized row is Catalan by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
In a paired ambient trajectory every odd rank cut always meets.
A free exterior therefore has even rank, and cutting along a
free gap and translating preserves the two-sector condition.
The preceding and following unoccupied sites allow the partial
pairs at the ends to be padded with zeroes. This proves the
endpoint assertion.

## Critical slack and transfer

For k independent geometric gaps with probabilities \(2^{-1-j}\)
write \(d_0'=k-\sum g_i\) for their initial slack. Every covered
list is Catalan. By the
[finite stopping law](mass-kernel-launch.md#geometric-gaps-and-renewal)
the probability in (2) is the sum of \(4^{-k}2^{d_0'}\)
over covered lists of k gaps. For \(d_0'\le c_1 k/B_h\),
use (1) at \(n=k+1\) and absorb this weight for sufficiently
small \(c_1\). Larger slack costs at most
\(\exp(-c_2 k/B_h^2)\) by the exponential bound on a sum of
independent geometric variables of mean one. Their centered
log moment generating function is \(O(s^2)\) near zero.
Increasing C in \(B_h\) gives the first assertion in (2).
For the second use
\[
 \mathbb E s^{N_h}=1+(s-1)\sum_{k\ge0}s^k\Pr(N_h\ge k+1)
\]
with \(s=\exp(c/B_h)\) and smaller c. The transfer bound now
follows by [coefficient growth](terminal-rank-transfer.md#counting-activated-neighborhoods-at-arbitrary-excess)
and monotonicity in the slack weight.

## What remains and checks

For the packed lap with period p one can combine (1) with
\[
             J(n)\le C\alpha^n e^{-cn/B_h}
                       +n(n-1)p/(h+1).
\]
Indeed the estimate sums geometrically over widths. Each longer
witness ends at a first contact after at least \(h+1\) free
ticks at one internal cut. For a fixed cut these gaps are
disjoint. At a single close the possible ranges for that cut
are nested as the start moves earlier, so there are at most
n of them.
This split still leaves the growth of the long witnesses open.
With the crude sector bound on p it gives only a saving of order
\(\exp(\Omega(\log^2 n))\) over the exponential bound, already
known from [simultaneous maxima](mass-kernel-rank.md).

The [implementation](rank_gap_capacity.py) exhibits the three
codes and their inverse. The [tests](rank_gap_capacity_tests.py)
check all Catalan phases through width nine at five horizons,
including sector preservation, the shorter window's activation
and exact reconstruction. They check primitive counts through
width ten and the isolated even packed witnesses through width
18.

    python3 -m unittest rank_gap_capacity_tests test_rank_release_speed \
        test_rank_release_renewal test_terminal_rank_transfer
