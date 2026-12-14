# Hiding full events while exposing every proper row

For any connected periodic Catalan trajectory, knowing the first
component's width on **every window** determines the entire
[chronological event forest](rank-gap-leaves.md) with its row labels
removed. Here connected means that every cut meets somewhere on
the cycle. Use the two-sided periodic extension and measure event
times relative to a distinguished tick. On the packed orbit the
return separates successive copies of the forest.

There are connected Catalan trajectories of unbounded widths n
with the following simultaneous properties.

* The period p and both productive alphabet sizes M and K are
  \(2^{\Theta(n)}\).
* All window widths, the head, the event forest and the exact
  labels on **every proper vertex** jointly have a period of
  \(O(\log^2 n)\). There are just \(O(\log^3 n)\) distinct
  proper vertices.
* Each individual site occupancy or rank position has period
  \(O(n\log^2 n)\). Even after adaptively asking for the entire
  two-sided histories of \(o(n/\log n)\) sites or ranks, there
  remain exponentially many possible full-width letters at a
  single distinguished phase of the visible observations.
  These alternatives occur **on the very same lap**.

These are variants of the [active spectrum products](local-history-spectrum.md)
with a permanently empty terminal site. They rule out generalizing
a small-sensor argument to arbitrary connected trajectories. They
give no such asymptotic obstruction on packed laps or on erodible
inputs. The width loss on two actual isolated cycles in packed gaps
below is only a factor of two.

## Reading the unlabeled forest

Write \(w(s,t)\) for the width of the first component in the
union of contacts on outputs s through t. The
[free ages](rank-gap-widths.md#even-all-window-widths-can-miss-a-phase)
\(F_i(t)\) give this as the largest i with \(F_i(t)\le t-s\).

Begin at leaf h with cut one and witness \([h,h]\). Suppose
the current witness is \([s,t]\) with \(b=w(s,t)<n\). Cut b is
free throughout and every earlier cut has met in that window.
Consequently
\[
  u=\max\{j<s:w(j,t)>b\},\qquad
  v=\min\{j>t:w(s,j)>b\}
\]
are exactly the preceding and following contacts at b. The parent
has cut b and witness \([u+1,v]\). Iterate until reaching width n.
Thus the observations recover the entire path, including every
cut, width, time and witness duration. Two paths share an event
exactly when the cut and event time coincide. This also supplies
the ordered child lists, leaf offsets and the choice of which
vertex is the [retimed letter](rank-gap-leaves.md#last-leaves-and-their-ages)
at each tick. The width rule reconstructs **occurrences**.
Identifying types across the forest still uses row equality.

Let m be the greatest proper first-component width attained on any
window, defaulting to zero. Supplying the first m particle positions
at every tick now gives every proper row label. This suffices even
when later ranks are needed to determine which cuts are free.

For the three [packed gap examples](rank-gap-widths.md) the
[calculation](rank_gap_sensors.py) uses the isolated cycle of
their first component. In the table d is the joint period of
all window widths, paths and proper labels. Full counts the
distinct full-width retimed letters.

| Packed width | Isolated width | p | m | d | M | K | Full |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 39 | 11 | 23 | 8 | 23 | 35 | 23 | 23 |
| 43 | 9 | 42 | 7 | 21 | 34 | 24 | 6 |
| 50 | 24 | 120 | 20 | 60 | 52 | 41 | 6 |

In the last two examples shifting by d preserves all proper
retimed letters and changes every full one. These examples use
ordinary cyclic observations, with no finite boundary tags.

## Two initial scanners delay the first component

Use the [spectrum scanner](local-history-spectrum.md#2-a-counter-and-its-active-marker)
with b bits, L passes per application, T sweeps per pass, mass N
per scanner, and marker offset \(\delta=i+2<T\) between successive
scanners. Write \(d=LT\). Here L is even and exceeds 100,
and \(L,T,N=\Theta(b)\).

Keep the entire instruction schedule of a spectrum scanner.
Instead of initializing a clean counter, set the B stream
identically zero and the A stream to ones except for one zero.
Include the respective controller bits as position zero of both
streams. The starred corrections all vanish since the B values
remain zero. Each lane has \(L-1\) exchanges, so one pass rotates
each stream by one position. The controller reads the initial
position \(-s\bmod L\) at the start of pass s. The marker is
therefore active exactly once in L passes. The marker itself
restores the controller and has unchanged timing. All instructions
have lengths and masses independent of their input bit.

Use two such scanners, placing their missing A bits at positions
0 and \(L/2\) respectively. Follow them by an ordinary modulus-one
scanner and the unpadded spectrum product, giving the sequence

    delay 0, delay L/2, 1, q_1, 1, q_2, ..., 1, q_r.

Take \(r=\lfloor(2^b-1)/b\rfloor\) and use the largest powers
of r distinct primes up to \(2^b\) for the \(q_j\). As in the
[spectrum construction](local-history-spectrum.md#4-fitting-the-width),
each exceeds \(2^{b/2}\).

Use the same [three-sweep joins](local-history-seams.md#3-active-joins)
at the prescribed offsets. Their only requirement on the receiver
is its header at fixed offsets during the marker pass. That
header follows from the marker letter four and the subsequent
code ones independently of the controller. An outgoing interaction
modifies only the last retained site and the first two sites of
the next scanner. The changes are fixed by the outgoing marker
schedule. The last retained site of a delay scanner is positive
only within the T ticks starting at its active marker, including
the coupled trajectory. At least one such hit occurs and the
active marker uses every retained site.

The product is Catalan as before. Its width and period are
\[
          n=(2r+2)N=\Theta(2^b),\qquad
          p=d\prod_{j=1}^r q_j=2^{\Theta(n)} .
\]
Indeed d is a period of both delay scanners and \(dq_j\) is the
primitive period of scanner \(q_j\). The
[clipping argument](local-history-spectrum.md#3-joining-the-counters)
recovers the isolated scanners in order. Even where an incoming
interaction changes two sites, choose any time outside such an
interaction after recovering its schedule. Thus every \(dq_j\)
divides the joint period. Every retained site is used within that
period, so no rank cut remains free forever.

## Why every proper width stays in the first three scanners

Let \(g=3N\) and \(H=6T\). The active marker starts of the first
two scanners differ by \(d/2+\delta\) modulo d. Even the shorter
cyclic separation exceeds \(H+T\). In any H consecutive outputs
at least one of the first two last retained sites is therefore
always empty. At that boundary the prefix has exactly its own
mass (N or \(2N\)), so the corresponding rank cut stays free.
In particular \(F_g(t)\ge H\) for all t.

In contrast every rank cut from g onward meets within every H
outputs. All retained sites from the third scanner's last site
onward are used during such a window, by the
[ordinary marker schedule](local-history-spectrum.md#3-joining-the-counters).
If such a cut stayed free, the right particle would be fixed and
the site immediately preceding it empty throughout. At a time
when the third scanner has no outgoing interaction the first
three scanners contain exactly g particles, placing that empty
site at or beyond the third scanner's last site. Such a time
exists since the outgoing runs are separated and each lasts
only 48 ticks. This contradicts site coverage.

Hence \(F_i(t)=F_g(t)\) for every \(i\ge g\). Every window
either has first-component width below g or reaches n. The first
g ranks always lie in the first three scanners since a temporary
outgoing interaction only raises the mass there. Their position
histories have period d. Thus the whole vector F, the head, the
entire forest geometry and all proper rows have period d. Every
productive event has cut below g, by following paths from cut
one. There are fewer than \(gd=O(\log^3 n)\) distinct proper
vertex types.

Choose a full event and its last leaf h. Such a leaf exists
because paths reach full width and the leaves at a full event
lie within its finite witness. At \(h+jd\) the retimed letter
also has full width, with the same cut and the same offset to
the event. The \(p/d\) choices \(0\le j<p/d\) give different
full rows by primitivity. Both K and M are at least \(p/d\).
The upper bound follows from at most n events per tick.

## Even adaptive access to entire histories

Each site has period dividing d or some single \(dq_j\) since
it reads at most its own scanner and its predecessor. The same
holds for each rank. In fact after scanner k the cumulative
mass is \(kN+e_k\), with \(e_k=0,1,2\) according to its outgoing
interaction. All excess particles sit on its last retained site.
Thus for a rank in \(((k-1)N,kN]\) either the preceding scanner's
excess fixes its position or the local occupancy row and incoming
excess suffice. Consecutive scanners involve at most one nonunit
modulus. In particular every individual period is at most
\(d2^b=O(n\log^2 n)\).

Consider the \(p/d\) distinguished phases just identified.
For each fixed sensor, even its full bi-infinite trace there
depends at most on j modulo a single \(q_i\). Follow any branch
of adaptive requests for s sensors and hold those at most s
residues fixed. All completions take exactly that branch, with
identical responses. By coprimality at least
\[
             \prod_{\text{smallest }r-s\text{ moduli}} q_i
                \ >\ 2^{b(r-s)/2}\qquad (s<r)
\]
different full labels survive. This is exponential for
\(s=o(n/\log n)\), even with the whole visible forest given.
The assertion concerns uncertainty about the central letter
given observations at an unknown phase. It does not impose a
running-time lower bound for counting the period.

The order of this sensor threshold is tight for distinguishing
these phases. For each prime dividing one of the \(q_i\) take
one site whose period has the highest power of that prime in p.
Such a site exists because the least common multiple of the
site periods equals p. Together with the known spacing d these
at most r site periods have least common multiple p, so no
nonzero shift by a multiple of d preserves all selected histories.

## Checks

The [tests](rank_gap_sensors_tests.py) compare the decoder with
the nearest-contact rule through packed width 14 and on the
three isolated cycles. They verify the instruction certificate,
the two rotated stream encodings, the marker offsets and the
integer ambiguity bounds. The large examples use compressed
scanner descriptions. No exponential lap is enumerated.

    python3 rank_gap_sensors.py
    python3 -m unittest rank_gap_sensors_tests test_local_history_spectrum
