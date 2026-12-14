# How long a branch can keep most of its duration

In the [finite prefix recursion](rank-gap-finite.md) every path
of right pieces has depth \(O(n/\log(n+1))\), even without any
period test. This is sharp for a **single connected Catalan lap**
of unbounded width. The same examples work after clipping by
[finite individual support periods](rank-gap-escape.md).

More precisely, there are connected inputs of width n and period P
with a path of \(\Theta(n/\log n)\) steps. Each step discards
\(\Theta(\log n)\) particles and loses only \(O(\log n)\) outputs.
All the clipped intervals have length above \(P/2\), and every
selected orbit has an individual binary support of primitive
period P. Here \(P=\Theta(n)\). One can instead use r copies of
a block of width \(N=\Theta(b)\), for a parameter b and
\(2\le r\le\lfloor L2^b/10\rfloor\) with \(L=\Theta(b)\). Then
\[
             n=rN,\qquad P=\Theta(b^2 2^b),\qquad
             \text{depth}\ \ge r-1.
\]
Thus even for superpolynomial durations one can have order
\(n/\log P\) nearly unchanged successive intervals. With r fixed
the durations are exponential in n.

The construction uses permanently empty trailing sites. It leaves
open the depth bound on packed laps and the complexity of actually
counting. In particular many successive large pieces need not
mean there are many *choices* of a large piece.

## An upper bound and a restriction on branching

Use lengths after any of the stated clippings. A child of length m
whose width drops by d has \(m<4^d\), by the
[closing bound](rank-gap-finite.md#intrinsic-blocks-and-child-lists).
It is also strictly shorter than its parent. The splitting cut
meets somewhere in the connected parent and stays free throughout
the child. Thus a path of h steps has child lengths at least
\(h,h-1,\ldots,1\), giving
\[
                    n \ \ge\ \sum d\ >\ \log_4(h!).
\]
On a path staying above length U the simpler bound
\(h<n/\log_4 U\) applies for \(U>1\).

Two children cannot **both** retain more than half of each
dimension. Indeed, before any sharing choose one occurrence of
each vertex. All its right pieces are disjoint rectangles in
particle rank and time, including across vertices. An ancestor
and descendant can overlap in time but the descendant is on
the left. Incomparable occurrences have disjoint leaf intervals.
Clipping and discarding duplicates preserve disjointness. Hence
among paths retaining more than half of each dimension at every
step there is at most one continuation, even on packed inputs.

## A rare marker

Use the [spectrum scanner](local-history-spectrum.md) with its
eight-unit controller and ordinary instructions. Keep its marker M,
a four followed by 27432 zeros. Add the fixed tape word
\[
             U=0^{83204}1\,0^{154820}1\,0^{5060}1\,0^{359456}.
\]
It emits itself and complements both controller bits. During U
the physical tail samples at offsets from site \(i+2\) visit
precisely offsets 0 through 8. Here i is the scanner index in
[the timing formula](local-history-seams.md#2-timing-the-last-occupied-site).
These finite identities hold on all four inputs. The
[certificate](rank_gap_depth.py) uses the ordinary gate verifier
on all three positive letters, including the tail samples. The
zero runs use whole-cycle reduction on Catalan registers of mass
at most nine. Use U M U to restore the controller and make M active
exactly on entering bits \((1,1)\).

Use a b-bit counter, \(b\ge2\), with an extra wire zero recording
whether **all b bits are one**. Wires \(1,3,\ldots,2b-1\) hold
the bits low first. The intervening even wires are clean workspace.
On both sides of [binary increment](frontier_six.py) apply the
same reversible test. Compute the successive prefix ANDs through
the penultimate bit into the even wires, toggle wire zero by
the final AND and uncompute. The first test clears the flag and
the last restores the correct new one.

Use the [two moving streams](frontier-six.md#2-a-layout-avoiding-the-exceptional-input)
and their ordinary and starred exchanges, physically implemented
by the spectrum scanner. The number L of passes per application
is \(\Theta(b)\). There are linearly many gates with bounded spans
and bounded changes of addresses between neighbors except for
constantly many jumps of order b. Thus the sum of decreases in the
scheduling rule is \(O(b)\). One pass has \(L-1\) instructions on
each lane. Move the first ordinary B exchange ahead of the initial
ordinary A exchanges. This preserves the order on each lane and
all starred addresses. Immediately after this B exchange insert
the sole U M U.

At pass s within an application, numbered from zero, the entering
controller there is
\[
                         (A_{-s},B_{1-s})
\]
with indices modulo L. Only A positions 0 through 3 can ever
be nonzero. On the final three passes all scheduled changes
have finished by the slack \(20\cdot(2b)+8\) in L. Thus positions
2 and 3 there are zero. At position 1 the B address is 2,
permanently zero. At position 0, pass zero, \(A_0=1\) and
\(B_1\) is the flag. This proves that exactly one marker is
active per \(L2^b\) passes.

For S tape letters of mass C set
\[
  i=542(S-1),\quad N=543(S-1)+C+10,\quad T=1627S+C,\quad
  \delta=i+2,\quad P=TL2^b.
\]
These are the index, scanner mass, sweeps per pass, join offset
and lap length. S, C, N and T are all \(\Theta(b)\). The letter
four of M starts at a fixed offset in every pass since exchange
lengths and masses are independent of data. Repeating the clean
counter restores the whole scanner after P ticks.

## Coverage before the rare hit

Retain \(i+13\) sites numbered 0 through \(i+12\), moving the
permanent zeros to the end of the product. If t is an active
letter-four start, the final retained site is one exactly at
\[
             t+i+13+111h+v,\quad 0\le h<15,\quad 0\le v<48
\]
modulo P. This follows from the marker certificate. The unique
long zero run between bursts proves primitive binary period P.

In **every** interval of \(2T\) outputs the isolated scanner
uses every site through \(i+10\). Indeed one can fit a whole
pass of the tail samples, shifted by \(i+2\), including U. For
the earlier sites use any letter-four start with the following
T outputs inside the interval. The two head sites are positive
at that start, sites 2 through \(i-1\) at their first injections,
and i and \(i+1\) at the second injection, by
[scanner timing](local-history-seams.md#2-timing-the-last-occupied-site).
If the last site \(i+12\) is absent throughout, this covers
every site up to the largest one used, whether or not \(i+11\)
is reached. Thus all internal rank cuts meet. A permanently free
cut would give an empty site before its fixed right particle.

## Staggering the joins

Number the r scanners from zero. Choose their phases so that the
first hit of the last retained site after time zero is at
\[
              c_j=P-2T-j(4T-\delta),\qquad 0\le j<r.
\]
All these times exceed \(P/2\) and the preceding bursts end before
zero. Adjacent marker starts differ by \(\delta\) modulo T.
Hence the [active join](local-history-seams.md#3-active-joins)
applies. It only needs the receiving marker's header at the
specified offset, regardless of whether that marker is active.
Each outgoing interaction alters the last retained site and the
next two sites for two ticks, preserving positivity of the hit
and restoring the isolated prediction on the third tick. The
receiver's marker starts are untouched. The resulting trajectory
with the surplus zeros at the end is Catalan. Its period is P by
the first scanner's binary trace. The same construction starting
at any scanner j without earlier scanners is its own isolated
trajectory of period P.

In the isolated suffix starting at j, the first boundary, cut N,
stays free from output 0 through \(c_j-1\). There is an empty
site just before the next scanner's head. It meets at \(c_j\)
when this site becomes occupied. All internal cuts of the whole
suffix have met by \(c_j\). Indeed every retained site is used
by its own active marker by then, using the earlier hits for the
later scanners. More explicitly, through \(i+10\) use the
preceding passes, whose head samples survive incoming joins.
Site \(i+11\) is used before the first hit at \(i+12\) by unit
speed of the last particle. Every hit remains positive.

Start the finite scan on the lap from 0 through \(P-1\). Induct
on j with a suffix interval from 0 through at least \(c_j\).
Neither primitive clipping nor finite individual clipping can
shorten it below \(c_j+1\) outputs. Its first last-site bit is
zero up to its first one at \(c_j\), which rules out every smaller
shift. This also applies to the support observation containing
that bit.

When \(j<r-1\), the first contact at N creates a full-width
vertex. All leaves from 0 through \(c_j-2T\) have reached its
queue before the contact. From each such leaf the next \(2T\)
outputs including that leaf cover the first N ranks, with cut N
free. The queue path must reach N since every earlier destination
still free since that leaf must meet within this window. By
[queue order](rank-gap-leaves.md) this vertex has a leaf interval
starting at zero, of length between \(c_j-2T+1\) and \(c_j\).
Since \(c_{j+1}<c_j-3T\), its right side is already connected
over this interval. That side gives exactly one child, the full
suffix starting at \(j+1\), agreeing with its isolated trajectory
since the left boundary is free.

This proves the induction. Each drop in width is N and each drop
in clipped duration is at most \(6T\), including the initial step.
Taking the largest permitted r gives \(n=\Theta(b^2 2^b)\) and
the claimed sharp order.

## Checks

The [tests](rank_gap_depth_tests.py) check the physical transitions,
enumerate clean counters through nine bits and simulate all passes
of the three-bit two-stream program in moving coordinates. They
also check the spacing bounds on schedules through 128 bits.
They use the active join theorem and do not enumerate full
physical laps.

    python3 -m unittest rank_gap_depth_tests
