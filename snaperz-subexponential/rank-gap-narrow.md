# Two branches per level from one programmable suffix

The [narrow trees](rank-gap-forest.md#a-test-with-one-group-and-one-binary-tree)
can have **arbitrary fixed depth** on connected Catalan laps. Only
a bounded number of extra particles is needed between the terminal
marks and the top, even as the durations go to infinity. Here the
origin for first occurrences is a specified phase of the lap.
Previous contacts use the two-sided periodic extension.

For every fixed \(h\ge1\) there are even widths \(n\to\infty\)
with a connected lap having the following properties.

* There is a binary tree of h splits with first occurrences at
  every node, using only prefixes.
* The drop in rank width over the whole tree is \(O_h(1)\).
  The shortest terminal duration is \(\Omega_h(n)\), and a
  constant d suffices in the definition of \(T_h\).
* One can also let h grow. A sequence with
  \(h=\Theta(\log\log n)\) has \(T_h=\Omega(n/\log n)\)
  and width drop \(O(\log n)\).
* In a depth-two example the cuts on the three levels from the
  top down are \(n-1,n-2,n-3\). For any power of four
  \(G\ge4096\) the exact durations are respectively
  \[
                   13G+243,\qquad 5G+84,\qquad G+7 .
  \]
  Thus \(d=6\) works and \(T_2\ge G\).

These examples lie outside the packed orbit. In particular the
construction does not show exponential \(T_h\), or give a lower
bound on \(T_h\) in the packed problem. It shows why the isolation
and short periods of the extra ranks during a long wait are by
themselves insufficient to exclude two or more branching levels.
Even stationary singletons can give different depths of contact
after the wait.

## A pulse reaching a prescribed part of the tail

Use the [ordinary scanner](frontier-unary.md#2-a-finite-ordinary-implementation)
with spacings allowed to vary. Write A for ordinary occupancy
sweep and \(J(y)=A(y+e_0)\) for one injection. During an idle
interval take the register
\[
                        Z=(1,0)^R 1
\]
with extra trailing zeros. It is fixed under A. In the physical
tail starting at a fixed site, the idle sample is \((0,Z)\).
Number sites here relative to that site. The particles are at
\(1,3,\ldots,2R+1\). Call the cut just before the particle at
\(2r+1\) barrier r, for \(1\le r\le R\). Its absolute rank is
\(n-R-1+r\).

For letter a and spacing k a scan lasts \(4+3k+a\) ticks.
By [the physical timing formula](local-history-seams.md#2-timing-the-last-occupied-site),
following the initial idle sample are
\[
          J^s(0,Z)\quad(1\le s\le a),\qquad
          A^s J^a(0,Z)\quad(1\le s\le 3k+3).
\]
Call the final displayed sample y. The emitted letter is its head
and the new register is \(A(y[1:])\). A zero letter leaves Z
unchanged. For positive letters below, y will be \((a,Z)\), so
the next sample is again \((0,Z)\). The rightmost \(R+1\)
particles lie in the sampled tail throughout.

**Reset.** For \(a\ge2\),
\[
                       J^a(0,Z)=A^{a-2}(a,Z).
\]
Indeed the first two injections give \((2,Z)\). During each
remaining injection the first pile sends a unit and stays at
two. Starting instead with a units performs exactly the same
updates beyond the first pile for \(a-2\) ordinary sweeps.
Thus any \(k\ge0\) with \(a-2+3k+3\) a multiple of the
ordinary period of \((a,Z)\) resets the register. We can
always do this for \(a\equiv2\bmod3\).

For now use more than a stationary particles. Over the whole
pulse let \(r(a)\) be the highest barrier contacted. Then
\[
                    \lfloor a/2\rfloor\le r(a)\le a-1 .
\]
For the lower bound, at the end of each injection pair the first
\(2j\) entries after \(2j\) injections are \((2,1)^j\),
followed by \(0,1,0,1,\ldots\). This follows by pushing through
the preceding pairs, absorbing the next singleton and then
restoring the pair pattern. Each intervening formerly empty
even site through \(2j-2\) has been reached. For even a the
next ordinary sweep also reaches site a by the same push.
For odd a the last injection already reaches site \(a-1\).
At the first filling of an empty site before an untouched
singleton the two particles meet.

For the upper bound, the length-\(2a\) prefix of \((a,Z)\)
has mass \(2a\) and is Catalan. The next site is zero and
separates all later singletons permanently on that ordinary
orbit. The first injection does not reach it either. Hence
barrier a never meets. The period used for the reset is at
most \(\operatorname{Cat}(2a)\). In particular all these
calculations can be made with finite trailing zeros and a
finite list of singletons.

The barriers first meet in strictly increasing order. Until the
previous barrier meets, the following singleton stays isolated.
At that first contact the pulled particle moves left and cannot
also contact its next right neighbor. This argument also shows
that the position of the left particle at first contact with
barrier r is always \(2r\) in tail coordinates.

## A program of depth h

Use letters \(a_j=3\cdot 2^j-1\), \(0\le j\le h\), with reset
spacings as above. Write \(r_j=r(a_j)\), setting \(r_{-1}=0\).
Then \(r_j>r_{j-1}\) since \(a_j=2a_{j-1}+1\). Keep just
\(R=r_h\) barriers. The omitted particles were never involved
in any pulse, so all identities survive. The selected cut \(c_j\)
is the rank of barrier \(r_{j-1}+1\), the first one beyond the
reach of every smaller pulse. A pulse j contacts every barrier
through \(r_j\).

Take the list of pulse indices
\[
                   W_0=00,\qquad W_j=j\,W_{j-1}W_{j-1}\,j .
\]
Between every two consecutive pulses insert four zero scans of
duration \(G/4\) each. Take G a sufficiently large power of four,
so the zero spacing \((G/4-4)/3\) is integral. Use time zero at
the start of the first physical pulse. The scanner realization
below ensures all the following.

1. The whole program is shorter than one lap.
2. Every program interval of length at least G uses each site
   strictly before the sampled physical tail.
3. The lap is connected. Indeed the preceding sites are covered,
   the first injection visits the initial zero of the tail, and
   the largest pulse reaches every barrier. All sites up to the
   last particle are therefore visited. A permanently free cut
   would leave a site empty just before a fixed particle.

For each **designated** occurrence of \(W_j\) in the recursion
select the event at the first contact of \(c_j\) in its last
pulse. Its previous contact is the last contact of that cut in
the first pulse. The duration is therefore
\[
                (|W_j|-1)G+O_h(1),
\]
identical across all designated occurrences at level j.

The mark is a prefix. All the preceding physical sites have been
used in the witness. The intervening odd sites in the tail are
occupied during the idle part and all even sites up to the marked
site are reached by the closing pulse. This excludes every free
cut to the left. The right edge of the range is at most
\(c_{j+1}\) for \(j<h\), since that cut cannot have met within
the witness. At \(j=h\) the right edge is at most n. The exact
edge is identical across occurrences of the same level since
the contact lists on these last ranks depend only on the pulses.
This proves equality of the geometry, site and time scale.

**Different immediate children.** Follow the upward path from
a selected j event for \(j<h\). By the end of its closing
pulse it has reached width \(c_{j+1}\). In fact every intervening
cut is contacted in this pulse. If still needed when the path
reaches it, it has stayed free since the selected event and must
meet later in the pulse. Each previous contact used for these
moves is no earlier than the first j pulse of this \(W_j\),
since that pulse reached all those cuts. Thus no witness on
these moves can already include \(c_{j+1}\) as a contact.
The two occurrences of \(W_j\) in \(W_{j+1}\) therefore supply
different immediate children at width \(c_{j+1}\), both waiting
for its next contact in the closing pulse of \(W_{j+1}\).
This allows skipped levels of the actual forest.

**First occurrences.** Take \(G>4^{R+1}\), large compared with
all pulse lengths. Another occurrence of the same mark would
have the same duration by isolated inversion. It cannot start
farther right in rank. Such a translation requires a free cut
among the first R ranks for more than \(4^R\) outputs,
impossible by [the closing bound](rank-gap-descent.md#how-far-back-in-rank-the-parent-must-start)
and connectedness. At the same cut an earlier equally long event
in this program must be a first hit of that barrier in some pulse,
since all later contacts of it there have short preceding waits.
At a first hit all higher barriers are still untouched. Every
particle omitted by the prefix mark is consequently at its fixed
idle site. Equality of marks would imply equality of complete
rows inside a single lap. This proves first occurrence even
among all rank ranges.

The drop in u is bounded in terms of h alone. Choose d strictly
larger than that bound and increase G so the terminal duration
is at least \(4^d\). This gives the required tree.

## Realizing the program in one ordinary orbit

Here are details justifying the timing and the boundary conditions
even though Z need not be Catalan on its own mass. List the
program scans as pairs \((x,k)\). After them put an idle copy of
this list, replacing all letters by zero while keeping spacings.
One may increase the last idle spacing by one to adjust parity.
Let m be the number of scans including this padding, and append
one final tape letter \(x_m=1\) without a spacing. Write C for
the sum of all tape letters. Put
\[
  i=\sum_{j<m}(1+k_j),\qquad D=m+C+R,\qquad n=i+3+D .
\]
Pad Z to length D. Use the section code
\[
    w=(2+x_0,1^{k_0},\ldots,2+x_{m-1},1^{k_{m-1}},0,1,Z).
\]
The usual inverse triangle on Z is Z itself since every suffix
is fixed under ordinary sweep. Start with one followed by the
[decoded tail](frontier-rotation.md). Every prefix of w has
deficit at most one since the positive part has surplus at
least m and Z has only zeros and ones. The full deficit is one.
The [shifted prefix argument](frontier-counter.md) therefore
gives a Catalan input of width n. The scanner identities use
the actual padded register throughout and require no truncation
of that register to its own mass.

The tape and spacings rotate separately on the first m scans.
The unique letter one in the tape has not returned before those
scans finish. A physical return would require a scan start,
since the initial section has code head at least two and all
intermediate section visits within a scan have code head one.
Thus the period exceeds the program duration. After m scans
the code head is three and the first occupancies are \(1,4\).
Choose n even by the allowed spacing adjustment. This violates
the [packed parity test](defect-front.md).

The physical tail begins at site \(i+2\). Its samples are delayed
by exactly \(i+2\) ticks from the scan starts, so translate the
origin by this amount. The formula for one scan follows from
[the timing calculation](local-history-seams.md#2-timing-the-last-occupied-site)
using its own k inactive sections. For each earlier site u from
2 through \(i-1\), the first injection at offset \(u+1\) from
each scan start gives positivity. For i and \(i+1\) use the
second injection at \(i+2\), and both head sites are positive
at each scan start. For large G the largest separation of starts
is at most \(G/4+3\), and the idle copy lasts more than \(i+2\)
ticks. It therefore supplies the shifted sample times even for
sites near the head through the last pulse. This gives the
coverage needed above on each witness of length at least G.
The construction has \(n=\Theta_h(G)\).

For the varying-depth statement use \(G=4^{10a_h}\).
The period used in the reset is at most \(4^{2a_h}\).
One can take \(k+1\) at most that period by solving the reset
congruence for \(a_j\equiv2\bmod3\). Thus every pulse costs
less than \(G/4\). There are \(2^{h+2}-2\) pulses. The top
duration is below \(2^{h+3}G\), and the terminal duration
is between G and \(2G\) since it includes a complete idle
interval. Hence \(d=R+h+3\) suffices for the drop and
\(4^d\le G\). The spacings give \(n=\Theta(2^h G)\),
with \(\log n=\Theta(2^h)\), as claimed.

## The three small pulses

For \(h=2\) one may instead take letters 2, 3 and 4 and the
following spacings. The columns give first and last contacts in
each pulse, measured from its initial idle sample. Each pulse
restores the register with three barriers.

| Letter | Spacing | First barrier | Second | Third |
|---:|---:|---:|---:|---:|
| 2 | 4 | 3–14 | | |
| 3 | 4 | 3–15 | 5–12 | |
| 4 | 10 | 3–34 | 5–31 | 10–25 |

The [implementation](rank_gap_narrow.py) uses these pulses.
The [tests](rank_gap_narrow_tests.py) check the resets and
contact lists locally and the schedules at three eligible scales.
For a separate physical check they decode the complete program
at \(G=64\), below the required duration threshold, and verify
the tail, durations and ranges by literal ordinary sweeps.

    python3 -m unittest rank_gap_narrow_tests
