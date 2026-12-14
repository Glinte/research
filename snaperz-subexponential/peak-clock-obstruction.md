# A timing obstruction for separate peak words

The [native peak words](gap-peaks.md) admit small grammars on a
family of cyclic prefixes where an internal [edge clock](idle-history.md)
requires exponentially more rules. The example also has small grammars
on the [empty forest](empty-forest.md) level lists, all edge event
and gain lists, and the overlap list at the affected site. The
obstruction is already visible in a pointwise sum of two of those
lists.

The construction uses **six sites with an open right boundary**.
All six inverse updates, the contacts at all six cuts, and the
particle reflection hold. No completion beyond the supplied boundary
bit is assumed. Thus a proof using just these prefix properties cannot
convert separate small peak grammars to the support pair criterion
or to the edge clock criterion. The construction leaves open whether
the terminal condition and packed start force small grammars, or
whether one can count directly from separate peak histories.

## Four loops

Start sites 0 through 5 at \((2,1,3,0,3,4)\). Append the next bit
of a supplied word as a seventh pile, apply the ordinary inverse sweep
and keep the first six output piles. The prefix uses only the support
of the seventh input. For labels \(r,d\in\{0,1\}\) use these words.

    r d   support of site 6
    0 0   11011110111110111101111011111011111011
    1 0   110111101111110111101111011111011111011
    0 1   11011110110110111111111111111011111011
    1 1   110111101101110111111111111111011111011

Each word has length \(38+r\) and returns to the starting prefix.
Throughout, the sum on the first \(j\) sites is at least \(j\), for
\(1\le j\le6\), with equality somewhere for each \(j\) on loop
\((0,1)\). Site 6 wakes from zero exactly when pile 5 exceeds one.
It stays positive when positive and pile 5 is empty. The choice
left open is its next support when both sites are positive.

Use the letters S and R on the first and subsequent empty ticks,
respectively, and T or O when the center alone of the left pair
is positive, according as its right neighbor is empty or positive.
For each site \(1\le i\le5\) this gives the native peak word with
a possible rotation of the seam. Use the same numbering for the
empty forest. At the end of each empty run record the number of
inside children and the bit for an after child.

For \(0\le i\le5\) also use the edge event and gain lists \(E_i,F_i\).
In terms of left, central and right supports \(L,S,U\), the former
records \(S,U\) and the transfer bit on ticks other than \(SU=11\).
The latter records \(L,c\) on a discharge \(SU=10\), with \(c\)
the number of \(L=0\) ticks in the immediately preceding 11 stretch.
Use an empty left exterior.

Direct evaluation gives the following dependencies for records emitted
over one loop, regardless of which loop precedes it.

| Records | Label needed |
|---|---|
| Each native peak word | \(d\) |
| Each list of inside counts and after bits | \(d\) |
| Each \(E_i\) | \(d\) |
| Each \(F_i\) away from the head | \(d\) |
| \(F_0\) | \(r\) |

These are finite claims. The [certificate](test_peak_clock_obstruction.py)
checks every ordered pair of loops, including that all preceding 11
stretches fit and no counted inside child crosses the seam.

## The sum at site 3

There are seven empty runs at site 3 per loop. Each lasts one tick.
The next positive run has three ticks with left support zero, then
\(b\) ticks with left support one. The list of \(b\)'s is

\[
             (1,1,2+r,1,1,2,2).
\]

Write \(V=\mathrm{SOOO}\) and \(W=\mathrm{SOTO}\). The site 3 peak
word is \(V^7\) for \(d=0\) and \(V^2 W^3 V^2\) for \(d=1\).
Let \(e\) count the trailing O's in one of these four-letter blocks.
The last discharge of its positive run has a preceding 11 stretch
of length \(\gamma=e+b-1\). Indeed the last \(b\) ticks have
\(U=1^{b-1}0\). Thus the [list \(B_3\)](idle-history.md#hiding-every-11-pair)
of these lengths is

\[
           (3,3,4+r-2d,3-2d,3-2d,4,4).
\]

Its fourth entry reveals \(d\), and then its third reveals \(r\).
The same information is available from \(K_3\), the list of
\((L,\gamma)\) at all discharges with positive \(\gamma\).
Keep just the entries with \(L=1\), since all seven lengths above
are positive. The ordinary pair word \((S,U)\) also gives \(B_3\).
Select discharges followed by an empty center and count the preceding
11 stretch. Here a finite scan suffices, since all stretches are
bounded by the lengths of two loops. A fixed finite scan preserves
linear grammar size by storing the output and exit state of each
rule from every possible entrance state.

## Separating the grammar sizes

For \(m\ge2\) concatenate \(2m(m+1)\) loops in order, starting at
\(j=0\), with

\[
             r_j=[m\mid j],\qquad d_j=[m+1\mid j].
\]

This includes loop \((0,1)\). Every individual list in the table
and the site 3 list of \(b\)'s has a binary concatenation grammar of
size \(O(\log m)\) by doubling runs and whole periods. Yet the
\(m(m+1)\) windows of \(B_3\) starting at the first \(m(m+1)\)
loop boundaries and covering \(m+1\) loops are distinct. Their
seven-entry groups give both pulse trains, hence both starting
residues and the start modulo \(m(m+1)\). A grammar of size \(g\)
has at most \(gk\) distinct factors of length \(k\) by the
[rule seam bound](local-history.md). Taking \(k=7(m+1)\) gives
\(g\ge m/7\) for \(B_3\), hence \(\Omega(m)\) for \(K_3\) and the
ordinary pair history too.

## Reflection survives the construction

In fact [particle reflection](support-mirror.md) on any concatenation
of the loops reverses their order, preserving each label. Use the
following choice of origin. For each tick \(t\), move a particle of
one-based rank \(a\) to time \(a-t-6\) at its own site, modulo the
whole duration. The reflected site 6 bit is given by the reflected
edge table. At \(q=M_6(t)-t-6\), with \(M_6\) the sum of the six
piles, emit the site 6 input bit when the pair at 5 is other than
11. At a discharge also emit ones for the next \(x_5(t)-1\) positions
in decreasing time.

The certificate checks this equality on all 64 triples of loops.
To see why that suffices, a particle in a loop of length \(T\) at
local tick \(s\) goes to local position \(T-s+a-6\) relative to
that loop in the reversed order. All ranks are between 1 and 17.
The edge emissions likewise lie within the reversed loop and its
immediate neighbors, since each length is at least 38. Thus the
output on a whole middle loop depends on only those three input
loops. For the two pulse trains reversing their order gives a cyclic
rotation, since both labels are invariant under \(j\mapsto-j\).

Run the finite checks with

    python3 -m unittest test_peak_clock_obstruction
