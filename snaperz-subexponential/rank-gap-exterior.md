# A repeated pair with a varying exterior outside the packed orbit

The [exterior test](rank-gap-products.md#the-cost-of-the-merge-counter-from-just-a-pair)
can hold on a single connected ordinary lap, even with complete
erasure, the alternating even sectors and the
[sixteen-zero suspension](section-prefix-recognizer.md) all required.

At width 92 there are **99,540 distinct starting rows** with one
common prefix of 44 ranks. On each trajectory two copies of a
vertex x inside one occurrence of z satisfy
\[
  l_x=7,\quad w(x)=8,\qquad l_z=428,\quad w(z)=22 .
\]
Both strip periods are four. A strict ancestor v at cut 44 has
\[
                   H_v\ge 200658>428^2 .
\]
In fact the whole right strip forms one connected piece and has
no repeat over 200658 consecutive outputs containing both copies.
A separate calculation on the packed lap at width 92 excludes
even the common prefix. The starting rows can share orbits.

This obstructs ruling out the exterior condition from those
invariants alone. It leaves growth entirely open. The example
uses a short bottom span, and does not pass the stronger test
with rank difference at most \((\log_2 l_x)/64\).

## Splicing at the last site of the left block

Use ordinary outputs starting with time zero. On a connected
periodic orbit take the productive event paths in two-sided time,
as in the [width reconstruction](rank-gap-sensors.md#reading-the-unlabeled-forest).
The preceding and following contacts at every cut exist.

Suppose a Catalan input of width a stays below its last site
\(a-1\) throughout \([-D,G-1]\) and reaches it at G. Require
every internal cut to meet in **each** of \([-D,-1]\) and
\([K-1,G-1]\) for some \(1\le K\le G\). Append another Catalan
block, translating its particle positions by a. Suppose that in
its first G outputs every internal cut meets and its primitive
period is at least K.

Then the cut at a stays free on \([-D,G-1]\). The two autonomous
histories are exact there. Indeed start both isolated blocks D
ticks earlier. No interaction precedes G, so this gives the
unique past of the concatenation. At G the unblocked left advance makes
contact, so there is a vertex v on that cut of full width. Every
leaf in \([0,K-1]\) passes through v. Indeed, while following
such a leaf, each destination still below a has been free since
the leaf through its latest event and must meet before G. No
event can pass a earlier. Each previous contact used at a smaller
cut is at or after \(-D\) by the negative-time coverage, so its
whole witness still has a free cut at a. Hence the leaf reaches
the queue at a and drains at G.
In particular \(H_v\ge K\) since the right rows at these K leaves
are distinct. If the right cuts already meet over those leaves
then the whole right side is a single piece there.

Any ordinary pair witnessed strictly inside the left history
with top width below a and a leaf in \([0,K-1]\) has v as a
strict ancestor. The top's preceding contact must also lie in
that history. Indeed its descendants and their leaf intervals
are intrinsic by [isolated inversion](rank-gap-root.md#all-incoming-edges-can-be-read-on-one-isolated-cycle).
Thus a pair with \(l_z^2\le K\) works with **every** such right
block. This construction uses no assumption on the dynamics
after G. If every left site is used through G and every right
site before G, the concatenation is
[erodible](eroding-prefix-invariant.md#3-the-all-width-invariant).
A shielded balanced prefix would keep its last site empty forever.
The terminal advance on the left still gives positive occupancy
at its site after the boundary gate.

## Certificate at width 92

Use \(a=44,\ D=205,\ G=200755,\ K=200658\). The left starting positions
are given by value and multiplicity.

| Site | 0 | 18 | 20 | 22 | 28 | 30 | 34 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Mass | 18 | 6 | 8 | 4 | 4 | 2 | 2 |

The [finite check](rank_gap_exterior.py) sweeps these 44 particles.
It verifies the last-site hit, all earlier sites and the contact
unions on the 205 earlier and final 98 free outputs. On ticks 108500 through
109999 the first connected component has width 38. Run the
[finite graph](rank-gap-finite.md) on that projection. The table
gives the repeated pair with times in the original coordinates.

| Vertex | Cut | Width | Event tick | First leaf | Leaf count |
|---|---:|---:|---:|---:|---:|
| z | 16 | 22 | 109449 | 109014 | 428 |
| x | 6 | 8 | 109188 | 109181 | 7 |
| x | 6 | 8 | 109292 | 109285 | 7 |

The two x events have the same row \((0,0,1,2,3,4,4,4)\).
The check reads their paths and both periods from the actual
piece lists. All events used are ordinary, so clipping the
start does not supply a spurious previous contact.

Use the 48-rank row Y recorded as RIGHT in the check. It has
no return in the first G outputs and every site is positive
somewhere from 199079 through \(G-1\). Take any even shift
of Y from zero through 199078. For full coverage on the first
K outputs one can sharpen the final endpoint in this last
check to \(K-1\), as verified in the code. Each shift gives a
different phase, retains the period bound and preserves the
sector. Indeed the starting row passes the
[sector test](defect-front.md) and its boundary pair consists
of an empty cell and an even pile. All starts have an initial
pile of eighteen followed by sixteen zeros.

### Excluding the prefix on the packed lap

Let m be 46 and \(P_i(t)\) the position of particle i at time t.
For a packed phase at u, the first 22 marks of the
[paired tape](paired-history.md#the-binary-walks) at time
\(u+21-m\) must be at
\[
                        P_{2j+1}(u+21-j)+j,\qquad 0\le j<22 .
\]
The left autonomous sweeps therefore force the low 56 bits to
be hexadecimal 8340cb78155243, with the final required mark
at bit 55. The [packed check](rank_gap_exterior.cpp) uses three
64-bit limbs for the alternating rows of facilitated swaps.
It tests every tick until the phased tape returns at 333244330.
No match occurs. Since the initial left block has its last
particle at 34, any completion with the next particle at 44
uses the same left sweeps. More generally the first 22 marks
here require no external particle during the indicated times.
Each sweep can propagate influence from higher ranks leftward
by at most one rank, and \(2j+1+21-j\le43\).

    python3 rank_gap_exterior.py
    g++ -O3 -std=c++17 rank_gap_exterior.cpp -o /tmp/exterior
    /tmp/exterior

## Many starting rows at larger widths

For every sufficiently large even width retain the same 44
particles. Start the right side with K packed particles and
fill the remaining even width with a [period-64 code](period64-code.md)
at phase one. Its head is even at that phase and the preceding
cell is zero. Choose the ending to give a base width of 48 or 50
matching the required residue modulo four. With at most ten
copies of the letter a of width 32, match the residue modulo 44
as well, since \(\gcd(32,44)=4\). Fill the remaining width by
binary letters of width 44. There are exponentially many distinct
choices by injectivity of the code.

The packed part stays separate through tick \(K-2\), giving
the code more than its full 64 outputs to visit every site.
At \(K-1\) the packed part's terminal site becomes positive.
Thus all right sites are visited within K outputs. Their joint
rows are distinct over that interval by the increasing last
position of the first K particles. This proves the splicing
conditions. The packed exclusion above concerns width 92 only.
The bottom span remains seven throughout this larger family.
