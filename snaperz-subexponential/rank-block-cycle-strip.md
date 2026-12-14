# Many extension cycles in both directions on one open strip

The [extension graph bound](rank-block-cycles.md) uses the cycles
that arise when counting a block's histories alongside those of
one of its boundaries. A local obstruction survives choosing the
better of the two boundaries at each length. It survives even if
we credit the full saving from disconnected graphs.

For every positive m put
\[
 n=22+2m,\qquad p=4^m,\qquad q=p+1,\qquad D=1880.
\]
There is a cyclic six-site strip with the local properties of
the [four-site block example](rank-block-strip.md), including
inverse updates, alternating parity and threshold reflection.
Use that same block with ordinary total U. For either direction
use A for the incoming prefix mass and \(Y=(A,U)\) in the
corresponding time order. Write \(N_X(k)\) for the number of
distinct cyclic k-factors of X. The construction satisfies

* \(N_U(k)=O(k)\) and \(N_Y(k)=O(k^2)\) with absolute constants.
  In particular \(H=N_A(n+1)=O(n^2)\).
* For **every** integer depth \((q+1)D\le d\le (2p-1)D\),
  there are q different incoming d-words z whose graphs
  each contain a rectangle with two distinct U histories and
  two possible next A letters. Thus \(R(d)\ge q\).
* At \(k=3pD\) the signed sum satisfies
  \[
       \frac1k\sum_{d=n+1}^{k-1} (R(d)-C(d))
                     \ \ge\ q/D-O(n^3).
  \]
  Here R counts independent cycles and C counts components
  beyond the first in each graph.

All three conclusions hold simultaneously for both directions on
the same strip. Its length is \(\exp(O(n))\). The example still
has an open right end. It contains the
[failed extension](rank-block-strip.md#why-the-open-end-matters)
and cannot be a packed trajectory.

## Separating two changes in one piece

Use the pieces \(W_{ab}\) of [width 22](rank-block-strip.md#a-six-tick-change-on-the-width-22-lap).
Each piece has \(B=940\) ticks and describes the masses before
cuts 11 through 17. The chosen block is \([13,17)\). We keep
these indices in the proof. Add \(2m\) to each cut index and
each mass to embed in width n. This preserves all threshold
delays for the shifted ranks and keeps the lower ranks on the
left.

On the first half of the cyclic word we can prescribe pieces
freely. On the other half put the pieces in reverse order,
swapping a with b in each piece. Within each piece leave the
tick order intact. This is the construction giving threshold
reflection in the earlier example. The ends of all pieces share
32 unchanged ticks.

We use two additional pieces. The cuts 15 and 16 of every
\(W_{ab}\) agree identically with \(W_{00}\). Therefore we
can take cuts 11 through 16 from one piece and cut 17 from
another. Each internal flux test uses just three consecutive
cuts. Through cut 15 it is taken from the first source, and at
16 it is taken from the second. The exterior flux witnesses and
alternating parity checks also carry over at the two ends.
Reflection is tested separately at each cut. The
[finite checks](test_rank_block_cycle_strip.py) verify that
the two new pieces below also preserve the three-row windows on
cuts 12 through 17 from the true width-22 lap, including parity.

Choose a direction and a bit c. Define a piece T by the table.

| Direction across the block | Cuts 11 through 16 | Cut 17 |
|---|---|---|
| Right | \(W_{00}\) | \(W_{cc}\) |
| Left | \(W_{cc}\) | \(W_{00}\) |

In each case T is its own reflection partner. Changing c
leaves the incoming mass word fixed and changes U. In the
rightward case this is seen at tick 725 on cut 17, and in
the leftward case at that same tick on cut 13.

## Four segments and their reflections

Take one segment per choice of direction and bit c. Describe
it in its **reading order**, inverse time for rightward and
ordinary time for leftward. It consists of \(6pq\) pairs of
pieces, indexed from zero. In pair i read
\[
 W_{a_i b_i},\quad T,\qquad
 a_i=[i\bmod 3p\in\{0,p\}],\qquad b_i=[q\mid i].
\]
Read both pieces from tick 0 through 939 in the rightward
case. In the leftward case read both from 939 down to 0.
Thus, when writing out this latter segment in inverse time,
reverse the order of pairs, put T first in each and use the
usual forward order within each piece. Each pair takes D ticks.

Concatenate the four segments in inverse time, then append
their reflection partners as described above. This also shows
that all pieces and boundaries are valid in the orientation
used by the strip construction.

The total word of \(W_{ab}\) depends only on b. In each
segment, U thus uses one baseline pair of pieces with an
exception every q pairs. In a reflected segment the exceptional
positions are two residues per \(3p\) pairs instead. In either
case let f be the period in pairs. A k-factor contained in
the segment has at most \(Df\) possibilities, enough when
\(k\ge Df\). Otherwise starts hitting an exception have at
most \(2(k+D)\) possible residues modulo \(Df\), and starts
missing all exceptions have at most D possible words.
Factors crossing segment boundaries add at most \(8k\).
This proves the bound for U. For Y allow both exceptional
patterns separately. Their pair determines the word within
each segment, giving the quadratic bound.

## Witnessing the rectangles

Use the two segments of the chosen orientation, one for each c.
In reading order the first tick of \(W_{ab}\) where changing a
affects A has offset e as follows. The table also gives a tick
whose A value detects b independently of a.

| Direction | A | e | Offset detecting b |
|---|---|---:|---:|
| Right | \(P_{13}\) | 725 | 205 |
| Left | \(P_{17}\) | \(939-728\) | \(939-211\) |

Indeed the changes at the first indicated tick are \(-2a\)
from the unmodified value, and at the b tick they are
\(-b\) and \(-4b\) respectively.

For each residue modulo q, take indices i in \([3pq,6pq)\)
having that residue and residue p or \(2p\) modulo \(3p\).
Both choices exist because \(q=4^m+1\) is coprime to \(3p\).
Take the d ticks immediately **before** offset e of pair i.

* The b sequence matches between these two indices. The
  preceding \(2p-1\) values of a also match, with a single
  one p places back. All the compared ticks are inside
  those pairs or the current pair, and in the current pair
  A is independent of a up to offset e excluded. Thus both
  choices give the same z for both c values. Their next
  letters differ since \(a_i\) is one at p and zero at \(2p\).
* All q preceding pairs fit. The b readings distinguish all
  q residues of i, hence give q different z.
* For fixed c the two U histories match because the a bits
  never affect the total. Changing c changes the U history
  in every complete T piece, so there are two distinct left
  vertices. Both have the two next letters as neighbors.

This gives the claimed rectangles throughout the depth range.

## The signed saving

Now take \(3p\) consecutive whole pairs beginning at each
of the first \(3pq\) pair indices in each of the two segments
used above. From A we recover the a and b bits of every
pair. The a pattern has least period \(3p\), since the gaps
between ones alternate between p and \(2p\). The b pattern
has least period q. Thus A determines the starting pair
index modulo \(3pq\). For each such A word, the two choices
of c give different U words. Therefore
\[
                    N_Y(3pD)-N_A(3pD)\ge 3pq .
\]
By the [extension graph identity](rank-block-cycles.md#why-a-forest-costs-nothing),
the difference at depth \(n+1\) costs \(O(n^2)\), and
the sum of the extra continuation terms Q costs
\(O(k(n+1)H e(U)^3)=O(kn^3)\).
Subtract both terms and divide by k to get the signed bound.

The tests check the local changes and the bit readings directly.
They also build the segments at \(m=1\), extract the rectangles
at both ends of the depth range and check the whole-pair words.

    python3 -m unittest test_rank_block_cycle_strip test_rank_block_strip
