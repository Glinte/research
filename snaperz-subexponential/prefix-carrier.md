# Moving an interior increment to the wall with no extra mass

Let \(I\) be the inverse ordinary sweep and \(U_b\) the decoding
of b ones in the [marker code](peak-gap-code.md). For every
positive multiple b of eight and every \(k\ge0\), there are at
least \(3^k\) distinct balanced Catalan suffixes z of width \(16k\)
such that, simultaneously for every \(a\ge1\),
\[
        I^{32k}(U_b\Vert a\Vert z) = L_z\Vert a .                \tag{1}
\]
The \(L_z\) are distinct erodible Catalan words of width \(b+16k\).
Their wall addresses have minimum birth mass and initial duration
at least 15.

Consequently, in the [projected graph](prefix-vertical.md)
at visible width \(b+1+16k\) and **any** hidden width \(d\ge2\),
one may change the indicated interior a to any value from 1
through \(d+1\), leaving the entire suffix unchanged. Apply (1),
change the positive last coordinate, and sweep forward \(32k\)
times. A single increment from 1 to 2 uses only surpluses zero
and one in the sweep and vertical description.

This proves connectivity **for each fixed suffix**. The different
suffixes need not be connected by this argument. Membership of all
the constructed labels in the packed component at bounded d would
give an exponential lower bound there. The
[repeating descent](prefix-blocks.md) proves exponential growth
when d grows linearly.

## The right-hand schedule

In the row \(L\Vert a\Vert z\), follow the marked pile a towards
the right under I. While z is nonempty it gives a bit and a
new suffix as follows.

* If z starts positive, emit zero and put \(z'=I(z)-e_1\).
  Provided L ends in zero the new row is
  \(I(L)\Vert(a+1)\Vert z'\). The inverse boundary gate takes
  one from the positive head of \(I(z)\). The zero on the
  other side leaves this increment intact.
* If \(z=0\Vert y\), emit one and put \(z'=I(y)\). The new
  row is \(B(L)\Vert(a-1)\Vert z'\), where \(B(L)=I(L\Vert1)\).
  Use this only for \(a\ge2\), so the marked pile stays positive.

The schedule has one zero per unit of mass and one one per
cell. Every nonempty binary word ending in one has a unique
suffix with that schedule. In reverse start at empty, prepend
a zero cell to \(A(z')\) for a one bit, and take \(A(z'+e_1)\)
for a zero bit. The latter is defined since the final bit was one.
The [implementation](prefix_carrier.py) constructs this suffix.

If every schedule prefix has at least as many zeros as ones,
the pile stays positive for all \(a\ge1\). If the two total counts
agree it ends at its original size. The remaining requirement
is that every zero occur when the left word ends in zero.

## Two possible erasure records suffice

Let \(R=E L\) using the [erasure reflection](reverse-erasure.md).
The left update for a one appends a singleton to R, since
\(E B(L)=E(L)\Vert1\). A zero is allowed exactly when the next
G erasure bit of R is zero, in which case R advances by G.
These left updates are exactly the two marker-code extensions,
with no charge for a zero.

Initially \(R=O_b\), the all-one word. Maintain an erodible row
in the aligned even sector whose erasure stream starts with
\[
                   A_0=0^{18}\quad\text{or}\quad A_1=0^{15}111.
\]
For b equal to 8, 16, 24 the prefixes are respectively
\(A_1,A_0,A_1\) by direct sweeps.
[Queue composition](queue-cycles.md) on appending sixteen
singletons proves the initial condition for all b.

Choose any column in the current row of this table. **Double
each character** to obtain the schedule for the next 16 cells.

| Record | 0 | 1 | 2 |
|---|---|---|---|
| \(A_0\) | 0000111100001111 | 0000011110001111 | 0000001111001111 |
| \(A_1\) | 0000111100001111 | 0001101100001111 | 0000110010011111 |

Each word has eight of each character, all its prefixes have
at least as many zeros as ones, and it ends in one. Each doubled
zero uses two silent sweeps, preserving the sector. Each doubled
one appends 11, also preserving it. Both operations preserve
erodibility. For either starting record and each choice,
all zeros are allowed and the resulting stream again starts
with \(A_0\) or \(A_1\).

Here is the complete finite check of the last assertion. By
[paired erasure](paired-erasure-clocks.md) the bit at tick one
is zero and ticks \(2j,2j+1\) agree. To specify 34 bits from
the known 18, repeat bit 18 once and use eight arbitrary pairs,
truncating the last pair to one bit. For each of these 256
continuations read the table entry.

* On character zero require initial bits 00 and strip them.
* On character one feed the stream through the erasure queue
  starting at 11. For each input bit prepend that many ones,
  sweep, and emit and remove a terminal singleton if present.
  Otherwise emit zero. This applies the two appended singletons
  by queue composition.

The remaining record has 18 bits. For each of the six entries
the set of outputs is exactly \(\{A_0,A_1\}\).
The [tests](test_prefix_carrier.py) run this check.

At the first different ternary choice the schedule words differ,
so both the right schedules and the endpoint marker codes are
distinct. The endpoint code consists of b ones followed by
the full schedule. All zeros are free and the word ends in one,
so the endpoint is balanced, erodible and represents a minimum
birth address. At least 15 further zeros are free by the final
record, proving the duration assertion. Finally (1) at \(a=1\)
places the starting row on a Catalan lap, by sweeping forward
from \(L_z\Vert1\). Its prefix \(U_b\Vert1\) is balanced, so
z itself is Catalan.

## Exact transport in the interior

A second family has at least \(2^k\) distinct suffixes z of width
\(m=24k\) for which, for **every** further row Y,
\[
        I^{2m}(U_b\Vert a\Vert z\Vert Y)
             = L_z\Vert a\Vert I^{2m}Y.                         \tag{2}
\]
Each z is [shielded](erasure-profiles.md#3-nonerodible-prefixes-give-a-different-exact-split)
under isolated sweeps and has period dividing 432. Thus if
\(9\mid k\) and Y is another such suffix, Y is unchanged.

Use the following four schedules, doubling characters as above.
The last column is the isolated period of their right decoding.

| Name | Schedule | Record used | Period |
|---|---|---|---:|
| S | 00011011 | \(A_1\) | 8 |
| X | 0000011011001111 | \(A_0\) | 144 |
| Y' | 0000001111001111 | \(A_0\) | 108 |
| Z | 0000110010011111 | \(A_1\) | 144 |

By the same paired check, S takes \(A_1\) to \(A_0\), while
X, Y' and Z preserve the two-record condition. S from \(A_0\)
also has free zeros but may leave the condition. To encode a bit,
if needed first use S to reach \(A_0\). Then choose X or Y'.
Each bit costs 16 or 24 cells. After k bits fill the remaining
space by 16-cell blocks X or Z according to the current record,
then S if eight cells remain. This is `shielded_transfer`.
The schedule still determines each bit by the first differing
choice.

Let \(D_R\) be right decoding, and w the doubled schedule of
one of these blocks. The verifier checks two facts by direct
sweeps. First \(D_R(w)\) stays terminal-zero over the listed
period. Second \(D_R(v)\) ends in zero for every nonempty
suffix v of w. Thus for any such v and any schedule t,
\[
       D_R(vt)=D_R(v)\Vert A^{|v|}D_R(t).
\]
Indeed in building v backwards every partial decoding has zero
final site, so the boundary gate into the remaining word is
idle. An initial one simply prepends zero after a sweep.
Consequently z is a concatenation of independently shifted
shielded blocks. Their periods divide 432. Every nonempty
suffix of the entire schedule also decodes to a word ending
in zero, using the same identity for a partial first block.
During the inverse transfer this last zero keeps the gate
into Y inert until all \(2m\) steps are finished, proving (2).

### Keeping the output record for a further transfer

The version `repeating_transfer` uses only X, Y' and Z.
**At most eight successive inputs can be** \(A_1\). Thus among
nine 16-cell blocks at least one choice is available. Use the
first \(A_0\) input to encode a bit by X or Y', choosing X at
any further \(A_0\) in the group. Every output retains the
two-record condition. In particular three bits give 432 cells
that can precede another such block, return the latter to the
same phase and present a valid prefix for the next transfer.

Here is the finite elimination proving the eight-input assertion.
During a consecutive \(A_1\) stretch every transition uses Z.
Start with the singleton set of 18-bit prefixes \(\{A_1\}\).
At each stage extend the current prefixes by 16 bits respecting
pairing, keeping just those whose Z outputs are also current
prefixes. Then repeatedly discard any new prefix with no possible
successor in the new set. Successors are computed by extending
another 16 bits and applying Z. These are the nonrepeated sizes
in `burst_chain()`.

| Bits | Sizes after extension and pruning |
|---:|---|
| 34 | 32, 11, 3, 1 |
| 50 | 8, 1 |
| 66 | 2, 0 |

Each extension or strict pruning adds one required future input
of type \(A_1\), since a true trajectory must pass the test at
its current and next position. A stretch of nine inputs would
therefore survive all eight operations, contradicting the empty
final set.

Run `python3 -m unittest test_prefix_carrier` for the finite
checks and comparisons of both identities with inverse sweeps,
including an extra tail of unrelated mass.
