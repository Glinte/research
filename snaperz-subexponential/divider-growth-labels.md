# Many cycles with periods of order \(n^{23/5}\)

At every width \(n\ge506\), the [alternating clock](divider-growth-clock.md#an-alternating-clock)
gives at least \(3^{n-O(\log n)}\) distinct divider cycles sharing one
primitive period of order \(n^{23/5}\) and one pulse count. The
[code](divider_growth_labels.py) constructs and recognizes indexed
representatives. The last section gives the [parameters for this
family](#using-the-alternating-clock). First we detail the common
construction for the shorter 256-tick clock.

## The 256-tick family

For each \(k\ge0\), put \(n=(7\cdot16^k-4)/3\). The
[256-tick construction](divider-growth-clock.md) has a family
of exactly
\[
                  3^{n-1-24k}
\]
distinct divider cycles with its period and pulse count. This
is a lower bound on the number of cycles with those parameters.
All have period \(4\cdot2^{18k}\) in slots. Each gives a
distinct [physical erodible cycle](frontier-divider.md) at
width \(12(n+1)\), with ordinary period 56 times as large.
The [implementation](divider_growth_labels.py) indexes these
cycles, constructs representatives and recognizes any phase,
using polynomial time in \(n\).

**All widths.** At every \(n\ge260\) a slightly different
construction below gives at least \(3^{n-O(\log n)}\) distinct
cycles with one common period of order \(n^{9/2}\) and one
common pulse count. The period and count can be computed in polynomial
time in the bit length of \(n\). The indexing and recognition
algorithms again use polynomial time in \(n\).

## Independent labels

In the complete [paired expansion](divider-pairs.md) of \(r\)
digits, choose labels \(d_1=0\) and \(d_2,\ldots,d_r\) freely
from \(\{0,1,2\}\). The phase \(h\) ranges over \(0,1,2,3\).
The new orbit determines all its labels and the old orbit.
Indeed, decoding a state gives the labels, phase and old
state. A step advances only the phase unless it wraps, when it
also takes one old step. Thus one old orbit and one label list
give exactly one expanded orbit.

The last pulse at time \(t\) after expansion is the old pulse at
\(\lfloor(t+h+\sum d_i)/4\rfloor\). Compose four expansions
with offsets \(e_i=h_i+\sum d_{i,j}\), numbered from inside out
by \(i=0,1,2,3\). Then the last pulse at time \(t\) is
\[
 f\left(\left\lfloor\frac{t+E}{256}\right\rfloor\right),
 \qquad E=64e_0+16e_1+4e_2+e_3 ,
\]
where \(f\) is the original pulse. Choose phases zero, form the
expanded state, then move it back \(E\) slots. This aligns a
block boundary with time zero. Appending the usual twenty-digit
tail now gives exactly the same period and pulse formulas as
before. For one expanded orbit the 1,024 possible tail states
at a boundary all belong to **one** cycle, since an expanded
lap advances their index by the odd old count.

The code does this shift on the smaller vector. Starting with
motion \(t=0\) at the outermost pairing, assign phase
\((t-\sum d_i)\bmod4\) there and replace \(t\) by
\(\lfloor(t-\sum d_i)/4\rfloor\) for the next inner pairing.
This assigns phases with \(E+256t=0\) for the final \(t\).
Use these phases and construct the expansion from the smaller
vector at slot \(t\).

The expansions at widths \(r,2r,4r,8r\) have a total of
\(15r-4\) independent labels. Since the new width is \(16r+20\),
this gives the increase in width minus 24. Summing from a single
digit gives \(n-1-24k\) independent ternary choices. Distinct
choices stay on distinct orbits by projection to the expanded
prefix and unique decoding. The physical realization also
separates the cycles, since one can recover the slots and digits.

## Recognizing a phase

At each stage check that removing twenty digits leaves a positive
multiple of sixteen. Decode this prefix by four complete pair
compressions. This recovers the inner state, labels and phases,
and hence the offset \(E\). The observed state is \(E\bmod256\)
ticks into a block. Undo just that many steps on the removed
tail, using the current prefix pulse as constant input. Require
the result to be one of the 1,024 boundary states. Iterate on
the inner state until one digit remains.

These conditions suffice. Given the inner orbit and labels, the
prefix is on the orbit of the constructed expansion. At the
corresponding boundary, waiting any whole number of prefix laps
reaches every permitted tail state. The remaining partial block
is determined by its input pulse, so the observed whole state
is reached. A representative and this inverse use base-three
index digits in the order of the expansions, from least significant
to most significant, omitting the forced first labels.

Each stage takes \(O(r^2)\) small operations on a width proportional
to \(r\), including the shift by the offset and linear-size ternary
index arithmetic. Widths decrease geometrically under decoding.
The table of permissible tail states is constant in \(n\).

## Inserting packets without changing the clock

After four complete expansions, the first fifteen positions
act as relays in front of the first data digit. Their final pulse
has just one hit in a period of 256 slots. To see this, stop
each expansion just before the first data digit, obtaining
prefixes of length \(1,3,7,15\). An unpaired last
rank with allowed label \(0,1,2\) preserves the pulse count and
quadruples the period. The first six positions are the complete
expansion of the preceding three-position prefix. Thus the
sixth pulse consists of four consecutive hits per 64 slots.

At this point insert any \(d\) copies of the nine digits
\(003100323\) immediately after the sixth digit, with a common
time shift as in the [packet loop](cut-time-divider-loop.md).
Each copy returns after 256 slots and emits precisely its
incoming packet. All old digits therefore follow their old
trajectories. The original period is a multiple of 256, so
the inserted digits leave the period unchanged.

For unique indexing we specify the shift at every phase.
Let \(a\) be the time modulo 256 of the single hit at the
original fifteenth rank. There is a unique \(d'\) in
\([a,a+64)\) congruent modulo 64 to the starting time of the
four-hit packet at rank six. Delay the loop by \(d'\) slots.
After a step this delay decreases by one modulo 256, which
is exactly the shifted loop's current state. Thus removing
the extra copies and testing their digits against this rule
recognizes the insertion at any phase. Projection recovers
the original trajectory, so different choices of relay labels
still give distinct cycles.

## Hitting each length

For \(n\ge260\), take \(k\ge1\) maximal with
\(49\cdot16^k\le3n+4\). Put \(T=16^k\). Choose a seed width
\(s\) among \(7,\ldots,15\) such that
\[
      n-sT-20(T-1)/15\equiv0\pmod9 .
\]
There is a unique choice because \(T\) is invertible modulo
nine. Use the first \(s\) digits of a [maximal
witness](divider-order.md) at width \(s+1\). These have period
\(2^{s-1}\) and odd count, by the last quadrupling.

Divide the displayed difference by nine to obtain \(D\).
This integer is nonnegative by the choice of \(k\), and
\(D<253T/9\) by maximality. Write
\[
               D=d_1 16^{k-1}+\cdots+d_k,
 \quad 0\le d_1\le449,\qquad 0\le d_i\le15\quad(i>1).
\]
These are ordinary base-sixteen digits except that the first
stores all remaining high bits. At stage \(i\) insert \(d_i\)
loops. The new width from width \(r\) is \(16r+20+9d_i\),
so the final width is exactly \(n\). The number of independent
labels over all stages equals
\[
                  n-s-24k-9\sum_i d_i=n-O(\log n).
\]
All these choices have period \(2^{s-1+18k}=\Theta(n^{9/2})\).
They also have the common pulse count from the original
256-tick recurrence, starting with the chosen seed.

The routines `padded_count` and `padded_cycles` give the
parameters and family size. The latter returns a number with
\(\Theta(n)\) bits if expanded in full. Use
`padded_representative` and `padded_orbit` for indexing.

Run `python3 -m unittest test_divider_growth_labels`. The tests
compare full laps at width 36 and recognize inverse-time shifts at
width 596, where the period is \(2^{38}\) slots.

## Using the alternating clock

Use five paired expansions at every stage and append the
26-digit tail from the [alternating clock](divider-growth-clock.md#an-alternating-clock).
The same phase compensation aligns a 1,024-tick block boundary.
The 8,192 permitted boundary states form **one orbit** at any
such prefix phase by the alternating lemma. The old period is
even and its count odd. Hence the number of each kind of block
in a lap is odd. Recognition now uses five pair compressions
and a test against the alternating table after undoing the
partial block. The test only needs membership, even when an idle
block moves the tail.

From one digit, after \(k\) lifts, the width is
\(n=(57\cdot32^k-26)/31\). Five pairings on a width \(r\)
supply \(31r-5\) free labels and the width increases by \(31r+26\).
Thus the indexed family has exactly \(3^{n-1-31k}\) cycles with
period \(4\cdot 2^{23k}\).

For every \(n\ge506\), take \(k\ge1\) maximal with
\(491\cdot32^k\le31n+26\). Write \(T=32^k\). Choose the unique
\(s\in\{7,\ldots,15\}\) so that
\[
             D=(n-sT-26(T-1)/31)/9
\]
is integral. The bound defining \(k\) makes \(D\) nonnegative,
and maximality gives \(D=O(T)\). Expand \(D\) into \(k\) base-32
digits with an unrestricted leading digit, which is still
bounded by a constant. These are the padding counts \(d_i\).
The loop at position six remains available since the outer
four pairings give the same 15-position relay prefix as before.

Now a stage takes width \(r\) to \(32r+26+9d_i\). It follows that
the final width is \(n\), the number of labels is
\(n-s-31k-9\sum_i d_i=n-O(\log n)\), and the period is
\(2^{s-1+23k}=\Theta(n^{23/5})\). The pulse count follows from
the same recurrence as without padding. Each example is
erodible at physical width \(12(n+1)\).

Pass the keyword argument shown below to select this family.

    from divider_growth_labels import (
        ALTERNATING, padded_count, padded_representative, padded_orbit,
    )
    print(padded_count(700, family=ALTERNATING))
    z = padded_representative(700, 37, family=ALTERNATING)
    assert padded_orbit(z, family=ALTERNATING) == 37
