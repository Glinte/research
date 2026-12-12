# Equal terminal histories can hide different numerical periods

At width **72** these two erodible states have ordinary primitive
periods **52** and **104**, respectively. Both have root colors
chi=eta=0. Their positive-time terminal words are both
`(0^47 11 0 11)` repeated forever.

    410007101000010210111300201301018010000003110011112101120301031010201201
    211102104000212002201103100140100500001122110051201000102022001210201201

The same phenomenon holds at every width from 393 on. Even adjoining
the whole sequence of remaining erasure times to the observations
fails at width **254** and every width from 508 on. At 254 one gets

    H(A^t x) = H(A^t y) = 1000 - (t mod 52)

for every ordinary phase t, where H is the number of erasing sweeps
to empty.

These are scalar period counterexamples to the possibility left open in
[terminal observation](terminal-observation.md) and its
[root-color refinement](root-terminal-observation.md). They concern
the erodible joint-color domain. A decoder specialized to the canonical
root cycle or to a narrower return section is a separate question.

## Small active words

The [constructor](peak_gap_alias.py) is an explicit list of short words.
Run the finite certificate with

    python3 -m unittest peak_gap_alias_test

Here is the verification. Use [two-cut coordinates](two-cut.md).
A lower state u supplies the periodic driver w given by its terminal
bits at positive times. Add an active word v of length k+1, joining as

    u[:-1] || (u[-1] + v[0] - 1) || v[1:].

At each bit 1 sweep v ordinarily. At 0 require v[0]=1 and sweep
only v[1:]. A step in the constructor is one such join followed by a
fixed ordinary phase advance. Test the active word until its first
return after q copies of w. Test every balanced cut of the active word
for a visit over those copies. By the two-cut product and the
[contact characterization](periodic-contact-transfer.md) this
preserves erodibility and takes lower primitive period P to
`lcm(P, q |w|)`. Read the output driver from the successive active
last cells, reducing to the primitive word and rotating forward by
the phase advance. Each active word below starts with 1.

Let U be `0^7 1^19` and V be `0^47 11 0 11`. The two seeds of
widths 32 and 38 in the constructor have driver U and period 26.
The following table gives all steps in the two tails. The incoming
driver is U on the first step of each tail.

| Tail | k | Active word | Phase advance | q | Output length | Full period |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| A | 29 | 115000031010211121001130021200 | 16 | 1 | 26 | 26 |
| A | 11 | 120230200110 | 22 | 2 | 52 | 52 |
| B | 8 | 111501000 | 46 | 2 | 52 | 52 |
| B | 10 | 14122000010 | 22 | 2 | 52 | 104 |
| B | 6 | 1400200 | 25 | 1 | 52 | 104 |
| B | 10 | 14010012200 | 41 | 1 | 52 | 104 |

Both tails end at V. The second step of B creates the discrepancy
between observed and full period. Widths match because
32+29+11 = 38+8+10+6+10. The seed orbits have both root colors zero
by direct replay. Joining leaves all their first four columns intact
up to a phase shift. This proves the claims at 72. They also admit
a direct check by ordinary sweeps of the displayed digits.

## Widths, multiplicities and shared columns

Before either tail, insert an arbitrary message of U-to-U loops
from `LOOPS`. Each has q=1. The letters a, b, 0, 1, c add respectively
24, 46, 47, 47, 99 cells and have phase advances 14, 16, 16, 15, 15.
Use the same message on both sides. All added widths from 321 on are
attained. One can start with the set containing zero and for each
attained length in increasing order insert its sums with the four
distinct lengths. This includes 321 through 344, then addition of 24
suffices.

There are at least 2^r distinct cycles of **each** period at width
72+47r, all with the same terminal observations up to phase. Indeed
consider two binary messages differing first at one place. Project
back to the particles immediately before and immediately after that
place. The later tail and loops merely advance both projections by
the same time. Normalizing the second projection to positive-time U
selects a unique phase modulo 26. The first projection then has
driver U advanced by 16 or 15, distinguishing the two possibilities.

A variant also hides the period from observations of an arbitrarily
long prefix. Start with the same width-32 seed on both sides. After
any common message, use the additional loops `00b` before A and
`1c` before B. These endings with tails add 180 cells on each side.
The total further advances are 86 and 164, congruent modulo 26.
Consequently all except at most the last 181 cells agree forever by
the join formula. A sharper bound leaves only 140 potentially differing
columns between two matching ends. For the empty common message, check
the first 71 and last one through 104 sweeps at width 212.
For a common message adding L cells, the ending trajectories relative
to the overlap are unchanged, since they use only U. Thus agreement
extends to the first 71+L and the last one.

For any pair above, a **common** final active word `13010` has q=1
on V. This preserves periods and gives identical histories on the last
five cells. Instead `120120210` has q=3 and produces periods 156
and 312 with identical histories on the last nine cells. The first
examples are at widths 76 and 80. The identical suffixes contain the
rightmost particle at every time. Indeed the active word has full
mass k+1, of which at most one is subtracted at the overlap.

## Matching every erasure duration

Use the [period-26 code](period26-code.md) on any message M, of added
width L and weight W. In this paragraph c denotes the 52-cell code
symbol of weight 208, distinct from the U-loop symbol c above.
Use the following two recipes.

* On A take the code for Mcc at phase 21-W. Join the first word of
  `BRIDGES`, advance zero, then use two U-loops a and tail A.
* On B take the code for M at phase 21-W. Join the second word of
  `BRIDGES`, advance two, then use four U-loops 1 and tail B.

Both codes have driver `0 1^25` in this phase. The bridges add 46
and 16 with q=1 and output U. Thus both widths are 254+L and the same
two periods and terminal driver V follow. Both projected copies of
the code for M are advanced by 14 modulo 26, so the first 15+L cells
also coincide throughout. The code head has joint colors zero.
Its first four columns are independent of the message by the height
bound nine in the code certificate.

For empty M, verify the displayed erasure times directly from
the two laps. For each phase t and rank i use the first strictly
later time when cut i-1 is balanced. By
[balanced-prefix coupling](particle-pump-completion.md), starting
with rank i remaining this gives the time to delete that particle.
Repeat down through rank one. The [test](peak_gap_alias_test.py)
computes this table in increasing order of prefix length and also
checks literal erasure at phase zero.

For general M, all ranks added after the initial codes have exactly
the same contact schedules relative to those codes as for empty M.
This follows inductively from the active steps, which see the same
drivers. For the first added rank, the cut before it is balanced
precisely when the active word starts with one. Thus the time and
phase to delete all added ranks are unchanged. At this point the
remaining code has exactly W extra erasure time by the period-26
formula. On A the extra two c letters were already present in the
empty-message case and 416 is divisible by 26. This proves

    H(A^t x) = H(A^t y) = 1000 + W - (t mod 52).

A common final active word as above preserves equality by the same
argument. For binary M of length r and fixed Hamming weight b, all
binomial(r,b) messages give the same entire pair of observation
histories. They yield distinct cycles on each side since projection
recovers the initial code cycle. Finally the code widths 24, 46, 47,
52 attain every L from 254 on by the same 24-residue check. This
gives the claimed range starting at 508.
