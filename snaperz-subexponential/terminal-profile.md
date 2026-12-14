# The motion of the last cut records both used codes

For an ordinary row x of width n≥2 record its terminal bit ℓ.
If ℓ=1 discard that singleton. In the remaining row take the last
prime, and call the length **before** it z. Our observation each
tick is the pair (ℓ,z). This includes (1,n−2) at a row ending in 11.

At a [forward mark](terminal-passage.md), record two pieces of the
[atom](terminal-atoms.md), one at v and one at Nv. Each consists
of the copy bit, head a and used list B after the head, with the
unused deficit or an external flag. Call this the **pair of codes**.
It omits both left words. Use the same convention as in the
[atom word tests](terminal-word.md).

There is an exact translation in both directions.

* The cut observations identify all the marks and recover both
  codes. At each mark only the interval to the next mark and the
  first change there are needed.
* Given the current cut and both codes, the observations through
  the next mark are fixed. In particular a located atom determines
  all the intervening cut motion independently of its two exteriors.

Even an entire periodic cut trace can lose the left part of
an atom. A [pair of erodible examples](#a-loss-that-persists-forever)
below has different atom widths at corresponding phases.

[Translator](terminal_profile.py) · [Tests](test_terminal_profile.py)

## An internal interval

Write k and k' for the lengths of B and B' at v and Nv.
Use i,j,s from the [failed read](terminal-turns.md#what-the-failed-zero-does)
and let r be the forward duration. The copy bit is constant.
Starting at the mark at time zero, the changes are as follows.

* There are k unit increases of z, possibly simultaneous, at
  the positive times

      u_p = 1 + sum(c[:p]),            1 ≤ p ≤ k.

* There are k' unit decreases, at the forward output times
  r+1−v_p, where

      v_p = p + sum(c'[1:p]),          1 ≤ p ≤ k'.

The two c lists belong to v and Nv. In particular u_k=k+i,
and the first decrease occurs at u_k+s+1. The duration is
r=k+k'+mass(B').

Indeed in reverse traversal from the other mark, the first
release is on tick one. The successive waits between releases
are c'[1],...,c'[k'−1]. There are s more waits at the maximum
before the first attachment. The attachments read [reverse
erasure](terminal-turns.md#following-the-turns-in-one-terminal-gap)
from the maximum, with the successive runs of zeros

    c[k−1], ..., c[1], c[0]+1.

A pop costs no time of its own. Each inverse sweep takes all
successive pops just before its zero. Reading the pop positions
backwards gives u_p above, including the coincident jumps when
a run of zeros was empty.

To decode, read the lists u and v from those jumps. Their first
head a is u_1−1. Differences of u recover c[1:k], and differences
of v minus one recover c'[1:k']. The other head a' equals that
of the next mark, since F fixes the head. At **any** mark its
head is the time to the first different observation minus one.
Now compute

    i = u_k−k,    j = 1+a'+sum(c'[1:k'])−k',
    s = r−u_k−v_(k').

The remaining digits are c[k]=j+s and c'[k']=i+s. The unused
deficit on both sides is i+j+s−2.

## An external interval

An interval is external exactly when the copy bit changes at
least once. Let m,m' be the full code lengths at v,Nv. They
are respectively n−2−ℓ−z at the two endpoint marks. The
duration and the time of the first copy change are

    r = m+2+2m'−a'−ℓ,       t = m+1.

Use the same jump rule with k=m and k'=m', interpreting empty
lists literally. At t add ℓ extra units to z. If the destination
is lower, subtract one extra unit at t+1. The first copy bit
persists up to but excluding t. At t it flips. From t+1 the
destination bit applies.

This is the [external mark calculation](terminal-section.md#time-between-marks)
with the individual release and attachment times retained.
Starting on top, the first m+1 ticks reach a row ending in 11.
On the next tick the clipped last prime either stays at length
two in the top copy or grows from one to two in the lower copy.
Starting below, the tick that would form a terminal pair on
the smaller row instead changes its last singleton to two by
absorbing the lower bit. There is one extra unit of z at that
tick and no further copy change. These conventions also give
the stated first-change rule at head zero.

Keep only the first m increases in forward order and the first m'
decreases in backwards order. This removes the extra units.
The differences now give all the digits after the heads.

## Recognizing the marks

Use the row immediately before the current one and the first
different observation strictly later. A mark occurs exactly when

1. the current pair is not (1,n−2),
2. the preceding tick changed copy or decreased z, and
3. the next change changes copy or increases z.

Indeed every interval starts with an increase or copy change
after some possible waits. It ends on a decrease or copy change.
The only other join between a change of the second kind and one
of the third kind can be the intervening 11, excluded by rule
one. More explicitly, on an external interval, after the first
copy change all remaining changes are decreases except possibly
the tick immediately leaving 11. The arriving 11 itself is never
a mark. Interior ticks on a plateau fail the preceding-tick test.
[The section](terminal-section.md) covers every cycle, so there
are no unaccounted cyclic traces.

## A loss that persists forever

Consider the following marked rows at width fourteen.

    x = (1,1,2,0,1,2,1,1,2,1,0,0,2,0)
    y = (3,0,0,3,0,0,2,1,2,1,0,0,2,0)

The first N atoms have widths fourteen and eight. The cut
observations are identical forever. Both ordinary cycles have
primitive period 53, they are disjoint, and the two erasure
durations are 77 and 74. Replaying 53 sweeps on each and
checking the union size 106 certifies the infinite claim.

One mechanism explains why the cut cannot see the difference.
Take any word u and follow its terminal bits on positive
outputs. Suppose these parse into blocks 00 and 011. On
starting with u || 20 each such block leaves a suffix 20 and
an unchanged ordinary evolution of u at the block end.
Indeed the first zero leaves 11, a second zero restores 20.
On the other branch the first one absorbs a singleton at the
last cell of u and leaves 01. The next one must have preserved
the ordinary terminal singleton, so the preceding gate there
is idle. The extra unit goes back out, restoring 20. The cut
values depend only on the block and the width. The two shorter
words in the display both have terminal period 53 with ones
just at ticks two and three. This extends the phenomenon of
[terminal aliases](terminal-observation.md) to the cut trace.

These examples are outside the packed cycle. In fact the packed
root can be recognized by a top mark with head n−2 and z=0.
The cut trace of the packed cycle therefore has full period.

## Comparing word descriptions

Record the pair of codes once per mark or the cut observation
once per tick, starting at the packed root. The two words admit
concatenation grammars of polynomially related sizes, allowing
polynomial factors in n.

For expansion, take a copy of each grammar rule for every
possible input z. A letter produces at most 3n−4 observations,
omitting the last endpoint, and the next z. A concatenation feeds
that next value to the next child. For decoding use the local
rule above with a window of length at most 6n+2. On each
concatenation only O(n) windows straddle the join. Keep as the
rule's output the list at windows entirely contained in it.
Insert the crossing outputs between the two child lists.
A cyclic boundary can be supplied by copying at most O(n)
letters at the ends. This proves both bounds. In particular
a small grammar for the atom word suffices for the cut trace.
The converse is open on the packed trajectory.

## Measurements

    g++ -O3 -std=c++17 terminal_atom_measure.cpp -o /tmp/atom-words
    /tmp/atom-words 69 1125011 --words

For each word the table gives the maximum number of distinct
length-k substrings divided by k, without wrapping. The left
column counts only the retained z word of each atom. The single
code is at v. The pair adds the one at Nv. On a packed lap the
second code is also the first code at the reflected index −i−1
modulo the number of marks. Indeed the starting vertex is
F-fixed and FN advances the mark.

| n | Atom | Left | Single code | Pair | Cut per tick |
|---:|---:|---:|---:|---:|---:|
| 31 | 1297/1 | 755/2 | 2825/3 | 1126/1 | 24374/26 |
| 35 | 1404/1 | 733/2 | 4555/4 | 1267/1 | 33057/29 |
| 47 | 759978/7 | 236295/12 | 739595/7 | 758184/7 | 7376667/63 |
| 50 | 6713/5 | 2260/9 | 7651/6 | 6690/5 | 97760/70 |
| 69 | 13919/7 | 1565/7 | 13586/7 | 13911/7 | 139897/69 |

Run `python3 -m unittest test_terminal_profile test_terminal_atom_measure`.
The tests cover all intervals and full cyclic traces through
width ten. The C++ scanner is compared with literal substring
sets on packed laps through width 21.
