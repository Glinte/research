# Finite disturbances in physical prefix towers

Use a [physical extension](frontier-tower.md) that retains
\(k>0\) new sites and has any finite temporary cap. Signal
time runs in inverse sweeps. The output is read at the new
cut before each update. The conclusions also hold for the
terminal occupancy if all sites are retained.

**Theorem.** Consider any bi-infinite accepted input and row
trajectory. Suppose the input agrees with a periodic word
on \(t<a\) and with a possibly different periodic word on
\(t\ge b\). Then the output agrees with periodic words on
\[
                 t<a+k,\qquad t\ge b,
\]
respectively. The assertion includes \(a\ge b\), in which
case the two required agreements overlap. If periodic output
tails are already specified sufficiently far out, the
agreements hold with those same tails on the stated ranges.

To prove this, follow the row through repetitions of the
left periodic input up to time \(a\). Its state at and before
\(a\) lies on an indefinitely repeatable periodic trajectory,
by finiteness and determinism. Continue that trajectory
forward. The actual row first differs, if at all, at its
first site at time \(a+1\). The inverse flux update has
radius one. Thus the site numbered \(k\) from the left,
and its right neighbor if present, still agree at every time
less than \(a+k\). This proves the first assertion.

From time \(b\) onward the row takes a periodic input.
At that phase, the update over a whole input period is a
partial injection. Its infinite future from the given state
forces that very state onto a cycle, so output is periodic
already from \(b\). Finally, periodic sequences agreeing on
a half-line agree everywhere.

For a stack of extensions with \(w\) total new retained
sites, the left endpoint advances by \(w\) and the right
endpoint stays fixed. This is simply induction. In
particular, the output of an isolated input disturbance of
length \(L=b-a\) satisfies the following restrictions.

* If the specified periodic output is the same on both tails,
  all discrepancies fit in at most \(\max(0,L-w)\) ticks.
* If the two output tails have periods \(p,q\), they agree
  everywhere once \(w-L\ge p+q-1\). Indeed this many
  consecutive common letters force equality by the elementary
  [periodic overlap lemma](peak-gap-contraction.md).

Thus an exact counter cell in which one isolated increment
can propagate unchanged at a fixed delay through the cell is
impossible. The baseline between increments can itself be
nonconstant and periodic. Changing the packet format at each
cell also fails to transmit a single disturbance indefinitely
when all background periods stay bounded. The
[base-four cell](frontier-divider.md) escapes the unchanged
background condition. For example one advance from two to
three amid idle slots starts a whole periodic train of
output ones. The lower and upper backgrounds on the two
sides of this transition are different.

## Consequence for finite period bounds

Suppose all proper cut signals in a physical tower have their
primitive words partitioned into at most \(R+1\) pieces of
period at most \(B\), and all rows have width at most \(K\).
Write \(A=\operatorname{Catalan}(K+1)\). Then the primitive
period \(P\) of the terminal state satisfies
\[
          \log P=O\big(A^2\log(2A) B(R+1)^2\big).
\]
This complements the compressed counter by bounding the
actual periods in this subclass.

Here are the changes to the [compatible tower
proof](peak-gap-contraction.md). Mark starts of length-\(2B\)
windows having no period at most \(B\). A consecutive
interval of unmarked starts \([a,b]\) yields a periodic word
on \([a,b+2B-1]\) by overlap. If the interval of starts has
length at least
\[
               G=(R+2)(A+1)B,
\]
then over that input word there is a row repetition at a
multiple of the local period, of size at most \(AB\).
Indeed there are at most \(A\) possible rows, including
all deficits. Injectivity places the first row itself on
the cycle. The same light-cone argument as above now gives
an output periodic continuation on **the longer interval**
\([a,b+2B-1+k]\).

If the outgoing primitive word has length at least \(G\)
and the partition promise, the first \(G\) ticks include a
piece of length at least \((A+1)B\) and period at most \(B\).
Its continuation coincides with the computed one by overlap.
Consequently the entire interval \([a,b+k]\) consists of
unmarked starts in the output.

Put \(D=(R+1)(G+2B)\). At a proper level with primitive
signal length above \(D\), marks exist, and after filling
gaps of length below \(G\) between marks, each remaining
component has length less than \(D\). This follows by
covering the marks by the \(R+1\) intervals of length
\(2B-1\) preceding the partition breaks, including wraparound,
and filling short gaps in that larger set. Across two such
large levels, unfilled gaps survive and expand to their
right by \(k\) ticks. Thus each new component fits inside
an old component with its first \(k\) places removed. A
consecutive run of large levels has fewer than \(D\) sites
added internally.

For every step the retained period divides the previous
retained period times the number \(q\le A\) of driver laps.
More precisely it divides the least common multiple of the
previous retained period and \(dq\), with \(d\) the preceding
primitive signal period. The new signal period divides
\(dq\) too. Starting at the empty prefix with both periods
one, the first large level in a run has signal period at most
\(AD\). Each following large level increases that bound by
at most a factor \(A\), so every \(dq\) including the final
one is at most \(D A^{D+2}\). Its prime factors are at most
\(A\). The final least common multiple is bounded by
\((D A^{D+2})^A\), as claimed. This bound allows
nonerodible temporary caps and makes no assumption on
contact at intermediate levels.
