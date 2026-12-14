# Variable first and last gaps in the binary delay test

Use the [binary sections](rank-section-binary.md) of weight
438 with gap sizes h and \(h+d\). Allow **either size** at
both ends of each section. The marker words Z and Y mark
the long gaps, forcing a mark on the first and last gap,
respectively. The same derivation from physical sections
with sole discharges at site 17 gives
\[
                 Z_{k+s}=Y_k,\qquad 0\le k<N-s,              \tag{1}
\]
for some \(2\le s\le n-17\). Indeed the spacing of vacancies
and the final pile formula in the
[two marker words](rank-section-binary.md#two-marker-words)
still apply, and a special endpoint still exceeds the
threshold regardless of its gap size.

Here we test (1) **alone**. Feed in a queue of s bits from
the preceding Y, at a section boundary. Can it generate two
different next sections, each followed by a new start bit?
The exact set of delays permitting such a queue is

| h | d | Delays allowing two choices |
|---|---|---|
| 3 | 1 | \(7,\ldots,23\) and \(29,\ldots,48\) |
| 4 | 2 | 3 and \(9,\ldots,52\) |

Outside these ranges the process is deterministic in both
directions when another section follows. In particular with s
fixed outside the ranges there are at most \(2^s\) possible
lists of any prescribed number of sections, up to a constant
factor for the final section. The same statement holds with a
prescribed total number of gaps by supplying the final section.
An initial queue can be filled from the first s Z bits, padding
if needed. A list too short to supply them may simply use the
whole Z word, with padding, and the same reconstruction.

## Testing a queue

At each step read the first queue bit as Z, remove it and
append Y. On the first gap Z must be one, so try either size.
Then Z tells the size of every remaining gap until the sum
reaches 438. Reject an overshoot. Append the actual long
indicator except at the last gap, where Y must be one.
At the end require the next queue bit to be one. Reversal
exchanges Z and Y, giving the same test backwards.

Suppose both first sizes work. Write X for the queue at entry,
with \(X_0=1\). Through the section, the long indicators are
the periodic repetition of X if the first gap is long, or of
X with bit zero cleared if short. The forced last Y cannot
affect even the first Z of the next section since \(s\ge2\).
Thus the long-first choice uses fewer gaps. Write m for its
length, M for the other, and
\[
              m=rs+u,\quad M=ts+v,\quad 0\le u,v<s.
\]
We need \(X_u=X_v=1\) and \(v>0\).

In the shorter list the total reaches 438 after m gaps.
The other choice then lacks \(d\lceil m/s\rceil\).
Its next gap costs h if \(u=0\) and \(h+d\) otherwise.
In both cases \(rd\ge h\). Each complete period of X
costs at least \(hs+d\). Hence for **any** h and d,
\[
                       \lceil h/d\rceil(hs+d)\le438           \tag{2}
\]
is necessary for two choices.

For the remaining delays enumerate \(m<M\) whose required
long counts \(L_k=(438-hk)/d\) are integers in \([0,k]\).
For each possible queue population \(1\le p\le s\) the
prefix count \(F(j)=\sum_{a<j}X_a\) must satisfy
\[
 F(0)=0,\quad F(s)=p,\quad F(u)=L_m-rp,\quad
 F(v)=L_M-t(p-1)+1.
\]
These conditions together with the three required ones
are sufficient. Sort the four prescribed points by their
arguments, merging duplicates and rejecting conflicting values.
Between successive points the count must increase by at least
one and by at most their distance. This is exact since the
left endpoint of each interval requires a one and any other
ones may follow immediately. The
[integer check](rank_section_endpoints.py) gives the table
without enumerating the queues.

## Genuine branching in the words

The following pairs of loops each return to the indicated
queue. Each digit specifies the choice of a first gap for
one complete section, with 1 meaning short.

| h | d | Queue X | First loop | Second loop |
|---|---|---|---|---|
| 3 | 1 | 1001001001 | 011 | 1 |
| 4 | 2 | thirteen ones | 0 | 1000 |

In each case the loop containing a single section can be
repeated to match the other's number of sections. Arbitrary
concatenations give exponentially many words of the same
physical duration satisfying (1). For direct verification
the code checks \(ZX=XY\) by concatenation for each loop.
The physical suffix can impose further conditions even when
the delay is known.

    python3 rank_section_endpoints.py
