# Recovering transfer markers from peak choices

Take the inverse packed lap of width \(n\), starting at the packed
row. Use all the [adjacent support pair words](support-mirror.md#one-extra-bit-on-the-transfer-list)
in ordinary time. At each site \(1\le i<n\), also use this short
projection of its [peak word](gap-peaks.md).

* Move the initial letter to the end.
* At each S, record the number \(d\) of consecutive O letters
  immediately preceding it, including a zero when there are none.

Let \(D\) bound the number of distinct substrings of length \(k\)
divided by \(k\) on all these individual words, taking every \(k>0\).
Then [the pair counter](support_pairs.py) computes the packed period,
midpoint bit and physical count from \(n\) alone in deterministic
\(\operatorname{poly}(n,1+D)\) bit work. The same conclusion holds
with complete peak words in place of their projections. The cases
of pair words alone or peak words alone remain open.

## What S marks

At site \(i\) let \(L,C,U\) be the left, central and right support
bits, with an empty right exterior. A maximal positive run of \(C\)
consists of \(a\) ticks with \(L=0\) and then \(b\) ticks with
\(L=1\). Indeed, once \(L\) becomes positive it stays positive
through this run. The last tick must have \(L=1,U=0\), by the
[inverse update](local-history.md), so \(b\ge1\). Put \(m=a+b\).
Write \(\chi\) for the bit saying that at least two ticks in the
run have \(U=0\). Such ticks are called discharges.

The [ordinary peak formula](gap-walks.md#which-ordinary-phases-are-peaks)
records exactly the ticks other than \(LC=11\). At \(C=0\) it gives
a shared peak. This letter is S precisely when the previous tick
had \(LC=11\). To check this, suppose first that the preceding tick
is also a peak. Its \(C\) cannot be positive since a positive pile
with \(L=0\) stays positive. Thus both peaks are shared. The mass
strictly before the site is unchanged, since a positive transfer
would make \(C\) positive. The peak heights agree and the layer
times differ by two, giving R. Conversely an R has its preceding
peak one ordinary tick earlier by the peak formula, excluding 11.

Consequently each S occurs on the first zero just after a positive
run. Moving the time-zero letter to the end handles a run ending
on the last tick of the lap. For this run and every other, the \(a\)
initial ticks produce a block of letters T at \(U=0\) and O at
\(U=1\). The remaining \(b\) ticks are omitted. The block may be
empty. Its number of T letters is the number of nonfinal discharges.
In particular \(d=a\) when there is just one discharge.

## Two additive checks

Read from the right pair \(CU\) the position \(v\) of the penultimate
discharge within each run, one-based, using zero if absent. Then
\[
        \chi=[v>0],\qquad v+d=a.
\]
The left pair \(LC\) gives \((m,b)\), and the right pair \(CU\)
gives \((m,v)\), each on its own run list. Apply the
[additive grammar theorem](additive-history.md) to \(v+d=a\).
It gives a joint grammar of \((v,d,a)\) in polynomial work, in
particular a grammar for \(2d+\chi\). Apply that theorem again to
\[
                  2b+(2d+\chi)=2(m-v)+\chi .
\]
All three inputs are now available. Its joint output gives exactly
the required \((b,\chi)\) marks. The reflected order identifies
these with the [marked incoming amounts](support-mirror.md#a-record-available-at-the-end-of-a-run).

There is a second peak projection equivalent to the original marks
in the presence of the pair words. Record \((a,\chi)\) at each S,
counting all T and O letters since the preceding S and testing for
at least one T. The identity
\[
                      2b+(2a+\chi)=2m+\chi
\]
recovers \((b,\chi)\). Conversely apply the same theorem to
\(2a+(2b+\chi)=2m+\chi\). These identities avoid an arbitrary
alignment of two compressed words by using the right pair's common
clock for \(m\) and \(\chi\).

## Cost and scope

Each run list above can be formed on a binary concatenation grammar
by keeping an unfinished prefix, a grammar of complete records and
an unfinished suffix. At a join at most one record is completed
across the seam. For support pairs use zeros of the central bit as
separators and discard empty runs. Keep the length, overlap count
or last two discharge positions, as needed. For peaks use S as the
separator, retain empty records, and keep the count of T and O, the
presence of T, and the trailing O count. Any R precedes the T and O
block in a complete segment. The fields require \(O(n)\) bits even
when \(a\) is very long, since \(p_n<4^n\).

The usual [grammar and substring bounds](local-history.md) and the
two additive checks therefore give a polynomial bound on the
substring ratios required by the pair counter. The calculation
only bounds its true histories. The counter discovers its own marks
without being supplied with either peak projection.

The [conversion](carry_return_peak_marks.py) acts on ordinary grammar
handles. Its [tests](test_carry_return_peak_marks.py) compare both
routes with the direct transfer markers through width 19 and with
\(2^{24}\) copies of the width-seven lap. This conversion assumes
that the inputs describe the packed trajectory. It does not certify
arbitrary supplied peak words.
