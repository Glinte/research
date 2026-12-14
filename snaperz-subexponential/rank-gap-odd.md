# Two collision masks and a length on each positive run

On the inverse packed lap of width n take times 0 through \(p-1\).
At each site write L, S and U for support on the left, at the site
and on the right, with missing neighbors empty. Record the two
[collision masks](rank-gap-signal.md)
\[
                              (LS,SU).
\]
Call a word small when it has a small binary concatenation grammar.
All implications below cost a fixed polynomial in n and the source
grammar sizes. Equivalently one can use the largest number of distinct
length-k substrings divided by k, by the
[factor bound](local-history.md#4-bounding-the-number-of-phrases).

The [two-mask theorem](rank-local-pairs.md) now removes the extra
observation at all widths. This note gives an intermediate decoder
used there. At a receiving site \(j>0\), on each
positive run of S write

* z for the preceding empty length, cyclically including any trailing
  zeros in the first z,
* a for the number of initial ticks with \(L=0\),
* b for the number of remaining ticks, all with \(L=1\).

Indeed the left support cannot drop while the center stays positive,
and the final tick of a positive run has \(L=1,U=0\). Thus \(b\ge1\).
Write v for the a right bits on the initial ticks. The right bits
during the last b ticks are \(1^{b-1}0\).

**Theorem.** In addition to the two-mask word, it suffices to have
one of the following three separate words at each receiving site,
with one letter per positive run, starting with the first run after
the packed root. The choice may vary by site.
\[
           (z,\nu),\quad(a,\nu),\quad(\ell,\nu),\qquad
           \nu=[b>1]\,[v\text{ is empty or the single bit }0].
\]
Here \(\ell=a\) if v contains no one. Otherwise \(\ell\)
is one plus the number of leading and trailing zeros in v.
In particular **\(\ell\le3\) whenever there is a gain**.
Large values occur only during stretches of isolated support.

The [edge counter](idle-history.md#hiding-every-11-pair) computes
the period, terminal parity and pulse count from n alone in bit
work polynomial in n and the maximum factor ratio of the selected
words and masks. It needs no choice or predicted length as input.
The growth of these ratios on packed laps is open.

As an alternative, the separate **single-site support** S at each
site together with the masks suffices even to bound the complete
[three-bit history](support-mirror.md#counting-from-support-words)
\(W=(S,U,LS)\). That condition is therefore equivalent up to
polynomials to the W bound. The proof uses a different final
synchronization. Both alternatives avoid assuming small grammars
for the joint history of S with its masks.

## An erased clock

Call each tick with \(LS=0\) a unit, including the immediately
following \(LS=1\) ticks in the same unit. The root starts a unit.
At its first tick record the gain bit \(E=SU\) and a birth bit C
saying S changes from zero to one on the next step. Let B be the
length of the following \(LS=1\) part and \(J=[B>0]\).
These capital letters are indexed by units. The positive B entries
are the run lengths b, in order.

The masks give \((E,B)\) by a bounded counter since \(B\le n\).
The [packed reflection](rank-gap-signal.md#two-marks-on-a-palindrome)
on u units gives \(E_i=E_{-i}\) and \(C_i=J_{-i-1}\), modulo u.
Thus \((E,C)\) is also small by reversing and shifting a bit.
It remains to synchronize C with the other marks.

Index positive runs from zero. Let \(h_i\) be the unit carrying
the i-th positive B and \(g_i\) the i-th birth unit. Then
\[
           h_{i-1}<g_i\le h_i,\qquad
           g_i-h_{i-1}=z_i,\qquad h_i-g_i=a_i.
\]
Use cyclic differences in order, counting one full turn for a
single hit. The tick ending a run is the last tick of unit
\(h_i\). The next \(z_{i+1}\) ticks are empty, each a new unit,
and the last such tick produces the birth. Even when \(a_i=0\)
these formulas hold, with \(g_i=h_i\).

Let \(R_i=h_i-h_{i-1}\), \(R'_i=g_{i+1}-g_i\), again in cyclic
order. We have
\[
 R_i=z_i+a_i,\qquad R'_i=a_i+z_{i+1},\qquad
 R'_i=R_{r-1-i}
\]
for r runs. The last identity uses the reversal of J to C, with
no cut through the list since the root starts the unit word.
The word of \((R,b)\) is small. A grammar for a word of marks gives
the distances between marks with the letters at their ends. Store
each rule's lengths up to the first mark and after the last mark,
and its list of completed distances. Each join produces at most
one new distance. Close the cyclic seam separately.

## Synchronizing the lengths

Assume only a small grammar for **one** of z or a. Then
\((R,z,a)\) has a small joint grammar.

Indeed with z available use the three separately small words in
\[
                  R'_i-R_i=z_{i+1}-z_i .
\]
The entire right side is one small word by a one-letter lookahead.
The [addition theorem](additive-history.md) gives a joint grammar.
Recover z from its differences starting with \(z_0\). This scan
has only polynomially many states because the number of distinct
z values is bounded by the size of the original z grammar. Use
one version of each rule per attainable input state. Then
\(a_i=R_i-z_i\). With a available use instead
\(R_i-R'_{i-1}=a_i-a_{i-1}\) and the same argument. These scans
are claims on the true words only.

We will use the following consequence of addition. If all three
pair projections of \((X,Y,Z)\) are small, their triple is small.
Encode each letter of X,Y,Z on disjoint digit blocks with
polynomial bit sizes. Apply addition to the three words
\((X+Y),(Z-Y),(X+Z)\). The resulting joint word decodes all
three letters.

Now \((R,z,a)\) gives the unit word \((J,C)\). Between successive
J marks write \(z_i+a_i\) units with C set on the \(z_i\)-th and
J set on the final unit. Expand repeated unmarked symbols by binary
doubling and rotate back to the original start. The lengths have
\(O(n)\) bits since \(p<4^n\). The three pairs \((E,J),(E,C),(J,C)\)
therefore give a small joint word \((E,J,C)\).

## The one exceptional bit

At the last tick of each run let Q indicate that the preceding tick
had \(SU=1\). This is available at each positive B from the masks,
so \((R,Q)\) and the unit word \((E,J,Q)\), using zero at unmarked
units, are small. Put \(\tau\) equal to the OR of the last two bits
of v, using all available bits and zero for the empty word. Then
\[
                             Q=\tau+\nu .
\]

For \(a=0\) this says \(Q=[b>1]\). For \(a>0\) a final one of v
already forces Q. For a final zero, the next right support is one
exactly when the center sends a positive amount at this tick, or
equivalently when its pile exceeds one. If \(a\ge2\) the preceding
inverse update at this site was \(x'=1+xU\), so that test reads
the penultimate bit of v. Only the single zero case remains,
where the next right support is one precisely for \(b>1\).

We can read \(\tau\) by a bounded scan of \((E,J,C)\). On each
interval after C through the next J the E bits are exactly v,
taking the empty interval when C and J coincide. The same scan
can compute \((R,z,a,\tau)\) jointly using per-rule lengths up
to and after marks as in the distance calculation. In detail the
last C in the interval gives the split into z and a. At each join
retain the distance to that C if present and the last two E bits
since it. Without a C retain just the length and last two E bits.
The first and last unfinished fragments and the cyclic seam use
these same summaries.

Take \(d_i=z_i\) or \(a_i\) according to the given stream. Use
the addition theorem once more on
\[
 (Q_i+M R_i)=(\nu_i+M^2d_i)+(\tau_i+M R_i-M^2d_i),
                 \qquad M=4^n+2 .
\]
Each of these three words is separately small. This yields
\((R,z,a,Q)\) jointly. Thus we get \((J,Q,C)\) by the same
unit expansion, now attaching Q to the final unit. Combine its
pair projections with \((E,J,Q)\) and \((E,C)\), viewing
\((J,Q)\) as one letter. The result is a small grammar for
\((E,J,Q,C)\).

## Reading the counter inputs

First omit only 111 ticks. Recover S from its initial zero.
At each retained unit start emit a tick with this S and
\(U=E\) if positive. Its next S is \(S\lor C\).
If J is set, follow it by one 110 discharge with preceding
gap bit Q and set S to zero. This represents precisely the
final tick of the positive B part, since the omitted ticks
are the other \(B-1\) ticks of that part.

For a zero S the right support persists up to and including
the next tick. To fill such U bits backwards use the next
emitted right bit OR its attached Q, taking zero at the end.
Indeed a hidden 111 before that emitted tick gives Q equal
to one. Conversely after a zero S, Q cannot be set on an
immediately following 110 without such hidden ticks. The same
lookahead gives the transfer bit on each discharge. The new
right support there is positive precisely when a positive
amount was sent. The head needs no run list since it stays
occupied, its right bit is SU and 111 never occurs there.

These data give the four [edge words](idle-history.md#hiding-every-11-pair).
Delete 011 from the retained word to get each edge event with
its transfer bit. Count the preceding 011 gains at discharges
to get the gain list with L. For the other two lists scan the
original masks. Each positive run of SU ends just before a
discharge. Record its length with LS at that discharge. On
each \(LS=1,SU=0\) record the preceding SU length including
zero. All counters are bounded by n. The [checks](rank-gap-odd-check.py)
compare the identities and the reconstruction with literal
packed sweeps at every receiving site through width 25.

## Contracting the gains

We prove the third choice \((\ell,\nu)\). If v has a one then
it cannot contain two consecutive zeros. At a zero the next
center pile is one. If the right bit is again zero, this
singleton with two empty neighbors persists until the left
neighbor appears. Also a zero immediately following a one
starts with a pile of at least two, so the next right bit
must be one. This proves the bound on \(\ell\), and gives
the useful identity
\[
                    Q=[v\text{ contains a one}]+\nu.
\]

In the unit word contract the interval from the first through
the last gain of each run with any gains into one token. Store
the full string of E on that interval as its name. This changes
a into \(\ell\) and leaves z unchanged. No C lies in a
contracted interval. A J in one must be at its final unit
and is kept on the token, carrying its Q.

The two grammars \((E,J,Q)\) and \((E,C)\) can do this
**independently**, including assigning the same names.
Between successive J marks, excluding the first and including
the second, the E word is \(0^{z_i}v_i\). Between successive
C marks with the same convention it is \(v_i0^{z_{i+1}}\).
Thus they specify the same contraction intervals.

To see that only polynomially many names are needed, split
each grammar at its marks. A rule has two unfinished fragments
and a list of complete blocks. At a join at most one new
complete block forms, and the cyclic seam adds at most one.
Each distinct block therefore has a polynomial-size grammar,
as does its slice between the two extreme ones. The total
number of such slices is polynomial. Use identical names
for equal slices in the two lists. The zeros outside each
slice can be expanded by binary doubling. The root unit has
E zero and remains available to align the starts. All these
operations are needed only to prove the grammar bound.

On the contracted clock the two distances are now
\(R_i^\circ=z_i+\ell_i\) and
\({R'}_i^\circ=\ell_i+z_{i+1}\). Both are small words
by their respective contracted grammars. Apply the difference
argument to \(\ell\) to obtain the joint word
\((R^\circ,z,\ell)\). The first contracted grammar also gives
\((R^\circ,\nu)\) by the displayed identity for Q. Pair these
with the assumed \((\ell,\nu)\) to obtain
\((R^\circ,\ell,\nu)\). Expand to \((J,\nu,C)\), carrying
the bit on J. With the two contracted grammars we have all
three pairs of the token name, the marked J, and C.
Their joint grammar therefore remains small. Here a zero
outside contracted intervals has its own name.

Expand every token, retaining its marks at the last unit.
The indicator of any gain since the preceding J through the
current J supplies the summand needed to recover Q.
This restores precisely the joint word \((E,J,Q,C)\)
used by the edge counter argument.

## When the support word is already available

Given S separately, the joint run word \((z,m)\) with
\(m=a+b\) is small by counting maximal stretches at grammar
joins. The length synchronization gives \((z,a)\). Since
\(m=a+b\), addition gives \((m,a)\) using the separate b
word from the masks. The three pairs give \((z,m,a)\), hence
\((R,z,b)\). Expand to \((B,C)\) and combine with \((E,B)\)
and \((E,C)\) as above. Now the [full
decoder](rank-gap-signal.md#two-marks-on-a-palindrome) restores
W, including all 111 ticks. Conversely W supplies S and
the two masks by letter projections. It supplies both marked
length words as well by counting stretches. The
[two-mask theorem](rank-local-pairs.md) supplies S separately
even at odd widths.
