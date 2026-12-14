# One numerical wait list on the longer visible episodes

At every width the [prediction score F](rank-flux-erasure.md)
can be replaced by two scores. Use the inverse packed lap
and the following separate words at each nonhead site.

* **M** is the incoming collision mask A. Mark the first
  hit of each run with \(P=[a>0]\) and Q. Here a counts
  the occupied ticks before that first hit. Q means the
  episode is visible and lasts more than one tick.
* **V** lists a **only on Q episodes**, including its zeros.
  Each length is one letter. This V denotes a score in this
  note, not the visibility bit.

As usual each score maximizes the number of distinct
nonwrapping length-k factors divided by k over sites
and positive k, with minimum one.

**Theorem.** F and \(\max(M,V)\) are polynomially bounded
in each other and n. In particular at even widths it
suffices for prediction to bound the plain collision masks
and the numerical waits on nonsingleton episodes, separately.
The even-width simplification follows from
[parity](rank-single-even.md#what-c-alone-gives).

The [window counter](rank-product-windows.md#the-bound) therefore
uses \(\operatorname{poly}(n,M,V,L,R_L)\) bit operations
from n alone. This is a sufficient condition for counting.
The separate verification cost and the growth of the two
scores remain open.

## Recover the omitted zeros

By the [split theorem](rank-flux-erasure-split.md#two-inputs)
it suffices to obtain a small grammar for **J**, the joint
list \((a,Q)\) after deleting the silent waits
\(P=1,\ Q=0\). Call this the reduced list. After deletion
every positive a has Q one. The converse follows by
projection and filtering, since F gives both M and J.
Small here means polynomial in \(n,M,V\). We use the
[grammar bounds](local-history.md#4-bounding-the-number-of-phrases)
and [list operations](rank-multiple.md#three-readings).

Use cyclic gaps on the reduced list, absorbing each deleted
episode into empty time. Write \(e_i\) for the resulting
empty gap and \(R_i=e_i+a_i\) for the gap of A zeros.
Forward M gives \((R_i,P_i,Q_i)\), including the correction
for each deleted hit. The [reflected reading](rank-flux-erasure-split.md#obtain-the-two-inputs-to-the-claim)
gives \(R'_i=e_i+a_{i-1}\) together with the same P marks
after shifting the gaps one place. Indeed deletion is
reflection invariant, as Q and its reflection agree
whenever P is one.

Cut just after each **positive** a. If there are none,
J already follows from M. Otherwise each resulting record
ends at a positive wait \(w_j\) and has length \(r_j\)
in reduced episodes. On this record take the sums
\(D_j=\sum R_i\) and \(D'_j=\sum R'_i\). We have
\[
           D_j-D'_j=w_j-w_{j-1}.
\]
The two M readings give \((D,r)\) and \((D',r)\)
separately. Filtering V to positive letters gives w,
hence its cyclic differences. Apply the
[addition theorem](additive-history.md) with a second
coordinate r on both sums and zero on the differences.
This gives r together with the differences. Integrate
from one true w. Only the distinct letters of V are
needed as states, so the resulting \((r,w)\) grammar
is small.

Expand each pair to \(r-1\) zeros followed by w, by binary
doubling. This proves a bound on **U**, the unmarked a
list on all reduced episodes. It uses no information about
which of the inserted zeros have Q one. The cyclic seam
costs one rotation here and at each later grouping.
All lengths take \(O(n)\) bits.

## Recover the Q positions

On the reduced list, applying addition to
\[
                  R_i-R'_i=a_i-a_{i-1}
\]
and integrating as above gives the pair \((R,a)\) using U.
We need the corresponding pair on the Q list. For each
Q let
\[
             G=\sum_i(R_i+1)-1 ,
\]
where the sum starts just after the previous Q and includes
the current Q. All intervening episodes have a zero wait
and a single hit. Thus \(G=Z+a\), where Z is the time
strictly between the previous Q end and the current Q
birth, including all deleted time.

Forward M gives G. The [group rule](rank-flux-erasure.md#keep-the-visible-episodes-first)
on the outgoing mask gives Z using the P marks supplied
by M at the next site. At the exterior there are no Q
episodes. V supplies a on exactly this list. Addition now
gives \((G,a)\) on the Q list.

Cut both lists after positive waits as before. They have
exactly the same cuts. For each record let B name its
ordered R list, and K name its ordered G list. We have
three small readings on the positive waits.

| Reading | Source |
|---|---|
| \((B,K)\) | Forward M, which knows both cuts and Q |
| \((B,w)\) | Reduced \((R,a)\) |
| \((K,w)\) | Selected \((G,a)\) |

A grammar join completes at most one new record between
cuts. Thus we can give identical lists the same name,
using polynomially many names even for long records.
The [three-pair lemma](rank-gap-odd.md#synchronizing-the-lengths)
gives \((B,K,w)\) jointly.

The entries of K plus one are sums of consecutive entries
of B plus one. The latter are strictly positive. Each
partial sum on K therefore singles out exactly one endpoint
on B. These endpoints are all the Q positions. At width
25, site 22, reduced episodes 101 through 104 (zero-based)
have \(B=(3,1,1,2)\) and \(K=(5,4)\). The partial sums
on B are \(4,6,8,11\), and those on K are \(6,11\).
The second and fourth entries have Q one.

For each triple take a slice of the reduced Q grammar
from forward M at any occurrence of its B and K. Put a
zero wait at every position except the last, where we put
w. Only one edit to this slice is needed. Expanding the
triples this way gives J and proves the theorem. Neither
the number of sites nor the length of a record is a
recursion depth in this argument.

## Only one optional zero per positive wait

There is an equivalent criterion on a still shorter list.
Cut the reduced list into the same records ending at
positive waits. Let \(s_j\) be one if the record begins
with a zero wait having Q one, and zero otherwise. In
particular a record consisting of a positive wait alone
has s zero. Replace V by the score of the list
\((s_j,w_j)\), **one letter per positive retained wait**.
Equivalently write one zero just before w if s is one.
These encodings interconvert by a scan with one letter
of context. This list is obtained from V by deleting
all other zeros.

**Proof.** From F we have J and can scan it for these
letters. In the other direction, the proof recovering U
used only the positive w list. In its addition on record
sums retain more than the length r. Retain the complete
Q pattern of each record **except for the first bit**
as a shared name. Forward M gives it directly. Reflected
M gives the W bits on the reduced list. For two consecutive
ordinary episodes the second Q equals the first W.
Indeed both are the right support between these episodes,
using persistence through deleted silent waits. The final
positive episode always has Q one. This proves that the
shared name is available from both readings.

Write H for r together with this name. The addition on
record sums and integration give \((H,w)\). Forward M
gives \((H,s)\), and the new list gives \((s,w)\).
The three-pair lemma gives the triple. It determines J
on the record, since its first Q is s unless the record
is a singleton, in which case Q is one. Expand by slices
as before. This argument also shows that the unmarked
positive wait list and U are equivalent given M.
The [positive wait theorem](rank-wait-positive.md)
now removes s by decoding a prefix code on the next
edge.

## Checks

The [literal reconstruction](rank-wait-subsequence.py)
reads ordinary forward sweeps in reverse order. It
derives the gaps from first hits, integrates changes
on positive waits and checks the recovered J against
all occupied intervals. It passes widths 2 through 36.
At width 35 the 812,061 reduced episodes include 517,268
selected episodes and 291,571 positive waits. Of the
positive waits, 18,013 have s one. Thus the last test
uses 309,584 numerical entries if the bits are encoded
as zeros. The longest record covers 8,924 reduced episodes.
Five sites have no positive retained waits. The checker
also verifies the reflected interior Q bits and the
expansion from the optional zeros.

    python3 rank-wait-subsequence.py

The [score measurements](local-history-measure.md#separating-the-wait-list)
use a separate C++ implementation.
