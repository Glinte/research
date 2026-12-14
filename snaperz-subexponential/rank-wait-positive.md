# Positive wait lengths alone suffice alongside the collision masks

For each nonhead site of the inverse packed lap take two
separate words.

* M is the incoming collision mask A. Mark the first hit
  in each run with \(P=[a>0]\) and Q. Here a counts the
  occupied ticks before the first hit. Q means that the
  episode is visible and lasts more than one tick, as in
  the [prediction theorem](rank-flux-erasure.md).
* Write **only the positive wait lengths in visible
  episodes**, one integer per such episode. There are no
  zeros and no additional marks on these lengths.

Use M and U+ for the respective maxima over sites and k
of the number of different nonwrapping k-words divided
by k, with minimum one. Denote the latter by \(U_+\)
in formulas.

**Theorem.** The prediction score F and \(\max(M,U_+)\)
are polynomially bounded in each other and n. In particular
at even widths only **plain collision masks and positive
wait lengths** are needed for prediction. At either parity
the [window counter](rank-product-windows.md) works from n
alone in deterministic
\[
             \operatorname{poly}(n,M,U_+,L,R_L)
\]
bit operations. The growth rates remain open.

The earlier [optional bit](rank-wait-subsequence.md#only-one-optional-zero-per-positive-wait)
can always be omitted. Even one Q event whose location is
uncertain per positive wait can change the numbering of
all later events. We resolve this by reading a prefix code
on the outgoing edge. The code used at a given step depends
on information that the two inputs already share.

## What we know on each record

Delete every episode with \(P=1,Q=0\) temporarily,
including all its ticks in empty time. Every remaining
positive wait is visible and has Q one. Every remaining
episode without Q is one tick long. Take gaps cyclically.
On the reduced list let e be the preceding empty length
and write
\[
          R_i=e_i+a_i,\qquad R'_i=e_i+a_{i-1}.
\]
Cut immediately after every positive wait, rotating at
one of the cuts. A record has length r, consists of
\(r-1\) ordinary episodes and a final episode with
positive wait w. At a site without any positive wait on
this list, the [split criterion](rank-flux-erasure-split.md#two-inputs)
already applies with a identically zero.

Call a grammar small if its size is polynomial in
\(n,M,U_+\). We claim the following two words are small
on the record list.
\[
                            (H,s),\qquad (H,w).
\]
Here H gives the ordered list of **all R values** in
the record and all Q bits except possibly the first.
If \(r>1\), s is the first Q bit. Set s zero for \(r=1\),
when the only Q is known to be one. Forward M gives
\((H,s)\) by scanning the reduced runs.

For the other word, the [record sum argument](rank-wait-subsequence.md#recover-the-omitted-zeros)
already gives the entire reduced a list from M and the
positive waits. Use [addition](additive-history.md) on
\[
                         R_i-R'_i=a_i-a_{i-1}.
\]
Keep P and the known Q bits on both gap readings as
identical extra coordinates. In detail the known bits
are one for positive waits, a blank on the first ordinary
episode after a positive wait, and Q at all other ordinary
episodes. Reflection supplies \(R'\), P and the reflected
length bit W. At two consecutive ordinary episodes the
first W is the second Q by persistence of right support,
including through deleted silent waits. This gives
exactly the same known bits. The right side needs only
the a list and zero extra coordinates. Integrate the
differences from one true a using its small set of values.
We now have R, the known bits and a jointly. Naming
complete records at their grammar joins gives \((H,w)\).
No hidden bits of any neighboring site were needed.

## A third word without record boundaries

On the outgoing collision mask C, use P at the next
site to [group runs](rank-flux-erasure.md#keep-the-visible-episodes-first).
This supplies a small word on Q episodes. Its letter is
\(Z+1\), where Z counts the intervening ticks from the
previous Q end up to the current Q birth, excluding
both endpoints. The exterior has no Q episodes. Rotate
this word to the same cut, itself a Q end.

For a fixed H, the following map encodes \((s,w)\) as
a nonempty list of integers.

1. Write \(R_i+1\) for each episode of the record and
   subtract w at the final position.
2. Sum consecutive entries up to and including each
   Q position, starting a fresh sum after each one.
   Resolve the first position with s if it is ordinary.

The emitted sums are exactly the consecutive \(Z+1\)
letters of this record. Indeed the entries in step 1
are \(e_i+1\). Every intervening non-Q episode has one
tick. Only the last position of the record can have a
positive wait, and it always ends a sum.

**The code is prefix-free for fixed H.** If the first
position is ordinary, the first sum equals \(R_1+1\)
when s is one and is strictly larger otherwise. Every
entry in step 1 is positive, including the last. Thus
the first letter settles s. This determines the number
of output letters, and their sum subtracted from
\(\sum_i(R_i+1)\) gives w. If H has b known Q ones,
then \(b\ge1\) and the code length is b or \(b+1\).

The [prefix code theorem](rank-prefix-code.md) now applies
with length ratio at most two. It gives a small grammar
for \((H,s,w)\), hence for \((s,w)\). The
[optional bit theorem](rank-wait-subsequence.md#only-one-optional-zero-per-positive-wait)
gives the claimed bound on F. Conversely F supplies the
positive waits by filtering the recovered episode list,
and M by projection. The even-width conclusion uses
[run parity](rank-single-even.md#what-c-alone-gives).

All cuts and grammars in this proof are for bounding
sizes on the true lap. The exact counter needs neither
the positive waits nor a precomputed codebook.

## Checks

The [literal decoder](rank_wait_positive.py) constructs
the unmarked gap list on the right, rotating after the
last positive record using the physical drop time.
It decodes sequentially from H alone with that stream.
It checks both the waits and all Q positions against
the inverse lap obtained by reversing scalar forward
sweeps. Widths 2 through 36 pass. At width 35 the sites
with positive retained waits use 474,698 gap letters for
291,571 records. The longest encoded record uses 4,338
letters. The other sites require no decoding.

The [tests](test_rank_wait_positive.py) also enumerate
abstract records through five episodes, with R in
\(\{1,2,5\}\), all interior Q choices and all allowed
positive final waits. They check that no encoding is
a prefix of another at fixed H and that decoding stops
at the exact end of the record.

    python3 rank_wait_positive.py
    uv run --frozen pytest -q test_rank_wait_positive.py

See the [score measurements](local-history-measure.md#separating-the-wait-list).
The [sender test](rank-wait-sender.md) and
[gap code test](rank-wait-context.md) give two further
sufficient conditions on pairs of adjacent marked masks.
