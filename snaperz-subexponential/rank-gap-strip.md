# Arbitrary binary gap checks on eleven columns

The [multiple-discharge flag](rank-multiple.md) suffices for
the predictions and the last-discharge check of the
[visible counter](rank-visible.md). Its remaining gap test
can express **arbitrary disjointness of two compressed binary
words** even with the two sides coming from reflected strips.

Use the inverse equations and the alternating sectors at even
width. Take sites \(-6,\ldots,4\) relative to a center. The
construction takes two palindromes X and Y of the same length.
At the center the visible gap pairs, starting after the
first visible drop, are
\[
                (X_i,Y_i),\ (0,0)
                  \qquad\text{for each letter i.}
\]
The first coordinate H detects a silent singleton before the
next visible episode. The second T detects a positive transfer
on the drop. **Every visible episode here has multiple
discharges**, so the restriction to gaps between two such
episodes gives the same test, up to the ends.

* If X and Y have no common one, the strip satisfies every
  local update, the parity rules, packed rank reflection on
  all twelve cuts, support emission at both open ends, and
  discharge-list reflection at all eleven sites.
  There are legal strips with **bounded** \(E_I,E_v\) and
  bounded individual prediction ratios for which both
  [gap scanner](rank-disjoint.md) scales grow exponentially
  in the size of the separate grammars.
* Even on arbitrary inputs one can supply the four predictions
  at every site and all flagged masks from the separate
  grammars, with polynomial cost. The two sides pass the
  other local comparisons of the visible verifier. The
  gap test on such proposals is coNP-complete.

These are open boundaries. The leftmost column has the
[same obstruction to a predecessor](rank-positive-strip.md#why-the-open-boundary-matters)
as the earlier moving-singleton construction. No assertion
about hardness of the packed period follows.

## Three legal pieces

Use 256 ticks per letter pair \((x,y)\). First take \(xy=0\).
At site zero write S for the support, L and U for its left
and right neighbors' supports. Use two long episodes of S,
on \([33,92)\) and \([197,256)\). Each starts with pile
\(h=2\), has \(a=57\) initial ticks with L absent and
\(b=2\) final ticks with L present. If \(x=1\), insert two
ordinary silent singletons at ticks 125 and 163 with
\(a=0,\ b=h=1\).

On the initial a ticks of the first long episode put \(U=v_y\).
Use its reversal on the second. On the final b ticks of
every episode take \(U=1^{b-1}0\).

* \(v_0\) starts and ends with zero, with single zeros between
  runs of ones of lengths \(3,1,7,1,3,1,11,1,3,1,7,1,3\).
* For \(v_1\) concatenate \(0111010\,1^s\,01\) for
  \(s=5,7,7,5\) in order, then delete the last three bits.

On each empty stretch U equals its value at the next birth.
L equals one at the two ends of the stretch and zero inside.
The pile evolves on occupied ticks by \(p'=1-L+pU\).
The incoming surplus \(D_0\) equals two on empty ticks,
falls by h at birth and increases by one at every left hit.
The outgoing surplus is \(D_1=D_0+p-1\).

The first long episode ends its initial part with a reset
to one when \(y=0\). For \(y=1\) it ends with four gains
after a reset, so the drop sends four. The second always
ends its initial part with a reset. Thus the middle gap
has T equal to y and the gap between pieces has T zero.
Both long episodes discharge more than once. The only
ordinary predecessors of long episodes occur for \(x=1\),
when U at the next birth is zero. All visible A marks
at the center are therefore zero.

Use the [predecessor and successor rules](rank-positive-strip.md#the-surrounding-columns)
of the 256-tick construction for six steps to the left
and four to the right, with one change. When a successor
episode has \(a=105\), use the first a bits of
\((010111)^\infty\) for its initial right support. On
every other episode retain the rule \((011101)^\infty\).

The [checker](rank-gap-strip.py) verifies all nine ordered
joins, including the cyclic joins of identical pieces.
The local column, parity and cut tests are those of the
[original checker](rank-positive-strip.py). Every cut
attains zero and all surpluses lie in \([0,11]\).
The reflection clock is unchanged. For tick t of one
piece, cut r and \(1\le d\le11\), the equivalence is
\[
   D_r(t)\ge d
      \quad\Longleftrightarrow\quad
   D_r^{\rm mirror}(256+30-t+r+d)\ge d .
\]
The mirror has the same type and all choices of its
successor are tested. With even central index J,
\(n-J=32\) and time zero 31 ticks into the first piece,
this is [packed rank reflection](support-mirror.md#what-one-edge-sees).
The support emissions also agree. For discharge-list
reflection the common prefix lengths, in site order, are
\[
                     2,2,2,2,2,2,0,0,11,12,12 .
\]
Reversing the list and swapping the two empty lengths
and the run length with the amount sent rotates this
prefix to the end of each piece. The lists concatenate
on all joins. Thus the checks apply to arbitrary
palindromes of legal pieces.

## Splicing the predictions

For arbitrary \((x,y)\) take the columns strictly left
of zero from \((x,0)\), and those strictly right of zero
from \((0,y)\). Keep the left surplus \(D_0\) and the
right surplus \(D_1\) respectively. The central pile is
implicitly \(1+D_1-D_0\). On the middle gap \(D_1=1\)
always, and only the two possible silent singletons
change \(D_0\). Thus the support of zero is the one
from the left. For \(xy=0\) this gives exactly the
legal construction, with that support used for the left
neighbor of site one.

Supply the [four predictions](rank-visible.md#four-predictions)
at zero from these two sources.

| From \((x,0)\) | From \((0,y)\) |
|---|---|
| Tick tape of support, next support, left hit and large birth | Visible transfers with first and last flags |
| List of birth amounts | |
| At each drop the initial absence, birth amount and visibility | |

Both sources give the same visible intervals and the
same \(a,b,h\) there. Dropping the hidden episodes therefore
leaves the right data in exactly the right order. The
births agree with incoming transfers, and visible transfers
agree with the next site's births. The last-discharge
equation holds as on \((0,y)\). Site one's proposed tick
tape uses the hit bit from the right source. At a silent
singleton in a legal join that site is empty, so this bit
is correct even when the central support differs from
the right source. All other sites inherit their own
predictions from one side. The same separation holds for
the individual I-flagged masks, since the center flags
just the two long episodes. These data are fixed piece
substitutions or bounded scans over one control word each.

For \((1,1)\) the true central support and right support
overlap at ticks 125 and 163, although the proposed hit
at site one is zero there. At each such tick the central
unit pile should stay one and the next site's proposed
new pile is one too high. These are precisely the failed
updates. Both sides still have the separate reflected
cut surpluses. In the predicted lists the only failed
central comparison is \(HT=0\).

The checker runs both versions of the gap test and the
other local comparisons on all sixteen ordered proposal
joins using the [visible verifier](rank_visible.py).
This checks the central comparisons in isolation, using
the known neighboring tapes and transfers. A whole
packed-root proposal would require the missing columns.

Use the [palindromic 3-CNF encoding](rank-product-barrier.md#a-periodic-probe-of-all-assignments)
for X and Y. It gives polynomial-size binary concatenation
grammars, with Y a periodic pulse train and a common one
exactly when the formula has a satisfying assignment.
Inserting the fixed zero pairs costs constant work per
grammar rule. A common index certifies failure in polynomial
time by descending the input grammars. This proves
coNP-completeness for the gap test on these proposals.

## Legal inputs with exponentially large scanner scale

Take \(L=2^k\), \(R=2L\), \(p=L^4+1\) and \(q=p+2\).
In block i, for \(0\le i<pq\), take the following sequence
of piece types.
\[
        \left((1,0)^R(0,1)^R\right)^R
        \quad ([p\mid i],0)\quad (0,[q\mid i]).
\]
There are \(B=2R^2+2\) pieces per block. Append the reversal
of this whole sequence of pieces. This makes palindromes,
and no piece has two ones. The full gap word has length
\(N=4Bpq\), since each piece contributes its variable pair
and then a zero pair. The two versions tested in the
verifier add one leading zero pair or remove the last zero
pair, respectively.

**Separate sizes.** Each control has an expression with
a constant number of concatenations and powers. In the first
half one block with a final marker is followed by \(p-1\)
ordinary blocks, or \(q-1\) for the other control, before
repeating. The same holds in reverse order. Thus each
expression gives an \(O(k)\)-rule binary grammar by
doubling and has bounded factor ratio. Indeed a length-s
factor descending to a concatenation seam has at most s
possible offsets there. At a power it either crosses a
seam of copies longer than s, again giving at most s
possibilities, or depends just on phase in a copy of
length at most s.

Each individual flagged mask, visible-marked mask, cut
surplus and prediction tape has these bounds too. The
center uses the separate substitutions above. Elsewhere
the whole column needed for each tape depends on one
control, with just the left hit needed in place of the
left support at site one. Every piece has a drop on each
column, so episode observations use bounded context.
A fixed finite scan preserves a constant bound on the
number of concatenations and powers. On a power the
entering states of consecutive copies cycle after a
bounded prefix, giving a bounded prefix, repeated block
and bounded suffix of outputs. Cyclic cuts and any
one-step lookahead also cost a bounded number of operations.

**Many difficult factors.** Take the first dyadic length
\(s\ge 2Bq\). In the first half, start at the beginning
of any block through \(pq-2q\) inclusive. The s-word fits
since \(s<4Bq\). Its first q blocks determine the starting
residues modulo p and q from the final two markers. As
p and q are coprime, the words are distinct.

Every such word fails the [arithmetic test](rank-disjoint.md#a-check-on-one-interval)
at scale L. For any proposed modulus \(d\le L\), take the
residue containing the first variable pair. Within this
residue the variable positions occur every
\(d/\gcd(d,2)\) pieces. Each constant run of R pieces in
the repeated part of a block therefore contributes at
least two ones to its active input. For that input the
constant spacing within each run is interrupted by a
longer gap across the other input's run. Each list has
more than L ones and more than L runs of consecutive
differences. This argument works with either end convention.
Thus the number of difficult s-words satisfies
\[
            f_L(s)/s\ \ge\ (pq-2q+1)/s
                     \ >\ (p-2)/(4B)=\Omega(L^2).
\]
This proves the exponential growth of the joint factor
ratio and of the least sufficient scale.

Even the [implemented scanner](rank_disjoint.py) must
exhaust its split budget on these words for all sufficiently
large k at every scale up to L. Indeed the first occurrence
of any such difficult word must cross an end of a completed
leaf in a successful scan. An easy leaf cannot contain it
by heredity, and a copied leaf would give an earlier
occurrence. Each end accounts for fewer than s starts.
But the per-level budget, including the possible split
at the padded end, permits only \(O(L\log N)=O(kL)\)
leaves. The checker also runs both variants on the
compressed examples for \(k=2,3\), where both already
exhaust the budget. This lower bound concerns this
specific scanner on open-strip words.

## What survives on packed laps

Take two consecutive visible episodes at site j, both
with multiple discharges. Write Z for the number of
intervening ticks, including any silent singletons.

* **H requires \(Z\ge7\).** At least three empty ticks
  precede the first silent singleton. Otherwise, by parity,
  the gap is one and its birth amount exceeds one by the
  [unit-gap rule](rank-visible.md#deleting-marks-using-only-a),
  since the preceding b is even. The rule only uses the
  previous collision, the empty tick and the ordinary
  birth. By reflection at least
  three empty ticks also follow the last silent singleton.
  The second episode's h is even and becomes b there.
* **T requires \(a\ge3\) on both episodes.** In an episode
  with s discharges, let \(\gamma_i\) count the preceding
  run of right collisions and \(q_s\) the last transfer.
  The [amount equations](rank-visible.md#amounts) imply
  \[
                    a=\sum_{i<s}(1+\gamma_i)+q_s .
  \]
  For \(a=1\) this forces \(\gamma_1=q_s=0\). The episode
  starts with U absent and sends nothing at its end, so
  neither adjoining gap has T. Selection forces a odd.
* When T is one, site \(j+1\) starts a selected episode
  on the tick after the first drop. Its \((a,b,h)\) are
  \((Z,\gamma_1^{\rm next},q_s^{\rm prev})\). Indeed no
  hidden visit intervenes. The new episode has no left
  hit until the next visible birth, then hits until just
  before that episode's first discharge.

Even when these tests leave a choice, fixed lengths and
discharge counts on **both** sides of a gap need not resolve
it. At width 42 and site 25 the checker finds the following
two gaps in inverse time.

| First drop | Mass at sites 0 through 24 one tick later | Z | H | T |
|---:|---:|---:|---:|---:|
| 147355 | 34 | 9 | 1 | 0 |
| 145335 | 34 | 9 | 0 | 1 |

Both flanking episodes have exactly two discharges. Their
\((a,b,h)\) are \((3,4,2)\) before the gap and \((3,2,4)\)
after it in both examples. In the second example the
right episode has \((9,2,2)\). The
[record exchange](rank-visible-splice.md#the-exact-exchange)
using the first left side and second right side fails
only the gap test. The opposite exchange passes. The
checker verifies both exchanges and their reflections
on the full rows.

    python3 rank-gap-strip.py
