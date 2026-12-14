# One disjointness test per site on the list of selected drops

At even widths the [positive counter](rank-positive.md) uses
two separate markings of individual collision masks. We can
omit the incoming marking. The price is a single binary
disjointness test per site. Its letters occur only at the
ends of selected episodes. The two words in the test can
be chosen palindromic apart from their final letters.

## What to measure

Read inverse time from the packed root through the tick
before its return. Write \(S_j=[x_j>0]\) and
\(M_j=S_{j-1}S_j\), with exterior zeros. At a receiving
site \(1\le j<n\) use
\[
      S=S_j,\quad U=S_{j+1},\quad A=M_j,\quad C=M_{j+1}.
\]
An episode is a positive run of S. It is **selected** if its
left neighbor is absent at birth, and ordinary otherwise.
Its first A hit occurs at offset a from birth. A discharge
is a tick with S positive and U zero. The last discharge
is the drop, the final tick of the episode.

On C mark the first A hit of a selected episode **only if
it has one discharge**. At the head take C unmarked. Write
\(E_s\) for the largest factor ratio of these individual
words. As usual the ratio is the maximum of one and the
number of different length-k substrings divided by k over
positive k, without wrapping. Erasing marks gives all the
plain masks.

After each selected drop consider the gap up to the next
selected episode, exclusively. End the last gap at the end
of the lap. For each gap put

* \(F=1\) if its first ordinary episode exists and lasts
  exactly one tick,
* \(B=1\) if it contains at least one ordinary episode and
  **all** of them last one tick and start with pile one,
* \(r=1\) if the drop sends a positive amount and the very
  next episode exists and is selected.

In all other cases use zero for the respective bit. Both
\((B,r)\) and \((F,r)\) forbid simultaneous ones. The
[counter](rank_singletons.py) can use either pair at each
site, trying the second if the first exhausts its budget.

**Theorem.** From n alone at even widths the first return,
midpoint bit and pulse count take deterministic
\(\operatorname{poly}(n,E_s,L)\) bit work. Here L is the
least positive scale satisfying the following condition at
every site for at least one of the two pairs. For every
power of two k the number of different **difficult** joint
k-words is at most \(Lk\).

Use the [arithmetic test](rank-disjoint.md#a-check-on-one-interval)
at scale L. A word is easy if for some modulus up to L,
in each residue either one input has at most L ones or
both lists of ones have at most L constant runs of successive
differences. Otherwise it is difficult. Taking the full
joint factor ratio rounded up always suffices. The two
growth bounds are open.

This recovers the earlier sufficient condition. With the
sparse incoming marks on A, an even run of ones denotes a
selected episode and a unit run denotes a singleton. Read
F directly from the next run and r from its mark if selected.
Thus \((F,r)\) has a small grammar under the earlier bound
\(D_+\), including its final zero convention.

## Three predictions without the incoming marks

Let P indicate selected episodes, with the head always
selected. Write \(T=(1-U)U'\) for a positive transfer to
the right, where a prime takes the next tick. Predict

| Name | Clock | Letter |
|---|---|---|
| X | Every tick | \(S,S',A,P,(1-P)T\) |
| Y | Every tick | \(P,PA,C,PT\) |
| H | On \(S=0,S'=1\) | Birth amount, sender selected, first discharge of a selected sender episode |

The H convention is unchanged from the [positive counter](rank-positive.md#three-predictions).
No birth bit of U has to be attached to a selected A hit.

Call a grammar small if its size is polynomial in n and
\(E_s\). The [reconstruction from sole discharge marks](rank-positive.md#removing-every-c-mark-on-an-episode-with-multiple-discharges)
uses **plain A** and marked C to give small grammars for
\((S,A,P)\) and for C with the first A hit marked in
*every* selected episode. In particular it gives Y and H
separately. Indeed on a selected discharge the right birth
is visible on the next C tick if S continues. At the drop
it equals the C bit just before the first A hit. At the head
use \(U=C\) directly.

For X it remains to supply the ordinary transfers. These
are possible only on ordinary drops. At such a drop T equals
the right support at the **next** episode's birth, since U
stays constant across empty ticks. If that episode is ordinary
the bit is just its length exceeding one. This handles also
the case without any selected episodes. For the last ordinary
episode before a selected one, the following observation
suffices.

Use the [two additions](rank-positive.md#two-additions) on
cyclic gaps ending at selected episodes. Let w count the
inner ordinary episodes, let u be U at the final selected
birth and write \(\eta_t\) for the inner birth amounts.
The only extra bit needed is
\[
                v=u[w>0]=
                \begin{cases}
                  [\eta_w>1]&w>0,\\
                  0&w=0.
                \end{cases}
\]
The reverse A reading gives it by the right side. The
restored C reading gives u and also \(u[w=0]\). For the
latter take the preceding selected drop's transfer bit
and require no intervening visible ordinary episode.
If the bit is one and there is an ordinary episode, the
first must start with U one and be visible on C. Thus
subtracting gives v. Retain v on the reverse and C readings
in both additions as a shared high digit, omitting the
digit for \(u[w=0]\) everywhere. This gives v jointly
with the recovered inner lists. Each list can be expanded
from its own grammar, attaching v at the last ordinary
drop. The rotation back to the root gives X.

## Certifying a proposed prefix

The main issue is a **missing collision**. The two tapes
can claim that the right neighbor is empty when both sites
are occupied. The following checks rule this out with just
the short lists.

Use the [positive verifier](rank-positive.md#verifying-proposals)
with these changes. Require the ordinary part of C on Y to
equal \((1-P)SS'\) on X. On selected ticks use C as the
claimed right support. Compare the sum of the two parts
with the next site's incoming hit. Keep the tests for P,
PA and the selected drops \(P(1-S')=PA(1-C)\).
On X allow a right transfer only on an ordinary drop, and
on Y only at a selected discharge. Add the two transfer
indicators to obtain the next site's actual birth indicator
and perform the same H checks as before. Omit the comparisons
of full U and \(U'\) in the two parts. Keep the exterior
zero checks.

There are two local checks.

1. On Y, a selected transfer without a drop must have
   \(P=C=1\) on the next tick if present.
2. On X, if consecutive episodes are ordinary, the first
   must transfer at its drop exactly when the second
   continues past its birth. Use an initial transfer bit
   of zero for a first ordinary episode at the root.

On X read F and B on the list of selected drops, using
the ordinary transfer bit to detect a singleton with
birth amount greater than one. On Y start with the
transfer bit of the selected drop and clear it at any
ordinary C hit before the next selected episode. Call
the result \(\widehat r\). On a true lap it is r by the
argument for v. In particular a positive transfer with
no further episode is impossible since U would stay
positive through the return. In a prefix finish the last
gap provisionally using just the ticks present. Require
disjointness of B and \(\widehat r\), or of F and
\(\widehat r\).

### Why the gap test suffices

The checks already imply \(C\le SU\). Consider the first
tick with \(S=U=1,C=0\) at this site. It cannot be the
initial root. If S was positive at the preceding tick,
there are two cases.

* If U was positive too then C was one and must persist
  on the continuing U episode by the right site's check
  on incoming hits.
* If U was zero then the preceding tick transferred to
  the right. Since S continues, this was a selected
  transfer without a drop. The Y check forces C one.

Thus the conflict is at a birth of S. A selected birth
with C zero demands a positive transfer by the first
discharge rule, impossible since U is already one. An
ordinary birth with C zero is a singleton by \(S'=C\).

Before this singleton U was positive throughout the empty
stretch of S. Indeed it cannot turn on there by the transfer
checks or drop there since a drop of U requires C. Hence
there was a preceding drop that sent a positive amount.
That drop was selected by the local X check.

Now consider the entire gap of that selected drop, up to
the present horizon. If a first ordinary C hit occurs
later in the gap, it must be at the birth of an ordinary
episode. Otherwise an ordinary tick with C zero would
have continued. The preceding ordinary episode must then
have transferred by the X check. But U stays positive from
the selected transfer until the first C hit, making such
a transfer impossible. Thus no ordinary C hit occurs and
U stays positive throughout the gap. Every ordinary episode
is a singleton sending nothing. This gives
\(F=B=\widehat r=1\), excluded by either test.

Consequently \(C=SU\) everywhere. Whenever S is positive
the claimed U is therefore correct. At zero S the right
support stays fixed as above. The original amount and
gain checks now prove each step and the terminal piles
exactly as in the positive verifier. The head test still
excludes an earlier return.

## Why the shorter test reads the same backwards

Except for the last letter, the gaps are exactly the
intervals between consecutive selected episodes. Reflection
reverses this list. It sends each ordinary episode to an
ordinary episode, swapping its length and birth amount.
Thus B is invariant under reversal. For r first require
there to be no intervening episode. The final gain count
of the preceding selected episode is positive precisely
when its drop sends a positive amount. For a sole discharge
this uses \(a>0\). For multiple discharges the pile has
been reset to one and only the subsequent gains contribute.
Under [reflection of the gains](rank-single-even.md#the-reflected-gains)
this final count is the first gain count at the other end
of the reflected gap. Its positivity says that U is one at
that birth. With no intervening episode this is the transfer
bit of the preceding reflected drop. This proves reversal
invariance of r as well. The final letter is special because
the root cuts a cyclic gap.

## Cost and a necessary condition for large L

On every genuine prefix the two tests have the same letters
as on the full lap except possibly at the final selected
drop seen so far. The provisional letter can add at most
one new difficult word per length. Scale \(L+1\) therefore
suffices on all true prefixes. The [scanner](rank_disjoint.py)
can reject an offer on running out of budget but cannot
accept an incorrect alignment. Both attempts take polynomial
bit work in the current budget and grammar sizes, even on
incorrect offers.

Use [online discovery](idle-history.md#discovery) on X, Y
and H. The tick records force every H date. Short extensions
of at most n ticks can be checked literally from the verified
endpoint. For longer ones the full prefix verifier also
checks for an earlier return. After a search stopping without
exhausting a proposal or reaching the return, use up to n
literal steps to expose a missing or incorrect letter.
If all agree, double the budget. At scale \(L+1\) or
greater a true extension cannot be missed, so these doublings
cease. The [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
on each of the three true tapes, including the independent
lists of arrivals, gives the theorem.

In particular the two projections B and r have small
grammars separately, by the two finite scans of X and Y.
Thus the [two-word delay argument](rank-disjoint-offset.md#removing-offsets-that-contribute-few-new-words)
applies on the **selected gap index**. If \(E_s\) is
subexponential and the required scale exponential along
a subsequence, there must be a site where both tests
require exponential scale. For each of them, at any fixed
subexponential arithmetic budget, one stretch admits
exponentially many different shifts of r. Each alignment
is witnessed on the lap, difficult over the same central
interval, and no difference of shifts is a period of either
bit on the inner interval. Indeed otherwise the template
bound would give a subexponential difficult factor ratio,
which suffices on raising the budget to its ceiling.
The two tests may use different stretches. Gap shifts
need not correspond to constant shifts in physical time.

## Checks

The [tests](test_rank_singletons.py) cover every prefix
through width 14, both gap projections through 18, mutations
and truncated offers, and a compressed prefix spanning
nearly \(2^{35}\) laps. At width four an erroneous insertion
would give a return at eight instead of six. The local
ordinary rule rejects it. At width 14, site 10 sends on
tick 54. Suppressing its collision at tick 58 yields a
false 59-tick prefix that passes every check except the
disjointness test. At width 22 discovery copies 384 of 940
ticks, up to 34 at once, and gives 919 pulses.

The [complete-lap measurement](local-history-measure.md#collision-masks-and-episode-lists-on-a-complete-lap)
calls B's bit \(F^*\) and labels the joint ratio B.
The following are exact maxima across sites. The last two
columns include **all** substrings, before the arithmetic
test.

| Width | \(E_s\) | \(g(F,r)\) | \(g(B,r)\) |
|---:|---:|---:|---:|
| 22 | 350/16 | 28/5 | 28/7 |
| 28 | 826/23 | 98/14 | 645/118 |
| 36 | 3920/28 | 515/11 | 476/15 |
| 42 | 68641/35 | 6282/14 | 5817/18 |
| 50 | 134221/39 | 12053/15 | 11521/21 |

    python3 -m unittest test_rank_singletons
    python3 -c 'from rank_singletons import Singletons; c = Singletons(); print(c.packed(22), c.work)'
    g++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/local-history
    /tmp/local-history --positive 50
    /tmp/local-history --singletons 50
