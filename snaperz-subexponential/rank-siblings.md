# Adding child durations without interleaving the stays

The [rank counter](rank_history.py) has a version that drops
**every stay from its depth record** and omits the separator
for a parent without children. It still checks how long two
neighbors wait apart, including the duration of a final
unfinished excursion. The new [verifier](rank_siblings.py)
compares sums of three independent compressed words.

    from rank_history import RankHistories
    print(RankHistories().packed(16, gaps="siblings"))

Take the ordinary packed lap through the first p−1 sweeps.
Use the following separate words for each particle X and each
position. Let Z be the largest substring ratio over these words
and all positive lengths, taking at least one, without wrapping.
The algorithm computes the period, midpoint indicator and pulse
count from n alone in deterministic \(\operatorname{poly}(n,Z)\)
bit work. The old [split excursion bound](rank-factor.md)
implies the new criterion with polynomial loss. The growth of
Z on packed laps remains open.

## Words

Use the [rank motions](rank-history.md#result). At each position
keep the ordinary visits of X with its motion U (left), D (right),
F (free stay) or J (blocked stay) and the input distance to the
next particle Y, truncated at two. Distance at least two is far.
The last particle has no Y and uses distance zero.

An excursion from j opens when X moves left from j with positive
input distance. Label the opening O for distance one, N for far.
The excursion closes at the D returning X to j. For every j≥1
retain the **duration word** of the split counter, an opener
followed by one dot for each subsequent tick through the closing
D, truncated at the horizon. Thus an excursion of duration h
occupies h letters. Each O is a wait of Y at j+1.

Inside this parent excursion, consider X at j−1. Every U there
opens a nested excursion, called a child, with type N. Each D
there closes the parent. Ignoring the children's interior ticks,
the first-level motions of a completed parent have the form

    (F* U)* D

Indeed X has a far input gap at j−1 throughout these visits,
so J is impossible. A free stay can only be followed by another
free stay or a left move. These groups are exactly the far visits
at j−1 separated by D, by the [gap and return tests](rank-history.md#checking-the-gap-fields).
The last group can be incomplete.

At j−1 keep a separate **sibling word**. For each child write U
followed by a blank for every subsequent tick through its return
to j−1. Write D when a parent with at least one child closes.
Omit all other ticks. A group with two children of lengths four
and two contributes `U___U_D` independently of how many free stays
preceded either child.

This is a finite scan on the former depth word at j. In that
word an untyped opener starts a group, V represents a first-level
visit and B a deeper tick. Each V immediately followed by B
opens a child. Keep each such V as U, each B as a blank, and
the last V as D if the group is complete and has a child.
On a truncated word supply the status of the last V separately
if needed. A constant number of states per grammar rule and a
constant-size edit at the end suffice.

For literal generation no future tick is needed. A child begins
on a far U at j−1. Interior blanks occur at \(X<j-1\) and
\(Y>j\). A far D at j−1 ends a nonempty family exactly when X
arrived on the preceding tick by D. This is equivalent to input
distance one from X's own predecessor. Indeed the only alternatives
for a preceding motion are U from the parent position or D from
a child, since F cannot precede D and J cannot occur inside the
far group. Initially all particles coincide.

## Checking a proposed prefix

Read the ordinary visit words and apply the gap tests without
timing as in the [four-symbol counter](rank-history.md#four-symbols-and-a-comparison-with-the-elapsed-time-criterion).
Work in increasing j at each X with a follower. At j−1 the
already checked duration word supplies all N excursions there,
including any partial one. At j=1 this list is empty.

* Erase D from the sibling word. The result must be exactly
  those N excursions with their openers renamed U and dots
  turned into blanks.
* Erase the blanks. Compare with the far visits at j−1 after
  erasing F and retaining D only when the previous far visit
  was U. Forbid a blank immediately after D.

The last restriction matters. Without it a separator could
move into the middle of a child while both projections stay
unchanged. Together the tests force the complete sibling word,
including its unfinished last group. Its required length is
the total length of the N excursions plus the number of retained
D's.

The required duration word length at j is the number of openings
there, plus the number of far visits at j−1, plus the number of
child blanks. Compare its opener list with the ordinary visits
at j. The number of openings minus the number of far D's must
be zero or one and indicates whether the final parent is open.
Require a nonempty interior on each completed parent.

For a completed parent without children the first-level word is
D alone, hence \(h=2\). Verify on the two lists of completed
parents that this case agrees exactly with absence of U. For
all other completed parents let s count the F's and H the total
number of sibling letters before the separator, excluding it.
The duration equality is
\[
                           (1+s)+H=h-1 .
\]
The left summands come from the far visits and sibling word
respectively. The right side counts dots on the duration word.
Each word of sums is computed independently. Keep the two
unfinished sums of a grammar rule and the list between them.
A join finishes at most one new sum. The [addition test](additive-history.md)
then checks all equations in polynomial time. For an unfinished
parent the number of dots must instead equal the unclosed s
plus the unclosed H, since no closing D has occurred. When
there is no such parent require empty tails.

By induction on j these checks give the actual durations of
the excursions of the proposed X walk. Compare the O durations
with the waits of Y as in the split counter. An O produces F
on every tick except the closing tick, which produces U. Include
the entire incomplete wait when present. The original agreement
proof now gives the exact sweep on the prefix.

Each auxiliary word contributes at most one letter per tick.
The walk readout bounds the horizon, and the counts above fix
all auxiliary prefix lengths. Thus the usual longest-correct-prefix
search charges every failed prediction or exhausted offer to the
same [online discovery bound](rank-history.md#compressed-evaluation-and-discovery).
A literal step and the final packed return need no auxiliary
information from the future.

## Checks

The [tests](test_rank_siblings.py) compare the projections with
literal sweeps through width 16. They include every prefix of
a 286-step trajectory, resumptions from partial histories,
corrupted and truncated tapes, and a separator moved inside a
child with both projections preserved. A compressed test repeats
a complete width-eight lap \(2^{41}\) times, also checking
partial final laps and rejection of an interior packed return.

    python3 -m pytest -q test_rank_siblings.py
