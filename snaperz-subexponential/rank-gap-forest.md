# A forest of first occurrences for the whole merge count

The [merge counter](rank-merge.md) takes polynomial work per
distinct normalized endpoint. Let J count these endpoints over
all particle ranges of a packed lap. There is a way to test its
growth using a **single tree of actual interactions in that lap**.

Take the first occurrence of each marked row defined below. Its
parent is the first subsequent contact at either end of its
particle range. Remarkably this parent is itself a first
occurrence. No other copy of any marked row is needed, even if
the row recurs in another location.

Select levels of branching in this tree, skipping as many edges
as desired. At any one selected level require the following data
to agree across **all** its branches.

* The same absolute range of ranks, same contact cut and same site
  of its left particle at contact.
* The same power of two rounded down from the time since the
  previous contact there.
* The same number of children selected at this level. They must
  be reached through different immediate children.

The selected terminal marks also agree on all the listed geometry
and timing data. Their normalized rows are pairwise different.
Witness intervals are nested down each branch and **disjoint across
each level**. This is a temporal test on distinct histories, which
complements the [spatial test](rank-gap-density.md) on their rows.

**Theorem.** Let R be the largest number of terminals in such
a tree. For \(n\ge2\), with \(r=1+\log_2 R\),
\[
     R\le J,\qquad \log(1+J)=O\big(r\log(2+n/r)\big).        \tag{1}
\]
Thus a subexponential bound on the product of the selected branching
numbers is necessary and sufficient for subexponential J. It would
give subexponential counting from n alone. The tree is for analysis
and the growth bound remains open.

The same result tests M by taking only ranges starting at particle
one, with \(R\le(n-1)M\) in place of the first inequality. Below
we also localize the obstruction to one long interval and a narrow
band of ranks if the one-step degrees are subexponential.

## Mark a contact on either side

Use ordinary outputs \(1,\ldots,p\), with all cuts in contact at
zero. At every contact at cut c on output t let s be the previous
contact time there. On \((s,t]\) join particles at every cut
that meets at least once. Take the component containing c, say
ranks \(a+1,\ldots,b\). Its **mark** is
\[
             (c-a,\ (P_j(t)-P_{a+1}(t))_{a<j\le b}).
\]
This forgets the time, the absolute rank range and the translation.
Write U for the number of different marks. Then
\[
                   U\le(n-1)J,\qquad J\le(n-1)U .             \tag{2}
\]
Indeed each mark supplies an endpoint as c is the last required
contact. The mark determines the duration and normalized history
on the entire witness, including the input at s. Run the isolated
inverse back to the preceding contact at its indicated cut.
Both exteriors stay free on the outputs, so this follows from
[free-output recovery](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap).

Conversely at any endpoint take a cut first contacted on its
last tick. Extending back to that cut's previous contact can
only grow the range. On the recovered history shorten the
witness in every possible way, each time keeping the component
of this cut. These ranges are nested, so at most \(n-1\)
different endpoint rows can use one mark. This proves (2).

## Why the first occurrences fit together

For an occurrence with proper range, look after its output for
the first contact at either exterior. Such a contact exists by
the packed return. Take the event at that cut as parent, using
the smaller cut on a tie. The exterior was free throughout the
child witness. Hence the parent witness contains that witness
and ends strictly later. The parent component strictly contains
the child range and its marked cut is just outside that range.

The list of **all** immediate child occurrences, with their
relative times, ranks and translations, is intrinsic to the
parent mark. For a parent on \((s,t]\) inspect contacts strictly
inside its range at \(s<u<t\) with preceding contact at or
after s. Compute the component for each such event. Both the
event and its range can be read from just the recovered rows,
since the parent exteriors stay free. Keep it if one of its
exteriors is the parent cut and the first subsequent exterior
contact selects that cut at t. An exterior coinciding with a
parent exterior stays free through t. This test needs only
the recovered history. It includes every actual child by the
nesting just proved. Multiple placements of an equal child
mark can occur.

Order all occurrences by time, then by absolute cut. Keep just
the earliest of each mark. If its parent had an earlier copy,
the relative child displacement in that copy would give an
earlier child as well, including on a tie in time. Thus the
kept events already form a forest on U vertices. Use a single
artificial root above all full-width marks. The latter occur
just once each by first return.

For prefixes retain just events with \(a=0\) **before** choosing
first occurrences. Parents of prefix events are prefix events.
Every copy of a prefix parent as a prefix preserves its prefix
children, so the proof still applies. These are precisely the
unpruned [root events](rank-gap-root.md). Their number lies
between M and \((n-1)M\) by the
[alphabet comparison](rank-gap-sensors.md#a-smaller-alphabet-bound-and-a-width-oracle).

## An exact identity for the branching choices

Label a real occurrence by
\[
           (a,c,b,P_c(t),\lfloor\log_2(t-s)\rfloor).
\]
Give the artificial root a special label. A profile is a list of
labels paired with arities from the top down. The last arity is
zero and all others are at least two. Allow one real terminal
alone. At each node one can omit it by passing into one child.
Otherwise select it with the prescribed arity and realize the
remaining profile in that many different immediate child
subtrees. Only a real occurrence may be a terminal.

Even if only an arbitrary subset of real marks is allowed as
terminals, the number of **different profiles** is exactly the
number of allowed marks. Here child identities are *not* part
of the profile.

Indeed a node can contribute its own one-entry terminal
profile if eligible. For any profile P available in exactly h
child subtrees, it contributes P itself and P prefixed with
its label and each arity \(2,\ldots,h\). These h outcomes
are distinct. A prefixed profile cannot already be available
lower down, since rank width strictly decreases after a real
node. The same holds for the special root label. Summing over
P gives exactly the sum of the child counts, and induction
proves the identity.

All selected witnesses at one level have different occurrences
of one cut, so are disjoint. The terminal rows are distinct since
their absolute ranges and cuts agree and marks were used only
once. This proves the lower bound in (1). For prefixes use
the same argument with the unpruned mark count.

## Counting the profiles

A profile with k real levels has \(k\le 1+\log_2 R\). The
left endpoints are nondecreasing, the right endpoints
nonincreasing, and the time scales nonincreasing between
zero and \(2n\). Each list has at most
\(\binom{2n+k}{k}\) choices.

The cuts are all different. Each selected split lies outside
the range of every selected descendant, either on its left or
its right. Thus the set of k cuts and at most k bits giving
successive choices of minimum or maximum suffice.

The marked sites are in the **same strict order** as the cuts
on a branch. Indeed at a real split there has been a free output
before the closing contact. Its right particle stays at q on
the free outputs and the left one advances to \(q-1\) at the
close. Throughout the free outputs the left side is at most
\(q-2\), the right side at least q. Every selected descendant
lies on one of these two sides on these outputs. Thus just
the set of k marked sites suffices too.

For each fixed number of branching levels, there are at most
\(R^2\) arity lists of product at most R. Weight a list by
the inverse square of its product and use
\(\sum_{j\ge2}j^{-2}<1\). Allowing the optional artificial
root now gives
\[
 U\le 2 R^2\sum_{1\le k\le\min(n-1,r)}
           2^k\binom nk^2\binom{2n+k}k^3.
\]
The binomial bound \(\binom Nk\le(eN/k)^k\), the exact
identity and (2) give (1).

## Only long histories in a narrow band

Let D be the largest arity used in **any** profile, taking at
least one. This can be much smaller than the maximum number of
children. For a real level let
\[
           u=b-a+\lfloor\log_2(t-s)\rfloor.
\]
Use integer \(1\le d\le n\). Let \(B_d\) be the largest product
in a profile with no artificial root, satisfying all of

* the terminal witnesses last at least \(4^d\) outputs,
* u drops by less than d over the whole profile,
* the left endpoint a stays fixed.

Take at least one. Then
\[
          R\le 4^d D (D B_d)^{\lceil 3n/d\rceil}.             \tag{3}
\]
In particular a necessary and sufficient test for subexponential
J is that for some \(d=o(n)\) tending to infinity both
\(\log D\) and \(\log B_d\) are \(o(d)\). For necessity take d
growing faster than \(\log(1+J)\). The prefix version again tests M.

To prove this, pay at most D for the artificial root. Discard
the suffix starting with the first witness shorter than \(4^d\).
Its product is at most \(4^d\), by disjointness of terminals
inside one such witness. Partition the remaining levels by
consecutive bins of d values of u, starting at one. There are
at most \(\lceil3n/d\rceil\) since \(p<4^n\). In one bin use
just one top occurrence and stop at its last selected level
in the bin. This gives another realizable profile, declaring
that last level terminal. Pay at most D for the arity lost
there, including a possible split into the discarded suffix.

Within this bin the width drops by less than d. Suppose the
left endpoint of a descendant moved from a to i with
\(0<i-a<d\). Cut i is free on the entire descendant witness,
yet meets inside the top witness, during which a stays free.
Take a nearest such meeting on either flank. The
[two directions of the closing bound](rank-gap-descent.md#how-far-back-in-rank-the-parent-must-start)
give fewer than \(4^{i-a}\) free ticks at i next to this
meeting while a remains free. This contradicts the minimum
duration. Thus the left endpoint is fixed, proving (3).

Consequently if J is exponential along a subsequence but D
is subexponential, for **every** \(d=o(n)\) there with
\(\log(2D)=o(d)\) one must see \(B_d=2^{\Omega(d)}\).
One can even insist on terminal durations \(2^{\eta n}\) for
some fixed \(\eta>0\). Indeed (1) gives \(R\ge2^{\epsilon n}\)
along that subsequence. Discarding all durations less than
\(2^{\lceil\epsilon n/2\rceil}\) instead costs only that
factor and still ensures the fixed left endpoint.

These trees have further restrictions. Each split is to the
**right** of every selected descendant, since its cut lies
outside the descendant and the left endpoint is fixed. The
marked sites increase strictly going back up the tree.
The longest duration is less than \(2^d\) times the shortest.
On any descendant witness the extra ranks up to the top width
make at least \(4^d/4^{d-1}\) revolutions when present.
Indeed they are isolated there, and splitting at all cuts
that never meet gives independent normalized Catalan pieces
of total width less than d. The product of their periods is
at most \(4^{d-1}\) by the
[strip argument](rank-gap-products.md#copies-at-offsets).
At the exponential terminal threshold the number of revolutions
is itself exponential in n.

## Controlling a single level

Let \(\Delta\) be the largest number of **distinct** immediate
child marks at any occurrence, allowing the artificial root
and using all children before the first-occurrence selection.
For Q from the [width band bound](rank-gap-bands.md) one has
\[
         D\le\Delta,\qquad Q\le\Delta+n-1,\qquad
                   \Delta\le(n-1)^2 Q.                        \tag{4}
\]
For prefixes take only prefix children and use \(Q_0\) instead.
In a fixed prefix rectangle the rows are all distinct, so the
time and row counts there agree.

Indeed fix a rectangle of ranks with free exterior cuts and
count full-range endpoints. Select one supplying cut per
endpoint. At most one event per cut can have previous contact
earlier than the output just before the rectangle. Every
other mark has the exact range of the rectangle. All have
the same next exterior event, or the artificial root.
Conversely at one parent the immediate child ranges have one
end at the parent cut. There are at most \(n-1\) possible
ranges including the case of the artificial root. For any one
range the earliest child witness start through the output just
before the parent is a single rectangle with free exteriors.
For the root use the entire lap. There are at most Q different
endpoint rows and at most \(n-1\) cuts per row. This proves
(4). The local test (3) needs only D.

## A test with one group and one binary tree

Two smaller statistics suffice as upper bounds. Keep the very
first occurrences as above.

1. In one rectangle of ranks and time with free exteriors count
   first marks with that exact range, their whole witnesses
   inside and the same cut, site and time scale. Let G be the
   maximum count. This asks for novelty relative to the **whole
   lap up to each event**, including earlier uses at other ranks.
2. Fix any positive integer h. Take the trees defining \(B_d\)
   for any d, requiring exactly h real splits on each path
   and arity two at every split. Let \(T_h\) be the largest
   terminal duration rounded down to a power of two, or one
   if no tree qualifies.

Then
\[
 G\le D\le 2n^4 G,\qquad
 \log_2 R\le \log_2 T_h+
           O\!\left(\sqrt{hn\log_2(2nG)}\right).            \tag{5}
\]
Thus subexponential G and \(T_h\) for **one fixed h** suffice
for subexponential counting. Even h equal to one gives a test
on just one branching contact and two other contacts on its
left. There is no need to estimate M separately for (5).
A large \(T_h\) alone gives no lower bound of the same order
on J.

For G, all the counted marks have the same direct parent and
make an eligible split there, allowing also the artificial root.
Conversely group the immediate children of a selected parent by
range as in (4), then by cut, site and scale. The rectangle in
that proof contains every witness of the group. At most
\((n-1)^2 n(2n)\) groups suffice. This also proves that G
is exactly the maximum multiplicity of a label among immediate
children of one parent. This argument counts just the retained
children.

For the other inequality redo (3), dropping levels with duration
less than \(\max(4^d,2T_h)\). Each remaining bin has at most h
real levels. Otherwise use the first \(h+1\) of them, select
just two children at each of the h splits, and stop at the
last chosen level. This would beat \(T_h\) in an eligible
tree. Consequently
\[
        R\le \max(4^d,2T_h)D^{1+h\lceil3n/d\rceil}.
\]
Choose d near \(\sqrt{hn\log_2(2nG)}\). If this exceeds n
use \(R\le J\le n^2 p\) directly.

Equivalently, if G is subexponential and J is exponential along
a subsequence, every fixed depth occurs there on exponentially
long witnesses. In fact (3) forces trees of unbounded depth
with only \(o(n)\) difference in width, since each arity
contributes only \(o(d)\) bits at a suitable d. The
[repeated-copy test](rank-gap-products.md) addresses a different
regime. Its repeated prefix histories agree. The branches here
exhibit different normalized rows at every common level.

## Independent spatial choices at several nested times

Here is a further restriction on the case of small G. Assume
\(G=2^{o(n)}\) and \(J\ge2^{\epsilon n}\) on a subsequence.
Choose any fixed positive integer H. Before examining the tree
select **one arbitrary output per first mark** inside its
witness, for example the closing output.

For all sufficiently large n on the subsequence there are H
nested levels of real marks with fixed labels at each level.
Each selected mark has exponentially long duration. At each
level there are \(\lfloor\gamma n\rfloor\) fixed blocks of b
particles and two possible local histories on each block,
with \(\gamma>0\) and b constant. The blocks can be taken
disjoint even across levels. Each history starts at the selected
output of the mark and continues for a fixed positive number
of steps, using the whole lap cyclically. The two histories
agree exactly at both borders and have the separation under
staggered sampling in the [spatial theorem](rank-gap-density.md#what-must-occur).

All choices can be made successively in the actual forest.
Choose the bits at level one and take a corresponding mark.
Keeping that occurrence, choose the bits at level two and
take a corresponding descendant, and so on. The blocks and
the two **absolute** histories for each block are the same
at a level regardless of all preceding choices. Distinct
choices at a level inside the same parent use disjoint
witnesses. The H sampling times need not be equally spaced.

**Proof.** By (1) and (5) take a profile of product at least
\(2^{\rho n}\) for fixed \(\rho>0\) with every individual
arity \(2^{o(n)}\). Put \(\delta=\rho/(2H+2)\). Starting at
the top, group consecutive splits until each group has product
at least \(2^{\delta n}\). A group costs at most
\(\delta n+o(n)\) bits. Use H groups, retaining a spare
factor at least \(2^{\delta n}\) below them. Take the level
just after each group. From any selected parent at the
preceding level there are at least \(2^{\delta n}\) different
marks there. At the top start from just one occurrence.
Disjointness of the remaining terminal witnesses implies the
duration claim.

Work up from the last selected level. Each candidate mark
is supplied with a common prescription of the blocks and
allowed histories on all levels strictly below it, valid
for every combination there. At the last level this is the
empty prescription. We will take only \(m=\lfloor\gamma n\rfloor\)
blocks at each level. The total number of possible prescriptions
through H levels is at most
\[
          \left[\binom nm\binom{n+m}m C^m\right]^H
\]
for a constant C. Indeed specify block starts, the sorted
list of first positions on the initial frame, and the two
histories translated to these positions. Here we use a fixed
block size b and a fixed horizon from the spatial theorem
at exponent \(\delta/2\). The proof there discards initial
block spans larger than a fixed multiple of b. Bounded speed
then gives only constantly many translated pairs.

Choose \(\gamma\) small enough to make this cost at most
\(\delta n/2\) bits. Inside each parent retain a largest
class of candidates with identical lower prescription.
The spatial theorem applies to these at least
\(2^{\delta n/2}\) different normalized endpoint rows,
since their rank range and cut agree. Of the linearly many
independent b-rank blocks it supplies, omit those meeting
any prescribed lower block. This loses at most \(2Hm\)
blocks by disjointness and equal size. For small enough
\(\gamma\) there are still m left. Use those m and append
the common lower prescription. For any assignment of these
m bits a realizing candidate still permits every assignment
below. This proves the induction. The same proof works
for the prefix forest with M in place of J.

## Measurements on the packed lap

The [scanner](rank_gap_forest.py) keeps each mark waiting for
its parent only on its first appearance. The
[profile calculation](rank_gap_profiles.py) stores a set per
subtree. Without a duration filter its sizes sum to at most
\((n+1)U\) by the identity and the width bound on depth.
The initial scan still runs through the whole period. None of
these scans is used by the merge algorithm.

| n | U | G | D | Maximum splits | R | \(T_1\) | \(T_2\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 1884 | 22 | 22 | 2 | 22 | 1 | 1 |
| 25 | 3120 | 28 | 28 | 2 | 28 | 1 | 1 |
| 31 | 59350 | 115 | 115 | 3 | 120 | 256 | 1 |
| 35 | 125012 | 97 | 97 | 3 | 97 | 256 | 1 |
| 50 | 307574 | 82 | 82 | 3 | 82 | 256 | 1 |
| 69 | 969867 | 82 | 82 | 3 | 84 | 16384 | 1 |

Here maximum splits is the largest possible number of branching
levels of an unrestricted profile, counting the artificial root
if selected. The maximizing R profile may use fewer levels.
At width 69 a real contact at cut 66 on ranks 1 through 68
splits in two. Both branches reach a contact at cut 16 on
ranks 1 through 42. Each of those splits into 42 terminals
at cut 17 on ranks 17 through 42. The time scales are
17, 8 and 0, and the marked sites are 64, 15 and 16.
The much narrower test in (5) finds no two-level tree on
these six laps. At width 69 the only \(B_d\) above one
are \(B_4=B_6=B_7=2\). No growth estimate follows from
the finite results.

The [inverse tests](rank_gap_forest_tests.py) compare child
placements, including repetitions, on every packed occurrence
through width 21. The [profile tests](rank_gap_profiles_tests.py)
check direct subsets, disjointness and lifting, compare degrees
with a rectangle scan, and independently group first marks for G.

    python3 rank_gap_profiles.py --bands --show 19 25 31 35 50 69
    python3 rank_gap_profiles.py --prefix --minimum 256 31 35
    python3 -m unittest rank_gap_forest_tests rank_gap_profiles_tests
