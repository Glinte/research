# Reuse a product even when the schedule changes

At every width it suffices to bound the
[score F](rank-flux-erasure.md) on single edges and two
tests on intervals of visible episodes. Each interval can
use its own direction of time. The only patterns charged
to counting are **pairs of operands** on intervals where
neither direction, nor a separate arithmetic check, suffices.

This removes the initial right support from the two
schedules. On [open strips](rank-flux-erasure.md#separating-f-from-e-on-eleven-open-sites)
both tests can stay easy and F bounded while the earlier
[score E](rank-flux-tokens.md) grows exponentially.

## Two equations and two schedules

Take the visible episodes in forward list order on a
nonhead site of the inverse packed lap. Include the root
and stop before its first return. Write

* z for the time between the last visible end and the
  current birth, counting from the root initially, and H
  for the presence of a silent episode in that gap,
* a for the initial wait, b for the number of left hits,
  h for the initial pile, \(m=a+b,\ m^*=a+h\),
* u and T for right support at birth and just after the
  episode, with u initially zero and otherwise equal to
  the preceding T,
* I for multiple discharges and \(B=I\lor\neg(uT)\).

At discharge i let \(\gamma_i\) be the preceding right
collision length and \(q_i\) the amount sent. Put
\(d=\sum_{i<s}(1+\gamma_i)\) for s discharges. Our two
tests are \(X Y=D+C\) with the following fields.

| Check | X | Y | D | C |
|---|---|---|---|---|
| Gap | H | u | 0 | 0 |
| Final amount | a | B | d | \(q_s I\) |

These are sufficient by the [gap proof](rank-flux-visible.md#verifying-arbitrary-offers)
and the [amount proof](rank-product-alignment.md#counting-the-packed-period).
In the second test, the right side is zero on sole
discharges. On a genuine sole discharge with positive a,
both u and T must be one. Thus using B in place of I
is safe even though a false proposal may face a stricter
test. A terminal gap after the last completed visible
episode is checked directly against its T, even if the
next visible episode has started.

For \(v=m\) or \(m^*\) use schedule
\[
           S_v=(v,z,[v'>1],Z_v),
\]
where \(v'\) is the **other** duration. Keep the same
chronological order and preceding z in both schedules.
For \(v>1\), \(Z_v\) counts the elapsed gap from the
preceding such entry using durations v and gaps z.
Thus it is the current z plus \(1+z_i\) for each
intervening singleton on this list. Use a special value
at the first long entry, a different one for singletons.
Only these fields are shared. In particular \(S_{m^*}\)
need not be a reversal of \(S_m\).

## The bound

Fix an integer budget \(L\ge1\). Call an interval easy
for one of the checks if it passes **any** of the
following tests for that check.

1. Its length is at most 64 or the pair \(X,Y\)
   passes either [arithmetic test](rank-product-sum.md#the-bound)
   at L. This includes any interval on which either operand
   has a period at most L. For instance, the
   [unit-gap theorem](rank-schedule-period.md) settles the
   amount check on its intervals for \(L\ge n(n+1)\),
   since there \(B=I\).
2. On either schedule append the index modulo any positive
   integer at most L. Link positions distance r
   apart when their inclusive schedule neighborhoods of
   radius Lr fit **in the interval** and are equal. On each
   connected component require X constant or Y constant.
   This is the [alignment condition](rank-product-alignment.md#a-sufficient-scale).

An interval failing every test is difficult. At each
site and for each equation count the distinct k-letter
words of \((X,Y)\) having **at least one** difficult
occurrence. Omit the schedule, D and C from the words
being counted. Let \(R_L\) be the maximum of one and
this count divided by k over both checks, all sites and
all dyadic k.

**Counting theorem.** From n alone WindowVisible finds
the first packed return, midpoint bit and physical pulse
count in deterministic
\[
                  \operatorname{poly}(n,F,L,R_L)
\]
bit work. Any L gives a bound. In particular it would
suffice to prove that F and the least L with \(R_L\le L\)
are subexponential in n. Both questions remain open.
The [positive wait criterion](rank-wait-positive.md)
splits the first question into two separate scores.
The [common delay theorem](rank-window-delays.md)
restricts how the second bound could fail.

Each test passes to subintervals. Renumbering an interval
merely rotates the index classes, and a schedule keeps
the already calculated z and Z entries. Increasing L also
preserves eligibility. Thus difficulty persists on
extension at the same L, and \(R_L\) is nonincreasing.

## Why the readings are small

Call a grammar small if its size is polynomial in n and F.
For each equation the following **separate** words are small.
\[
    (S_m,X),\qquad (S_m,Y,D),\qquad
    (S_{m^*},X),\qquad (S_{m^*},Y,C).
\]
The two X readings follow from the
[visible summaries](rank-flux-erasure.md#a-score-using-waits-and-two-length-tests).
The first right reading follows from the
[next site's tick tape](rank-flux-multi.md#why-the-true-pairings-are-small).
That tape locates visible episodes with their discharges,
and gives m, z, I, d, u and T together. It also gives
\([m^*>1]=I\lor T\).

For the second right reading take the same construction
in the reflected lap and reverse the episode list.
Reflection preserves I and exchanges u and T. It
exchanges m with \(m^*\) and the collision length before
the first reflected discharge with \(q_s\) by
[discharge reflection](idle-history.md#reflection-supplies-the-transfer-amounts).
A following reflected gap gives the original preceding gap
including all silent time. This uses one neighbor of
context and at most one correction at the cut. In
particular we have \(m^*,z,I,u,T,q_s\) together and
\([m>1]=I\lor u\). The [long-gap scan](rank-flux-multi.md#getting-the-two-schedules)
on any of these readings attaches \(Z_v\) while retaining
the other fields. This proves the claim without pairing
m with \(m^*\).

The [implementation](rank_window_visible.py) needs these
words on **proposals**, where reflection is unavailable.
It gets m and z by summing tick weights through visible
drops. It gets \(m^*\) from the sum of \(1+q_i\) through
each completed group, checked against the list of
episode ends. It computes the flags and summands on
their respective tapes. To build each displayed reading
it pairs fields with the [budgeted predictor](rank_visible.py),
comparing a copied interval separately with each input.
Each intermediate pair on a true prefix comes from one
of the small summaries above or from the visible tick
indicators on a single tape. Thus a polynomial budget
suffices by the [phrase bound](local-history.md#4-bounding-the-number-of-phrases).
The checks never need a product word as an input.

## A search that needs no certificates on subintervals

The [scanner](rank_product_windows.py) works on arbitrary
integer words \(X,Y,D,C\) with concatenation grammars.
For each optional schedule supply two further grammars,
\((S,X)\) and either \((S,Y,D)\) or \((S,Y,C)\).
First verify all lengths, the S match and all claimed
projections by compressed equality. A malformed annotation
fails this check.

At trial budget \(b\ge1\) visit a binary subdivision from
left to right. Split a block crossing the end and ignore
the empty part. At each full block of length k at u,
perform the following tests in order.

1. For each earlier **charged split** at v of the same
   size, search for the current pair of operand words
   at starts from \(v-k+1\) through \(v+k-1\), clipped
   at zero. Use [short searches](local_history_words.py)
   of at most k starts each. For \(k>1\) the implementation
   takes the \(k-1\) starts before each of v, \(v+1\)
   and \(v+k\). The middle search covers v itself.
   In each search intersect the two
   progressions of matching starts. Also search the
   \(k-1\) starts immediately before u, clipping at zero.
2. On finding any match, compare the two sums \(D+C\)
   at the source and at u by the [linear scan](carry-return-linear.md).
   Individual summands may have changed. The source starts
   before u because \(v+k\le u\). Even in an overlap,
   the first unequal sum implies a false equation somewhere
   through this block. Equality proves the equations in
   order by translating each position back to its source.
3. Without a match try the [arithmetic check](rank-product-sum.md)
   at budget b, then the [alignment check](rank-product-alignment.md)
   at scale b on each schedule, appending each modulus
   from one through b in turn. Use the paired summand
   of this schedule in the right grammar and the other
   summand separately. Stop at any definite answer.
4. If all trials are inconclusive charge this block and
   split it in half. Give up with no answer if a level
   would exceed \(1+2b\) charges. Single letters always
   have a direct test.

A direct success may cover a smaller interval where **the
same algorithm would be inconclusive**, even on identical
operand words elsewhere with a different schedule. This
prevents an argument that the earliest occurrence must
cross a completed leaf boundary. Searching about earlier
charged splits avoids that assumption.

**Charge proof.** On true inputs take
\(b\ge\max(L,\lceil R_L\rceil)\). A charge at u requires
a difficult length-k occurrence at L, since every easy
interval passes one of the trials. Ignore a possible
charge at zero. For each other charge take the k length-2k
pair words starting from \(u-k\) through \(u-1\).
All exist and are difficult at L by extension.

No two of these words **from different charges** can
agree. Suppose the extensions at \(v-i,u-j\) agree with
\(v<u,\ 1\le i,j\le k\). The k-word at u occurs at
\(v-i+j\), inside the earlier search range. A repeat
**within one charge** has \(v=u\) and we may choose
\(i>j\), giving one of the \(k-1\) starts immediately
before u. Both cases contradict a charge.

There are at most \(2kR_L\) different difficult words at
length 2k. This proves at most \(1+2R_L\) charges on the
level. At most one extra split per level crosses the end.
All direct tests, searches, comparisons and visits cost
polynomial bit work even on false proposals by the
enforced budget. On every genuine prefix all complete
records are initial segments of the two schedules.
The [discovery and refinement proof](rank-visible.md#cost-and-checks)
applies unchanged, since the four predictions are small
and a polynomial budget suffices for both checks.

## What every difficult interval must contain

On **each** schedule erase the index labels and keep the
scale-L graph. In each component look for pairs of indices
that differ on both operands. Collect their distinct
positive distances in a set D. For a difficult interval of
length k, every integer f from 1 through L divides some
member of D. Indeed the graph with index modulo f must
have a component on which both operands vary. Two points
there differ on both. Take two with different X. If their
Y values agree, a third with a different Y must differ
in X from at least one of the two. All points in this
component have the same residue and remain connected when
f is erased.

Consequently
\[
 k\ge (2L+1)L+1,\qquad
 |D|\log_2 k\ \ge\ L-\log_2(L+1).
\]
The first inequality uses a nontrivial edge for modulus L.
For the second, the product of the distances is divisible
by the least common multiple of 1 through L. Every
\(\binom Li\) divides that least common multiple. In the
factorial formula the contribution to a prime's exponent
is a sum of zeros and ones, one term per power of that
prime at most L. The largest binomial coefficient is at
least \(2^L/(L+1)\), proving the estimate.

For **every** f one also has an actual edge of length a
multiple of f where X changes, and one where Y changes,
by following paths within that component. These need
not be the same edge. Thus the same distance-count bound
holds separately for the edges changing each operand.
Unlike a path between distant endpoints, each such edge of
length r exhibits a schedule repeating with period r over
at least \((2L+1)r+1\) positions. These conclusions
require no period in the opposite schedule at that very
location.

## Measurements and checks

The [census program](rank_product_alignment_census.cpp)
measures the alignment condition on the **whole** visible
list for each of the two equations with the schedules
above. It uses the [same component calculation](rank-product-alignment-census.md#exact-algorithm)
as for the earlier schedule with right support. Its
parameter is the least scale at a specified modulus,
maximized over sites. This stronger condition on the
whole list is sufficient on every subinterval.

On widths 1 through 43, 50 and 69, **both gap tests**
had scale one without an index. The exceptions to scale
one for the amount test were as follows.

| Duration used | Scale two | Scale three |
|---|---|---|
| m | 35, 37, 38, 39, 40, 41, 42 | 43, 50, 69 |
| \(m^*\) | 35, 36, 37, 38, 39, 41, 42 | 43, 50, 69 |

Thus the choice of direction helps in opposite ways at
36 and 40. Appending the index modulo four removes all
these exceptions except 42, where both schedules need
scale two. Modulo eight works there at scale one.

We also checked both schedules with modulus eight on
44, 45, 46, 48, 52, 54, 56, 58, 60, 62, 72 and 74.
At 47 and 51 we checked only the forward duration with
modulus eight. All these gap checks have scale one.
At widths 54 and 74 the amount check needs scale two
in both directions. These are all the exceptions at
modulus eight. The forward test there gives

| Width | Site | Conflicting indices | Merging edge length | Scale at modulus 5 | Scale at modulus 16 |
|---:|---:|---:|---:|---:|---:|
| 54 | 34 | 246786 and 246714 | 24 | 3 | 1 |
| 74 | 57 | 936097 and 936121 | 24 | 3 | 1 |

A multiple of a passing modulus can only remove edges.
Thus at all **59 widths**, covering 458,984,974 visible
episodes, the forward duration with modulus 16 suffices
at scale one for both checks. This implies \(R_{16}=1\)
on this sample. The earlier [schedule with right support](rank-product-alignment-census.md)
had no exceptions at modulus four. Neither measurement
settles an asymptotic growth rate.

To reproduce the comparisons, run these commands from
the project directory. The two largest laps require
substantial memory for the literal columns and suffix
arrays. The compressed counter does not use this census.

    g++ -O3 -std=c++17 rank_product_alignment_census.cpp -o /tmp/windows
    for mode in gaps amounts reflected-gaps reflected-amounts; do
        /tmp/windows --$mode $(seq 1 43) 50 69
        /tmp/windows --$mode --modulus 4 35 36 37 38 39 40 41 42 43 50 69
        /tmp/windows --$mode --modulus 8 42 44 45 46 48 52 54 56 58 60 62 72 74
    done
    /tmp/windows --gaps --modulus 8 47 51
    /tmp/windows --amounts --modulus 8 47 51
    /tmp/windows --amounts --modulus 5 54 74
    /tmp/windows --amounts --modulus 16 54 74

The [scanner tests](test_rank_product_windows.py) include
an overlapping source, a match exactly at the earlier
split, unrelated summands, switching schedules and a
compressed example of length \(2^{36}\). The
[counter tests](test_rank_window_visible.py) force both
new checks on every prefix at five widths, verify the
two durations independently at width 15 and compare
4,096 compressed laps with the scalar endpoint. The
[census tests](test_rank_product_alignment_census.py)
compare the four new modes against exhaustive shift
graphs and check opposite witnesses at widths 36 and 40.

    uv run --frozen pytest -q test_rank_product_windows.py test_rank_window_visible.py test_rank_product_alignment_census.py
    python3 -c 'from rank_window_visible import WindowVisible; print(WindowVisible().packed(21))'
