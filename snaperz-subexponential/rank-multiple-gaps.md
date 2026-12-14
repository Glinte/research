# Only gaps with a multiple discharge on each side

At even width flag the first left hit of every episode
with at least two discharges. Use \(E_I\) from the
[flagged counter](rank-multiple.md). At each nonhead site
take the visible episodes in order, from the packed root
through its first return. Write

\[
       m=a+b,\quad m^*=a+h,\quad I=[s>1],
\]

where a counts the initial ticks without a left hit, b
counts the remaining ticks, h is the pile at birth and s
is the number of discharges. Visibility means \(m>1\) or
\(m^*>1\). The other episodes are silent singletons.

For each pair of successive visible episodes retain its
gap **only if both episodes have I one**. They may have
silent singletons between them. Do not wrap at the root.
On the retained list use two bits

* H indicates any silent singleton in the gap.
* T indicates a positive transfer at the preceding drop.

**Theorem.** From n alone the [counter](rank_visible.py)
computes the first packed return, midpoint bit and physical
pulse count in deterministic \(\operatorname{poly}(n,E_I,L)\)
bit work. Here L is the least positive integer for which
at every site and dyadic k there are at most \(Lk\)
different [difficult](rank-disjoint.md#a-check-on-one-interval)
length-k factors of \((H,T)\) on the retained list at
scale L. One may also take the ceiling of the full
retained pair ratio. The growth of these parameters on
packed laps remains open.

## Why the other gaps are local

On **all** visible episodes write \(Q=[m>1]\) and
\(W=[m^*>1]\). For each interior gap use subscripts l and r
for the preceding and following visible episodes. Then

\[
        I_l=0\ \Longrightarrow\ T=W_l,\qquad
        I_r=0\ \Longrightarrow\ T=Q_r .
\]

These implications hold on proposals passing the other
[visible checks](rank-visible.md#checking-the-proposals),
without the gap test. A sole discharge sends \(a+h-1\)
by the total check. For the second implication let U be
the support of the right neighbor. Just after the drop
it equals T. Off visible episodes the right collision
and right birth are both absent. The right site's input
check requires a collision at any right drop, so U stays
constant through the gap up to the following birth.
On a sole discharge episode U is present at all ticks
except the last. Thus its birth sees U exactly when it
lasts more than one tick. At the exterior U is zero.
This reasoning does not assume the silent ticks have
already been verified.

On the visible list the four fields \((H,I,Q,W)\), with
H taken **after** each episode, have a joint grammar of
size polynomial in \(n,E_I\). In fact the [mark recovery](rank-multiple.md#recovering-the-visible-mark)
keeps I and the large-birth bit together with each left
run. The run length b gives Q by \(b>1\), and W is true
for \(h>1\) or a selected episode, detectable by even b.
Filter to \(Q\lor W\), remembering any omitted episode
between successive retained ones. This constructs the
claimed grammar by bounded scans.

## Prefixes and discovery

The existing full gap test still runs first. On an
inconclusive result, discard the leading gap since its
transfer from the root is zero. Compare the gap after
the last completed visible episode directly against the
actual transfer there. This covers a prefix ending inside
a gap or during the next episode. With no completed
visible episode the leading gap suffices.

For the remaining comparisons read I from the final
discharge labels and H from the existing gap list.
Compute Q by testing continuation on the left tick tape,
and W by seeing a large birth or any initial tick without
a left hit. These are exact even on proposals with
incorrect parity. Build \((H,I)\), then attach \((Q,W)\)
by a second [budgeted pairing](rank-visible.md#two-fallbacks-for-the-last-discharge).
Each true proposal presents a prefix of the four fields
with at most one shortened final H. This adds at most
one factor per length. The small joint grammar therefore
guarantees polynomially many prediction rounds.

At each adjacent pair check \(HT=0\) locally by either
available implication. When neither applies, emit H.
Independently on the last-transfer tape emit positivity
of the first transfer in each pair of consecutive
nonsentinel letters. This gives exactly T on the same
retained list. The [binary scanner](rank-disjoint.md)
checks these two words. All such pairs end in completed
visible episodes, so this is a prefix of the genuine
retained list with no endpoint corrections. Incorrect
proposals are still subject to all budgets.

The original [prediction and amount bounds](rank-multiple.md)
apply unchanged. Thus polynomial scale suffices for every
true prefix, and the same doubling argument proves the
theorem. The retained transfer list separately has a
small grammar by filtering the visible Transfers. The
retained H list is a projection with one step of context
of the four fields above.

## Physical delays on the retained list

Use the [visible records](rank-visible-splice.md#common-lengths)
from just after one visible drop through the next visible
drop. Each record contains its gap and following episode.
Make one group starting at every retained gap. Include
the successive records up to but excluding the next
retained gap. End the last group with the last complete
record. Discard any records before the first group.
Use H and T at the **first** gap only. Let K be the
ordered list of the following fields in the group,
one entry per record

\[
            (p,z,m,m^*,I,aI).
\]

Here p is the mass strictly before the site at the
start of that record, z counts its gap ticks, and the
last four fields describe the following episode.

Two groups with the same K permit the [physical exchange](rank-visible-splice.md#the-exact-exchange)
of the strict left and right sides exactly when
\(H_{\rm left}T_{\rm right}=0\) at their first gap.
Indeed the multiple discharge tests agree by the last two
key fields. At each subsequent gap at least one endpoint
is a sole discharge. Both endpoints are included in K, so
the implications above force the same T in both sources.
This proves every remaining gap check automatically.
Successive exchanges join at empty endpoints of matching
mass. Equal group keys give equal durations in ticks
and equal reflected durations, by summing \(z+m\) and
\(z+m^*\) respectively.

For dyadic \(k\ge32\) use the [visible delay test](rank-visible-splice.md#which-physical-delays-matter)
on \(2k\) **groups**, using the single projection
\((H,T)\). Thus both bits have least period above \(k/8\)
on \(J'=[3k/8,13k/8)\). Count shifts \(0\le d\le k/16\)
with

\[
          K_i=K_{i+d},\qquad H_iT_{i+d}=0
          \quad (i\in J=[k/4,7k/4)).
\]

Let D be the maximum count, with minimum one. For \(D_*\)
also require that the list of \((K_i,H_i,T_{i+d})\) on J
occur on the packed lap at this site. These are constant
tick delays, and the preceding exchange criterion applies.
For F the maximum full retained pair ratio,

\[
          D_*=O(F),\qquad F\le\operatorname{poly}(n,E_I)D_* .
\]

To apply the [four-reading proof](rank-visible-splice.md#proof-of-the-delay-bound),
keep the same four separate annotations, now over names
of entire groups. On the left keep I together with the
tick tape. This costs a polynomial in \(n,E_I\) since
both forward and reflected left runs know I, so it
can be carried as another shared bit in the
[tick reconstruction](rank-visible.md#recovering-the-history-of-the-site).
Only nonsingleton episodes can have I one. On the right
the discharge flags already give I. All four readings
therefore recognize the group boundaries, using the
opposite ends of the reflected intervals and reversing
their order. Grouping by names costs a polynomial since
a grammar join completes at most one group. Handle the
two ends of the list separately.

Each left annotation gives H and each right annotation T
at the retained gap, by [reflection](rank-visible-splice.md#reflection).
Each pair on the same side recovers K from one starting
mass. The extra \(aI\) on the right uses the same
last-discharge equation \(a=m-1-\gamma_s+q_s\) when
I is one. Thus all the hypotheses used in the visible
delay proof hold with these annotations. In particular
the same bounded count of annotations over a fixed
nonperiodic middle word applies, and the grouping by four
annotations and two initial masses yields witnessed shifts
on J. The converse counts distinct pair words inside
their packed witnesses. This gives the stated bounds
and permits D or \(D_*\) in place of L in the time bound.

## Checks

The [tests](test_rank_visible.py) force the fallback at
every prefix of widths eight and fourteen. They compare
the retained projections with direct sweeps and inject
conflicts at all four combinations of adjacent flags and
at a terminal gap. The compressed prefix spanning nearly
\(2^{35}\) laps at width eight gives the same endpoint,
counts and parity with both gap checks.

    python3 -m unittest test_rank_visible
