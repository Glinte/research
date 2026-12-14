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
