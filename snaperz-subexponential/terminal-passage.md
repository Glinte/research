# Two numbers protect a whole passage of turns

A run of forward [marked returns](terminal-section.md) can be
shortened at both ends. Apart from its endpoints and counting
weights it needs **one integer** recording how much of the
code remained untouched. These summaries concatenate. Applying a
stored summary to a different starting row requires only powers
and terminal tests on strictly smaller ordinary systems.

The right rule here uses the strict record cuts of a parked word.
These are a subset of the [independent cuts](terminal-lifts.md)
for a general reflection. Using records makes the same choices
available across many moves with a scalar test.

[Implementation](terminal_passage.py) · [Tests](test_terminal_passage.py) ·
[Counting algorithm](terminal-table.md)

## Forward time

Keep the notation of the [two extensions](terminal-lifts.md),
including N, F and the lower-copy bit ℓ. Use the mark

    x(v) = pre(turn of v) || 1^ℓ.

This is the section with its vertices renamed by F. Thus on
**forward** sweeps A its next mark is at u=FNv in time

    r(v) = t(Nv) = λ_N(v) − f(u),

where f(v)=|z|+a+1 and λ_N is the left deadline. The number of
terminal ones on the outputs, skipping the initial row, is the
inverse interval count at Nv. This follows by following the
inverse interval from the next mark back to x(v).

Let a passage start at v, end at w after one or more such moves,
and have total time T. Use its total output visits as the other
weight. The summary stores v,w,T,visits and the depth D below.
Adjacent summaries combine by adding the two counts and taking
the minimum depth.

## The prefix

To prepend a Catalan X to z the exact collection of left tests
of [the extension lemma](terminal-lifts.md#whole-passages) is

    A^i X ends in zero or is empty for i=1,...,T+f(w).        (1)

The end prefix is A^T X. For the converse, on an existing
passage delete the largest balanced prefix X of z with no
terminal at times 1 through T+f(w)−|X|. This removes that
many cells all the way through. Indeed for the first move
the deadline is r(v)+f(u)=λ_N(v). By the
[atom proof](terminal-atoms.md#why-the-last-miss-works), the N
edge shortens. The F test is included by λ_N(v)>f(u), and
the new prefix is A^r(v) X. The remaining passage inherits
the remaining tests. Induction proves the claim. As before,
the last site that misses the diagonal deadline gives the
largest prefix. One may instead restrict its width by a cap
and test the balanced candidates in decreasing order.

## The suffix

For a turn (z,c) write H_i=sum(c[:i])−i. At an internal read
let k denote the failed group, so Y=c[k+1:]. Define

    d(v) = min(H_i : 1 ≤ i ≤ k)               internal,
    d(v) = 0                                  external,
    D = min of d(v_i) and d(Nv_i) on every move v_i → FNv_i.

For each integer h in 0≤h<D, take the **first** index j≥1
with H_j=h. Write R=c[j:] at the starting vertex. This is a
parked word of deficit h. We may replace R by h zeros across
the entire passage, including both endpoints. In reverse, when
the first such suffix is exactly h zeros, it can be replaced
by **any** parked R of deficit h. D and both counts are unchanged.

To prove this, Y starts at level H_(k+1)≥H_k since c_k>0.
Thus j>k+1 and c_(j−1)=0. This zero gives a strict record
descent in both c[1:] and Y. Both words split at that same
separator for the [forest rule](reflection-fixed-points.md).
If a parked word has a separator at the end of B and a suffix
R, the operations K and U on that suffix include respectively
I^|B| and A^|B|, by their head recursions. The D reflection of
particle retiming includes an extra forward shift by mass(B).
Consequently ρ acts separately as

    ρ(B || R) = ρ(B) || G_(2|B|+mass(B)) ρ(R),  G_j = U A^j K.

Each operation preserves the separator positions. At N use
this on Y. At F use it on c[1:]. The d test at each intervening
vertex guarantees the cut from the preceding operation is
the very same first descent for the next one. In particular
all entries through the failed group come before the replaced
suffix, so the d tests themselves are unchanged. The other
side of an internal N operation uses the same Y length and
deficit. The number of cells removed is constant throughout.

On one N,F pair the two shifts combine to G_b(Nv), with b the
original period weight. This is the difference of the two
exponents at Nv in the [passage formula](terminal-lifts.md#whole-passages).
Here r(v)=b(Nv)+m(v)−m(u), with m the code length, since ℓ
is constant. Thus the output suffix at w is

    G_(T+m(w)−m(v)) R.                                       (2)

The depth at **both** ends of each N edge is used. Even at an
edge permitting an unrestricted unused tail in isolation, the
two adjacent F calculations can touch it.

Larger h gives an earlier cut and weakly more removable mass.
Equal removed masses give the same shortened word, because
the extra removed letters can only be zeros. Without a cap,
taking h=D−1 when D>0 removes the most available mass under
this rule. The prefix and suffix rules commute. They leave the
same shortened starting vertex regardless of which side is
processed first. For the algorithm use separate caps on the
two removed masses, set from the **original** width of this
passage.

## The right powers occur in the actual ordinary row

The following fact matters when charging the construction cost
of (2). Let j,j' denote the first indices of level h at the
start and end. The right part of the actual starting row is

    I^(j−1) K R || 0 || 1^ℓ.

Indeed for nonempty code the pre-release state before the lower
bit is z || (a+2,0) || K(c[1:]) || 0, with the direct
interpretation from prime enclosure. Our cut is strictly
inside the K word. Equation (2) says the indicated K part is
advanced by exactly T physical forward ticks. In fact it stays
independent **through every tick**.

To prove this last assertion, fix the short passage. Simulate
the prefix before this right part in isolation. Its final cell
is initially the record separator zero. If its first positive
output is at tick i≤T, this output must be one since a sweep
adds at most one to the last cell. Choose R to make the visible
right part at that contact have a packed root of mass M>T
at its head, with h trailing zeros added to the root. This is
possible by inverting A^(i−1) I^(j−1) K on the parked words of
that width and deficit. Before i the right part has indeed been
independent. The extra zero protects its right boundary since
a parked row has terminal value at most one, and that zero
also protects any lower singleton.

At i the gate absorbs the entire pile M into the prefix. At
most T−i units can return across that gate by the end. Yet
the endpoint formula puts all M units back on the right, and
j'−j=m(w)−m(v) keeps the absolute boundary position fixed.
This contradiction proves independence. Hence one can evaluate
(2) by powering the visible parked part, then applying U A^(j'−1).
All factors between its strict record zeros are ordinary Catalan
words. Each follows an actual interval of the original orbit.

## Checks

Run `python3 -m unittest test_terminal_passage`. The tests cover
every forward interval through width ten. They shorten runs of
up to four turns with and without a size cap through width nine,
lift them back to the original rows, and test replacement words
on both sides against explicit forward returns.
