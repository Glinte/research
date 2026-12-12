# A Boolean pair-balance failure inside the packed orbit

At width 28 the canonical period is 7520 with 78 terminal-one
visits. There is a subset of **5644 distinct states of that very
orbit** containing the packed root, with all 78 visits, that satisfies
\[
              \sum_{x\in K} f(x)=\sum_{x\in K} f(Ax)                 \tag{1}
\]
for every function of any pair of cells. In fact one can include
their prefix masses and ten consecutive time slices, or even
observe two whole zones as specified below. The set still omits
a quarter of the orbit to within four states.

This settles the canonical-only Boolean question left open in
[the earlier pair construction](boolean-pair-obstruction.md).
It disproves exactness of minimizing Boolean occupation mass
subject to (1), even given perfect restriction to the canonical
set and the exact terminal count. This example is at a single
width. It does not show failure at infinitely many widths.
The example also leaves room for other methods of counting,
including methods that exploit the full order of the states.

## An eight-state check

Write \(B_t=A^t O_{28}\), starting with the all-one word at time
zero. Delete the following half-open arcs from the canonical set.

| First time | Excluded end | Length |
|---:|---:|---:|
|1186|1956|770|
|3362|3530|168|
|3826|4094|268|
|5500|6170|670|

The root occurs at time 7493. Each of the eight boundary states
is a concatenation of three blocks, each with a binary choice.

| Block | 0 | 1 |
|---|---|---|
| Left | `1113` | `3111` |
| Middle | `020013130000330` | `020033110000330` |
| Right | `600000000` | `231000000` |

| Bits | Time | Role |
|---|---:|---|
|000|5500|start|
|001|4094|end|
|010|6170|end|
|011|3826|start|
|100|1956|end|
|101|3362|start|
|110|1186|start|
|111|3530|end|

Thus starts have even parity and ends have odd parity. Since
each block has fixed mass, every observation of two augmented
cells on this cube depends on at most two of the three bits.
Toggling an unobserved bit pairs the starts with the ends.
The total of \(f(Ax)-f(x)\) on an arc telescopes to the
end value minus the start value. It vanishes after summing
over all four arcs, and hence on the retained set as well.
Full-state balance fails since the two endpoint sets are disjoint.

Even a pair of arbitrary five-cell windows works. In the initial
slice the only zero-based augmented-cell indices that can change
are in \([0,3]\), \([8,11]\), \([19,21]\), controlled by the three
respective bits. No five consecutive cells can see two bits.

## Stronger observations

At a queried state take all the following records at times
\(-6,-5,\ldots,3\) relative to it. Indices start at zero and the
ranges are inclusive. Particle positions count the zeros before
each successive one in the Dyck word.

| Zone | Occupancies and prefix masses | Dyck bits | Particle positions |
|---|---|---|---|
| Left | 0–7 | 0–16 | 0–8 |
| Middle | 8–15 | 17–35 | 9–19 |
| Right | 16–27 | 36–55 | 20–27 |

At the eight endpoints the **entire** ten-slice record of each
zone depends only on its own bit. This is a finite check from
the listed times. It gives (1) for every joint function of any
two of these three records, with the same four deleted arcs.

There is also a longer terminal guarantee. For every removed
state the last cell stays zero over relative times from -765
to 876 inclusive. The last three cells stay zero from -295 to
404 inclusive. Thus even the total of an arbitrary full-state
observable supported where such a terminal window contains
some nonzero entry is exactly preserved. This does not preserve
the count of all-zero windows.

## Reproduction

[The certificate](canonical_trade.py) replays the ordinary
sweep from all ones, verifies the exact orbit, the eight
concatenations, the time windows and all three joint histograms.
The verifier needs no optimizer. The times were found by grouping
states by a middle block and looking for two groups containing
the same two-by-two rectangle of outer blocks, then testing the
order of the eight times and the terminal counts. Run
`python3 -m unittest test_canonical_trade` for the certificate and
an independent before-and-after comparison on the retained set.
