# A sharper coefficient for the rank cover bound

Let \(J_w\) count distinct normalized [first cover endpoints](rank-merge.md)
on w isolated ranks. We can pool witnesses from all ordinary orbits,
with \(\alpha=4\), or from orbits in the [two even sectors](paired-layers.md),
with \(\alpha=\sqrt{27/4}\). Using natural logarithms,
\[
   J_w\le \alpha^w \exp\left(
       -\frac{(\log w)^2}{4\log 2}+O(\log w\log\log w)\right).
                                                               \tag{1}
\]
For the packed input take the smaller base at even n. The same
estimate at w equal to n bounds \(J(n)\) and the bit cost of the
[merge counter](rank-merge.md), since the cost per endpoint is
polynomial. Indeed widths at most \(n/2\) cost exponentially less
by their base alone, and for larger widths replacing \(\log w\) by
\(\log n\) costs \(O(\log n)\) in the exponent.

The [earlier count](mass-kernel-rank.md#counting-at-many-simultaneous-maxima)
uses eighths, with leading saving \((\log w)^2/(4\log 8)\) by
summing its geometric log lengths. Here a pruning operation on
the same reversible pebble game gives scales with ratio tending
to two. This triples the leading coefficient. The bound is still
exponential in width.

## Detecting a toggle at distance L

Take vertices \(1,\ldots,m\) with a permanent pebble at 0.
A toggle at x adds or removes a pebble and requires a pebble at
\(x-1\). Define the following operation on a configuration.
For \(d=1,\ldots,L\), simultaneously delete all nonpermanent
pebbles whose distance to the nearest pebble strictly to the
left is at most d, using distances **before** the round. The
survivors just before round d have gaps at least d.

**Lemma.** Suppose a single legal toggle at x changes the set
left after round L. In the configuration with x present,
start with \([x-1,x]\). One can repeatedly extend the interval
to a pebble on either side, increasing its length by at most
its current length on each extension, until its length exceeds
L. Here length is right endpoint minus left endpoint. The
permanent pebble can be used.

Apply pruning to both configurations. Their surviving sets
differ at every round, since identical sets stay identical.
Maintain an interval \([a,b]\) containing all differences in
\((a,b]\), with a surviving in both. Its endpoints are original
pebbles of the larger configuration. Only the left endpoint
must still be present. The initial interval works. Just before
round d its length is at least d, by comparing a with a
surviving difference in one of the sets.

* If any difference after the round is right of b, extend b to
  the rightmost such y. It was present in both and its deletion
  required a pebble within d to the left in just one set. That
  pebble was a difference, so \(y-b\le d\).
* The sets agree through a. If a disappears, follow its
  successive predecessors in the pre-round set to the left,
  extending the interval at each step, until reaching the first
  survivor. Each predecessor gap crossed is at most d, since
  the pebble just to its right was deleted. Vertex zero always
  survives.

Every extension adds at most d, and the invariant is restored.
After the final round the same spacing argument gives length
at least \(L+1\), proving the lemma.

The factor two on a single extension is attainable even at many
successive scales. Toggle 1 in \(\{0,2,4,8,\ldots,2^k\}\).
After pruning through \(L=2^k-1\) there is still a difference at
\(2^k\). At each power of two the difference moves to twice that
position, since the current differing pebble and its next
neighbor disappear together in one set. Reaching length greater
than L from \([0,1]\) requires each doubling in this example.
This only concerns the abstract game.

## Extracting separated maxima

Use the [maximum positions](mass-kernel-rank.md#two-simultaneous-maxima)
\(M_i\) of particles numbered 1 through w on the outputs of a
witness, translated so \(M_1=0\). The increments are zero or one.
At each rank i with increment one, mark a pebble when its
position is \(M_i\). Within a run of such ranks the individual
gates, in increasing rank order, obey the toggle condition.
Indeed entering or leaving \(M_i\) requires the preceding rank
already updated to \(M_i-1=M_{i-1}\). We may give the first rank
of any subinterval a permanent predecessor.

Any pebbles in a configuration during a sweep give simultaneous
maxima on that sweep's output, each shifted back by at most one
rank. An unprocessed pebble that will be toggled off uses the
already updated predecessor at the time of its toggle. All
other pebbles are themselves maxima on the output. This argument
concerns sweeps **between** the witness outputs. The artificial
permanent pebble will be discarded.

Put \(v=\log w\) and take w sufficiently large. If
\(w-1-M_w\ge v^3\), the occupied span is at most \(w-v^3\)
and the [span count](mass-kernel-rank.md#counting-at-many-simultaneous-maxima)
costs \(O(\alpha^w e^{-c v^3})\). Otherwise the longest run
of ones has length at least \((w-1-v^3)/(1+v^3)\). Set
\[
     m=\lfloor w/v^5\rfloor,\qquad L=\lfloor m/v^2\rfloor,
     \qquad h_j=v^3(2+1/v)^j .
\]
Let K be the largest j with \(h_j\le L\). In particular
\(K=v/\log 2+O(\log v)\).

We will find an actual output with a selected rank attaining
its maximum, followed by up to K more such selections. For each
\(j=0,\ldots,K-1\), apart from at most one omission, the next
rank extends the interval of the earlier selections on either
side by a gap at least \(h_j/(4v)\).

Partition as much of the run as possible into consecutive
m-rank blocks. There are more than \(2K+1\). If every block
has an initial pebble, use one in every other block from left
to right on the first output. Otherwise take an initially empty
block. Its last vertex must eventually be visited. Stop at
the first such visit, including intermediate configurations.

If pruning through L leaves just the permanent pebble at this
stop, all gaps through m before pruning were at most L. Indeed
a larger gap would protect its right endpoint throughout. Take
the leftmost real pebble and successively the first pebble at
distance at least L to the right of the previous choice. Each
step advances at most \(2L\), so there are at least \(K+1\)
selections. After the possible shifts back one rank their
separations still suffice.

Otherwise some toggle changed the pruned set, since the block
started empty. Use the lemma on this toggle and take x as the
first selection. For each j, look at the first intervals of
length at least \(h_j\) and at least \(h_{j+1}\). The former
has length less than \(2h_j\), so at least one endpoint
extended by at least \(h_j/(2v)\). Select that endpoint of
the latter interval. All earlier selections belong to the
former interval. Omit a selection if it is the artificial
pebble at zero, which can occur at most once. Passing to the
actual output loses at most one in each gap, giving the
claimed separations.

## Counting the selections

At any rank i attaining \(M_i\) the whole suffix is Catalan
after translation, since later maxima increase by at most one
per rank. Split the chosen output at the selected ranks into
overlapping Catalan pieces, including the two ends. Consecutive
pieces share one rank, so the pieces recover the normalized row.
As in the [three-piece count](mass-kernel-rank.md#counting-the-three-pieces),
a piece of a particles costs at most \(C\alpha^a a^{-3/2}\),
also for a partial pair at either end in the sector case.
The total length is \(w+O(K)\).

Supply the first rank and each extension by its direction and
integer gap g from the previous extreme. Each extension creates
one interior piece of length \(g+1\) that no later selection
splits. Summing its denominator over possible gaps costs at most
\[
              \sum_{g\ge h_j/(4v)}(g+1)^{-3/2}
                         \le C\sqrt{v/h_j}.
\]
The omitted index, if any, costs a polynomial factor including
the lost saving. A choice of the last cut and one bit suffice
to replay to the endpoint. If the selected output is earlier,
run the isolated sweep to the next contact at that cut. If it
is the final output use it directly.

Consequently the bound is
\[
   \alpha^w \exp\left(O(v+K\log v)
                     -\tfrac12\sum_{j=0}^{K-1}\log h_j\right).
\]
The sum equals \(3K\log v+\binom K2\log(2+1/v)
 =v^2/(2\log 2)+O(v\log v)\), proving (1).

The [finite checks](test_rank_cover_pruning.py) exercise the
pruning lemma, including exact doublings, simultaneous left
deletions and the conversion to separated selections.
