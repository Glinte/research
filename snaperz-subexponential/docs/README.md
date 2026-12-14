# Research guide

[Project and quick start](../README.md) · [Problem statement](../review/problem.md) · [Current results](../counting-results.md) · [All topics](topics/README.md)

Several approaches bound the work of finding a period from n.

The [phase table](../phase-rows.md) assigns each state its first
visit time. The algorithm learns these times and chooses a grouping
of the cells and a sweep order that minimize the largest table width.
The [data](../phase-rows.md#measurements-by-literal-enumeration) show
the benefit of grouping neighboring cells and the smaller gains from
changing the gate order.

The [local history counter](../local-history.md) needs only a bound on
individual sites. Count the different length-k substrings of one site's
occupancy history over a lap, excluding the root. Divide by k and take
the largest ratio over all sites and lengths, with a minimum of one.
The cost is polynomial in n and this ratio D, including discovery of
the histories. The [measurements](../local-history-measure.md) show
why bounding the head alone leaves important cases out.
The [support reflection](../support-mirror.md) and
[binary projections](../carry-return-gaps.md#constant-alphabet-including-the-gain-clocks)
give sufficient conditions on simpler words at each edge. The
[pattern counter](../carry-return-patterns.md) keeps a separate
binary word for each observed pattern in each window.

The [particle visit counter](../rank-history.md) instead follows each
particle separately at each position. Matching the lengths of waits
and excursions checks that the visits agree in physical time.
The [sampled version](../carry-return-stars.md) can split these
histories further by recording information about nearby particles.

The [rank merge counter](../rank-merge.md) gives a sufficient
condition for small D. For every interval in which a particle
range stays isolated, find the first tick by which all its internal cuts
have had a contact, if one exists. Record the positions then, shift the
first position to zero and count each list once across all ranges.
Call this count `J(n)`. The counter takes at most
`poly(n) (1 + J(n))` bit operations, including construction. A growth
bound on the full range alone leaves the smaller ranges open.
The [forest of first occurrences](../rank-gap-forest.md) gives
an equivalent growth question. How many different histories can
one tree exhibit when all branches must split at common particle
cuts, sites and time scales? The [spatial test](../rank-gap-density.md)
asks which particle gaps can vary independently on one lap.
The [current estimate](../mass-kernel-rank.md#a-uniform-upper-bound-for-first-cover-endpoints)
saves a factor of exp(Omega(log² n)) over the exponential sector bound.

The [last particle formula](../peak-gap-moments.md#an-exact-coefficient-for-the-packed-period-and-the-pulse-bit)
expresses the period as a coefficient of a polynomial in the width
variable. Its observation window can still be as long as a lap.
The [local entropy bound](../mass-kernel-launch.md#critical-geometric-occupancies)
concerns a random initial row and leaves the packed start open.

The [marked pull counter](../mass-kernel-blocks.md) counts a different
set of subrows with no restriction on the right exterior. Its recursion
can stop a smaller computation as soon as the cost of using its result
would exceed the available time.

The [turn counter](../terminal-turns.md) reduces a cycle to moves between
[marks](../terminal-section.md). Each move of the second matching has a
[unique atom](../terminal-atoms.md) obtained by removing two independent
parts. A [word of atoms](../terminal-word-series.md) can have several
smallest realizations. The [last prime cut](../terminal-profile.md)
determines both used codes at each move. The [table counter](../terminal-table.md)
reuses whole passages of moves and bounds its work by counting
shortened starts on one lap. [Silent sites](../terminal-barrier.md)
give a stronger shortening rule. The [aligned counter](../terminal-aligned.md)
can use every available removal, even when a test ends early.

The [deletion polynomials](../erasure-polynomials.md) count
short observations over **all** starting rows. They also give
an [exact growth threshold](../erasure-law.md) for the full atom
alphabet and [counts for prescribed cut motion](../terminal-cut-series.md).

## Where to start

| Question | Read first | What to check |
| --- | --- | --- |
| How are pulses related to the ordinary period? | [Definition and small fingerprints](../review/problem.md) | Compare [the scalar sweep](../snaperz.py) with [measured pulses](../data/README.md). |
| How can I count a particular length? | [Packed layers](../layer-clock.md) | The executable reports completion, period, midpoint bit and pulses. |
| Can short site periods hide a long lap? | [Recovering the joint period](../site-periods.md) | [Interacting examples](../local-history-spectrum.md) exhibit exponential periods. At the packed start the head has the full period. |
| Can we skip part of a lap? | [Free cuts and recursive counting](../rank-cover.md) | The cost includes constructing the recursive searches. [Repeated covers](../rank-release-images.md) and [one sequence per isolated interval](../rank-cover-chains.md) identify a remaining growth bound. |
| What other recurrences are available? | [Wall stacks](../wall-stacks.md) and [terminal queries](../terminal-recursion-bound.md) | The count of distinct lower-level queries matters even when the outer loop is small. |
| What has a subexponential proof? | [Separated carries](../colex-carries.md) | The hypothesis limits consecutive corrections. [The actual sweep](../colex-seams.md) still requires a long run. |

## Find an experiment

The [topic catalog](topics/README.md) links individual proofs to related
programs, tests, audit scripts and data. For a known file, search the
catalog from the project directory.

```sh
rg -n 'rank_merge|rank-merge' docs/topics
```

- [Pulse lifts](notes/pulses/pulse-lift.md) connect the sweep to corner
  equations. [Increasing-rank jumps](notes/pulses/pulse-lift-jumps.md)
  reduce a lap to queries on fewer particles.
- [Return programs](notes/returns/return-program-search.md) explore
  shorter descriptions of a return map. The [clock invariant](notes/returns/return-clock-lattice.md)
  rules out one family of weighted programs on all reduced inputs.
  Its hypotheses matter for the single packed orbit.

## Evidence and history

- [Review packet](../review/README.md) gives the finite system, selected
  proofs, qualifications and a standalone checker.
- [Saved results](../results/) and [certificates](../certificates/) include
  outputs and witnesses. Separate a complete lap from a capped computation
  when interpreting these files.
- [Original ledger](../notes.md) records rounds 1–34. Read its
  [later corrections](../review/ledger-reconciliation.md) alongside it.
- [Research log](history/research-log.md) preserves the earlier project
  overview and experiment reports. [Earlier priorities](history/priorities.md)
  records why different approaches were pursued or set aside. Both are
  historical snapshots. Follow [the current results](../counting-results.md)
  for conclusions about the general problem.

Run commands in the [project directory](../README.md) unless a note specifies
a different working directory. Many audit programs hash their inputs by
relative path, including proofs and test sources.

## Maintain the catalog

New notes can live in the project directory or under `docs/notes/`.
Use a unique filename. After staging or committing a result, run

```sh
python3 docs/catalog.py --check
python3 docs/catalog.py --write
```

The [builder](catalog.py) reads Git-tracked files, reports missing local
link targets and flags unassigned files or stale pages. It matches each
program, test, audit and data file to a note by name or by references in
the prose. Use [the topic list](topics.toml) to set the reading order
or assign nonstandard file names. Review and commit changed pages under
`docs/topics/` with the research. The builder leaves obsolete pages in
place for review.
