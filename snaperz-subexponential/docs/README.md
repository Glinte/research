# Research guide

[Project and quick start](../README.md) · [Problem statement](../review/problem.md) · [Current results](../counting-results.md)

## Where to start

| Question | Read first | What to check |
| --- | --- | --- |
| How are pulses related to the ordinary period? | [Definition and small fingerprints](../review/problem.md) | Compare [the scalar sweep](../snaperz.py) with [measured pulses](../data/README.md). |
| How can I count a particular length? | [Packed layers](../layer-clock.md) | The executable reports completion, period, midpoint bit and pulses. |
| Can we skip part of a lap? | [Free cuts and recursive counting](../rank-cover.md) | The cost includes constructing the recursive searches. [Repeated covers](../rank-release-images.md) and [one sequence per isolated interval](../rank-cover-chains.md) identify a remaining growth bound. |
| What other recurrences are available? | [Wall stacks](../wall-stacks.md) and [terminal queries](../terminal-recursion-bound.md) | The count of distinct lower-level queries matters even when the outer loop is small. |
| What has a subexponential proof? | [Separated carries](../colex-carries.md) | The hypothesis limits consecutive corrections. [The actual sweep](../colex-seams.md) still requires a long run. |

## Related proof series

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
