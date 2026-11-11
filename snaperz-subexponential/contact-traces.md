# Recursive contact traces: exact closure, higher measured cost

The [faithful contact observer](contact-observer.md) can be used inside
the recursive return engine. It is no longer necessary to retain the
deletion-event array of every initial balanced prefix. A shared contact
word supports exact next-hit queries, and ordinary powers, proper-prefix
completion jumps, and erasure codes construct such words recursively.

This is a completed representation experiment, **not a faster counter**.
On every completed paired control it performs exactly the same scalar
sweeps and recursive scheduling calls as the previous
[erasure-profile engine](erasure-profiles.md). It retains fewer explicit
event coordinates but adds contact-word construction and query costs.
All three saved hard codes complete; their selected operation count
increases from 58,906,834 to 67,656,386. Both width-69 counters still cap.
There is no subexponential bound and no general compression lower bound.

## Word semantics and queries

A trace of duration h records contacts of the post-step states at times
1,...,h. Bit k-1 means that the length-k prefix is balanced. Cut zero is
implicit and always present. For an erasing trace, cuts beyond the
surviving width are zero.

For an initially balanced marker of length k, start with elapsed time
zero. Find the first trace index i at least elapsed with contact at cut
k-1, emit time i+1, set elapsed=i+1, and decrement k. Stop on a missing
contact, an exhausted time interval, or k=0. This is exactly the marker
recurrence proved in the contact-observer note. There are at most k
successful next-hit queries. The queries themselves have a charged cost;
this statement does not make them constant-time operations.

[contact_trace.py](contact_trace.py) implements constant words, temporal
concatenation, repetition, time slices, restriction to lower cuts, spatial
shifts, and independent spatial products. A node stores its duration and
the exact union of its contact bits. Next-hit and range-union queries use
iterative traversals. They skip absent cuts using that union. Repetition
queries inspect the first partial copy and at most the following copy;
they never traverse all copies of a long repetition.

Concatenations use balanced ropes. This controls the height of the
concatenation skeleton, **not** the full depth through slices and spatial
products. Nodes are interned using weak references so unused intermediate
rope nodes can be reclaimed. The audit charges all created nodes, not
only those still live. Large powers with clock 10^50+13 are exact controls
for repetition handling, not evidence that hard canonical histories have
short representations.

The word algebra alone does not certify a physical history. The
[unrealizable contact examples](contact-observer.md) still apply. Physical
validity here follows from the recursive construction below.

## Exact recursive construction

Let x=u||z have a proper balanced prefix u of width k, with erasure
events d_1,...,d_k and erasure time H. At time t before completion the
ordinary state decomposes as

```
A^t(x) = G^t(u) || z(t).
```

The left factor is balanced. Between prefix deletions, z evolves by
ordinary sweeps. At a deletion, the driven suffix is updated by
`z <- A(1 || z)`. These are the previously proved prefix-completion
identities; the new construction retains their contact words as well
as their endpoints and terminal counts.

For each interval without an arrival, take the corresponding time slice
of the prefix's erasure trace and the recursively constructed ordinary
power trace of the suffix. If the current prefix width is r, their
spatial product has row

```
left_contacts | (right_contacts << r).
```

At an arrival, r decreases by one, and the right trace row comes from
the explicitly paid sweep of `1 || z`. Concatenating these pieces gives
all contacts of the full ordinary trajectory, including cuts that were
not balanced initially. The argument holds for truncated jumps too.
If a prefix is certified silent, its power and the suffix power instead
form an independent product at a fixed cut.

To construct an erasure code, query the full marker on each ordinary
piece. After j deletions, restrict the row to the first n-j bits. This
gives the exact erasing trace because the surviving eroder is that
prefix of the ordinary state. Concatenate the erasing pieces and retain
only the full source's event list. Other balanced prefixes' event lists
remain recoverable by next-hit queries when needed. A cached complete
code supplies both its erasing trace and its full-source events.

An ordinary power stores its accumulated contact trace. When its macro
state repeats, a time slice extracts the already constructed loop word.
Repeat that word, multiply its elapsed time and terminal visits, and
continue with the remainder. No list of all loop edge profiles is needed.

Every recursive code or power request made by a proper-prefix jump has
smaller width. The final arrival may use a scalar sweep at the original
width. Scalar moves, cached complete codes, discovered loops and certified
silent splits are the same base cases as before. Induction on width,
then on the constructed pieces, proves the endpoints, contacts, clocks
and visit counts. The existing shield and cycle arguments ensure exact
termination or an explicit resource-cap result.

### Schedule preservation

For fixed input, cut policy and power-cache setting, the contact and
eager-profile engines make the same code and power requests and the same
literal sweeps, provided neither is interrupted by a cap. Their scheduling
decisions depend only on current states, horizons, full-prefix deletion
times and shield certificates. The two representations give the same
values for each of these quantities. Induction over the recursive call
order therefore gives the same subsequent decisions.

Consequently this replacement can change per-query accounting and
storage, but it cannot by itself reduce scalar-sweep construction work.
Different record representations can reach a cap at different points;
the equality claim does not compare the partial work of differently
capped runs. This is a limitation of this replacement, not a lower bound
on contact representations or on canonical counting.

## Implementation and checks

- [contact_trace_counter.py](contact_trace_counter.py) implements the
  complete cold counter and recursive code/power queries.
- [test_contact_trace.py](test_contact_trace.py) checks word operations,
  next hits, huge repetitions, erasure cropping, balanced concatenation,
  weak interning and node caps.
- [test_contact_trace_counter.py](test_contact_trace_counter.py) checks
  literal contact rows, all marker events, complete and truncated jumps,
  shield witnesses, huge powers, cold canonical counts, and cap cleanup.
- [contact_trace_audit.py](contact_trace_audit.py) produces the saved
  [audit](results/contact-traces.json), including source and fixture hashes.

Nine new tests pass; 40 tests pass with the profile, observer, lattice,
completion and periodic-contact suites. The audit covers every one of
the 2,055 states through width eight under each cut policy. Per policy,
it checks 870 complete erasure codes, 1,185 shield certificates, and
8,220 ordinary powers with horizons 0, 1, 7 and 31. It compares every
contact row of those finite traces against independent literal sweeps,
as well as the endpoints, visits and marker events.

There are 35 cold canonical attempts: widths 1 through 30, 35, 50 and
69 with the largest-cut policy, plus widths 50 and 69 with the near-half
policy. All 33 completed counters agree with saved exact fixtures and
fresh scalar laps. The three hard erasure codes agree with both their
fixtures and fresh scalar erasure runs; additional contact samples check
their trace interiors and deletion boundaries. The independently charged
reference work totals 2,838,985 sweeps and 102,263,815 local gates.

All completed paired controls agree with the old engine on scalar
sweeps and gates, code/power calls, completion jumps, shield splits,
arrival/scalar sweep counts, and loop-skipped clock.

## Construction cost

The shared caps are 2,000,000 literal sweeps, 300,000,000 selected
operations and 200,000 retained record references per engine. The new
engine additionally caps live trace nodes at 500,000. These are execution
guards, not complete bit-work or resident-memory bounds. A capped counter
returns no period. Selected work charges scalar gates, coordinate scans,
cache keys, trace interning, node creation and query traversal, among
other operations. The maximum mask and clock bit sizes are also recorded.

| Canonical input | Status | Scalar sweeps | Old selected work | Contact selected work | Nodes created / peak live |
|---|---|---:|---:|---:|---:|
| 25, largest cut | complete | 2,399 | 99,806 | 181,930 | 12,363 / 5,520 |
| 35, largest cut | complete | 217,665 | 15,533,493 | 19,749,611 | 926,837 / 108,715 |
| 50, largest cut | complete | 471,400 | 55,468,332 | 63,833,783 | 1,671,020 / 103,682 |
| 50, near-half cut | complete | 427,017 | 52,564,732 | 59,856,654 | 1,472,884 / 35,926 |
| 69, largest cut | node cap | 1,190,228 | incomparable partial run | 164,324,440 | 4,617,660 / 500,000 |
| 69, near-half cut | record cap | 1,536,771 | incomparable partial run | 286,422,132 | 7,643,094 / 98,163 |

The width-69 outer completed clocks are respectively 68 and 439,841.
Neither supplies a completed period. The largest-cut trace depth reaches
908; the near-half variant reaches 94. Reducing that depth does not
resolve the total construction cost.

| Hard source width | Erasure time | Scalar sweeps | Old selected work | Contact selected work | Nodes created / peak live |
|---:|---:|---:|---:|---:|---:|
| 50 | 366,482 | 353,054 | 46,282,657 | 52,772,188 | 1,340,395 / 41,033 |
| 42 | 73,100 | 64,232 | 6,377,937 | 7,527,091 | 243,304 / 20,958 |
| 48 | 70,968 | 62,324 | 6,246,240 | 7,357,107 | 234,425 / 17,822 |

Across these hard codes, explicitly stored event coordinates fall from
22,264 to 5,808. That does not establish a memory saving: the new trace
nodes, keys and references must also be stored. Construction creates
1,818,124 trace nodes in total, and selected work increases about 14.9%.
The three huge-power controls still require respectively 12, 14 and 10
literal sweeps; they create 29, 40 and 21 nodes and use 167-bit clocks.

Single-run wall times are diagnostic. For example, the new width-50
largest-cut counter takes about 10.25 seconds here, against 4.14 seconds
in the saved previous run. Those are not controlled benchmarks. The
charged work comparison already gives no reason to claim a speedup.

## Research decision

Retain the exact contact-word implementation as a tool, and close this
direct eager-to-lazy replacement as a speedup attempt on the tested
workloads. Do not raise caps or tune interning as the main next step.
A renewed contact-based counting proposal needs a way to construct a
long physical trace with fewer underlying recursive requests or sweeps.

The contact-lattice conjecture remains an independent mathematical
detour: understanding the residual lattice on nonprime erodible cycles
could prove that period is at least width for the entire erodible class.
The previous ordinary-projection shortcut already fails, and necessary
binary contact rules admit phantoms. A new argument there must preserve
physical consistency. Such a theorem would be worthwhile without being
presented as a fast-counter result.
