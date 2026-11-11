# Sharp capped intervals on the canonical orbit

**Theorem.** For every canonical width n>=17 and every b in {1,...,16},
at most B_b consecutive states have all occupancies at most b, where

| b | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B_b | 1 | 3 | 5 | 11 | 13 | 25 | 27 | 29 |

| b | 9 | 10 | 11 | 12 | 13 | 14 | 15 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| B_b | 31 | 127 | 129 | 229 | 231 | 462 | 464 | 466 |

Every bound is attained on the canonical width-seventeen orbit. The
stronger upper bound only needs the *first sixteen* coordinates to be
capped. It holds on the entire known suspension I_16, including its
noncanonical cycles.

Here an interval of length L means its L pre-sweep states are capped;
its endpoint after L sweeps may be the first uncapped state. Thus the
same B_b bounds the first positive cap-exit time of any initially capped
I_16 state. The [implementation](capped_window_bounds.py) computes that
first exit, endpoint and exact terminal-visit count by at most B_b literal
sweeps. It does not construct a long return or a subexponential counter.

This is a temporal consequence of the existing
[sixteen-cell response](section-prefix-recognizer.md), not a new invariant
or a deeper suspension. The preceding
[erodible cap-four classification](capped-erodible-four.md) concerns entire
cycles; it does not by itself bound finite capped intervals. The stronger
canonical suspension promise is what makes the bound here possible.

## 1. Compare every return with its smallest payload

Use the already proved universal section S=(H,0^16,z), H>=17. Its
successive section visits bound a block of H+450 physical sweeps.
Throughout its initial H-1 expansion states the first sixteen cells
have head H,H-1,...,2 and only zeros or ones elsewhere. The rest of the
block consists of

    P_0,...,P_435, F_0(c),...,F_14(c),       c>=1,

where P_t=A_16^t(1^16) is independent of the tail and every F_j is the
known affine response. The next state is F_15(c)=(c+16,0^15), with the
seventeenth coordinate zero: the next section visit.

Fix b<=16. Both bounding section states exceed b. In the initial
expansion, exactly the last b-1 states have their first sixteen entries
capped by b. The length of the earlier bad part can depend on H, but
cannot affect any capped run. All affine coefficients of c in F_j are
nonnegative. Consequently

    F_j(c) coordinatewise >= F_j(1),    c>=1.

Increasing the unknown payload can only remove good response states.
Every capped run in every section block is therefore bounded by the
longest true run in the finite comparison word

    True^(b-1),
    [max P_t <= b] for t=0,...,435,
    [max F_j(1) <= b] for j=0,...,14.                    (1)

Section states separate the blocks, so runs cannot join across them.
This proves an all-width, all-time upper bound without constructing any
queried-width orbit or assuming a bound on its period.

For n=17 the tail has one cell. Its absorbed payload is always c=1,
and H=17. Thus the comparison word is realized exactly, with the bad
initial expansion states omitted. The seventeenth occupancy is at most
one, so it introduces no further cap failures. Every computed bound is
therefore sharp on that single canonical cycle.

Evaluating (1) gives the table. The calculation reuses the finite
integer/affine prefix certificate, which verifies its gate branches for
every c>=1. Its construction performs 435 autonomous sweeps, in addition
to the dependency certificate's 435 isolated sweeps and thirty affine
response updates. Those are fixed proof costs, not free supplied histories.

## 2. An independent local bound at cap three

There are two smaller statements that do not require I_16. On any
Catalan orbit with chi=0 and width at least six, a globally cap-three
interval has length at most fifteen. If chi=eta=0 and width is at least
four, the bound improves to five. Hence the five-sweep bound applies to
canonical widths four and above, including those below seventeen.

For the first statement, enumerate all cap-three six-cell prefixes with
nonnegative prefix surplus and chi=0. For the second, use four cells and
both colors zero. Include each transition produced by every old right
neighbour in {0,1,2,3}. At the physical endpoint a fictitious zero gives
the same Catalan sweep. The known color invariants ensure that every
actual capped interval projects to a path in the corresponding graph.

Both graphs are acyclic. Their exact sizes and longest path lengths,
counted in vertices, are:

| Promise | Cells | Vertices | Edges | Longest path |
| --- | ---: | ---: | ---: | ---: |
| chi=0 | 6 | 944 | 981 | 15 |
| chi=eta=0 | 4 | 15 | 16 | 5 |

A certificate assigns each vertex its longest remaining path length.
Every edge strictly decreases that positive integer rank. Exhaustive
edge checking therefore proves the bound for every compatible path,
including paths with arbitrary choices of the unseen neighbour.

The actual erodible state (3,1,0,1,1,0) has fifteen capped states before
escaping, and (3,1,0,0) on the canonical width-four cycle has five.
Thus both local bounds are sharp. The first witness has eta=1; erodibility
alone must not be substituted for the joint-color or I_16 promises.

## 3. Consequence for a proposed low-occupancy accelerator

Suppose a counter partitions a canonical lap into ordinary single steps
and jumps whose every pre-sweep state has its first sixteen occupancies
at most sixteen. Each piece has duration at most 466. With Q pieces,

    p_n <= 466 Q,                  n>=17.                (2)

This holds even with free discovery and perfect evaluation of all such
jumps. Allowing different caps up to sixteen does not change the bound.
Thus this interface alone can save only a constant factor in the number
of source time steps. No exponential growth assumption about p_n is used.

There is also a direct event-count form. Let E_b count states on the
canonical cycle whose first sixteen entries have maximum greater than b.
The E_b gaps between such states each contain at most B_b capped states,
so

    E_b >= ceil(p_n/(B_b+1)).                            (3)

In particular E_16>=ceil(p_n/467). A method which processes every such
high-occupancy state literally pays at least that many source steps,
however it handles the intervening capped states. These events cannot
be treated as an asymptotically sparse exception to a cap-sixteen bulk.
At n=17, E_16=1 and p_17=467, so this density bound is sharp too.

This does not bound jumps allowing larger occupancies, blocks elsewhere
in the state, symbolic parameterized pistons, or transformations that do
not cover one contiguous temporal interval per step. It also does not
prove that p_n grows exponentially. A useful successor must handle the
large-occupancy events or obtain a different nonliteral clock.

## 4. Verification and research decision

The [independent audit](capped_window_audit.py) and
[saved results](results/capped-window-bounds.json) check:

* Every vertex and edge in both local color graphs, using separate color
  formulas and the scalar sweep implementation. Each positive rank
  decreases on every edge. Actual trajectories attain ranks fifteen
  and five before their first cap violation.
* A complete 467-sweep canonical width-seventeen orbit. Distances between
  uncapped phases independently recover all sixteen window bounds and
  provide an actual sharp starting state for each one.
* Exact first-exit endpoints, times and terminal counts at every phase
  of that orbit and every cap, for 7,472 query controls.
* The entire autonomous/response prefix through the next section on all
  64 Catalan tails of widths one through five. This adds 1,024 first-exit
  queries with independent full-state reference histories.

Fresh reference work is 33,187 sweeps and 592,404 gates. The first-exit
queries themselves use 630,199 literal sweeps and 10,555,238 gates. The
fixed response and recognizer table construction is identified separately;
none of these counters describes a fast canonical period algorithm.

Five tests include corrupted graph edges and ranks, the nonnegative
affine coefficients that justify comparison for every positive payload,
exact observations, invalid inputs, a nonerodible silent wave, and the
erodible width-twenty cap-four cycle outside I_16. Thus erodibility alone
is explicitly not promoted to the stronger suspension promise.

```sh
python -m unittest test_capped_window_bounds -v
python capped_window_audit.py
```

The result closes the proposed whole-state low-cap shortcut through cap
sixteen. It uses existing structural information to prove a new temporal
bound; it does not improve the invariant filter. Further constructive
work must cross the high-occupancy events with nonliteral transformations,
or operate on internal blocks with separately justified boundaries.
The general subexponential counting objective remains open.
