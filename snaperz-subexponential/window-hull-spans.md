# Exact finite minimum spans for sound canonical window filters

**Finding.** Even the strongest sound consecutive-window filters require
long spans in the audited canonical orbits. At width 27 the exact minimum
is 25; at width 40 it is 34; at width 50 it is 45; at width 69 it is 65.
The width-27, width-40, and width-69 lower bounds also hold with the combined erodible and sixteen-zero
suspension promise. These are exact finite results, **not an asymptotic
linear-span theorem**.

The [mass-sensitive complexity bound](mass-bounded-filter-complexity.md)
makes static span w=o(n) sufficient for a subexponential counter if such
canonical representations exist. The finite results warn against assuming
that promise from good random-negative accuracy. They do not disprove it.

## 1. Test the strongest member of the whole window family

For an explicitly supplied positive set P subset C_n, put

    T_i = {x[i:i+w] : x in P},
    B_w(P) = {x in C_n : x[i:i+w] in T_i for every i}.

Every position-dependent sound filter on window i must accept T_i.
Therefore B_w(P) is contained in the accepted set of every conjunction
of individually sound filters whose scopes fit into spans at most w.
Conversely, the displayed tables themselves are allowed filters. Hence

    P is w-window representable iff |B_w(P)|=|P|.                  (1)

The hulls decrease with w, because every shorter window lies inside a
longer one. This permits an exact binary search for the minimum span.
At w=n the hull is P itself.

A foreign member of B_w(P) is a blind spot for every such individually
sound test. Randomly selecting or adaptively chaining those tests cannot
reject it. This statement does not cover an algorithm that combines
observations into a new predicate on widely separated cells, or permits
false negatives. Those are larger representation classes.

For P=O_n, this is also the exact threshold for the root-seeded static
constructor: its least invariant represented domain equals O_n precisely
when O_n is window representable. The audit uses completed positive laps
to diagnose that threshold; it does not accelerate their construction.

## 2. Exact counting and negative extraction

[window_hull_span.py](window_hull_span.py) counts the hull without
enumerating its members. Read allowed windows from left to right and
retain only

    (last w-1 cells, prefix mass).

Require each new prefix mass to be at least its length and at most n;
at the end it must equal n. Each full word has exactly one path, so
ordinary path counts give the hull size and terminal-one count.
The implementation streams projected tables one layer at a time.

For m supplied positives, there are at most m distinct overlap words
at a layer and n+1 masses. Transition candidates and input validation
give a polynomial bound in n and m. This is a supplied-set diagnostic,
not a bound independent of p_n. Its work counters charge validation,
projection rows, and DP transition trials; tuple handling and auxiliary
scans contribute additional polynomial cost. Work caps are per call,
and never yield a claimed minimum.

To extract a false positive, a second DP counts completions from each
mass/overlap node. Select a prefix whose accepted-completion count exceeds
the number of supplied positives sharing that prefix. This gap persists
down at least one branch until a nonpositive full word is reached.
No random search or negative distribution is used.

Each saved witness includes a canonical phase matching every one of its
windows. Its absence from the complete canonical lap certifies that it
is foreign. Erasure and section normalization are checked independently
with their own work accounting.

## 3. Results and promise-preserving witnesses

Selected completed results:

| n | Canonical period | Exact minimum static span | Same minimum certified with erodibility and I_16 |
|---:|---:|---:|:---|
| 13 | 129 | 11 | I_16 is not applicable |
| 19 | 936 | 17 | yes |
| 21 | 1874 | 19 | yes |
| 27 | 5634 | 25 | yes |
| 32 | 6590 | 29 | yes |
| 34 | 8920 | 26 | yes |
| 35 | 201661 | 33 | yes |
| 37 | 386156 | 35 | yes |
| 39 | 705972 | 36 | yes |
| 40 | 21606 | 34 | yes |
| 50 | 439822 | 45 | not established by the selected witness |
| 69 | 1125011 | 65 | yes |

The promise statement follows without enumerating the promised hull.
At span w_min-1 the saved foreign state belongs to E_n intersect I_16,
so it proves the lower bound on that promised domain. At span w_min the
full Catalan hull is already exactly O_n, proving the matching upper bound.
A witness failing either promise gives no conclusion about the minimum
on that restricted domain.

At width 69 the span-64 hull has 1,125,013 states, exactly two more
than the canonical orbit. Its selected witness erases after 264,696
literal steps and is inside I_16. At width 50 the span-44 hull likewise
has exactly two foreign states, but the selected witness has a permanent
erasure core of width fifty. Both selected witnesses pass I_16. The
first 100,000-state erasure checks were inconclusive; constant-space
Brent cycle detection resolves them with separately recorded work.

For a small explicit example, at n=13 the sole foreign state in the
span-ten hull is

    (8,1,0,0,0,0,0,0,0,2,0,1,1).

Its four length-ten windows match canonical phases 99, 67, 35, and 35
(root at phase zero), while the whole state is absent from the 129-state
orbit. It erases in thirty steps. Thus inspecting each large local piece
separately loses a correlation that the exact canonical set retains.

## 4. Verification, reproduction, and limits

Run the finite audit with:

```sh
python window_hull_span_audit.py --output results/window-hull-spans.json
```

All 42 default widths (1 through 40, then 50 and 69) complete. The
reference laps cost 3,147,972 sweeps and 154,699,956 local gates. These
costs are explicitly paid; the analysis is not a faster counter. At
22 widths the selected witness proves the same minimum under the
combined erodible and I_16 promise. The result records
the positive-lap cost, every queried span, adjacent successful/failing
counts, witness phase matches, promise checks, and source hashes.
Caps are reported explicitly. The tests compare counts and negative
extraction against independent full Catalan enumeration for random
positive sets through width seven, exercise byte/tuple storage and caps,
and check the width-thirteen witness. The constant-space erasure check
is compared with independent full-graph classification on every Catalan
state through width seven. All 27 focused tests across the new and
affected constructor modules pass.

The audit supplies no infinite family with span Omega(n), no lower bound
against arbitrary distant-coordinate filters, and no lower bound on
scalar counting. The next structural question is whether these endpoint
correlations extend to an infinite family, or whether different global
features admit a countable canonical representation of sublinear size.
