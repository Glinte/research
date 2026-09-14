# Direct counting attempt: memoized space–time blocks

**Outcome: the complete counter works, but this representation fails the
required asymptotic test.** It necessarily makes Omega(p_n/n) distinct
block queries. It therefore cannot separate exponential orbit length from
subexponential computation. No general lower bound for Snaperz follows.

The implementation is [spacetime_counter.py](spacetime_counter.py); the
reproducible measurements are [here](results/spacetime-counting.jsonl).
The 91 focused tests pass. This is a failed counting candidate, not a
solution of the counting problem or a new primary structural milestone.

The target remains the exact physical count

    T_n = (1 + epsilon_n) p_n - n + 1

from n alone in exp(o(n)) bit operations. The carrier-front results do
not currently contribute a running-time bound and are not the primary
target of this attempt.

## Implemented mechanism

1. Conjugate the sequential gate sweep to even gates followed by odd
   gates, using only gates that fix R_n. The canonical period is then
   the return time of the same root in a radius-one cellular automaton
   on pairs of coordinates.
2. Recognize the root by a single marked coordinate: mass conservation
   makes x_0=n equivalent to x=R_n.
3. Memoize overlapping space–time blocks, retaining their output and
   the first two marked return times. The time summaries compose without
   listing the intervening configurations.
4. Double the time horizon until the second return is found. Evaluate
   the midpoint by the same block recursion, undo the conjugacy, and
   recover epsilon_n and T_n.

This implements the whole counting task, including the midpoint bit.
It does not assume an unimplemented fast-forwarding oracle.

The approach is an adaptation of the established cellular-automaton
memoization method, rather than a newly invented general algorithm;
see Gosper, [*Exploiting regularities in large cellular spaces*](https://doi.org/10.1016/0167-2789(84)90251-3),
Physica D 10 (1984), 75–80. The Snaperz conjugacy, marked observations,
and limitation below are derived here.

## 1. Conjugacy preserving the root

Write a gate word in execution order. Start with

    0, 1, ..., n-2.

For each cutoff c=2,4,6,...,c<=n-2, move gates

    n-2, n-3, ..., c

from the end to the beginning, commuting past disjoint gates when needed.
Each selected gate is a sink: both of its neighboring gates precede it.
After this descending pass, the only changed relative order between
neighboring indices is the pair c-1,c. Inductively the next pass has
the same property. The final neighboring orders put every even gate
before its odd neighbors. Disjoint gates commute, so this word is the
even layer followed by the odd layer, B_n.

Moving a final G_i to the front conjugates the current map by G_i^-1.
Let H_n be the corresponding product of inverse gates, in the order
performed. Then

    B_n = H_n A_n H_n^-1.

Every moved gate has i>=2, hence fixes R_n. Thus H_n(R_n)=R_n and the
canonical B_n period is exactly p_n. Undo H_n at a B_n midpoint to obtain
the physical midpoint test for A_n. The construction uses O(n^2) gates.

## 2. Local evolution and a local return marker

Group coordinates into pairs (x_0,x_1),(x_2,x_3),... and pad the outside
with immovable walls. For odd n the final pair is (x_(n-1),wall). A gate
incident to a wall is the identity.

Apply G inside each pair. Next apply G between the right coordinate of
each pair and the left coordinate of the next. The new contents of one
pair depend only on that pair and its two neighbors: a radius-one rule.
This exactly implements B_n on the finite line.

Keep one stationary marker at pair zero. At every complete sweep,

    its first coordinate equals n  <=>  the whole state is R_n,

because coordinates are nonnegative and their total mass is n. The root
can therefore be recognized inside a local space–time block, despite
being a global configuration.

## 3. Blocks with exact time summaries

A binary node of level l describes 2^l consecutive pairs. A query (node,k),
with 0<=k<=l-2, returns its middle half after 2^k B_n sweeps, together with:

- the number of marked root visits in that middle half during [0,2^k);
- the first two such time offsets, when present.

The interval is half open: a visit at its final time belongs to the next
interval. The marker stays at its original spatial location.

For l=2,k=0, two local updates give the middle two pairs. The observations
refer to the input at time zero. For a maximal query k=l-2, evolve three
overlapping half-width inputs for half the time. Their quarter-width
outputs are disjoint and consecutive. Join the first two and last two
outputs, then evolve these two intermediate inputs for the other half.
Their outputs are exactly the requested middle half.

There is at most one marker. If it is inside the requested middle half,
exactly one first-stage output and one second-stage output contain it.
Add their visit counts, shift the second-stage offsets by 2^(k-1), and
keep the earliest two offsets. If the marker is outside, discard all
observations. For a shorter horizon, one recursive stage suffices; crop
its outer outputs in half and apply the same marker rule. These facts
prove both the spatial recursion and its observation summaries by induction.

Identical nodes and identical queries are shared. Entirely mass-free
input blocks stay mass-free within their light cones and need no descent.

Starting at R_n, query horizons 1,2,4,... until the first two root visits
are present. They are 0 and p_n. Since p_n<C_n+1<4^n, the horizon 4^n
suffices. Binary decomposition of p_n/2 gives the midpoint using the
same query routine. Then apply H_n^-1 and the exact pulse formula.

If Q_n queries and N_n nodes are created, the arithmetic and dictionary
work is polynomial in n and the representation sizes, with O(n)-bit time
offsets. In particular, subexponential representation sizes would have
been sufficient. The next section prevents that conclusion when p_n is
exponential.

## 4. Why exact block reuse is insufficient here

Put m=ceil(n/2) and let d be the smallest power of two at least m. Thus

    m <= d < 2m.

**Claim for this algorithm.** A completed count requires at least

    ceil(p_n/d)

distinct block queries. Consequently its query cost is Omega(p_n/n).

**Proof.** The statement is immediate if p_n<=d. Otherwise, examine a
completed root query whose horizon M is a power of two greater than p_n.
It is a maximal query, since M>=d. Follow the marked output through each
of its two half-time stages. At the scale with horizon d and input width
4d, this gives one marked query at every time jd, 0<=jd<M.

The marker lies in that query's middle half. Its input extends at least
d pairs to the marker's right, and therefore contains all m physical
pairs. It contains the complete B_n state at time jd. A repeated input
node also repeats the marker's position within that node, so it repeats
the absolute configuration, not merely a translated fragment.

The times jd<p_n are distinct phases of the primitive root cycle. Their
input nodes, hence their query keys, are distinct. There are
ceil(p_n/d) such times. A cache hit higher in the recursion does not evade
this requirement: its result was previously obtained by the same child
queries. These marked inputs have positive mass, so the mass-free shortcut
does not apply. This proves the claim.

This argument is specific to exact input-block memoization and this
light-cone recursion. It does **not** rule out arithmetic descriptions
relating different configurations, other counting algorithms, or an
independent subexponential bound on p_n itself. No exponential lower
bound on p_n has been proved here.

## 5. Measurements and reproduction

The benchmark contains 22 lengths from 16 to 50, with a 250,000-query cap
per length. Fifteen counts finish and agree with the independent streaming
counter, including the midpoint bit. Seven hit the query cap; these are
reported as incomplete, with no estimated answer. The scalar baseline
finishes on all 22 inputs.

| n | p_n from the scalar check | Block queries | Block seconds | Scalar seconds |
| --- | ---: | ---: | ---: | ---: |
| 16 | 466 | 1,526 | 0.009 | 0.001 |
| 28 | 7,520 | 12,736 | 0.056 | 0.015 |
| 29 | 11,279 | 42,306 | 0.226 | 0.016 |
| 31 | 115,318 | cap reached | 1.720 | 0.303 |
| 33 | 36,536 | 138,602 | 0.850 | 0.094 |
| 44 | 38,556 | 115,094 | 0.680 | 0.130 |
| 50 | 439,822 | cap reached | 1.648 | 1.679 |

These are single-run timings, not asymptotic estimates. Completed cases
use approximately 1.69–3.79 queries per orbit step. The exact records include
each completed time horizon, node counts, and the separate scalar results.

The tests check the conjugacy on all Catalan states through n=8, legality
of the gate reordering through n=30, arbitrary block evolution and marker
cropping, counts through n=26, random access, budget exhaustion, and an
exact 2^100-time query on the two-cell system. The latter confirms large
time arithmetic and reuse after a small cycle is known; it is not evidence
of a large-n counting improvement.

```sh
.venv/bin/python -m pytest -q test_spacetime_counter.py
.venv/bin/python spacetime_audit.py \
  --lengths 16 21 24 26 28 29 30 31 32 33 34 35 36 37 38 39 40 42 44 46 48 50 \
  --max-queries 250000 --baseline-timeout 3
```

**Decision:** stop this cache representation. Optimizing its implementation
cannot remove the Omega(p_n/n) obstruction. A future proposal must actually
skip between different phases using an additional algebraic mechanism;
ordinary exact block reuse is insufficient. Such a mechanism has not been
constructed. The original subexponential counting objective remains open.

## Novelty check within the repository

The existing ordinary execution-word grammar obstruction and experiments
with powers of complete finite transducers do not already implement this
local, canonical-query block recursion. A space–time block stores a
computed output configuration and an aggregate time summary, rather than
an ordinary concatenation grammar for the complete gate itinerary.
This distinction permits the experiment; it does not establish that the
cache is small.
