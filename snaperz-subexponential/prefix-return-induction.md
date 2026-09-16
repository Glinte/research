# An eight-zero canonical return section, and the failed next induction

The reset-history approach yields a uniform canonical invariant, including
arbitrary nonnegative suffixes. It reduces the return state space by eight
coordinates. It does **not** supply a recursively closed family of smaller
maps or a subexponential counting algorithm.

## Exact all-width statement

For every physical width L>=9, every H>=9, and every nonnegative suffix z,
start from

    x=(H,0,0,0,0,0,0,0,0,z).

After exactly eight weighted section returns Q, the state again has this
form, with its new head at least nine. The intermediate section heights
are exactly

    H, 2, 4, 2, 6, 2, 4, 2.

Consequently this is the first return to the displayed section, and its
physical sweep duration is

    H+22.

In the canonical mass=L system the section is in bijection with C_(L-8):

    r=(H-8,z)  <->  (H,0^8,z).

The induced map is an exact permutation of this smaller Catalan state
space, with weight r_0+30. It contains the original canonical root.

## A finite certificate valid for an arbitrary suffix

The proof uses only interval enclosures and the exact Q identity. It
does not infer invariance from experiments. In Q coordinates, track the
first eight entries; a star denotes any nonnegative value, and t+ means
an arbitrary integer at least t. The verified enclosure table is:

| Q returns | First eight section coordinates |
|---:|---|
| 0 | (7+,0,0,0,0,0,0,0) |
| 1 | (0,2,0,2,0,2,0,1+) |
| 2 | (2,0,0,4,0,0,0,1+) |
| 3 | (0,4,0,0,1,1,0,1+) |
| 4 | (4,0,0,0,1,1,0,1+) |
| 5 | (0,2,0,2,1,1,0,1+) |
| 6 | (2,0,0,2,0,3+,0,0) |
| 7 | (0,7+,0,0,0,0,0,0) |
| 8 | (7+,0,0,0,0,0,0,0) |

Every untracked coordinate is unrestricted and nonnegative. The final
enclosure equals the initial one, so induction applies after every eight
Q returns. It gives the canonical invariant for an unbounded number of
returns, rather than only an initial excursion.

### Why the interval rules are sound

For one gate, partition its possible left inputs into 0, 1, and >=2.
Apply the exact gate formula on each nonempty part and take the smallest
interval enclosing each output coordinate. Correlations may be lost,
which can enlarge the answer; no possible trajectory is removed.

At the last tracked coordinate the continuation may be nonempty or
absent. Include both the gate against an unrestricted right occupancy
and the identity action of a terminal cell. Omitting the terminal case
would be wrong: appending zeros can change the original physical sweep.
These rules prove the `prefix_sweep` enclosure for every suffix length,
including the width-nine boundary case.

For a variable injection count u in [a,b], first apply a injections.
Every further injection preserves the maximal prefix known to be
positive: its gates receive one extra unit and send one unit onward.
Retain those intervals and replace the remaining suffix by unrestricted
nonnegative intervals. If the entire tracked prefix is positive, its
last cell might be terminal and can increase; retain only its lower
bound there. This proves `prefix_injections` for all u in the interval,
including an unbounded upper limit.

Substitution into

    Q(u,c,z)=(c,A J^u(0,A z))

now verifies every row of the displayed table using finitely many exact
integer operations. The largest explicit injection lower bound is seven.
This is an all-input proof with a machine-checkable finite calculation;
the tests are additional checks on the enclosure implementation.

The table also proves first return. At the seven intermediate section
endpoints the head is at most six. Strictly inside any Q excursion, the
second physical coordinate is positive. Neither can be in the eight-zero
section with head at least nine.

## Construction and actual cost

`octet_return` implements the induced map by composing eight exact Q
returns, each using the arithmetic injection formula. `octet_at` locates
a physical time inside a block, and `octet_count` computes the primitive
period and midpoint. It counts the eight inner Q constructions per block;
calling the outer block one operation would conceal its work.
The final midpoint access separately records its additional Q calls
(at most seven) and its one `within_return` evaluation.

For the completed canonical cases:

| L | Eight-return blocks | Inner Q constructions for period | Period |
|---:|---:|---:|---:|
| 31 | 3444 | 27552 | 115318 |
| 35 | 6020 | 48160 | 201661 |
| 50 | 13104 | 104832 | 439822 |

The period and midpoint are checked against every physical sweep.
The reduction is exact but leaves the number of inner Q constructions
unchanged. Each outer block has duration <=L+22, so any implementation
that explicitly constructs K outer blocks satisfies p_L<=(L+22)K.

## Two next variants fail

**Apply the original dynamics recursively to the smaller state.** This
would require a proved identification of the induced permutation with
the original sweep, or with an arithmetically manageable family of its
powers. It already fails in reduced dimension three: the induced map
has a two-cycle through its root, while A_3 is a single five-cycle.
Thus it is not any power of A_3. A new, larger family of maps would need
its own composition and size theorem.

**Double the block and zero prefix again.** The natural next candidate,
sixteen Q returns preserving a fifteen-zero root section, fails on the
actual canonical root R_16. Its endpoint is

    (10,0,0,0,0,0,0,0,0,3,1,0,2,0,0,0).

This rules out that proposed extension. It does not rule out every
longer prefix template or a different induction scheme. However,
collecting further fixed-depth sections would still save only fixed
factors without a theorem controlling the evolving reduced maps.
Doubling eight zeros to sixteen instead also fails: after sixteen Q
returns from R_17 the endpoint is the displayed length-sixteen vector
followed by one, so it is outside that proposed section too.

## Reproduction

The 35 tests check the interval gate rules on terminal and extended
prefixes, variable injections through 10^30 steps, 500 arbitrary
nonnegative suffixes, all Catalan reduced states through dimension seven,
every interior first-return time, midpoint access, completed canonical
counts, and both recursive counterexamples.

    .venv/bin/python -m pytest -q test_prefix_return_induction.py
    .venv/bin/python prefix_return_induction.py > results/prefix-return-induction.jsonl
