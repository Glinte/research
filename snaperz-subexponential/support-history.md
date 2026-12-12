# Zero/nonzero histories recover the state and resist grammar compression

The [sharp horizon](support-wave.md) improves the sufficient bound
to 2n-6 for n>=6 and identifies the unique extremal pair for n>=7.

**Observability theorem.** For n>=3, the supports of

    x, I x, ..., I^(2n-5) x,       I=A^-1,

uniquely determine every width-n Catalan state x. Thus H_n=2n-4 frames
suffice. At n=1,2 one frame suffices. The same separation holds for
forward histories. It is not restricted to erodible or canonical states.

There is a constructive solver using O(nh+n) integer operations on an
h-frame inverse support history. It returns the unique compatible
Catalan state, rejects an inconsistent history, or produces two distinct
compatible states when the history is ambiguous. For h=H_n its bit cost
is polynomial in n. It uses no Catalan state table or physical sweep
search.

**Counting consequence.** Let p be a primitive canonical period and
p>=H_n>=2. Any binary straight-line grammar generating one lap of the
full support-mask word needs at least

    ceil(p/(H_n-1))-1

concatenation rules. If each mask is serialized into its n bits in
time-major order, the lower bound is ceil(p/(n H_n-1))-1. Thus these
ordinary grammar formats still need p/poly(n) explicit size after
discarding all occupancy magnitudes. Their construction cannot change
the subexponential classification of literal traversal.

No exponential growth of p is assumed or proved. A scalar counting
formula, arithmetic or conditional sequence generator, separate grammars
for individual cells, another serialization order, and approximate
models are outside this bound. The theorem concerns exact compilation
of the complete mask trajectory, not all counting algorithms.

The [annotated-circuit extension](annotated-circuit-obstruction.md) applies
this separation to a partial prefix description: a circuit carrying
prefix masks, coupled to w remaining suffix cells, yields a full-mask
grammar with at most g_cat C_(w+1)^2 concatenations. It therefore gives
a single-horizon obstruction even for nondeterministic positive families.
That follow-up also supplies an explicit example where separate coordinate
grammars have polynomial total size and their joint-mask grammar requires
exponential size; those formats must remain distinguished.

## 1. Differences move along nonmerging characteristics

Let s_i=[x_i>0]. The [local inverse formula](physical-power-rank.md) is

    f_i=x_i(1-s_(i+1))-s_i,       f_-1=f_(n-1)=0,
    (Ix)_i=x_i+f_(i-1)-f_i.                                 (1)

For two states with the same support, every nonzero occupancy difference
at a positive cell j moves as follows under I:

* If cell j+1 is positive, the difference stays at j.
* If cell j+1 is zero, it moves to j+1.

The additive terms in (1) depend only on support and cancel. Differences
cannot merge: a moving difference enters an old zero cell, which carries
no difference, and a staying difference has a positive cell on its right.
Their order is preserved. A nonzero difference cannot reach a cell that
is zero in both output states. It also cannot reach the last coordinate:
that coordinate is always zero or one in a Catalan state, so its value
is already determined by support.

Track a surviving difference at j_t. In either trajectory, let M_t be
the mass through cell j_t, using zero-based cell indices. If the
characteristic stays, f_(j_t)=-1, so M increases by one. If it moves
right into an old zero, the mass through the new cell is unchanged.
Therefore

    j_t+M_t = j_0+M_0+t.                                    (2)

This is a monotone quantity attached to a hypothetical undistinguished
difference, not a conserved physical observable.

## 2. A linear support history separates every pair

Take two distinct Catalan states with equal supports and track their
rightmost nonzero difference. Their equal total mass implies j_0>=1;
their prefix masses through j_0 are equal. Moreover

    j_0+M_0 >= 4.                                           (3)

For j_0>=2 this follows from the Catalan prefix bound M_0>=j_0+1.
For j_0=1, both first cells and both second cells are positive. Distinct
positive pairs of the same total have total at least three, so M_0>=3.

As long as the supports continue to agree, the tracked difference
survives and cannot reach the last cell. Consequently j_t<=n-2 and
M_t<=n. Combining this with (2)-(3) gives

    t <= 2n-6.

Agreement through time 2n-5 is impossible. These are exactly 2n-4
observed frames. The cases n=1,2 are immediate from their state lists.

For forward histories, reverse the observed sequence. It is an inverse
history of the final state. Equal forward windows therefore have equal
final states, and invertibility gives equal initial states as well.
The bound is sufficient, not claimed optimal at every width.

## 3. Recovering magnitudes from masks without an orbit search

Once the mask at a step is supplied, every new cell in (1) is either
one old positive occupancy plus an integer offset or a constant. Explicitly,
with s_-1=0:

    s_i=0:                  y_i=x_(i-1)-s_(i-1),
    s_i=1, i=n-1:           y_i=x_i-s_(i-1),
    s_i=1, s_(i+1)=1:       y_i=x_i+1-s_(i-1),
    s_i=1, s_(i+1)=0:       y_i=1-s_(i-1).

At i=0 in the first case, y_0=0. The symbolic solver stores a cell as
an initial variable label plus an offset, or as a constant. It never
creates sums of variables. Each observed zero gives an exact equality
for its label; a positive cell gives a lower bound. The last cell gives
an exact equality to its observed bit. Inconsistent constant cells or
intervals reject the history.

The remaining problem is precisely

    lower_i <= x_i <= upper_i,
    sum_(i<j) x_i >= j,          sum_i x_i=n.                 (4)

All values are integers. Initially 0<=x_i<=n, with initial zeros fixed.
Possible masses of each prefix form an interval. If the preceding
interval is [a,b], appending cell i gives

    [max(i+1,a+lower_i), min(n,b+upper_i)].

An empty interval rejects. Starting from total n, backtrack through
these intervals. Given current mass m, the previous mass may be any
integer in

    [a,b] intersect [m-upper_i,m-lower_i].                   (5)

If every such choice is unique, so is the state. Otherwise choose two
different values at the first ambiguous backward step and finish both
prefixes. This produces two actual realizations; no independence
approximation is made. The affine updates and all mask constraints are
exact, and (4) is exactly Catalan validity of the initial state. Its
physical iterates therefore realize the entire supplied history.

There are O(nh) cell updates and constraints, followed by O(n) interval
and backtracking work. Offsets are O(h), coordinates are bounded by n,
and integer bit lengths are O(log(n+h)). In particular H_n frames give
O(n^2) arithmetic operations and polynomial bit cost. A long enough
consistent history is unambiguous by section 2; short histories may
also be unambiguous, and the solver detects that exactly.

## 4. Exact mask grammars still have orbit-scale size

In a primitive lap all p states are distinct. Section 2 makes all p
cyclic windows of H_n masks distinct. A binary concatenation grammar
with g rules has at most g(k-1) distinct length-k substrings for k>=2:
assign an occurrence to the lowest concatenation boundary it crosses
and to one of the k-1 crossing offsets. Terminal rules contain one
alphabet symbol and cannot supply such a substring by themselves.

Doubling the lap word adds one concatenation rule and includes all
cyclic length-H_n windows when p>=H_n. Hence

    p <= (g+1)(H_n-1).

For time-major bit serialization, the p aligned windows of length n H_n
bits are still distinct. The same argument gives

    p <= (g+1)(n H_n-1).

These bounds extend the earlier [full-branch itinerary
obstruction](round42.md) to the strictly coarser zero/nonzero observation.
An explicit mask grammar that supplies the period and midpoint bit is
a sufficient counting interface, but cannot be constructed in
exp(o(n)) size when the period itself is not exp(o(n)). If the period
is subexponential, literal simulation already is. No period-growth
assumption is needed for this comparison of method classes.

Back-reference copying also cannot reuse H_n consecutive full masks
at two distinct phases inside one primitive lap. A copied phrase of
that length would contradict separation. This does not cover a
different program that computes mask values arithmetically rather
than copying a previously occurring substring.

## 5. What this means for learned embeddings and the open clock problem

The [support-only factor obstruction](support-factor-obstruction.md)
rules out informative exact autonomous encodings of the current mask
on the erodible root domain. History is a real escape: the decoder above
recovers the full state with polynomial work from O(n) masks. It does
not give a new way to evolve that state across a long interval.

In particular, learning a support-history embedding and then compiling
its complete mask word into an ordinary grammar retains an orbit-scale
cost up to polynomial factors. A useful replacement must compute long
evolution or scalar counts by a mechanism beyond that compilation.
The saved long waits remain unresolved.

The implementation and tests are `support_history.py` and
`test_support_history.py`.

```sh
python -m unittest test_support_history
```

## 6. Independent audit and the actual long-wait states

[`support_history_audit.py`](support_history_audit.py) saves
[`results/support-history.json`](results/support-history.json).
An exhaustive partition refinement on all 290511 Catalan states through
width twelve finds the exact smallest separating frame counts

    1, 1, 2, 3, 5, 6, 8, 10, 12, 14, 16, 18.

These finite optima are not extrapolated. The audit saves a longest
ambiguous pair at each nontrivial width and checks its first differing
masks. It charges 290511 catalogue inverse sweeps, 4706558 refinement
keys, and 168 further inverse sweeps for these pairs.

Separately, the interval decoder reconstructs all 23713 states through
width ten. Generating their observations costs 335918 inverse sweeps
and 2911980 gates. The decoder itself executes no sweeps and records
3475137 cell constraints, 3247898 affine cell updates, and its interval
and backtracking costs.

The three saved normalized width-50 hard states have remaining clocks
293547,1393,1393. Their minimum unique history lengths among all C_50
are only **9,17,17**. All their observed terminal bits are zero, so
this is information in the full masks, not in the terminal sequence.
The audit independently replays two distinct Catalan witnesses for each
immediately shorter history. Those ambiguity witnesses are not claimed
to be erodible. Observation generation and these checks use 359 inverse
sweeps and 17591 gates; the long clock labels are reused from their
hashed, previously verified source. Recovering the state does not
evaluate the remaining wait.

Verified canonical periods are also reused with source hashes. At width
35, p=201661 gives a lower bound of 3102 mask concatenation rules. At
width 50, p=439822 gives 4629. The respective time-major bit bounds are
87 and 91. These are format-specific necessary sizes, not estimates of
optimal grammars or general counting complexity.

Seven focused tests cover exact reconstruction, every short-history
compatibility class through width seven, forward-window separation,
large states, long aliases, invalid inputs, finite optimality, charged
work, and the saved hard-state ambiguity certificates.

```sh
python support_history_audit.py results/support-history.json
```
