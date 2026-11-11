# A stopped prefix circuit gives the period and parity in one contraction

The [symbolic suffix counter](symbolic-suffix-counting.md) evaluates a
supplied boundary family, but a fixed-period completion query does not
by itself discover the unknown canonical period. This follow-up removes
that query gap by recording a first-return clock.

**Sufficient construction theorem.** Let n>=2, choose 1<=k<n and put
w=n-k. Set H=C_n, an unconditional upper bound on p_n. Suppose one can
construct an unambiguous boundary-word circuit for all relevant k-cell
prefix paths from R_n, stopped at their first positive return to the
root prefix and padded to length H. Every represented path must obey
the actual prefix gates and the width-n Catalan/mass constraints; the
canonical stopped path must be included.

One suffix contraction recovers p_n and epsilon_n in

    exp(O(w)) poly(g, n),                                (1)

where g is the supplied circuit's encoded size. Thus a uniformly
constructible g=exp(o(n)) circuit with w=o(n) is sufficient for the
complete requested pulse count. No sequence of guessed periods, factor
search, midpoint reconstruction, or precomputed canonical lap is needed.
The required circuit constructor is still unproved at that size.

## 1. Stop on the prefix root, which already identifies the full root

The initial k-cell prefix is

    u_*=(n,0^(k-1)),

and the initial suffix is 0^w. Whenever a width-n Catalan state has
prefix u_*, all mass is in its first cell, so the full state is R_n.
Consequently the first positive return to u_* is exactly the first
positive full-root return, provided the suffix equations are satisfied.

Represent a candidate path with real boundary letters (f,e), followed
by a distinguished padding symbol # after the first root-prefix return.
All words have H symbols. A return at time t produces exactly

    b_0 ... b_(t-1) #^(H-t).

The return step itself is real; the next symbol, if present, is padding.
Zero-time stopping is disallowed. Once stopped, only # is permitted.
Different positions of the first # represent different physical stopping
times, not alternate encodings of the same stopped path.

The original dynamics is deterministic. Therefore a sound, unambiguous
prefix family containing the canonical stopped path has exactly one
compatible full word when H>=p_n. It has none when H<p_n. The unique
compatible word has p_n real symbols. Because A_n permutes C_n,
p_n<=C_n, so H=C_n guarantees the former case.

The family may contain arbitrarily many other valid *partial* prefix
paths; it need not identify the canonical path by itself. Soundness,
unambiguity, the root guard, and coverage are the required properties.

## 2. A clock-and-parity algebra on the actual suffix

Use the C_(w+1) suffix states Q_w from the previous theorem. A real
letter acts by the same partial injection: check the required first
occupancy, add f to that occupancy, sweep the suffix, and require the
result to remain in Q_w. Its transition from q has weight

    (N,D,S) = (1,1,(-1)^(q_last)).

Here N counts paths, D sums their numbers of real steps, and S sums
their terminal-parity signs. Padding has just the transition 0^w->0^w
with weight (1,0,1). Restricting padding to the zero suffix agrees with
the root-prefix guard. The empty word has identity transitions weighted
(1,0,1).

Add triples componentwise and multiply by

    (a,d,s) (b,e,t) = (ab, db+ae, st).                   (2)

This is the product of the usual first-derivative counting algebra and
the parity-sign algebra. The formula follows directly by concatenating
paths: durations add and terminal-parity signs multiply. Hence ordinary
matrix operations evaluate concatenation and addition circuit nodes.

Read only the matrix entry 0^w->0^w. No trace over unknown initial
suffixes and no contact inclusion-exclusion are needed here. Sound
prefix paths together with compatible suffix paths are actual full
trajectories from R_n; a closed root trajectory is canonical and is
already erodible. This simplification relies on the root anchor and
must not be applied to general supplied boundary families.

For a certified stopped circuit at H>=p_n, the entry is exactly

    (1, p_n, (-1)^epsilon_n),                            (3)

using the terminal-section parity theorem for n>=2. Padding contributes
neither duration nor terminal visits. The sign therefore concerns the
primitive first lap even when H is much larger than p_n.

## 3. Small modular integers recover the exact clock

Intermediate circuit values can count enormously many partial paths.
Evaluate all triples modulo

    M=2H+1.

The final count is zero or one. At H>=p_n the duration p_n lies in
[1,H], so its canonical residue is its exact integer value. The sign
residue is 1 or M-1, identifying epsilon_n. M has O(n) bits because
C_n<4^n. No integer factorization or prime modulus is required.

The complete physical count is then

    T_n=(1+epsilon_n)p_n-n+1.

Width one is handled separately by p_1=T_1=1 and epsilon_1=0.
Generic circuit evaluation reports residues only. Decoding them as
(3) requires a certified first-return circuit; a short arbitrary circuit
does not establish its own soundness, coverage, or count bound.

There are C_(w+1) suffix states and three scalar components per matrix
entry. Ordinary matrix multiplication gives O(g C_(w+1)^3) modular
operations, with polynomial overhead in n and w. This proves (1).

## 4. An automatic finite constructor, with its cost exposed

A complete baseline constructor can enumerate controlled prefix states,
without first supplying a canonical lap. For a current prefix u, put

    m=sum(u), r=n-m, H_cut=m-k=w-r.

A right-neighbor occupancy b admits some pointwise width-n Catalan
completion precisely when

    max(0,r-w+1) <= b <= r.                             (4)

Indeed the other w-1 suffix cells can hold at most w-1 units, and every
amount from zero to w-1 is attainable. The same condition is the next
prefix inequality H_cut+b>=1 together with b<=r.

Sweep the first k-1 internal gates and let a be the resulting last
prefix occupancy. The final checked gate has these possibilities:

* a=0: one edge labelled (0,-1), independent of b;
* a>=2: one edge labelled (1,-1), independent of b;
* a=1: one edge labelled (-b,b) for each b in (4).

Do not count different unobserved b values on the first two edges as
different paths. Each edge has the exact flux/requirement label and a
uniquely determined next prefix. Replace every edge returning to u_*
by an edge into a stopped state, retaining its real label. The stopped
state has only the # self-loop.

This labelled graph is deterministic: from a state and a letter there
is at most one successor. Reachable-state enumeration is therefore a
sound and complete, unambiguous prefix-language constructor. Dead states
may subsequently be removed by backward reachability from the stopped
state, with the full enumeration cost still charged.

Compile the length-H start-to-stopped language by binary powering of
the graph's adjacency matrix over the noncommutative circuit algebra.
Multiplication concatenates path words, and addition joins alternatives.
Each split position has a unique intermediate state for a given word,
so powering preserves unambiguity. This constructs a certified circuit
without guessing p_n. Its potentially exponential graph and circuit
sizes are part of the cost, not supplied for free.

## 5. Why a small uniform prefix automaton is not the missing shortcut

The baseline graph is a single automaton valid for every horizon. If it
has S states, its product with the suffix automaton has at most

    d = S C_(w+1)

states. On the reachable rooted component its accepted count at elapsed
tick h is zero for h<p_n and one for h>=p_n. This is an ordinary finite
linear transfer with zero initial output. The existing
[first-return rank theorem](temporal-transfer-obstruction.md) therefore
gives

    S C_(w+1) >= p_n+1.                                 (5)

The argument holds over any field. In particular modular evaluation does
not remove it. Any explicit uniform prefix automaton with w=o(n) and
S=exp(o(n)) would already imply p_n=exp(o(n)), in which case direct
simulation is subexponential too. Thus this constructor can serve as a
correctness baseline, but cannot improve the exponential/subexponential
classification through a small uniform state table.

Equation (5) does not apply unchanged to a separately constructed circuit
for the single horizon H=C_n. A short circuit may encode a long block
without supplying a small one-step transfer for every horizon. The
constructive target is therefore a controlled, horizon-specific circuit
or a richer arithmetic construction, with all prefix promises proved.
The one-contraction theorem closes the period-readout gap; it does not
provide that missing small constructor or settle the original problem.

The later [support-annotation theorem](annotated-circuit-obstruction.md)
restricts this remaining circuit interface. If every real terminal also
records the prefix support mask, extraction through the suffix automaton
forces p_n<=(2n-5)(g_cat C_(w+1)^2+1). This applies even at one chosen
horizon, without a uniform automaton. A bare boundary circuit is not
covered automatically: its validity proof must avoid an inexpensive
explicit mask refinement or exact entry-context enumeration if it is
to give an asymptotic improvement.

## 6. Implementation and independent verification

The [implementation](root_return_circuits.py) constructs and trims the
controlled prefix graph, compiles its stopped language, evaluates the
clock/parity triples modulo 2H+1, and decodes only complete constructor
certificates. It accepts n and the spatial split, with no period argument
or supplied orbit. Prefix-state, edge, circuit-node, multiplication, and
matrix-storage caps return explicit incomplete results without a period.
Intermediate matrices are released after their final circuit use.

The [saved audit](results/root-return-circuits.json) has 32 constructor
profiles: 21 complete and eleven capped by the 20000-node circuit budget.
Independent reference simulation agrees on every completed period,
epsilon, and pulse count. The validation oracle pays 1069 sweeps and
16824 gates separately; its results are not inputs to the constructor.

Selected completed cases are:

| n | Prefix cells | Horizon C_n | Prefix states | Allocated / reachable circuit nodes | Recovered p_n | epsilon_n | Pulses |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | 4 | 132 | 22 | 6681 / 598 | 14 | 1 | 23 |
| 8 | 1 | 1430 | 9 | 9542 / 5107 | 30 | 0 | 23 |
| 16 | 15 | 35357670 | 467 | 14405 / 95 | 466 | 0 | 451 |
| 20 | 19 | 6564120420 | 471 | 16854 / 84 | 470 | 1 | 921 |

The last contraction uses only 83 triple products, but its prefix
constructor has already enumerated 471 states. With one suffix cell,
the missing coordinate is determined by total mass, so the prefix
enumeration contains exactly p_n canonical phases plus the stopped state.
Those cases are not faster period algorithms. At n=7 with five prefix
cells, the graph has 43 states but compilation already exceeds the
20000-node budget. Increasing this cap is not the proposed next step.

Separate horizon controls at width four use H=1,5,6,7,12,1000000. The
first two report no return yet; every later one recovers the primitive
clock six, odd terminal parity, and nine pulses. Thus padding changes
neither the first-return clock nor its terminal parity.

Six focused tests compare every retained prefix edge with projections
of independently enumerated full Catalan transitions through width seven,
check end-to-end counts and horizon controls, exercise weighted
multiplicities, and verify all incomplete-budget paths. Together with
the existing symbolic-suffix, contact, and lookahead tests, **43 tests
pass**. Four source hashes in the audit match the checked implementation.

The open asymptotic requirement is now one construction problem: produce
the certified stopped prefix circuit for H=C_n in exp(o(n)) total work,
with g=exp(o(n)) and w=o(n). The period and parity then follow from one
contraction. The explicit uniform-automaton baseline does not supply
that construction bound.
