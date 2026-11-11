# A terminal-cap maximum principle and compressed periodic block evaluation

**Theorem.** On any periodic ordinary Snaperz trajectory of width w,
with nonnegative integer occupancies and arbitrary conserved mass, put
m_i=max_t x_i(t). Then

    m_i <= m_(i+1)+1,                     0<=i<w-1.       (1)

Consequently, if the terminal coordinate is always at most b, every state
lies in the staircase box

    B_(w,b) = product_(i=0..w-1) {0,...,b+w-1-i}.        (2)

The same conclusions hold for a periodically forced block receiving a
prescribed signed input at its head, provided each input is at most one,
the input has net zero over a period, and the whole driven trajectory is
periodic. No Catalan or mass=width promise is needed.

The theorem gives a mass-independent finite state space for recurrent
blocks. It leads to exact evaluation of a supplied compressed periodic
boundary word. It does not construct a canonical boundary history, nor
does it give a subexponential canonical pulse counter.

## 1. Proof of the maximum principle

Write f_i(t) for the incoming flux at coordinate i, with f_0=0 in the
ordinary case. Every incoming flux is at most one. Its effective occupancy
is c=x_i+f_i; its right neighbour still has its pre-sweep value y.

* If c=0, the new occupancy is zero.
* If c=1, the new occupancy is 1+y.
* If c>=2, the new occupancy is x_i+f_i-1 <= x_i.

Let B=m_(i+1)+1. Once x_i<=B it cannot rise above B. Above B it cannot
increase. If a periodic trajectory ever exceeds B, that coordinate must
therefore be constant at some value larger than B throughout the cycle.
It cannot use either of the first two branches. The third branch then
requires incoming flux exactly one on every sweep.

That is impossible. At an internal cut the total incoming flux over the
cycle is zero, by conservation of the mass to its left. In the forced
case the same statement follows from periodic prefix masses and the
zero-net external input; at the first cell it is the input hypothesis
itself. This proves (1). Iterating from m_(w-1)<=b gives (2).

There is also a useful one-step property: from the box, every nonterminal
coordinate stays within its bound after any legal sweep with head input
at most one. Its right neighbour has bound exactly one smaller, so the
three cases above apply directly. Hence a sweep from the box exits it
if and only if its terminal value exceeds b.

## 2. Capacity, periods, and permutation inversion codes

The immediate consequences are

    total mass <= wb+w(w-1)/2;
    |B_(w,b)| = (b+w)!/b!.                                (3)

For an unforced cycle its primitive period is at most this box size.
In particular a permanently zero-terminal block cannot store arbitrarily
large mass at a fixed width: its mass is at most w(w-1)/2.

For **ordinary unforced** cycles there is a further improvement. If w>=2,

    total mass <= 1+(w-1)b+(w-1)(w-2)/2.                 (3a)

Indeed leading zeros remain zero. If the first occupied cell is not
terminal, it stays positive and must attain one: while at least two,
it loses exactly one per sweep until it reaches one. At that phase,
bound the remaining cells by their staircase ceilings and sum them.
If there are leading zeros the effective width is smaller, which only
decreases the resulting bound. If only the terminal cell is occupied,
its mass is at most b and also satisfies (3a). The zero state does too.
Consequently the proved silent capacity is at most
1+(w-1)(w-2)/2 for w>=2, and zero at w=1. This improvement uses the
unforced head and is not asserted for general driven blocks.

At b=0 the coordinate ranges are exactly permutation inversion codes.
Starting with an ordered list of w labels, choose the x_i-th remaining
label at position i, counting from zero. This is a bijection from the box
to permutations of w labels; x_i counts smaller labels to the right.
Thus mass becomes inversion number, and the box's mass enumerator is

    product_(j=0..w-1) (1+q+...+q^j).                     (4)

This is a counting connection, not a conjugacy to a standard permutation
dynamics. Only some inversion codes lie on permanently silent cycles.
The exact restricted dynamics is a partial injection on this box; its
closed cycles are precisely the silent cycles, over every possible mass.

The finite census through width nine attains floor(w^2/4), but that
proposed all-width capacity is **false**. The subsequent
[delay-cell construction](delay-cell-families.md) gives a width-thirteen
silent nine-cycle of mass 43, exceeding floor(13^2/4)=42. The proved
triangular bound above is unaffected.

## 3. Exact recognition for a periodic boundary word

A physical boundary letter specifies a flux and any demanded first-cell
value. Unit flux has no demand. A negative flux -a requires head a and
clears it. Zero flux may be unconstrained, or may be a zero-payload reset
that demands head zero. These distinctions retain the physical wiring.

Given a nonempty input word U of length P with net flux zero, apply each
letter by checking its demand, adding its flux at the head, and performing
the actual internal sweep. Restrict to the staircase box. Each letter is
a partial injection, as are their compositions. Indeed the ordinary gate
has inverse (0,b)->(0,b), (a,0)->(1,a-1) for a>0, and
(a,b)->(a+1,b-1) for a,b>0. Adding one is injective; clearing a prescribed
head is injective on its specified domain. A zero-head demand only
restricts that domain further.

The evaluated block has no additional right-boundary update. To use it
as an internal physical block, one must also justify that its external
right gate acts trivially. For the module below, its terminal value is
at most one and its next neighbour remains zero, which suffices. A
terminal cap alone does not remove an arbitrary interaction on the right.

An indefinitely legal, terminal-capped driven trajectory must be periodic
from its starting state. At input-period boundaries the mass is constant,
so it lies in a finite set; the partial-injection property rules out a
transient path entering a different cycle. The maximum principle then
shows that every phase lies in the box. Inputs initially outside it may
therefore be rejected immediately for this permanent promise.

Conversely, a closed orbit of the word's partial map supplies an indefinitely
legal capped trajectory. Thus following this map from the initial state
until return or rejection is an exact recognizer, using at most |B_(w,b)|
word evaluations. It does not assume that a finite successful prefix will
remain capped.

## 4. Compressed words and exact clocks

Represent U by an acyclic concatenation circuit. Repetitions are built by
binary squaring, so a run of length H needs O(log(H+1)) circuit nodes.
For a node and starting box state, retain its endpoint and the sum of
pre-sweep terminal occupancies, or rejection. Concatenation composes the
partial maps and adds their observations.
For b=1 this sum is exactly the number of terminal-one visits. For larger
b it is an occupancy sum, not a count of visits to the terminal-one section.

With g circuit nodes and S=(b+w)!/b!, there are at most gS such summaries.
The lazy implementation constructs only the requested ones and enforces
an explicit entry budget. Its worst-case work is O(g S w) elementary
state operations, plus arithmetic polynomial in the input integer sizes,
log(P+1), and log(b+1). Construction, not just final cycle traversal, is
included. These are the same weighted-partial-map composition principles
used by the earlier symbolic suffix work, now on a mass-independent box
that also admits surplus blocks outside the Catalan suffix domain.

If the word map returns after q blocks, the state together with the
**declared input phase** has primitive period qP. This need not be the
primitive period of the physical suffix alone when U has redundant phase
information. If the flux word itself has primitive period P, it is the
physical suffix period too: its flux is recoverable as the successive
change in the suffix's total mass. Alternatively, a larger physical prefix
of primitive period P makes qP the primitive period of the combined system.

Arbitrary-time endpoints and terminal sums follow by full-cycle division,
word-block division, and one circuit-prefix query. No long word or time
interval is expanded. A construction-budget failure is inconclusive,
not a rejection of the mathematical recurrence promise.

## 5. The eighteen-cycle pulse module and its limitation

The previously found native eighteen-cycle has a six-periodic three-cell
head. At phase five, its next twelve cells are a surplus block of mass
sixteen driven by

    U=(1,1,0,0,0,-2).

The negative input demands head two. The terminal cap is one. The block
returns after three copies of U, with two terminal-one visits over the
eighteen sweeps. The primitive flux period is six, so this is also its
primitive physical period. This example lies outside the mass-at-most-width
domain used by the earlier Catalan suffix counter.

Across the next ten cells the outgoing nonzero fluxes occur at times
10,11,15 and are 1,1,-2. This resembles a threefold clock divider, but
silence padding does not give a reusable divider of arbitrary period.
For instance, replacing U by U followed by six zeros makes the demanded
drain fail at time 29: the head is four rather than two. Eighteen-period
input also fails, later at time 131. These are failures of this fixed
module and initialization, not a theorem against all cascaded modules.
All times here are zero-based. For the eighteen-period padded input,
the terminal cap of one already fails at time 31; time 131 is the later
head-demand failure when that cap is ignored.

The implementation is [terminal_cap_blocks.py](terminal_cap_blocks.py).
The supplied periodic input is essential. A canonical algorithm would
still have to construct the actual interacting boundary program at a
suitable width and pay for it. The maximum principle supplies a state
bound and a complete evaluator under that input promise; it does not
remove the missing boundary constructor.

## 6. Reproducible verification

Run from this directory:

```sh
python -m unittest test_terminal_cap_blocks -v
python terminal_cap_audit.py
```

Nine tests include independent flux-form updates, illegal head demands,
construction-budget exhaustion, deep circuits, surplus mass, and the
distinction between declared clock phase and physical primitive period.
The [fresh scalar audit](results/terminal-cap-maximum.json) records:

* All 27,131 ordinary states of widths one through six and masses zero
  through twelve, partitioned into 2,126 cycles. Every maximum inequality
  and the unforced mass bound (3a) pass; the evaluator accepts each cycle at its exact terminal cap and
  rejects a one-lower cap whenever there is one.
* Every state of the silent boxes through width nine: 409,113 candidates
  across all masses. The restricted partial graphs contain 2,242 cycles
  and 31,474 cyclic states. Their maximum masses are
  0,1,2,4,6,9,12,16,20. The subsequent width-thirteen counterexample
  shows why that finite sequence must not be extrapolated.
* The surplus module's eighteen-step physical period, two terminal visits,
  outgoing fluxes, and exact endpoint and count at time 10^100+7. It uses
  33 summaries and eighteen leaf sweeps; this example establishes domain
  coverage, not a speed improvement over its short literal cycle.
* A primitive one-cell input (1,0^H,-1,0), H=10^100. Construction uses
  443 circuit nodes, 443 summaries, and four leaf sweeps. Its physical
  period is H+3 and its terminal-one count is H+1. Arbitrary-time queries
  are checked against the independently derived one-cell trajectory.

The long supplied-input example demonstrates temporal compression, not
compression of a canonically generated boundary. Construction and reference
work are reported separately, and prior exploratory search is excluded.
