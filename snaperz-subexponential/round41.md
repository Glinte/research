# Round 41: abelian event-count applicability audit

Status: **[T] several direct abelian constructions are obstructed, and the
proposed aggregate return criterion is false at every length n>=3.** No
compact faithful abelian realization or subexponential algorithm was found.

## Initial findings

The source axioms require both commuting local state transitions and
order-independent output multiplicities. Being able to write additive
transfer updates is not sufficient: their enabling conditions matter too.
Source: Chan–Levine, *Abelian networks IV*, Section 3.1,
https://arxiv.org/pdf/1804.03322.

An all-length obstruction already strengthens the proposal's raw-gate
counterexample. For n>=3 there is a Catalan-valid closed gate execution
from R, starting with the prescribed first sweep, in which every gate is
used exactly n times. Yet the canonical sweep period p_n is greater than
n. Thus equal gate counts, mass balance, actual execution legality, and
the correct initial sweep together still fail to select the canonical
return when the remainder of the gate order is discarded.

## 1. A legal false return for every n>=3

Use zero-based gate indices g_0,...,g_(n-2). A word lists gates in their
execution order. Let R=(n,0,...,0), and define

    W_n = (g_0 g_1 ... g_(n-2))
          g_1^(n-1) g_2^(n-1) ... g_(n-2)^(n-1)
          g_0^(n-1).

**Theorem.** For n>=3:

1. W_n begins with exactly the prescribed first sweep.
2. Every gate occurs n times, so the word has n(n-1) events.
3. Every intermediate state is Catalan-valid.
4. Its first positive return to R occurs at the end of the word.
5. Nevertheless A_n^t(R) != R for every 1<=t<=n.

**Proof of 1–4.** The first sweep sends R to

    S=(n-1,1,0,...,0).

All gates except g_0 fix S: g_1 acts on (1,0), and subsequent gates have
zero left coordinate. Thus the middle part of W_n fixes S. On the family
(a,n-a,0,...,0), with 1<=a<=n, g_0 cycles the positive values of a by
decrementing with wraparound. The final n-1 uses of g_0 complete this
n-cycle and first return to R on the last event. These two-coordinate
states are all Catalan. The gate multiplicities are immediate.

**Proof of 5.** For 1<=t<=n-1, the first two coordinates of A_n^t(R) are

    (n-t,1).

This holds after the first sweep. At each subsequent sweep through t=n-1,
g_0 moves one unit to coordinate 1, bringing it from 1 to 2; g_1 then
reduces it back to 1. Other gates do not touch the first two coordinates.
On sweep n, g_0 sees (1,1), so the first coordinate becomes 2, not n.
No earlier sweep has first coordinate n either. Hence p_n>n.

### The exact event histogram

For the word W_n:

    F_0=n-1,      R_(0,n-1)=1,
    R_(1,0)=n,
    Z_i=n         for 2<=i<=n-2,

and all other counts vanish. Thus at every edge i,

    F_i - sum_b b R_(i,b) = 0,
    Z_i + F_i + sum_b R_(i,b) = n.

The failure is stronger than a spurious solution of linear equations.
These counts come from an actual root-to-root execution with no earlier
root visit and with the correct initial sweep. Even existential execution
legality and first-return minimality along that execution do not fix the
loss of the prescribed gate order.

At n=3 the concrete word is 0,1,1,1,0,0, with trace

    300 -> 210 -> 210 -> 210 -> 210 -> 120 -> 300.

Its common gate count is 3; the canonical period is 5. In fact all states
in this witness belong to the canonical length-three orbit, so checking
canonical state membership would not repair this example either.

**Scope.** This rejects a criterion based on balance, equal gate counts,
and existence of a legal closed gate execution with the stated initial
condition. It does not prove that no stronger characterization of the
canonical event histogram exists. Such a characterization must recover
additional scheduling information or prove an equivalent selection rule.

## 2. Why guarded transfers do not define an abelian network

Once a gate branch is known, its mass update is additive. But treating
each branch as an independently available input letter loses its guard.

In a standard abelian network, if distinct letters a and b are both
available, processing a cannot make b unavailable: it consumes only a and
produces nonnegative numbers of letters. This is an elementary persistence
property of the configuration update rule.

At the canonical length-three state (2,1,0), the forward branch at gate 0
and reset-with-payload-zero branch at gate 1 are both applicable when
considered without the sweep clock. Processing the forward branch gives
(1,2,0), where that reset branch is no longer applicable.

Thus the direct construction equating applicable guarded branches with
available independent letters fails persistence. Tracking an explicit
clock can prevent the competing event from being enabled, but that is a
different construction whose processors still need to satisfy both abelian
axioms. The small size of the clock alone supplies no counting theorem.

## 3. Two explicit local processor candidates fail

### A. Passing the carry as a message

For incoming carry a and stored right occupancy b, the exact pair gate
defines the proposed new stored value and outgoing carry as

    a=0:   (0,b),
    a=1:   (b+1,0),
    a>=2:  (a-1,b+1).

Here the outgoing carry is one letter, including when its value is zero.
Process incoming letters 1 then 2, or 2 then 1, starting in state b:

| Input order | Final stored value | Multiset of outgoing carry letters |
|---|---:|---|
| 1,2 | 1 | {0,b+2} |
| 2,1 | 2 | {0,b+1} |

Both the state-transition axiom and the output-multiplicity axiom fail.
The witness b=0 uses only pair totals at most 3, so it is already within
the natural bounded local domain for n>=3. This tests the exact local
transducer as a processor; it does not claim a complete network was built.

### B. Receiving chips and servicing drain requests

Another natural decomposition stores the occupancy b at a cell. A chip
letter increments it; a drain letter clears it and emits b chips left.
The drain models the request made when the left neighbor has value 1.

| Input order | Final occupancy | Number of chips emitted left |
|---|---:|---:|
| chip, drain | 0 | b+1 |
| drain, chip | 1 | b |

Again both axioms fail. These failures are exact formulas for all b>=0,
not merely examples from a finite search. Restricting which messages
happen to occur in one execution does not establish the axioms on the
specified processor state space and alphabet.

## 4. A broader obstruction to a halting chip-based gate compiler

Consider any halting abelian network with fixed initial internal state.
Encode (a,b) by a copies of an input letter L and b copies of an input
letter R, with any additional fixed control input. Read the gate's two
resulting occupancies as nonnegative counts at two output sinks.

**Lemma.** The output counts must be coordinatewise nondecreasing as the
input counts increase, provided the inputs being compared both halt.

**Proof.** Start with an input x and a terminating execution. From x+y,
the same execution is legal: the additional letters y remain available
throughout, and the internal transitions and messages of the chosen word
are identical. Extend to termination. Sink outputs accumulated by the
original execution cannot be removed by further processing. The abelian
property makes the final output independent of the chosen legal order.

But the Snaperz gate has

    G(1,1)=(2,0),       G(2,1)=(1,2).

Increasing one input decreases the left output. Consequently **no such
halting abelian compiler exists**, regardless of how many auxiliary
processors it uses. Both local inputs have total at most 3.

This theorem concerns fixed initialization, the stated unary input
encoding, and literal nonnegative output counts. Complementary reservoirs,
dual-rail encodings, signed decoding, or input-dependent initialization
fall outside it. No conclusion about those constructions is claimed.

**Later reuse result:** the
[streaming rotor theorem](streaming-rotor-obstruction.md) separately
excludes stateless reusable primitives with separable dual-rail codes.
It compares different query words having equal total injections, and
covers signed internal-edge readouts with telescoping corrections.
One-shot dual-rail AND remains possible. This is a stronger reuse
requirement than the single halting gate calculation considered here.

## 5. Fixed event-count expansions cannot abelianize the raw gates

Suppose an abelian network encodes Catalan states at transaction boundaries
with a deterministic decoding map. Assume every raw gate g_i can be
executed faithfully by a legal network word whose processed-letter
multiplicity vector v_i is independent of the encoded state. The order
of those letters may depend on the state, and there may be arbitrarily
many auxiliary processors. Assume the macros can be composed in either
gate order on the encoded domain, without external resets or inputs that
are omitted from the model.

Then g_i followed by g_j and g_j followed by g_i process the same vector
v_i+v_j from the same configuration. The abelian property makes their
final network configurations equal, hence their decoded states equal.
All raw gates would therefore commute on that domain.

They do not: from (1,1,1), gates 0 then 1 give (2,0,1), whereas gates
1 then 0 give (3,0,0). The starting state lies on the canonical orbit.
Thus no encoding satisfying these assumptions exists. A model that
enforces only the canonical gate order is outside this theorem; so are
macros whose processed-letter counts depend on the current state.

This strengthens the proposal's commuting-lift observation by allowing
variable microstep order and arbitrary auxiliary state, while making the
fixed-multiplicity restriction explicit.

## 6. Source and complexity audit

The relevant period-vector results in Chan–Levine require a finite,
locally irreducible, strongly connected critical abelian network. Their
Definition 5.1 uses the production matrix and total kernel; Lemma 5.3
relates the period vector to recurrence. These are additional hypotheses
and data, not consequences of the balance equations above.

After Theorem 5.6, the paper explicitly states that its burning test takes
time equal to the sum of period-vector entries, which may be exponential
in the alphabet size (printed p. 48). Thus even a successful abelian
construction would still need an efficient way to establish the required
recurrence data and extract the particular scheduled return.
The paper also gives a more efficient cycle test for the agent-network
subclass; no faithful Snaperz construction in that subclass was obtained.

Primary source: https://arxiv.org/pdf/1804.03322, Sections 3.1 and 5.1.

A useful sanity check is that *any* finite deterministic map A can be
made abelian trivially: use one processor with local state x and one
letter tick, transition x->A(x), and emit another tick. With one letter
the commutativity conditions impose no restriction. For Snaperz this
uses C_n explicit local states. Describing the transition by existing
sweep code is succinct, but supplies no new method for computing its
return data. Restricting that processor to the root cycle simply puts
the unknown canonical period into its local transition cycle.

Hence “an abelian realization exists” is too weak a research target by
itself. Its representation, needed algebraic data, and counting operations
must all be constructed within the desired bound. The midpoint bit also
remains necessary for the complete pulse count.

## 7. Verification

`event_audit.py` implements the exact gate/event trace, explicit W_n,
balance residuals, and the two candidate processor interfaces. The tests:

* compare gate composition with the independent sweep implementation and
  prefix mass balance for every Catalan state through n=8;
* check the whole false-return word, every intermediate state's validity,
  first-return property, and its exact histogram through selected n<=64;
* check the first n canonical sweeps for the p_n>n witness, without
  enumerating the full orbit;
* verify the processor, monotonicity, fixed-expansion, and guard witnesses.

The all-length results rest on the proofs above. The code checks their
formulas and examples; it is not an implementation of abelian period
counting or a purported fast Snaperz counter.

Validation: all **258 tests** pass (231 existing and 27 new). The witnesses
through n=64 require only polynomial-length traces; none depends on
enumerating a large canonical orbit. `git diff --check` is clean.

Reproduce with:

```sh
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run pytest -q test_event_audit.py
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run pytest -q
```

## Decision

The proposed direct event-count route does not pass its applicability
test. Reject schedule-free balanced-return selection, the carry-message
and drain processors, and the specified unary chip compiler. Do not spend
the next round fitting event counts or solving the balance equations.

These results do not establish that every compact abelian encoding is
impossible, and do not lower-bound the complexity of canonical counting.
They do mean that this round supplies no surviving concrete abelian
construction to promote. Reopening the area would require an explicit
encoding outside the proved obstructions, together with an actual route
to its recurrence and scheduled-period data.
