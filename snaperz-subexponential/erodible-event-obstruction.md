# Erodible first-event selection needs exponentially many explicit states

**Theorem.** At every width n>=12, any deterministic subsequential
transducer for the first-deletion endpoint on erodible Catalan inputs
with chi=eta=0 needs at least

    2^floor((n-10)/2)

states. This holds even under the additional promise that the first
deletion time is either **one or two**. The time is not supplied before
the input word. Arbitrary output delay and terminal emissions are allowed;
the machine may depend on n and need not recognize the promised domain.

This rules out a small explicit one-way deterministic table for the
unparameterized endpoint map on the erodible root-color domain. It is
a representation and streaming-memory bound: exponentially many states
mean linearly many memory bits. Direct evaluation of these witnesses
takes at most two sweeps, linear work, and linear state storage. There
is no exponential computation-time claim.

The result does not require the unproved all-width injectivity of the
earlier [long-wait output pairs](erodible-power-obstruction.md#6-the-original-finite-first-deletion-follow-up).
Two different, short completions give a simpler exact argument. The
later [erodible event-rank theorem](erodible-event-rank.md) separately
rules out small spatial linear relations even with a known longer clock.
Canonical-only counting remains open.

## 1. An explicit exponential family of erodible parents

Let A be the ordinary sweep, I=A^-1, and B(x)=I(x||1). The established
erasure invariant proves that erodibility is preserved by A, I, and
appending one. These operations also preserve chi=eta=0 at the widths
used below.

Starting from R_4=(4,0,0,0), make r binary choices:

    V_0(w)=w||1||1,
    V_1(w)=I(w||1||1).                                    (1)

Both branches are injective and their ranges are disjoint. V_0 ends in
one; the inverse gate on the final `(1,1)` makes V_1 end in zero. That
last coordinate identifies the branch. For V_1 apply A, then remove the
two appended ones; for V_0 just remove them. Repeating recovers every
choice and the seed.

Thus the 2^r states w_sigma have width 2r+4, are all erodible, and have
both root colors zero. For any padding p>=0 put

    x_sigma=w_sigma||1^(p+2),
    b_sigma=B(x_sigma),
    y_sigma=I(b_sigma)=A^-2(x_sigma||1).                    (2)

The x states end in two ones. The inverse gates show that b ends in
`10`, so `(A y)_last=b_last=0`. All three families remain erodible
with chi=eta=0. Their construction uses O(n) inverse sweeps and O(n^2)
gates per witness, with no orbit or erasure-classification oracle.

## 2. Two fixed completions, with first-event times one and two

Append either of the same three-cell suffixes to each y:

    u_sigma=y_sigma||2||1||0,
    v_sigma=y_sigma||2||0||1.                              (3)

These inputs have equal width n=2r+10+p and share the binary prefix
W(y_sigma). Their binary suffixes are respectively `110100` and
`110010`.

Since A y=b ends in zero, the boundary is inert during the first sweep.
The suffixes evolve as

    A(2,1,0)=(1,1,1),
    A(2,0,1)=(1,2,0).

Consequently

    A(u)=b||1||1||1,
    A(v)=b||1||2||0.                                      (4)

The first input has its first positive terminal-one event immediately.
For the second input, the first terminal value is zero. On its second
sweep, A b=x||1. The last one of that prefix meets the first one of
the displayed suffix, giving `(1,1)->(2,0)`; the remaining `(2,0)` gate
gives `(1,1)`. Therefore

    A^2(v)=x||2||0||1||1.

Writing D for the state after removing the terminal one at the first
positive event gives the exact formulas

    tau(u)=1,    D(u)=b||1||1,
    tau(v)=2,    D(v)=x||2||0||1.                          (5)

Both completed inputs satisfy the erodible promise. For u, equation (4)
is an erodible state by append-one closure, so u is erodible by
A-invariance. For v, the same inert boundary also proves

    y||2||0 = A^-1(b||1||1).

The right side is erodible, and appending the last one gives v.
The suffix additions do not change the first four coordinates, so both
inputs retain chi=eta=0.

## 3. The two endpoint heads always differ

On any Catalan state z of width at least two, one ordinary sweep changes
the head. If z_0>=2, the head decreases by one. If z_0=1, the Catalan
prefix inequality gives z_1>=1, so the head becomes z_1+1>=2.

Since A b=x||1, it follows that b_0 and x_0 are different. The two
endpoint words in (5) therefore have longest common binary prefix

    1^min(b_0,x_0).                                       (6)

Its length can vary with sigma, but it contains only ones. The first
endpoints D(u_sigma) are pairwise distinct, because the maps
x -> B(x) -> B(x)||1||1 are injective.

## 4. Delayed output still forces distinct machine states

Feed every W(y_sigma), of the same length 2(n-3), to a proposed
deterministic subsequential transducer. Its emitted word e_sigma must
be a common prefix of the outputs for both valid completions in (3).
By (6), e_sigma consists only of ones.

Suppose two prefixes reach the same machine state. On the first common
completion `110100`, their residual output word v, including the final
emission, is identical. Every full endpoint has binary length 2(n-1),
so

    length(e_sigma)=2(n-1)-length(v)

is the same for both prefixes. They have therefore emitted the same
word of ones. Their complete first-completion outputs would be equal,
contradicting the injectivity above. All 2^r prefixes require distinct
machine states.

For any n>=12 choose r=floor((n-10)/2) and p=n-(2r+10), which is zero
or one. This proves the stated bound at every width. The argument does
not infer state complexity from the size of a particular implementation.

Equivalently, remove the longest common prefix from each pair of endpoint
words. These normalized ordered pairs are pairwise distinct: equality
would imply equal removed lengths, since full lengths are fixed, and
then equal removed all-one prefixes and equal first endpoints. This
provides a direct finite certificate format for the all-width proof.

The same state bound holds for transducers reading and emitting whole
physical occupancies. In that encoding the two endpoint words have
different first symbols, so no output cell can be emitted after the
common input prefix. Two prefixes reaching the same machine state would
produce the same first-completion endpoint, contradicting injectivity.
This removes the need for the binary common-prefix length argument;
it does not yield a physical-cell spatial-rank theorem.

## 5. What supplying the clock changes

The lower bound comes from selecting the clock at the right boundary.
If tau in {1,2} is supplied before reading the state, choose the existing
one-sweep or two-sweep binary transducer. They have four and at most
sixteen states respectively. Buffering the last two output bits removes
the known terminal `10` with constant additional state. This is an exact
constant-size known-clock interface for these promised short events.

Likewise, retaining the whole input in linear memory and evaluating one
or two sweeps is inexpensive. Input rereading, nonlinear implicit
programs with registers, other output orders, and approximate predictors
are outside the stated one-way deterministic table model.

The earlier [guard theorem](first-deletion-obstruction.md) proves a
different, stronger clock promise on a larger input domain: its event
time is already supplied, but some inputs are not erodible. The present
theorem proves the erodible-domain obstruction for the unparameterized
event map. It does not combine those two properties into a known-clock
erodible lower bound, and does not imply a spatial-rank bound.
The later [two-root timer construction](erodible-event-rank.md) supplies
a separate exponential rank proof with both promises, for linear
relations in aligned binary order.

There is now an explicit positive control for that distinction. The
[short-event relation](event-fiber-counting.md#4-a-constant-size-short-event-relation)
has only 56 aligned binary states for this entire time-one-or-two map,
without receiving the clock first. It guesses and validates the clock
and intermediate word, with at most one accepting path. In physical-cell
coordinates an analogous relation has polynomial bond dimension. Thus
the deterministic state lower bound is compatible with a small exact
linear endpoint relation; it is not evidence of large event-relation rank.

For counting, this rules out flattening a universal erodible first-event
selector into a small deterministic transition table. It does not show
that the actual auxiliary jobs contain every witness or exclude a
canonical-only, clock-parameterized, implicit, or aggregate evaluator.
The subexponential pulse-counting objective remains open.

## 6. Exact verification

The [implementation](erodible_event_obstruction.py) saves
[certificates](results/erodible-event-obstruction.json) for every signature
through r=12, padding controls, and individual r=64,128,256 witnesses.
Every first event and endpoint is replayed with the independent in-place
physical sweep. The binary power transducer checks the resulting words;
the branch decoder and inverse identities check the constructor.
Physical construction, membership identities, branch decoding, and event
replays have explicit work ledgers. Enumerating the small complete
families is verification, not a proposed counting algorithm.

Tests check the head-change lemma on all Catalan states through width
nine, the two-completion identities for every small parent ending in
two ones, and independent full erasure of the small completed inputs.
They check the normalized-pair counts, arbitrary width padding, large
individual certificates, and the positive control with a supplied clock.

```sh
python erodible_event_obstruction.py results/erodible-event-obstruction.json
python -m unittest test_erodible_event_obstruction test_eroding_prefix test_binary_sweep_transducer test_first_deletion_obstruction
```
