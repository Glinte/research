# Exact periods of general balanced inputs encode polynomial-space computations

Consider the ordinary sweep with a **specified starting state** of
width N. Restrict it to Catalan states of mass N whose entire cycle
has maximum occupancy at most eight and last occupancy always zero.

**Theorem.** Testing whether the primitive period exceeds a supplied
binary threshold is PSPACE-complete, even under these restrictions.
A single exact period, followed by integer division and subtraction,
suffices to recover the output of any deterministic polynomial-space
computation with polynomially many output bits. The reductions
are polynomial time. In particular there is an explicit reduction
from counting satisfying assignments of a Boolean formula.

The [reversible circuit construction](frontier-circuit.md) supplies
these statements with a polynomial-width encoding and an exact
ordinary clock. They concern arbitrary balanced initial states.
The packed-root family has a fixed state at each width, outside
the silent component used here. These reductions give no lower
bound on counting its period, nor an unconditional exponential
time lower bound on counting arbitrary periods.

## 1. Upper bound

Every orbit of mass N has at most binom(2N-1,N-1)<4^N states by
counting weak compositions. The ordinary sweep is a permutation,
so direct iteration finds the primitive period with O(N) bits
of counter and polynomial space for the current state. The same
algorithm checks the cap and silence throughout the cycle.
This proves membership in PSPACE and polynomial space for the
exact function, including if the restrictions are made part of
the decision problem.

## 2. A small reduction from counting models

Let phi be a CNF on n>=1 variables. Keep an n-bit assignment x
and a wait bit b. Apply

    b XOR= phi(x),
    if b=0 then x = x+1 modulo 2^n.

Each operation is reversible. From x=0,b=0 a false assignment
takes one tick and a true assignment takes two. The assignment
visits all values with b=0 in increasing order and returns after
exactly

    2^n + #satisfying assignments.

The extra tick at a true assignment has b=1, proving primitivity.
The [Boolean circuit builder](frontier_logic.py) compiles this
permutation and the [sweep compiler](frontier_circuit.py) gives
an ordinary primitive period P with computable factor K. The
answer is P/K-2^n.

For clarity, the builder always starts from a Boolean formula for
a permutation H and one for its inverse. Any acyclic circuit can
compute its outputs into zero temporary bits, one fresh target
per operation, using NOT, controlled NOT and Toffoli. Copy the
desired outputs by XOR to a separate destination, then reverse
the computation to clear the temporaries. This realizes

    (x,y) -> (x,y XOR H(x)).

Start with y=0, apply this construction, then use H^(-1) on y to
clear x by the same construction. Swap the registers using three
controlled NOT gates per pair. All auxiliary bits have returned
to zero. Polynomial circuit sizes suffice for both directions,
and the period on this clean subspace is the primitive period
of H.

## 3. A long computation with a short instruction selector

Let f be a total m-bit successor given by an ordinary Boolean
circuit. It may be many-to-one. Take an initial m-bit input x.
At the end we want the integer R in the low k bits of

    f^(2^m)(x),             1<=k<=m.

The [schedule](frontier_space.py) uses m+2 registers of m bits,
called X,Y and T_0,...,T_(m-1). A basic instruction acts on
two distinct registers by

    E_0(A,B) : B XOR= f(A).

This is its own inverse. Define instruction lists recursively
using separate temporary registers at each depth.

    E_(i+1)(A,B) =
        E_i(A,T_i)
        E_i(T_i,B)
        E_i(A,T_i)

The list has length 3^(i+1) and is self-inverse, by induction.
With temporaries initially zero it adds f^(2^(i+1))(A) by XOR
to B and restores the temporaries. Indeed the first call writes
the halfway state to T_i, the second writes the desired result,
and the third clears T_i.

Put H=3^m. A single polynomial-size Boolean circuit selects and
executes instruction j of E_m(X,Y) given 0<=j<H. Start with
(A,B)=(X,Y). For i=m-1 down to zero, if the next ternary digit
of j is 1, set A=T_i. For digit 0 or 2 set B=T_i. This follows
the appropriate recursive call, leaving distinct source and
destination at each stage. The digits are accessible in binary
by comparison and subtraction of 3^i or 2·3^i. Multiplexing the
current source and keeping one selection bit per destination
suffices. Finally evaluate f once and XOR it into the selected
destination. Each selected instruction is its own inverse with
the selector fixed. No exponentially long list is constructed.

## 4. Encode the output in the primitive period

Use a main binary clock c cycling from 0 through 2H and a k-bit
delay register d initially zero. Interpret R temporarily as the
integer in the low k bits of Y. Each tick performs these operations
in order.

1. For d=0, execute instruction c of E_m if 0<=c<H, or
   instruction c-H-1 of the same list if H<c<=2H.
2. At c=H only, cycle d on the interval [0,R], leaving larger
   d unchanged.
3. For d=0, cycle c on [0,2H], leaving larger c unchanged.

The first operation is self-inverse and leaves both clocks alone.
The next two operations are conditional cycles with controls that
they preserve. Thus the whole tick is a permutation on all bit
strings. Inverting each operation in reverse order gives an
explicit polynomial-size inverse. Binary comparisons, bounded
increments and the selector of Section 3 implement the forward
and inverse circuits.

Start with X=x and all other bits zero. After H ticks Y has the
desired final configuration. The main clock pauses at H for
R+1 ticks. The second copy of the list uncomputes the first,
restoring the registers, and the main clock first returns to
zero. Thus the primitive tick period is exactly

    2·3^m + 1 + R.

The reversible builder of Section 2 produces a NOT, controlled
NOT and Toffoli circuit of polynomial size. The ordinary sweep
simulation therefore gives a single period P with

    R = P/K - (2·3^m + 1).

The binary numbers here have polynomially many bits. The initial
section code can be expanded and decoded in polynomial time in
the constructed width, so the reduction permits a literal list
of ordinary occupancies as input.

## 5. Complexity consequence

Take any deterministic polynomial-space machine that halts and
writes a polynomial-length binary result. Encode the configuration
on m bits with m polynomial in the input length, including the
output in the low k bits at halting. Fixed-length output can be
obtained by padding or by including the output length. The
one-step transition has a polynomial-size Boolean circuit
constructed in polynomial time. For example, store the tape
symbols, head position and finite control, and select each new
cell by a comparison with the head position and the finite
transition table. Extend the transition to all bit strings,
using the identity at halting configurations.

A halting deterministic computation cannot repeat a nonhalting
configuration, so by time 2^m the answer has stabilized.
Section 4 recovers it from one exact ordinary period. In the
one-bit decision case, comparing P to K(2·3^m+1) recognizes
acceptance, which proves PSPACE-hardness directly from the
definition. Combined with Section 1 this proves the theorem.

The same simulation also gives hardness for computing the full
ordinary endpoint at a binary time. At exactly K·3^m sweeps
the encoded register Y contains the desired configuration. The
section encoding and the instruction bits can be read in polynomial
time from that endpoint. This consequence concerns the full state,
since the terminal observation in these examples is constant.

## 6. Reproduction

```python
from frontier_logic import counting_circuit

# (a OR b) AND (NOT a OR c) has four models.
f = counting_circuit(3, ((1, 2), (-1, 3)))
state = start = (0,)*f.wires
for i in range(12):
    assert i == 0 or state != start
    state = f.apply(state)
assert state == start
```

Run `python -m unittest test_frontier_logic test_frontier_space`
for [reversible arithmetic and CNF tests](test_frontier_logic.py)
and [schedule tests](test_frontier_space.py) on both invertible
and many-to-one successors. They compare primitive closure, the
intermediate configuration at H and cleanup of every auxiliary
wire. The [sweep-level tests](test_frontier_circuit.py) cover
the separate circuit-to-clock step.
