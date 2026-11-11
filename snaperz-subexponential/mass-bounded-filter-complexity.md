# Total mass improves the sufficient filter parameters to o(n)

**Theorem.** The root-seeded static-window constructor has bit cost

    poly(n) exp(O(w log(1+n/w))),                 1 <= w <= n.       (1)

This includes all table construction, image projection, fixed-point
rounds, and both final counts. Consequently **w=o(n)** is sufficient
for subexponential counting if the canonical set has a static-window
representation of that span. The earlier sufficient w=o(n/log n)
condition was unnecessarily strong.

The same refinement applies to the hierarchical constructors. With
k=min(n,b+h+1), their cost is

    poly(n,b,h) exp(O(k log(1+n/k))).                              (2)

In particular b+h=o(n) suffices, provided the canonical representation
exists on a specified tree. The tree is part of the input or supplied
by a polynomial-time construction; this does not search all trees.
The static hierarchical constructor is h=0.

**No such representation bound has been established.** These are sharper
upper bounds for the existing conditional algorithms. They are not lower
bounds on every implementation, and do not prove a subexponential
Snaperz counter. The separate [span audit](window-hull-spans.md) finds
large exact minimum spans at finite widths, including within the erodible
section promise.

## 1. Count the mass budget, not a coordinate cube

There are exactly

    B(n,r) = binomial(n+r,r)                                       (3)

nonnegative r-tuples with sum at most n: append a slack coordinate to
obtain a weak composition of n into r+1 parts. For r>=1,

    log B(n,r) <= r log(e(n+r)/r).

When r<=n this is O(r log(1+n/r)); r=0 gives B(n,0)=1. A fixed number
of independently chosen such tuples only multiplies this exponent by
a constant. For r=O(k), k<=n, this gives

    B(C n,C' k) = exp(O(k log(1+n/k)))                              (4)

for fixed positive constants C,C'. Polynomial factors in n contribute
only O(log n) to the logarithm of the running time.

If k=o(n), put u=n/k. Then u tends to infinity and

    k log(1+n/k) / n = log(1+u)/u -> 0.                            (5)

Thus every strictly sublinear parameter suffices for the stated upper
bounds. For example k=n/log n and even k=n/log log n satisfy (5).
For k=Theta(n), these upper bounds are exp(O(n)); this fact alone does
not prove an exponential lower bound.

## 2. Static windows: the existing implementation already obeys (1)

In [window_support_closure.py](window_support_closure.py), every table
entry is witnessed by an actual Catalan state. Its w cells have total
mass at most n. There are at most n B(n,w) table entries and therefore
at most n B(n,w)+1 fixed-point rounds.

At a layer of the projection DAG, the state is

    (input mass, last w-1 inputs, carrier, last w-1 outputs).

Both memories have mass at most n. For the output memory this follows
even on a partial input: the sweep gates conserve nonnegative mass,
so the emitted prefix and carrier cannot exceed the mass read so far.
There are at most

    (n+1)^2 B(n,w-1)^2

states per layer. Each tries at most n+1 values. Prefix-table lookahead,
tuple construction, layer storage, coaccessibility, and arithmetic on
O(n)-bit path counts add polynomial factors. Multiplying by the number
of rounds bounds total work by poly(n) B(n,w)^3. This proves (1),
including synthesis, without changing the existing static algorithm.

The bound is uniform through w=n. It improves the old loose
exp(O(w log(n+1))) estimate, which treated coordinates as independent
even when their sum would exceed n.

## 3. Supplied joint windows: avoid enumerating impossible words

The inverse-cone translation has span s=min(n,w+2h), and compiles a
supplied predicate D to A^h D. The exact terminal table still tests
(A^-h y)[-1]=1, so both original counts are preserved. For invariant
D, the translated set equals D.

The original compiler looped over all (n+1)^s words and then discarded
those with excess mass. That loop would not satisfy the sharper bound.
It now uses [bounded_mass_words](mass_window_words.py), an iterative
lexicographic generator producing only B(n,s) candidates per window,
with O(s) delay and O(s) working coordinates.

The total compilation and counting cost is therefore input reading plus

    poly(n,w,h) exp(O(s log(1+n/s))).                              (6)

For very large supplied h the polynomial factor in h is real: the
compiler literally replays h inverse sweeps for each cone. An invariant
representability promise does not require this replay or supplied tables;
the root-only static constructor at span s already suffices.
Thus w+h=o(n) is sufficient for the invariant joint-window route.

## 4. Hierarchical and temporal interfaces also have bounded mass

For the temporal tree constructor let H=h+1 and retain b+H cells at
each subtree boundary, as in its [proof](temporal-tree-filters.md).
A static support summary contains mass, prefix deficit, and the two
boundary words. The scalar entries have polynomially many choices.
Each word has mass at most n, because the support pass discards joins
of total mass above n. Even if the words overlap, counting them
independently gives B(n,b+H)^2 as an upper bound.

Each external context contains at most H cells on each side. Interface
words come from coaccessible static support, but successively combining
ancestor interfaces need not produce a globally realizable context.
The implementation now rejects a context whose total mass exceeds n
before expanding it. This is sound: no full mass-n state has that
outside word. Each generated child context consists of cells from an
expanded parent context (mass at most n) and one guessed interface
(mass at most n). Even rejected candidate contexts therefore have mass
at most 2n, which is harmless in (4). Without this early rejection,
the old implementation's independent ancestor guesses would not
justify the sharper mass bound.

Interface guesses, contexts, summary pairs,
and their compatibility indices range over a fixed number of these
bounded-mass words, independent of tree depth. The algorithm's products
and memoized calls therefore obey (2) for each projection pass. It does
not iterate over an unconstrained (n+1)^(b+h) cube.

For the number of closure rounds, an internal node's history is fixed
by two initial child masses and the initial cell strips around its two
outer cuts and middle cut. There are at most 2b+6h such cells, with
overlaps removed; their combined mass is at most n. Thus the number of
realizable history words is at most

    (n+1)^2 B(n,min(n,2b+6h)).

Leaf histories use at most min(n,2h+1) initial cells. Every root-seeded
table row is realizable, so O(n) times these bounds also bounds productive
rounds. Multiplying by the projection bound proves (2). Literal cone
replay and construction of history tuples supply the stated polynomial
factor in b,h. For arbitrary supplied tables their reading cost must
be added, since they may contain nonrealizable rows.

## 5. What this changes in the research target

The current sufficient targets are static span w=o(n), or hierarchical
boundary plus horizon b+h=o(n). A logarithmic loss in a future structural
theorem need not destroy the subexponential algorithm.

What remains unresolved is canonical representability, or a proof that
a broader sound domain has subexponential size. A completed invariant
domain can still contain foreign cycles. Large finite minimum spans do
not establish an asymptotic lower bound; random chains cannot remove a
state accepted by every sound predicate in the same window family.
