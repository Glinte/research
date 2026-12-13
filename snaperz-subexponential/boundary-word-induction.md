# Exact boundary induction with signed clocks

There is now a uniform constructor for some dimension-reducing programs:
it rewrites operator words without looking at example endpoints or
enumerating an orbit. It preserves both the state transformation and an
exact time cocycle. Starting from the original sweep's one-zero return,
it derives the known reductions through four deleted coordinates.
It then encounters an unsupported ordinary power. This is **not yet a
subexponential canonical counter**.

Two qualifications are substantive. First, an ordinary smaller sweep,
including its root orbit and clock, embeds in a five-instruction boundary
program. Boundary syntax or a two-mode controller alone cannot justify
efficient counting. Second, successful period induction need not give
midpoint access: the current compiler has explicit examples where the
former succeeds and the latter encounters a missing rule.

Implementation: [boundary_word_induction.py](boundary_word_induction.py).
Finite results: [boundary-word-induction.json](results/boundary-word-induction.json).

The subsequent [positive-word ceiling](boundary-depth-ceiling.md) proves
that every positive source word containing E stops within three
successive inductions under these primitive rules, even with unbounded
length and powers. Signed words escape that bound. Iterated lifts give
arbitrary depth without removing the original residual sweep problem,
so depth must not be used alone as a learning reward.

The subsequent [total-clock theorem](docs/notes/returns/return-clock-lattice.md) goes
beyond the primitive compiler: even arbitrary signed A/P/E words cannot
represent the weighted five- or seventeen-zero return on all inputs.
A new independently justified clock rule or input-dependent control is
needed for those all-domain targets, regardless of endpoint syntax.

## 1. Two boundary copies and the full tower

Write A for the ordinary left-to-right sweep, P(a,z)=(a,A(z)),
J(x)=A(x+e_0), and E(a,z)=J^a(0,z). Subscripts for dimension are omitted
when clear. For y=(a,z) in C_m define two disjoint copies inside C_(m+1):

```
B(y) = (a+1, 0, z)        mode 0
C(y) = (1, a, z)          mode 1.
```

The root obeys B(R_m)=R_(m+1). These copies are only a subset of the
larger Catalan domain. The full sweep tower is

```
D(y,t) = (a+1-t, J^t(0,z)),      0 <= t <= a.
```

While t<a, the next sweep increments t. At t=a the state is
C(E(y)), and its next sweep is B(P E(y)). Thus the first return of A
to B is the lower word E followed by P, with physical weight a+1.
There is no intermediate B visit: at 1<=t<=a, the suffix head is
positive, and the final state has outer head one.

Every larger Catalan state lies in exactly one such tower. To recover its
base, apply the inverse injection to its suffix until that suffix's head
first becomes zero. An inverse injection is inverse sweep followed by
decrementing the head; it reduces suffix mass by one. A positive suffix
head makes this step legal. The initial zero is unique because a forward
injection makes that head positive and subsequent injections keep it
positive. The outer head and the number of inverse injections determine
a. This also proves that the displayed first-return description covers
the whole original domain, rather than a selected root trace.

The implemented compiler uses B and C, not the full tower. A power of A
can enter the interior D(y,t), which is the precise missing case.

## 2. Uniform rewrite rules

Give each primitive its *natural signed clock*: A^q and P^q have clock q,
E has clock its input head, and E^-1 has clock minus the head of its
recovered preimage. These clocks compose by addition along execution.
They are physical sweep durations only for a separately certified seed
and its induced returns. An arbitrary endpoint word has no such promise.

All programs in the following table are written in **execution order**.
The power q may be any integer.

| Upper instruction | Input mode | Lower program | Output mode |
|---|---:|---|---:|
| P^q | 0 | P^q | 0 |
| P^q | 1 | A^q | 1 |
| E | 0 | P, E | 1 |
| E | 1 | P | 0 |
| E^-1 | 0 | P^-1 | 1 |
| E^-1 | 1 | E^-1, P^-1 | 0 |
| A | 1 | P | 0 |
| A^-1 | 0 | P^-1 | 1 |

Each row preserves the endpoint and the signed clock for **every** lower
Catalan state. Here is an algebraic proof, independent of the tests:

* P B = B P and P C = C A follow by applying a sweep to the suffix.
* A C = B P follows from the first gate on (1,a), followed by the tail
  sweep. Since the head of C(y) is one, E C = A C = B P as well.
* To compute E B(y), start the injections at (0,0,z). The first injection
  produces (1,0,A z). Every remaining injection keeps the outer head one
  and injects into the suffix. There are a remaining injections, so the
  result is C(E(P(y))). Its clock a+1 equals P's unit clock plus E's
  input head a.
* Inverting these bijections proves the negative rows, including their
  negative recovered-head clocks. Inverting A C = B P gives the last row.

Free inverse cancellation and merging adjacent A or P powers preserve
the clocks. Replacing a power by its residue modulo a finite permutation
order does **not** preserve its clock; the implementation never does that
without retaining the full weight.

An unsupported A power is a missing proof obligation, not a counterexample
to any possible further reduction. For example A^5 beginning on C performs
one supported step to B and can then enter the tower interior.

## 3. First returns and the original seed

Compile a source word W from mode 0. If its output mode is 0, that single
W step is a first return to B at source-word boundaries. If its output
mode is 1, also compile W from mode 1. When both compilations succeed,
the second ends in mode 0, and their concatenation is the first return
after two source steps. The number of mode switches is independent of
the lower state, so this conclusion is uniform.

This is first return **at source-word boundaries**. To inherit physical
first return, W must already represent a certified physical return map.
Then the new B copy is a subset of the preceding physical section, and
no unobserved intervening physical visit is possible.

The raw-coordinate sequence starting from the proved seed is:

| Deleted coordinates | Lower program, execution order | Physical clock | Source steps used |
|---:|---|---|---:|
| 1 | E, P | a+1 | initial sweep tower |
| 2 | P, E, A, P² | a+4 | 2 |
| 3 | P², E, P³ | a+5 | 1 |
| 4 | P³, E, A^5, P^4 | a+12 | 2 |

Conjugating by a tail power recovers the previously established normalized
families F_(3,1), F_(5,0), and F_(7,5). No sample trajectory or parameter
fit is used to construct this table. The next attempt stops at A^5.
The certified eight- and sixteen-coordinate maps remain available as
seeds; this compiler does not derive their larger section certificates.

At residual table width four, the seed above yields exact original counts
through width eight and reports the missing rule at width nine. Increasing
the residual table width extends this finite range but incurs Catalan
table growth. Starting from the sixteen-coordinate certificate does not
resolve its A^435 instruction either.

## 4. Root-preserving lift: a short boundary word can contain the problem

Define L on primitive words by the following execution-order substitution:

```
L(P^q)   = P^q
L(A^q)   = P, E^-1, P^q, E, P^-1
L(E)     = P^-1, E, E, P^-1
L(E^-1)  = P, E^-1, E^-1, P.
```

Extend L by concatenation. Applying the rewrite table proves

```
L(W)(B(y)) = B(W(y)),
clock(L(W), B(y)) = clock(W,y).
```

The proof is constructive and uniform; it does not use supplied output
states. In particular, L(A) is a five-instruction P/E program whose
primitive root period is exactly p_m. At step t, its state is B(A^t R_m),
and each complete instruction word has clock one. When p_m is even, the
original midpoint terminal coordinate is also retained by B for m>=2.
Thus original root counting reduces, with one extra coordinate, to
root counting and midpoint access for this constant-length boundary word.

This is an equivalence warning, **not a hardness theorem**: no exponential
lower bound for p_m or for computing it is assumed or obtained. It shows
why a proof of small controller size or few top-level operators cannot
replace an evaluation-cost bound. After one reduction, the embedded word
is simply A again, which is unsupported by this boundary compiler on B.

## 5. Counting, midpoint access, and charged work

After successful induction to width b, the implementation explicitly
constructs C_b and weighted permutation tables. Composition carries both
destination and signed weight. Binary exponentiation handles positive
or negative A/P powers; a weighted inverse negates the predecessor's
weight. The cost of building these tables is charged and bounded by an
explicit state budget. There is no uncharged A^q oracle.

Walking the residual root cycle gives its total weight. Multiplying its
number of steps by the one-or-two source-step factors gives the original
source-word cycle length, without visiting all those source states.
Midpoint access locates a residual edge covering half the total weight
and unfolds the induction layers. At a two-step layer it must evaluate
the first compiled word to choose the correct half. This extra evaluation
is a real construction obligation.

For the canonical seed, the selected edge is decoded into the physical
section, then its bounded remaining physical sweeps are executed and
charged. The terminal coordinate gives epsilon and the exact pulse count
(1+epsilon)p_n-n+1. For other words, the signed clock has no automatic
physical interpretation.

An exhaustive finite check of 1,364 signed P/E words of lengths one through
five at dimension six, using residual width three, found:

| Compiler outcome | Words |
|---|---:|
| Exact weighted root cycle | 386 |
| Unsupported cycle reduction | 978 |
| Positive edge weights and positive even cycle clock among exact cycles | 68 |
| Exact midpoint access among those 68 | 64 |
| Unsupported midpoint access among those 68 | 4 |

Every claimed cycle and midpoint was independently replayed. For example,
the word P², E, P^-1 has positive clocks and a successfully counted cycle,
but an intermediate midpoint query reaches an unsupported A^-1 on mode 1.
The API preserves the proved period and explicitly reports missing access;
it does not invent a physical readout. This is a limitation of these
particular rewrite rules, not a midpoint impossibility result.

A large-power control embeds A^(10^100+3) at dimension four and reduces
to a five-state table at dimension three. The weighted cycle is
5(10^100+3); table construction uses 10 local gates and exponentiation uses
2,200 table-entry compositions. The largest table weight has 333 bits;
the summed cycle weight has 335 bits.
The distinction between huge represented time and actual construction
work is visible. This control is a formal weighted word, not a new
physical counting certificate for a large original width.

## 6. What would turn this into an asymptotic result?

Start from the proved one-zero physical seed, or one of the fixed larger
certified seeds. Suppose its program admits induction to b=o(n), the
total description size of all period **and access** compilations is
exp(o(n)), and their integer bit lengths are exp(o(n)). The compiler and
the C_b residual tables then take exp(o(n)) bit operations, including
construction, and yield the complete canonical count. For fixed b and
polynomial description/bit bounds, the same argument is polynomial.
The table factor is Catalan(b), not the original physical period. For
these fixed seeds, the final physical remainder is at most n plus a fixed
constant, so recovering the readout introduces no hidden long orbit walk.

These are sufficient conditions, not established properties of the
canonical programs. At present even the finite boundary closure fails
at the displayed A^5. A useful next rule must handle tower-interior powers
and remain controlled under subsequent induction, including midpoint
queries. Merely adding another supplied finite seed postpones this issue.

A subsequent [interval obstruction](tower-interval-obstruction.md) rules
out making these towers into a small explicit interval representation by
reordering their bases or phases. It permits arbitrary local orders at
two nested levels and still forces Omega(C_n) pieces. Thus any successful
tower extension needs additional arithmetic structure or a canonical
restriction, rather than a better local rank order.

For a future learning experiment, score proposed transformation rules on
verified endpoint **and clock** identities, reduction depth, generated
description size, and access closure. The known reductions are positive
controls. The five-instruction lift is a control against mistaking short
syntax for progress. This gives a concrete synthesis objective beyond
predicting return durations, but does not itself show that ML will find
the missing rule.

## Reproduction

```
python -m unittest test_boundary_word_induction -v
python boundary_word_audit.py --output results/boundary-word-induction.json
```

The tests cover the complete sweep-tower partition and every primitive
rewrite on all Catalan states through lower width six, signed weighted
tables, composed lifts, the physical
period and midpoint for the canonical controls, large binary powers,
explicit budget refusal, and the period/access distinction.
