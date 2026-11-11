# A single first-deletion endpoint already resists universal compilation

The lazy counter needs the time and endpoint of a first deletion. Could
compiling this event map be substantially easier than compiling arbitrary
powers of the sweep? For two precise universal representation classes,
the answer is no, even when the event time is known and only linear in
the width.

Write

    tau(x) = min {t>=1 : (A^t x)_last=1},
    D(x) = (A^tau(x) x) with its final one removed.

The promise is that x is Catalan and tau(x) is finite. There is no promise
that subsequent erasure empties x, or that x lies on a canonical root
cycle.

**Theorem.** In the binary Dyck encoding used by the preceding sweep
theorems:

* At width n>=9k+6, any deterministic subsequential transducer computing
  D on every promised input needs at least 2^k states. Arbitrary output
  delay and terminal emissions are allowed.
* At width n>=10k+6, the relation
  `J(x,y)=1[y=A^tau(x) x]` has spatial rank at least
  `binom(k,floor(k/2))` over every field, at the aligned binary cut after
  13k+6 positions. Every tested input and output is Catalan. In particular,
  an exact matrix-product operator for this relation needs that bond
  dimension, even with position-dependent matrices and signed weights.

Every input in either witness family has **tau(x)=k**. Thus the bounds
remain true if the solver is supplied the exact delay k as a parameter.
For the relation we retain the terminal one, so input and output lengths
match. Removing or appending this known final coordinate translates to
the actual deletion endpoint.

Both bounds also hold with the additional input promise **chi=eta=0**
when k>=2, and with the stronger promise that the input starts **exactly
in the certified sixteen-zero section** when k>=15. These restrictions
require no additional width or constructor work. They do not supply an
erodibility or canonical-cycle promise.

Taking k proportional to n gives exponential explicit representation
size. These are compilation bounds, not computation-time lower bounds:
literal evaluation of these particular k=O(n) events takes O(n^2) gates.
They neither establish exponential canonical periods nor exclude an
implicit nonlinear evaluator or scalar counting algorithm.

The erodible-only restriction is substantive. Some witnesses have a
shielded prefix; the theorem does **not** settle the long canonical-derived
waits in the lazy counter. General driven queues can have shielded states
that later arrivals release, so a universal queue endpoint interface
must nonetheless handle this case.

The later [erodible event-rank theorem](erodible-event-rank.md) supplies
a separate two-root timer that preserves erodibility and gives an
exponential spatial-rank bound even with the clock supplied. It does not
alter the domain or claim erodibility for the universal guard below.

The [whole-cell event extension](physical-event-rank.md) now combines the
same universal guard with a different physical transport family. It
proves exponential rank at an aligned physical-cell cut too, with known
delay, and shows that every guarded endpoint has scalar fibre clock 2k.
That extension retains the finite-event promise rather than erodibility.

## 1. A guard and timer with no hidden constructor

For any Catalan x of width m and k>=1, form

    Z_k(x) = (k+3, 0^(k+1)) || x || (0) || R_(k+1),
    R_(k+1) = (k+1, 0^k).

This state has width and mass m+2k+4. The first k+2 cells have excess
mass one. The block x preserves that excess, the following zero removes
it, and the final root is Catalan. Thus every prefix satisfies the Catalan
inequality. Construction takes linear work; no power of A is evaluated.

For 0<=j<=k the exact physical state is

    A^j Z_k(x)
      = (k+3-j, 1^j, 0^(k+1-j))
        || A_m^j x || (0)
        || (k+1-j, 1^j, 0^(k-j)).                          (1)

Here is an induction using the actual boundary gates. Before each of
these k sweeps, the large left head is at least four. Its sweep sends a
unit through the current run of ones; the next `(1,0)` gate leaves that
pair fixed, ending propagation. After the sweep the guard still ends
in zero, so its boundary with x is inert. The image of x has last value
zero or one, and both `(0,0)` and `(1,0)` are fixed by the gate. Therefore
the separating zero stays zero, and the timer evolves independently.
The timer follows the ordinary root cone through its all-one state.

Its last coordinate is zero at j=0,...,k-1 and one at j=k. Consequently

    tau(Z_k(x)) = k,
    D(Z_k(x)) = (3, 1^k, 0) || A_m^k x || (0) || 1^k.     (2)

The complete k-sweep image of x is an explicit contiguous part of the
first-deletion endpoint. This holds for arbitrary Catalan x, including
x whose own sweep cycle never has a terminal one.

## 2. Fixed binary contexts preserve the streaming witness

Let W be the Dyck encoding. Equations (1)--(2) say

    W(Z_k(x)) = L_in W(x) R_in,
    W(D(Z_k(x))) = L_out W(A^k x) R_del,

where

    L_in  = 1^(k+3) 0^(k+2),
    L_out = 1110 (10)^k 0,
    R_in  = 0 1^(k+1) 0^(k+1),
    R_del = 0 (10)^k.

In particular `|L_in|=|L_out|=2k+5`. These are fixed strings independent
of the embedded input.

The [powered-transducer theorem](binary-sweep-transducer.md) constructs
2^k prefixes U_sigma, each of length 11k+1, and two common completions
v_0,v_1, at width m>=7k+2. Their powered outputs have the form

    O_sigma Y_(sigma,0),  O_sigma Y_(sigma,1),

where every O_sigma has length 10k+1, the two Y words begin with different
bits, and the Y_(sigma,0) are pairwise distinct. Their distinguishing
zero-response prefixes have the same length, so appending R_del does
not destroy distinctness. All witnesses have polynomial construction
cost individually; the theorem does not assume a precomputed catalogue.

Feed `L_in U_sigma` to a proposed first-deletion transducer. For each
sigma its two complete outputs have longest common prefix length

    ell = |L_out|+|O_sigma| = 12k+6.

Suppose two signatures end in the same machine state after these input
prefixes. The residual outputs r_0,r_1 on the two common remaining inputs
`v_i R_in` are then the same for both signatures, including terminal
emissions. If e_sigma is the output already emitted, then

    ell = |e_sigma| + lcp(r_0,r_1).

Thus both e_sigma have the same length. For either signature, the suffix
of its first complete output beginning at ell is the same suffix of r_0.
But these suffixes are the distinct `Y_(sigma,0) R_del`, a contradiction.
All 2^k machine states must therefore differ. This argument handles
arbitrary emission delays directly; it does not assume a cheap buffer
that strips an arbitrary output suffix.

The outer width is n=m+2k+4>=9k+6. Larger widths use the already proved
padding of the inner witnesses.

## 3. The event relation inherits a Catalan-only identity submatrix

For the before-deletion state, replace R_del by

    R_out = 0 (10)^(k+1).

Both the input and output have length 2n. Start with the central-binomial
identity submatrix from [the spatial-rank theorem](binary-power-rank.md),
whose embedded width is m>=8k+2 and whose aligned cut is after 11k+1 bits.
Prepend L_in to every input row and L_out to every output row; append
R_in and R_out to the respective columns.

Each input becomes Z_k(x), so its first event is exactly k. Every inner
cross-spliced output was already Catalan. L_out leaves height one; the
following Dyck word preserves that height, and the first zero of R_out
returns it to zero before the balanced timer suffix. Hence all outer
cross-spliced outputs are also Catalan.

By (1), an outer proposed output is the true first-event state exactly
when its inner proposed output is A_m^k x. The new submatrix is therefore
the same identity matrix, of size

    B = binom(k,floor(k/2)) >= 2^k/(k+1).

Its rank is B over every field. The aligned cut has moved to
`(2k+5)+(11k+1)=13k+6`, and n>=10k+6. Any separated linear representation
at that cut, including a matrix-product operator, must have dimension B.

## 4. Scope for the counting project

The preceding universal power bounds did not by themselves assert a
bound for a stopping-event map. The explicit guard/timer reduction supplies
that missing connection. Replacing a universal sweep-power table with a
universal first-deletion endpoint table does not permit a small exact
finite-state or spatial linear representation in these coordinates.

The theorem does not cover:

* A solver required only on the canonical-derived erodible jobs.
* Computing only the delay, with no endpoint or endpoint relation.
* Nonlinear implicit programs, another encoding or variable order, or
  approximate models used to suggest identities.
* A scalar aggregate that gives the pulse count without these interfaces.

The first exclusion matters particularly here. For example Z_1(1,1)
has first deletion time one but eventual erasure core six. Its timer
empties while a shielded prefix survives. Appending a timer does not
convert arbitrary inputs into erodible inputs. No erodible-only lower
bound is inferred from these witnesses.

### The root colors and the sixteen-zero section do not remove the witnesses

For k>=2, every guarded input starts `(k+3,0,0,0)`. This is one of the
proved joint-zero patterns for chi and eta. For k>=15 it starts with a
head at least eighteen followed by at least sixteen zeros, so it lies
exactly in the certified section for F_(31,435). Removing those zeros and
subtracting sixteen from the head leaves a Catalan state: the remaining
guard has positive head and still has excess mass one. Applying fifteen
tail sweeps gives its normalized residual coordinates, and D_16 decodes
them back to Z_k(x). This conversion takes polynomial work and uses no
long-time oracle.

Every input in the deterministic and rank witness families is of this
form. In the rank proof, all cross-spliced inputs are guarded Catalan
states too; the output promise remains Catalan, as before. The same
identity submatrix and delayed-output argument therefore apply without
change. Since the thresholds on k are constants, both explicit-size
bounds remain exponential in n under either input restriction.

This strengthens the representation obstruction on the known return
section, but does not strengthen it to c=0. Nor does it require the
event endpoint to return to that section. A section-return-only map is
a different interface from the first-deletion endpoint map studied here.

## 5. Exact verification

The [audit](first_deletion_obstruction.py) saves
[deterministic and rank certificates](results/first-deletion-obstruction.json).
It checks all 2^k streaming signatures through k=7, all central-binomial
rank witnesses through k=8, and padded instances. Actual physical sweeps
find every first event; they do not assume its time. All off-diagonal
rank outputs satisfy the Catalan promise.

Tests also check every intermediate state in (1) on all Catalan inner
states through width seven, at delays 1,2,3,6; the fixed binary contexts;
and the nonerodible control above. The audit's sweep/gate ledgers count
the explicit physical replays specified in each control, not all Python
work or the separate inner-witness constructors. Enumerating the whole
exponential witness family is verification, not the proposed counter.

An additional test checks the joint colors, the exact section threshold,
the residual-coordinate round trip, and the physical first event at
delays through 32. The additional promises follow from the displayed
guard prefix for every k above their thresholds, not from enumeration
of exponentially many witnesses at those larger delays.

```sh
python first_deletion_obstruction.py results/first-deletion-obstruction.json
python -m unittest test_first_deletion_obstruction test_binary_power_rank test_binary_sweep_transducer
```

The original subexponential counting problem remains open. The next
first-deletion attempt needs a genuine canonical/erodible restriction
or an algebraic evaluator that retains the nonlinear implicit structure.

The subsequent [reverse-erasure construction](erodible-power-obstruction.md)
proves a deterministic fixed-power bound already inside c=chi=eta=0,
using two erodible completions instead of this guard. For first-deletion
endpoints, it currently supplies finite certificates through width 58;
all-r injectivity of the normalized output pairs remains unproved.

A different [two-short-completion theorem](erodible-event-obstruction.md)
now proves an all-width deterministic state bound for the unparameterized
erodible event selector, even when its first event is at time one or two.
Supplying that clock first removes the obstruction on those witnesses.
Thus a known-clock erodible endpoint bound remains open; the guards above
cannot be assumed to preserve erodibility, and the two results do not
combine automatically. Neither new result extends this spatial-rank
bound to erodible inputs.
