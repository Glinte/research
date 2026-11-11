# Complete ordinary dynamics through width four at binary mass

Every nonnegative state of width at most four now has exact orbit
membership, phase, primitive period, long powers and terminal-one counts
in polynomial work in the bit lengths of its mass and the supplied time.
No mass-sized orbit or section catalogue is constructed.

The new ingredient beyond the rotation chamber is a complete treatment
of its boundary at width four. The only long section cycle there is
an ordinary two-cell cycle with a direct modular coordinate. All others
have at most four section states, even when their physical clocks are
arbitrarily large. This is a solved low-width subsystem, not a general
canonical counting algorithm.

Implementation: [four_cell_dynamics.py](four_cell_dynamics.py).

## 1. Complete section partition

Leading zeroes stay zero and can be removed. A zero or one-cell remainder
is fixed. Otherwise normalize a positive-head state (h,v) to (1,z) by
exactly h-1 sweeps, where z=J^(h-1)v. Saturated injection computes this
without iterating h-1 times. The head-one first return is

    T(z)=J^z_0 A(0,z_tail),       clock z_0+1.             (1)

At physical width four write z=(a,b,c). Its entire transition table is

| Condition | T(a,b,c) |
| --- | --- |
| a=0 | (0,A_2(b,c)) |
| a=1, b=0 | (1,0,c) |
| a=1, b=1 | (c+2,0,0) |
| a=1, b>=2 | (b,0,c+1) |
| a>=2, b=0 | (1,c+1,a-2) |
| a>=2, b=1 | (c+2,1,a-2) |
| a>=2, b>=2 | (b,c+2,a-2) |

This follows directly from (1): at a>=2 the two explicit injections
have saturated the three-cell tail; the remaining a-2 injections add
to its last cell. The table partitions all nonnegative triples.

Its invariant pieces, with M=1+a+b+c, are:

* a=0: the two-cell sweep on (b,c), with unit weight. It has its
  fixed zero-head state and, at positive mass, one positive-head cycle.
* a=1,b=0: one fixed section state, with physical period two.
* (1,1,M-3) <-> (M-1,0,0), for M>=3: one physical cycle of period M+2.
* a>=2,b=1: the pair (a-2,c) swaps. Its sum is M-4 and its weight is
  3 plus the first pair coordinate.
* (1,b,c), b>=2, and (b,0,c+1): the two-step return swaps (b-2,c).
  Its sum is M-4 and its combined weight is 5 plus the first coordinate.
* a,b>=2: the preceding three-coordinate rotation chamber, with
  word (a-2,b-2,c), mass M-5, and weight 3 plus its first coordinate.

The pieces are disjoint and exhaustive. In the two-step swap piece,
the intermediate state has first coordinate at least two and second
coordinate zero, so there is no earlier visit to its chosen section.
Thus its two or four T steps are primitive. Ordinary excursions likewise
have head greater than one between endpoints, preserving primitive
periods and phase addresses.

At physical width three, T(a,b)=(b+1,a-1) when a>=1. This is the
two-coordinate rotation chamber. The exceptional a=0 state is fixed.
At width two, the positive-head pair gate is a single mass-M cycle.
Together with leading zeroes these statements prove complete coverage.

## 2. Explicit census and clock bounds

Let K_N(M) be the number of all ordinary cycles on width N and mass M.
For M>=1, K_2(M)=2 and K_3(M)=floor(M/2)+3. At width four and M>=4,

    K_4(M) = 3 floor(M/2)+5
             + (binom(M-3,2)+2 [3 divides M-5])/3.        (2)

The final term is zero at M=4 and is the number of three-coordinate
necklaces of mass M-5 at larger masses. The exceptional values at
M=0,1,2,3 are respectively 1,4,7,8. This is an exact eventual
quasipolynomial of period dividing six, not a fitted sequence.

For the full period distribution, start with the width-three distribution
(the leading-zero states), then add:

1. the width-two distribution at mass M-1;
2. a period-two cycle if M>=2;
3. a period-(M+2) cycle if M>=3;
4. the two weighted swap families at M>=4;
5. the three-coordinate rotation chamber at M>=5.

For a swap family with pair sum S=M-4 and weight offset c=3 or 5,
there are floor((S+1)/2) cycles of period S+2c. If S is even there is
also one cycle of period S/2+c. The chamber's necklace formula supplies
its periods M+4 and, when applicable, (M+4)/3. Colliding period values
are added. The implementation uses only a constant number of arithmetic
and binomial operations, with no mass-sized sum.

In particular every width-four primitive period is at most M+6. All
non-chamber pieces preserve their cycles under D; the only exchanged
pairs come from reversal of the three-coordinate necklaces. The census
is checked independently against the earlier full-shell fixed-point
formula, rather than assuming every cycle is reversible.

For completeness, this preservation assertion also follows algebraically.
At positive mass, the earlier mass-shell formulas give 2M+3 preserved
cycles at even M, and 2M+2 at odd M. For M>=5, subtracting the chamber's
floor((M-3)/2) preserved cycles from that count, and its total necklace
count from (2), gives
the same number of non-chamber cycles. The chamber is reflection
invariant, so every complementary cycle must be preserved. Masses
below five follow from the finite exceptional cases already listed.

## 3. Exact observations and random access

For a section tail z of arbitrary width r, duration w=z_0+1, evaluate
the first min(w,r) pre-sweep terminal bits explicitly. If w>r+1 there
is exactly one further terminal-one visit, at time r+1. Indeed after
r-1 injections into a leading-zero word the first zero is at the final
coordinate; hence at physical time r the terminal value is zero and
subsequent injections increase it by one. This gives an exact prefix
count with O(r^2) local-gate work, independent of w.

For a short section cycle, store its at most four tails and clock/count
prefix sums. Whole laps are arithmetic, and binary-time random access
uses one chosen excursion and saturated injection. The remaining long
two-cell section cycle is represented directly by (m-t,t), t modulo m;
its terminal-one bit occurs at t=1 when m>=2. Fixed states are separate.

Normalizing an arbitrary input finds its future section state; subtract
the h-1 normalization clock from that state's phase. The least section
tail supplies a canonical orbit name. Equal names give exact membership,
and phase subtraction gives the least nonnegative connecting time.
All state construction, normalization and observation work is included
in the ledger. No iterate with an unbounded exponent is an oracle.

## 4. Scope and checks

This closes all the width-four boundary cases that the earlier high-mass
chamber omitted. In particular it includes every canonical input through
width four, but does not extend the general canonical counting bound.
At width five, the [quadratic boundary family](quadratic-five-cell.md)
has an unbounded number of head-one returns. That follow-up supplies a
different arithmetic reduction instead of reusing a bounded state list.

The subsequent [complete five-cell classification](five-cell-dynamics.md)
now proves that this quadratic family, two embedded smaller systems and
section cycles of at most six states exhaust the entire five-cell domain.
It extends exact membership, periods, powers and terminal counts to every
five-cell input at binary mass and time.

Five tests exhaustively compare small cycle censuses, canonical orbit
names, phases and terminal counts, check the section observable on wider
arbitrary tails, and exercise 201-digit masses with 1001-digit times.

The [combined audit](boundary_rotation_audit.py), saved in
[results/boundary-rotation.json](results/boundary-rotation.json), enumerates
all 101269 states and 3696 cycles through width four and mass 36. Every
state's canonical orbit name, phase and reconstructed coordinate vector
agree with independent replay; the complete period and reflection
censuses agree too. The reference uses 293151 local gates. Constructor
and reflection work have separate ledgers. All ten source hashes verify,
and all 69 related tests pass.

```sh
python -m unittest test_four_cell_dynamics -q
python boundary_rotation_audit.py
```
