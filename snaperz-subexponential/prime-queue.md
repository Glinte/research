# A terminal return as a congruence on a queue of primes

On the ordinary terminal section write the state as v||1, width n>=2.
There is an auxiliary permutation C on Catalan words of width n-1.
Its cost c(v) is computable by one scan of a forest and satisfies

    max c(v) = n²-1,       mean c(v) = 2n-1.

Use a separate initial map (w,s)=M(v) with cost 1<=s<=n. Starting
at w, iterate the **same unmarked permutation** C, adding its costs
until s is divisible by n, allowing zero iterations. If the result
is (u,s), then the first positive ordinary terminal return is

    A^(s/n)(v||1) = u||1.                                     (1)

This expresses the difficult scalar wait as a first congruence hit.
Only C and its costs intervene after the initial map. This does not
supply cheap long iterates of C or a subexponential counting result.

## 1. Remove the extra zero from the cyclic tape

Use the [binary turn T](facilitated-sweep.md) on n ones and **n**
zeros. Unlike the physical suspension, there is no distinguished
extra zero. At a Dyck start W(x) split x into its [prime
factors](prime-slices.md), writing P for the wrapper. Perform
the following operation B, with cost the width of the appended
prime, including its wrapper.

    1 || P(u) || z   -> z || P(A(1 || u))
    P(1 || w) || z   -> P(w) || z || 1
    P(u) || z        -> z || P(A u)        when u starts above one.

In words, consume one singleton and the next prime together, split
a first child singleton off its parent, or sweep the interior of
a prime independently. The [implementation](prime_queue.py) calls
this operation `emit`.

The next Dyck start under T occurs at **twice** this cost and is
the stated output. Indeed the three rules are the first-prime gate
identities of the ordinary sweep stopped just after it finishes
the first output prime. The remaining unswept suffix, followed by
that prime, is exactly the tape after the rotation. Before this
point its emitted prefix has strictly positive height. The remaining
part before the old end has negative net height, so the tape cannot
be Dyck. The tape agrees with the unwrapped scan up to that point.
The only case reaching the old end emits a nonsingleton prime,
which ends in two zeros, so both wrapping controls are inert.

Every orbit has a Dyck start. Place the circular word on its
integrated height path and take a minimum vertex. Until the control
reaches a minimum, each controlled swap preserves all minima. The
changed height in 110 <-> 101 is at least the control's starting
height, which is above the minimum. Thus the scan reaches a Dyck
cut. In particular B is a genuine first-return permutation.

## 2. First singleton by a minimum over primes

At a Dyck start x, take the earliest time in B-cost units, including
zero, with a singleton at the front. Each current prime q contributes
one candidate, given by its starting offset in x plus the entry below.
Write k=|q| and h=q_0.

    0                         if h=1,
    (h-2)n + k-1              if h>=2 and q=(h,1^(k-h),0^(h-1)),
    (h-1)n                    otherwise.                     (2)

The answer is the minimum. Until the first front singleton, a prime
with h>=3 makes a complete pass, returning to its original position
modulo n with head one lower. At head two it splits off singletons
one by one, until it either reaches a singleton remainder or can
send a nonsingleton remainder to the back. In the first case its
interior was all ones and the front event is at offset k-1 within
that pass. In the second the first emitted singleton arrives at
the front at the start of the next pass. After h-2 independent
interior sweeps the interior is all ones precisely for the middle
shape in (2), by the inverse all-one ramp. At every such operation
the consumed and appended widths agree, including a split when
counting the unconsumed remainder in place. The other primes do
not affect these candidate times before the minimum.

Start at 1||v, take one B step, then use (2) to reach the next
front singleton 1||C(v). The total cost is c(v). The formula gives
existence for every orbit and a linear scan for the cost. The
endpoint implementation spends up to O(n²) B steps. If the first
step appends a prime of length n, the maximum total cost is n²-1
by (2), attained on v=R_(n-1), with C(v)=O_(n-1). Otherwise the
first remaining prime has width at most n minus the initial cost,
giving a strictly smaller bound.

The induced map C is a permutation. Its return towers include all
binom(2n,n) tapes, and each unit of cost is two T turns. Thus

    sum_v c(v) = binom(2n,n)/2.

Dividing by the Catalan number of order n-1 gives the claimed mean.

## 3. Restore the terminal boundary

At 1||v let a **marked** step just rotate that singleton alone
to the end, for cost one. Continue with B until the next front
singleton, returning its suffix and total cost as M(v). The last
singleton in v||1 guarantees s<=n by (2).

To follow ordinary sweeps, keep a boundary after n positions and
process the prime queue one output prime at a time. Whenever at
least two positions of the current row remain, the table is exactly
the ordinary rule. A singleton input can consume its next prime
since both are in the remaining forest. Whenever the unswept input
consists of just one singleton, it finishes the output as a terminal
one and must use the marked rotation. These are precisely the
terminal-one outputs, since the table otherwise either appends a
nonsingleton or leaves a nonempty unswept remainder after a split.
At a completed row the queue holds the ordinary swept word.

Place the initial marked step just before starting the row v||1.
A later front singleton needs the marked rotation exactly at a
positive multiple of n in elapsed cost. Just before that rotation
the suffix is the new row without its terminal one. This proves
(1), including firstness and the case of no intervening C steps.

## 4. Counting scope

Given a C cycle with costs and prefix sums, one can solve the
congruence by arithmetic. For each phase offset with prefix sum a
and cycle sum D, minimize s+a+jD over nonnegative j satisfying
s+a+jD=0 modulo n. A solution exists at that offset exactly when
gcd(n,D) divides s+a. Use a modular inverse after division, then
take the minimum over feasible offsets. This still needs access
to the cycle or another way of optimizing over it.

Iterating (1) from O_n gives the physical period by summing
s/n and epsilon by parity of the number of returns. A literal C
implementation takes at least p_n/n unmarked steps. Every ordinary
input with head one requires an unmarked step at the start of its
row, and the head decrements to one within n ticks. At width 50
the implementation uses 773410 unmarked steps and 71672 marked
starts. The gap of 293552 ordinary ticks alone uses 407626
unmarked steps.

Run `python -m unittest test_prime_queue` for direct tape returns,
the linear deadline formula, the tower total, actual terminal gaps
on the entire Catalan section through width ten, and canonical
counts through width 27.
