# Deletion records by singleton insertion

Let G sweep a Catalan row and delete the last cell if positive.
Read the deletion bit each time, padding by zeros after reaching
the empty row. Write C for the Catalan series and q(w) for the
generating function by width of inputs whose first |w| bits
are w, divided by C. Use z for the width variable. On finite
records let P denote [insertion of a singleton](queue-cycles.md).

For every binary word w,

    q(empty) = 1,
    q(1w)    = z q(w),
    q(0w)    = q(w) − z sum_{v : P(v)=w} q(v).                   (1)

Here v has the same length as w. Thus q(w) is an integer polynomial
of degree at most |w|, divisible by z raised to the number of ones.
The table at horizon h takes O(1.73^h poly(h)) bit operations.
It also gives **all ordinary terminal window counts** within this
bound. The [diagonal counts used for atoms](terminal-atom-growth.md)
through width n with fixed allowance take O(1.47^n poly(n)) bit
operations. The ordinary period still needs a separate argument.

[Implementation](erasure_polynomials.py) · [Tests](test_erasure_polynomials.py)

## One step

Write A for a sweep and I for its inverse. Each row y with record
w has exactly one predecessor with a deletion, namely I(y || 1).
For a predecessor without deletion it must be empty or end in zero.
All excluded rows are x || 1. Their record is P applied to the
record of x by [queue composition](lazy-deletion-counting.md).
This proves (1), including weights. In particular P need only be
evaluated on records that occur.

The degree bound follows by induction. Divisibility follows from
the number of cells deleted and the unit constant term of C.
A zero polynomial means an impossible record. A coefficient has
O(h+1) bits, for example by multiplying the raw counts through
degree h by 1/C = 1−z C. At each level copy the old table to
the zero branch, place its z multiple on the one branch, then
subtract that multiple at the zero branch of each image under P.
The [record language bound](mass-kernel-carrier.md#finite-growth-certificate)
proves the cost. The number of generated entries before cancellation
is at most three times the previous table size.

The ordinary terminal bit on the first output is the first
deletion bit b. For the remaining ordinary outputs the new
record is the old tail with P applied b times. Thus one may
group all records by their resulting ordinary observation words.
This yields the same normalized polynomials as the
[inverse cone construction](terminal-boltzmann-law.md), by a
different recurrence. For three bits, ordinary 111 has polynomial
z−z²−z³, whereas deletion 111 has polynomial z³.

## Counting by pairs

The same recursion applies at even widths in the
[staggered sector](paired-erasure-clocks.md#2-a-closed-paired-erasure-map).
Use one power of z per **pair** and divide by the total series
of this sector, including empty. K=A² acts as a permutation. A
paired deletion removes 20 precisely when K sends the row to a
row ending in 20. Appending 20 to a staggered row always gives
another such row, so the two predecessor arguments still apply.

Here the appropriate insertion doubles each input bit, passes
the resulting word through the queue starting at 20, and takes
one output bit per pair. Indeed all ordinary G outputs arrive
in equal pairs on this domain. The ordinary observable at a K
tick is the terminal bit on the first of its two sweeps. The
second output always ends in zero. The same 1.73 bound applies
per pair. The code accepts paired=True for this version.

## A triangular truncation

For a budget N retain coefficients with

    record length + degree ≤ N.

Equation (1) never needs a discarded coefficient. A surviving
word necessarily has cost |w|+#ones(w) ≤ N. Giving each zero
cost one and each one cost two would already give the Fibonacci
bound. The feasible length-16 factors improve it.

On the [factor graph](mass-kernel-carrier.md#finite-growth-certificate)
of reversed records weight a zero by 100/147 and a one by its
square. The maximum row sum of the 128th power is strictly
less than one. This can be checked in integers, for either
record language, with

    from mass_kernel_carrier import transfer
    for paired in (False, True):
        assert transfer(14700, 10000, paired=paired) < (147**2)**128

Consequently the sum of (100/147)^cost over all allowed words
of all lengths is finite. Group the paths after their first
16 letters into blocks of 128, and sum a convergent geometric
series. There are O(1.47^N) retained words. This accounts for
the intermediate layers as well.

For the ordinary table, put D_(h−1)=q(0^h). A deletion-free
interval agrees with the ordinary sweep through the entire
interval. The [diagonal identity](terminal-atom-growth.md#a-triangular-activation-condition)
uses the terms

    z^j K_(j,u) D_(j+u−1).

To compute through degree n, the budget N=n+u is sufficient.
At width 31 and allowance one the largest truncated layer has
28,978 records, at h=18. It gives

    from erasure_polynomials import diagonal
    assert diagonal(31)[-1] == 32433207563

## Improving the atom lower bound

At h=21 there are 236,716 untruncated records. The zero record
has coefficients

    1, −1, −1, −2, −2, −7, −10, −37, −49, −118, −181,
    −259, −305, −499, −580, −622, −586, −589, −361, −255,
    −121, −39.

The [atom growth constant](terminal-atom-growth.md) satisfies
β > 2.5125, since this D_20 is negative at 80/201 and
1/D_20 counts the rows covered by horizon 20. Reproduce in
exact arithmetic with

    from erasure_polynomials import records
    data = records(21)
    assert len(data) == 236716
    q = data[(0,)*21]
    assert sum(c*80**i*201**(21-i) for i, c in enumerate(q)) < 0

The [two-sided version](erasure-join.md#a-bound-from-forty-observations)
reaches h=40 and improves this to β>2.622027.

Run `python3 -m unittest test_erasure_polynomials`. Tests compare
the two record languages, ordinary and paired counts on actual
rows, the independent terminal cone, both integer transfer
bounds and the previous diagonal algorithm. The larger numerical
examples above are separate calculations.
