# Attempt: a closed arithmetic family of induced reset maps

The target is an explicit family of return maps that contains the
canonical problem and remains in the same manageable family after a
further reduction. The earlier eight-zero section and two canonical
five-sweep windows are inputs to this attempt, not its desired outcome.

## Work and acceptance criteria

1. Eliminate the fixed eight-cell prefix symbolically, retaining the full
   suffix and exact sweep weight. Obtain a formula rather than eight
   calls to the old return map.
2. Induce on that new map itself. Allow arithmetic parameters and reset
   branches to change; try a materially different family if the initial
   candidate does not close.
3. Count ordinary sweep powers explicitly. Writing A^t in a formula does
   not make its evaluation fast when t grows.
4. A successful family must admit its own next reduction, with size and
   arithmetic-cost control, and preserve canonical admissibility, first
   returns, and midpoint information.

One more isolated section, a constant-factor implementation gain, or an
unproved long-power oracle does not meet the subexponential target.
No outcome is asserted at the beginning of the attempt.
