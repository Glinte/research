# The first prefix remembering the starting time

Take the ordinary all-one trajectory beginning at O_n, or the infinite
one X_t. Write the [reverse erasure cost](reverse-erasure.md) w on
every balanced cut, evaluating it on the prefix up to the cut. Call
this the age of the cut. The ages are nondecreasing from left to right
and bounded above by t at time t. The smallest positive cut of age t
can only move right. It moves by absorbing **exactly one prime**.
In particular its lifetime can be calculated by first-terminal
queries on a strictly increasing sequence of widths.

## Propagation

At the empty cut the age is zero. At a positive balanced cut m of
y=A x the new age is

* the **new** age of cut m-1 if the last prefix cell is one,
* the **old** age of cut m plus one if the last prefix cell is zero.

In the first case reverse erasure pops the one for free. In the
second case the inverse gate at the cut is inert, so the inverse
prefix is exactly the old prefix, also balanced. All initial ages
are zero. This proves finiteness and the claimed upper bound,
including on the infinite word. Monotonicity is the prefix property
of reverse erasure.

Begin with the first nonempty cut of age zero at width one. Denote
the first positive cut of age t at time t by L_t, if it exists,
and its word by Z_t. A loss of this cut at all widths is permanent,
by the propagation rule. Otherwise L_(t+1) must be the first balanced
cut at or beyond L_t ending in zero in the new word. Indeed every
such cut retains its old prefix age plus one and none earlier can
have age t+1. In the infinite word there are always arbitrarily late
such cuts. The [bulk tile](erasure-bulk.md) at positive time has
width at least two, is primitive, balanced and Catalan. Each copy
contains a nonsingleton prime.

If A Z_t ends in zero the cut stays put. If it ends in one, write
the suffix as P(v)||s, starting with its first prime. Then the
[prime identity](prime-slices.md) gives

    A(Z_t || P(v) || s) = (A Z_t)[:-1] || P(A((1)||v)) || A s.

The new prime has length at least two, so the next cut is precisely
at L_t+|P(v)|. On an empty suffix this is instead the loss event.
Thus there are at most n stages on O_n. In each stage advance the
prefix to its first positive terminal time h, the suffix independently
by h-1 sweeps, then use the displayed identity. Positive terminal
time exists because all these prefixes have finite reverse erasure
cost and the ordinary sweep permutes a finite set. This calculates
the first t with w(A^t O_n)<t. The [implementation](prefix_ages.py)
takes at most two literal sweeps per tick. The number of stages
alone does not bound the cost of the queries.

## How wide a prefix is necessary?

On X_t every L_t for t>=1 is even and Z_t is in a native even
sector. Indeed the infinite trajectory has aligned good pairs at
even times and staggered ones at odd times, by taking arbitrarily
long finite even prefixes as initial conditions. At time one L=2.
An even cut ending in zero inherits the appropriate sector. At an
even time, an aligned even prefix sweeps to a terminal zero so
there is no growth. At an odd time any new cut ending in zero in
the aligned output has even width, as complete pairs have even mass.

For a native prefix of width 2j, reverse erasure always pops in
pairs. A final one requires the aligned sector, with a preceding odd
cell that must be one by balance. The remaining prefix is aligned.
While waiting for this event, the inverse sweeps visit distinct
states in the [two sectors](paired-layers.md). Thus

    t = w(Z_t) <= sum_(j=1)..(L_t/2) (2 binom(3j,j)/(2j+1) - 1).

In particular L_t is unbounded, even if some of the waits are very
long. The first changes (time, width) through 5000 are

    (1,2), (2,4), (6,8), (16,10), (32,16),
    (436,18), (468,24), (1872,28), (1890,42).

## A common cutoff for erasure and ordinary trajectories

Put m_t(n)=|G^t O_n| for the forward eroder, and

    C_n = max { t : m_t(n) >= L_t }.

This is an initial interval of times, since m decreases weakly and
L increases weakly. C_n is finite and nondecreasing in n. Through
time C_n, every ordinary trajectory from O_n||v has Z_t as a balanced
prefix, by eroder coupling. In particular its full age is at least t
(taking infinite cost for a nonerodible word), with equality for an
all-one suffix. This implies p_n>C_n.

At the last such time c=C_n we have G^c O_n=Z_c, and A Z_c ends in
one. Indeed while this sweep ends in zero its whole width survives.
Even if it ends in one, a longer marked prefix necessarily includes
the whole next prime, whose absorption leaves a final zero at the
new cut. In either case the condition would persist another tick.
Consequently

    H(O_n) = C_n + H(Z_(C_n)).

Thus equal cutoffs guarantee equal erasure times. One can test for
the cutoff within G alone, by searching at or after the tracked cut
for the next balanced cut ending in zero. This gives cutoffs 0, 1,
5, 15, 435, 1871 on widths 1, 2–3, 4–7, 8–15, 16–31, 32–63, then
366775 at width 64. Loss in the finite eroder and loss in the ordinary
finite trajectory need not be simultaneous.

Run `python -m unittest test_prefix_ages` for direct reverse erasure
on all erodible states through width nine, the finite stages through
width 31, the first infinite stages, and cutoff checks.
