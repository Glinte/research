# Round 53: revisit whirling without repeating the old experiment

Date: 2026-09-14. Initial bounded investigation; results to follow.

The user points out that whirling has already received substantial effort.
The preceding review packet missed source files in the sibling simulator's
`research/audit/` directory. In particular, `r14b.c` studied ordinary
bounded winching, local defects, rotating-frame states and binary linear
complexity; `r14c.c` exposed an incorrect factorization, and `r14d.c`
implemented its corrected guard. These are prior work, not new discoveries
from this round. The new packet must acknowledge them.

## Bounded question

Could ordinary whirling on another standard Catalan encoding identify the
Snaperz action despite the known failure in cumulative coordinates?

Test four explicitly defined families: cumulative Catalan coordinates,
Dyck area sequences, preorder subtree endpoints, and restricted-growth
words of noncrossing partitions. Compare exact full cycle multisets, both
coordinate orders, and both directions at each nonconstant coordinate.
The smallest useful obstruction is length three, where Snaperz is a
single five-cycle. This is a recognition test, not a proposed algorithm.

Reconstruct the older guarded-swap factorization in simple cumulative
coordinates, and prove exactly what it does and does not imply. Do not
repeat the older rotating-frame measurements or describe their failure
as new independent evidence.

## Stop condition

Reject each candidate as soon as its cycle multiset differs. An exact
all-length conjugacy needs an explicit formula; matching small data alone
is insufficient. If all named candidates fail, close this bounded test
and update the outreach question with the existing lazy-winching work.
Do not restart a generic whirling, defect-density, or sparse-correction
search without an additional mathematical mechanism.
