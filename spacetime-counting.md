# Direct counting attempt: memoized space–time blocks

Status: construction in progress. No subexponential bound is claimed.

The target remains the exact physical count

    T_n = (1 + epsilon_n) p_n - n + 1

from n alone in exp(o(n)) bit operations. The carrier-front results do
not currently contribute a running-time bound and are not the primary
target of this attempt.

## Proposed executable mechanism

1. Conjugate the sequential gate sweep to even gates followed by odd
   gates, using only gates that fix R_n. The canonical period is then
   the return time of the same root in a radius-one cellular automaton
   on pairs of coordinates.
2. Recognize the root by a single marked coordinate: mass conservation
   makes x_0=n equivalent to x=R_n.
3. Memoize overlapping space–time blocks, retaining their output and
   the first two marked return times. The time summaries compose without
   listing the intervening configurations.
4. Double the time horizon until the second return is found. Evaluate
   the midpoint by the same block recursion, undo the conjugacy, and
   recover epsilon_n and T_n.

This is intended to implement the whole counting task, including the
midpoint bit. It does not assume an unimplemented fast-forwarding oracle.

The missing asymptotic statement will concern the number of distinct
memoized blocks on these canonical queries. A construction that stores
one record per orbit phase supplies no subexponential improvement.
Finite cache measurements can assess this implementation; they cannot
prove the required all-length bound. Report a failed scaling test as a
failed candidate, not as a counting milestone.

## Novelty check within the repository

The existing ordinary execution-word grammar obstruction and experiments
with powers of complete finite transducers do not already implement this
local, canonical-query block recursion. A space–time block stores a
computed output configuration and an aggregate time summary, rather than
an ordinary concatenation grammar for the complete gate itinerary.
This distinction permits the experiment; it does not establish that the
cache is small.
