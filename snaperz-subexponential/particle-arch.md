# First exponential growth of erodible state counts at fixed period

Let E_p(n) count erodible Catalan states of width n fixed by p ordinary
sweeps. Include one empty word.

**Theorem, computer assisted.** The first p with exponential growth in
width is **26**. For 1 <= p <= 25 the counts are bounded. Except at 21
they are eventually zero. At 26 there is a constant c>1 with
E_26(n) >= c^n for all sufficiently large n, and all these states have
primitive period 26. Thus the growth persists with no permanently
empty separator anywhere in the word.

Here exponential growth concerns the number of words at a fixed
temporal period. The single canonical orbit has a different counting
problem. In particular these graphs do not yet bound its period.

## The two starts of a particle column

Use the [four particle letters](particle-contact-transfer.md) for a
timeline H of a particle. With particles numbered from one, H(t) is
its rank minus its zero-based position. D and U mean a height change
of -1 and +1 respectively. At no change the letter is J if a join to
the next particle is forced, F if free. D forces separation and U is
free. The first particle has profile F^p. Every profile has minimum
height one by [erodibility](periodic-contact-transfer.md). Closing at
the last particle requires exactly the absence of J.

For adjacent particles of heights H,K let b=H(t)-K(t) and
d=H(t+1)-K(t). Thus b+1 is the old gap and d+1 is the gap after the
left rank gate, before moving the right particle. This is the
[increasing rank order](facilitated-sweep.md). Start the time circle
where H=1. There are exactly **two candidate starts** for b, -1
and 0, by K>=1 and the old gap constraint.

Reject b=-1 under D, and b>=0 under J. With the other choices d>=-1
and the rank gate gives precisely this table.

| d | Letter for K | New b |
| --- | --- | ---: |
| >=1 | F | d |
| 0 | U | -1 |
| -1 | D | 0 |
| -1 | J | -1 |

Return to the initial b at time p. Require a D of K ending at H=1.
Indeed every D ends at K=H, so the minimum of any nonconstant K is
at least one and equals one exactly under this condition. A constant
K cannot contribute. At a time with H(t+1)=1, constant K=1 would
be forced to rise. This proves both directions, including positivity
of the full height trace. The rule also gives the name of the
construction. Any F run in K starts immediately after a D and
ends just before a U. During that run H makes a positive excursion
above the constant K, returning to it at the matching U.

## Verification

The [C++17 generator](particle_arch.cpp) packs two bits per letter,
tries both starting differences, and branches only at d=-1. Canonical
representatives are the least packed rotations starting after a D
into the minimum, except at the initial vertex. Distinct target phases
contribute separate edges. The hash table resolves collisions by full
word comparison. A reverse traversal from all words without a J
keeps the successful vertices.

The [reader](particle_arch.py) reconstructs all their edges using the
table, retaining the relative rotation. It counts paths with
multiplicity. At every vertex the available transitions from another
time rotation are the same up to rotating the targets, so quotient
path counts from the initial vertex count labelled states exactly.
One particle is present initially. Reading n-1 transitions and closing
at a word without J counts E_p(n), for n>=1.

Run the complete threshold audit with

    g++ -O3 -std=c++17 particle_arch.cpp -o /tmp/p-arch
    python3 particle_arch.py /tmp/p-arch 26
    python3 -m unittest test_particle_arch

The generator supports periods through 32 and makes no truncation
of mathematical counts. The vertex and edge indices are finite, with
overflow checks. The [tests](test_particle_arch.py) compare local choices
against the existing carrier implementation on all balanced
minimum-start words through length seven. They also compare graph sizes,
edge counts and fixed-state counts through period twenty.

| p | Reachable vertices | Raw outgoing choices summed over vertices | Successful vertices | Cyclic components (vertices, internal edges) |
| ---: | ---: | ---: | ---: | --- |
| 1 through 20 | | | | none |
| 21 | 48560 | 72052 | 156 | (21,21) |
| 22 | 31688 | 69492 | 25 | none |
| 23 | 5360 | 66651 | 1 | none |
| 24 | 15024 | 115929 | 21 | none |
| 25 | 32534 | 193635 | 5 | none |
| 26 | 599375 | 863337 | 259 | (86,91) |

An acyclic graph gives bounded width. A single cyclic component that
is a simple unit cycle gives bounded counts, since after fixing the
entrance and exit the width determines the number of laps. This also
agrees with the [period-21 classification](period21-normal-form.md).

At 26 the component has two different 47-edge cycles through a common
vertex and a 46-edge cycle through that vertex. The test counts these
closed paths at F^18 U^4 D^4 by direct transfer. Fix an entrance
and exit there. From any sufficiently large remaining length take
0 through 46 copies of the 46-cycle to leave a multiple of 47.
There are two independent choices per remaining lap. All proper
divisors of 26 have acyclic transfer, proving primitivity eventually.
