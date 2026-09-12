# Round 48: fixed-mass rotor gates and the reusable interface

Date: 2026-09-14.

The first component of Round 47 has a positive answer at fixed mass:
the positive Snaperz pair gate has an alternating-switch realization
using exactly ceil(log2 s) switches for every fixed s>=2. This includes
the reset (1,s-1)->(s,0) and arbitrarily many calls with persistent memory.
The graph depends on s. It does not yet implement changing pair mass,
the a=0 branch, neighboring transactions, or a full Snaperz computation.

## 1. Model and fixed-mass construction

A switch has two ordered successors and one bit. A token follows the
successor indexed by the old bit, then flips that bit. Each invocation
starts at vertex 0 and stops at a single exit. Bits persist between calls;
there is no external reset or rewriting of the graph.

For a+b=s and a>=1, the gate is

    G(a,b) = (a-1,b+1)  if a>=2,
             (s,0)      if a=1.

Thus its s positive states form one cycle. Let k=ceil(log2 s).
If s=2^k, use the ordinary ripple counter: each even port exits, and
each odd port goes to the next bit, with the last odd port also exiting.

Otherwise write the k bits of s from most to least significant as
b_0,...,b_(k-1). Vertex i has the following successors. Here next is i+1,
except that next at the last vertex means vertex 0.

| Bit b_i | Even successor | Odd successor |
| --- | --- | --- |
| 1 | exit | next |
| 0 | next | vertex 0 |

This is the topology of a binary comparison that accepts a smaller word
and retries on a greater or equal word. Its execution is deterministic.
Every vertex has a path to the exit. Therefore every invocation halts,
from every bit configuration: in an infinite walk, a vertex visited
infinitely often sends infinitely many tokens along both of its ports;
following a path to the exit would contradict nontermination.

## 2. Arithmetic invariant and exact decoding

For a non-power of two, assign the vertex potentials

    w_i = 1 + floor(s / 2^(k-i)),   w_exit=0.

In particular w_0=1. Work modulo s. If b_i=1 then
w_next=2*w_i; if b_i=0 then w_next=2*w_i-1. At the last vertex these
identities hold modulo s, because the formal next value is s+1 and
the actual next is vertex 0. Consequently

    2*w_i = w_even(i) + w_odd(i)  (mod s).

Set alpha_i=w_i-w_even(i), explicitly alpha_i=w_i for b_i=1 and
alpha_i=1-w_i for b_i=0. For a memory mask r define

    P(r) = sum_i alpha_i*r_i  (mod s).

One token step preserves P(r)+w_token: on an even departure the change
of P is alpha_i; on an odd departure it is -alpha_i. These are precisely
the negatives of the corresponding changes in token potential.
A complete invocation therefore increases P by 1 modulo s.

For s=2^k the same argument holds with w_i=alpha_i=2^i and exit
potential zero. Decode every mask by

    a(r) = 1 + ((-P(r)) mod s),    b(r) = s-a(r).

Increasing P by 1 gives exactly G, including its reset branch. The
argument applies to every bit configuration, so no hidden scratch
condition or reset is needed for subsequent calls. Distinct masks may
represent the same logical state.

Initialization also takes O(log s) arithmetic operations, with no state
enumeration. For a non-power of two, let p_i=floor(s/2^(k-i)), so that
p_0=0 and p_(i+1)=2*p_i+b_i. The absolute weight is

    |alpha_i| = p_i+b_i = p_(i+1)-p_i.

The preceding absolute weights sum to p_i, and the new weight is at
most p_i+1. Inductively their subset sums cover every integer from 0
through s. For powers of two the usual binary weights cover 0 through
s-1. In either case a descending greedy algorithm represents every
integer in the covered interval: after deciding a weight, the remaining
target lies between zero and the sum of the remaining weights.

Let Z be the sum of the absolute values of the negative alpha_i.
Represent T=(1-a+Z) mod s using the absolute weights, and complement
the selected bit at each negative weight. The resulting signed sum is
T-Z=1-a modulo s, as required. Construction, initialization and decoding
each take O(log s) arithmetic operations on O(log s)-bit integers.
One invocation has at most k*2^k token steps, by absence of a repeated
token-and-memory configuration.

The switch count is optimal for this interface: s different decoded
values require at least s memory configurations, hence at least
ceil(log2 s) bits. The trivial s=1 positive gate is an identity and
needs no switches; the implementation takes s>=2.

For s=5, starting with mask 0, one logical cycle is

    masks: 0 -> 1 -> 6 -> 7 -> 5 -> 3
    pairs: (1,4) -> (5,0) -> (4,1) -> (3,2) -> (2,3) -> (1,4).

The final mask differs from the initial mask. Requiring a unique
encoding or restoring scratch would unnecessarily exclude this valid
implementation.

## 3. Validation and remaining interface question

`rotor_pair.py` constructs the graph and supplies its arithmetic decoder
and initializer. `invoke` is a reference simulator retaining switch
memory. Tests compare the actual token walk against the independent
scalar Snaperz gate for every mask at every mass 2 through 128, and
check repeated calls from every positive pair at selected masses.
Initialization is also checked at masses with up to 256 binary digits,
where enumeration is infeasible.

```sh
.venv/bin/python -m pytest -q test_rotor_pair.py -W error
```

This is an infinite family of fixed-mass gadgets, not an infinite family
of fast canonical pulse computations. The next interface question is
whether one small fixed topology can support all masses up to n. A
neighboring Snaperz gate changes the mass of a given pair, so choosing
its topology once from its initial mass is insufficient.
