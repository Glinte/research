# A four-site binary rule for every width

The [idle-layer clock](facilitated-sweep.md) can be run with one
bit per site of the Dyck word and a constant number of whole-word
Boolean operations per layer. Its state is a prefix parity. The
direction of a change in parity distinguishes odd and even particles
and the distance to the next change controls the swap.

Let P_j be the parity of the number of ones through position j of
the Dyck word W, indexing sites from zero. Extend P to the left by
zero and to the right by n mod 2. In layer number t starting at one,
let r=(n-t) mod 2. Simultaneously toggle all sites j such that

    (P_(j-2), P_(j-1), P_j, P_(j+1)) = (1-r, r, *, 1-r).

In particular the two successive rules toggle the wildcard in
01*0 and 10*1. The root has P_j=min(j+1,n) mod 2 for j>=0.
Stop at the first layer with an empty set of toggles. Its number t
equals p_n. If t is even, epsilon is P_(2n-2) XOR P_(2n-3).
For odd t it is zero.

## Proof

A change from 1-r to r at j-1 marks a particle of rank i of parity r,
numbered from one. The next two letters are different precisely when
P_(j+1) differs from P_(j-1). The particle-controlled swap of these
letters then complements P_j alone. The final particle cannot fire
since there are no further ones. No swap can touch the final zero
because every rank gate preserves the Dyck bounds. The eligible
target interval is therefore 0 through 2n-2. At width one it is
empty of toggles.

Two distinct fires have distance at least three. A firing site j
cannot enable a new site j+1 because P_(j-1)=r, a site j+2 because
P_(j+1)=1-r, or a site j-1 because P_(j-2)=1-r. Only these three
other tests read P_j. Hence the simultaneous rule is the disjoint
rank layer, and with fixed r it is an involution. This argument also
works for arbitrary doubly infinite binary strings. Complementing the
spins on alternating rows gives one autonomous rule, the toggle in
01*0 followed by global complementation. The toggle alone is the
reflected Patt function. Both patterns appear explicitly in
[New classes of reversible cellular automata, Remark 1.10](https://arxiv.org/pdf/2411.00721).
The full clock needs alternating patterns, so involutivity of one
pattern does not determine the answer.

The stopping formula now follows from the reflection proof for the
rank layers and the identity W_j=P_j XOR P_(j-1). The last cell is
nonempty precisely when W_(2n-2)=1.

## Cost and checks

[Python code](parity_layers.py) stores the left end in the low bit.
The final parity bit P_(2n-1) must be retained for the rightmost
test and excluded as a target. Each step uses O(n) bit operations,
including the time register. This removes a factor of order n in
word operations when a whole row fits in a machine word, but the
number of sequential iterations is still p_n. No growth bound on p_n
is assumed.

Run `python -m unittest test_parity_layers`. The tests check both
layers separately at every Catalan state through width ten, including
the simultaneous toggles and reverse masks, and compare the complete
counter with the scalar reference through width 32.
