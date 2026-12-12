# One correction, including an exact cancellation at powers of two

Write D for the [colex increment](colex-sweep.md), N_i for
correction i, C_j for a Catalan number and B(j,t) for the ballot
count there. Start at the all-one word O_n. Keep just N_i after D,
where 1<=i<n. Put

    h(i) = C_i + [i-1 is a positive power of two] B(i-3,i) + [i=5]

for i>=3. The exact period is

    C_n                  if i is a power of two,
    h(i) C_(n-i)         otherwise.                          (1)

At n>i+1 the number of terminal visits is (1) at n-1. At n=i+1
it is C_i in the first case and C_(i-1)/2 in the second.

There is a stronger cancellation. Let i be a power of two and Q
any word on ranks i+2 through n-1. Then Q D and Q N_i D are
conjugate, by a polynomial-time change of coordinates fixing O_n.
If n>=i+2 the conjugacy preserves the entire terminal trace.
The omission of the neighbouring rank i+1 matters.

The [algorithm](colex_single.py) also handles **all** cycles
of N_i D at mass m=i+1 on any wall of k cells, 1<=k<=m. It
finds cycle and phase, or converts them back to a colex index,
using O(i) interval pairs with O(i)-bit endpoints. At k=m the
number of cycles is exactly

    i+1 - 2^(bit_length(i)-popcount(i)).                     (2)

## 1. Matched intervals

Number the mass-m words on the wall as for D, taking s_k=m.
As in [the split formula](colex-split.md), use

    e_k = 1^(k-1) || (m-k+1),
    z_k = e_(k-1) || 0             for k>=2.

These are fixed by N_i. Conjugate N_i D by N_i to get D N_i,
so now we swap matched indices and then add one modulo
B(k-1,m). Group the swaps by the zero-based site a of particle i,
where 1<=a<=k-2. The two words of a pair are

    U(v) = v || (m-r,0) || zeros,
    L(v) = v || (i-r,1) || zeros.

Here v has length a, satisfies the ballot condition and has
mass a<=r<=i-1. O_a is excluded, since the correction requires
an earlier double. Hence there are

    M_a = B(a,i-1)-1

pairs, by summing B(a-1,r). Within both lists the r=a group,
of length C_a-1 after the exclusion, comes first. The remaining
groups have r=i-1,...,a+1 in order. Within a group the prefixes
use the same colex order on both sides. Each of the two parts
is a single interval on each side, since only r>=i can intervene
and these values come immediately after the r=a group. Thus at
most two pairs of intervals per a suffice.

At a matched interval of length d the trajectory of D N_i from
its start alternates between that interval and its mate while
increasing the internal offset by one per tick. After d ticks it
exits immediately past the original interval if d is even, or
past its mate if d is odd. Starting on the other side accounts
for the complementary path. Include every intervening unpaired
interval with its natural duration and exit. This is a weighted
permutation of the interval starts, accounting for all indices
exactly once. Summing durations and locating an offset give the
two phase queries. Swap once by N_i to recover N_i D.

## 2. Passing from one wall to the next

Let H_k be the period from e_k. Initially H_1=1 and H_2=m.
For k=a+2<=i take

    h = H_(a+1),     b = B(a+1,i),     T = B(a,i-1).

The colex list at digit s_(a+1) has the consecutive groups
a+1,m,i,i-1,...,a+2. Call the entire groups m and i the U and
L groups. Ignoring the new site-a swaps, all previous swaps
lie in U since they require both final particles at sites <=a.
There they are exactly the previous wall problem, so its through
path from the start to just past the group takes h ticks. Every
other index is unpaired. The total outside U is
B(a+1,m)-B(a,m)=b.

For the new swaps, U and L each have T distinguished positions,
the first unpaired (v=O_a) and then all the matched ones from
Section 1. All other positions in each group form a single gap
between the balanced and unbalanced parts. The U gap has r=m,i
in the order of digit s_a, and the L gap has r=i. All previous
swaps lie inside the U gap. Its through duration is h-T, since
the rest of U contributed T. The L gap takes B(a,i)-T ticks.

If M_a is even, the path entering U exits after U, then enters
L and exits after L. Both gaps have been traversed once. If M_a
is odd the first path exits after L. The complementary path,
closed by the step from the end of U to the start of L, forms
one additional cycle. It uses T nongap positions and the L gap
if C_a-1 is even, or the U gap if C_a-1 is odd. In both cases
the cycles wholly inside the U gap persist. Thus

    H_(a+2) = b+h               if M_a is even,
              b+h-B(a,i)        if M_a is odd and C_a odd,
              b                 otherwise.                   (3)

At the final wall k=m, a=i-1, the groups are just L then U.
Their first C_(i-1) positions are the balanced parts including
the unpaired e_m and z_m respectively. There is no unbalanced
part. Again M_(i-1)=C_(i-1)-1. With even parity both through
paths contribute and we reach z_m after the whole L duration
C_i. With odd parity the path from e_m exits the matched runs
on the U side, missing z_m. It has spent C_(i-1) ticks, replacing
exactly the initial C_(i-1) ticks of the previous through path
in U. Hence H_m=H_i in this case. The other path gives one
additional cycle. For N_i D the visited L positions are e_m
and every even positive offset through C_(i-1)-1 in this first
run, since conjugating interchanges the matched positions.
They give C_(i-1)/2 terminal visits when M_(i-1) is odd.

## 3. Binary evaluation

Modulo two, Pascal's identity gives

    M_a+1 = B(a,i-1) = binom(i+a,a)                  (mod 2).

By expanding (1+x)^(i+a) in characteristic two as a product of
1+x^(2^j) for the set bits j, this coefficient is odd exactly
when i and a have no common set bit. This also shows that C_a
is odd precisely when a+1 is a power of two, using B(a,a).

Therefore the number of cycles at wall k is one plus the
number of a in [1,k-2] with (i AND a) nonzero. At k=m there
are 2^(bit_length(i)-popcount(i)) disjoint masks below i
including zero. This proves (2). All walls are single cycles if
i is a power of two, in which case H_m=C_m. Rank one is an
identity correction and satisfies the same conclusion.

Otherwise i>=3 and the final wall has odd M_(i-1). The integer
a=i-2 shares a bit with i, so (3) gives H_i=C_i unless
i=2^j+1. In that case H_i=C_i+H_(i-2), using (3) first at
i-2 then at i-3, whose bits are disjoint from i. At i=3 the same
identity follows from H_2=4. For i>=9 of this form, i-4 shares a
bit with i and i-3 is not a power of two, so H_(i-2)=B(i-3,i).
At i=3 one has H_1=B(0,3)=1. At i=5 the value is H_3=15,
one larger than B(2,5). This proves the claimed h(i).

When z_m is missed, Section 1 of [the split
formula](colex-split.md) applies with the left word reduced to
the single correction. Its proof uses only that this word stays
in the fixed-suffix groups, acts there as on the corresponding
wall, and fixes the two distinguished words. Thus H_m is
multiplied by C_(n-i), and the terminal count for n>m follows
by using width n-1.

## 4. Conjugating away a power of two

Assume i is a power of two. At every wall k there is a unique
bijection sending D^t e_k to (N_i D)^t e_k. It fixes z_k as
well for k>=2. Indeed at k=m this is Section 2, and for k<=i
the whole initial group s_(k-1)=k-1 of length C_(k-1) has both
last particles at the final site. The correction fixes this
entire group and its successor z_k.

At width n>m, freeze the positions of particles m+1 through n.
With the first frozen site r, the first m particles have wall
k=min(m,r+1). Apply the wall bijection on those particles only.
In the colex list, each such fibre has its own wall order,
interrupted only at the entrances to e_k and z_k. This is the
outside-group decomposition in Section 1 of the split formula.
The global D is assembled by redirecting incoming steps at
these entrances between fibres. All the redirected destinations
are fixed by the wall bijections and by N_i. It follows that
the bijections together intertwine D and N_i D on the full
width. This also proves (1) at powers of two.

Every later N_j with j>=i+2 commutes with the resulting
bijection. It reads positions at or after r and cannot move
particle m+1. Its earlier-double test at sites >=r is unchanged.
Indeed having no double strictly before r is precisely having
the distinguished e_k on the left. The occupancies at or after
r are unchanged in that case, and in every other case the test
already succeeds. Thus the same conjugacy works after adding Q.
O_n is fixed and particle n is frozen, as claimed.

## Checks

Run `python -m unittest test_colex_single`. The tests compare
every index through rank nine with the independent jump grammar,
all single-rank periods and visits through width 14 with the
carry counter, (1) and (2) against interval cycles through rank
41 and at selected ranks through 129, and both directions of
the conjugacy on small complete spaces and larger random samples.
