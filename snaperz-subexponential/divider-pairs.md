# Exact halving for aligned divider trajectories

Use the [base-four divider realization](frontier-divider.md) and
its ordinary *forward* digit rule. At any radix q>=2 the rule on
z_1,...,z_n is

    z_j <- z_j - [j=1 or z_(j-1)=q-1] mod q,

using the **old** digits. The trigger at rank j is [z_j=q-1].
Rank zero triggers always.

**Theorem.** There is an invariant set at length n>=1 encoded
bijectively by the following independent data.

* An **arbitrary** smaller vector x of length r=floor(n/2).
* A phase in 0,...,q-1.
* Labels d_j at odd ranks 2j-1. Set d_1=0. Otherwise allow
  0,...,q-2 when 2j<=n, and 0,...,q-1 for an unpaired last rank.

Each slot increases the phase by one. On wrapping the phase, update
the smaller vector once. The labels stay fixed. All directions of
the encoding and recognition take O(n²) small-integer operations.

In particular, at q=4 let c be the remaining length after as many
successful halvings as possible. Given a digit vector of length n,
[the algorithm](divider_pairs.py) computes the physical period,
terminal visits on any interval and arbitrary signed powers on its
physical orbit in

    2^c poly(n, clock bit lengths)

bit work, including all preprocessing. It is subexponential if
c=o(n). Long unaligned vectors can have c=n. These are erodible
inputs to the ordinary sweep, separate from the packed family.

## 1. Inserting a rank before each old one

Let x_j(k) denote rank j at signed time k of the smaller vector.
Write f_j(k) for its trigger and f_0=1. Choose phase h, put D_0=0
and D_j=d_1+...+d_j. At time t use ordinary integer division

    t+h+D_(j-1) = q k + u,      0<=u<q.

For the odd rank set

    z_(2j-1)(t) = q-2-d_j - u f_(j-1)(k)      mod q.            (1)

For each even rank put

    z_(2j)(t) = x_j(floor((t+h+D_j)/q)).                       (2)

The input to (1) is constant throughout the q slots of this block
by (2). The odd rank decrements exactly on a trigger, including at
the wrap since q decrements cancel. With d_j<=q-2 the odd rank
outputs one just for an active block at u=q-1-d_j. This is precisely
when the argument in (2) is about to increase from k to k+1 **and**
the smaller rank must decrement. At an unpaired last rank with
d_j=q-1 the output is constant one on inactive blocks and a single
one at u=0 on active blocks. This gives the claimed dynamics and
permits arbitrary smaller trajectories, including other radices.

To recognize and invert the formulas at t=0, recover h from the first
digit. At an odd rank its input is read directly from the preceding
even digit or is one at rank one. Thus (1) fixes d_j uniquely.
Reject if that label is disallowed. At an even rank the observed
digit is x_j at time e_j=floor((h+D_j)/q). Recover its trajectory
back to zero by adding the smaller incoming bits. These are already
known because e_1=0 and e_j<=e_(j-1)+1. The same array construction
in the forward direction implements the expansion. Retain just the
previous digit history and the current one. This proves bijectivity
and the operation bound.

## 2. Period, counts and jumps

If the smaller period and trigger count are p,m then the period
is qp by the independent phase, and the final trigger count is

    q m                for even n,
    m                  for odd n with d_(r+1)<q-1,
    m + q(p-m)         for odd n with d_(r+1)=q-1.

At q=4 multiply the period by 56 and the trigger count by six.
For signed jumps divide t+h by q, use the quotient for the
recursive jump and the remainder as phase on expansion. At the
bottom, the [divider order bound](divider-order.md) gives period
O(2^c). The code counts that lap via the pulse words, then uses
at most a lap of literal slots for a requested core state. For
the physical state take the appropriate slot and intra-slot offset
as in the original construction.

For interval queries it is enough to recurse on **one timestamp**
at a time. Suppose B(k+1)-B(k)=f_r(k), with arbitrary additive
constant. Write t+h+D_r=qk+u, 0<=u<q. Corresponding functions of
t whose first differences are the final trigger are

    q B(k) + u f_r(k)                                     even,
    B(k) + [u>q-1-d_(r+1)] f_r(k)                         odd, regular,
    t+h+D_r - (q-1)B(k) - max(0,u-1) f_r(k)              odd, last d=q-1.

These follow by counting the q slots and then u slots of the next
block. At the core use whole laps and a prefix of one packed word.
The implementation reconstructs the linear term in the last case
from the returned quotient and the local remainder. Deeper shifts
only change its additive constant. Use the same six terminal mark
offsets as in [the mask calculation](divider-masks.md#5-physical-time),
taking the difference between the two interval boundaries.

## 3. Complete reduction and a lower bound at every length

Fully reducible vectors of length n have common period q^h with
h=bit_length(n). Put a=max(0,popcount(n)-1). Their number of
cycles is exactly

    q^a (q-1)^(n-h-a).

Each label list multiplies the number of cycles of the smaller
system by one, since the phase winds once through all q values
before the smaller vector updates. There are n inserted odd ranks
over all reductions, one fixed first label per reduction, and the
last odd rank allows the extra choice exactly at odd lengths >1.
These give the stated exponents. For example all length-three
vectors reduce. This goes beyond the three mask cycles at length
three when q=4.

At this same radix each doubling of the number of digits multiplies
any achievable period by four. Thus for **every** n>=32 the maximum
slot period is strictly larger than 2^20 n². Start with the
[32-digit example](results/divider-order.txt) of period 2^32.
Double its length k times until 32·2^k<=n<64·2^k and append arbitrary
digits to reach n. The prefix evolves independently and its period
divides the result. The lower bound therefore follows from
2^32·4^k>2^20 n². Truncating a fully arbitrary suffix for this lower
bound makes no assertion about the exact period of the longer vector.

Run `python -m unittest test_divider_pairs test_divider_order
test_divider_masks`. Checks include recognition and both directions
of the conjugacy in four radices, unaligned smaller vectors,
the interval formulas against trigger bits, and physical sweeps at
large signed times.
