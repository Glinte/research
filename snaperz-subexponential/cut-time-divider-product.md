# Independent dividers in a single digit string

In radix q>=4, take arbitrary nonempty digit strings
x_1,...,x_k of total length r. One can encode them using
**8r+k-1** digits so that q^3 steps perform one independent
step on every x_i. This is a direct product with one common
phase clock. In particular at q=4 the slot period is

    64 max_i p(x_i),

since the component periods are powers of two. All the
[physical bounds](frontier-divider.md) still apply.

Optionally append seven further digits. Then the outgoing
trigger has primitive period **q^3** regardless of the component
trajectories. At q=4 this gives an unbounded ratio of state to
pulse periods, even with one arbitrary component. In the
physical realization with all components and this ending, the
ordinary period is 3584 max_i p(x_i) and the number of terminal
visits is 24 max_i p(x_i). Thus the small pulse periods seen
in the [nine-digit loops](cut-time-divider-loop.md) can occur
over complex earlier dynamics.

## Construction

As in the [paired encoding](divider-pairs.md), each digit
decrements modulo q on an incoming one and emits a one when its
old value is q-1. Let H=q-1, K=q-2 and N=q^3. Use these two
strings between data digits.

| String | Digits | Output on a constant input b for N ticks |
|---|---|---|
| Relay | K K K K K K K | b at the last tick, zero earlier |
| Reset | H H 0 0 H 0 H K | One at the last tick, zero earlier |

Both strings return to their starting digits after N ticks for
either input. Start with a relay. Insert a relay between
successive digits of each x_i and a reset at each join between
different x_i. For the optional ending use the first seven
digits of the reset. They return with the same timing and
emit on ticks 0,1 and N-q+2,...,N-1 only.

During the N ticks every data digit is unchanged until the last
tick. Thus its output is constant at precisely the old trigger,
making the table applicable inductively. The first relay sees
the constant input one and emits a single pulse per N ticks.
Hence any return must preserve the phase. The code at phase
zero is injective by reading the data positions. This proves
the direct product and the period formula. The optional ending
has one run of q pulses around the cyclic seam of a block,
proving primitivity too.

Without that ending the final pulse count over the combined
lap is N times the final component's own count times the number
of its laps. The [code](cut_time_divider_product.py) thus
reduces the base-four count to the largest component size c
in time 2^c poly(r), including construction and preprocessing.
The component boundaries are supplied. Applying the same
reduction to the signed powers of the components gives random
access by splitting off the common phase.

## Verification in every radix q>=4

All time ranges below include both endpoints. Let L=q^2.
In a given string denote the set of output times at digit i
by E_i. To check a row from its predecessor, let the preceding
ones have ordered times t_0,...,t_(m-1), putting t_(-1)=-1 and
t_m=N-1. On the interval [t_(j-1)+1,t_j] the number of preceding
ones strictly earlier is j. Thus digit a emits on that interval
exactly for j=a+1 mod q. Its final value is unchanged if q
divides m.

For a relay with b=0 nothing moves. With b=1, apply the interval
rule successively. E_1 contains the last tick of every q ticks.
E_2 contains the final q ticks of each L ticks. E_3 contains
the last tick of each L ticks. E_4 is the final L ticks, E_5
contains the last tick of every q ticks within E_4, E_6 is
the final q ticks and E_7 the last tick only.

For a reset with b=0 the same rule gives

    E_1 = all ticks
    E_2 = multiples of q
    E_3 = [iL+1, iL+q] for 0<=i<q
    E_4 = iL+2 for 0<=i<q
    E_5 = [0,2] and [N-L+3,N-1]
    E_6 = 1 and N-L+q+1+jq for 0<=j<=q-2.

For b=1 put T=L-q+1. The first three rows are

    E_1 = multiples of q
    E_2 = [iL-q+1,iL] for 0<=i<=q, clipped to [0,N-1]
    E_3 = [iL+1,iL+T] for 0<=i<q.

In each E_3 interval the count on entry is i modulo q.
For E_4, entry one is required. This gives q^2 ticks listed
in order in the following groups.

    2+jq                  for 0<=j<=q-1
    [L-q+3,L+1]
    L+1+jq                for 1<=j<=q-1
    iL+q+2-i+jq           for 2<=i<=q-1, 0<=j<=q-2.

Using that list as t_0,...,t_(L-1) take the gaps with j a
multiple of q for E_5. The first gap is [0,2], the next is
the singleton L-q+3. Then come q-2 intervals of length q with
starts

    A_i = L+q+2 + i(L+q-1)          for 0<=i<=q-3.

Indeed t_(jq-1)+1=A_(j-2) and t_(jq)=A_(j-2)+q-1 for
2<=j<=q-1 by the displayed list. The last gap is
[N-2q+4,N-1]. This accounts for L ticks.

For E_6, count one modulo q is needed. The initial interval
contributes time 1. The singleton gives none and each
subsequent interval begins with count four modulo q. Thus
each contributes at offset q-3, giving the times A_i+q-3
and N-q+1. Here q>=4 ensures no extra time occurs between
the first interval and the q-length intervals.

For either b, E_6 has q ticks, first 1 and last N-q+1.
Consequently E_7 and E_8 are precisely as claimed. The
cardinalities of the inputs to all eight digits are multiples
of q, proving return.

## Shortest exact resets at radix four

For a fixed 64-tick clock the displayed strings are unique
among lengths one through eight for their respective functions.
This follows by checking all 4^8 strings and their prefixes
on the two inputs. The [enumerator](cut_time_divider_product.py)
cuts off any prefix whose current output count would prevent
the next digit from returning.

Even allowing the clock length to vary, an exact reset of
this form cannot use fewer than eight digits. A single final
pulse for high input forces the clock length to equal the
primitive divider period on that input. Through seven digits
all such periods are powers of two at most 64 by the
[order bound](divider-order.md). The same small enumeration
rules out each of them.

Run `python -m unittest test_cut_time_divider_product`.
