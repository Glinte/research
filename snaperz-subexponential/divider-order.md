# Extremal periods of the base-four divider

Let p_r be the slot period from a given string of r digits in
the [physical divider](frontier-divider.md), and m_r the number of
outputs one at its last digit during the lap. For r=0 take p_0=m_0=1.

**Theorem.** Every period is a power of two. At r=0 through 7
all starting vectors have the same respective periods

    1, 4, 16, 16, 64, 64, 64, 64.

At **every r>=8** one has p_r<=2^r, and equality implies m_r=2^(r-2).
The bound is attained at every length 8 through 32.
In particular the [last witness](results/divider-order.txt)

    00003030100010020000000100201000

gives an erodible alternating state of width 396 with occupancy at most
six, prefix height at most five, primitive ordinary period
240,518,168,576 and exactly 6,442,450,944 terminal visits. Apply
`frontier_divider.state(tuple(map(int, word)))` for the actual state.

The number 32 is a verification cutoff. This leaves open asymptotic
attainment or even exponential growth of the maximum within these
dividers. No bound on packed Snaperz periods is inferred.

## 1. An amortized bound and a search

Lifting the first r digits to r+1 takes p_(r+1)/p_r=4/gcd(4,m_r)
by counting increments on the new digit. If the multiplier is four,
that digit visits all four residues at each fixed lower phase during
the four repeats. Hence m_(r+1)=p_r. Once r>=1 this forces the
following multiplier to be one. The short table through r=7 can be
checked by exhaustive enumeration in the
[tests](test_divider_order.py).

For r>=7 use the quantity

    e_r = r - log_2 p_r + [p_r = 4p_(r-1)].

It starts at one, never decreases and increases by exactly one on
each multiplier one that was not forced by a preceding four.
This proves the upper bound. Reaching it requires e_r=1 and a
final multiplier four. This also proves the output count.

The [search](divider_order.py) discards a prefix as soon as e>1.
At each extension of a given orbit try initial digits from 0 to
gcd(4,m_r)-1. These are orbit representatives, since coming back
to the lower starting vector moves the new upper digit by m_r
up to sign. This is a finite exhaustive algorithm at a fixed
length. Its runtime can grow exponentially.

## 2. A packed pulse computation

For the forward slot map, z_j decreases by one precisely when the
previous digit is three, using the old digits. The first digit
always decreases. Thus the next output is one at precisely the
times when the number of earlier pulses equals z_j-3 modulo four.
Here z_j is its initial value.

Given one period of the previous pulse word, repeat by the required
multiplier. Take the exclusive prefix XOR to form the low bits
of the counts over all times. A high bit flips precisely when a
pulse meets low bit one, so another exclusive prefix XOR gives
the high bits. A bit mask then selects all matches. Each inclusive
prefix XOR is obtained by shifted XORs of strides 1,2,4,..., with
higher bits clipped. After processing a stride the contributing
interval length doubles. A further left shift gives the exclusive
prefix. There are O(r) shifts per rank, operating on at most p_r
bits. This gives a counter taking O(r^2 p_r) bit work for any one
vector, with O(p_r+r) bits of storage when streaming the ranks.
The code stores time zero in the least significant bit.

## 3. Independent check

The [verifier](divider_order_check.cpp) uses one bit plane each
for the high and low bits **over the digits**. A pulse makes the
low bit flip, and flips the high bit exactly on an old low zero.
After 2^(r-2) literal slots the lower r-1 digits must be unchanged
and the last digit's low bit must have flipped. Thus this power
of the slot permutation has order four on the witness, since
each lower return adds the same displacement on the last digit.
The primitive period is a power of two, forcing 2^r.

Run `python -m unittest test_divider_order test_frontier_divider`.
The former checks all vectors through seven digits for the short
periods, all trigger bits through five against single slot steps,
the search through twenty and the C++ certificate of all 25 larger
periods. To check the saved strings separately run

    g++ -std=c++17 -O3 divider_order_check.cpp -o /tmp/divider-order
    /tmp/divider-order < results/divider-order.txt
