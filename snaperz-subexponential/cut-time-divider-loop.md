# Exact minimum period of the base-four divider at all lengths

The minimum slot period among strings of r digits in the
[base-four divider](frontier-divider.md) is

| r | Minimum period |
|---|---:|
| 0 | 1 |
| 1 | 4 |
| 2,3 | 16 |
| 4 through 8 | 64 |
| 9 through 16 | 128 |
| All r>=17 | 256 |

In particular a constant suffices even at unbounded lengths.
At length 6+9k, k>=1, the construction below gives
**1728 times 144^k** digit strings of primitive period 256.
Each has 16 output pulses per lap. In the physical realization
these give erodible native words of width 12(7+9k), under the
occupancy-six and surplus-five bounds, with primitive ordinary
period **14336** and 96 terminal visits.

This result concerns the minimum. The
[maximum-period question](divider-order.md) is separate.

## A short witness

Use the prefixes of `00300000` and `0030103113211100` for the
first two ranges ending at 8 and 16 respectively. For larger r
use a prefix of

    000323 (003100323) (003100323) (003100323) ...

In ordinary slot time the pulse at six digits is precisely

    X(t) = [t mod 64 < 4].

The full six-digit state has period 64. Feeding X into
`003100323` returns the nine digits to their initial values
after 256 slots, with output again X throughout. This finite
identity can be checked with the literal decrement rule, or
by the following pulse counts over 256 steps at the successive
positions of the block.

    input   1   2    3    4    5    6    7    8    9
       16   4  64  208   64  100   28   64   16   16

To check the times as well as the counts, set W=X and repeat
the following substitution with b running over the nine digits.

    for t = 0,...,255
        W_new(t) = [b - sum_{s<t} W(s) = 3 mod 4]
    W = W_new

All input counts are divisible by four, proving the returns.
The final W agrees with X. The first digit of the block produces
one pulse per 64 slots, so the second one needs four laps of
the original prefix. Thus the period is 256 from eight digits
onward in this infinite word. The same calculation works for
any concatenation of the four blocks

    003100323    013100323    023100323    031320323.

## Ruling out smaller periods

For any power of two p, keep a table keyed by p-bit words W.
Start at the all-ones word with count one. When adding a digit,
discard a key if its number of ones is not divisible by four.
Otherwise add its multiplicity to each of the four output keys
from the same substitution with p in place of 256. Include
coincident outputs with their multiplicities.

After r digits this table counts exactly the vectors whose
period divides p, grouped by the final pulse. Indeed every lower
prefix of such a vector must return after p slots. If this
holds, the next digit returns precisely when the input count
is zero modulo four, with no restriction on its initial value.

The [computation](cut_time_divider_loop.py) gives these last
nonempty layers.

| p | Last length | Number of vectors there |
|---|---:|---:|
| 1,2 | 0 | 1 |
| 4,8 | 1 | 4 |
| 16,32 | 3 | 64 |
| 64 | 8 | 1536 |
| 128 | 16 | 26624 |

Once empty, a layer stays empty. This proves the matching lower
bounds because all divider periods are powers of two.

## Counting the loops

Allow the input and output packets to differ by a delay modulo 64.
Among all 4^6 seeds, 1728 have the pulse X up to delay.
Among the nine-digit strings with input X which return after
256 slots, there are 144 giving X up to delay. For each d the
number giving X(t-d) is the coefficient of x^d in

    4 (1+x) (1+x+x^2)^2 (1+x^4).

These are small enumerations with the same substitution. The
number of distinct length-j prefixes of those 144 words for
j=0,...,9 is

    1, 3, 12, 12, 24, 24, 72, 72, 144, 144.

The [code](cut_time_divider_loop.py) computes the tables without
a stored list of representatives.

If the actual input is delayed by d, 0<=d<64, add to each
digit of a chosen block the number of its original input pulses
during slots 256-d,...,255, reducing modulo four. This takes
the block to its state d ticks before the original time zero,
so delays the outgoing packet by the same d. The change is
bijective even on partial words, since each correction depends
only on earlier digits. This proves that the choices can be
made independently. For a first loop the initial output over
64 slots has one pulse or 61, both odd, as the four input gaps
in X are 1,1,1,61. Thus every string of this family of length
at least eight has period 256.

With an extra partial block of length j<9, the family therefore
has size 1728 times 144^k times the j-th prefix count. The family
is closed under ordinary slot time shifts by its definition in
terms of periodic pulse shapes. Hence for length at least eight,
division by 256 counts its digit orbits. For complete loops the
output packet has 16 ones in 256 slots, giving the physical
statistics above.

Run `python cut_time_divider_loop.py` for the tables and
`python -m unittest test_cut_time_divider_loop` for checks,
including literal forward slot steps on each of the four
zero-delay blocks twice in succession.
