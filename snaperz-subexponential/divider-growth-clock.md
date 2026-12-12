# A superquadratic lower bound for erodible divider periods

Let \(P(n)\) be the largest slot period of the [base-four
divider](divider-order.md) on \(n\) digits. For every \(n\ge1\),
\[
  P(n)\ \ge\ \max\left\{
    \left(\frac{7n+12}{96}\right)^{11/3},
    \ 4\left(\frac{3n+4}{112}\right)^{9/2}\right\}.
\]
Thus \(P(n)=\Omega(n^{9/2})\). Both constructions count their own
pulses in polynomial time in the bit length of the divider width.

The [physical realization](frontier-divider.md) gives erodible
native states at widths \(12(n+1)\), with occupancy at most six
and prefix height at most five. Their ordinary periods are 56
times the slot periods. This lower bound concerns the maximum
over divider states. It leaves open exponential growth there and
the counting problem from the canonical packed start.

## A 64-tick lift

Take any \(n\)-digit state with primitive slot period \(p\) and
an odd last-rank pulse count \(m\). The empty state is allowed,
with \(p=m=1\). Replace each digit \(x\) by seven copies of 2
followed by \(x\). Then append the twelve digits

    000030302001

The new parameters are exactly
\[
             n'=8n+12,\qquad
             p'=2048p,\qquad
             m'=596p+3m.
\]
In particular \(m'\) is again odd, so the lift can be repeated.

The digit rule decrements modulo four on an incoming one and
emits a one when the old digit is three. The first digit sees
constant ones. In the [paired encoding](divider-pairs.md) with
phase and labels zero, replacing each \(x\) by \(2,x\) makes
one old tick last four new ticks. Indeed the 2 sees constant
input and emits its value just at the last tick of the four.
All the 2s return. Applying this replacement three times gives
our seven inserted 2s, so the output of the expanded prefix
is constant throughout each block of 64 ticks. For a nonempty
prefix its primitive period is \(64p\) by the same pairing
three times. Equivalently, the first seven inserted digits
emit one pulse at the end of each block, forcing the phase
at a return, and reading the data digits then recovers the
old state.

## Finite tail calculation

Write \(s_0\) for the twelve displayed digits. Define \(s_{j+1}\)
by driving \(s_j\) with ones for 64 ticks. The 32 states
\(s_0,\ldots,s_{31}\) are distinct and \(s_{32}=s_0\).
**Every one of these states returns under 64 zeros.** The
counts under zeros and ones, respectively, in cyclic order are

    1 1 1 19 1 1 1 19 13 13 25 19 61 61 61 19
    61 61 61 13 25 13 13 4 1 1 1 19 1 1 1 4

    1 0 20 1 1 0 15 15 13 16 22 56 61 64 21 59
    61 64 22 24 13 16 5 1 1 0 20 1 1 0 4 1

They sum to 596 and 599. The complete finite check uses
4,096 ticks on twelve digits. For each of the 32 states and
both inputs \(v\), initialize \(z=s_j\) and the count to zero,
then repeat the following 64 times.

    h = (v, [z_1=3], ..., [z_12=3])
    count += h_12
    z_i = (z_i - h_(i-1)) mod 4     for i=1,...,12

Compare the zero result with \(s_j\) and use the one result
as \(s_{j+1}\). See [certificate](divider_growth_clock.py)
for this calculation and [the tests](test_divider_growth_clock.py)
for an independent check with packed pulse words.

The tail therefore advances its index once per old pulse.
One expanded prefix lap advances the index by \(m\) modulo 32.
As \(m\) is odd, exactly 32 such laps are necessary and sufficient
to restore it. At each fixed old time the 32 visits exhaust all
indices. Summing the two table totals gives
\[
                 596(p-m)+599m=596p+3m .
\]
For the empty input the same argument gives the return after
2048 slots. To check its minimality, the tail alone is driven by
ones with period a power of two, since each rank multiplies the
previous period by a divisor of four. Its 64-step action has
period 32, so its slot period must be \(64\cdot32\).

## All lengths for the first lift

Starting empty, after \(k\) lifts the parameters are
\[
  n_k=12\frac{8^k-1}{7},\qquad p_k=2048^k,\qquad
  m_k=3^k+596\frac{2048^k-3^k}{2045}.
\]
These formulas follow by summing the three recurrences.
The [counter](divider_growth_clock.py) also supports any given
odd-pulse initial parameters. All arithmetic has \(O(k+1)\)
bits for a fixed seed. The physical terminal count is \(6m_k\).

Given arbitrary \(n\), choose \(n_k\le n<n_{k+1}\) and append
any \(n-n_k\) digits. Projection onto the old prefix forces
the resulting period to be a multiple of \(p_k\). Since
\(7n+12<12\cdot8^{k+1}\), this proves the first bound.
The closed pulse formula applies to the explicitly constructed
states before these arbitrary extensions.

## A 256-tick lift

The same proof works with any active cycle of power-of-two
length whose states each return under idle drive.
To get the second bound, use a **nonempty** odd-pulse seed.
Expand each digit with fifteen preceding copies of 2. This
applies the pairing four times. Then append

    22223011001010200001

The finite calculation now gives

| Ticks per block | Active cycle length | Total on zeros | Total on ones |
|---:|---:|---:|---:|
| 256 | 1,024 | 61,525 | 61,486 |

Use the same loop above with twenty digits and 256 ticks,
stopping at the first return to the displayed state. All 1,024
zero returns are exact. The two independent verifiers use
literal simultaneous updates and packed pulse words.

Since the odd count \(m\) generates the cyclic group of order
1,024, the lift has
\[
        n'=16n+20,\qquad
        p'=2^{18}p,\qquad
        m'=61525p-39m.
\]
Here \(p\) must be even to keep \(m'\) odd, which holds for
every nonempty prefix. After \(k\) lifts from a single digit,
\[
        n_k=\frac{7\cdot16^k-4}{3},\qquad
        p_k=4\cdot2^{18k},\qquad
        m_k=(-39)^k+246100\frac{2^{18k}-(-39)^k}{262183}.
\]
Use \(n_k\le n<n_{k+1}\) and \(3n+4<7\cdot16^{k+1}\) to
obtain the second bound by projection as before.

One can improve its constant by taking the first 31 digits of
the [32-digit witness](divider-order.md) as seed. They have
period \(2^{30}\) and odd count, by the final quadrupling.
The same calculation gives, for \(n\ge31\),
\[
     P(n)\ge 2^{30}\left(\frac{3n+4}{16\cdot97}\right)^{9/2}.
\]

Run `python3 -m unittest test_divider_growth_clock` to check the
tables, the short-input lifts and the two-lift state of length
108, period 4,194,304 and pulse count 1,222,405. The first
256-tick lift from a single digit also agrees with the direct
divider at length 36, period 1,048,576 and pulse count 246,061.
