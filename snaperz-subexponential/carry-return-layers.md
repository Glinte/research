# Excluding return times by moving ranks in one eroding prefix

For **every** packed ordinary period,

    p_n >= n + 877222          for n >= 64,
    p_n >= n + 200006156       for n >= 224.

The [verifier](carry_return_layers.cpp) erodes an all-one row at a
single width b. Each moved particle certifies an impossible duration
for every width n >= b. It reuses the same short shifting array
throughout, without storing the trajectory or searching other widths.
This strengthens the [erasure lower bound](clock-lift.md#5-two-larger-windows)
at these widths. The time to obtain a bound still grows with the
certified duration.

## What is excluded

At width n>b let E_b be the section starting with b ones, and let S_b
be the section starting with a head greater than b followed by b zeros.
Allow n=b by taking E_b to be the all-one singleton and S_b the packed
singleton. The certified exclusions concern **any** segment

    x in E_b,        A^h x in S_b.

They apply on foreign cycles too. For b=64 every such h is at least
877223, and for b=224 at least 200006157. Starting at the all-one state
and ending at the packed root gives h=p_n-n+1.

At n>b, visits to the two sections alternate. Indeed from a peak
(a,0^b,z) in S_b the head counts down to one in a-1 sweeps. During
the first b-1 sweeps pushes through the zeros build b-1 ones after
the head. Later pushes preserve those ones. The second site is
positive after the first sweep, so no interior peak occurs. The
destination is the first E_b. This gives an injection of peaks
into E_b since the source is the immediately preceding peak.
Both sets have size C_(n-b), the Catalan number, by removing b
ones or removing b zeros and subtracting b from the head. Thus
every E_b is reached this way. Two successive E_b visits are at
least the certified duration **plus b** apart.

## The rank test

Use one-based ranks, and denote the site of rank i by q_i. Write D
for [particle retiming](family-reversal.md). If y = D A^h x then
y belongs to E_b by the [peak reflection](clock-lift.md#2-transfer-to-forward-completions).
Reversal and the rank formula give

    q_i(A^u y) = q_i(A^(h-u-i+1) x).                     (1)

Set w_0=O_b and w_s=G w_(s-1), where G sweeps then deletes a
terminal singleton when present. For both x and y the eroder word
w_(s-1) is a [balanced prefix](prefix-completion-jumps.md) at time s-1.
If it has length m>0 then the first m particle positions agree
with this prefix on both trajectories. Also the first m positions
at time s agree with A w_(s-1) before deletion. A terminal zero
leaves the boundary idle and a terminal singleton can pull extra
particles to its site without displacing any of the first m.

Suppose particle i moves in the sweep from w_(s-1). Then

    h = 2s + i - 2                                        (2)

is impossible. Substituting u=s-1 in (1) would equate that
particle's old and new positions. This proves an exclusion even
when the two full endpoint suffixes differ. A duration surviving
all tests is only a candidate, since the ranks beyond the eroding
prefix were never tested.

## Implementation and certificates

At a gate with effective left occupancy a, next occupancy c and
L particles already output to its left, mark these moved ranks.

* If a=0, none move.
* If a=1, ranks L+2 through L+c+1 move left.
* If a>=2, rank L+a moves right.

Each moved rank moves just once. A pushed particle becomes the
first particle of the next effective pile, which cannot push it
again. The marks in one sweep cost O(b) operations in total.

For b>=5 the first three head values after leaving E_b are 2,1,4,
so h=1,2,3 are excluded directly. At step s all marks from (2) lie
between 2s and 2s+b-2. Keep a circular array of b flags and consume
the flags for 2s and 2s+1 after each sweep. No later sweep can
change them. At extinction or the cap, read the pending flags to
the first unmarked duration. The cost through t sweeps is O(bt)
word operations with O(b) words and O(log(b+t)) bits per word.

| b | Cap | Sweeps used | Remaining width | First unexcluded h |
|---:|---:|---:|---:|---:|
| 16 | 451 | 225 | 16 | 451 |
| 32 | 2323 | 1161 | 24 | 2323 |
| 64 | 439773 | 438611 | 24 | 877223 |
| 224 | 100003000 | 100003000 | 172 | 200006157 |

Reproduce the two larger rows with

    g++ -O3 -std=c++17 carry_return_layers.cpp -o /tmp/carry-return-layers
    /tmp/carry-return-layers 64 439773
    /tmp/carry-return-layers 224 100003000
    python3 -m unittest carry_return_layers_test

The tests compare against literal particle positions and a set of
excluded integers, check arbitrary small suffixes directly, and
include the full width-64 certificate. The longer width-224 command
is separate.
