# Predicting period changes from one divider pulse word

In the [base-four divider](divider-order.md), consider any digit
prefix with state period p in slots. Let f(t) be the output pulse,
one when the final digit is three. Use ordinary forward time and
take the empty prefix to have the single pulse at p=1. Put

    m = sum_{t=0}^{p-1} f(t),
    v = multiplicity of x=1 in sum_{t=0}^{p-1} f(t) x^t over F_2.

**Growth rule.** Appending a digit multiplies p by q=4/gcd(4,m).
For q=4 or q=2 the new multiplicity is independent of the digit.

| q | New multiplicity |
|---|---|
| 4 | p-1 |
| 2 | v-1 |
| 1 | At most v-1 for at least one of each opposite pair of phases |

In particular, one can always force the state period to grow in
at most v+1 digits. This need not be fast when p is large.

Suppose p>=4 and require every step before the next quadrupling
to be a doubling. Either the requirement fails, or the number
of those doublings is **exactly v**. Indeed v=0 is equivalent to
m odd. Moreover, after a doubling, whether the next step
quadruples, doubles or leaves the period unchanged is already
determined **before choosing the digit**. If c(t) counts the
pulses strictly before t, the new pulse count is the number of
even c(t) on 0<=t<p or its complement in p. They have equal
gcd with four. This follows by comparing times t and t+p.

A consequence for any k>=1 further digits and p>=4 is the bound

    final period <= p 2^k

whenever q=1, k<=v or k=v+2. Otherwise the general bound is
p 2^(k+1). Each quadrupling must be followed by a multiplier one
if there is another step. To exceed the smaller bound one must
end on a quadrupling, with no stationary steps except those
forced. This proves the claimed cases. It gives a restriction
at every prefix in the search for [maximal
periods](divider-order.md#1-an-amortized-bound-and-a-search).

## Mahler coefficients

Write B_j(t)=binom(t,j). For an appended physical digit b the
pulse at t is the indicator that c(t)=b-3 modulo four. An exact
integer-valued polynomial lift is

    g(t) = B_3(c(t)+6-b) + 2 B_5(c(t)+6-b)    mod 4.

The two terms are congruent in their changes on adding four to
the argument, each changing by twice the argument modulo four.
The sum is periodic and its values at 0,1,2,3 give the assertion.
Thus one can recursively lift the divider by integer-valued
polynomials using sum_{s<t} B_j(s)=B_{j+1}(t), without any
division by nonunits in the residue ring.

For a faster multiplicity calculation use just the low bit.
Modulo two B_j is the product of those bits of t selected by the
one-bits of j. This follows by expanding (1+x)^t. Consequently
B_0,...,B_{p-1} are p-periodic and form a triangular basis for
the functions on a lap. Write d(f) for the largest nonzero
index in this basis. Then

    d(f) = p-1-v,          primitive pulse period = 2^bit_length(d(f)).

Indeed with T the unit time shift, (1+T)B_j=B_{j-1}, treating a
negative index as zero. The least a with (1+T)^a f=0 is d(f)+1.
On pulse polynomials taken modulo x^p-1=(x+1)^p the same operator
multiplies by 1+x^(-1), so a=p-v. A time shift by 2^k gives the
identity on f exactly if (1+T)^(2^k) f=0. This proves both formulas.

For q=4, c(t+2p)=c(t)+2 mod 4, so (1+T)^(2p) applied to g is
the indicator of one parity of c(t). That indicator has degree
d(f)+1=p by taking one difference. Hence d(g)=3p. For q=2 use
the same argument at lag p, giving d(g)=p+d(f)+1. For q=1, the
sum of the two pulse functions from opposite phases is the
indicator of the corresponding parity of c(t). At least one of
them has degree at least d(f)+1. This proves the table.

## Two steps from odd count

For m odd and p>=8, let g be the first appended pulse word
and write h_j for the times of its ones in 0,...,4p-1. There
are exactly p of them, one above each time t modulo p. To
find h, stably sort t=0,...,p-1 into four buckets numbered by

    (b-3-c(t)) m mod 4,

adding p times the bucket number to each t. Indeed m is its own
inverse modulo four. For the next digit let N_r count times in
the 4p ticks with cumulative g count equal to r modulo four.
Thus N_r counts pulses for initial digit r+3 modulo four. Put

    B = sum_j bit_0(h_j) bit_0(j) mod 2,
    C = sum_j bit_0(h_j) bit_1(j) mod 2.

Then

    (N_0,N_1,N_2,N_3) mod 2 = (B+C, C, B+C, C),
    N_0-N_2 = 2 N_3 mod 4,      N_1-N_3 = 2 N_2 mod 4.

In particular if B=1 exactly two choices quadruple the period,
one doubles it and one leaves it unchanged.

To prove this, let a(t) count g before time t. The sum of a(t)
is p(4p-1)-sum_j h_j, divisible by four because the h_j run
through all residues modulo p. Therefore the sum of the low
bits is even. The high bit of a(t) flips at the times h_j
with bit_0(j)=1. Its sum modulo two is B, since a flip
contributes 4p-1-h_j times and p/2 is even. The product of
the low and high bits is B_3(a(t)) modulo two and similarly
flips at times h_j with bit_1(j)=1. Its sum is C. Expanding
the four indicators gives the parity formula. The two
congruences now follow from sum N_r=0 and sum r N_r=0 modulo
four.

## Reducing to a shorter pulse

The state lap can be strictly longer than its last pulse
period. At the digits `000000003010000` the periods are
respectively **256** and **64**, with v=195. The pulses are
exactly at times 10,...,13 modulo 64. This example leads to
a [bounded-period extension](cut-time-divider-loop.md).

If the pulse period is h, use only h ticks as the input cycle
for the next digit. Determine q from the count there. The
new state period is max(p,qh), since the combined period is
the least common multiple of p and the period qh of the
new digit together with its incoming pulses. The outgoing
pulses can again be shortened. At the end, multiply the
primitive pulse count by the ratio of the state and pulse
periods for the physical readout.

The [code](cut_time_mahler.py) takes O(p) bit work to compute
v. Split the polynomial into halves L+x^(p/2) H. If L=H take
the extra multiplicity p/2 and recurse on H. Otherwise use L+H,
whose multiplicity is less than p/2. `reduced` uses this with the
[packed pulse algorithm](divider-order.md#2-a-packed-pulse-computation)
and costs O(h log(h+2)) bit work per digit from incoming period
h, plus the small cost of tracking p. `next_jump` enumerates
orbit representatives for the forced number of doublings until
a quadrupling. It can still cost exponential time.

Run `python -m unittest test_cut_time_mahler`. The tests include
all nonempty binary inputs at power-of-two lap lengths through
eight and compare the continuation bound to physical digit
periods for all starting vectors through eight digits.
