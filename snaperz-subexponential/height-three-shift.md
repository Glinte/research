# Mixing at density one begins at height three

**Theorem.** There is a jointly stationary critical law with heights
in 0,...,3 whose spatial and temporal actions are both mixing and
whose temporal entropy is **(4/187) log 2** nats per update.

The [height-two certificate, section 5](height-two-rings.md) proves
zero temporal entropy at heights 0,...,2 under the same height
evolution and stationarity assumptions. Thus the height threshold is
sharp. Compared to the [first critical code](critical-shift.md), this
example lowers the maximum height from four to three and eliminates
the finite phase factor. It has a smaller positive entropy rate.

There are exact width, period, long-power and fixed-point algorithms
for this subsystem on rings. At width 19, for example, it consists of
one cycle of length 285, hence 285 distinct labelled states. It uses
a periodic boundary. The canonical finite extender has pinned ends.

## Two words along a diagonal

Use bi-infinite concatenations h of the following words, in any order
and alignment.

```text
01010003020100010002212021100302111111010221202010302211113121120212111212121110101010101
01010002010001000201101110030211101000002120201000221101011102211112211020111121111121110101010101
```

They have lengths 89 and 98. The marker 010100 occurs exactly at
their starts. For every j put a=h_(j-15), b=h_j and c=h_(j+15).
Then a<=b+1, b<=c+1 and

    h_(j-2) = J(a,b,c) = b       if a=b+1,
                          a       else if b=c+1,
                          b+1     otherwise.                         (1)

These are finite local claims. Every required window fits in two
consecutive words. The [certificate](height_three_shift.py) checks
all four ordered pairs, including the markers and 628 instances of
(1). The words were found by looking for translations by two sites
in fifteen inverse updates, then reading spatial periods 89 and 98
in diagonal order. Only the displayed identities enter the proof.

Define the spatial height and occupancy at site i and inverse time t
by

    H_i(t) = h_(15i-2t),       X_i(t) = 1+H_i(t)-H_(i-1)(t).

With f(x,y)=x[y=0]-[x>0], (1) is precisely
H_i(t+1)=H_i(t)-f(X_i(t),X_(i+1)(t)). Thus X follows the
[Snaperz inverse rule](ring-parking.md), has entries in 0,...,4,
and integrated current across each cut bounded by three in absolute
value over all time intervals.

The map from h to the single occupancy row X(0) is injective. Compute
the next fourteen rows. Since 2 is invertible modulo 15 they give all
values a_j=1+h_j-h_(j-15). In addition (1) gives

    h_(j-2)-h_j = -f(a_j,a_(j+15)).

A step of +15 followed by seven steps of -2 recovers each adjacent
difference h_(j+1)-h_j. Every h has minimum zero, fixing its constant.
Thus spatial left shift on X is the fifteenth power of left shift on h.
Inverse time evolution on X is the second power of right shift on h.

## A mixing measure

Walk along the words one digit per step. At a word end independently
choose either next word with equal probability. Use the stationary
Markov chain on (word, offset) with each of the 187 states having mass
1/187. This is irreducible, and aperiodic since gcd(89,98)=1.
Consequently its shift is mixing, as are the powers 15 and -2.
The marker and the different words recover the whole chain from h,
which is in turn recoverable from X. Each step has entropy log 2 at
the two ends and zero elsewhere. Grouping into pairs of consecutive
steps doubles the entropy rate, giving the stated temporal entropy.
The mean occupancy is one by stationarity of heights. In particular
this example provides a mixing law at the critical density left open
by the [subcritical theorem](bulk-entropy.md). No claim about the
geometric product measure follows.

## Exact ring queries

Let d be the primitive length of a periodic diagonal word, in digits.
Injectivity gives primitive spatial and temporal periods

    d/gcd(d,15)    and    d/gcd(d,2),

respectively. A ring of width N admits it precisely when d divides
15N. Given the occupancies one can run the inverse construction above
on a diagonal of length 15N, then reject unless all markers and words
are valid and the initial row agrees. Finite recognition and signed
long powers take O(N) coordinate operations plus arithmetic on the
clock. The primitive length is a shortest cyclic rotation match.

The number of labelled states on N cells fixed after t>=0 inverse
steps is

    C(gcd(15N,2t)),

where C(m) counts diagonals fixed by shift m. Indeed both 15N and 2t
must be periods and the correspondence is injective. For m>=1 the
exact recurrence is

    C(m) = C(m-89)+C(m-98)+89[m=89]+98[m=98],

with nonpositive indices zero. To see it, mark the start of the word
containing position zero. If its length is b there are b choices of
offset. Fill the remaining m-b sites by a linear sequence of whole
words. Unique decoding justifies counting also imprimitive sequences
this way. The generating function is therefore

    (89 z^89 + 98 z^98)/(1-z^89-z^98).

This gives a linear number of additions of O(N)-bit integers, including
the entire counting precomputation. It counts only the displayed
subsystem. Run `python -m unittest test_height_three_shift` for the
local identities, decoding, direct periods and independent finite
enumeration checks.
