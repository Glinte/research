# Finite-horizon counting for the stopped basin and erodible rows

Let S_n be the number of rows in the [stopped root basin](peak-gap-stopped.md)
and E_n the number of erodible rows. The following exponential lower
bounds use only the first 16 inverse sweeps from each accepted row.

    S_n = Ω(3.003^n),       E_n = Ω(2.470^n).

In particular a method materializing the root component of A and P as
in [the single-rank algorithm](peak-gap-tree.md) has at least this first
cost. These bounds concern the size of the classes. The canonical
period alone may be much smaller.

## A language for the first visit to a zero

A finite word u over nonnegative integers passes guard h when the
appended zero of u||0 becomes positive within h inverse sweeps I.
This event is independent of every continuation to the right of that
zero. Until it changes, its right gate fixes it and the preceding
prefix updates autonomously. Guard zero is always false, and for
nonempty u the recursion is

    guard_(h+1)(u)  iff  u[-1]>=2 or guard_h(I u).

Indeed the first inverse sweep transfers a unit or more into the
zero exactly in the first case. Otherwise it acts as I on u. The
empty prefix fails every guard.

Now read a word from left to right, allowing every positive letter
and allowing zero only after a prefix passing guard h. Every site
of a valid word becomes positive at some time from 0 to h. Every
prefix therefore has mass at least its length. A first strict
deficit would be a zero after a balanced Catalan prefix and would
stay zero forever. A valid word of mass m consequently pads with
zeros to a width-m Catalan word in the stopped basin. Indeed all
sites through the initial last occupied site have been visited.
A valid word of length m and mass m is erodible by the
[permanent-zero characterization](periodic-tree.md).

## Constructing the guard automaton

The inverse output at site i is

    p_i + x_i [x_(i+1)>0],
    p_i = [x_(i-1)=0]          if x_i>0,
          max(x_(i-1)-1,0)     otherwise,

using exterior zeros. This follows by applying the two incident
inverse gates in order. The first preserves positivity at i and
the second sees precisely that bit on its right.

At horizon h a deterministic automaton can cap inputs at h+1.
For h=0 take one rejecting state. To increase h by one, maintain the
old state s through the output strictly before the pending site, its
input a and its partial output p. On reading b advance the old state
with p+a[b>0], change the pending input to b and compute the new
partial output from a and b. Start with a pending zero of partial
output zero. Its extra leading zero does not affect the guard.
Accept when a>=2 or when advancing s with p gives acceptance.
Capping a at h+2 preserves every old transition, since the only
decrease of an unbounded input before that transition is by one.

The implementation generates just reachable states and minimizes
after each lift. Refining first by acceptance, then by acceptance
and successor classes, gives successively equality of outcomes on
all continuations of length at most 0,1,2,... . At stability this
is equivalence on all words. The hash used to find equal signatures
is checked by exact comparisons.

## Two positive vectors certify the bounds

Use h=16 and restrict actual letters to 0 through 17. Write i.a
for the successor from state i on letter a. Include only allowed
letters in sums. The [verifier](peak_gap_window.cpp) finds a
positive vector v on all 22903 states satisfying

    sum_a v(i.a) 3.003^(-a) >= v(i).                         (1)

Generate words until their mass first reaches or passes n-17,
where n>17. The tree is finite by the prefix bound on length.
The mass of a leaf is in [n-17,n-1]. Repeated use of (1) gives at
least v(start) 3.003^(n-17) / max(v) leaves. Append the remaining
mass in one positive letter, allowing any size for this last letter,
then pad with zeros to width n. The last occupied site identifies
the end of the old word so this gives distinct basin rows.

For the balanced count take d(i) to be the minimum surplus
(mass minus length) of a valid path from the start to i. This
is nonnegative, or infinite if unreachable. Retain tight edges

    d(i.a) = d(i) + a - 1

with finite endpoints. Keep only the states with a tight completion
to some state of d=0. The start remains. All tight paths from the
start have actual surplus d at their endpoint. In fact every
balanced valid path uses only tight edges, since any strict slack
would persist to its endpoint. The verifier finds 12996 retained
states, a maximum shortest completion length of 16, and a positive
vector w satisfying

    sum_(retained tight a) w(i.a) >= 2.470 w(i).             (2)

Thus at least w(start) 2.470^(n-16) / max(w) distinct tight prefixes
of length n-16 exist. Complete each to balance, then pad by ones
to length n. Each result is erodible and preserves the whole prefix.

## Reproduction

Run

    g++ -O3 -std=c++17 peak_gap_window.cpp -o /tmp/peak_gap_window
    /tmp/peak_gap_window

Expected output

    basin 3003/1000 verified on 22903 states, max tail 0, iteration 35
    balanced 2470/1000 verified on 12996 states, max tail 16, iteration 39

For (1) start with a constant positive integer vector and apply the
left side by Horner's rule in 1/3.003, rounding down at each division.
For (2) sum the successors and divide by 2.470 rounding down. Stop
as soon as every updated coordinate is at least the previous one.
The old vector certifies the claim because all rounding was down.
The iteration checks that each coordinate stays in (0,10^14).
Even before division the intermediate values are bounded by
1000 times 30 times 10^14, below the unsigned 64-bit limit.
The program also compares each guard with literal inverse sweeps
on all words of lengths up to six over {0,1,2,3,4,50}.
