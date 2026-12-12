# An explicit block rule for the native particle pairs

The [native pair transfer](native-arch.md) has a direct solution.
For each supplied even-rank word it gives the entire next odd word
and an independent collection of binary choices describing the next
even word. The positions of all the choices and the exact number of
successors are computable without trying candidate paths. Only the
length of each primitive excursion in the input matters to the right.

Use a nonempty erodible trajectory in one of the alternating even
sectors. Take an even rank m, with m+2 still present. Write r,q,s
for the positions of ranks m,m+1,m+2. Positions are zero based. Use
[the four particle letters](particle-arch.md) in time order, so D
increases position, U decreases it, J is a suppressed rise and F
is a genuine stay. The even ranks only use D,U,J.

## The rule

Read the r word cyclically. Pair consecutive J's from the start of
each run. Each pair starts a block lasting up to the next pair.
The blocks must all be

    JJ D^a P U^b,             a,b >= 0.                          (1)

Here P is empty or a single **primitive** excursion of length 2h,
starting with U, ending with D and strictly below its starting
position at every interior time. The split is unique by reading the
initial D run and final U run. The two output words use exactly
the same time blocks.

| P | Odd rank q | Even rank s |
| --- | --- | --- |
| empty | J D^a J U^b | D^a JJ U^b |
| length 2h>0 | J D^(a+1) F^(2h-1) U^(b+1) | D^(a+1) (DU or JJ)^h U^(b+1) |

All h binary choices are independent for the local transfer. An
output J on the even rank still requires a join on its right when
the history is continued. To impose contact at both new ranks, at
least one DU must be chosen in a block whose P is based at the global
maximum r=m-1.

In particular let H be the sum of h over all blocks, and G the sum
over just these maximum-level blocks. The number of distinct
time-aligned adjacent profiles with contact is

    2^(H-G) (2^G-1).                                            (2)

To count by the visits of s to m+1, replace the last factor by
(1+z)^G-1. The odd position reaches m exactly 2G times. If m+2 is
the very last rank, there can be **no empty P** and every choice
is DU. The terminal count is then exactly G. For the even packed
root of width n>=4 one primitive rank-(n-2) word therefore gives

    p_n = length of the word,    T_n = (1 + (G mod 2)) p_n - n + 1.

Indeed at any rank m>=2 the unique longest run at position zero
begins at the packed root, so its primitive position period is p_n.
The terminal parity formula uses the ordinary full lap.

## Determining the odd particle

At an even rank the two members of the corresponding rank pair
are either together or one cell apart, and a split always crosses
a good pair of sites. The [native pair lemma](native-arch.md#1-one-walk-for-each-pair-of-particles)
gives the following facts.

* A step at an even rank is U,D or J. All J runs have even length
  between moves by the sector parity rule.
* With s-q denoted by e, one has e in {0,1} and e=1 exactly after
  a D of s. A split can occur only when q is at the left site of a
  good pair.

A J of r forces q=r at the beginning of that step. A D requires
q>r. On U the joined pile follows r and a separated q stays put.
Thus on every U the join test is determined by the next letter
other than U. One is joined exactly if that letter is J. This is
also the first-extra-particle case of the [turn rule](cut-time-turns.md).

There must be a J. Otherwise q can never be joined, since any
joined interval would have to survive the falls to the next D.
But q is nonconstant by erodibility. A constant q would have to
be m by contact, and then the first r step reaching m-1 would
pull q from m. A fall of q forces a join, giving a contradiction.

At the first J of each pair q is joined and stays, since it must
be joined for the second J. Its first letter is therefore J. If
the motion word between this pair and the next contains no D, q
stays joined on the second J and follows all U steps. This gives
the empty-P rule at a=0.

Otherwise, after the second J, q must stay separated up to and
including the source of the last D. It is joined at that D's
destination and follows the final U run. Thus the second J pushes
q one site ahead of r. Every initial D pushes it one farther,
except when that D is the last one and q must join. This proves
the empty-P rule if the motion word is D^a U^b.

If a U intervenes before the last D, put R equal to the position
reached by the initial D run, possibly empty. Then q is at R+1.
It stays fixed on genuine F steps until r first returns to R.
At that return the rank gate pulls q to R, causing a join. This
must occur and must be precisely at the last D. Thus the intervening
word is the single primitive P in (1). Its first 2h-1 ticks give
F and its last gives U. This proves the claimed odd word without
assuming the lengths of any right-hand cycles.

## All choices for the next pair

For the odd rank q, each D needs a split e=1, each J requires
e=0, and a U also requires e=0 since otherwise the pair would
separate by two sites. Each F run is preceded by D and followed
by U. Its length is 2h-1, and its first tick still has the parity
allowing a split. Indeed the preceding D moved q one place and
advanced time by one. While q stays put, the parity allowing a
split alternates. Thus only the first, third, ..., last F of
the run can have e=1.

These necessary conditions are sufficient locally. Set s=q+e
and use the chosen e's on F, including zeros on the other F's.
A q letter D places a D of s on the preceding tick, and a q
letter U places a U of s on the same tick. Each chosen F places
a D of s on the preceding tick and a U on its own tick. Fill
the remaining ticks with J. These marks never collide, since
each odd output block starts with J and chosen F's are separated.
Directly, subtracting e on the current tick and adding e on the
next to the q displacement gives exactly the marked s displacement.

For the rank gate giving s, the gap after moving q is
e minus the q displacement. It is one precisely at a q letter U
or chosen F, forcing U of s. Every other case gives zero, allowing
D or J as marked. At the first tick t of a block, r=q=s and t+r
is odd by pairing the J runs from their start. Each substituted
even word has only even runs of J and has the same net displacement
and duration as its input. Thus t+s is odd on each move, and all
splits follow a D on an allowed parity. The resulting block is
exactly the stated even output. This proves the local converse.

At each block start r=q=s by the two consecutive joins. Within
an empty-P block the three maxima agree. Within a proper-P block
of peak R the odd rank reaches R+1 on 2h observations. Each chosen
slot reaches R+2 once, all other observations of s stay at most
R+1. These bounds prove the contact tests, (2) and the terminal
readout. Different choices give different words at their specified
time origin.

## Compressed evaluation

Supply a binary concatenation program of size g for a word of length
p. The [compiler](cut_time_native_blocks.py) rotates to a J run,
pairs J's with a two-state scan, and treats each pair as a delimiter.
For each motion fragment store length, displacement, initial D and
final U lengths, maximum relative position and number of visits to
that maximum including both endpoints. These summaries concatenate
by shifting the right maximum by the left displacement and counting
a shared maximum endpoint once. For a complete gap with initial and
final runs a,b, the maximum must equal a and also displacement+b.
It must occur once when the runs exhaust the gap, twice otherwise.
These conditions are exactly (1).

At a program node keep the incomplete first and last motion fragments
and the compiled complete blocks between them. Each join makes at
most one new complete block. The two output programs are stored by
concatenation and binary repetition, with XY denoting the choice
between DU and JJ in the even template. Keep also H and the maximum
and G, dropping contributions below the greater maximum at a join.
The number of output nodes is O(g log(p+2)); all work is polynomial
in g and log(p+2), including (2) modulo a supplied positive integer
with the usual additional polynomial dependence on its bit length.
Explicit decimal expansion of (2) can require exponentially many
digits in the input length.

This leaves unresolved the need to construct a small input program
and to choose the slots that can reach the final boundary. In
particular, local freedom alone gives no bound on the cost of
constructing one canonical lap.

Run `python -m unittest test_cut_time_native_blocks`. The tests
include all 714 noninitial edges in the saved native graphs through
period 64, free choices up to five slots on every such source,
actual odd and even outputs through width ten, canonical terminal
counts through width 22 and a primitive excursion of length 2·10^120.
