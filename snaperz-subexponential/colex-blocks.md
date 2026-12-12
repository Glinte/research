# Exactly how many colex layers can be combined into one jump list?

A direct grammar stores the entire list of signed integer displacements
in [cyclic colex order](colex-sweep.md), one letter per possible
displacement, using constant runs and concatenations. Both letters
and rules count against size.

**Theorem.** A product of k consecutive correction layers in increasing
order admits such a grammar constructible in exp(o(n)) bit work
exactly for k=o(n). This is uniform in the starting rank. The upper
bound also permits **arbitrary repetitions and reordering** within a
chosen set of o(n) gates, paying polynomially for the supplied word.

The full ordinary sweep itself takes exponentially many distinct
signed displacements in this numbering. Even allowing modular
displacements changes this lower bound by a factor of at most two.
The restriction to one direct list is important. It leaves the
[cubic grammar](colex-sweep.md) of separate layers, arithmetic
expressions on letters, and all other numberings open.

## 1. A small subset of gates

Use a supplied word of length L in the corrections N_i. Observe each
rank i, i+1, i+2 for every gate used, omitting the virtual particle
n+1 with position n. Let m be the number of distinct observed
particles, at most three times the number of distinct gates.
There is a construction in

    poly(n+L) binom(n+m,m)^3                                (1)

bit work. Indeed for each observed particle at site a record

    (a, s_a, s_(a+1))

and record the first site b of multiplicity at least two, with b=n
if absent. All three lists are weakly increasing with entries in
[0,n]. This bounds the number of records by the expression in (1).

These data are closed under every selected correction and give its
integer displacement. For particle i at site a the rank gate can only
move particle i+1 between sites a and a+1, and its right guard is the
position of i+2. The condition a>b is known. When a move is legal,
s_a and s_(a+1) are known directly. To find s_(a+2), use the last
mass recorded at a+1 if either particle i+1 or i+2 is there.
Otherwise i+1 is at a and its guard is farther than a+1, so that
s_(a+2)=i+1. The [jump table](colex-sweep.md#3-restoring-the-rest-by-jumps)
now applies. Update s_(a+1) by one unit and update every record
reading this boundary, including the moved particle. The first
branch b stays fixed. This proves closure and equality of the net
displacement on identical records for the whole word.

For grammar construction, descend in cyclic colex order and memoize
the concatenation for a prefix of k cells and total mass t still
to be chosen. Store k,t, the earliest double site found so far and
the partial triples for the suffix. The observed particles already
seen are exactly the observed ranks greater than t. Each new site
choice determines its matching triples. At any leaf compute the
jump on a representative. The closure property makes memoization
valid. Partial lists obey the same counting bound as full ones up to
a polynomial factor. Every call has at most n+1 children. This
proves (1). When m=o(n), the logarithm of the binomial is
O(m log(1+n/m))=o(n), with zero at m=0.

The record argument also permits a compressed gate program giving
the word by concatenations. For each grammar rule and each reachable
record store the new record and displacement. Compose by evaluating
the right block on the left block's output and adding displacements.
All displacements telescope between two ranks of the state space
and have O(n) bits regardless of the expanded program length.
Using a dictionary of feasible records from the leaf construction
proves (1) with L replaced by program size. The supplied Python
compiler takes explicit gate words.

## 2. Many jumps forced by one block

Suppose the block covers a,...,b, with k=b-a+1. Put

    h = min(floor(b/3), floor((k+1)/2)),     r = b-3h.

Use the 2^h words

    1^r || (h+1) || V_0 || ... || V_(h-1) || 1^(n-b-1)

where each V is independently (1,1,0) or (2,0,0). The surplus
starts at h after the head and loses one per block, so these are
legal. For h>0 the first branching cell is r. The only active
corrections in the given range exchange the two choices in each
block. The earlier ranks at or before r are disabled. The first
particle of V_j controls a legal exchange and the second particle
is at distance at least two from the next block after the move.
These controls have ranks

    i_j=b-2h+2+2j,      0<=j<h,

which lie between a and b inclusive. In particular the final
singleton tail requires no assumption about its later evolution.

Write u_j=r+1+3j for the site of the first particle of V_j.
It has positive incoming surplus h-j, the controlling rank exceeds
u_j+1, and the correction contributes either sign of

    w_j=B(u_j,i_j).

The sign is positive for (2,0,0). Neither the surrounding choices
nor their previous updates change the weight. These weights are
superincreasing. From the ballot recurrence B(u+1,i+1)>=2B(u,i)
for i>=u+1, using the last two summands. Also B(u+1,i)>=B(u,i)
for i>=u+2. Together these give w_(j+1)>=4w_j. The largest
different sign therefore separates any two sums.

This gives at least 2^h letters for any direct list. In particular
h>=floor(k/3). For a whole ordinary sweep use the inverse increment
on the displayed inputs. None has rank zero when h>0, so that the
increment adds the same one to each total displacement. Reducing
differences of ranks modulo C_n can identify at most two different
integers with a given residue. This proves all lower bounds.

Run `python -m unittest test_colex_sweep test_colex_blocks`. The
[block compiler](colex_blocks.py) is tested against independent
grammar layers in both orders, with repeated ranks, and on a
width-30 sparse program. The lower-bound families and each of their
signed sums are checked through width 26.
