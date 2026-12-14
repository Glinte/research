# Reading two transfer marks on a repeated support pattern

Take an inverse packed lap of width n from the root, at times
\(0,\ldots,p-1\). Write \(s_i\) for the support of site i, with
zero exterior. Let D bound the factor ratios of the **separate
pair words** \((s_i,s_{i+1})\). The factor ratio is the maximum of
one and the number of distinct length-k substrings divided by k,
over all positive k, with no wrap.

The [pair counter](support-mirror.md#one-extra-bit-on-the-transfer-list)
needs a second bound for a list of transfer marks. We give a
condition on repetitions of a single site's support that suffices
for this bound. It holds automatically within stretches of runs of
length at most three. On all 51 packed laps tested, a partition
into at most **two pieces** sufficed on every repetition, including
the ones with longer runs.

## What the two pairs know

Fix \(1\le i<n\) and put \(L=s_{i-1}, S=s_i, U=s_{i+1}\). At each
maximal positive run of S make a record. The common word C has
one letter \((z,m)\) per record, where z counts the immediately
preceding zeros and m the positive ticks. Include the initial zeros
from the packed root and ignore any zeros after the last run.

* The left pair knows \(b=\#\{L=1\}\) on the run.
* The right pair knows \(\chi=[\#\{U=0\}>1]\), the bit for
  multiple discharges. It also knows u, the first U of the run,
  and w, the U immediately after the run.

While S is zero, U persists into the next tick. Thus w is the next
record's u, or zero at the end by return to the packed root.
Every positive run ends with \(L=1,U=0\). While S stays positive,
L cannot drop, so L reads \(0^a1^b\) for \(a=m-b\), with \(b\ge1\).
In particular the terminal site has \(b=1\) and requires no
alignment of marks. Its right support is always zero.

## A sufficient condition for counting

Take every maximal interval of C with least period d and length
at least \(2d\). Trim d records at each end. Partition the remaining
records into at most K consecutive pieces. Within each piece
**one row** of the following table must hold. An arrow means the
input determines the output among the records of each phase modulo
d. The function can differ between phases and between pieces.

| Input | Output | How to read the piece |
|---|---|---|
| \(b\) | \(\chi\) | Use the left pair |
| \((\chi,u,w)\) | \(b\) | Use the right pair |
| \((b,w)\) | \((\chi,u)\) | Read the left pair backwards with the final w |
| \((b,u)\) | \((\chi,w)\) | Read the left pair forwards with the initial u |

Use \(K\ge1\). For a piece of length at most d every row holds.
The functions only have to exist on the indicated occurrences.

**Theorem.** From n alone the [counter](support_pairs.py) computes
the period, midpoint bit and physical pulse count in deterministic
\(\operatorname{poly}(n,D,K)\) bit work. Neither the partitions nor
the functions need to be found by the counter. Bounds of
\(\exp(o(n))\) on D and K would suffice. Both growth bounds are open.

### Proof

The two words \(V=(C,b)\) and \(W=(C,\chi,u,w)\) have binary
concatenation grammars of size \(g=\operatorname{poly}(n,D)\).
First use the [factor to grammar bound](local-history.md#4-bounding-the-number-of-phrases)
on each pair. A grammar for the maximal constant-S stretches is
obtained by retaining the first and last stretches of a rule and a
grammar for all interior stretches. At a join at most one pair of
stretches merges. Lengths, counts and endpoint bits compose and have
\(O(n)\) bits since \(p<4^n\). On the resulting alternating list,
attach the preceding zero length to each positive stretch and use
the first U of the following zero stretch for w, supplying zero at
the end. Adjacent letters require only a fixed-size margin at a
grammar join. This constructs both words independently.

Fix a factor length k. Apply the [template and maximal interval
argument](rank-factor-runs.md#fixing-the-possible-periods) to V and W.
Its grouping uses only the common projection C. It bounds all but
\(O(g)\) possible least periods \(d\le k\) by charging \(O(g^2 k)\)
factors directly. For each of the listed d there are just
\(O(g^2)\) different pairs of whole marked maximal intervals, since
a grammar seam can witness at most two maximal d-periodic intervals
of length at least \(2d\) in the projection. The argument works with
arbitrary annotations. Length one costs at most \(g^2\) by the
terminal rules.

On one such whole interval charge \(O(Kk)\) starts for the margins
and piece boundaries. For a factor inside a piece choose its input
word V or W from the table. The input factor fixes its starting phase
modulo d, since it includes a whole rotation of a primitive d-block
of C. Hence the selected functions are fixed. The first two rows
recover the target factor of \((b,\chi)\) immediately. The other
two admit at most two target factors, since only one boundary bit
is missing. In the backwards case the recovered u becomes the next
input w when reading to the left. The forward case is symmetric.

A size-g grammar supplies at most \(gk\) input factors. Summing
over pieces, marked intervals and periods gives at most
\(O(g^4 K k)\) factors of the target word. The pair counter needs
exactly this word per receiving site in addition to the pair words,
which proves the claim including discovery.

The same proof allows trimming \(Hd\) on both sides and using
functions of phase modulo \(qd\), \(1\le q\le H\), with q chosen
per piece. Each input factor now has at most H possible phases.
The ratio bound becomes \(O(g^4 K H)\). In particular one may ask
that just b or just \(\chi\) have period \(qd\) on each piece.

## A backwards rule independent of the period

For \(a=0\) the first m−1 ticks have U positive and the final tick
has U zero. Hence \(\chi=0\) and \(u=[m>1]\). For \(a>0\), w is
zero exactly when the last of the a ticks with L zero is a discharge.
Indeed the update at a positive site is
\(x'_i=1-L+x_i U\). At the end of those a ticks the pile is one
exactly in the stated case. It stays fixed until the final discharge,
which sends its size minus one.

It follows that for **every** \(a\le1\)
\[
       \chi=[b<m]\,(1-w),\qquad u=[m>1]\,(1-\chi).
\]
In particular, for m two, once \(\chi=1\) it stays one through
every consecutive run of length two. The outgoing w is zero and
the next u is zero. For general a let E mark a discharge strictly
before the last two ticks. Then
\[
       \chi=E\ \lor\ ([b<m]\land [w=0]).
\]
In fact if a nonfinal discharge occurs and E is false, it has to
occur on the penultimate tick, the last L-zero tick. The converse
uses the preceding description of w.

Positive a is a full zero run of the preceding site, so
[neither two nor four is possible](gap-transfer.md#restrictions-from-the-preceding-cell).
Consequently **m at most three always gives \(a\le1\)**.
Any string of these records, with arbitrary zero lengths and
positive lengths, can be read backwards with just one boundary
bit. In a repeated pattern one phase fixes m, giving the third
row of the table automatically on all such stretches.

At even width the [alternating sectors](local-score-obstruction.md#1-a-cube-with-exactly-one-canonical-vertex)
give more. A positive site facing a zero must be a right member
of a pair, counting the unpaired head in the staggered sector as
a right member. The preceding site's discharge just before birth
therefore puts site i at right parity on its first positive tick.
It has the same parity at its final discharge. Thus m is odd and
all discharge offsets are even, counting from zero. The gap between
positive runs is odd by the same reasoning, so any positive a is
odd. At m five the remaining case is \(a=3\). Only offsets zero
and two can discharge before the final tick, giving
\(\chi=(1-u)\lor(1-w)\). One extra bit u therefore suffices
through length six at even width.

### A limit of the local readout

In general a backward step given \(z,m,b,w\) can have **three**
different output pairs \((\chi,u)\), even if also given the
initial pile h. Here are examples on packed laps. The times
are inverse ticks of the first positive letter with the root at
zero. Right support words and start times correspond in order.

| n | Site i | \((z,m,b,w,h)\) | Start times | U on the run |
|---:|---:|---|---|---|
| 29 | 23 | \((1,4,1,1,2)\) | 10073, 2527, 8760 | 0110, 1010, 1110 |
| 36 | 20 | \((7,7,2,1,4)\) | 34728, 34062, 22480 | 0111110, 1101110, 1111110 |

Both rows realize \((1,0),(1,1),(0,1)\). A single additional
bit at this record cannot distinguish the three. This leaves
open the use of neighboring records, longer memory or functions
chosen separately on each repetition.

## Measurement on literal laps

The [scanner](support_repeat.cpp) found K one at widths 1 through
46, 48, 50, 52, 56 and 69 except for the following six, all with
K two. Each witness gives the **untrimmed** interval in one-based
run numbers including both endpoints. All have least period one.

| Width | p | Site | First | Last | Common letter |
|---:|---:|---:|---:|---:|---|
| 39 | 705972 | 28 | 29636 | 29641 | (1,4) |
| 42 | 185444 | 19 | 10567 | 10572 | (1,5) |
| 43 | 2232314 | 20 | 86911 | 86916 | (1,7) |
| 50 | 439822 | 19 | 42622 | 42637 | (1,5) |
| 52 | 1527300 | 23 | 54432 | 54438 | (1,5) |
| 69 | 1125011 | 19 | 42622 | 42637 | (1,5) |

At width 42 the four central records have b values 5,2,2,2 and
discharge bits 0,1,1,0. The first and last of these four agree
on all three right inputs. The last three have equal b, yet give
conflicting outputs for either direction with one boundary bit.
Cutting after the first record makes b constant on each piece.

    g++ -std=c++17 -O3 support_repeat.cpp -o /tmp/snaperz-support-repeat
    /tmp/snaperz-support-repeat --decode $(seq 1 46) 48 50 52 56 69
    /tmp/snaperz-support-repeat 1 39 45
    python3 -m unittest test_support_repeat test_rank_alignment_census

The columns give width, period, site, K, first, last and d. Zeros
indicate no witness. Replacing `--decode` by a positive piece budget
selects the periodicity test in the extension above. It reports the
least H in place of K and considers all periods d, including multiples
of the primitive period. With one piece the largest H in the sample
was six at widths 39 and 45. Both witnesses have m two throughout.
With two pieces every H was at most two.

### Cost of the decoder scan

The [block search](rank-alignment-census.md#all-shifts-in-near-linear-time-per-rank)
lists maximal intervals of length greater than 3d. Shorter ones
always need just one piece. Reject nonprimitive periods by testing
for a period d divided by each prime divisor of d in two copies
of the block. The prime factors come from a sieve. On the trimmed
interval grow one piece while maintaining four partial functions,
keyed by phase and input. Cut immediately before the first record
on which all four have failed. Every subinterval of a valid piece
is valid, so extending the first piece of an optimal partition
to this greedy cut cannot increase the number needed.

For N records the total length of the surviving intervals is
\(O(N\log(2+N))\). Group periods in bands of ratio 3/2 and
consider the middle third of each interval. At any point in that
third there is at least d length on either side and at least
1.5d on one side. If two such thirds cover a common point with
the longer side in the same direction, their overlap in the
original intervals has length at least 2.5 times the smaller
period. This is at least the sum of the two periods. The common
part then has the gcd period, which extends through both repeated
blocks. Primitivity and maximality make the intervals identical.
Thus each band covers each point at most twice by middle thirds.

Using ordered maps and the [exact block names](repeat_scale.h)
costs at most \(O(N\log^3(2+N))\) word operations per site
after forming the records. This bound includes the divisibility
checks even on discarded periods. The scanner stores the full
support history and caps measurements at three million ticks.
It is a diagnostic. The counting theorem uses the pair counter.
