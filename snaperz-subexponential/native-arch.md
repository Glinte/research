# The first unbounded erodible family in the even sectors

**Theorem, computer assisted.** Among nonempty erodible states in
the two alternating even sectors, the first supplied sweep duration
p permitting arbitrarily large widths fixed by A^p is **64**. There
are already exponentially many such states at every sufficiently
large even width. All of these eventually have primitive period 64.

This strengthens the [period-26 result](particle-arch.md) by imposing
the same sector test as the even packed root. The test and erodibility
together still allow many distinct orbits. This statement concerns
the number of states at a given temporal period, not the period of
the packed root.

## 1. One walk for each pair of particles

Time zero is in S0. At time t, [good pairs](defect-front.md) start
at sites of parity t. The sweep exchanges S0 and S1, so only even
periods are possible. Use one-based particle ranks and zero-based
positions. For rank pair (r-1,r) with r even let

    k = r - position(r),    a = position(r) - position(r-1).

The [contact test](periodic-contact-transfer.md) requires all particle
heights to reach one. Every good pair has even mass, so a is 0 or 1.
A split a=1 goes from the left site of a good pair to the right,
hence t+k is odd. The two particle heights are k-1+a and k.
In particular k>=1, and k=1 requires a=1. It also gives contact
for the odd particle.

Use [U,D,J](particle-arch.md) for increase, decrease and no change of
k. There is no F. Indeed a gap of at least two after moving the odd
particle would remain so at the next time, contrary to a<=1.
A U ends with gap zero, a D with gap one and a J with zero.
Consequently

    a(t) = [the preceding letter was D].

A move of the even particle requires t+k odd. Otherwise its pile
starts a good pair and has odd positive size. The cumulative mass
through the pile is odd, so the even particle has a following
particle there and cannot advance right. The effective carry from
the preceding site is even by the good-pair sweep rule, so it
cannot be pulled left either. At the head the same argument uses
zero incoming carry.

Conversely, take closed walks with these properties. Each has minimum
one, the time of every minimum is even, and rotating to a minimum
uniquely fixes its absolute starting height. The first pair has
k<=2 and consists of a nonempty selection of pulses D,U around
even times at height one, separated by pairs J,J. Its odd particle
is fixed at zero. For consecutive pairs write h for the previous
even height, L for its current letter, and put

    z = h+2-k-a,         g = z + [L=U] - [L=D].

These are the gap from the preceding even particle to the new odd
one before and after the preceding even move. Check

1. z>=0, with z>0 under D and z=0 under J.
2. Reject g=1 with a=1.
3. The next pair's letter is U exactly for g=1 or for g>=2 with
   a=1. In every other case it is D or J.

For step 3 the [rank gate](facilitated-sweep.md) pulls the odd
particle left at g=1, advances it at g=0 with a=1 and otherwise
leaves it fixed. Check 2 excludes the resulting gap of two. Gap
one forces U and gap zero permits D or J as stated. Enforce the
choice by check 1 at the following pair. End at any word without J.

This reconstructs a genuine sweep trajectory. The positions are ordered,
the Catalan bounds hold and all particles touch height one. No split
straddles two different good pairs. At a positive left pile of a
good pair the last particle cannot have even rank, since its letter
would have to be J and hence require a following join. Thus that pile
is odd and so is its partner. A zero left pile has even right partner.
A staggered unpaired head is even and a staggered last cell is zero
by the same argument. These are precisely the sector conditions.

There is no possible continuation after a word without J. Indeed
z=0 would require U and keep the particles joined through every
successive U, impossible at the next D. Hence z>=1 always. At h=1,
the Catalan bound on the odd particle implies z<=1 and U is forced.
This changes z from one to two. From z>=2 the updated gap stays
at least two or becomes zero, precluding a return.

## 2. A much shorter list of initial words

At width two take (UD) repeated, and at width four repeat UDUJJD
(up to time rotation). For any larger width every erodible native
orbit has a phase starting with four ones. To see this, take a time
when the first four cells are balanced. This is possible by contact.
The four cells form a native word. In S1 the fourth cell must be zero
since the cumulative mass before it is even and a positive left
member of a good pair would be odd. The entire native width-four
list, in time order, is

    1111, 2020, 1300, 4000, 3100, 2110.

The inverse can retrace this list to 1111 with any Catalan suffix,
since in forward time through the five displayed transitions the
prefix always ends the step in zero and the suffix sweeps independently.

From 1111 followed by an aligned nonempty Catalan suffix u the
[four-one return theorem](prefix-four-return.md) gives time
12+head(A^5 u). The head in that expression is positive even.
The only head-one times strictly before this return are 0,2,6,8,
counting the initial visit. These are exactly the U times of the
first rank pair. Thus enumerate ordered compositions of p into
even parts >=14, placing these four U ticks in each part and a D
immediately before each U (cyclically). All other letters are J.
Rotations may coincide. This list is a necessary test only.

## 3. Complete search

The [C++17 generator](native_arch.cpp) starts each source at a
contact. At time zero h=1 permits just three target starts
(k,a)=(1,1),(2,0),(3,0). It applies Section 1, requires closure
and a D ending at one, and identifies simultaneous rotations. It
marks all vertices with a path to an end. The [saved words](results/native-arch.txt)
contain every successful vertex. The [independent reader](native_arch.py)
reconstructs every edge by aligning all even rotations and testing
Section 1. Every distinct relative phase is counted, including
different phases of the same target. Simultaneous rotation gives
a bijection of continuations, so this counts labelled S0 histories.
Doubling gives the count on both sectors.

Two finite tests keep the search small.

* **Open windows.** For a length-14 time interval store the letter
  word and the initial parity of t+h. At the first rank pair take
  all substrings of concatenations of DU and JJ, with the parity
  given by the alignment. Pass to the next pair by Section 1 using
  c=h+2-k, so z=c-a. The new parity is the old parity XOR the
  parity of c, and flips precisely on a J of the new word.
  Try both incoming split flags when allowed. Absolute minima and
  temporal closure are unnecessary. If the first J of the source
  is at j, the initial c is at most 2j+1 because that J requires
  c=a and c changes by at most two per step. Without J, all larger
  c than 2 times the window length plus four are equivalent to one
  of the last two trials, since the gap tests stay on the large
  branch and only parity matters. Keep all words reached from the
  starts that also reach a word without J. Every window of a
  successful trajectory must survive. Partial prefixes are tested
  against prefixes of those words, and wraparound windows are checked
  on closure.
* **Backward test.** Before walking forward, tabulate possible
  completions of (k,a) at every time, ignoring the contact and
  window tests. Initialize at the desired final (k,a). A bit set
  embodies a set of possible k. For a candidate height k, U is
  permitted if t+k is odd and the next table permits (k+1,0).
  The other branch requires k>=2 and either (k,0) next or t+k odd
  and (k-1,1) next. The following table lists k by branch,
  with h the current source height. At a=1 always require t+k odd.

| L | a | U branch | Other branch |
| --- | ---: | --- | --- |
| U | 0 | h+2 | <=h+1 |
| U | 1 | <=h | none |
| D | 0 | h | <=h-1 or h+1 |
| D | 1 | <=h-2 | h |
| J | 0 | none | h+2 |
| J | 1 | none | h+1 |

These are direct substitutions in Section 1. The source maximum
is at most 1+p/2, so the relevant heights fit in the 64-bit masks
through p=64. No temporal word comparison relies on a hash alone.

## 4. Threshold and growth

All successful graphs through p=62 are acyclic. The largest widths
at p=34 and 56 are 38 and 56 respectively. At p=64 the search has
17376487 vertices before backward marking, including the empty
starting vertex. There are 434 successful vertices and two cyclic
components with (vertices, internal edges) equal to (12,12) and
(46,49).

In the branching component two vertices have identical outgoing
rows. Starting at either there are three distinct paths returning
to this two-vertex set, of lengths 16,22,22 with no intervening
visit. These choices repeat freely. There is a 23-edge entrance
and exits of lengths one and two. Thus one can realize

    n = 48 or 50, plus 32a + 44b,   a,b>=0,

with at least 2^b choices. For all sufficiently large even widths
choose the appropriate residue modulo four, then choose a in 0..10
to make the balance divisible by 44. This proves exponential growth.
All proper divisors have bounded widths, giving eventual primitivity.

## Reproduction

    g++ -O3 -std=c++17 native_arch.cpp -o /tmp/native-arch
    /tmp/native-arch $(seq 2 2 64) > /tmp/native-arch.txt
    cmp results/native-arch.txt /tmp/native-arch.txt
    python -m unittest test_native_arch

The first line per duration gives p, vertex count before backward
marking, internal edges plus distinct initial representatives, and
the number of saved words including the start. The tests regenerate
the smaller graphs, check counts against direct Catalan sweeps through
width ten, and check a complete physical witness for **every** saved
edge at every duration.
