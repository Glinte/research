# A bound on the period from the first component alone and repeated prefixes

Take only the components containing the **first** particle in the
[sliding window count](rank-window.md). There is a way to dispense
with all the other component histories if one controls how often a
shorter prefix recurs at the end of a long gap. The conclusion now
bounds the ordinary period p itself. Both growth questions are open.

Use ordinary output times \(1,\ldots,p\). A gap at cut c is a maximal
interval on which particles c and \(c+1\) are at least two sites
apart. All gaps end before the packed return. A close at t follows a
gap ending at \(t-1\). Let \(F_c\) be the longest gap at c, zero if
none. For the argument use one more index n with a single interval
\([1,p]\) of length \(F_n=p\).

Choose \(2\le d\le n\). Use an integer threshold U at least one.
The only restriction on U is the following local test.

> If c closes at t after at least U free ticks, no cut a with
> \(1\le c-a\le d-2\) is free throughout \([t-U,t]\).

One can always take \(U=\operatorname{Cat}(d-2)\), as proved below.
Large U can help in satisfying the other conditions.

For each \(1\le m\le n\) let \(k_m\) be the smallest power of two
at least
\[
           \max\big(\{U,1\}\cup\{1+F_a:1\le a\le m-d\}\big).
\]
Use the following two parameters, both at least one.

* Let \(C_0(k)\) count the distinct last rows of the first component
  in cyclic windows of k outputs. It always includes particle two.
  Set \(P=\max(1,\max_k C_0(k)/k)\), using only lengths
  \(k_m,2k_m\).
* Take **one** interval I at m, and a cut
  \(\max(1,m-d+1)\le c<m\). At each close \(t\in I\) of c after at
  least \(k_m\) free ticks, record the positions of the first
  \(c+1\) particles at t. Let B be the largest multiplicity of a
  single list for fixed m, I and c, or one if there are no events.
  The preceding free ticks may begin before I.

**Theorem.**
\[
                   p+1\le U(21dP^2 B)^{\lceil n/d\rceil}.          \tag{1}
\]
In particular it suffices to find \(d\to\infty\), \(d=o(n)\),
with \(U=\exp(o(n))\) and \(P,B=\exp(o(d))\). Ordinary direct
counting then takes subexponential bit work from n alone. The
algorithm requires none of the parameters. Conversely if p is
subexponential one can take \(d=o(n)\) growing faster than
\(\log(p+1)\) since both counts are bounded by p.

## A short block at a closing cut

Suppose c closes at t after at least k free outputs and some earlier
cut is free on \([t-k,t]\). Take the greatest such a. Set \(w=c-a\).
The block of particles \(a+1,\ldots,c\) has its first particle fixed
and has seen all internal contacts on these \(k+1\) outputs. Every
row after translation is Catalan by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
This argument uses no condition on the right boundary of the block.

Particle \(c+1\) is fixed at q on the first k outputs. Particle c
is then at most \(q-2\). At t it must reach \(q-1\) since the right
particle stays free if it falls short, and particle c can advance
at most once. Its advance is unblocked. Hence the block evolves
autonomously through the last step too, and its final row is new.
A repetition of an earlier row would force a repetition of the
final row by determinism. Thus
\[
                       k+1\le\operatorname{Cat}(w).
\]
In fact the k prior rows all have empty terminal since the final
normalized position is at most \(w-1\). There are at most
\(\operatorname{Cat}(w)-\operatorname{Cat}(w-1)\) such rows.
This proves the claimed universal choice of U. For \(d=2\) the
test is vacuous.

## Bounding how many long gaps close inside I

Fix m, I, c as above and put \(k=k_m\). At every counted close t
all cuts strictly before c have a contact in \([t-k,t]\). For
\(a\le m-d\) this follows from \(k>F_a\). The others are covered
by the test on U because \(c-a\le d-2\). Including the contact
at c, the entire prefix through \(c+1\) is connected.

Use k windows of length \(2k\) ending at \(t+r\), \(0\le r<k\).
Each first component contains the prefix and determines its history
in this window. For fixed c its first contact in the **last k**
outputs gives t relative to the window. Thus the first component
row recovers both r and the recorded prefix at t. There are at most
\(C_0(2k)/k\le2P\) different recorded prefixes at c. Consequently
the number H of counted closes across all \(c<m\) in I is at most
\(2(d-1)PB\).

At the counted times within I the first m particles have distinct
rows. More generally, inside any one gap at j the first j particles
have distinct rows because they evolve autonomously and the next
contact occurs upon reaching the stationary right particle minus
one. The terminal advance on that contact is unblocked, as above.
For \(j=n\) use the definition of the first return. Repetitions in
B thus measure variation in just the last \(m-c-1\le d-2\) entries
of an m-particle prefix, conditioned on its earlier entries.

## Paying once for a group of d cuts

Partition I at the starts and exclusive ends of all gaps of length
at least k at cuts \(c<m\). Such gaps can occur only for \(c>m-d\).
There are at most \(2H+d\) pieces, since at each cut only the last
start can lack an end in I.

On one piece choose the earliest cut j where such a gap is active,
using \(j=m\) if there is none. For every k-window wholly inside
the piece, all cuts before j have had contact. Otherwise a gap of
length at least k would be active there. The first j particles
therefore form exactly the first component since the cut at j
stays free, or there is no cut when \(j=n\). Their final rows
are distinct over windows in the piece by the preceding argument.
The piece has length at most \(k-1+C_0(k)\), including when it is
shorter than k. Hence
\[
           |I|\le (2H+d)(1+P)k\le 10dP^2 B k .
\]

Put \(G(m)=1+\max_{1\le a\le m} F_a\), with \(G(m)=1\) for
\(m\le0\). Since \(k_m\le2\max(U,G(m-d))\), applying the last
bound at every index up to m gives
\[
              G(m)\le21dP^2 B\max(U,G(m-d)).
\]
Iterating proves (1).

## Measurement

The [scanner](rank_prefix_duration.cpp) takes n, d and an optional
lower limit on U. In one pass compute the longest gaps and the
largest overlap h violating the local test with \(U=h\), taking
zero if none. Use \(U=h+1\) raised to the supplied limit if needed.
In the next pass clear the multiplicity table of each m upon a
contact there. The columns count events, repeats beyond the first
and maximum multiplicity separately at each m. The window scanner
gives \(C_0\) in its prefix column.

    g++ -O3 -std=c++17 rank_prefix_duration.cpp -o /tmp/snaperz-prefix-duration
    /tmp/snaperz-prefix-duration 69 16
    python3 -m unittest rank_prefix_duration_tests

Totals below include all m. A closing tick can be counted at more
than one m. The last column gives one m attaining B.

| n | d | U | Events | Repeats | B | m |
|---:|---:|---:|---:|---:|---:|---:|
| 35 | 8 | 12 | 4330 | 862 | 2 | 16 |
| 35 | 12 | 92 | 1309 | 157 | 28 | 27 |
| 50 | 16 | 170 | 2470 | 113 | 17 | 28 |
| 69 | 8 | 10 | 22394 | 4792 | 2 | 16 |
| 69 | 12 | 52 | 4409 | 78 | 4 | 24 |
| 69 | 16 | 256 | 6094 | 237 | 17 | 28 |
| 69 | 24 | 447 | 1231 | 29 | 3 | 42 |
| 69 | 32 | 2590 | 332 | 16 | 4 | 69 |

At \(n=m=19,d=6\) the two closes of cut 16 at outputs 454 and
921 both follow 435 free outputs. The common list is

    0 1 1 1 1 1 5 5 8 9 9 9 12 13 14 15 15

The remaining positions are \(17,17\) and \(15,15\) respectively.
Even retaining the exact gap duration would allow a repeated key.
The [tests](rank_prefix_duration_tests.py) compare the scanner to
an independent interval enumeration through width 20 and check
the shifted window decoding and distinctness through width 19.
