# A necessary extra discharge after the delay-thirteen stop

The [physical branching construction](rank-section-carry.md)
has a positive right neighbor across every gap at site 30.
There is a limit to continuing it in this way. In particular
a periodic suffix cannot close the branching loop by a series
of sole discharges and stops in gap state zero.

Work in the native alternating sectors. Use a word of the
all-six section A and the four-section loop B with flags 1000.
Assume the section behavior through the stop at 28 from the
construction. Leave sites 30 and beyond free. In particular,
the marked gaps give consecutive episodes at 30 with three
initial ticks without a left neighbor. Use only a stretch
with known preceding gaps for the incoming counts.

**Theorem.** Take a B in this word. Number the marked gaps
by their order, and let j be the index of the first one
in that B. Suppose we have the full episodes at 30 from
\[
        j-w\ \text{through}\ j+70,\qquad
           w=\lfloor(n-31)/3\rfloor+2 .
\]
Then during this interval at least one of the following
occurs.

* At site 30 or farther right an episode with three initial
  ticks of left absence discharges **exactly twice**.
* At site 31 an episode with five initial ticks of left
  absence discharges more than once.

Here n is the total mass. Only preceding marked gaps need
space proportional to n. The 70 following marks fit inside
the first two sections of B. The theorem applies also
across a cycle boundary by periodic extension. It does not
rule out a closure using the indicated extra discharges.

## Two new lists of lengths

Renumber \(j-w\) as zero. Let \(B_i,H_i\) be the collision
and incoming counts at site 30 for marked index i, using
the [gap formulas](rank-section-carry.md#what-the-next-layer-sees)
at the corresponding gap index. Let \(e_i\) be the drop
tick. Before episode i there are \(z_i=1+4u_i\) empty
ticks at 30, where \(u_i\) counts the unmarked gaps since
the preceding mark. Indeed each skipped gap has length four,
and no first gap is skipped. Here \(u_i\) is zero or one.

By the [gap-state permutation](rank-gap-return.md#a-transition-determined-by-the-common-key),
state zero passes to zero and requires \(H_i=2\) exactly
when \(B_i=2\). This fails at j where \(H_j=2,B_j=30\).
A sole discharge needs state two on both sides. With three
initial ticks of absence, every multiple outside state zero
discharges exactly twice. Thus if neither conclusion holds,
every episode under consideration at 30 has a sole discharge.

For \(1\le i\le j+70\) put
\[
    m_i=z_i+B_i+2,\qquad M_i=z_i+H_{i-1}+2,\qquad
    U_i=[m_i>5],\quad V_i=[M_i>5].
\]
At site 31 the runs between vacancies \(e_{i-1},e_i\) have
length m and starred length M (entering pile plus initial
wait). The entering pile is \(H_{i-1}+2\), the wait is
\(z_i\), and collisions last \(B_i+2\) ticks. Both lists
have minimum five. At \(j+13\) the wait is five. The
corresponding episode has a sole discharge if neither
conclusion holds. On runs with wait one the initial right
support passes unchanged to the next start. Indeed a
positive initial support gives a sole discharge with
positive transfer, and initial absence resets the pile
to one so the drop sends nothing. Every wait-five run
here has a sole discharge, so initial right support must
be positive throughout. Thus site 31 passes the list on
by sole discharges as well.

## A forbidden shift

The only U marks between j and \(j+70\), inclusive, are
at offsets
\[
                     0,13,25,37,49,61,70 .
\]
No substring of V has this pattern. In detail the V offsets
in each block are the following, with an additional zero
offset exactly when the preceding block is B.

| Block | Length in marks | V offsets |
|---|---:|---|
| A | 73 | 13 |
| B | 277 | \(13,25,37,\ldots,265\) in steps of 12, and \(82,151,220\) |

These are finite evaluations of the two lists. The preceding
block matters only through its last gap, since the twelve
before that are sixes. The [check](rank_section_second_stop.py)
evaluates all four joins. In V a spacing of 13 can occur
only from an added mark at zero to the mark at 13. After
that comes a spacing of 73 or at least five spacings of
12, if the word continues that far. The displayed U pattern
has just four spacings of 12 followed by nine.

## Iterating the physical test

Keep a site r with vacancies \(E_i=e_i-(r-31)\) and runs
of lengths \(m_i\), starred lengths \(M_{i-\delta}\), for
\(\delta+1\le i\le j+70\). Initially \(r=31,\delta=0\).
After the first move all these runs have wait one.
At each stage their initial right support is common, by
the preceding argument. Keep the mass bound
\[
                      P_r(E_i)\ge31+3\delta,                  \tag{1}
\]
where P counts mass strictly to the left. Initially use
the Catalan inequalities.

**Positive right support.** The
[one-site move](rank-section-current.md#the-two-exact-costs)
increases r and \(\delta\) each by one, omitting the first
run. The prefix at the new vacancy gains
\(M_{i-\delta}-1\ge4\), using the old delay. This proves (1)
for the new list.

**Absent right support.** The wait is now one. Site r
sends \(M_{i-\delta}-2\) to \(r+1\) on the first tick
and drops from one. The ordinary run at \(r+1\) has length
\(m_i-2\). Its final transfer is \(M_{i-\delta}-3\).
Thus from index \(\delta+2\) onward site \(r+2\) has
episodes with
\[
         a=3,\qquad b=m_i-3,\qquad h=M_{i-\delta-1}-3 .
\]
There is no skipped episode since all counts are at least
two. Its vacancies are the isolated ticks \(E_i-2\).

If its gap state is zero anywhere, the permutation again
forces it throughout, giving \(U_i=V_{i-\delta-1}\).
By (1) we have \(\delta\le w-2\), so this compares every
letter of the forbidden U pattern with available V letters.
Therefore the state is positive. Without the first
conclusion of the theorem, every episode here has a sole
discharge.

Move to \(r+3\) and raise \(\delta\) by two. Starting at
index \(\delta+3\) in the old numbering, the new runs have
the claimed lengths and wait one. To verify the mass
bound, crossing a drop to the right one tick earlier adds
the dropping pile minus one to the prefix. Across these
three drops the total gain is
\[
          0+(M_{i-\delta}-3)+(M_{i-\delta-1}-1)\ge6 .
\]
All the moves stay inside the original temporal interval,
since a new run uses at most the preceding run and the
current one. Positive transfers require actual sites to
the right, even if a proposed move reaches the exterior.

Both alternatives strictly raise the delay. Bound (1)
prevents the list from ever becoming too short and rules
out indefinite continuation. This proves the theorem.

Run [rank_section_second_stop.py](rank_section_second_stop.py)
for the marker tables and both exact mass increments on the
all-six construction.
