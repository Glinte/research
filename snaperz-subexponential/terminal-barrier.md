# A silent site protects a whole word of atoms

There is a stronger shortening rule for [passages](terminal-passage.md).
Keep a bit for each physical site, recording whether it was ever
occupied on the outputs. A cut at a site with a zero bit can replace
a suffix even when it lies **inside** one Catalan factor of the
right word. Every directed [atom](terminal-atoms.md) on the passage
stays the same. The rule also eliminates all long powers when
shortening a completed passage.

[Implementation](terminal_barrier.py) · [Tests](test_terminal_barrier.py)

## Cut the physical row

Number sites from one. At a forward mark of width n and lower bit ℓ
the row with nonempty code c is

    z || (a+2,0) || V || 0 || 1^ℓ,       V=K(c[1:]).

Choose |z|+2 ≤ q ≤ n−ℓ−1. Let R be the part of V after q.
It is parked, meaning every suffix has mass at most its length.
Put h=|R|−mass(R). The cut is allowed when site q is zero on
**all outputs** in the passage. It may be positive on the input.

Then R can be replaced by any parked word of deficit h, in
particular h zeros. On every tick the new word advances by A in
isolation. The rows never change copy, and every mark is at the
same time as before. Their z words and code heads are unchanged.
The endpoint rule thus uses only powers on the Catalan factors
of the inserted word. To express a changed V in code coordinates
replace c[1:] by U(V).

Indeed the gate after q preserves positivity of its left input.
At zero it does nothing, so the prefix evolves on its own.
The last cell of a parked word after an isolated sweep is at most
one. Hence the trailing zero stays zero even if it is confronted
with a singleton from the left. It protects the optional lower
bit. In particular this argument also holds for empty R.

Clip off the lower bit if present. No balanced suffix lies wholly
after q because of the final zero and the parked inequality. The
last balanced prefix before the end therefore has length at most
q−1. Equality would put the positive head of the final prime at
site q, which is impossible on every output and excluded on the
input by construction. The balance tests up to q depend only on
the unchanged prefix. Consequently the last prime begins at the
same site and its first two cells are retained. The
[mark test](terminal-section.md#mark-recognition) uses precisely
this prefix, these two cells and the trailing bits. It agrees
throughout, as claimed.

The test is sharp for independence on every tick under arbitrary
replacement. At the first positive isolated output at q the
gate sends one to the right if its left input exceeds one.
Otherwise it absorbs a positive right head whenever one is
present. In the latter case choose the inserted word by reversing
the previous sweeps from a singleton with h trailing zeros.
Either case violates independence.

## Read the atom from a maximum

For an internal turn of the second matching let (P,i,j,Y) be
the [failure coordinates](terminal-turns.md#why-these-are-complete-coordinates),
let s be the successful part of the failed run, and let k be
the number of appended singletons. Follow the forward interval
starting at this mark. At each row take the length of the last
proper balanced prefix after clipping off the lower bit.

At the **first** maximum of this length we have

    elapsed time                  k+i
    balanced prefix               P
    first pile of the last prime  1+j+s.

To see this, traverse the interval backwards. It starts at the
mark of FNv, whose reflected read has coordinates
(E A^s P,j,i,ρ Y). Releases increase the balanced prefix and waits
leave its length unchanged. Immediately before the first
attachment the prefix is E A^s(E A^s P)=P. The enclosed word
starts at j+s by the [failed-zero formula](terminal-turns.md#what-the-failed-zero-does).
The rest of the backwards traversal consists of k attachments
and i further ticks, one zero per reverse erasure sweep, all
without another release. Hence this is the last maximum backwards.

This gives the atom. Read k=|P|−|z| and i from the first two
entries of the display. Recover c[:k] by reverse erasure of P
up to excess i. The next entry c[k] is the displayed pile minus
one. All of Y can be discarded except its deficit, determined
by c[:k+1]. The left removal depends only on z and the deadline,
which uses the duration and the *next* mark's prefix length
and code head.

Every interval with an allowed right cut is internal. An external
step either changes copy or visits a terminal one while on top.
The preceding reconstruction therefore applies to every interval
of the passage. All data it uses are retained at the cut. In
particular the atom word is unchanged. The left rule also preserves
it, by the individual left extensions. Locations of the atoms shift
uniformly by the removed left length.

## Shortening and counting

The left call takes the largest allowed balanced prefix length p
whose site was silent throughout the passage and whose isolated
endpoint stays silent for f(end)−p more ticks. Indeed absence of
a hit in the first T ticks guarantees that this prefix evolved
independently. The endpoint is already available in the final row.
Thus only the last O(n) tests cost additional ticks.

On the right use the earliest allowed cut of positive removable
mass respecting the cap. Earlier cuts remove at least as much
mass. Any ties differ only by zeros, giving the same shortened
word. Removing the left prefix leaves the right test unchanged,
and vice versa. For a common width cap use the original width to
set the two limits independently, as in the
[table counter](terminal-table.md).

Every cut from the [record rule](terminal-passage.md#the-suffix)
is available here, with identical shortened row. Its last retained
separator is silent on all outputs and the following word in
physical coordinates is I^(j−1) K R in that note's notation.
The converse fails. At width six the row

    (3,0,2,0,1,0)

gives a three-tick interval of depth zero. Site four remains
empty, allowing the singleton to be removed and leaving the
five-site row (3,0,2,0,0). One may replace the singleton by an
arbitrary Catalan word.

Use the same definition of J(b,H,n) and the same algorithm as
in the [table bound](terminal-table.md#an-intrinsic-count), with
this replacement for the right rule. Each stored entry has
one more n-bit mask. Time concatenation uses bitwise union.
Lifting combines masks of the retained and newly inserted
parts at their actual positions. For a periodic literal power,
one complete period already includes all occupied sites. On
the original width, any nontrivial right lift leaves positive
mass beyond the head at every mark, so cannot hide a packed
return. The proof for failed attempts and the complexity bound
carry over unchanged.

The modified J is at most (n+1) times the earlier one. Given a
shortened record entry and the mass already removed at the right,
run it in isolation to the specified first mark. This reconstructs
the mask of its retained sites. Test the additional cuts to the
left of the record cut with the remaining right budget. All such
sites have their original masks and each omitted mass is added
to the mass already removed. Thus this recovers the new shortened
start uniquely. No further left shortening is needed since both
rules use the same left tests. The argument works with every
fixed range, length and family of disjoint windows.

## Checks

Run `python3 -m unittest test_terminal_barrier test_terminal_table`.
The maximum test covers all internal turns through width ten.
Runs up to four turns through width nine are compared before
and after shortening, including each atom. The power masks
are checked by replay on every Catalan input through width seven.

For comparison with the [record rule](terminal-table.md#checks-and-scale)
use the same margins b and defaults leaf=1, direct=0.

    from terminal_barrier import BarrierTable
    table = BarrierTable(margin=8)
    print(table.packed(69))
    print(len(table.cache), table.work)

| n | b | period | visits | entries | turns | sweeps |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 7,520 | 78 | 860 | 103 | 7,345 |
| 31 | 5 | 115,318 | 45,826 | 32,111 | 5,656 | 114,001 |
| 35 | 5 | 201,661 | 56,320 | 77,688 | 21,022 | 212,458 |
| 50 | 6 | 439,822 | 71,672 | 91,665 | 15,582 | 661,563 |
| 69 | 8 | 1,125,011 | 791,548 | 166,947 | 35,022 | 1,750,114 |

At width 69, stored entries fell from 327,786 to 166,947.
Sweeps in power loops and searches for marks fell from
7,007,992 to 1,750,114. These sweep counts exclude the short
checks during lifting and all work inside a single turn,
including the replay to compute its mask. At this width even
the reported sweeps exceed the period. Short entries contribute
to the table size, so this is not a measurement of J.
