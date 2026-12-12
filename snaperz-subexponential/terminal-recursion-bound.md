# A uniform bound for the weighted recursion and its last several digits

Let \(M\) be the dimension of an [arithmetic
family](terminal-recursion-family.md) with arbitrary \(d,q\ge0\).
The [partial-interval solver](terminal-recursion-intervals.md)
with full memoization and overflow enabled costs
\[
           \exp(O(M))\,\operatorname{poly}(\log(2+d+q))
\]
bit operations, **including** the matching recursion and all
suffix preprocessing. In particular no factor polynomial in
\(d\) or \(q\) is hidden in the number of labels visited.

An example with small ordinary table limits is

    from arithmetic_return_family import Family
    from terminal_recursion_intervals import Arcs, IntervalReservoir
    ordinary = Arcs(3, 3, overflow=True)
    family = Family(2**1000+9, 3**1000+17)
    print(IntervalReservoir(family, ordinary).packed(9))

The bound also follows with the cycle limit at least \(M\)
directly, without overflow. For comparison the [direct family
table](return_family_table.py) can likewise handle binary
exponents. The point here is control of the **sparse recursive
queries**, including a version local to the last few digits.

## A cut version

Let \(D\) be the maximum label length including the final head
digit in a packed count. This is \(M-1\) for a weighted count
and \(n-2\) at ordinary width \(n\). Fix \(0\le k\le D\),
\(h=D-k+1\ge3\). Take the cycle limit \(h\) and local
translation limit at most \(h\), with overflow disabled.
Use \(P_k\) for the number of distinct queried names truncated
to their **first** \(k\) digits. Include shorter names unchanged
and count the top-level heads too. Retain the names of all head,
leaf, inverse, matching and slot queries in the main recursion.
Ordinary suffix subproblems of mass at most \(h\) can be left
out of \(P_k\).

The number of main query keys is at most
\[
              \operatorname{poly}(D+1)\, P_k \exp(O(h)).
\]
The same bound with a polynomial bit factor holds for the work.
If a base oracle is provided for all operations through depth \(k\),
the bound applies to the work above it with those calls charged
at unit cost. With \(k=0\) the proof allows larger limits and
overflow, giving the first theorem. These bounds leave open how
many projected names \(P_k\) are necessary at a cut
\(k=D-o(D)\) for the ordinary packed problem.

## Where the queries occur

For the ordinary packed count with \(h=7\), the last column counts
all distinct projected names. The preceding two columns count
subsets of that column. The outer jumps are the calls made directly
by the packed loop. Names reaching the cut have at least \(k\)
digits before truncation and include the outer jumps.

| Width | Cut \(k\) | Period | Outer jumps after projection | Names reaching the cut | \(P_k\) |
|---:|---:|---:|---:|---:|---:|
| 28 | 20 | 7520 | 816 | 3405 | 8660 |
| 32 | 24 | 6590 | 701 | 2341 | 20434 |
| 34 | 26 | 8920 | 551 | 4258 | 50861 |
| 35 | 27 | 201661 | 7930 | 90179 | 795249 |
| 40 | 32 | 21606 | 1384 | 24249 | 825357 |

At width 40, exactly 801108 names are shorter than the cut.
Even merging all the longer names into a single entry would leave
these queries in the existing computation. A bound on the outer
jumps alone would therefore need a separate argument controlling
the recursion they trigger. These measurements give no asymptotic
lower bound.

To reproduce a row, give ordinary suffix calls their own solver
so they never enter the main query count. Record each input
before the cache lookup and count identical names only once
across different operations.

    from terminal_recursion_intervals import Arcs

    def measure(n, h=7):
        k = n-1-h
        assert k >= 0
        main = Arcs(h, h)
        main.ordinary = Arcs(h, h)
        names, jumps = set(), set()

        def trace(method, operation):
            def call(i, *args):
                if operation in ("advance", "retreat", "jump"):
                    i_key = i + (args[0],)
                else:
                    i_key = i
                names.add(i_key[:k])
                if operation == "jump":
                    jumps.add(i_key[:k])
                return method(i, *args)
            return call

        for op in ("run", "height", "stays", "locate", "slot", "successor",
                   "previous", "match", "unmatch", "advance", "retreat", "jump"):
            setattr(main, op, trace(getattr(main, op), op))
        p, _ = main.count(n)
        return n, k, p, len(jumps), sum(len(x) == k for x in names), len(names)

    print(measure(40))

## Deep digits

Put \(C=4^h\). All ordinary suffix periods, raw clocks,
excursion durations and child numbers at mass at most \(h\)
are bounded by \(C\). Indeed the stopped basin lies in the
Catalan set, its stopped tree has no repeated vertex on a
path to the root, and the ordinary sweep permutes its vertices.

The distance of a digit \(a\) after prefix \(p\) from its nearer
end is \(\min(a,g_p+1-a)\). Write \(\Delta(x)\) for the maximum
of these distances **after** the first \(k\) digits of a label
\(x\), using zero for an empty range. Call a digit in this range
deep if its distance exceeds \(4C\).

At a deep digit all remaining digits are an ordinary suffix by
the [uniform margin](terminal-recursion-translation.md#a-finite-margin).
In particular there is at most one deep digit. No earlier
translation cut tried by the algorithm can be valid, since it
would have to contain that digit in an ordinary suffix of mass
at most \(h\).

Each of the elementary bijections
\[
   f,\quad m,\quad G,\quad\text{slot location}
\]
and its inverse increases \(\Delta\) by at most \(4C\).
Here \(f\) is ordinary leaf succession, \(m\) temporal matching
and \(G\) head succession. In fact at a deep digit the
[local formulas](terminal-recursion-local.md) give the same cut
on either side, changing its anchor by at most \(3C\). A leaf
or head duration is bounded by the ordinary suffix period.
A matching query uses at most two such periods for the stopped
and ordinary parts together. The clock correction costs at most
\(C\). All endpoint margins fit in both directions. The slot
rule just increments or decrements a digit by one and replaces
later digits by last children. This argument applies starting
from the output as well, so it covers the case when only the
output has a deep digit.

## Why a search cannot drift into the middle

At any successful interval jump, earlier digits are fixed and
later digits are ordinary. If no peak barrier clips the move,
the destination lies within \(2C\) of an end at the changed
digit. Indeed one more full period from the same head would
otherwise still fit the two margins. If a peak barrier clips
the move, the duration is at most a period, so the change is
at most \(2C\) by the clock correction. Thus every jump has
\(\Delta_{\rm out}\le\Delta_{\rm in}+2C\).

At a deep digit the jump is always tried first. It meets the
ordinary threshold even with overflow, since its containing
stay exceeds the Catalan number at this suffix mass. The full
suffix orbit fits in either direction. Consequently the jump
in a peak search has only the following outcomes.

* It ends with \(\Delta\le2C\).
* It reaches the desired peak, in the forward search. In
  reverse, one more retreat reaches that peak. This includes
  a zero-length reverse jump if the preceding head already
  suffices. No other cut can jump over that head.

For the packed top-level walk only the first outcome applies.
It starts with last children throughout, so \(\Delta=0\).
From \(\Delta\le4C\), one elementary succession gives
\(\Delta\le8C\). A five-tick shortcut also ends near the end
of its changed digit. Thus all top-level names have
\(\Delta\le8C\).

Inside a single forward or backward matching search, before
the first jump the incoming name undergoes at most a slot
change, a truncation and an elementary head step. Each later
iteration from a non-deep digit has at most a \(2C\) jump
increase and a \(4C\) head increase. At any deep digit the
search either ends within one jump and one head step or restarts
near the end. In particular every name in this search has
\(\Delta\) at most its incoming value plus \(20C\).
The output step appends a first or last child, or one within
two of an end, and can use one further slot conversion.

Between searches only constantly many elementary operations
occur at the same length. More explicitly, in the
[head recursion](terminal_recursion_heads.py) the head maps
call the entry or exit rule, which calls matching or leaf
succession and slot operations. Matching can call leaf
succession at that length. The leaf maps and slot operations
recurse only at shorter lengths. Height, run and stay queries
also descend to shorter names. Weights and peak tests use
these same operations. A local translation trial makes smaller
ordinary suffix queries and can ask for a stay at a shorter
prefix. Thus on any chain of nested requests there are at most
a constant times \(h\) increases of this kind before reaching
the cut. With an absolute constant \(c\), every encountered
digit after the cut has distance at most
\[
                           B=c(h+1)C .
\]

## Counting the remaining labels

Bounding each digit independently by \(2B+2\) would give a
quadratic exponent. Instead fix the prefix of length \(k\)
and parse the remaining digits greedily into blocks. At a first
digit \(a\le16\) use a single digit. Otherwise take a block of
length
\[
                    \ell=\lfloor\log_4(a-1)\rfloor-1,
\]
truncated to the remaining length. Its next \(\ell-1\) digits
must form an ordinary suffix of mass \(\ell+1\), by the
uniform margin since \(4^{\ell+1}\le a-1\).
Thus there are at most \(4^{\ell+1}\) choices after that first
digit in the block.

For a nonfinal block of length \(\ell\), its first digit
has at most \(4^{\ell+2}+1\) choices by the length rule.
Only the last block can have a first digit with as many as
\(2B+2\) choices, using the distance bound and the already fixed
prefix. Multiplying along a composition of at most \(h\)
digits, and summing over compositions, gives \(\exp(O(h))\)
labels. Each has only polynomially many operation and slot
keys.

All smaller ordinary queries and cycle entries together take
at most \(\exp(O(h))\) valid keys. Invalid suffix names cost
only polynomially many prefix tests per attempted trial in
addition to valid queries. The [disjoint
searches](terminal-recursion-sparse.md#resources) still apply.
For a fixed height the interiors of distinct matched excursions
are disjoint. Each visited interior list requires a queried
head advance or retreat, or is an endpoint of a jump charged
to such an iteration. A top-level head is visited at most
once. Each ordinary cycle is built once. Divisions, sorted
list searches and all remaining work per charged operation
take polynomially many bit operations.

Finally the reservoir register has at most \(O(d+q+M+1)\)
values. There are \(\binom{2M}{M}\) mass distributions over
the reservoir and its \(M\) sites. Expanding the special root
wait into actual ticks therefore bounds all relevant integer
lengths by \(O(M+\log(2+d+q))\) bits. Full memoization with
ordered maps suffices for deterministic bit bounds.
