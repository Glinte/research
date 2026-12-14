# Colored unmatched zeros on a Fredkin window

In the [pattern criterion](carry-return-patterns.md), a clock records
one particular bit pattern at one position. It can also specify a
stack of colors describing the whole unseen suffix, still with at
most 18 terms per check for binary colors. No histories of the stack
by itself are needed.

## A suffix invariant

View the Dyck tape as balanced parentheses, with one opening and zero
closing. In any suffix match the parentheses internally. All ones
are matched. List the unmatched zeros from right to left, using their
zero ranks from the right, with rank zero for the final zero. Choose
a finite palette and a rule \(c(z,S)\) for coloring an unmatched zero
of rank \(z\) when the list of colors already given out is \(S\).
One color suffices if only the stack length is of interest.

The stack is invariant under every Fredkin gate internal to the suffix.
In either 110 or 101 the one zero matches locally, and the same net
one extra opener passes to the right. All other zeros retain both
their unmatched status and their rank. For a suffix of length \(m\)
with stack \(S\), prepend one bit as follows.

* A zero has rank \(z=(m+|S|)/2\). Append \(c(z,S)\) to the stack.
* A one consumes the leftmost unmatched zero. Pop the stack.

These operations have respectively at most one and \(q\) preimages
on stacks for a palette of size \(q\). In the second case the stack
cannot be empty when the extended word is again a Dyck suffix. For a
constant rule the stack length is the height at the cut. For a rule
depending only on rank one can mark an arbitrary set of zero slots.
A rule depending on both arguments can use the current stack length
to select depths of interest.

## Checking clocks without joining their words

In a tape of length \(L=2n\), choose \(3\le b\le L\). Keep a binary
history per observed key \((j,u,S)\), where \(u\) is the length-\(b\)
window before gate \(j\) and \(S\) is the stack of the suffix beyond it.
Earlier gates leave that suffix untouched. The
[counter](carry_return_colors.py) takes polynomial work in \(n\), the
number of keys on one lap and the largest factor ratio over the separate
binary histories, for fixed \(q\) and polynomial-cost color evaluation.

The tests are the two [pattern comparisons](carry-return-patterns.md#checking-the-first-error)
with a stack attached to every overlap. A test compares sums over the
keys having a given projection.

* Across the seam between windows \(j,j+1\), apply the single leading
  gate to the first window and drop its first bit, retaining its stack.
  For the second window drop the last bit, first prepending it to the
  suffix stack. Each side gives the intervening \(b-1\) bits and the
  stack just beyond them. At most two keys on the first side and
  \(1+q\) keys on the second side project to a given result.
* Across ticks compare the length-\((b-2)\) interval starting at each
  \(0\le i\le L-b+2\). Take the input from the next window at
  \(\max(0,i-2)\), and the output from the current window at
  \(\min(i,L-b)\) after its internal sweep. On either side prepend
  to the stack any window bits lying strictly beyond the interval.
  The input tail is untouched. After the internal sweep any gates
  still to come start at or beyond the right end of this interval.
  They preserve the entire projected suffix stack. With \(a\) hidden
  trailing bits and \(2-a\) hidden leading bits there are at most
  \(2^{2-a}(1+q)^a\) preimages, by the push and pop bounds and the
  invertibility of the internal sweep. Thus a test uses at most
  \(2(1+q)^2\) streams.

Given the previous frame, the temporal projections force one active
key per window and the usual horizontal induction fixes all the bits.
The last window has empty stack. A right-to-left induction in the
horizontal tests now fixes every stack, even for a noninjective color
rule. A literal first frame and these tests certify a proposed block
through its first error. The [sum test](carry-return-linear.md) and
the same [online discovery and return test](carry-return-patterns.md#discovery-and-termination)
prove the cost statement. The [tests](test_carry_return_colors.py)
compute stacks independently by scanning suffixes from the left,
covering every Catalan row through width six.

For example, the following choice marks zero ranks 3 and 5.

~~~python
from carry_return_colors import Colors

print(Colors().packed(8, b=3, color=lambda z, stack: int(z in {3, 5})))
~~~

## A subexponential supply of labels

For a fixed coloring of the \(n\) zero ranks having at most \(r\)
constant runs, all stack labels are subsequences of that coloring.
Including the empty stack, there are at most
\[
             1+\sum_{s=1}^r {n\choose s} q(q-1)^{s-1}
\]
possible words of length at most \(n\) with at most \(r\) runs.
Indeed choose the successive positive endpoint lengths of the runs.
For \(r=o(n)\) this is \(\exp(o(n))\) for any fixed \(q\). The same
holds if a rule may color only \(o(n)\) fixed depths nontrivially,
since the length and the colors at those depths determine the stack.
With \(b=o(n)\) there are therefore subexponentially many keys. In
the fixed rank-color model one may dovetail by increasing run count
and try every width \(b\). Existence of a favorable sublinear run
count and window length with all separate factor ratios subexponential
would suffice. That last bound is open.

## A parity restriction and an empty-stack obstruction

At even width, assign each zero the parity of its zero rank. For every
suffix of the packed orbit the stack then alternates \(0,1,0,1,\ldots\)
except possibly at the top. In fact every unmatched zero except possibly
the leftmost belongs to an empty site. Otherwise its immediately
preceding one inside the suffix would match it. In either
[even sector](paired-erasure-clocks.md) the total mass through an empty
site is even, by the good pair rule. At site \(i\) the height just
after that zero is the prefix mass minus \(i+1\), hence congruent to
its zero rank \(n-1-i\) modulo two. For an unmatched zero this
height equals the number of unmatched zeros strictly to the right,
which is its zero-based index in the stack. This proves the restriction.

The [literal measurement tool](carry_return_pattern_measure.cpp)
accepts a repeating binary palette from the rightmost zero. It reads
the windows in decreasing \(j\), using a shared trie for all stacks.
The first bit is the next tape's bit at \(j\). The second follows by
conservation of the number of ones through \(j+1\) before gate \(j\).
The remaining bits are unchanged. Output fields are \(n,b,p\), the
number of observed keys, the winning factor count and length, site,
pattern, stack from bottom to top (a dash for empty) and number of hits.
The [tool tests](test_carry_return_pattern_measure.py) use literal
sets of factors.

~~~sh
g++ -std=c++17 -O3 carry_return_pattern_measure.cpp -o /tmp/patterns
/tmp/patterns --colors 31 3 0
/tmp/patterns --colors 31 3 01
~~~

For \(b=3\) the strongest one-color word is at site 31 with pattern
011 and stack length two in all four cases.

| \(n\) | one-color keys | one-color ratio | parity keys | parity ratio | parity winner \((j,u,S)\) |
|---:|---:|---:|---:|---:|:---:|
| 31 | 2492 | 37231/52 | 17907 | 38846/57 | 31, 010, empty |
| 35 | 3206 | 66227/56 | 33509 | 66109/58 | 31, 010, empty |
| 50 | 5769 | 184050/114 | 6385 | 183192/113 | 30, 001, 0 |
| 69 | 11072 | 314124/102 | 16307 | 315300/102 | 30, 001, 1 |

A key with empty stack has the **same binary history under every
color rule**. In particular at widths 31 and 35 the displayed parity
ratios are optimal among all such rules at \(b=3\), even allowing
arbitrarily many colors. This is a finite obstruction to further
improvement at that window length.

## Varying the width by site

The same counter accepts widths \(b_0,\ldots,b_J\) with all \(b_j\ge3\),
\(|b_{j+1}-b_j|\le1\) and \(J+b_J=L\). Write \(e_j=j+b_j\).
These endpoints never decrease. Keep the same keys at each site using
its assigned width. The work bound still holds with \(S\) summed over
the chosen windows.

Across sites \(j,j+1\) compare the \(b_j-1\) bits after dropping
the leading bit of the moved first window. The second window can be
up to two bits longer than this overlap. Prepend those bits to its
unseen suffix stack before comparing.

Across ticks, for \(0\le i\le J+2\), use \(a=\max(0,i-2)\) for
the incoming window and \(c=\min(i,J)\) for the outgoing window.
The common interval is
\[
             [i,\min(e_a,e_c-2[c<J])).
\]
It has positive length. The input before \(i\) uses at most two
hidden bits, and \(e_c\ge e_a\) leaves at most two after the
interval. The output hides at most four bits in total, since
\(b_c-b_a\le c-a\le2\). Thus each side of a projection test has at
most \((1+q)^4\) preimages, regardless of the widths.

Each incoming window participates and therefore gets exactly one
active key from the temporal comparisons. Every fresh tape bit at
position \(i\le J+2\) is forced at window \(a\). Positions beyond
that are forced at the final window by the comparison starting at
\(J+2\). For any such bit all earlier windows containing it in their
untouched part are consecutive by monotonicity of the endpoints.
The horizontal checks propagate its value to the left along these
windows. A gate starting before \(i-2\) never changes this bit.
The first two bits of the first window were forced separately.
Proceeding to the right now determines every window as in the
uniform proof, and reading back to the left determines all stacks.
