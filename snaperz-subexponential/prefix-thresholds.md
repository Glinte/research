# Projected components from terminal returns

Keep the first \(m\ge2\) visible cells of a packed sweep at
width \(m+d\), with \(d\ge2\). At every step one may choose a new
hidden suffix, subject only to the full Catalan constraints. This
is the [prefix graph](canonical-period-bounds.md). Its root component
gives an upper bound on the actual lap. It can contain extra cycles.

[Last-digit intervals](prefix-stacks.md) count this component
without expanding each label. A [lower bound](prefix-descent.md)
shows how large it can be. To recover the actual lap, keep the
[physical suffix](prefix-lift.md) at the section crossings.

Put \(j=m-2\). Use the [threshold returns](peak-gap-terminal.md)
on the set \(V_s=V_{j,s}\) of words v of length j with surplus
\(\delta(v)=\sum v_i-j\le s\) and every site occupied at some
time on their ordinary orbit. Call such words covered.
Surpluses of covered words are nonnegative by the first
strict deficit test.

**Theorem.** On \(V_s\) define the permutation
\[
             \pi_s=M_s R_{j,s,2},
\]
using the [stopped marker](terminal-recursion.md). Start at the
word \(U_j\) with all-one deletion record. Close under
\(\pi_0,\ldots,\pi_d\), each acting on its domain. Call the
resulting set of labels K.

At visible surplus s the root component consists of disjoint
intervals of **closed** sweeps on m cells, one per
\(v\in K\cap V_s\). Each starts at
\[
            X(v,s)=(v,2+s-\delta(v),0)
\]
and stops just before \(X(\pi_s v,s)\). The number of rows with
zero in the last visible cell on this interval is \(d_{j,s,2}(v)\).
The number with a positive last cell is \(m_s(R_{j,s,2}v)\).
Thus the same K gives all surplus counts and the completion
bound. For zero hidden cells use only \(\pi_0\) to count the
actual packed lap. The closure assertion skips d equal to one.

## Proof

Use the [vertical edge description](prefix-vertical.md). It
allows closed m-cell sweeps at each surplus and changing a
positive last cell to any positive size keeping the surplus in
range. Each edge of the original projection lies on a cycle
by taking the full orbit of its witness. Connectivity is hence
sufficient to describe forward reachability.

The root component is covered. This holds at the balanced
all-one prefix, which is on the physical orbit. Closed sweeps
preserve coverage. Changing a positive last cell preserves
coverage as well, since the first positive inverse time of an
earlier cell depends only on the prefix through that cell.
Indeed while the cell is zero its own outgoing inverse gate is
inert. In particular every prefix of a covered row is covered.

At fixed surplus s, start at \(X(v,s)\). The last cell remains
zero until the sweep of the first \(m-1\) cells first ends with
at least two units. Exactly one unit then passes to the last
cell. This is the threshold-two return in the theorem. With
\(w=R_{j,s,2}v\) the resulting row is
\((w,1+s-\delta(w),1)\). From there follow the first \(m-1\)
cells up to and including the next pull at the last gate. They
follow the [marker steps](peak-gap-code.md) up to the drop.
The last cell stays positive on all inputs and the drop gives
\(X(M_s w,s)\). These are consecutive visits to the section.
A row ending with a pile at least two followed by zero is
exactly an output of a pull at the last gate, by its inverse.

Every covered cycle meets this section. Take a phase with
positive last cell. The marker on the preceding covered prefix
eventually empties, hence takes a first drop. This gives the
section and proves the partition at fixed s, including the case
\(j=0\). At \(s=0\) this recovers precisely the
[packed return rule](peak-gap-terminal.md#2-terminal-runs-at-width-n)
when starting at \(U_j\).

Now change a positive last cell. The preceding marker trajectory
does not depend on its size, so the **next** section labels v
agree, at the two different surpluses. Conversely for every
label v and every allowed s the phase one step before its
section is
\[
              (I(v\Vert1),1+s-\delta(v)).
\]
All such phases at v are vertically connected. These are
exactly the identifications used in the closure. Each
\(\pi_s\) is a permutation on a finite set, so forward steps
alone suffice.

## Computation

The [implementation](prefix_thresholds.py) stores labels and
uses the two literal clocks, with a replaceable function for
an accelerated arc. For literal arcs it needs exactly one
m-cell interval's worth of sweeps for each interval counted,
implemented on \(m-1\) cells. The number of labels in storage can
be much smaller than the number of visible rows. For example
with 17 visible cells and two hidden cells there is one label
and 1404 visible rows.

For a total of \(a_s\) visible rows at surplus s the bound on
the actual period is
\[
         \sum_{s=0}^d a_s\frac{s+1}{d+1}\binom{2d-s}{d}.
\]
This counts all ballot completions. A small bound needs both a
small visible component and few completions. No subexponential
estimate for the packed period follows yet.

## Two hidden cells do not suffice to see every connection

At 16 visible cells, two hidden cells give **35171** balanced
prefixes in the root component. Three hidden cells give
**35434**. The increase consists of two entire closed width-16
cycles. In each row below append 20 to the displayed label for
a representative phase.

| Label v | Period | Terminal visits |
|---|---:|---:|
| 2 0 4 0 0 1 1 0 2 0 2 0 2 0 | 100 | 2 |
| 2 1 1 0 2 1 1 0 2 0 1 1 1 1 | 163 | 65 |

Both cycles are erodible. The extra states demonstrate a change
in the projected component, without asserting that any given
new prefix occurs on the physical width-19 lap.

    from prefix_thresholds import component, new_laps
    for d in (2, 3):
        data = component(16, d)
        print(d, data.rows, len(data.labels))
    print(new_laps(16, 2, 3))

The [tests](test_prefix_thresholds.py) reconstruct the full
visible rows interval by interval and compare with unrelated
choices of the actual hidden suffix at each step through total
width 12. They also recompute the two additional cycles.
