# The rank interval of a passage of atoms

The [physical barrier rule](terminal-barrier.md) at both ends has
an exact description in terms of **first contacts of ranks**.
It handles an activated region with surplus mass. Every fully
shortened start is covered by a finite contact deadline, and the
[aligned counter](terminal-aligned.md) gives a comparison with
the [rank merge bound](rank-merge.md).

[Code](terminal_rank_transfer.py) · [Tests](test_terminal_rank_transfer.py)

## The interval

Take a nonempty passage from mark v to u lasting T ticks.
Clip off the lower singleton of v when present. Write w for
the remaining width and y for this clipped row after **one**
ordinary sweep A. Put

\[
                s=|z(v)|+1,\qquad d=T+f(u)-1 .
\]

Site and particle numbers start at one. Let \(c_i\) be the
first time, starting at y at time zero, when particles i and
\(i+1\) differ in position by at most one under ordinary sweeps.
Allow infinity. Set

\[
\begin{aligned}
  a &= \max(\{0\}\cup\{i<s:c_i>d-i\}),\\
  b &= \min(\{w\}\cup\{i\ge s:c_i\ge T\}).
\end{aligned}                                                    \tag{1}
\]

**The removed masses are a on the left and \(w-b\) on the right.**
The shifted clipped row of the shortened start consists precisely
of particles \(a+1,\ldots,b\) of y, translated by \(-a\).
In particular this interval includes the first particle of the
central pile, at rank s.

### Proof

Across an initial gap at least two, let j be the empty site
immediately before the right particle. Its first activation
time is exactly the first contact time. Until then the right
particle stays fixed and the left one must reach j. On that
tick the right particle can also move left onto j. Every empty
site of this gap has been visited by then, by unit particle
speed. The same proof works in inverse time, where the right
particle still stays fixed on a first contact after time zero.
An initially empty site's first positive time in either direction
depends only on the prefix through that site. In a forward sweep
its outgoing gate preserves positivity and is idle at zero.
In an inverse sweep it is idle on a zero input.

The initial left word z is balanced. Its outgoing gate is idle
on the first sweep by turn validity, so y has a balanced prefix
of length \(s-1\) and a positive site s. All right positions up
to the final occupied site of y are available for the test below.
Clipping the lower singleton cannot affect the first hits being
tested. For the left, all positions in z agree with its isolated
first hits.

Suppose \(i<s\) fails the rank deadline in (1), with i the
largest such index. The deadline \(d-i\) is nonnegative by
the [left budget](terminal-passage.md#the-prefix). There is
an initial free gap, with the site j above satisfying \(j\le i\)
by the Catalan inequalities. This site stays empty through
\(d-i\). Every site from \(j+1\) through \(s-1\) activates in
that time, since each initial hole lies in a later gap up to
cut \(s-1\). This part runs with a closed left edge. Hence its
mass \(s-1-i\) is at least its length \(s-1-j\). A first
prefix deficit would be a permanently empty cell after a
balanced word. This proves \(j=i\), so this is a physical
left miss. Conversely, if a left site k is missed through
\(d-k\), the gap containing k ends just before a particle
at some \(j+1\) with \(i\ge j\ge k\). Contact at that gap
by \(d-i\) would have visited k. Thus (1) gives exactly the
last physical miss.

For the right, a site after s silent on the T outputs has the
same mass to its right on input and first output, since its
outgoing gate is idle. Such a site with positive mass beyond
it is in a gap of y. Every gap failing the right test has
its site j silent throughout. Every eligible silent site
belongs to such a gap. The mass after it is \(w-i\), so the
earliest failing cut maximizes the removal. The argument
includes the case of empty code, when the final two sites
of y are both singletons. On the first output the retained positions are
unchanged except for translating past the removed prefix,
which proves the stated interval formula.

## Comparing the two sparsity tests

Use \(J_{\rm rank}\) for the total distinct normalized first-cover
endpoints in [rank merge](rank-merge.md). Use \(J_{\rm bar}\)
for \(J(1,H,n)\) in the [aligned theorem](terminal-aligned.md).
Then

\[
            J_{\rm rank}\le
            \operatorname{poly}(n)(1+H)(1+J_{\rm bar}).           \tag{2}
\]

In fact every **complete** passage used by the aligned counter
can also retain a description by time concatenations, free
rank splits and restrictions in time and rank. Each explicit
tick and each concatenation adds at most one row to a sufficient
set in the [merge converse](rank-merge.md#what-would-suffice-to-prove-sparsity).
That argument works unchanged when restricting to a contiguous
range of ranks. A contact query there is the same query inside
the old row, and a factor of a factor is a factor.

To see this description, at a left lift the final site of the
inserted prefix is empty on every output. Thus the gap to the
next particle is free throughout. A right lift also has such a
site, with further free cuts at the separators of the inserted
forest. Any lower singleton in this case stays separate behind
the outer zero. Shortening projects to the retained particles,
adding back the isolated lower singleton if necessary. A
constant singleton trajectory needs only \(O(n)\) time joins
by doubling. Ordinary probes can restrict away their overrun.
Every probe needed in a successful complete lift supplies its
full trajectory up to the common end. Early stopped certificates
are used only to answer other stops or reject trials. They
never substitute for a needed complete trajectory. This gives
polynomially many description nodes per operation in (1) of
the aligned theorem. The bound by a sufficient set proves (2).

There is a related direct comparison with the
[disjoint-start statistic](rank-cover.md) \(M_1\). Partition
the first lap into maximal aligned dyadic intervals, and each
such interval recursively in halves. At each interval split
the ranks at all cuts free on **every output**. For fixed
span and range there are at most \(1+M_1\) different normalized
starts of resulting components. The singletons account for
the extra one. Each component evolves independently. Its
description is therefore determined by this start and span.
Combine the two time halves, each itself a free rank split
into smaller-time components. With \(O(n)\) span sizes this
proves \(J_{\rm rank}\le\operatorname{poly}(n)(1+M_1)\) by
the same converse.
