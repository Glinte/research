# Lift a compressed controlled trajectory across many particles

The [ordinary projection algorithm](cut-time-anchor.md) stops when an
isolated lower rise is first suppressed by a pile at the boundary.
Here is a version allowing arbitrarily many such stops. It evaluates
the entire specified interface, including one that changes the lower
trajectory on exponentially many sweeps.

Let n=m+k with m,k positive. Supply a Catalan source x and a controlled
trajectory on width m starting at P_m x. Each lower step uses the full
or stopped sweep, with P_m retaining the first m particles. Encode it
by the following four letters. The names follow the
[particle transfer](particle-arch.md), where height is rank minus
position.

| Letter | Last position | Requirement | Integer in code |
| --- | --- | --- | --- |
| F | stays | genuine isolated stay | 0 |
| D | rises | isolated rise accepted | 1 |
| U | falls | isolated fall | 2 |
| J | stays | isolated rise suppressed | 3 |

If the two sweeps give the same row, use the result of the full
sweep. The word, given by a binary concatenation program of size s
and duration H, is promised to encode a genuine lower run. No other
lower data are required for the following tasks.

* Find the first positive time when the full upper sweep no longer
  projects to the prescribed lower row, or certify the entire run.
* Produce a concatenation program of upper last positions on all
  agreeing positive times. Count terminal visits and return the final
  k particle positions, hence the full endpoint given the single lower
  endpoint at that time.

The [algorithm](cut_time_excursions.py) takes

    4^k poly(n,s,log(H+2)) bit work.                           (1)

Thus a supply of controlled trajectories with k=o(n), s=exp(o(n))
and polynomial log H suffices for subexponential lifting. Constructing
such lower trajectories from the packed root remains open. Even for
m=2, the lengths of its runs of J already encode much of the upper
dynamics.

## Returning to the same anchor

Use the [anchored forest](cut-time-anchor.md). For completeness, if
the current lower last position is r and the next particle position
is j, take r<=c<=j with c<=m-1, requiring j>c if r<c. Introduce a
dummy particle at c, then the last k upper particles, and write y for
their occupancies in width n-c starting at c. This gives

    x = u[:c] || (u_c+y_0-1) || y[1:],       u=P_m x,
    y = v || 0 || z_1 || 0 || ... || 0 || z_a,
    a = m-1-c,      |v| + sum |z_i| = k+1.

The active word v is nonempty Catalan. The passive words z_i are
Catalan or empty. The deterministic initial choice c=max(r,j-1)
ensures |v|>=2. All factors split by the first strict deficits of y.

By the [particle rule](controlled-peak-recursion.md), a J is required
exactly on an isolated rise with r=j. This is precisely y_0>1 on
such a rise. The other three letters take the ordinary update table.
A consistent J keeps c fixed and sends y to A y. Indeed the full
gate after c sends one unit of the extended pile to the right while
the retained particles all stay there or farther left. In the
isolated output the stopped sweep has kept the rising particle at c.
This leaves y_0-1 auxiliary occupancy at c and exactly one injection
into the remaining tail, as in A y.

An excursion is a word starting at r=c, staying at positions at most
c, and ending at c. We claim its consistency and final active word
depend only on v and the excursion. On success the final anchor can
be chosen equal to c again, all original passive factors take ordinary
powers, and the active width is unchanged. The proof is by the grammar

    E ::= empty | F | J | E E | U E D.                         (2)

The empty transfer is identity, F is A, and J is A restricted to
head greater than one. Concatenation is partial composition. Take
the enclosing case U E D with inner duration h.

**Head one.** Write v=1||w. Keep the anchor at c. After U and
through E the lower position is less than c. The extra particles
are strictly beyond c and every J is impossible. Otherwise w takes
h+1 independent sweeps. The returning D applies A to the reassembled
active word. The result is

    A(1 || A^(h+1) w).

**Head larger than one.** The opening fall pulls the shared pile and
decreases the anchor by one. Factor the new part at its one extra
separator,

    (v_0,0) || A(v[1:]) = v' || 0 || z.                         (3)

This word has deficit one and satisfies the suffix bounds, since
v[1:] is parked and the inserted zero also satisfies the bounds.
Its first factor v' has at least two cells. Apply the inner excursion
at c-1 to v' by induction, yielding w. Advance z independently to
Z=A^h z. The returning D is possible exactly when w starts with one.
In that case (3) merges back to one active word,

    A((w[1:] || 0) + e_0  concatenated with  Z).

Here e_0 increments the head before concatenation. The first
parenthesized piece is Catalan since w[1:] is Catalan. Thus the
merged width is |v'|+|z|=|v| and no original passive factor was used.
This proves the claim. In particular excursions can contain many
changes of anchor, even when only two active cells are present.

## Outputs and contact tests

For each successful transfer store the final active word and a
concatenation program for the last position of the active factor.
Whenever the original passive factors contain a nonempty one, the
rightmost such factor supplies the physical output over the entire
excursion. Otherwise the active trace supplies it. The dummy-only
case cannot supply physical output since k>=1.

For the head-one branch with nonempty w the first h+1 observations
come from w at offset c+1. In (3), a nonempty z supplies those same
observations, starting with z itself at offset c+|v'|. With empty z,
use the last position in v' at offset c-1 and the inner excursion
trace. In either branch append the final position after the return.
Ordinary powers on passive factors supply traces by binary composition.

Also store which active particles 2,...,|v| ever reach their maximal
sites c+1,...,c+|v|-1 at positive times. At a returned state v a hit
for local particle i+1 is equivalent to a balanced length-i prefix
of v. In the head-one branch use the ordinary trajectory of w,
whose first particle corresponds to local particle two. In (3) none
of the inner active particles can hit its old maximum until the final
return, since the anchor is smaller by one. Only z can supply hits
then, with its first particle corresponding to local particle |v'|+1.
Take the union with the hits after the final D. This proves the
mask formulas in the implementation. If c=m-1, these are exactly
all balanced cuts of the upper trajectory at lengths m through n-1.

## Normalize the program without expanding the walk

Match each D with the latest unmatched U, if any. An arbitrary node
has a representation by closed excursions alternating with unmatched
letters. The unmatched letters are a run of D followed by a run of U.
Their lengths are the maximum position relative to the starting and
ending positions respectively, so each is less than m. At a binary
join scan the two short lists. Merge adjacent excursions by partial
composition. An unmatched U, a closed excursion and a D together
give the enclosing rule of (2). The reduced list again has at most
2m-2 unmatched letters. This constructs a shared grammar of size
O(ms+1).

Read the final list by keeping the current anchor and forest. Process
unmatched letters literally. At an excursion with c=r, apply the
transfer table and advance all passive factors. If c>r, the head of
y is one and every position on the excursion is below c. No J is
possible, and otherwise y[1:] takes ordinary sweeps. On inconsistency
descend just the failing rule until reaching a single impossible
letter, skipping all successful preceding siblings. There is only
one such descent.

Each rule has at most m starting levels and fewer than 4^(k+2)
possible active words summed over widths. Each needed ordinary power
can be built on all these widths by halving durations, composing
endpoints, masks and output programs. Repeated halving a given
duration produces at most two lengths per depth. There are only
polynomially many durations and spatial offsets and each is charged
once per state, including all passive queries. This proves (1)
using Catalan ranks or ordered tables. The reference code uses
explicit stacks with memoized tuple keys, including on tall programs.

Run `python -m unittest test_cut_time_excursions`. The tests compare
both true projections and unrelated controlled paths on every
Catalan source through width seven. They include 10^400 copies of
the [controlled five-step loop](contact-lift-obstruction.md) and a
single incorrect control after 10^150 complete laps.
