# Exact terminal intervals across an arbitrary balanced suffix

Take any two successive terminal visits X and Y in an ordinary orbit.
Write h for the number of sweeps from X to Y. We can replace the last
one of Y by a word of length k+1 and decide the following alternatives
using **only h and the new suffix**.

* The new inverse terminal wait is some g<h+k, computed exactly.
* The wait is h+k. The two new endpoints are obtained by local
  replacements in Y and in the reflection of X.
* The wait exceeds h+k. We give the whole state at h+k as well.

The suffixes giving the middle case compose and have a unique
factorization into shorter such suffixes without requiring silence.
Two modular examples in the native even sectors give repeatable
constant-width extensions of arbitrarily long intervals.

The hypothesis supplies a lower arc, not its cost of discovery.
Neither this transfer nor the resulting exact counts establish
a subexponential bound on the canonical period computation.

## 1. Suffix readout until the reflected cut reappears

Use A for a sweep, I for its inverse, F for
[contact reflection](reflection-bridge.md) and D for
[particle reflection](family-reversal.md). Thus F reverses A, preserves
the terminal bit, and F = I^(n-1) D at width n. For a nonempty Catalan
suffix u of width k the [split identity](cut-time-peaks.md#4-two-involutions-and-the-elapsed-time)
takes the form

    F I^(k-1) (x || u) = I F x || D u.                         (1)

Suppose x has its first **nonnegative** inverse terminal visit at
d, so I^d x = X. Put s=d+k-1. Then

    last(I^j (x || u)) = last(I^j u)    for 0<=j<=s,
    F I^s (x || u) = I F X || F I^s u.                         (2)

Through step d the two pieces evolve independently because the inverse
boundary gate sees a zero on the left. From that point the last site
still depends only on the k cells of the current suffix for k-1 further
steps. One inverse sweep reads at most one more cell on the left,
by its right-to-left order. This proves the readout even across the
interaction. Apply (1) at step d to obtain the full endpoint, since
D I^d = F I^s on the suffix. This also covers d=0 and k=1.

## 2. A complete test for the transfer

Now specialize to x=I Y with X,Y as in the introduction. Thus d=h-1,
s=h+k-2. Define

    R(u) = A(1 || u),     C_u(Y) = Y[:-1] || R(u).

The gate across the cut gives C_u(Y)=A(x || u). Require R(u) terminal,
so that this is a new terminal endpoint. Seek the first positive
inverse terminal wait from C_u(Y).

If u has a nonnegative inverse terminal visit through step s, the
answer is one plus its first such time by (2). Otherwise put

    v = F I^s u = A^s F u.

Equation (2) gives the physical word at elapsed inverse time s+1
in reflected coordinates. Sweeping it once gives

    F I^(h+k) C_u(Y) = C_v(F X).                               (3)

Hence the wait is at least h+k, with equality precisely when R(v)
is terminal. In this case the interval is

    F C_v(F X)  -->  C_u(Y),           length h+k.

The test is symmetric. Applying it with v interchanges u and v since
I^j v = F I^(s-j) u for 0<=j<=s. In particular v is also quiet over
the required interval.

The [implementation](cut_time_transmission.py) stores each interval
as the two terminal words Y and F X together with its length. It scans
u through at most the shorter of the required horizon and one suffix
period. In the latter case one modular power may cost a second period.
All reflections used to decide the three cases are on width k only.
With p(u) the ordinary suffix period, this takes

    O(k min(h+k,p(u)) + k² + |Y|)

coordinate operations plus arithmetic on the clocks. For a supplied
catalogue of silent suffixes with their phase tables, the test needs
just a modular lookup and the two replacements. Catalogue construction
is a separate cost. When h>=4^k, any u reaching (3) without an earlier
visit must be silent, simply by the Catalan state count.

## 3. Concatenation and right cancellation

Write L_h for the nonempty suffixes passing all the equality tests,
so both R(u) and R(v) end in one and the readout in (2) is all zeros.
Include the empty word as identity. For u in L_h of width k, and any
Catalan w of width l,

    u || w lies in L_h   iff   w lies in L_(h+k).              (4)

In the successful case the reflected suffix in (3) is v || v',
where v'=F I^(h+k+l-2) w, and C_(u||w) = C_w C_u on terminals.

To prove this for nonempty words, u stays quiet through step s.
Thus u and w evolve independently through step s+1. The next l-1
readouts are still determined by w. Applying (1) at s+1 yields

    F I^(s+l) (u || w)
        = I F I^(s+1) u || D I^(s+1) w
        = v || v'.

The full quiet test therefore agrees exactly with that on w. The
two remaining tests factor because R(u) and R(v) end in one.
For example R(u || w) = R(u)[:-1] || R(w). This proves (4)
without any assertion that the suffixes evolve independently forever.

Call a member of L_h irreducible if it has no nonempty proper prefix
in L_h. Taking the shortest such prefix and using (4) gives unique
factorization with h advanced by each factor width. Any different
factorization would have a longer first factor with a proper prefix
in L_h. In particular the counts a_h(k) of all members and b_h(k)
of irreducibles satisfy

    a_h(0)=1,   a_h(k)=sum_(j=1)^k b_h(j) a_(h+j)(k-j).

This also counts the different Y-endpoints obtained from any fixed
lower interval, since A is invertible. This recursion alone gives no
small bound on the catalogue of irreducibles.

## 4. Native extensions of widths six and twelve

Let B=A² and take X,Y in the aligned [even sector](paired-layers.md)
with h=2H ordinary sweeps. Thus they end in 11. The reflected X is
aligned as well. To see the sector assertion, use the shifted
retiming in the last section of [paired-layers.md](paired-layers.md).
At width 2m this samples both particles of group j, starting at j=0,
at time r=m-1-j, and conjugates A to U V. Applying that retiming to
F x samples the two original ranks at times r+1 and r respectively,
by the rank offsets of F. This applies V alone to the retimed row,
since U leaves the first of each group fixed and V leaves the second
fixed. As V preserves each phase image, F preserves both sectors.

For an aligned word w of width 2k take the ordinary suffix u=A w.
Then 1 || R(u)=B(11 || w), directly by the two sweeps. The partner v
in (3) is A B^(H+k-2) F w. The readout tests reduce to demanding that
w has no inverse B terminal visit at times 0 through H+k-2, since
every staggered phase ends in zero.

Here are two silent choices, written in decimal digits. The period
column counts B ticks. The residue column is a condition on H.

| w | k | Period | Residue | Replacement for 11 |
| --- | ---: | ---: | --- | --- |
| 113100 | 3 | 3 | 0 modulo 3 | 13001111 |
| 310011113100 | 6 | 21 | 15 modulo 21 | 13020013001111 |

These are finite certificates. Starting at w, apply B through the
given period, checking that the terminal bit is zero throughout,
the last row equals w, all earlier rows differ, and B^(H+k-2) F w=w
at the indicated residue. The [tests](test_cut_time_transmission.py)
include all those checks. Thus both endpoints Y,F X accept the
**same** substitution, replacing their last pair 11 by the last
column. H increases by k.

Both substitutions preserve erodibility in both directions. In
[reverse erasure](reverse-erasure.md) pop the last four ones of the
new endpoint and use two inverse sweeps. For the short choice this
gives I² Y || 11. For the long choice it gives I² Y || 31001111.
This follows by undoing B on the original extension, using
I² Y nonterminal and the gate identities, or by applying B to the
displayed words. In the latter case pop four ones, take four more
inverse sweeps and reach I^6 Y || 1111. Indeed the boundary stays
idle by the lower gap, and I² sends 3100 to 1300, then to 1111
after two further steps. All indicated sweeps on the eroding words
start in a zero, as required. Pop the remaining new ones. Ordinary
sweeps preserve erodibility, proving the equivalence.

The short rule can be repeated indefinitely at H divisible by three.
At H=15 modulo 21, either use seven short rules or one long followed
by five short. Each choice increases H by 21 and adds 42 cells.
The resulting words differ already in the fourth replaced cell,
which no later substitution touches. Thus **any** input interval
of the specified residue gives 2^r distinct terminal endpoints at
width increased by 42r with ordinary gap increased by 42r.
The constructor writes the selected words in linear time given
the initial endpoints in reflected coordinates.

For example take Y=F X=1^58, whose incoming ordinary gap is 114 by
the [peak formula](cut-time-peaks.md#6-direct-tests-for-terminal-gaps).
The resulting family is erodible, native and remains in the
[sixteen-cell suspension](section-prefix-recognizer.md) since its
first sixteen ones stay put. Its two reflected endpoints still agree.
Every interval therefore has an F-fixed midpoint and at most two
of these intervals can occur on any single ordinary cycle. The
exponential count concerns many cycles, without giving a canonical
lower bound.

Run `python -m unittest test_cut_time_transmission`. The tests check
every lower terminal and nonempty Catalan suffix through combined
width nine, all three cases of the transfer, the modular table and
the explicit intervals for three successive binary choices.
