# Exponential rank between consecutive terminal visits in the even sectors

**Theorem.** For every even k>=170, consider the first return to a
terminal one under A. Both endpoints must themselves end in one.
Even if the exact gap k is supplied, the relation has separated linear
rank at least

    2^(7 floor((k-1)/168))

over every field, in aligned whole-cell order and aligned binary Dyck
order, at all sufficiently large even widths specified below. The same
bound holds for the forward and inverse kth powers, there also for
odd k>=169. The inputs **and** outputs simultaneously satisfy

* erodibility,
* both root colors zero,
* membership in the canonical even sectors,
* an ordinary cycle visiting a head of at least s followed by s-1
  zeros, for any chosen even s>=18.

The two terminal endpoints are aligned. Every endpoint has the exact
[scalar fibre clock](event-fiber-counting.md) k. The return theorem
thus restricts both arguments to the actual section used to count
periods, and to the combined invariant filters. This strengthens the
[erodible whole-cell obstruction](critical-window.md), which used
interior starting phases and imposed no native parity condition.

Set t=k-1 and

    L = 48 ceil((t+1)/48),     M = 48 floor(t/168),
    R = 48 ceil((t+4 floor(t/14)+5)/48).

The power bound holds for n>=s+L+M+R, the return bound for
n>=s+L+M+R+k+2. Indeed L+M+R<=18t/7+100. Thus even the largest
dyadic k meeting the latter sufficient bound gives exponential rank
in n at fixed s. The construction also permits s linear in n.

The theorem concerns a universal table, with arbitrary behavior off
the stated promise. The periods of the constructed states are not
specified. No lower bound follows for canonical-only algorithms,
nonlinear implicit evaluation, different layouts, or counting the
scalar gap without producing its endpoint. The gaps used here are
only linear in n.

## 1. Seven bits per 48 cells

Encode any multiple of seven bits by using the following seven rows
in cyclic order.

| Row | Zero | One |
| ---: | --- | --- |
| 0 | 80000000 | 60000110 |
| 1 | 41111000 | 21113000 |
| 2 | 202020 | 400020 |
| 3 | 600000 | 400110 |
| 4 | 61100000 | 41100110 |
| 5 | 21111110 | 20202110 |
| 6 | 4000 | 2110 |

All 128 words from one group are staggered Catalan states, with
positive even head and terminal zero. Concatenations stay staggered
since each new cross pair is (0, even). These words come from the
[queue transfer](through-queue.md) with drive ten zeros then four ones.
The proof only needs the following finite checks implemented in
[certificate](native_window.py).

* Every word passes through this drive and returns exactly. Hence
  **F^14 translates by four cells right** on arbitrary concatenations,
  with F the inverse ring map. Indeed each step closes its carrier
  on every group, and a one translates the cut by one. The first
  ordinary A sweep acts block by block and ends every block in zero.
* A root pile of even width at least 18 followed by these groups is
  erodible. For the [balanced prefix test](critical-window.md) use the
  last sixteen cells at every zero surplus, supplying earlier cells
  from any preceding group or from the root's zeros. Among the 66
  possible suffixes the counts of first inverse terminal-one times
  at 1,3,...,15 are 24,8,8,9,7,4,4,2. Thus no new balanced prefix is
  shielded. The root itself is erodible.
* Surround a variable group by two fixed zero-message groups. At each
  of times 0 through 13, all varying sites, relative to the variable
  group's start, are in [0,52). This test suffices at the two ends of
  a variable interval of **any** positive number of groups. A site
  outside that interval which could differ sees at most the nearest
  group, by the radius-one rule and 13<48.

Take a message with L cells of fixed zero bits, M of arbitrary data,
then R of fixed zero bits. Denote the encoded word by W. The varying
sites at inverse time j on its periodic repetition are confined,
within the chosen copy and for 0<=j<=t, to

    [L+4 floor(j/14), L+M+4 floor(j/14)+4).

All relevant intervals stay far inside W. In any finite system with
this W and surrounding words independent of the data, the same
confinement holds. Induct on j. Only sites within distance one of the
previous interval can differ, and their entire initial dependence
cones lie inside W by the chosen L and R. Consequently after t
inverse steps, all varying sites are at or beyond L+M.

## 2. Two even timers cover every sufficiently large even gap

Write I for ordinary inverse, O for all ones and P_b for a root pile
of width b. Use one of the following terminal words V of length d.

| Condition | L' | V | First positive inverse hit |
| --- | ---: | --- | ---: |
| k=2 mod 4 | k/2+1 | O_(L') | 2L'-2 |
| k=0 mod 4 | k/2-10 | (5,1,0,0,0,0) followed by O_(L') | 2L'+20 |

The first is the [minimum clock](scalar-fibre-polynomial.md).
For the second write l=L'>=24. Ten inverse sweeps give

    (1,1,1,1,5,1,7) || 1^(l-11) || 0^10.

This follows from the case l=24 by radius-one locality. The left
and right boundary effects do not meet, and the intervening all-one
bulk is unchanged. Up to step l-1 the head then gains one per step
while the rightmost one disappears. The result is

    (l-10,1,1,1,5,1,7) || 0^(l-1).

In 22 more inverse steps it becomes

    (2,0,4,0,0,0) || P_l.

The finite affine check `timer_certificate` starts with l=24 and
marks the cell carrying the additional amount l-24. At each inverse
gate the marked cell is positive even at l=24, so all branch choices
are the same. A gate with right zero moves the mark from left to right
if present. All other gates preserve its position. No further cell
can be affected since the rightmost mass can advance at most 22
sites. No earlier terminal hit occurs. From P_l the first inverse hit
takes l-1, unaffected by any prefix by locality. The total is
(l-1)+22+(l-1)=2l+20. Thus both rows have gap k.

## 3. Attach the timer without leaving the promise

For the return theorem use b=n-s-L-M-R-d, so b is even and b>=k+2-d.
Define

    X = A(P_s || W || P_b) || V,       Y = I^k X.

All these sweeps are on the indicated words. The three factors inside
A sweep independently because the first two end their sweeps in zero.
The result ends in zero too. If V starts with A P_6=(5,1,0,0,0,0),
this is exactly the same as including P_6 inside the sweep before
appending the ones. Thus the [root append theorem](erodible-power-rank.md),
ordinary invariance, and append-one closure give erodibility throughout.
The staggered inputs of A become aligned and the final all-one run
has even length, so X is aligned. Even k preserves this sector. The
first inverse step recovers the leading pile P_s, giving both colors
and the section promise.

In isolation A P_b ends in zero at inverse times 0 through b-1.
This follows by going first to P_b and then at most b-2 steps back
from the pile. The same terminal values hold with any left extension
by locality. Hence for the first b inverse sweeps the gate against V
is inert. For d-1 more steps the terminal bit is still independent of
that gate. Since b+d-1>=k, the exact gap from X back to Y is k.
This also gives Y as a terminal state with first **forward** return X
after k steps, with no intermediate visit.

For powers alone omit both P_b and V, absorbing all spare even width
into the first pile. Take X=A(P_(n-L-M-R) || W) and again Y=I^k X.

## 4. A single cut for the two encodings

Let c be the width of the leading pile plus L+M. In X all variable
cells are before c since A acts blockwise. At I X the message is W,
and after t additional inverse steps the variation in Y is at or
beyond c by section 1. The states are pairwise distinct on both sides
by coding and invertibility. Thus specifying the left factors by one
signature and the right factors by another always yields the complete
states X of the former and Y of the latter. The powered relation, and
in the timer case the exact terminal return relation, give the identity
matrix on all such signatures. Transposing registers handles either
direction.

The same applies after 2c bits of the [binary Dyck word](binary-sweep-transducer.md).
In X the cut c is balanced. In Y the common first c cells encode at
least 2c bits by the Catalan inequality. This retains the entire identity
minor. Accordingly the separated rank and the cut-state count of exact
read-once pair recognizers have the claimed lower bound. The
[false-positive trade-off](relaxed-power-filter-tradeoff.md) also
applies on the restricted minor.

Run `python -m unittest test_native_window test_through_queue`. Tests
include the complete block and affine timer certificates, comparison
with all 128 generated width-48 words, direct first-return sweeps,
combined sector checks and finite cut splices.
