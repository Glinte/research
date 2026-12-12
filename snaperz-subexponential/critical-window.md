# Whole-cell powers and first events on erodible inputs

**Theorem.** Let k>=209 and s>=16. In the aligned physical-cell order,
both power relations and the first-event endpoint relation have exact
separated linear rank at least

    2^(11 floor(k/209))

over every field, subject to the widths below. This holds on **erodible
inputs and outputs** with both root colors zero, whose ordinary cycles
visit a head of at least s+1 followed by s zeros. In particular all the
known fixed-width prefix section tests up to sixteen can be imposed.
For the event relation the first positive forward event time is exactly
k for every input, and can be supplied.

Writing

    L = 57 ceil((k+10)/57),
    M = 57 floor(k/209),
    R = 57 ceil((k+3 floor(k/11)+10)/57),

the width requirement is n>=s+1+L+M+R for the powers, and k+1 more
for the event. In particular n>=s+133+28k/11 suffices for the powers
and n>=s+134+39k/11 for the event. At fixed s this gives rank
exp(Omega(n)), also when k is the largest power of two satisfying the
corresponding sufficient bound. Even a linearly growing s is allowed
if s/n stays bounded away from one.

This closes the erodibility gap for the **fixed spatial cut** in the
[whole-cell power](physical-power-rank.md) and
[event](physical-event-rank.md) bounds. The table may be arbitrary off
the promise. There is no assumption on growth of canonical periods.
The proof gives a translation at a prescribed speed. It does not by
itself give the [arbitrary layout](layout-independent-rank.md) bound
under this stronger promise, impose the canonical even sector, or
exclude a specialized scalar counter.

## 1. A local certificate of erodibility

Use the [critical code](critical-shift.md) E on an arbitrary number
of eleven-bit groups, and let X be

    R_(s+1) || E(message) || 1^p,     p>=0.                      (1)

Here R is the root pile, with no relation to the right padding length
except where indicated below. Each encoded group is Catalan.

A balanced prefix is shielded precisely when its own ordinary orbit
never has a terminal one. By the [erasure invariant](eroding-prefix-invariant.md),
erodibility is equivalent to having no nonempty shielded balanced prefix.
It suffices to find a terminal one at **any inverse time** for each
balanced prefix. Only the root itself needs checking inside the initial
pile, and it lies on the all-one cycle. The final padding is immediate.

At a balanced prefix ending inside or at the end of the message, take
the last twelve cells of that prefix. The following is the complete
finite verification, independent of message length.

1. For each of 2048 encoded groups take every positive length prefix
   of surplus zero. Keep its final twelve cells, or the whole prefix
   if shorter. The first possible contact is at six cells.
2. Complete shorter suffixes on the left with the necessary last cells
   of any encoded group, or zeros from the initial pile. Only the last
   six preceding cells can be needed.
3. On each resulting twelve-tuple apply inverse sweeps until a terminal
   one, allowing times 0 through 11. The simultaneous
   [radius-one rule](physical-power-rank.md) makes these terminal values
   exact for any further left extension.

There are 134 distinct suffixes. Counts by first inverse time in order
from 0 to 11 are

    56 20 8 8 8 8 7 5 4 4 4 2.

This proves erodibility of (1). Even the message by itself is erodible,
since a missing prefix can be padded by zeros for inverse sweeps. The
root in (1) gives the colors and the section certificate. All these
promises persist at every phase, in particular on Y=I^k X for I=A^-1.

## 2. A finite translation with no copies left behind

Use the message

    0^(11L/57) || sigma || 0^(11R/57),

with 11M/57 arbitrary bits in sigma. Relative to the start of E only
sites in [L,L+M) can vary at time zero. By the critical code identity
on the full line, at inverse time t=11q+r, 0<=r<11, only sites in

    [L+d(t), L+M+d(t)),       d(t)=3q+delta_r                      (2)

can vary. Indeed I on the full line acts by right translation by 21
and an advance of four input bits. For the residual r steps, let a(j)
be the starting site of bit j, with a(0)=0 and a(j+11)=a(j)+57.
Both endpoints translate by the same amount since they are at group
boundaries. Reading the table gives

    delta_r = a(-4r)+21r = 0,1,2,2,3,3,3,3,3,3,3.

For finite X, (2) still holds through t=k. Induct on t. Differences
at the next step can occur only within one site of the previous
interval. That enlarged interval has at least t+1 sites of padding at
both ends of E for t<k, by L and R and d(t)<=3 floor(k/11)+3.
Thus its time-(t+1) values agree with the full-line evolution. The
initial finite boundary may evolve differently, but independently of
the data. This argument also allows arbitrary extra padding p.

Since d(k)>=M, all variable sites of Y are at or beyond

    c = s+1+L+M

in zero-based numbering. All variable sites of X are strictly before c.
The words X are distinct by coding, hence so are the Y by reversibility.

## 3. Clock and identity minor

For **any** Catalan z, put X=z||1^(k+1). The terminal values of
I^j X for 0<=j<=k agree with those of the isolated all-one suffix,
again by the radius-one rule. The latter starts at the all-one word
and goes back to R_(k+1) in k inverse steps. Its terminal one occurs
only at j=0 in this interval. Consequently the first positive event
from I^k X is exactly k and has endpoint X. This argument needs no
separate delay pile. It also works if the event table pops the final
one, which preserves erodibility and leaves the initial section intact.

Take one side of the cut after c cells to specify the left part of
X_sigma and the common left part of Y. Let the other side specify
the common right part of X and the right part of Y_tau. Every splice
is exactly a promised pair (X_sigma,Y_tau). The inverse power relation
holds precisely for sigma=tau. Swapping the two registers gives the
forward and, with p>=k+1, the event relations. Thus each matrix contains
the indicated identity minor. The [false-positive trade-off](relaxed-power-filter-tradeoff.md)
applies to this minor as well.

The [implementation](critical_window.py) generates individual witnesses
in polynomial time. Run `python -m unittest test_critical_window test_critical_shift`
for the suffix certificate, residual shifts, deadline and finite power
checks, including a dyadic example.
