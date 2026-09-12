# Round 44: reconstructing the length-69 phase-selection problem

Date: 2026-09-14. Work in progress: the symbolic phase-selection proof is
not established by the reconstruction below.

## 1. A universal 16-cell first-return identity

Write E_m=(1,...,1), let A_m be the sweep (also defined on nonnegative
vectors of other total masses), and set J_m(x)=A_m(x+e_0). For every
nonempty Catalan tail y of length r, put

    (c,v) = A_r^435(y).

Then the first return of E_16 || y to the section with prefix E_16 is

    A_(16+r)^(466+c)(E_16 || y)
        = E_16 || J_r^c(0, A_(r-1)^31(v)).             (1)

This reconstructs the identity stated in ledger section 38. Its evaluation
still takes work proportional to the return weight; it is not an asymptotic
speedup.

**Proof with a finite affine certificate.** The isolated prefix E_16 has
last coordinate zero after each of its first 435 sweeps, and never equals
E_16 at those times. Consequently all those sweeps act independently on
the arbitrary tail. The next prefix sweep gives

    (1,5,0,0,0,2,0,0,1,3,0,0,1,1,1,1).

The boundary reset absorbs the tail's first coordinate c>=1 into the last
prefix coordinate, which becomes c+1; the tail becomes (0,A_(r-1)(v)).
The next 30 prefix sweeps have boundary inputs 0 repeated 29 times, then 1.
The last reset is against the tail's zero first coordinate and transfers
no mass. Their endpoint is (c+1,1^15). Thus after 466 full sweeps the state is

    (c+1,1^15) || (0,A_(r-1)^31(v)).

Each next sweep reduces the prefix's first coordinate by one, leaves its
other 15 entries at one after the boundary gate, and applies J_r to the
tail. Exactly c such sweeps give (1). No earlier prefix equals E_16.

`certify_prefix_identity` in `sixteen_section.py` checks the 435 fixed prefix
steps and the next 30 affine steps. During the affine part every coordinate
is stored as k*c+b; each branch is proved valid for **all integers c>=1**,
and premature returns are excluded on that entire parameter domain. This
is a finite, exact certificate of a parametric identity, not a test of a
few tail values. The final c-step drain is the direct induction above.

Independent tests compare (1), including first-return minimality, with
full scalar sweeps for every Catalan tail of lengths 1–6.

## 2. Recovered checkpoint and phase convention

The missing earlier scripts could not be recovered. A diagnostic traversal
from E_69 reconstructs a cycle of 1,125,011 sweeps and 2,394 returns to the
E_16 section. Number returns starting with index zero at E_69.

The important checkpoint is section index 780, at sweep 366,482. Its last
13 coordinates are A_13^23(E_13). Section index 1,614, at sweep 758,486,
has tail A_13^46(E_13). Thus the ledger's 834 returns are precisely the
834 iterations of the return map (1) between these two section states.

These are phases rooted at E_13, with period 129. The second section state
is not the literal global reflected state at sweep 758,393: it occurs
93 sweeps later, when the reflected trajectory next reaches the E_16
section. Distinguishing global reflection from section reflection matters.

## 3. Event-word audit

Call a state canonical-clean if its last 13 coordinates lie on the
E_13-rooted canonical cycle; then the 56|13 cut is automatically a Catalan
contact. Between consecutive canonical-clean times separated by d>1
sweeps, define jump = outgoing phase - incoming phase - d modulo 129.

The diagnostic traversal reproduces the ledger's 83-jump palindrome:

    30, (14,39)^20, 123, (39,14)^20, 30.

There is additionally a terminal 124-sweep excursion, from phase 117 to
phase 0, with jump 17. It crosses the root state. The displayed palindrome
therefore describes 83 of the 84 excursions in a complete E_69-rooted lap.
Ordinary clean contacts whose tail belongs to another 13-cell cycle split
some of these excursions further; they must not be used as the same section.

All long-orbit times in sections 2–3 are reconstruction measurements, not
a symbolic derivation of the long orbit or of the uniqueness of phase 23.
