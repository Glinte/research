# Erasing in reverse and stopping exactly at the all-one state

In reverse, discard a final one whenever present, at **zero** cost.
Otherwise apply the inverse sweep I and count one. Denote the number
of counted sweeps to extinction by w(x). Keep a second copy of x at
full width, taking the same inverse sweeps and ignoring the deletions.
The full endpoint of the jump is

    J(x) = I^w(x) x.

On the canonical orbit the jump always lands at or before the next
all-one state. The only state of zero cost is the all-one state O_n.
Starting with one inverse sweep from O_n, then taking these jumps
until cost zero, therefore counts exactly one primitive lap. For
n>=17 every jump lands on the sixteen-one section.

This gives a direct one-lap [counter](reverse_erasure.py). Its
implementation still traverses the inverse sweeps inside the jumps.
The support of the jumps, the smaller erasure queries and the terminal
parities have to be handled in any acceleration.

## 1. Reflection of an erasure

For width m let E_m = D_m A_m^m, where D is the
[particle reflection](crossing-duality.md). This is an involution
reversing A, with particle formula (one-based ranks, zero-based sites)

    p_j(E_m x) = p_j(A_m^(m+1-j) x).                     (1)

The last coordinate of E_m x is the terminal bit of A_m x. The
identity also follows by using the [contact reflection](reflection-bridge.md)
on A_m x. Use the empty involution at m=0.

Let M discard a final one, or apply I if the input ends in zero.
Then on all Catalan words

    M E = E G.                                             (2)

When A x ends in zero this is just reversal. Otherwise write
A x = v || 1. For 1<=j<m the site of particle j after m-j more
sweeps of v || 1 equals its site after m-j sweeps of v. Indeed at
a balanced cut the first sweep agrees on all particles on the left,
and each subsequent one can lose at most the last matched particle.
In the [rank sweep](facilitated-sweep.md) the move of particle k
uses at most one more rank on the right, with the old site of rank
k+1 still available. Initially that site for the last left particle
is the same as the isolated sentinel. This proves E_m x = E_(m-1) v
followed by a one, as needed.

The two eroders have the same finite domain. If x is erodible then
so is I x by invariance. A terminal-one phase must occur in a lap,
and dropping its one preserves erodibility by prefix coupling.
Induct on width. Conversely if M empties, reversing each pop by
appending a one preserves erodibility, as do ordinary sweeps.
There are exactly m pops, so (2) gives

    w(x) = H(E_m x)-m.                                     (3)

Here H is the forward erasure time. In particular w=0 only at O_m.
Also E_m O_m=U_m=I_m^m R_m by D O_m=R_m. The word U_m is the
unique minimum-time forward eroder.

## 2. Why a jump cannot pass the next all-one state

If u is a balanced prefix of x, then w(u)<=w(x). To see this,
strip all trailing ones from each eroder before each counted step.
This preserves the prefix relation. A nonempty stripped prefix
ends in zero, so its inverse boundary gate is inert. The two
inverse sweeps agree through that prefix. This also proves that the
eroder of x can be followed by just a prefix marker on I^t x.

In particular w(A x)<=w(x)+1. If A x ends in zero the next inverse
sweep gives x, with equality. Otherwise strip its trailing ones.
If anything remains, the stripped word ends in zero, and its inverse
sweep is a prefix of x. Apply the prefix inequality. Equivalently
this bound follows by reflecting the
[nonnegative marginal clock](erasure-marginal-clock.md).

Thus w(A^t O_n)<=t for every t>=0. For a state on that cycle use the
least such t. A jump subtracts a positive number at most t until
O_n is reached. More precisely, for x not equal to O_n at forward
phase t in the first lap, it subtracts exactly w(x). Conversely an
erodible state reaching O_n this way is necessarily canonical.
This also gives a canonical membership test by iteration with cycle
detection, without a bound improving the cost of ordinary traversal.

Count terminals on the full inverse trajectory at the source of each
paid sweep, including the initial sweep. The visit parity is epsilon
for n>=2. At n=1 use zero. This obtains the physical answer without
a midpoint replay. The first jump, including the initial sweep, has
length H(R_n) for n>=2, since E I O_n=A U_n=U_(n-1)||1 and the
[distinguished clock](erasure-marginal-clock.md) applies.

At n>=17, the [section description](section-prefix-recognizer.md)
shows that a canonical phase with its first sixteen cells balanced
and cell sixteen positive must begin with O_16. The autonomous
prefixes other than O_16 end in zero and the other phases have
positive surplus there. A marker about to pop its sixteenth cell
therefore pops all sixteen at once. Consequently after the first
jump, every positive jump has length at least 467. This only uses
the section theorem, so it holds on any erodible orbit meeting that
section, whether or not its length-n word ever equals O_n.

Here are two literal decompositions. Each row excludes the separate
initial inverse sweep and its one terminal visit.

| n | Jump lengths | Terminal counts in those jumps |
| ---: | --- | --- |
| 50 | 2371, 70968, 366482 | 437, 35399, 35835 |
| 69 | 439840, 318688, 366482 | 273041, 314006, 204500 |

The sums reproduce p_50=439822 and p_69=1125011. Equal durations
can have different terminal parities. The related
[forward completion cycle](erasure-completion-counter.md) uses an
extra anchor construction and a different time convention.

## 3. A triangular identity for every balanced cut

Let X_t be the forward right-infinite all-one word after t sweeps.
For all t>=0 and m>=1,

    m is balanced in X_t  iff  m is balanced in U_(m+t).
    At such a cut U_(m+t)[:m] = E_m(X_t[:m]).             (4)

Indeed the particle formula gives

    p_j(U_N) = p_j(X_(N+1-j)),      1<=j<=N.              (5)

Apply (1) at O_N, using the same single-rank loss bound as before
to replace O_N by the infinite extension. At j=m+1, N=m+t,
the condition that the site equals m is exactly the contact test.
For t=0 both full-width cuts are automatic. At a contact, apply
(5) at all smaller ranks and use that bound again, this time from
the prefix of X_t. This proves (4).

It follows that the complete deletion record of O_n can be read
from the universal words alone. Begin at (N,m)=(n,n). If U_N[m-1]
is one, emit a deletion and decrement m. Otherwise increment N.
Every step costs one unit of forward erasure time. Stop at m=0.
The row index then equals H(O_n). Indeed N=m+t and the marked
prefix at time t is G^t O_n. By (4) and the terminal test of (1)
the lookup gives exactly its next deletion bit. The procedure can
use U_(N+1)=I(U_N || 1). Its triangular construction can be much
larger than the original calculation.

Run `python -m unittest test_reverse_erasure`. Checks include (2) on
every Catalan word through width nine, erodibility and the prefix
bounds, the triangle through row 85, all deletion paths through
width 31, the section landing property and full counts through 32.
