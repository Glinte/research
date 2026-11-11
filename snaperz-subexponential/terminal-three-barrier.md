# A sharp terminal-pattern bound and finite erodible extension chains

For every width-n Catalan trajectory, a nonconstant three-periodic binary
pattern can agree with the terminal bit for at most **n+1 consecutive
observations**, including time zero. An explicit erodible family attains
this bound at every width, using O(n^2) gates to construct its state
without computing an ordinary period.

Consequently no finite Catalan cycle has primitive terminal-bit period
three, even if its full state period is much longer. Combined with the
existing extension classification, this proves that an erodible cycle
has at most **two successive one-particle extensions preserving its
whole projected ordinary history**. That bound is sharp too. Every
infinite compatible extension chain is silent and nonerodible.

These all-width results do not prohibit extensions that change the lower
history, insert interior particle blocks, or change the clock. The
canonical subexponential counting objective remains open.

## 1. Local contact identities

Write c_k(t) for the indicator that the first k coordinates of A^t x
have total mass k, and set c_0=c_n=1. The terminal bit is c_(n-1).
For a proper cut k, put a=c_k(t-1), b=c_k(t), l=c_(k-1)(t). Then

    a or b is one  =>  l = a XOR b.                         (1)

At the final proper cut the equality always holds, for n>=2:

    c_(n-2)(t) = c_(n-1)(t-1) XOR c_(n-1)(t).              (2)

These are the necessary rules from the [contact observer](contact-observer.md).
Their sufficiency for physical realization is neither assumed nor needed.

Here is a direct verification. Just before the gate crossing cut k,
the gates to its left have run. Let s be the final mass in the first
k-1 cells and M the old mass in the first k cells. The gate's left
occupancy is M-s, with s>=k-1. When M=k this occupancy is zero or one.
Zero preserves the contact; one has s=k-1 and pulls a nonempty right
segment, destroying the contact. That right segment is nonempty by the
next Catalan inequality. Conversely, creating a contact requires old
M=k+1, left occupancy two and s=k-1. A change therefore forces l=1;
two successive contacts force l=0. This proves (1).

At k=n-1 the old rightmost occupancy is 1-a. If a=0 and l=1, the gate
has inputs (2,0) and creates b=1. Hence even the otherwise free case
a=b=0 must have l=0 at this boundary, proving (2).

## 2. A rotating binary derivative cannot reach the left boundary

For a cyclic binary word define

    (Delta b)(t) = b(t) XOR b(t-1).

The derivative of any nonconstant binary triple has exactly two ones.
Further derivatives merely rotate its zero, so never contain adjacent
zeros and never become the constant-one triple. This is a linear fact
over F_2: on the even-parity triples, a cyclic shift satisfies
1+S+S^2=0, making 1+S another cyclic shift.

Suppose terminal observations at times 0,...,n+1 match a nonconstant
three-periodic word b. Equation (2) fixes the next column to Delta b
at times 1,...,n+1. Its lack of adjacent zeros lets (1) fix the next
column to Delta^2 b at times 2,...,n+1. Repeating reaches

    c_0(t) = Delta^(n-1)b(t),       n-1 <= t <= n+1.

The right side has a zero among these three consecutive times; c_0 is
identically one. This contradiction proves the bound for n>=2. At n=1,
the terminal bit is always one and cannot match a nonconstant triple
for three observations either.

This proves a finite-window assertion at every starting phase. It does
not assume that the state itself has period three or wait for a return.
In particular an infinite primitive three-periodic terminal word is
impossible at every width and every full state period.

## 3. Sharp erodible witnesses at every width

The subsequent [complete window classification](terminal-three-windows.md)
proves uniqueness: x_n is the only width-n state attaining n+1
observations of a three-periodic word with two ones per period. Among
all six nonconstant phases it is also the unique extremizer except at
widths two and four, which each have one additional state. Exact counts
and the whole longest-run distribution now follow at every width.

The subsequent [erasure reduction](terminal-three-erasure.md) proves
an exact half-width erasure endpoint after n sweeps for this family,
and explains its initial clock jumps with all-width block identities.

Let I_m=A_m^(-1). Define x_1=(1), and for n>=2 set

    x_n = I_(n-1)(x_(n-1)) || 1,       n = 2 (mod 3),
    x_n = I_n(x_(n-1) || 1),           otherwise.             (3)

Then

    (A_n^t x_n)_(n-1) = 1 - [t+n = 0 (mod 3)],
                                   0 <= t <= n.             (4)

Equality must fail at t=n+1 by the preceding upper bound. Inverse sweeps
and appending one preserve erasure core, so every x_n is erodible by
the [closure theorem](eroding-prefix-invariant.md).

The first six witnesses are

    (1), (1,1), (2,1,0), (3,0,0,1),
    (1,2,0,1,1), (2,0,1,2,1,0).

### Inductive proof of the terminal prefix

The inverse gate gives these suffixes inductively from (3):

* n=0 modulo three: (2,1,0).
* n=1 modulo three, n>=4: (0,0,1).
* n=2 modulo three, n>=5: (0,1,1).

Widths one, two and three are direct checks. Inverse-sweeping a suffix
(0,1,1,1) leaves (2,1,0), while (2,1,0,1) leaves (0,0,1).
Inverse-sweeping (0,0,1) preserves its final two entries; appending one
then gives (0,1,1).

Apply the [payload update rule](ordinary-payload-extensions.md) on a
finite base history. At a stay at maximal position M, the active payload
swaps M and M+1. At a fall to M-1, a payload at M+1 stays there. At the
following rise it moves to M. These transitions avoid changed arrows
as long as the payload is above M at every falling step.

Assume (4) at width m. Every terminal one puts the rightmost particle
at M=m-1. An isolated zero puts it at M-1, since it moves by at most
one per sweep; the explicit suffix handles an initial zero.

For m=2 modulo three, the base word starts 101101... . Appending one
places the payload at M+1. The update rule gives terminal prefix
110110... through time m. One inverse sweep inserts an initial zero,
giving 011011... through time m+1, as required at width m+1.
For m=0 modulo three, the same calculation sends base prefix 011011...
to 101101... after appending one. The inverse sweep inserts a one,
giving 110110... . The inserted terminal bit is 1 minus the base's
old terminal bit, directly from the inverse gate on (old terminal,1).

For m=1 modulo three, the suffix of x_m makes I_m x_m end in one;
this also holds at m=1. Its known terminal prefix is 111011011...,
the initial one followed by that of x_m. Append a payload at M+1.
The first two stays swap it down and up, leaving it above M at the
first fall. The subsequent updates give 101101... through time m+1.
This is the required child prefix and finishes the induction.

All ellipses here denote only the stated finite windows. No infinite
110 history is presumed. There is one inverse sweep per new width:
constructing x_n costs O(n^2) local gates and O(n) working storage.
Its ordinary period and complete erasure time are not required.

## 4. Entire terminal histories of period at most three

Let c(x) be the eventual erasure width. The contact identities imply:

| Entire terminal history | Erasure core width |
| --- | ---: |
| Constant zero | n |
| Constant one | n-1 |
| Alternating zero and one | n-2 |
| Primitive period three | Impossible |

Constant zero permits no deletion. For constant one, (2) makes cut
n-2 permanently unbalanced while cut n-1 is always balanced. The
prefix of width n-1 always ends in zero and is shielded; the singleton
suffix erodes. The n=1 case has empty core directly.

For an alternating word, (2) makes cut n-2 always balanced, and (1)
makes cut n-3 permanently unbalanced. The prefix of width n-2 is
shielded, and the last two cells follow their erodible two-cycle. At
n=2 the shielded prefix is empty. An impossible small shielded prefix
simply means that the proposed terminal history has no realization.

These statements concern the *entire* terminal history. They do not
infer periodicity from a few observations, and do not repair the known
failure of general terminal observability.

## 5. At most two compatible extensions of an erodible cycle

An ordinary one-particle extension is compatible when deletion of its
last unit follows the original ordinary sweep at every time. The
[extension classification](ordinary-payload-extensions.md) shows that
infinite chains occur only for maximum indicator (110)^q. A
nonpersistent varying-height seed permits at most 2d+2 added particles,
where d is its maximal rightmost position's distance from the terminal.

Erodibility implies a terminal-one visit, so d=0. The maximum indicator
is then the terminal word. The new period-three theorem excludes the
persistent case. At width at least two, constant terminal one is also
excluded by the core formula above. The varying-height case therefore
permits at most two extensions. There are no isolated children at d=0,
and the active child, if present, is unique. It stays erodible: old
particle contacts are preserved and the new particle reaches the terminal.

The singleton separately has just the ordinary two-cycle as a compatible
child, followed by no further child. Nontrivial erodible seeds retain
their periods in all compatible children. The five-cycle at width
three extends to widths four and five, attaining depth two.

Any infinite compatible chain must instead have d>=1; otherwise its
seed would have the forbidden terminal word 110. Active extensions
preserve d, so every cycle on the chain is permanently terminal-zero.

Formal persistent formulas at d=0 in the older module still describe
conditional finite transitions. They cannot describe a genuine infinite
ordinary history. Changed-arrow and interior-insertion constructions
remain outside this theorem.

## 6. Audit and research consequence

The [audit](results/terminal-three-barrier.json) checks all 23,713 Catalan
states through width ten, in 826 ordinary cycles. Every local contact
identity, finite terminal bound, short-observation core statement and
silent-persistent assertion passes. Independent erasure labels every
cycle. All 117 erodible cycles satisfy the two-extension bound.

The sharp constructor is checked at every width through 200; literal
erasure also checks the first fifty witnesses. Larger erodibility uses
closure, without claiming their full periods were computed. Construction
through width 200 costs 19,833 inverse gates and 20,100 output coordinates;
finite-prefix verification uses 2,686,500 forward gates. Full-domain
discovery, extension queries and erasures have separate ledgers.

The original torsion-transport probe checks append-one extensions at
every phase of both width-17 torsion cycles. All 42 children acquire a
full integer contact basis after 17--27 sweeps, so their complete orbit
lattices are Z^18. This is a bounded probe with exact basis conclusions,
not a universal append-one rule. The general two-extension theorem
separately limits transport preserving each old ordinary history.

All 25 related tests pass; fifteen source and fixture hashes are saved.

```sh
python -m unittest test_terminal_three_barrier test_ordinary_payload_extensions test_contact_observer test_controlled_peak
python terminal_three_audit.py
```

The sharp transient family supplies an exact control for finite return
computations: a simple boundary word can be constructed without a
period oracle, but has a proved width-dependent deadline. Its full
erasure clock remains nontrivial: the literal controls give H(x_46)=127
and H(x_47)=10035. All first fifty clocks are retained, without fitting
a recurrence or inferring an asymptotic bound. An exact clock
transformation for this recursively specified family is a concrete
next question. The canonical counting goal remains open; a useful
general reduction must retain changed histories or change the temporal
parameter explicitly.
