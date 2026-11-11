# Extending the five-cell section: exact normalization, unchanged bottleneck

The five-cell modular return does not survive an arbitrary appended
suffix. Even one extra cell changes its first-return clock on valid
Catalan states. The broader section (1,1,y), with y positive-headed,
does close at every width. Its map is conjugate to the existing
F_(3,1), with explicit endpoint corrections for both time and
terminal-one counts. Thus it supplies an exact adapter, not a new
method for iterating F_(3,1) or computing the canonical period.

A reusable algorithmic consequence is a binary-mass inverse exchange:
E^-1 needs at most N-1 inverse sweeps and one bulk subtraction. This
completes the earlier saturated forward-exchange implementation without
using a loop proportional to the recovered head or total mass.

Implementations: [binary_exchange_inverse.py](binary_exchange_inverse.py)
and [double_one_return.py](double_one_return.py).

## 1. A one-cell suffix already changes the modular clock

Let P(a,b)=(1,1,a,1,b). Return to the prefix pattern means that the
first, second and fourth cells are one and the third is at least two;
the appended suffix is allowed to change. Literal first returns give:

| Source | First-return endpoint | Sweeps | Head-one returns | Empty-tail sweeps |
| --- | --- | ---: | ---: | ---: |
| (1,1,2,1,0,1) | same state | 16 | 6 | 11 |
| (1,1,2,1,1,0) | same state | 12 | 4 | 17 |
| (1,1,3,1,0,0) | same state | 6 | 2 | 6 |

All three sources are in C_6. The first two disprove extension of the
five-cell formula with an unchanged clock; the third is a positive
control. These finite counterexamples say nothing against a different,
suffix-dependent formula. The verified five-cell theorem remains valid
on its stated five-cell domain.

## 2. Inverse exchange has bounded explicit work

Write J=A L, where L adds one unit to the head, and
E(a,z)=J^a(0,z). Exchange acts bijectively on positive-head nonnegative
words of fixed width N and mass M. For an image x, its source head is

    a = first zero index in x,             if a zero exists;
      = N-1+x_(N-1),                      otherwise.    (1)

Indices start at zero. This first-zero behavior was already used in
the [mass-shell reflection analysis](mass-shell-reflections.md). It
also makes direct inversion cheap:

1. If x has a zero, apply exactly a inverse injections J^-1=L^-1 A^-1.
2. If all cells are positive, subtract x_(N-1) from the last cell in
   one operation, then apply exactly N-1 inverse injections.
3. The result is (0,z); return (a,z), with a from (1).

To prove the algorithm, one injection advances the first zero by one
position. Before that zero, each positive cell passes the added unit
and retains its occupancy. At the zero, the new singleton pulls its
successor, becoming positive and leaving a zero one cell to the right.
That new zero cannot move again during the same sweep. Starting with
(0,z), the first zero is therefore at position a after a<N injections,
and is at the last cell after N-1 injections. Every further injection
increments only that last cell. Equivalently, on an all-positive word,
one inverse injection decrements only the last cell. All prescribed
inverse injections have positive input heads; the last one clears it.
This proves both (1) and the inverse algorithm, including N=1.

The exact local-gate count is

    (N-1) min(a,N-1) <= (N-1)^2.                        (2)

With ordinary addition, subtraction and comparison, the bit cost is
O(N^2 log(M+2)), with O(N log(M+2)) working bits. There is no iteration
over a, M, or the number of omitted inverse injections. The older
mass-proportional `undo_exchange` remains a separate small-input
reference; tests compare the two. A further independent check uses
E^-1=B D with B(a,z)=(a,Dz), from the existing creation factorization.

## 3. The exact double-one first return

Let T be the head-one return on tails, and P the ordinary tail sweep.
For positive-head y, write Ay=(c,w), so c>=1. Two T steps give

    (1,y) -> (c+1,0,A w) -> (1,E(c,A^3 w)).             (3)

The first arrow has clock 2; the second has clock c+2. Indeed T=E P,
and peeling the first injection gives
E(c+1,0,z)=(1,E(c,A z)). Thus the induced map on y and its clock are

    G=E P^3 A,       w_G(y)=head(Ay)+4.                 (4)

This is the first positive return to two leading ones. The intermediate
head-one state has second coordinate c+1>=2; inside either head-one
excursion the physical head is greater than one.

Set y=E v, and F=P^3 A E=F_(3,1). Then

    G=E F E^-1,
    w_G(Ev)=head(Fv)+4
           =w_F(v)+head(Fv)-head(v),
    w_F(v)=head(v)+4.                                  (5)

The difference is an endpoint coboundary and telescopes around a full
cycle. Normalization by (1) costs polynomial work in width and binary
mass. This recovers the same family previously obtained from alternating
sections in [split-return-coupling.md](split-return-coupling.md); it does
not reduce the remaining number of F steps.

## 4. Exact phase and terminal-count transport

For v=(a,z), define the existing two-zero decoder

    Q(v)=(a+2,0,0,A^-1 z),       U(v)=(1,1,E v).

There is an exact, variable phase between these two sections:

    A^(a+1) Q(v)=U(v).                                  (6)

The head decreases by one for a+1 sweeps. In the tail, the first
injection takes (0,0,A^-1 z) to (1,0,z); the next a take it to
(1,E(a,z)). This proves (6) for every positive-head nonnegative v,
not just Catalan inputs.

Let eta(v) count terminal-one pre-states along the phase interval in
(6), and let V_Q,V_U count them along the corresponding section
excursions. Write v'=Fv. Splitting the same orbit interval in two ways
gives the exact integer identities

    w_U(v)=w_F(v)+(a'+1)-(a+1),
    V_Q(v)=V_U(v)+eta(v)-eta(v').                        (7)

Reducing the second identity modulo two transports parity; full-lap
counts agree because the endpoint corrections telescope. These are
indicators of terminal occupancy exactly one, not raw occupancies on
unrestricted mass shells.

All terms are available without a mass-sized replay. The existing
head-one helper computes V_U from the two excursions in (3). For eta,
put N=|v| and h=a+1. The tail of Q(v) has N+1 cells and starts with a
zero. After N injections its last coordinate is zero; later injections
increment that coordinate. Therefore

    eta(v)=sum_(0<=t<min(h,N)) [ (A^t Q(v))_last=1 ]
             + [h>N+1].                               (8)

Only O(N) explicit sweeps and the single possible late visit at t=N+1
are needed. The adapter returns endpoint, elapsed time, exact terminal
count and parity, with O(N^2 log(M+2)) bit work. This summarizes one
return and its phase; repeated returns still retain the old iteration
cost.

The eight dedicated tests compare inverse exchange against literal
inverse injection on all positive-head words through width six and
mass twelve; replay arbitrary-mass double-one first returns through
width five and mass eight; verify the two clock/count corrections on
every reduced Catalan state through width eight; and exercise 1001-bit
mass inputs with a bounded gate ledger.

The saved [joint audit](results/reflection-return.json) expands this to
116279 positive-head inverse-exchange inputs, 3002 arbitrary-mass first
returns and 6917 Catalan phase/count transports. Their literal return
checks use 88214 sweeps and 763512 gates, recorded separately from
construction. The observation corrections include nonzero values of
both signs; equality of uncorrected local counts is not assumed.

Five binary-mass controls, of up to 1002 bits and width 31, use 913
inverse-exchange gates and 530 gates for their double-one/phase summaries.
Their algebraic reference checks have a separate ledger. No enormous
orbit is replayed. The combined regression suite has 92 passing tests,
and all 17 audit source hashes verify. Reproduce the artifact with
`python reflection_return_audit.py`.
