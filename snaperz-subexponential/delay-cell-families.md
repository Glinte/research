# Exact delay-cell insertion and a counterexample to silent square capacity

**The proposed silent-mass bound floor(w^2/4) is false.** The width-thirteen
state

    (9,0,7,8,8,1,6,1,1,1,0,1,0)

has mass 43 and primitive period nine, and its terminal occupancy is zero
throughout. Since floor(13^2/4)=42, this disproves that conjecture. The
[terminal-cap maximum principle](terminal-cap-maximum.md) and its proved
triangular mass bound remain valid.

The example belongs to an explicit family of silent nine-cycles of every
width w>=10, with mass 7w-48. More generally, the following insertion law
passes a particular periodic boundary signal through any number of cells.
It preserves the temporal clock and shifts the receiver's phase exactly.
This is an exact spatial transformation under a supplied signal promise;
it does not supply a canonical counting algorithm.

## 1. A cell that delays the signal by one tick

Fix an integer d>=1 and put p=d+2. All times below are modulo p. Define
the incoming flux f and cell occupancy h by

    f = (-d, 1^d, 0),
    h = ( d, 0, (d+1)^d).                                  (1)

The boundary requires the receiving head to equal d at phase zero, so
the negative input clears it. There are no other incoming requirements.

**Delay lemma.** A cell with occupancy h(t), receiving f(t), outputs
f(t-1) and has new occupancy h(t+1). Its only requirement on its right
neighbour is occupancy d at phase one.

At phase zero its effective occupancy is d-d=0, so it stays zero and
outputs zero. At phase one its effective occupancy is one; pulling the
required right occupancy d gives d+1 and output -d. At phases two
through d its effective occupancy is d+2 and it forwards one. At the
last phase it receives zero, forwards one, and drops from d+1 to d.
These are exactly the claimed output word and next occupancies.

Thus the entire outgoing frontier, including the head requirement, is
the incoming frontier shifted by one tick. Repeating cells with profiles
h(t), h(t-1), ..., h(t-k+1) gives a delay of k modulo p. This is a local
identity at every phase, not an empirical equality of orbit periods.

At d=1 this recovers the phase-shifted period-three background used in
earlier bounded-three and wave work. The new statement is the uniform
amplitude-d insertion identity, together with the capacity application.
It does not identify the whole system with ordinary whirling or another
standard permutation action.

## 2. Closing the signal with a head and a receiver

The two-cell head

    H(t) = (p-t, 0 if t=0 else p-1)                       (2)

produces exactly the frontier (1). For t<p-1 its first cell sends one
right; at t=p-1 it pulls the second cell's p-1 units back. The second
cell pulls d from its right at phase zero, forwards one at phases
one through d, and becomes zero at the last phase. These equations
also recover the next head H(t+1).

Supply a nonempty receiver trajectory Q(0),...,Q(p-1) such that:

* Q(0)'s head is d;
* adding f(t) to its head and performing its internal ordinary sweep
  sends Q(t) to Q(t+1);
* Q(p)=Q(0).

No extra right-boundary gate is performed. The receiver may be the
actual terminal block, or a block whose external right gate is separately
known to act trivially. Its construction is not free: the implementation
verifies all p receiver sweeps under an explicit budget.

**Insertion theorem.** For every k>=0, the ordinary blockless states

    X_k(t) = H(t) || (h(t-j))_(j=0..k-1) || Q(t-k)        (3)

satisfy A X_k(t)=X_k(t+1). Their primitive period is exactly p, since
the first coordinate takes p distinct values. Their width and mass are

    width(X_k) = 2+k+width(Q),
    mass(X_k)  = mass(X_0)+kd.                            (4)

The dynamics follows by applying the delay lemma successively and then
the receiver equations. To prove the mass formula directly, let M(t)
be the receiver's mass. Then M(t+1)-M(t)=f(t), and

    h(t) = d+f(t-1) = d+M(t)-M(t-1).

The sum over inserted cells telescopes to kd+M(t)-M(t-k). Adding the
head and shifted receiver proves (4).

Equation (3) gives exact arbitrary-time coordinates using modular
arithmetic. Explicit expansion costs linear work in the output width.
Terminal-one counts over any interval come from the periodic observation
[Q(t-k)_last=1], using a prefix sum for one receiver period and division
by p. In particular terminal-one parity is retained. The width may be
supplied in binary if only coordinates and aggregate counts are wanted.

Compiling a width-r receiver costs p sweeps and O(pr) coordinate work,
plus integer arithmetic. It does not replay k cells over those p sweeps.
This removes an arbitrarily long spatial middle under the exact boundary
promise; it does not establish that such a middle occurs in a canonical
return or that the relevant canonical boundary has period p.

## 3. The nine-period receiver and the capacity counterexample

Take d=7, p=9 and this width-eight receiver:

| Phase | Q(t) |
| --- | --- |
| 0 | 7,0,2,0,3,0,1,0 |
| 1 | 0,0,1,4,0,0,1,0 |
| 2 | 1,0,5,0,0,0,1,0 |
| 3 | 1,6,0,0,0,0,1,0 |
| 4 | 1,6,1,0,0,0,1,0 |
| 5 | 1,6,1,1,0,0,1,0 |
| 6 | 1,6,1,1,1,0,1,0 |
| 7 | 1,6,1,1,1,2,0,0 |
| 8 | 1,6,1,1,1,2,1,0 |

The nine forced sweeps verify the receiver conditions, and every terminal
coordinate is zero. Equation (3) therefore gives a silent primitive
nine-cycle at width 10+k and mass 22+7k. At k=3 its phase-zero state is
the width-thirteen counterexample above. Widths fourteen and fifteen
also exceed the proposed square capacity, with masses fifty and
fifty-seven respectively.

This is a lower-bound family, not a formula for the maximum silent mass.
The old census through width nine was correct but did not justify an
all-width conjecture. No replacement sharp capacity is claimed here.
The maximum-principle note now also proves the modest upper bound
1+(w-1)(w-2)/2, using a phase when the first occupied cell equals one.

## 4. Discovery, implementation, and scope

The counterexample was found with the existing fixed-period temporal
transfer graph. Replace its counting operations by maximum and addition,
weighting each column by its time-zero occupancy. After w-1 columns,
accept a frontier compatible with an appended all-zero terminal cell.
No Catalan height constraint is imposed: mass is arbitrary in this
capacity question. The resulting path reconstructs the counterexample.
That search is a discovery method, not part of the insertion theorem's
constructor or a new subexponential transfer algorithm.

The implementation is [delay_cell_families.py](delay_cell_families.py),
with [eight tests](test_delay_cell_families.py). They check the local
identity, full literal family cycles, the capacity counterexample,
arbitrary-time coordinates at enormous width, nonsilent receiver
observations, and invalid inputs or exhausted construction budgets.

There is a uniform exclusion for the **complete constructed cycles**.
Their head is at most p, whereas their total mass is at least p+d>p:
at phase zero H has mass p and the receiver has head d. Inserted cells
only increase the mass by kd. Thus the head can never hold all the
mass, and the cycle cannot contain a canonical root. Appending an inert
zero tail to make a Catalan state does not change that conclusion.

There is a stronger exclusion when at least one delay cell follows H:
**even a finite occurrence of this leading three-cell pattern is absent
from every canonical trajectory.** The established
[three-cell invariant chi](round38.md#3-the-first-three-coordinate-projection)
is one in the following cases:

    a=1, b>=2, c>0; or a>=3, b=0, c>0; or a>=2, b>=2.

For H(t)||h(t), phase zero gives (p,0,d), phases one through p-2 have
a>=2 and b=p-1>=2, and the last phase gives (1,p-1,p-1). All have chi=1,
whereas the canonical root has chi=0. This uses an existing invariant;
it is not a new invariant or a lower bound on canonical counting.

A canonical application would therefore need an **internal** delay
region driven by a different prefix, with the boundary signal certified
for the intended interval without replaying it. Enlarging this complete
receiver catalogue, or placing this head at the canonical left boundary,
cannot supply that application. The main counting objective remains open.

## 5. Pulse normalization, and the six-step head test

The delay identity extends to a pulse with a longer idle run. Let d>=1,
q>=1, P=d+q+1 and supply input (-d,1^d,0^q), requiring head d at phase
zero. A single cell can have the profile

    x(0)=d, x(1)=0,
    x(t)=P-1                 for 2<=t<=d+1,
    x(t)=P+d-t               for d+2<=t<=P-1.             (5)

Its outgoing flux is (0,-(P-2),1^(P-2)), with the only next-head
requirement P-2 at phase one. This is the standard dense delay frontier
of amplitude P-2 shifted by one tick. At phase zero the cell clears;
at phase one it pulls P-2; while the unit inputs continue its occupancy
stays P-1; during the idle run it decreases by one per tick, returning
to d. These cases prove the local identity. The q=1 case is the earlier
delay cell. Extra requirements imposed by an upstream physical prefix
must still be checked.

This covers the six-step input of the earlier native cap-five head:
after rotating its drain to phase zero, the input is (-2,1,1,0,0,0).
The normalizer profile is (2,0,5,5,4,3). Placing it after the displayed
three-cell head would give these leading four-cell phases:

    1135, 2025, 1304, 4003, 3102, 2130.

Every one has the known invariant eta=1, whereas the canonical root has
eta=0; see the [four-cell formula](cubic-boolean-invariants.md#2-the-uniform-conserved-bit).
Thus this particular head replacement cannot put the delay mechanism
at the canonical left boundary, even for a finite interval. This is a
second concrete application check using existing invariants, not a new
filter search or an exclusion of arbitrary internal pulse regions.

## 6. Reproducible verification

```sh
python -m unittest test_delay_cell_families test_terminal_cap_blocks -v
python delay_cell_audit.py
python terminal_cap_audit.py
```

The [independent scalar audit](results/delay-cell-families.json) checks
5,250 local phases and leading colors across amplitudes one through one hundred, all nine
phases at 129 inserted lengths, and 96 nonsilent observation controls.
It independently reconstructs initial states from the spatial pattern,
checks a symbolic width exceeding 10^100, and reproduces the finite
maximum-weight transfer certificate at period nine and width thirteen.
That transfer has 4,055 frontiers and 4,647 weighted edges. Its search
cost is separate from the nine-sweep, 63-gate receiver constructor;
the counters do not claim to instrument failed temporal-walk branches.
The pulse-normalization extension checks 8,800 local phases and all six
four-cell invariant exclusions independently of any long source orbit.
