# Exact eight-cell passages to two small coordinates

For the eight-cell state H(a,b,c,d)=(1,1,1,1,a,b,c,d), a>=1 and b,c,d>=0,
there is now a polynomial-bit algorithm that either counts a complete
primitive cycle outside a specified core, or reaches that core exactly.
It also computes every positive first return from the core to itself in
polynomial time in log(M+2), where M=a+b+c+d+4.

Both algorithms retain endpoint, elapsed time, terminal-one count,
head-one return count and H return count. The construction has no
mass-dependent simulation cap. A full period counter on the core has
not yet been constructed.

Implementation: [eight_prefix_four_controller.py](eight_prefix_four_controller.py).

The default threshold remains 64 for the formulas below. The same 43
unbounded rules are now certified with all three free source coordinates
at least 16. Both counters accept `bound=16`, defining the smaller core
by two coordinates below 16. The guarded-lap proof is unchanged: a second
coordinate dropping below the selected threshold ends the passage. An
additional 1161 ordinary passage/cycle controls check this smaller core.

```python
from eight_prefix_four_controller import count_until_core, first_core_return

answer = count_until_core(3, 100, 100, 100)
assert answer['event'] == 'exit'
assert answer['elapsed'] == 1268
assert answer['endpoint'] == (1,1,1,1,3,140,100,60)

edge = first_core_return(94, 104, 9, 56)
assert edge['event'] == 'return'
```

## 1. Interior and core

The [all-width H return](prefix-four-return.md) preserves positive suffix
heads. On the unbounded interior

    I={a>=10,b>=16,c>=16,d>=2},

its exact formula is

    (a,b,c,d) -> (b-6,c,d+14,a-8),
    clock = a+7, terminal-one count = 1, head-one returns = 4.   (1)

The coordinates (a,b-6,c-6,d+8) rotate left. Thus I is a union of closed
cycles. Their primitive H periods are the least rotation periods of
these four-coordinate words, so are 1,2 or 4. Summing a+7 on that least
rotation orbit gives the primitive ordinary period.

Let E be the complement of I among positive-headed suffixes. First-H
returns are a permutation on a finite mass shell, so E is invariant too.
Define

    K={x in E: at least two coordinates of x are below 64}.

An initial I source is counted directly. An initial K source gives an
exact time-zero exit from count_until_core. Every other source has
exactly one coordinate below 64. That coordinate must lie below its
corresponding interior threshold (10,16,16,2).

## 2. A finite unbounded controller

A control mode records the position and value of that unique small
coordinate. There are

    (10-1)+16+16+2 = 43

modes; a=0 belongs to a different invariant component and is excluded
from this implementation's domain.

For each mode, fix its small value and let the other three coordinates
range independently over [64,infinity). The exact symbolic verifier
executes four head-one returns, excludes an earlier H visit, and retains
all ordinary terminal observations. Each source is one unbounded affine
piece. Its endpoint has exactly one small constant and a permutation of
the three large source coordinates plus constant offsets. Its clock is
affine and its terminal count constant.

The resulting small-mode map is itself a permutation of the 43 modes.
Tracking the permutation of the three large variables gives at most
43*6=258 lifted modes. The complete finite table has a stronger property:
every lifted route is already cyclic, with length at most twelve.

After one lifted lap the endpoint is x+Delta. The small coordinate has
zero displacement and sum(Delta)=0. Thirty-one source modes have Delta=0;
twelve have nonzero displacements, transferring 8,10 or 20 units between
two coordinates. This classification is calculated from the exact
unbounded rules, not inferred from sampled trajectories.

The 43 source rules require 172 symbolic pre-states. Four more certify
(1). A separate four-state certificate verifies the unbounded core-entry
family used in the binary controls below.

## 3. Summing a translated controller lap

Every intermediate large coordinate in a lifted lap is x_i+c. At the
k-th repetition it is x_i+c+k Delta_i. All intermediate H endpoints must
remain at least 64 in those coordinates. These affine guard inequalities
give the largest number r of complete safe laps by integer division.
The endpoint after r laps remains outside K; the next lap reaches K
within at most twelve explicitly computed H steps.

If a lap clock is A+B k at repetition k, its exact accumulated clock is

    r A + B r(r-1)/2.                                    (2)

Terminal observations and return counts multiply by r. The endpoint is
x+r Delta. Positive or zero displacement coordinates are also checked
on the first lap: skipping a lap that already violates a guard would
miss an earlier K visit.

A nonzero mass-preserving Delta has a negative component, so it must
eventually leave the guard region. It cannot contain a hidden closed
point orbit: any point return, repeated through the finite coordinate
permutation, would force the resulting translation to fix that point.

When Delta=0, replaying at most one lifted lap either reaches K or finds
the first actual return to the query. The latter check matters because
equal large coordinates can make the point period shorter than the
symbolic permutation period. First-H minimality then gives a primitive
ordinary cycle.

Construction uses a fixed finite table. The arithmetic in (2), guard
division and final partial lap uses O(log(M+2))-bit parameters and an
output clock of O(M^2). This proves polynomial bit cost, including cold
certificate and controller construction, for the full count-or-exit
algorithm.

## 4. Positive first returns on K

For x in K, compute one positive H return, then apply count_until_core
to its endpoint. If the endpoint is already in K, that continuation
has time zero. Otherwise the controller gives its first K arrival.

The continuation cannot be a complete cycle avoiding K. The original H
return is a permutation, so a K state cannot enter a disjoint cycle.
It also cannot enter I, which is an invariant union of cycles. Therefore
this construction always gives a positive first K return. Clocks and
observations add exactly, and the total bit cost remains polynomial.

This supplies the actual smaller weighted return problem needed for a
future interval counter. At fixed mass, K has only O(M) states, since
two bounded coordinates leave two coordinates with a fixed sum. Merely
iterating all K returns would still be linear in that section size;
the section must be compiled and summed to obtain a complete binary-mass
period algorithm.

## 5. Explicit long passages

For b>=68,c>=78,d>=64, the three-H lap from (3,b,c,d) has states

    (3,b,c,d)
      -> (c-6,d+4,9,b-4)
      -> (d-2,9,b+10,c-14)
      -> (3,b+10,c,d-10).

Its clocks are b+11,c+1,d+5, totaling M+10, and its terminal counts
are 2,1,1. Put q=floor((d-64)/10), delta=(d-64) mod 10,
b'=b+10q, d'=64+delta. There are q safe complete laps.

If delta is 0 or 1, the first K arrival is after two more H steps:

    endpoint = (d'-2,9,b'+10,c-14),
    clock = q(M+10)+b'+c+12,
    terminal count = 4q+3, H returns = 3q+2.

For delta=2,...,9, it is after three more steps:

    endpoint = (3,b'+10,c,d'-10),
    clock = (q+1)(M+10),
    terminal count = 4(q+1), H returns = 3(q+1).

Taking d=64+delta+10*2^1000 gives a 2004-bit first-arrival clock while
requiring just two or three explicit controller steps after the sum.
The ten residue cases all agree with these formulas.

There are equally long positive K returns. From (94,d+4,9,56), d>=74,
two H steps reach (3,70,100,d-10), with clock d+106 and terminal count
two. The intervening H endpoints are outside K. An unbounded symbolic
entrance certificate and the formulas above give the full first K return.
All ten binary residue cases are checked; these are formulas and exact
arithmetic checks, not ordinary replays of enormous trajectories.

## 6. Verification and next construction

The [audit](results/eight-prefix-four-controller.json) includes 1161
ordinary first-core/cycle controls across every control mode, 43 binary
native-rule controls, 43 complete numerical controller replays, 160
ordinary checks of the three-phase formula, and 100 ordinary positive
core returns. Together with five bulk/core boundary cases, the ordinary
checks use 473891 sweeps and 3317237 gates. The 1161 main controls contain
73 full cycles and 1088 first-core exits. Twenty-three related tests pass.

The remaining construction is a finite interval model for the first K
return. The only drift divisions are by 8,10,20, so source residue classes
modulo 40 are a natural starting point. Fixing two small coordinates and
the mass leaves one free coordinate. Its first H step, controller guards,
summed clocks and destination chart must all be compiled on entire
intervals, including the final partial lap.

A preliminary symbolic expansion of the unrestricted positive H source
at width eight produces 1935 terminal boxes. That is a starting point
for this compiler, not yet a checked complete first-K interval partition.
No complete eight-cell counter or growing-width subexponential algorithm
is claimed here.

```sh
python eight_prefix_four_audit.py
python -m unittest test_eight_prefix_four test_prefix_four_return \
  test_double_one_return test_seven_prefix_four -q
```
