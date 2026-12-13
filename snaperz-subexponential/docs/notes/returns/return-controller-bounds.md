# Controller states and variable return durations

Adding controller states does not cheaply repair every uniform return
model. With one common duration constant, a prime decrease in consecutive
canonical periods forces at least as many controller states as the larger
period. This is a theorem about a broad relaxed model, with an exact
optimizer for two supplied periods. It is not an exponential canonical
period bound or a proof against arbitrary recursive counting.

A concrete two-section extension of F_(31,435) also fails on the canonical
width-23 orbit: the same mode and reduced head have return durations 935
and 467. Thus this particular extension needs information from farther into
the suffix even when choosing its duration.

## 1. A sharp bound with one common constant

Fix a removed width R and permit **arbitrary permutations** on

    C_m x {0,...,K-1},

with root (R_m,0) and weight x[0]+c. The integer c is independent of both
the remaining dimension m and the controller mode. It must be nonnegative
because every step has positive duration. K and c may depend on R.

Let P=p_(R+1) and Q=p_(R+2). The singleton Catalan space C_1 leaves only
controller states. If its root cycle uses b modes, then

    P=b*d,  d=c+1,  1<=b<=K.

There are exactly two Catalan states in C_2, with heads two and one. Let
their numbers of occurrences on the controlled root cycle be s and z.
The root forces s>=1, and a permutation cannot repeat a state before
returning. Therefore

    Q=s*(d+1)+z*d,
    1<=s<=K,  0<=z<=K.

Conversely, every such integer solution defines permutations realizing
these two weighted periods. At dimension one, cycle modes 0,...,b-1. At
dimension two, cycle the s head-two states with modes 0,...,s-1 and then
the z head-one states with modes 0,...,z-1. Fix all remaining states.
Both designated roots have mode zero. This proves that the exact relaxed
minimum is

    min max(b,s,z),
    over b*d=P and s*(d+1)+z*d=Q, with b,d,s>=1 and z>=0.

No physical decoder or particular successor formula is assumed. The
construction proves sufficiency only for the relaxed two-width model;
it does not certify any physical reduction or any other dimension.

### Divisibility obstruction

If Q is a multiple of P, it is also a multiple of d. The equation for Q
then makes s a positive multiple of d. Hence d<=K, while b<=K, giving

    K^2 >= P.

This is a general period-relative bound, not a fit to measured growth.
For P=468,Q=936, the exact minimum is 26: take b=18,d=26,s=26,z=9.
Thus a one-bit or two-bit controller cannot extend the common-constant
model through removed width 17. The conclusion holds even if the two
successor permutations are otherwise unrestricted.

### Prime decrease obstruction

If P is prime and 2<=Q<=P, then **the exact minimum is K=P**.
Indeed b is either 1 or P. If b=1, then d=P and even the first step from
the dimension-two root costs P+1>Q, which is impossible. Thus b=P<=K.
For the matching construction take d=1,b=P,s=1,z=Q-2 and K=P.

The independently verified canonical periods give:

| Removed R | P | Q | Minimum K in this model |
|---:|---:|---:|---:|
| 17 | 468 | 936 | 26 |
| 20 | 1,874 | 940 | 937 |
| 28 | 11,279 | 4,702 | 11,279 |
| 34 | 201,661 | 37,586 | 201,661 |

Trial division through 106 and 449, respectively, certifies the two
primes. An explicit controller catalogue at a prime decrease costs at
least P entries, even if its construction is supplied for free. The
theorem does not assume or prove infinitely many prime decreases, or
exponential growth of their periods. Controllers with arithmetic or other
succinct representations are not charged as explicit catalogues here.

### Exact optimization without expanding a controller

For each b dividing P put d=P/b and r=s+z. Feasibility requires

    ceil(Q/(d+1)) <= r <= floor((Q-1)/d).

The required size is max(b,Q-r*d,r*(d+1)-Q). The last two terms are one
decreasing and one increasing affine function. Inspecting the two nearest
feasible integers to 2Q/(2d+1) therefore finds the minimum for this b.

The [implementation](../../../return_controller.py) searches b up to a stated cap.
If it finds a solution of size K within that cap, every better solution
also has b<=K, so the minimum is exact. Otherwise it reports only that
no model exists within the cap. The reported cycle counts provide a
succinct witness; no K-state graph is materialized.

## 2. Mode-dependent constants escape the two-period obstruction

The assumption of a **common** c is essential. If the duration is instead
head+c_mode, two modes can fit *any supplied* P>=1,Q>=2:

* For Q<=P, choose c_0=Q-2 and c_1=P-Q. Cycle both modes at dimension
  one, and fix the dimension-two root in mode zero.
* For Q=P+1, c_0=P-1 and fixed roots suffice.
* For Q>=P+2, choose c_0=P-1 and c_1=Q-P-2. Fix the dimension-one root;
  at dimension two cycle (head two,mode zero) and (head one,mode one).

All constants are nonnegative and the period sums are exactly P and Q.
For R=17 the two constants are 467 and 466, whereas requiring one common
constant needs at least 26 modes.

This is an explicit limitation of the lower bound. These constants encode
already supplied periods; the construction is not a counting algorithm.
Matching adjacent periods alone cannot validate the mode-dependent model.

## 3. An exact canonical test of a natural two-mode section

In the residual F_(31,435) system, consider two disjoint copies of C_m:

    U_0 = {(a+1,0,z)}, represented by (mode zero,(a,z));
    U_1 = {(1,x)},     represented by (mode one,x).

This is the natural enlargement of the one-zero section by the head-one
section. The ordinary exchange E swaps these sections, which motivates
testing them for the full family rather than inventing arbitrary phases.

The canonical C_7 family orbit, corresponding to physical width 23, is:

| Physical time | F-state | Mode |
|---:|---|---|
| 0 | (7,0,0,0,0,0,0) | 0 |
| 473 | (1,1,2,0,2,1,0) | 1 |
| 940 | (2,3,0,1,1,0,0) | outside |
| 1,408 | (1,1,1,2,0,2,0) | 1 |
| 1,875 | (7,0,0,0,0,0,0) | 0 |

Thus the union is not invariant under a single F step. Inducing the first
return to the union does not restore a duration depending only on mode,
head, and remaining width. Its two mode-one inputs have reduced states

    (1,2,0,2,1,0) and (1,1,2,0,2,0),

both of width six and head one, but durations 935 and 467. This disproves
**every** function w(mode,head,m) for this induced section, including
arbitrary mode-dependent constants or coefficients. These are actual
canonical states, not arbitrary suffix examples.

An independent literal replay of all 1,875 physical sweeps checks every
16-zero section visit and the tail normalization D_16. It confirms that
there are no additional section visits between the displayed times.
The result does not rule out a different encoding, more modes, or a
duration that examines the rest of the reduced state.

## 4. Decision and validation

Do not pursue a small phase catalogue while keeping the common duration
constant: the canonical arithmetic already forces large catalogues.
Do not promote the natural two-section enlargement above into a closed
return family. A successor needs an explicit rule for the varying duration
and the entire suffix action, plus a cost bound for computing that rule.
No such subexponential constructor is supplied here.

Eight tests compare the optimizer to exhaustive cycle-count choices for
1,770 small period pairs, verify the divisibility and prime-decrease bounds,
check 9,900 mode-dependent fits, and independently replay the canonical
two-section counterexample.

The [audit](../../../return_controller_audit.py) records exact relaxed minima for
all 38 removed widths R=1,...,38 using the previously replayed counts
through physical width 40. It freshly replays widths 18,19,21,22,29,30,35,36
to check every period and midpoint behind the displayed table. These
checks cost 282,699 physical sweeps, separately from the 1,875-sweep section
counterexample. No larger supplied measurements are used in these bounds.
The optimizer never materializes its potentially large controller; its
integer-search work and the family/normalization work are recorded in
[the raw results](../../../results/return-controller-bounds.json).

Run:

```sh
python3 -m unittest -v test_return_controller.py
python3 return_controller_audit.py > results/return-controller-bounds.json
```
