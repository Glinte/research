# A periodic prefix can hide an arbitrary canonical tail

**Result:** no exact full-state period decoder based only on a fixed
prefix's entire time history works uniformly on Catalan states. This
includes a head-only verifier even when the supplied history is known
to be physically realizable. The hidden suffix can be an original
canonical Snaperz instance of arbitrary width.

This is an information obstruction to an interface, not a computational
lower bound for the canonical root problem. The canonical orbit avoids
the invariant family used in the proof. A head-history separation theorem
for canonical phases therefore remains possible, but it cannot follow
from a separation claim on the whole Catalan domain.

## 1. A four-cell autonomous prefix

Let

    P_0=(1,2,1,0),  P_1=(3,0,1,0),  P_2=(2,2,0,0).

Direct application of the physical gates gives A_4(P_i)=P_(i+1 mod 3).
Each state is Catalan, has mass four, and has final coordinate zero.
Consequently, for any nonnegative suffix z,

    A_(4+m)(P_i || z) = P_(i+1 mod 3) || A_m(z).       (1)

All internal prefix gates execute first. The boundary gate then sees
left input zero and does nothing, after which the suffix executes exactly
its ordinary sweep. This proves (1) for arbitrary suffix length and state,
without simulation over a proposed period.

If z is Catalan of mass m, concatenation is Catalan of mass 4+m.
Iteration of (1) gives the exact product dynamics. In particular, if z
has primitive period q, the full state has primitive period lcm(3,q),
while its entire first-four-cell history has primitive period three.

## 2. Any fixed observed prefix can be insulated

Repeat P_0 b times and append z. Every boundary between copies remains
inactive, so for all t>=0,

    A_(4b+m)^t(P_0^b || z) = P_(t mod 3)^b || A_m^t(z). (2)

All C_m possible Catalan suffixes give the same history on the first 4b
cells. Thus the observation fibre has C_m states. Choosing
b=ceil(k/4) makes the first k cells independent of the suffix for
arbitrarily long observation, not merely for a bounded window.

The full period is not a function of these observations and total width.
Already at width eight, P_0||P_0 has period three while
P_0||(4,0,0,0) has period six; their first four cells agree forever.
Both histories are actual trajectories, so a realizability check does
not remove this ambiguity.

The discrepancy is unbounded. Take m divisible by four. The tail
P_0^(m/4) gives full period three, whereas the tail R_m gives
lcm(3,p_m). Since the root head decreases from m to one before it can
return, p_m>=m. Thus the ratio is at least m/3, with no assumption of
exponential canonical period growth. The latter embedded family contains
the full canonical tail dynamics; its constant head history does not
make that dynamics easy to count.

This excludes exact period decoding from (width, observed prefix history),
and uniform constant-factor approximation from the same information.
It does not exclude a summary retaining additional suffix data, an
algorithm that receives the full state and uses it, or a separate theorem
restricted to the canonical root orbit. An explicitly injective state
refinement of this fibre needs at least C_m values; this statement does
not impose C_m storage on arithmetic representations of those values.

## 3. Why the canonical restriction is substantive

A canonical root orbit cannot enter any state P_i||z with a nonempty
suffix. Such a state stays in the product family forever, and its first
coordinate is always at most three. It can never return to R_(4+m),
whose head is 4+m. This contradicts membership in the root's finite
permutation cycle. The same argument applies to repeated copies.

Therefore the product construction must not be presented as a canonical
grammar-size lower bound or as evidence that canonical head phases can
agree forever. The unique root head already ensures that two different
canonical phases eventually separate. The missing issue is how long
that can take, and how many distinct short factors occur.

## 4. Exact separation diagnostics

[head_observation.py](head_observation.py) computes the smallest separating
window of a supplied primitive cyclic word using exact doubling ranks.
It returns two phases agreeing for one fewer symbols, so both the upper
bound and a sharp lower-bound witness can be checked. The algorithm takes
O(N log N) dictionary operations and storage for supplied word length N;
it is not a constructor for that word from physical width.

For the residual F_(31,435) word U, a matching block of k symbols gives
exactly sum_(j<k)(u_j+466) matching physical head values, by the previously
certified reset-template identity. This supplies a physical-time witness,
not the maximum over all possible physical starting times.

Seven focused tests check the product identity on every Catalan suffix
through width eight, root-tail product periods through width thirteen,
the different-period example, exact factor separation against every pair
in small supplied words, and weighted access against expanded head values.

```sh
python3 -m unittest -v test_head_observation.py
```
