# Every finite cyclic clock occurs in Snaperz

**Theorem.** For every integer d>=2 there is an explicitly constructed
silent Catalan cycle of width at most 4d whose primitive period is a
multiple of d. All its occupancies remain at most five. Its compact
description uses O(log d) bits and is constructed in polynomial bit work,
without factoring d or following an orbit. Materializing the state costs
its width.

Consequently the adding machine in the
[subcritical bulk theorem](bulk-power.md#6-almost-every-orbit-closure-is-the-same-infinite-adding-machine)
is the **universal odometer**, addition by one on the full profinite
integers. This settles the missing prime-power question in that theorem.
Every root of unity actually occurs in the bulk point spectrum.

This is a connection between two previously proved finite families and
the renewal decomposition. Neither finite family is canonical, and this
result does not compute p_n or bound the cost of computing it.

## 1. The missing powers of three

The [two-packet return theorem](packet-return-counter.md#7-why-the-dependence-on-background-width-is-arithmetic)
already supplies the silent source

    Q_k = (B_(k,0)+e_0) || (1,0),       k>=4,

where B_(k,0) is the width-k primitive three-cycle background. Its two
section states have controllers (1,(1,0)) and (2,(0,0)), with first-return
clocks 3k-5 and 3k-4. Therefore its primitive ordinary period is

    per(Q_k)=6k-9.                                      (1)

For every a>=3 choose

    k_a=(3^a+9)/6,     width(Q_(k_a))=(3^a+21)/6.         (2)

The numerator is divisible by six, k_a>=6, and (1) gives primitive
period **exactly 3^a**. There is no extrapolation from measured periods.
For a=1 use B_(4,0), of period three. For a=2 use Q_6, of period 27,
which suffices to realize a factor of order nine.

The complete packet orbit has occupancy cap five. In the outbound
formula the head is at most h+2<=4 and the moving train contains twos.
The collision involves a packet of size at most two; after it the
background values are at most three plus that packet. The returning
packet keeps its mass until absorption at the head. Thus every phase
has occupancy at most five. Its terminal coordinate remains zero by
the packet theorem (both independent two-cell tails are fixed and the
collision tail is zero or (1,0)). These are ordinary sweep periods.

## 2. A witness for any modulus, without factorization

Write d=3^a u by repeated division by three, with 3 not dividing u.
Use at most two independent silent blocks:

* If u>1, take the [cap-four wave](bounded-four-waves.md) with period
  p=u when u=1 mod 3, and p=2u otherwise. Replace p=4 by p=16.
  Then p>=7, p=1 mod 3, and its width is (p+8)/3. Its period is a
  multiple of u. This is the existing non-three-part construction.
* If a=1, use B_(4,0). If a>=2, use Q_k with
  v=max(3^a,27) and k=(v+9)/6. Its period is v, a multiple of 3^a.
  If a=0, no additional block is needed.

Concatenate the selected blocks. Each block's last coordinate is zero
at every phase, so the boundary gates are idle. The primitive period
is exactly the least common multiple of the block periods, and is
therefore divisible by d. The phase map A^t x -> t mod d is well-defined
on this cycle and advances by one. This is the asserted finite cyclic
factor; it does **not** claim that every integer is itself a primitive
Snaperz period.

For the width bound, the wave has width at most 4u (including u=2,4).
The three-part block has width at most 4*3^a. If both occur, u>=2 and
3^a>=3, so u+3^a<=u*3^a=d. If only one occurs its bound is already
4d. The cap is at most five and silence survives concatenation.
For d=1 the empty word is a harmless period-one convention.

[universal_clock.py](universal_clock.py) implements the compact constructor
and reports its proved primitive period. It does not simulate the source.
The same construction applied to each supplied permutation cycle length
embeds the permutation's order as a divisor of a Snaperz period with
total width at most four times its degree. Unlike the older wave-only
construction, no power of three is dropped. This is a cyclic-clock
embedding, not a simulation of arbitrary permutations on labelled inputs.

## 3. Identifying the infinite adding machine

Let L_n be the least common multiple of all primitive Catalan periods
through width n. The finite witness gives the quantitative cofinality

    d divides L_(4d),       d>=1.                        (3)

The prior bulk theorem, at each geometric parameter 0<q<1/2, identifies
almost every orbit closure with G=lim Z/L_n Z, with time acting by
addition of one. Equation (3) now gives

    G is isomorphic to Z-hat = lim_(d under divisibility) Z/dZ.

Here is a direct proof. For every d choose n with d dividing L_n and
reduce the n-th coordinate of an element of G modulo d. Compatibility
makes this independent of n. Conversely a compatible residue system for
all d restricts to the moduli L_n. These constructions are continuous
inverse group maps and preserve addition of one. Thus the identification
does not need a classification theorem for odometers.

The standard name and prime-power description are given, for example,
in [Kerr and Li, section 4](https://www.cambridge.org/core/journals/ergodic-theory-and-dynamical-systems/article/entropy-virtual-abelianness-and-shannon-orbit-equivalence/6DB8BF5DA8EA4C8D197D544A68A740BA).
In that terminology the supernatural order is the product of p^infinity
over **all** primes p. Previously the cap-four waves already supplied
every prime except three; (2) supplies the missing unbounded exponents.

## 4. Exact bulk point spectrum

The existing bulk proof shows that roots-of-unity eigenfunctions span
L^2. We now show that none of those eigenvalues is missing.

Fix d and a witness x of primitive period P divisible by d. Consider
the invariant event E that cell -1 is a record separator and the next
renewal block is on x's cycle. This event has positive probability:
each specified width-N Catalan phase has separator block probability
(1-q)[q(1-q)]^N, and the separator intensity is positive. On E the
block has a unique phase t modulo P, measured in the inverse-sweep
direction. Let zeta be any d-th root of unity, and set

    f=zeta^t on E,       f=0 outside E.

Then f is measurable, nonzero in L^2, and f(I y)=zeta*f(y). The phase
is well-defined because zeta^P=1. Combined with the earlier spanning
result, the point eigenvalues are **exactly all roots of unity**.
The full spectral support is their closure, the unit circle; this
statement about eigenvalues does not say that the operator's spectrum
is a nonclosed countable set.

The geometric bulk system is still nonergodic: its renewal geometry is
invariant. Each typical orbit closure is the universal odometer, but
the entire stationary probability space is not asserted to be a single
ergodic odometer. The claims here exclude q=0 and do not apply at or
above density one.

## 5. A finite-width consequence and the remaining counting problem

If O_n denotes the order of A_n as a permutation of the entire Catalan
state space, then

    lcm(1,...,floor(n/4)) divides O_n.                    (4)

Indeed, pad each width-at-most-4d silent witness to width n by an
all-one Catalan suffix. Its boundary remains idle, so its new period
is a multiple of the original period, hence of d. Equation (4) concerns
the order of the whole permutation, not the period of its root.

The result supplies explicit modular clocks and resolves the bulk group
and eigenvalue questions. It leaves both canonical membership and the
long canonical return clocks untouched. Any future use for counting
must provide the actual coupling to those canonical computations.

## 6. Verification

Six dedicated tests check complete primitive cycles for every modulus
1..100, exact three-power periods, independent product boundaries,
all-one padding, invalid inputs and huge compact descriptions. All
35 tests with the packet, wave and bulk suites pass.

The [independent audit](results/universal-odometer.json) checks every
modulus 1..256, the exact periods 3^3 through 3^7, and four permutation
products. These 265 complete cycles require 73080 reference sweeps and
5045978 reference gates. Each returns first at its claimed period,
remains silent, and respects occupancy cap five. This reference work
is separate from the compact constructor, which uses no source sweeps.

Three compact controls reach a 4585-bit requested modulus and a
2997-bit physical width without materializing a source. The independent
packet counter verifies each three-part period in two controller returns,
using seven shorter sweeps and five gates. Eight source hashes are saved.
These checks validate the constructors; the all-modulus and infinite-bulk
claims follow from the proofs above.

Run from this project directory:

    python -m unittest test_universal_clock test_packet_return_counter test_bounded_four_wave test_bulk_power test_bulk_renewal test_bulk_stationary -q
    python universal_clock_audit.py
