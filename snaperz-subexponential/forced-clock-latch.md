# A steady-input embedding captures the hard clock in its final coordinate

**Result.** Append one cell and inject one unit at the right before every
inverse sweep. The appended coordinate eventually equals one plus the
original first-event wait. On every erodible Catalan input, the whole
driven trajectory eventually becomes a straight line: only its first
coordinate grows, and every other coordinate is fixed.

This supplies an exact embedding into a simpler eventual trajectory,
but **constructing its eventual constants already computes the original
scalar clock**. A small eventual description is not a fast constructor.
The literal constructor below takes at least that first waiting time.
There is no new subexponential count or impossibility result for general
arithmetic evaluation.

## 1. An exact clock latch

Let I be the inverse sweep on nonnegative words and define the externally
driven map

    K_d(x) = I_d(x + e_last).

This changes total mass by one per step; it is not the closed Catalan
dynamics. For any nonempty nonnegative word u, define

    tau_0(u) = min {t >= 0 : (I^t u)_last > 0},

with infinity when there is no such time. For b>=1 and every t>=0,

    (K_(|u|+1)^t(u || b))_last = b + min(t, tau_0(u)).       (1)

**Proof.** Write the current state as v||z with z positive. After the
external input the last inverse gate sees `(a,z+1)`, where a is the last
coordinate of v. If a=0 it is fixed, the appended cell increases by one,
and the prefix takes an ordinary inverse sweep. If a>0 the gate gives
`(a+1,z)`, so the appended cell stays fixed and the prefix takes

    T(v) = I(v + [v_last>0] e_last).

The positive-terminal set is absorbing under T. Indeed, if v_last>0,
the last inverse gate after that input leaves the terminal coordinate
either v_last or v_last+1; at width one positivity is immediate.
Before the first positive terminal, T agrees with I. Consequently the
appended cell increases exactly on the first tau_0(u) steps and is
constant thereafter. This also proves (1) for infinite waits.

The assertion is about the appended coordinate; the prefix need not
continue following I after the hit. A finite plateau certifies every
later value of this coordinate, not the whole future state.

## 2. The eventual form is explicit, but its constructor traverses the waits

Now let u be Catalan. At a finite first hit q, write I^q(u)=w||1. The
first q driven steps give

    K^q(u||b) = w || 1 || (b+q).

The final coordinate is now fixed. The remaining prefix evolves by
K on w||1. Repeat on the shorter Catalan word w. Time-zero hits are
allowed, so an existing trailing run of ones needs no elapsed sweeps.

Each removal preserves the previously proved erasure-core invariant c:
ordinary inverse sweeps and appending/removing a final one preserve c.
At any width greater than c, the ordinary cycle has a terminal-one
event; otherwise its whole width would be its surviving core. Thus
this process reaches width c and then stops removing cells. The residual
state s has an entirely zero-terminal inverse cycle.

Let S be the sum of all finite waits, f the frozen positive suffix, and
b_* the new capture-cell value (one after any removal, otherwise b).
For every t>=S the full state is exactly

    I_c^(t-S)(s) || (b_*+t-S) || f.                       (2)

The boundary after s is always inert. If c=0, interpret its inverse
cycle as the empty fixed point. Equation (2) is then a straight line.
If c>0, it is a periodic prefix, one growing coordinate, and a fixed
suffix. In particular the index of the growing coordinate equals c.

For erodible u of width n and b=1, let q_j be the successive first-hit
waits at active width j. In descending width order these are the waits
actually searched by the constructor. Then

    S = sum_(j=1..n) q_j,
    K^t(u||1) = (1+t-S, 1+q_1, ..., 1+q_n),  t>=S.        (3)

Here q_1=0. This is an encoding by inverse deletion gaps, comparable to
the existing [forward deletion-time coordinates](deletion-code-counting.md).
Its simplicity does not provide an algorithm for its gap values.

The reference [constructor](forced_clock_latch.py) traverses every q_j
and, when c>0, the residual cycle. Its exact sweep ledger is

    construction sweeps = S + residual_cycle_length,

where the residual term is zero for c=0. Thus it cannot speed up even
the first wait by changing coordinates. Evaluating an already supplied
form at a large time has a different cost from constructing that form.

## 3. Consequence for proposed steady-input shortcuts

For an erodible width-n input, tau_0(u)<=C_n-1: its ordinary inverse
cycle is finite, contains a terminal one, and has at most C_n states.
Taking T=C_n in (1) therefore gives

    tau_0(u) = (K^(C_n)(u||1))_last - 1.                  (4)

C_n and the driven values at this horizon have O(n) bits. A method that
computes just this final coordinate in exp(o(n)) total work, including
constructing its representation, would genuinely solve these scalar
waits. It cannot assume the frozen coordinate as precomputed input.

For a section target y ending in one, the positive first return is

    q(y) = 1 + tau_0(I(y)).                              (5)

Using tau_0(y) itself would incorrectly return zero. Thus the reduction
covers section fibre clocks as well as the normalized interior jobs.
It does not furnish the endpoint or bound the number of section visits
needed by the complete period/midpoint counter.

Constant forcing alone consequently supplies no easy input promise for
this inverse model. This is distinct from the proved guarded
[left-input forward formula](boundary-input-blocks.md), which has a
different direction and an explicit guard. There is no contradiction
between that formula and (4).

The useful next question would be an independently cheap way to obtain
the constants in (3), with the saved long clocks as tests. Simulating
until they stabilize, learning them from already traversed orbits, or
declaring the eventual affine form to be the embedding leaves the
original computational task inside its construction.
