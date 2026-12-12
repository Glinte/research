# Every pair marginal can be stationary while the canonical count is wrong

**Theorem.** For every width n=16q+r with q>=1 and r in {0,1,2}, there
are two false occupation measures supported entirely on the true
canonical orbit O_n. Both give the root weight one and satisfy
stationarity for **every function of any one or two coordinates**, with
no restriction on the distance between those coordinates:

    sum_x mu(x) f(A_n x) = sum_x mu(x) f(x).              (1)

The first measure has integer weights in {0,1,2} and total p_n-36.
The second has rational weights in [0,1] and total

    p_n - 91544/287.                                    (2)

A rescaling of the second keeps every canonical weight strictly positive
and at most one, gives the **integer total p_n-316**, and preserves the
correct terminal parity. Thus merely requiring integral aggregate outputs
does not repair the bounded fractional formulation.

Thus pair-marginal stationarity cannot compute the exact canonical
period by minimum occupation mass, even with perfect restriction to
canonical states. This rules out both an unbounded nonnegative integer
count formulation and its bounded fractional relaxation at infinitely
many widths. It also excludes an exact phase potential that is a sum
of arbitrary pairwise functions on these widths.

The theorem concerns equality of input and output marginals under mu,
not agreement with the unknown marginal counts of the actual orbit.
It does not rule out an exact Boolean membership predicate, direct set
cardinality, Boolean 0/1 occupation constraints, or higher-order
compatibility constraints. The general subexponential algorithm remains
unknown. The all-width proof uses a finite exact certificate followed by
a block-repetition identity; it does not extrapolate solver output.

**Later phase-charge extension:** the
[prefix-aware pair theorem](pair-charge-clock-obstruction.md) combines
this cube with a twelve-state trade to obtain a time moment of four.
Both trades also cancel pair observations augmented with prefix mass,
because the underlying blocks have fixed mass. The resulting phase
constraint holds in every abelian group and restricts nonlinear rotor
data codes with autonomous clocks. It does not establish Boolean
occupation failure when restricted to the canonical orbit.

**Follow-up:** the [Boolean arc-exchange theorem](boolean-pair-obstruction.md)
separately rejects Boolean pair-balance counting on the full Catalan
domain at infinitely many widths, and on the erodible domain at width
fourteen. Those sets include noncanonical states. The [canonical-only construction](canonical-trade.md)
separately refutes Boolean pair stationarity on O_28 itself,
including the exact terminal count.

## 1. A stronger occupation-count relaxation

The preceding [prefix-flow result](prefix-flow-obstruction.md) leaves
open constraints observing distant cells. Consider nonnegative weights
mu(x), root normalization mu(R_n)=1, and (1) for all indicators

    f(x)=1[x_i=a],
    f(x)=1[x_i=a and x_j=b],       i<j.

These indicators span every function of at most two coordinates, so
allowing arbitrary nonlinear tables f_ij does not strengthen (1).
Minimize sum_x mu(x). One may also impose mu(x)<=1, or require integer
weights without that upper bound. The domain may be all C_n, the
erodible set E_n, any intervening promise domain containing O_n, or even
O_n itself.

The actual canonical occupation mu=1 on O_n is feasible with mass p_n.
The theorem gives strictly cheaper feasible alternatives on O_n itself.
The failure is therefore not caused by accidentally including unrelated
cycles or nonerodible states. The weights form an actual joint measure
on full states; they are not merely incompatible proposed pair marginals.
What is lost is full-state stationarity.

If the canonical set were already supplied in a directly countable
representation, one would simply count its elements once. That valid
route is not the relaxation being ruled out here.

## 2. Turning a signed state trade into false occupation weights

Write the canonical cycle as x_t=A_n^t R_n, 0<=t<p_n. Suppose signed
numbers delta_t have total zero and annihilate every required observable:

    sum_t delta_t f(x_t)=0.                              (3)

Choose weights satisfying

    mu_(t-1)-mu_t=delta_t,                               (4)

with indices modulo p_n. Summation by parts gives

    sum_t mu_t [f(x_(t+1))-f(x_t)]
      = sum_t delta_t f(x_t)=0.                          (5)

The difficulty is obtaining nonnegative weights, root normalization,
and a mass different from p_n. Our deltas are supported in a short
interval after the all-one state, which occurs at phase n-1. Let s be
time measured from all ones, and let d_s be integer signed changes with
sum zero. Set

    S_s=sum_(u<=s) d_u,
    mu_(n-1+s)=1-S_s/D,                                 (6)

and keep weight one elsewhere on O_n and zero outside it. The changes
in (4) are d_s/D. The profile returns to one after its finite support.
The total mass removed is

    sum_s S_s/D = -sum_s s d_s/D.                       (7)

Our selected states are distinct, avoid the root, and occur before any
return to it. Thus (6) defines a genuine measure on states and preserves
mu(R_n)=1, not just a formal weighting of a possibly repeated history.

## 3. The eight-state integer certificate

Start with width sixteen. Let B_s=A_16^s(1^16). The following eight
states are all on that canonical history and form a three-dimensional
Cartesian cube, with bits a,b,c choosing these blocks:

| Block | Choice 0 | Choice 1 |
|---|---|---|
| U_a, length 5 | (2,0,2,0,2) | (2,0,4,0,0) |
| V_b, length 6 | (1,1,0,2,3,1) | (1,1,0,4,0,2) |
| W_c, length 5 | (0,2,0,0,0) | (1,1,0,0,0) |

The exact times and signs are:

| abc | Time s for the concatenated blocks | d_s=(-1)^(a+b+c) |
|---|---:|---:|
| 000 | 379 | +1 |
| 001 | 347 | -1 |
| 010 | 247 | -1 |
| 011 | 177 | +1 |
| 100 | 103 | -1 |
| 101 | 71 | +1 |
| 110 | 203 | +1 |
| 111 | 169 | -1 |

Every one-coordinate observation depends on at most one cube bit, and
every two-coordinate observation on at most two. Summing with the parity
sign over the remaining free bit cancels. This proves (3) for every
pairwise function, not only the indicators explicitly checked in code.

The weighted time sum is -36. The cumulative S_s in (6), with D=1,
gives the particularly simple occupation modification:

| Time interval from all ones, inclusive | Assigned weight |
|---|---:|
| 71--102 | 0 |
| 169--176 | 2 |
| 203--246 | 0 |
| 347--378 | 2 |
| Every other canonical phase | 1 |

It removes 32+44 visits and duplicates 8+32 visits, decreasing the total
by 36. All weights are nonnegative integers and the root remains weight
one. At width sixteen the resulting mass is 430, while the independently
verified primitive period is 466.

## 4. A bounded fractional certificate

Imposing 0<=mu<=1 excludes the preceding duplicate visits, but does not
repair pair-marginal stationarity. The frozen
[certificate](pair_marginal_obstruction.py) supplies 111 nonzero integer
changes d_s, at times 10 through 430, with denominator D=287. Its exact
checks establish:

    sum_s d_s=0,
    0 <= S_s <= 287,
    sum_s S_s=91544,
    sum_s d_s 1[(B_s[i],B_s[j])=(a,b)]=0
        for every coordinate pair and every occurring value pair.     (8)

Unary checks are included separately. There are also exact checks of
every parity-conditioned unary marginal:

    sum_(s mod 2=e) d_s 1[B_s[i]=a]=0,
    sum_(s mod 2=e) d_s=0.                              (9)

Equations (6), (8) prove nonnegative weights at most one and the smaller
mass (2). At width sixteen this is

    466-91544/287 = 42198/287, approximately 147.0314.

This is an exact feasible value, not a proved optimal value. The
[optional discovery script](pair_marginal_search.py) solves a numerical
LP with 466 supplied canonical states, reconstructs rational weights,
and then verifies every equality and bound exactly. The all-width
argument uses only the frozen integer certificate and its independent
verifier. No numerical tolerance or optimizer optimality claim enters
the proof.

For an integral readout, replace the removal S_s/287 by 316 S_s/91544.
Its total is exactly 316, while its maximum is
316*287/91544=90692/91544<1. The resulting weights lie in (0,1], with
minimum 213/22886, and the root stays one. All stationarity equations
are homogeneous in the perturbation, so they remain exact. The false
occupation has the same support as the full canonical occupation and
the integer total p_n-316. This is not a Boolean 0/1 certificate: the
individual weights are still fractional.

## 5. Why both certificates work at infinitely many widths

The existing [sixteen-cell return certificate](sixteen_section.py)
contains this finite fact, independently rechecked here:

    (B_s)_15=0       for every 1<=s<=435.                (10)

The B_s are distinct in this interval; their complete base period is
466. In a concatenation of sixteen-cell blocks, the left-to-right sweep
first performs each block's internal gates. Its last occupancy is then
zero by (10), so the boundary gate is inert. Induction gives, for
n=16q+r, q>=1, r in {0,1,2}, and 0<=s<=435,

    A_n^s(1^n) = B_s^q || T_r(s),                       (11)

where T_0 is empty, T_1=(1), and T_2 is (1,1) at even s and (2,0) at
odd s. This is an all-width identity, not a finite-width observation.

For the cube certificate, every listed time is odd. The tail is
therefore constant across its eight states. Every coordinate of the
repeated blocks still depends on only one of a,b,c, so any two selected
coordinates, however far apart, depend on at most two bits. The same
parity cancellation proves (3) on the lifted states.

For the bounded certificate, two coordinates in repeated blocks reduce
to a base pair marginal, or a unary marginal when their internal
positions agree. A coordinate in the one-cell tail is constant. A
coordinate in the two-cell tail depends only on s mod 2, so mixed
block/tail pairs vanish by (9); tail-only marginals vanish by the parity
totals. Thus (8)--(9) prove all the required full-width cancellations.

These states are genuinely canonical: 1^n=A_n^(n-1)R_n. For n>16,
the head during (11) is at most sixteen and therefore cannot be the
root head n. For n=16, the largest used phase is 15+430=445<466.
Distinctness follows from distinct base states B_s. Hence there is no
wraparound, repeated-state ambiguity, or hidden root visit in the
modified interval. Formula (6) therefore proves both occupation-measure
claims at every asserted width, regardless of the unknown value p_n.

The measures can be defined on O_n or extended by zero to any larger
promise domain. In particular every supporting state is erodible and
satisfies every genuine canonical membership filter. Their construction
as existence proofs does not give an efficient canonical predicate or
discover the unknown period.

### The terminal-parity readout does not detect the integer false count

For r=0, every modified state ends in zero by (10), so both profiles
preserve the exact terminal-one total M. For the integer profile and
r=1, the terminal cell is always one and its count decreases by 36.
For r=2, it is one exactly at even s; each modified interval has even
length, giving a decrease of 18. Thus the integer false measure changes
M by 0,36,18 respectively, preserving M mod 2 in all three cases.

Consequently it also retains the correct epsilon=M mod 2. Substituting
its false period p_n-36 into the pulse formula gives an answer too small
by 36(1+epsilon). Even supplying the exact M cannot repair either
relaxation at the infinitely many widths n=16q, where M is unchanged.

The rescaled bounded certificate has the same protection against that
readout check. Equation (9) implies that the cumulative removals have
equal sums over even and odd s: summing (-1)^s d_s gives twice the
alternating sum of S_s. Its terminal-count changes are therefore
0,316,158 for r=0,1,2. All are even integers. Its false pulse output is
too small by 316(1+epsilon), despite positive weights at every canonical
state, bounds mu<=1, integral aggregate counts, and the correct epsilon.

## 6. Consequence for pairwise potentials, and the scope boundary

A dual lower-bound certificate for the unbounded occupation LP has form

    lambda 1[x=R_n] + V(A_n x)-V(x) <= 1,
    V(x)=sum_i v_i(x_i)+sum_(i<j) v_ij(x_i,x_j).        (12)

Summing on the canonical cycle gives lambda<=p_n. If lambda=p_n, every
inequality on that cycle must be an equality. Throughout the modified
all-one history, which avoids the root, this forces

    V(A_n^s 1^n)=V(1^n)+s.

But the cube parity sum of every such pairwise V is zero, while its
parity-weighted time sum is -36. This is a contradiction. Arbitrary
width-dependent pair functions, including nonlinear lookup tables or
learned functions, cannot provide an exact potential certificate (12)
on these widths. This is a restriction on the additive pairwise form,
not on all neural architectures or all potentials.

A three-coordinate observation already sees the missing cube bit:
with zero-based indices (2,8,11), the indicator of values (2,2,0) has
signed cube sum +1. The bounded certificate also fails an exact check
on this triple. Adding that constraint excludes these particular
certificates. No claim is made that triples suffice for exact counting.

The integer witness uses weight two, while the bounded witness uses
fractions. Neither is a Boolean 0/1 subset of O_n. An integer program
enforcing both integrality and mu<=1 lies outside these two results.
The separate [Boolean certificates](boolean-pair-obstruction.md) address
that restriction on larger domains, with their own stated limitations.
Likewise, direct counting of an exact membership set needs no relaxed
occupation variables and is unaffected. A model with higher-order hidden
interactions is not a pairwise potential merely because it starts from
pairwise inputs.

## 7. Verification and research consequence

The exact [audit](pair_marginal_audit.py) records the two profiles, the
cube states, every base marginal identity, and source hashes. On complete
canonical cycles at widths 16,17,18, an independent verifier directly
sums the weighted change of every unary and pair indicator over every
physical edge. The integer totals are 430,431,432; the bounded totals
are 42198/287,42485/287,42772/287. The positive rescaled bounded totals
are the integers 150,151,152, with the correct terminal parity.

Fifteen larger-width checks, through width 1026, compare every one of
the first 435 literal sweeps with (11). They use 6525 sweeps and
1691280 local gates. Identical coordinate histories are grouped only
to avoid repeating identical pair checks; all physical coordinates
are included. These checks support the implementation, while the
induction from (10) proves the all-width statement.

Fresh streamed laps at widths 32 and 50 verify the actual periods
6590 and 439822, separately charging 446412 sweeps. At width 50 the
integer measure has mass 439786, and the bounded one has mass
126137370/287. These are wrong occupation totals, not proposed period
estimates. Eight focused tests also check third-order detection,
rejected corrupt certificates, invalid remainders, and the distinction
between integer and bounded fractional weights. Exact terminal-count
checks confirm the parity claim above.

The optional [discovery record](results/pair-marginal-discovery.json)
reports LP construction and solver work separately. The
[exact proof record](results/pair-marginal-obstruction.json) can be
regenerated with the Python standard library alone. The finite base
checks are part of the computer-assisted proof; no numerical fitting
is being promoted to an all-width law.

This closes a substantial extension of the failed prefix-flow approach:
even globally distributed pair observations and a fully realizable joint
measure do not enforce the canonical count. The next constructive route
needs a higher-order compatibility mechanism with a controlled counting
cost, or an exact set representation that avoids occupation relaxation.
