# Abelian parking coordinates and bounded Snaperz currents

For every ring state of mass M at most its width N, there is an explicit
abelian parking problem whose firing counts give coordinates for Snaperz.
The connection is an exact identity for **signed mass currents**, not an
identification of the two time evolutions.

Let P(x) be the parked configuration and u(x) its vector of firing counts.
With F the inverse ring rule and f_i(x)=x_i[x_(i+1)=0]-[x_i>0], the theorem is

    P(Fx) = P(x),
    u(Fx) = u(x) - f(x) - [x=O_N] 1.                    (1)

The vector 1 in the correction has N entries. In particular, all currents
on a nontrivial critical ring cycle sum to zero, edge by edge. The all-one
fixed point is the exception: its chosen flux is -1 at every edge.

The parking coordinates are computable in O(N) coordinate work. They do
not supply the unknown endpoint or elapsed time of a Snaperz trajectory.
The canonical period and its subexponential computation remain open.

The [height-two follow-up](height-two-rings.md) now uses these coordinates
for an exact restricted counter: every critical ring whose height stays
at most two reaches period 1, 3 or 10, and eighteen sweeps recognize
the class. Height three already supports unbounded wave periods. The
all-width classification has a fixed finite graph certificate; it does
not identify the ring dynamics with the pinned ordinary boundary.

## 1. The separate abelian process

Place x_i particles at vertex i of the directed N-cycle. A site containing
at least two particles may retain one and send one to i+1. Repeat legal
firings until every site contains at most one particle. The final state
P(x) is binary; u_i(x) counts firings at i. Thus

    P(x)_i = x_i + u_(i-1)(x) - u_i(x).                  (2)

This is the directed-cycle specialization of the abelian stack model:
each site retains its first particle and all stack arrows point to its
successor. For the general model and least-action method see
[Friedrich--Levine, Section 2--3](https://arxiv.org/abs/1006.1003).
The particular statements needed here are proved directly below.

The distinction from the earlier [abelian-network attempt](event-count-proposal.md)
is essential. Those proposed processors were meant to execute Snaperz
events and failed the abelian axioms. The parking process here is genuinely
abelian and supplies a potential; its legal firings are not Snaperz events,
and their number is not the Snaperz clock.

## 2. Construct the odometer without firing particles

Form the cumulative sums of x_i-1, including the initial sum zero. Cut
just after a position where that sum attains its first global minimum.
Starting with q=0, traverse the rotated word once, setting

    u_i = q := max(0,q+x_i-1).                           (3)

Since M<=N, the minimum-cut choice makes q zero at the end. The resulting
P from (2) is binary. If P_i=0, then x_i=u_(i-1)=u_i=0.

Here is a direct least-action proof. More generally, suppose v>=0 gives
a stable configuration x_i+v_(i-1)-v_i<=1. No legal firing sequence can
first exceed v at coordinate i: just before that extra firing, its site
contains at most x_i+v_(i-1)-v_i<=1 particles. Thus every legal firing
count is bounded coordinatewise by v. The candidate (3) supplies such
a finite bound, so legal firing terminates.

Let w be the counts in a maximal legal execution. Then w<=u. At a site
where the candidate P_i=0, we have u_i=w_i=0, and its actual final
occupancy is at most P_i=0, hence is zero. Both stable configurations
have mass M, so they have the same holes and agree everywhere. Equation
(2) now implies u-w is a constant vector. Since min u=0 and 0<=w<=u,
that constant is zero. This proves uniqueness and independence of firing
order. At M=N both stable outputs are necessarily all ones, and the same
last argument applies.

For M>0,

    0 <= u_i <= M-1,       sum_i u_i <= M(M-1)/2.        (4)

To see the total bound, choose a legal execution that parks particles in
any fixed order, leaving not-yet-processed particles waiting at their
original sites. The j-th particle passes at most j-1 already parked
particles before finding a free site. All its moves are legal because
the active particle shares its site with a parked particle. It cannot
make a complete circuit, since j-1<N. Sum over j. Each particle crosses
an edge at most once, and the first particle never moves, proving the
coordinate bound. The all-zero case has u=0. A single stack of M particles
attains the total bound, even when N>M.

At critical mass M=N, (3) is simply

    u_i = H_i - min_j H_j,
    H_i = sum_(a=0..i)(x_a-1).                           (5)

Thus u is the normalized cyclic height profile. It determines x exactly:
x_i=1+u_i-u_(i-1). For M<N, the holes of P are precisely the descending
record separators of the previously proved cyclic Catalan forest. The
new content here is the odometer identity (1), not a second forest theorem.

## 3. Proof of the current identity

Put s=P(x), u=u(x), and v=u-f(x). First v>=0. Only a positive f_i could
cause a problem; that requires x_(i+1)=0 and x_i>=2, when f_i=x_i-1.
Equation (2) gives u_i=x_i+u_(i-1)-s_i>=x_i-1.

The conservation rule F(x)_i=x_i+f_(i-1)-f_i implies

    F(x)_i + v_(i-1)-v_i = s_i.                         (6)

Suppose M<N. At any hole s_i=0, the construction gives x_i=u_(i-1)=u_i=0.
Also x_(i-1)=s_(i-1)-u_(i-2)<=1, so the incoming flux to that zero is
zero. Thus F(x)_i=0 and v_i=0. Apply least action to (6): the actual new
odometer w is at most v. At every hole of s its new stable output is
zero. Equal mass forces the new parked output to be exactly s. The
two odometers differ by a constant, and their zero at a hole forces
w=v. This proves both assertions in (1) in the subcritical case.

At M=N, both parked outputs are all ones. Therefore u(Fx) is v minus
its minimum. When x is not all ones, u is a nonconstant cyclic height
with minimum zero and downward steps of size at most one. Somewhere
it falls from one to zero. At that coordinate x_i=0, f_i=0 and v_i=0.
So min v=0 and again u(Fx)=v. At x=O_N, u=0 and f=-1 everywhere;
then v=1, whose minimum normalization subtracts one. This is exactly
the exceptional correction in (1).

Equivalently, before that correction the height update uses only

    u'_i = u_i          if x_i=0;
           u_(i-1)     if x_i>0 and x_(i+1)=0;
           u_i+1       otherwise.                     (7)

For nonconstant critical height its global floor stays at zero. This
does not say that its maximum, range, or set of minima is invariant.

## 4. Arbitrary-time currents and periodic measures

For a valid trajectory x_t=F^t x_0, let K_T count all-one source states
among x_0,...,x_(T-1). Summing (1) gives the exact vector identity

    sum_(t=0..T-1) f(x_t) = u(x_0)-u(x_T)-K_T 1.         (8)

Before absorption at O_N, every edge's integrated current is between
-(M-1) and M-1, independently of T. The same bound holds forever on
every trajectory that never reaches O_N. These bounds concern signed
net current, not total particle movement or the number of sweeps.

Every nontrivial critical periodic orbit avoids O_N, so (8) gives zero
current over a complete lap on every edge. A stationary probability
measure on the finite critical shell is supported on periodic orbits.
Consequently its mean edge current is exactly

    E_mu f_i = -mu({O_N}).                               (9)

All subcritical stationary measures have zero current. At supercritical
mass this assertion fails, as the preceding transport theorem's examples
with currents -1/4 and 1/6 already show.

If initial states are uniform on the critical mass shell, their averaged
long-time current is therefore

    - |basin(O_N)| / binom(2N-1,N-1).                   (10)

This does not assume uniform initial measure is stationary. Each starting
state has limiting current -1 if it is in that basin, and zero otherwise;
average the finitely many limits. By the spatial-period theorem, the
numerator is exactly the basin size at m=2^v_2(N). The complete base
sizes for m=1,2,4,8,16 are 1,3,19,99,12195. Thus (10) is explicit at
every width not divisible by 32, without enumerating its other cycles.

## 5. The ordinary boundary pins one parking coordinate

For a Catalan state x, the critical parking coordinates are its ordinary
prefix surpluses, with u_(N-1)=0. The ordinary inverse sweep I obeys

    u(Ix) = u(x)-f(x)-x_(N-1) e_(N-1).                  (11)

Indeed, summing its open-boundary fluxes up to any proper prefix gives
u'_i=u_i-f_i; the final height stays zero. Since the final coordinate
is zero or one and the first coordinate is positive, f_(N-1)=-x_(N-1),
which gives (11), including width one. Thus its local height update is
(7) with the final height pinned, whereas the ring uses global minimum
normalization. The pinning amount is exactly the terminal-one observation.

This makes the boundary difference explicit in the parking coordinates.
It does not yet combine multiple pinning events without evaluating their
intervening dynamics. Over a complete canonical lap, all interior current
totals vanish and the artificial closing-edge current is -v_N; this is
a consistency identity, not a constructor for v_N or p_N.

## 6. Implementation and limitations

[ring_parking.py](ring_parking.py) implements the linear parking constructor,
critical height update, ordinary pinned update and the current formula
from supplied endpoints and an all-one dwell count. The endpoint helper
does not test reachability or infer a clock; for example O_2 cannot reach
(2,0), although the formal endpoint difference is defined.

Six tests compare legal parking under two firing orders, independently
replay the ring rule through padded ordinary sweeps, check telescoping
currents and the all-one exception, and verify the pinned update on
every Catalan state through width nine. They also check that endpoint
compatibility is not advertised as sufficient for reachability, and
require a complete sufficient basin catalogue for ensemble-current queries.

The [saved independent audit](results/ring-parking.json) checks:

* Every state in 65 mass shells through width ten with M<=N: 250,952
  states and 125,476 critical height updates.
* 35,152 legal parking executions in two different firing orders, with
  298,540 individual firings, agreeing with the linear constructor.
* Every critical functional graph through width ten: all 3,510 cycles
  have the predicted edge currents, and all attraction basin sizes
  agree with the independently constructed rotation catalogues.
* 643,837 complete ordinary canonical sweeps at widths 1,2,3,4,16,21,35,50,
  comparing pinned height updates with the original inverse gates at
  every step. At width 50, p=439822, v=71672, every interior total
  current is zero, and the artificial closing-edge total is -71672.
* 93 exact uniform-initial-current queries through width 96. The
  width-16 catalogue is constructed and its work charged; widths
  divisible by 32 are excluded because this catalogue is insufficient.

All 49 related tests pass. The canonical audit is literal replay,
not a faster counter. Nine source hashes and separate construction,
query, and reference work records accompany the result.

One intervening shortcut was explicitly rejected: extending the binary
section's one-step NOR update to the first-return formula
h'_i=1 XOR h_i XOR h_(i-1). For x=(2,1,0,1), normalized h=(1,1,0,0),
the true first return takes three steps and returns x, whereas the
proposed formula gives (0,2,0,2). The audit rechecks this counterexample.
It excludes that formula, not all binary-height return descriptions.

The construction gives a genuinely abelian object related to Snaperz,
while retaining the sweep schedule in (7) and (11). Applying a parking
least-action algorithm computes u(x), not the Snaperz trajectory. Its
small firing total in (4) cannot be used as a bound on the Snaperz period.
In particular, net-current totals over a nontrivial ring lap all vanish:
they retain no distinction between one complete lap and several. An
algorithm based on this connection still needs an exact constructor for
the nonnegative activity or the pinned event clock, including its cost.
