# Exact counting from a reusable rotor simulation

There is a stronger readout route than the one-shot ARRIVAL reduction.
If a fixed-entry, single-exit rotor network simulates canonical sweeps
indefinitely, and supplied internal edge observables mark root and
terminal-one visits, **rational linear algebra recovers p_n and v_n in
polynomial time in the supplied description**. The simulation may have
transient auxiliary memory and multiple encodings of each physical state.
Consequently even a uniformly constructed exp(o(n))-size reusable marked
network would suffice. No such Snaperz construction is supplied here.

A separate obstruction narrows the register implementation: if the data
has charge affine in the occupancies and all other changing memory is in
autonomous clock modules of combined period M, then

    p_n divides lcm(n,M).                                  (1)

This excludes the interface with independent power-of-two clocks already
at n=3, p_3=5, irrespective of graph size. General joint data/control codes,
data-dependent clock activations, and nonlinear data charge remain open.

**Nonlinear scope update:** the
[prefix-aware pair theorem](pair-charge-clock-obstruction.md) now covers
sums of arbitrary functions of two occupancies and their prefix masses,
over any abelian group. At widths 16q,16q+1,16q+2 it gives
p_n | lcm(4,M), using an integral fourteen-state relation. General joint
encodings and higher-order interactions remain outside that extension.

The [tree-geometry extension](tree-charge-obstruction.md) obtains the
same bound for additive joint degree/prefix/parent/subtree-endpoint
descriptors and joint bit/height/matching-partner Dyck descriptors.
Their nonlocal information does not repair the charge interface.
Nonlinear tree depth and arbitrary joint data/control codes remain open.

## 1. Reusable simulation and internal observables

Fix a finite graph of N binary alternating switches, an entry o, and one
exit. An invocation injects one token at o, follows the old bit at each
switch and flips it, then stops at the exit. All bits persist. There are
no pending tokens between invocations or external memory resets.

An initializer and fixed decoder must give the canonical states
x_t=A_n^t R_n after every invocation, for all t>=0. Correctness through
the first logical root return alone is insufficient. A finite boundary
memory sequence eventually enters a recurrent cycle of some length D.
Decoding implies p_n divides D, even if the initializer is transient.

A port observable assigns an integer coefficient to each of the two
outgoing ports of each switch. Its value on an invocation is the weighted
sum of the actual port-use counts. The graph description must supply two
such observables, with values

    root(t) = [x_t=R_n],    section(t) = (x_t)_(n-1).       (2)

Single marked ports and sets of marked ports are special cases. Signed
coefficients are allowed, and their bit lengths count toward the input
size. The graph does not need to emit a separate branch token. An external
state decoder alone does not automatically provide these observables.

There is a useful relaxation: (2) may hold up to a telescoping correction
F(r_(t+1))-F(r_t), separately for each observable, with F a fixed function
of the full boundary memory. Such corrections sum to zero on every
complete recurrent memory cycle. Their existence and correctness still
need proof; a finite empirical fit is not a certificate of faithfulness.
For construction research, the potential should have a compact formula
and a local correctness proof. An arbitrary table of potentials on a
known orbit can hide the full computation: every zero-sum function on a
cycle is a telescoping difference. Any supplied certificate and its
construction must be included in the resource budget.

## 2. The flow calculation

Discard switches unreachable from o. Indefinitely many completed
invocations imply every retained switch has a path to the exit:
alternation propagates infinitely many visits to every reachable switch,
and entering a region without an exit path would prevent completion.
Conversely, this path condition implies termination from every memory.

Let B_(u,v) be the number of ports from u to v among retained switches,
and let

    L = 2I-B^T,             f = L^-1 e_o.                 (3)

The matrix is nonsingular by the exit-path condition. The entry f_v is
the mean number of uses of **each port** at v per invocation, not the
mean number of total visits to v.

To prove this, consider any recurrent boundary-memory cycle of D calls.
Each bit returns to its initial value, so its even and odd ports are
used equally often, say z_v times each. Token conservation gives

    2z_v - sum_u B_(u,v) z_u = D [v=o].

Hence z=Df. These are actual recurrent traffic counts, not merely a
feasible switching flow proposed for a one-shot ARRIVAL run. The proof
does not need the stronger common-period theorem of [Round 48](round48.md).

For root coefficients a_(v,0),a_(v,1) and section coefficients b_(v,0),
b_(v,1), compute the rational rates

    rho   = sum_v (a_(v,0)+a_(v,1)) f_v,
    sigma = sum_v (b_(v,0)+b_(v,1)) f_v.

Over D calls the decoded orbit visits its root D/p_n times and its
terminal-one section D v_n/p_n times. Thus

    p_n = 1/rho,                  v_n = sigma/rho.         (4)

The [section parity theorem](canonical-membership-counting.md) then gives,
for n>=2,

    epsilon_n = v_n mod 2,
    T_n = (1+epsilon_n) p_n-n+1.

At n=1 the separate answer is p_1=v_1=T_1=1 and epsilon_1=0.

Exact elimination and rational arithmetic take polynomial bit time.
Each column of L has bounded Euclidean norm (at most sqrt(8)), so
Hadamard's inequality bounds relevant determinants and numerators by
2^O(N). Observable coefficient bit lengths are explicitly charged.
This proves a conditional polynomial readout algorithm. A construction
and correctness proof in exp(o(n)) total work, with exp(o(n)) total
description size, would therefore solve the main counting problem.

The numerical tests rho>0, 1/rho integral and sigma/rho integral are
necessary only. They do not verify the initializer, decoder, or (2).

## 3. Why this does not solve first-hit ARRIVAL

The recurrent flow loses initial-memory and transient information.
For example, take two switches with even successors (-1,-1) and odd
successors (1,-1), with entry 0. From memory 0 an invocation uses one
edge; from memory 1 it uses two. Both initializations have the same f,
namely (1/2,1/4). Even a single marked edge can have different first-call
counts under the two initializations. Thus f cannot recover arbitrary
first-hit elapsed time or port counts.

The [threshold reduction](round47.md) remains relevant to a faithful
one-shot halting simulation. Reconnecting its stopping edge does not
establish indefinite correctness or supply the markers needed in (2).
The [cube-root budget](arrival-budget-update.md) concerns that weaker
promise. The larger size budget above uses the stronger reusable promise.

## 4. Autonomous clocks cannot supply a missing occupancy update for free

Use the same graph, entry, exit, and indefinite simulation promise. In
the finite abelian charge group

    K = Z^N / L Z^N,

write e_exit=0 and define the memory charge

    C(r) = sum_v r_v (e_v-e_even(v)).

The relation 2e_v=e_even(v)+e_odd(v) shows that C(r)+e_token is conserved
on each token step. Every complete invocation therefore changes C by
g=[e_o]. Its order is the lcm of the denominators of L^-1 e_o. By the
[common-period theorem](round48.md#4-every-recurrent-invocation-cycle-has-one-common-length),
this order is precisely the primitive recurrent boundary period D, so
p_n divides ord(g).

Partition the changing switches into data and disjoint autonomous clock
modules. Require the following additional properties.

* At every admitted boundary the data contribution to C is
  c_0+sum_i lambda_i x_i, for fixed elements c_0,lambda_i of K. This is a
  charge identity; data encodings need not be unique or bitwise affine.
* Each clock module has a fixed entry and one fixed exit and is called
  exactly once per sweep. It is not otherwise accessed. A call finishes
  before execution continues outside the module. Its retained memory
  therefore evolves autonomously. The order of these complete calls
  need not be fixed.
* All other switches have constant boundary bits; they can be absorbed
  into c_0. There is no omitted changing controller memory.

Let m_j be the eventual invocation period of module j, and M their lcm
(M=1 for no modules). The module's charge increment per complete call is
the fixed element c_j=e_entry(j)-e_exit(j), by telescoping its internal
steps. A recurrent module cycle returns all its bits, so m_j c_j=0.
Consequently c=sum_j c_j satisfies Mc=0, and the data charge increases
by the fixed element h=g-c each sweep.

For n>=2, consider three explicit canonical states:

    R=(n,0,...),   U=(n-1,1,0,...),   V=(1,n-1,0,...).
    A(R)=U,       A(V)=R.

These transitions both occur in the recurrent decoded run. The affine
data charge gives, respectively,

    h = lambda_1-lambda_0,
    h = -(n-1)(lambda_1-lambda_0).

Thus nh=0. Since g=h+c, lcm(n,M) annihilates g, proving (1). For n=1,
p_1=1 makes (1) automatic.

Bidirected unary path registers with prefix-of-ones occupancy codes
satisfy the affine data hypothesis. At an interior switch the charge
relation implies
e_i-e_(i-1)=e_(i+1)-e_i, so all bit weights along the path agree.
The endpoints may have arbitrary external wiring and arbitrary incoming
edges. Apply this statement to the retained reachable registers; the
general theorem assumes the charge identity and does not assume that
arbitrary binary encodings have it. See also the path-charge argument
in [Round 52](round52.md).

## 5. Exactly how much period the clock must carry

For given n and p define

    Q(n,p) = product_{primes q: valuation_q(p)>valuation_q(n)}
                 q^valuation_q(p).

Then p divides lcm(n,M) if and only if Q(n,p) divides M. Notice that a
deficient prime power must be supplied **in full**, not just as its
quotient by the part dividing n. For example, n=10,p=32 requires 32|M;
n=28,p=7520 requires 7520|M. At n=3,p=5, no power-of-two M works.

Factoring is unnecessary to compute Q. Start with r=p/gcd(p,n), and
repeatedly replace r by r*gcd(p/r,r) until that gcd is one. This saturates
exactly the prime supports deficient in n. Each nontrivial update at
least doubles r, so the computation takes polynomial bit time.

Always Q>=p/gcd(p,n)>=p/n. An explicit clock-state catalogue must therefore
have at least p/n states. A succinct clock is not subject to that state
catalogue size conclusion, but must still supply the necessary period.
There is no asserted exponential lower bound on p_n itself.

The lcm dependence is sharp for the stated memory architecture. A unary
path of n-1 switches, entered at its right endpoint, implements the
cyclic positive mass-n pair gate. Route both exits through an independent
fixed-mass rotor clock of period m, then to the common exit. The complete
memory has recurrent period lcm(n,m). This is an isolated two-cell pair,
not an implementation of the width-n canonical Snaperz sweep.

## 6. Research consequence

The remaining construction target is a reusable canonical simulator with
internal root/section observables, possibly certified up to telescoping
corrections. A joint nonlinear data/control encoding is allowed and its
size may be any exp(o(n)). Independent binary clocks attached to affine
occupancy-charge registers cannot meet the target uniformly. A one-shot
scheduled encoding remains a separate route with its existing solver
budget. Neither a paid orbit table nor an arithmetic decoder supplied
with p_n is a fast constructor.

## 7. Implementation and paid validation

`rotor_period.recurrent_port_rates` exposes the exact vector already used
by the common-period computation. The original period API now takes the
lcm of these rates' denominators. `recurrent_rotor_counting.py` implements
the conditional readout, the factoring-free required-clock divisor, and
the isolated pair/clock product. A passing readout explicitly reports
`conditional_on_faithfulness`, never a verified simulation.

The [audit](results/recurrent-rotor-counting.json) exhausts all 4,181
single-exit graphs through three switches. For the 2,917 graphs satisfying
the exit-path condition, it simulates all 23,086 initial memories and
checks the actual traffic on all 6,695 recurrent memory cycles. The
39,982 port equalities hold. The counted simulator uses 59,016 rotor
steps, and an independent reference simulator repeats those invocations.
This extends the earlier common-period audit to individual port traffic.

Twelve end-to-end canonical controls use deliberately expensive unary
phase graphs. They first enumerate a full lap x_0,...,x_(p-1) at widths
1 through 12: 260 source sweeps and 2,080 gate evaluations in total.
For p>=2, the path has p-1 switches, phase j=0,...,p-1, and the external
decoder stores x_((j+1) mod p). Start at j=p-1, which decodes to the root.
The rightmost odd port marks a wrap; denote its invocation count by r.
For j<p-1 the phase-j indicator is exactly

    even_j - odd_j + r.

Put w_j=(x_((j+1) mod p))_(n-1) and v=sum_j w_j. The terminal marker is

    sum_(j=0)^(p-2) w_j (even_j-odd_j) + v*r.

Thus the signed-observable implementation has a literal per-call check.
Its construction uses the already enumerated word and its total v; it
does not claim to discover that total cheaply. At n=1 a one-switch graph
with both ports exiting has memory period two but decoded period one,
testing the nonunique-encoding case. Forty-two isolated pair/clock
products attain lcm(n,m), with actual recurrent cycles and transients
checked. Larger canonical periods used for clock requirements are reused
from a hashed prior audit, with no new sweeps attributed to them.

Eight focused tests and all 415 related tests pass:

```sh
python -m pytest -q test_recurrent_rotor_counting.py test_rotor_period.py \
  test_rotor_readout_obstruction.py test_rotor_pair.py test_rotor_register.py \
  test_rotor_clock_obstruction.py test_rotor_position.py test_arrival_threshold.py -W error
python recurrent_rotor_audit.py results/recurrent-rotor-counting.json
```

The tests also verify a telescoping bit-potential correction, the n=1
parity exception, inconsistent-rate rejection, and the distinction between
recurrent rates and first-hit counts. These finite controls support the
implementations; the all-size statements follow from the proofs above.
