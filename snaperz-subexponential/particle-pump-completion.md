# Full completion queries from a repeated particle boundary

A certified spatial particle loop supplies more than an erasure clock.
It supplies the full completion interface

    (A^H(x)(x), H(x), terminal-one visits during those ordinary sweeps)

in time polynomial in the certificate size and the logarithm of the
number of repeated blocks. The endpoint has an exact compressed particle
representation, with coordinate access and an explicit decoder. This
closes the endpoint/parity gap for this family of inputs.

There is an important scope theorem: no canonical full-period particle
history contains such a repeated frontier. Thus this compiler is not a
canonical counter. Its use inside shorter or foreign recursive queries
would need a separate applicability and construction argument.

## 1. The supplied certificate and its cost

Let B and W be nonempty words of particle frontiers (H,q), and C an
optional right context, all with temporal period p. Require:

* B begins at ((1)^p,(-1)^p).
* Each H has minimum one, cyclic increments in {-1,0,1}, and exact
  next-join requirements q in {-1,0,1}.
* All adjacent pairs in B W C obey the local particle carrier rule.
* B and W end at the same frontier. The final frontier of the whole
  word allows an ordinary right boundary at every phase.

These are the conditions used by the [period-21 proof](period21-erodible-family.md),
now without fixing p or the spatial lengths. They prove that B W^k C
is an ordinary p-periodic erodible history for every k>=0. Its primitive
period may divide p; the compiler does not claim otherwise.

Write a=|B|, b=|W| and c=|C|. The input contains O(p(a+b+c)) integers. The local
verifier and phase-map compiler perform O(p(a+b+c)) selected operations,
with polynomial bit costs in p,a,b,c. A work cap prevents completion and
returns no compiled object. Discovery of the certificate is **not** part
of this bound and is not a free oracle for a canonical computation.

The class [ParticlePump](particle_pump_completion.py) represents a state
by the certificate together with (k,t), meaning the phase-t state decoded
from B W^k C. Its width is a+bk+c. The representation determines every particle
position i-H_i(t), hence every occupancy. Since a normalized cyclic height
walk has H_i<=D=1+floor(p/2), coordinate j can receive only particles
j+1,...,j+D. Random access therefore needs at most D profile lookups,
independently of k. Explicit decoding takes O(a+bk+c) coordinate work and
has a separate allocation cap.

## 2. Compile the block's weighted phase map

For a temporal height profile h define its strictly positive next-contact
map by

    wait_h(t) = min {d>=1 : h(t+d)=1}.

Its waits lie in 1,...,p. A backward scan through two copies computes
all p waits in O(p) work. For W, compose these maps in reverse spatial
order. Let d(t) be the sum of waits and

    f(t) = t+d(t) mod p.

For C empty, balanced-prefix coupling proves that erasing the last b
particles of the phase-t member of B W^k takes exactly d(t) sweeps and
leaves the phase-f(t) member of B W^(k-1). With a nonempty C, erase that
right context first. Its analogous next-contact table gives delay e_C(t)
and phase g_C(t). Subsequent contacts use the same ambient periodic
profiles, even when the truncated prefix does not itself have an ordinary
right boundary. Prefix coupling still determines its entire erasure path.

Likewise, compose the profiles in B to obtain its formal remaining clock
h_B(t). Starting at phase g_C(t), iterate (f,d) k times:

    (t_k,D_k) = (f,d)^k(g_C(t),0),
    H_k(t) = e_C(t) + D_k + h_B(t_k).

For an empty context, e_C=0 and g_C is the identity. The nonempty-context
formula permits a loop at a frontier with forced joins: only the final
frontier of B W^k C needs to close the ordinary boundary. No independent
ordinary evolution of an unbalanced or forced-boundary truncation is assumed.

This computes the clock for every phase, including blocks whose phase
map has transients or several cycles. The particular period-21 map
collapses to one phase, but that is not assumed by the algorithm.

A function on p phases reaches a repeated phase after at most p steps.
Record the reached cycle and its total weight, divide the remaining k
by its length, and process the remainder. At most 2p actual transitions
are inspected. The large clock and k arithmetic have O(log(k+1)+log(bp))
bits, so the query has polynomial bit cost in the certificate size and
log(k+1), rather than k represented erasure blocks.

## 3. The ordinary endpoint and both clock observations

Erasure's empty endpoint is not the completion endpoint. Having computed
H=H_k(t), return the compressed ordinary point

    (k, t+H mod p).

This is exactly A^H(x)(x), by the certified ordinary history. No ordinary
power query or trajectory reconstruction is hidden here.

The final frontier is independent of k, so the whole-state terminal
bit is one fixed p-periodic word e(t)=[H_last(t)=1].
Compile its doubled prefix sums. Dividing H by p then gives the exact
terminal count in O(1) integer arithmetic operations after compilation.
The implementation uses **post-sweep** visits, at t+1,...,t+H, matching
the existing [completion interface](erasure-completion-counter.md).
Its parity is the count modulo two. General supplied-horizon powers use
the same endpoint and observation readout.

Thus the endpoint, elapsed clock and terminal parity all close on the
same compressed family. If a caller requires an explicit ordinary state,
decoding still costs its width. This representation is not an assertion
that arbitrary completion endpoints have small certificates.

## 4. A new unbounded-winding family

For the period-21 words U,V, write F_k=U V^k. The established clock is

    H(A^t F_k) = 63k+37-t+21[t>=8],       0<=t<21.

Therefore every completion endpoint is A^16 F_k. It is the unique fixed
point of the completion map, and its clock and terminal visits are

    H(A^16 F_k) = 63k+42 = 21(3k+2),
    terminal visits = 6(3k+2) = 18k+12.

The ordinary primitive period remains 21. Hence the completion map has
one step per cycle but **winding 3k+2**, unbounded even though both its
image and positive marginal support contain only one state. Previously
the [completion-rotation theorem](completion-rotation.md) had finite
examples of windings two and three; this proves an unbounded family.
In particular, sparse completion dynamics on a general erodible orbit
does not justify treating its accumulated clock as one ordinary period.
The canonical one-lap theorem retains its separate root-synchronization
hypothesis.

This family nearly saturates the theorem r*w<=b_*, where b_* is the
minimum number of nonempty balanced prefixes. Each such count is the
number of particle profiles equal to one, including the first profile
in place of the always-balanced full-width prefix. The certificate gives

    b_*(F_0)=2,
    b_*(F_k)=3k+3 for k>=1,
    r=1, w=3k+2.

The finite phase table verifies these linear minima: the head contributes
at least three except at phase zero, where it contributes two; the block
contributes at least three, with head three and block three simultaneously
at phase seventeen. At phase zero the block contributes six. Thus the
gap is exactly one for every k>=1, and w/b_* tends to one.

## 5. Why a canonical orbit has no repeated particle frontier

On the canonical width-n cycle, particle i has height i at R_n and height
one at O_n. Always 1<=H_i<=i. Therefore

    min H_i=1, max H_i=i, amplitude(H_i)=i-1.

Different particle indices have different amplitudes. Their complete
temporal profiles cannot agree under a cyclic time shift, even if a
constant vertical shift is also permitted. The same argument excludes
repetition of their temporal increment words: such words determine the
height amplitude.

In particular, two equal ending frontiers at indices a and a+b, as in
the supplied pump certificate, cannot occur on a canonical full-period
history. This is an exclusion of **literal full-period spatial pumps**,
not a lower bound for parameterized transformations, shorter intervals,
partial observations, or arbitrary counting algorithms. It also explains
why the new period-21 construction is a foreign family rather than a
canonical extension rule.

The next useful generalization must change the profile shape or temporal
clock while preserving a manageable boundary description. Simply finding
more identical temporal loops cannot solve the canonical problem. No such
parameterized canonical constructor is claimed here.

## 6. The entire erasure-clock profile is not a sufficient boundary

One possible further compression would retain only the completion clock
at each phase, discarding the particle profile. This loses information
even at fixed width and fixed primitive period. The two width-nine states

    x = (1,1,2,0,2,1,0,1,1),
    y = (1,1,2,0,1,3,0,0,1)

belong to disjoint erodible ordinary cycles of primitive period 35, but
have the identical complete phase clock

    H(A^t x) = H(A^t y) = 25-t+35[t>=14],   0<=t<35.

Both completion phase maps collapse to phase 25, with a one-step,
one-winding completion cycle. Nevertheless their ordinary terminal-one
counts are respectively 25 and 17. The audit constructs both cycles and
independently erases every phase. Thus width, period and the entire clock
function do not determine the ordinary state or exact terminal count.
Both counts are odd: this example does **not** rule out a parity-only
readout from that information. It explains why the compiled particle
family, rather than just its weighted phase map, is retained in the
completion interface above.

## 7. Verification

The tests compare complete queries with a separate scalar sweep and
moving erasure marker, at every phase of k=0,1,2,5. They check arbitrary
powers and coordinate access, weighted phase maps with transients and
nontrivial cycles, certificate corruption, and allocation/work caps.
At k=10^100 the exact fixed-point query returns clock 63k+42, visits
18k+12 and the same compressed endpoint without expanding the state.

Run:

    python -m unittest test_particle_pump_completion
    python particle_pump_audit.py

The [saved audit](results/particle-pump-completion.json) independently
checks 105 completion queries at every phase of k=0,1,2,3,10, including
their explicit ordinary endpoints, shrinking erasure trajectories, and
integer terminal counts. Compilation uses 5,145 selected operations;
these queries inspect 144 weighted transitions after their map validation.
The separate scalar checks cost 3,794 ordinary, 27,398 erasure and 25,368
completion sweeps, with respective gate counts 66,529, 1,912,892 and
3,779,286. Twenty fresh canonical laps verify the distinct height amplitudes.
Ten source/certificate hashes are retained. Tests also reparameterize
the certificate with a longer head and a triple-length loop, so the
compiler is not hardcoded to the 14/21 split.
The later context test moves the loop cut through four different internal
frontiers, including forced-one boundaries, and retains the required right
context. Endpoint, clock and visit count agree for every phase, including
zero repetitions and a 10^30 repetition parameter.

Bounded probes of the wider structural question complete periods 22 and
25: their maximum erodible widths are 19 and 5. Period 22 has polynomial

    E_22(z)=1+z+2z^2+11z^5+22z^8+22z^9+22z^18+22z^19.

A separate [period-27 probe](results/particle-pump-period27-cap.json) reaches
the 500,000-frontier cap after 125,947,209 selected operations, leaving
467,019 rows complete. It is inconclusive. These probes establish no
general classification of the recurrent components of successful transfer
graphs. Enlarging that catalogue is not the proposed next step.

The result is a fully closed completion evaluator on a supplied family,
and a precise exclusion for its direct canonical use. It does not
establish a subexponential canonical counter or a general impossibility
theorem. The original goal remains open.
