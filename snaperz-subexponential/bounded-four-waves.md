# Occupancy-four waves and large periods with exact long jumps

The [bounded-three classification](bounded-three-cycles.md) has a sharp
boundary: allowing occupancy four permits unbounded primitive periods.
There is an explicit silent cycle of every width n>=5 with period

\[
\boxed{3n-8.}
\]

Its motion has a closed formula: a phase boundary travels right through
a three-cycle background, reflects at its end, and returns left as one
extra unit. The formula constructs any requested state in O(n)
coordinate work plus arithmetic on the supplied time, without traversing
the interval or first building the cycle.

Concatenating these silent waves gives periods equal to their least
common multiple. Within this constructed family, the largest period at
total width N grows as

\[
\boxed{\exp(\Theta(\sqrt{N\log N})).}
\]

This is a connection with the maximal order of permutations, or
Landau's function. It produces superpolynomial Snaperz periods with
occupancies at most four, while retaining a polynomial-time exact
powering algorithm for the supplied decomposition. The upper bound
applies to this family, not to all occupancy-four cycles.

These cycles are silent and therefore noncanonical. The result does
not settle the original subexponential canonical counting objective.
It is a complete structural detour and an explicit example of the
desired kind of nonliteral long-time construction on a restricted domain.

Implementation: [bounded_four_wave.py](bounded_four_wave.py).
Checks: [test_bounded_four_wave.py](test_bounded_four_wave.py).

Every phase also has prefix height at most three, and the phase with a
leading four attains height three. The final zero makes these ring
orbits too. The [height-two ring classification](height-two-rings.md)
therefore has a sharp threshold: height two permits only eventual
periods 1, 3 and 10, while these height-three periods grow with width.

## 1. The initial state and exact endpoint formula

Use zero-based spatial coordinates in this note. Let B_(k,s) be the
primitive silent three-cycle block of width k>=4 from the previous
theorem, with s modulo three and A B_(k,s)=B_(k,s+1). Define

\[
U_{k+1}=(B_{k,0}+e_0)\Vert0,\qquad p=3k-5.
\]

Adding a unit at the head and then a zero preserves the Catalan
conditions. For example,

    U_5=32000, U_6=320100, U_7=3201100, U_8=32012000.

For 0<=t<p the exact trajectory X_t=A^t U_(k+1) is

\[
X_t=
\begin{cases}
 B_{k,t-1}[0:t+1]\Vert B_{k,t}[t+1:k]\Vert0,
       &0\le t\le k-3,\\[2mm]
 (B_{k,t-1}+e_{k-1})\Vert0,
       &t=k-2,\\[2mm]
 (B_{k,t-1}+e_{\lfloor(p-t)/2\rfloor})\Vert0,
       &k-1\le t<p.
\end{cases}                                                    \tag{1}
\]

Here [a:b] denotes the half-open slice with indices a through b-1.
For arbitrary integer time, first reduce it modulo p. The first line
splices two temporal phases of the same background. The other lines
add one unit to a single background coordinate.

At k=4, the complete cycle is

    32000 -> 22100 -> 12110 -> 30200 -> 23000 -> 13100 -> 40100 -> 32000.

At every width, the appended final coordinate remains zero. Every
occupancy is at most four, and occupancy four occurs at exactly one
phase of the displayed p-step trajectory: the head at t=p-1.

## 2. Proof of the wave formula

The proof checks the moving boundary locally. All cells away from that
boundary follow one of the already verified three-cycle backgrounds.

### Outbound motion

For 0<=t<=k-4 the splice is after position t. Its first part has phase
t-1 and its second part phase t. After one sweep, the splice moves to
position t+1 and both phases increase by one.

The first three possible boundary locations are the finite head cases:

| t | Initial head fragment | New head fragment | Common outgoing flux into the remaining suffix |
| ---: | --- | --- | ---: |
| 0 | 320 | 22 | +1 after the second cell |
| 1 | 222 | 122 | +1 after the third cell |
| 2 | 1222 | 3012 | +1 after the fourth cell |

Only rows for which t<=k-4 are used. In each row the flux equals that
of sweeping B_(k,t) at the same boundary, so the remaining suffix
becomes B_(k,t+1). The displayed shorter fragment in the first row
ends before the suffix whose first cell has received that flux.

At subsequent positions the two cells at the moving boundary have
values two and two. The left one receives zero incoming flux from
its B_(k,t-1) prefix. Its gate maps (2,2) to (1,3); the next gate
leaves two in the second cell and sends one unit onward. These are
the required two B_(k,t) values. The outgoing unit agrees with the
ordinary B_(k,t) sweep, so the rest again follows B_(k,t+1).
This uses just the repeating (1,0,2) spatial columns of B.

Thus the first line of (1) advances correctly until t=k-3. At that
phase its two final background coordinates differ only at the stopping
column: B_(k,t-1) has zero there and B_(k,t) has one. Hence

\[
X_{k-3}=(B_{k,k-4}+e_{k-2})\Vert0.                         \tag{2}
\]

### Reflection

The next three positions of the extra unit are

\[
k-2\ \longrightarrow\ k-1\ \longrightarrow\ k-2
\ \longrightarrow\ k-3.                                  \tag{3}
\]

Here is the local gate explanation. In (2), the stopping column has
background value zero and receives one incoming unit. Its actual value
is therefore two; it leaves one and sends the extra unit to the final
background zero. That cell becomes one and pulls zero from the newly
appended cell, leaving the appended cell zero.

At the next phase the stopping column has value one and receives no
incoming unit. It pulls the extra unit back from the final background
cell. One sweep later the gate immediately to its left pulls it left
again. In the k=4 case this preceding gate has effective value one
because of the head's update; for k>=5 it is the usual negative pulse
of the three-cycle block. In both cases the untouched cells advance
to the next background phase. This proves (3), including the reflection
line of (1) and the first returning position.

### Returning motion and closure

For t>=k put q=p-t and j=floor(q/2). When q is odd, the extra unit
stays at j for this sweep; when q is even, it moves to j-1.

For j>=2 in the odd case, the background value at j is two with
zero incoming flux. The actual value three decreases to two, while
the background decreases to one; both send one unit right. Thus the
single-unit difference stays at j and the rest evolves identically.
At j=1, the background value two receives one unit from the head;
the actual pre-gate value is four. Both gates still send one right,
leaving outputs two and three. This is an intermediate value four,
not an additional sweep-boundary occurrence of four.

In the even case, the preceding gate has effective value one and
pulls the occupied cell completely. Its output differs from the
background by one, and cell j becomes zero in both trajectories.
The extra unit has therefore moved exactly one cell left. This also
covers j=1: the head pulls an actual value three instead of two,
producing the unique head value four.

Finally q=1, j=0. The background head is three, the actual head four.
Both send one unit right and leave heads two and three respectively.
The background returns to phase zero, giving U_(k+1) again.

This proves every transition in (1), starting from X_0=U_(k+1), and
proves closure after p sweeps. All outbound coordinates are at most
three. The reflected and returning extra unit gives at most three
except for that last head-four state. If the primitive period were
a proper divisor of p, the number of head-four occurrences in p
sweeps would be a multiple greater than one. It is exactly one.
Therefore p=3k-5 is primitive, not merely a return time.

## 3. Exact products and construction cost

Every X_t ends in a permanent zero. For any list of widths n_i>=5
and supplied phases s_i, the concatenation

\[
x=X^{(n_1)}_{s_1}\Vert\cdots\Vert X^{(n_m)}_{s_m}
\]

has inert boundaries and evolves independently in its factors. Hence

\[
\operatorname{per}(x)=\operatorname{lcm}(3n_1-8,\ldots,3n_m-8),
\qquad
A^t x=\mathop{\Vert}_{i=1}^m X^{(n_i)}_{s_i+t}.             \tag{4}
\]

The exact terminal-one count is zero for every interval. Endpoint,
elapsed time and terminal parity are thus all explicit.

Computing (4) uses O(N) coordinate construction, m modular reductions
of the supplied time, and m least-common-multiple updates if the period
is requested, where N=sum n_i. Integer bit costs are additional and
polynomial in N and the bit length of t. This is not a claim of linear
bit complexity or a general cap-four recognition algorithm.

At phase zero every U_n has strictly positive proper prefix surplus:
the old B prefix surplus has increased by one, and only the newly
appended zero restores balance. Therefore a concatenation of U_n's
can be parsed uniquely at its balanced-prefix cuts and verified in
linear coordinate work. `recognize_roots` implements this limited
recognition task. For arbitrary component phases, the decomposition
is an explicit input to `WaveProduct`.

## 4. An elementary superpolynomial family

Take one wave of each width 5,6,...,m+4. Its total width and primitive
period are

\[
N_m=\frac{m(m+9)}2,\qquad
P_m=\operatorname{lcm}(7,10,13,\ldots,3m+4).               \tag{5}
\]

Set r=floor((3m+4)/2) and L_r=lcm(1,...,r). For any prime power
a<=r with prime different from three, either a or 2a is one modulo
three and at most 3m+4. It occurs among 1,4 and the entries of (5).
Consequently the part of L_r coprime to three divides 4P_m.
The omitted power of three is at most r, so

\[
4rP_m\ge L_r.
\]

Every binomial coefficient binom(r,j) divides L_r: for each prime p,
the factorial valuation formula expresses its exponent as a sum of
at most floor(log_p r) terms, each zero or one. Some coefficient is
at least 2^r/(r+1), because their sum is 2^r. Thus

\[
\boxed{P_m\ge\frac{2^r}{4r(r+1)}
       =\exp(\Omega(\sqrt{N_m})).}                         \tag{6}
\]

No prime-distribution theorem is used in this lower bound. It already
rules out any polynomial period bound for the whole cap-four domain.
It does not imply a lower bound on the complexity of counting a period:
these very witnesses have the direct algorithm (4).

## 5. Connection with permutation orders: a matching growth scale

Let g(d) be the maximum order of a permutation on d letters. Equivalently,
it is the largest least common multiple of positive integers with sum
at most d. The classical estimate is

\[
\log g(d)\sim\sqrt{d\log d}.
\]

These facts are stated in the introduction of Deléglise, Nicolas and
Zimmermann, [*Landau's function for one million billions*](https://numdam.org/item/10.5802/jtnb.644.pdf),
Journal de Théorie des Nombres de Bordeaux 20 (2008), 625–671.
The connection to Snaperz below is a deduction using the proved wave
family, not a claim made in that paper.

Let F(N) be the largest period of a product of these waves of total
width at most N. The periods q_i=3n_i-8 have sum at most 3N. Therefore

\[
F(N)\le g(3N).                                            \tag{7}
\]

For the reverse comparison, start with any supplied permutation cycle
lengths l_i of total degree d. Remove the power of three from each
l_i, obtaining a_i. Skip a_i=1. If a_i is one modulo three, set
q_i=a_i; otherwise set q_i=2a_i. If this gives q_i=4, replace it
by 16. Now every q_i is at least seven and one modulo three, so
it is the period of the wave of width (q_i+8)/3. This width is at
most 4l_i, including the exceptional a_i=2 or 4 cases.

The resulting product has total width at most 4d and period divisible
by the original permutation order with its power of three removed.
That removed prime power is at most d, since some input cycle length
must contain it. Applying this to a permutation attaining g(d) gives

\[
F(4d)\ge g(d)/d.                                         \tag{8}
\]

The explicit embedding requires only repeated division by three; it
does not factor the supplied cycle lengths or construct an optimal
permutation. Existence of the optimum suffices for the asymptotic bound.

Equations (7), (8) and Landau's estimate prove

\[
\log F(N)=\Theta(\sqrt{N\log N}).
\]

The same order holds at every sufficiently large **exact** width N.
Use d=floor((N-20)/4); the constructed width W is at most N-20.
Every integer N-W>=20 is a nonnegative combination of five and six,
so additional U_5 and U_6 blocks fill the width and cannot decrease
the period. No corresponding upper bound for all cap-four cycles is
claimed.

## 6. Independent verification

The [saved audit](results/bounded-four-waves.json), reproduced by
[bounded_four_wave_audit.py](bounded_four_wave_audit.py), independently
constructs and replays the wave roots at all widths 5 through 128 and
at widths 503, 1000 and 1002. Every phase agrees with (1), every final
coordinate is zero, and the only occupancy-four phase is the last one.
No earlier root return occurs. The 127 component controls require
31,237 sweeps and 8,775,496 gate evaluations.

The 100-block consecutive family has total width 5,450 and primitive
period

    40138591124192117675108507564533440506340674004674835578182735228364306247048494685707947552000

(315 bits). Its endpoint at time 10^1000+1,234,567 is constructed with
zero literal sweeps and checked against the independently replayed
component endpoints. One additional full-state sweep checks the next
endpoint, costing 5,449 gates. The joint orbit is never traversed.

The audit also checks the elementary lower-bound divisibility and
permutation-order embeddings. Six unit tests cover all phases through
width 151, a complete 910-sweep product cycle with distinct supplied
phases, long-time composition, root parsing, invalid inputs, and the
binomial divisibility used in (6).

Constructor and validation work are separate. The audit hashes six
source files. Preliminary discovery catalogues through width thirteen,
formula probes, and unit tests are additional work outside its fresh
replay counters. The finite audit supports the implementation; the
all-width claims depend on the proofs above.

## 7. Research implication and limits

The transition from occupancy three to four supports a moving defect
whose round trip records the block width. Independent copies then
combine arithmetically into very long cycles. This is a concrete
mechanism for large periods with an inexpensive exact description.

All blocks here are silent. Their concatenations have a nonempty
surviving prefix and cannot lie on a canonical erodible cycle. Thus
this does not give a canonical period lower bound, a complexity
impossibility theorem, or the requested subexponential canonical
counter. It also does not classify the other cap-four cycles.

The [wave/suffix follow-up](wave-suffix-return.md) now resolves one
interaction with an arbitrary suffix, including exact endpoint, clock
and terminal visits. It reduces the interval to two shorter power
queries and returns a larger packet. The [closed packet counter](packet-return-counter.md)
handles those packets when the background is longer than the suffix,
including complete periods and terminal counts. A certificate of
canonical applicability remains missing. Increasing the catalogue
of independent silent products would not resolve that issue.
