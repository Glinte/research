# A Fredkin sweep and an idle-layer clock

There is a binary representation of the scheduled sweep using the
single reversible move 110 <-> 101. Controlling by **particle rank**
gives a sequence of adjacent involutions. Every ordering of these
involutions is conjugate to the original sweep, preserving the root
and the entire last-particle word. In particular we can use two layers
of disjoint gates.

**Counting rule.** From gaps (0,...,0,n), alternate the two layers,
starting with the one touching the last gap. Stop when every gate of
the current layer is idle. Counting this last layer, the number of
layers is exactly p_n. If it is even and the last gap equals one,
epsilon=1. In every other case epsilon=0.

This is an exact layer clock, with a local stopping test and no
midpoint replay. The [literal counter](facilitated_sweep.py) still
uses p_n layers.

## The binary action

Use the [binary encoding](binary-sweep-transducer.md) V with one zero
between each pair of occupancy runs. On every finite binary input,
apply a Fredkin gate at each successive position from left to right.
At a one, swap the following two bits if both exist. A zero does
nothing. This implements the ordinary sweep exactly.

Indeed an empty first run emits a zero unchanged. A run of a>=2 ones
with a separator after it emits a-1 ones and a zero, leaving a further
one in front of the next run. Only the penultimate control in the
first run needs to make that swap. At a single leading one, the
separator passes successively through the entire next run of b ones,
leaving b+1 ones and the zero, followed by another zero if there is
another run. These are precisely a pull and the ensuing idle gate.
A final run without a separator is unchanged. This proves the claim
inductively. On a Catalan input we can use W=V||0 since the extra
gate against an empty last cell is inert.

This local conditional exchange is also the occupation action of
the nearest-neighbor particle-conserving East gate at angle pi/2.
[Brighi, Ljubotina and Serbyn, section 4.3, equations 19–20](https://arxiv.org/pdf/2210.15607)
use a circuit combining three- and four-site gates. Here only the
three-site gate is used, in the specified successive order. A result
for their layered circuit would need a further argument to apply here.

### A cyclic binary tape

On all words with n ones and n+1 zeros, conditionally swap bits two
and three at a leading one and then rotate left one position. Call
this turn T. It is a permutation. There is a bijection

    (x,s) -> T^s(W(x)||0),    x in C_n,  0<=s<2n+1.

Under this bijection T advances s and applies A on wrapping around.
In particular its cycle lengths are precisely 2n+1 times the lengths
for A, including multiplicities.

For a proof, view a one as +1 and a zero as -1. Each circular word of
sum -1 has a unique starting point with all proper prefix sums
nonnegative. Cut just after the first global minimum of prefix sums,
including the endpoints and reading the end as the start. Prefixes
through the wrap are nonnegative because earlier sums were strictly
higher than the minimum. Conversely the proper prefix inequalities
force exactly this minimum, with a cut at the end if the given word
already has the property. Such words have form W(x)||0 and end in two
zeros. A controlled swap preserves this marked cut. It cannot change a
triple straddling the cut since its control is zero, and both patterns
110 and 101 stay weakly above their starting height with the same net
rise. Thus the cut records the phase of a turn. In one complete round
we execute the binary sweep and the two final controls are idle.
This proves the claim, using invertibility to recover x at each phase.

## Particle gates and reordering

Let p_1,...,p_n be zero-based particle positions, with p_(n+1)=n.
The gaps z_i=p_(i+1)-p_i, 1<=i<=n, sum to n and have each prefix
sum at most its length. A Fredkin control on particle i only moves
particle i+1. The swap never moves a one over another one. Thus as
the scan advances, each successive particle is used exactly once as a
control, allowing harmless final idle controls. The induced gate H_i
for i<n acts on (z_i,z_(i+1)) as

    (0,b) <-> (1,b-1)     for b>=1,

fixing all other pairs. Equivalently, with l=p_i and r=p_(i+2),
toggle p_(i+1) between l and l+1 if r>l and the current position is
one of those two. This preserves legality since l<=i-1. The classical
order applies H_1 through H_(n-1). This form also follows by simplifying
the [velocity table](controlled-peak-recursion.md).

Now choose any order of the n-1 gates, repeated every round. Let B
be that round. For n>=2 set d_n=d_1=0 and compute offsets backwards

    d_j = d_(j+1) + [H_j occurs before H_(j-1)],     n-1>=j>=2.

Define R(x) by taking particle j from ordinary time d_j, in its original
rank. The list is ordered. Indeed p_j(t+1)<=p_(j+1)(t) follows from
the update with old right neighbor, and the initial particle is fixed.
All individual Catalan bounds still hold. Then

    B R(x) = R(A x).                                       (1)

At H_(j-1), the left neighbor has ordinary time d_j+1. It either
already updated from d_j or has offset d_j+1. The right neighbor
has ordinary time d_j, having updated from d_j-1 if necessary. The
fixed outer neighbors satisfy either timing. These are exactly the
two arguments used by the ordinary gate at time d_j. Induction in
the chosen gate order proves (1).

If R(x)=R(y), iterating (1) gives equality of each ordinary particle
at every time from its offset onward. At the maximum offset the full
ordinary states agree. Invertibility of A proves x=y, hence R is a
bijection. Since d_j<=n-j, particle j is still at site zero at that
offset on the initial root expansion. Thus R fixes the root. Since
d_n=0, it also preserves the last position, including the terminal
indicator [z_n=1], at every time. Width one uses the identity.

This argument permits reordering by particle rank. Arbitrary permutations
of the spatial three-bit gates are a different operation.

## Proof of the stopping rule

Partition the H_i by the parity of i. Let U contain H_(n-1) and V
contain the others, with both empty at n=1. Within each layer the
pairs are disjoint, so the layers are involutions and a fixed layer
means all its gates are idle. V fixes the root. The full round V U
has ordinary period p=p_n there by (1).

Write z(t) for the gaps after t layers, beginning at the root. Since
z(2p)=z(0) and V fixes the root, z(2p-1)=z(0). Undoing successive
layers in reverse order gives

    z(2p-1-t)=z(t),    0<=t<2p.

In particular the p-th layer is idle. Conversely, an idle layer at
index j, counting from one, forces the next j-1 layers to retrace
the preceding j-1 updates in reverse. This reaches the root at
2j-1, and the next V is idle too. Thus p divides j, proving the
first such j is p. For even p, after p layers the state is precisely
at round p/2 and z_n=1 reads the original midpoint. The usual pulse
formula is (1+epsilon)p-n+1.

The literal evaluation costs O(n*p) gap operations on O(log n)-bit
registers and an O(n)-bit counter. The idle test gives a target for
a faster computation. It does not bound p or skip an unknown interval.

Run `python -m unittest test_facilitated_sweep`. Tests compare every
binary word through length twelve, all Catalan gap updates through
width nine, all cyclic tape phases through width seven, every rank
order at all canonical phases through width seven, and full period
and midpoint counts through width 32.
