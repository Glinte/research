# Unbounded erodible width at ordinary period 21

**Theorem.** Let juxtaposition mean concatenation of occupancy words, and set

    U = (4,0,0,2,0,0,2,1,2,2,1,0,0,0),
    V = (1,2,0,2,0,2,0,4,0,0,1,1,0,2,1,2,2,1,0,0,0).

For every integer k>=0, the state U V^k is Catalan and erodible, has width
14+21k, and has ordinary primitive period exactly 21. Erasure here means
applying the ordinary sweep and then deleting a terminal one until empty.
It does not mean that the ordinary sweep loses mass.

Consequently the conjecture that every erodible ordinary period is at
least its width is false. The stronger
[integer contact conjecture](contact-lattice.md) is also false: at k=1
the contact matrix has 21 rows and 35 columns, all columns nonzero, and
rank exactly 21. More generally its rank is at most 21 at arbitrarily
large widths. This does not contradict the proved prime-cycle or
occupancy-at-most-four cases; the width-35 orbit reaches occupancy eight.

This is an ordinary orbit family, not just a full/stopped projected loop.
It settles the previously open existence of an infinite erodible family
at a fixed temporal period. It does not identify canonical root periods
or provide the requested subexponential pulse counter.

The [full completion follow-up](particle-pump-completion.md) now supplies
compressed ordinary endpoints and exact terminal counts as well as clocks.
It proves unbounded completion winding 3k+2 on this family and excludes
literal repeated frontiers on canonical full-period histories.

## 1. Particle profiles and exact boundary requirements

Number particles from 1 to n, with zero-based positions p_i(t), and put

    H_i(t) = i - p_i(t),              t in Z/21Z.

The Catalan conditions are H_1=1, H_i>=1, and

    g_i(t) = 1 + H_(i-1)(t) - H_i(t) >= 0.

These imply nondecreasing positions and H_i<=i. Particle velocity is
v_i(t)=H_i(t)-H_i(t+1). The
[proved carrier rule](controlled-peak-recursion.md#3-ordered-particles-and-the-bounded-carrier)
computes v_i from g_i, v_(i-1), and the next-join bit

    s_i(t) = [p_(i+1)(t)=p_i(t)].

At the last particle, ordinary dynamics uses s_n(t)=0. A frontier
(H_i,q_i) records the height profile and, at each phase, the exact set of
next-join bits compatible with the required velocity: q=-1 permits both,
q=0 permits only zero, and q=1 permits only one. The first particle is
fixed at zero and has q_1=-1.

Adjacent frontiers (H,q),(K,r) are compatible precisely when, at every
phase, the gap 1+H-K is nonnegative, its zero/nonzero indicator satisfies
q, and the carrier rule gives velocity K(t)-K(t+1) for exactly the join
bits recorded by r. An ending frontier permits an ordinary boundary
precisely when none of its requirements is one.

For a proper cut j, its prefix mass equals j exactly when
p_(j+1)=j, equivalently H_(j+1)=1. Thus every profile having minimum one
means every proper cut contacts zero somewhere on the cycle. The
[prefix-contact theorem](periodic-contact-transfer.md#1-the-erasure-core-is-visible-in-the-orbits-minimum-prefix-surpluses)
then proves erodibility.

## 2. A finite all-k certificate

The [certificate](results/period21-particle-pump.json) supplies two words
of temporal frontiers, B of length 14 and W of length 21. Its entries are
small integers; every temporal profile has length 21. The
[verifier](period21_erodible.py) checks the following finite equations:

1. B starts with ((1)^21,(-1)^21).
2. Every height profile has minimum one and cyclic steps in {-1,0,1}.
3. Every adjacent pair in B W satisfies the exact carrier/boundary rule
   above, at every temporal phase: 34*21=714 local checks.
4. The final frontier of W equals the final frontier of B, and permits
   the ordinary right boundary.
5. The 21 temporal vectors of the first 14 heights are pairwise distinct.
6. At phase zero, decoding B gives U and decoding W relative to its own
   particle indices gives V.

Items 3 and 4 prove that B W^k is compatible for **every** k>=0:
each additional W starts from exactly the same frontier, with no temporal
phase shift. Every such word has both ordinary boundary conditions.
The carrier theorem therefore proves that the decoded histories are
actual closed ordinary 21-sweep trajectories. Item 2 and the contact
theorem prove erodibility. Item 5 proves primitive period 21, independently
of k. Item 6 identifies the time-zero state as U V^k: each W adds 21 to
the particle indices and hence translates its positions by 21 cells.
Both relative position words are Catalan, so no block crosses the
time-zero concatenation boundary.

This is a finite certificate for a repeatable local identity, rather
than an extrapolation from tested widths. The phase-zero occupancy
concatenation need not persist at other phases: particles can cross its
boundaries. It is the **particle frontier** that repeats exactly.

## 3. Independent checks and scope

The tests use the separate scalar gate implementation to verify every
phase and the first return at k=0,1,2,3,10 (widths 14,35,56,77,224).
They also check every contact column and actually erase every source to
empty. The width-35 contact lattice has exact rank 21. A corrupted join
requirement is rejected by the finite verifier.

Run:

    python -m unittest test_period21_erodible

The [particle transfer audit](particle-contact-transfer.md#4-fresh-verification-and-the-first-infinite-case)
also supplies a width-22, period-21 erodible counterexample and certifies
that no smaller width violates p>=n. The family above is retained because
its explicit repeated block proves unbounded width.

The discovery came from exploring contact-normalized **particle**
frontiers at a supplied period. The old cell-flux transfer had exhausted
its budget at period 21. A completed particle quotient found 48,560
frontiers and a spatial loop of length 21 with zero phase shift. The
finite certificate above can be checked without rerunning that search.

## 4. An exact block-erasure transformation

The same certificate gives a closed erasure clock, rather than just a
periodic ordinary trajectory. Write F_k=U V^k and let G denote sweep
followed by terminal-one deletion. For 0<=t<21 define

    d(t) = 54-t + 21 [t>=8].

**Reduction theorem.** For every k>=1 and every such phase,

    G^d(t)(A^t F_k) = A^12 F_(k-1).

Exactly 21 particles have been deleted on this segment. In particular,
d(12)=63, so all subsequent copies use the same phase and cost 63 sweeps.
The complete erasure time is

    H(A^t F_k) = 63k + 37-t + 21 [t>=8],
    H(F_k) = 63k+37.

**Proof.** Balanced-prefix coupling makes the next deletion from current
width j occur at the next strictly positive time when cut j-1 is
balanced in the ambient ordinary orbit. In particle coordinates this is
the next time H_j=1. Starting from phase t, apply these next-contact maps
in reverse order to the 21 profiles in W. The finite certificate gives
elapsed time d(t) and final phase 12 for every t. This calculation is
independent of k because those temporal profiles repeat exactly.
After 21 deletions the remaining particle profiles are B W^(k-1), so
coupling identifies the actual endpoint with A^12 F_(k-1).

The same finite next-contact calculation through B gives
H(A^t F_0)=37-t+21[t>=8], in particular H(A^12 F_0)=46. For k>=1,
the total is d(t)+63(k-1)+46, as claimed. The verifier checks all 21
finite phase maps, and independent scalar tests check both the endpoint
reduction and complete erasure clocks at multiple widths and every phase.

The ordinary terminal-one count is six per period for every k, since
the final particle profile is unchanged. This is an actual repeatable
transformation with a known endpoint and clock. Its restriction to this
fixed-period family is essential; it does not yet reduce canonical-root
computations. On a compressed input k the clock needs only O(log(k+1))
bit work, while explicitly outputting F_k costs its width.
