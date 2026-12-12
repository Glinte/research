# Boolean weights do not repair pairwise occupation counting

Requiring every occupation weight to be exactly zero or one does **not**
make pairwise stationarity an exact characterization of the canonical
orbit. There are now two different certificates:

* **Infinitely many widths, full Catalan domain:** for every
  n=16q+r, q>=1 and r in {0,1,2}, a genuine set K_n contains the root,
  satisfies stationarity for every function of any one or two cells,
  and has cardinality p_n-178. At n=16q it also has the **exact same
  terminal-one count** as the canonical orbit.
* **Erodible domain, width fourteen:** a set of 126 distinct erodible
  states contains R_14 and satisfies all these stationarity constraints,
  although p_14=198. Its terminal-one count is 44, versus the true 12,
  so it also preserves the correct terminal parity.

These are Boolean sets, with no repeated states or fractional weights.
The infinite family includes nonerodible states and is rejected by an
erodibility filter. The finite erodible certificate does not establish
failure at infinitely many erodible widths or preserve the exact M_n.
Neither certificate is supported entirely on the canonical orbit.
The [width-28 follow-up](canonical-trade.md) gives a Boolean set
entirely on the packed orbit with the exact terminal count.
An additional promise of membership in the sixteen-zero suspension is
also not refuted by these certificates: the erodible example has width
fourteen, while the infinite family fails erodibility.

The [previous theorem](pair-marginal-obstruction.md) instead supplied
all-width counterexamples supported on O_n, but used either weights two
or fractional weights. These scopes must not be conflated. The new
result closes the Boolean escape on the full domain, and shows that
Boolean weights plus erodibility are not universally sufficient either.
It does not prove general counting hardness or supply a subexponential
algorithm.

## 1. What is ruled out

For a chosen domain D containing O_n, consider

    minimize |K|, over sets K subset D with R_n in K,
    subject to sum_(x in K) f(A_n x) = sum_(x in K) f(x)
               for every unary or pair function f.                 (1)

Arbitrary nonlinear tables on arbitrarily distant pairs are allowed.
The actual canonical orbit is feasible with size p_n. A smaller feasible
set refutes exactness of this minimum, regardless of the algorithm used
to solve the optimization problem. The theorem is about balance of input
and output statistics, not agreement with the unknown true orbit's pair
histograms. Adding exact full-state invariance is outside this model.

At every n divisible by sixteen, even supplying the true terminal count
M_n in (1) does not exclude our false set. Consequently the section-parity
identity alone cannot repair this relaxation. For r=1 the terminal count
changes by 178 and its parity is preserved; for r=2 it changes by 89 and
its parity changes.

## 2. Orbit-segment surgery and cube cancellation

For an arc [u,A u,...,A^(l-1)u], stationarity residuals telescope:

    sum_(t=0)^(l-1) [f(A^(t+1)u)-f(A^t u)] = f(A^l u)-f(u).         (2)

Start from O_n, remove some of its disjoint arcs, and insert disjoint
arcs from other cycles. The resulting occupation is Boolean provided
the inserted states are outside O_n. Its balance defect depends only on
the arc endpoints.

Our endpoints form a three-bit cube, with each coordinate depending on
at most one bit. Give vertex b the charge

    delta(b) = -(-1)^(b_1+b_2+b_3).                                 (3)

Any pair observation depends on at most two bits. Summation over the
remaining bit cancels, so (3) annihilates every required f. The finite
checks establish that the arc boundary is exactly this signed cube.
This proves (1), while direct histogram checks independently verify the
small resulting sets. A triple observation detects each certificate;
that does not prove that all triple constraints would suffice generally.

## 3. The sixteen-cell seed

Let B_s=A_16^s(1^16). The primitive canonical period is 466, the states
B_0,...,B_435 are distinct, and B_s ends in zero for 1<=s<=435. The
following choices give eight Catalan states U_a || V_b || W_c:

| Block | Choice 0 | Choice 1 |
|---|---|---|
| U, length 2 | (1,3) | (3,1) |
| V, length 4 | (0,0,1,3) | (1,1,0,2) |
| W, length 10 | (0,0,1,3,1,3,0,0,0,0) | (0,0,1,5,1,1,0,0,0,0) |

Four are on the canonical history:

| Vertex | Time from all ones | Charge |
|---|---:|---:|
| 001 | 66 | +1 |
| 110 | 76 | -1 |
| 111 | 108 | +1 |
| 000 | 366 | -1 |

Remove the half-open arcs [B_66,B_76) and [B_108,B_366), containing
10+258=268 states. Insert the arcs

    011 --24 sweeps--> 010,
    101 --66 sweeps--> 100,                                         (4)

including their starts and excluding their ends. Their 90 states are
distinct, and lie on separate cycles of periods 28 and 328. Every state
of both cycles ends in zero. Thus both cycles are nonerodible and cannot
meet the canonical orbit. The root is outside the removed arcs.

The boundary of this modification is exactly (3). The new set has
466-268+90=288 states, with exactly the same two terminal-one states as
the true canonical orbit. No optimizer output enters these facts:
all eight endpoints, the four arcs, and the two auxiliary cycles are
replayed with the literal physical sweep.

## 4. Extension to infinitely many widths

Write n=16q+r, q>=1, r in {0,1,2}. Define

    T_0(s)=(),
    T_1(s)=(1),
    T_2(s)=(1,1) for even s, and (2,0) for odd s.

During the certified interval, block boundaries are inert: after each
sixteen-cell internal sweep, its final cell is zero. The boundary gate
therefore does nothing. Induction gives the actual canonical history

    A_n^s(1^n) = (B_s)^q || T_r(s),       0<=s<=435.                 (5)

Repeat the two removed arcs using (5). They still contain 268 distinct
canonical states. They do not contain R_n: at n=16 this is checked in
the primitive cycle, and for n>16 their head is at most 16<n.

For each auxiliary arc C_0,...,C_l in (4), insert

    (C_t)^q || T_r(t),                    0<=t<l.                   (6)

These are actual sweep arcs, because each entire auxiliary cycle ends
in zero. Their first sixteen-cell block distinguishes the 90 inserted
states and separates the two auxiliary cycles. More strongly, the
first 16q cells never emit a terminal unit. Erasing dynamics removes
the r-cell tail and then remains at width 16q forever. Hence every
inserted state is nonerodible and lies outside O_n, at every q.
Here we use the established [erasure invariant](eroding-prefix-invariant.md):
the canonical orbit is erodible, while a permanent balanced prefix is not.

All four canonical endpoint times and both inserted arc lengths are
even. The tail at all eight endpoints is consequently the same 1^r.
Each repeated-block coordinate still depends on just one cube bit;
the tail coordinates are constant. Cube cancellation therefore holds
for **every pair across the entire n-cell sequence**, including pairs
in different copies. It follows that

    K_n = (O_n minus the 268 removed states) union the 90 inserted states

is Boolean, root-containing, pair-stationary, and has size p_n-178.

For r=0 every changed state ends in zero, so M_n is unchanged. For r=1
every changed state ends in one, so the deficit is 178. For r=2 exactly
half of each even-length arc ends in one, so the deficit is 89. This
also establishes the stated parity qualifications.

The proof does not require constructing O_n at large widths or assuming
any growth rate for p_n. It is an obstruction to the proposed equations,
not a fast construction of K_n: the definition still uses O_n.

## 5. A separate erodible certificate at width fourteen

Use these block choices instead:

| Block | Choice 0 | Choice 1 |
|---|---|---|
| U, length 10 | (1,1,1,1,3,1,0,0,1,1) | (4,1,1,1,1,1,1,0,0,0) |
| V, length 2 | (1,1) | (2,0) |
| W, length 2 | (1,1) | (2,0) |

Use the opposite cube charge, delta(b)=(-1)^(b_1+b_2+b_3). The canonical
arc 000 --> 111 has length 145, beginning at phase 27 from R_14 and
ending at phase 172. Remove it, then insert

    001 --15 sweeps--> 101,
    010 --15 sweeps--> 110,
    100 --17 sweeps--> 011.                                         (7)

The inserted arcs lie on noncanonical cycles, are pairwise disjoint,
and contain 47 states. Cube cancellation proves pairwise stationarity
of the resulting 198-145+47=100 state set. It has 41 terminal-one states,
whose parity differs from the canonical count 12.

To preserve parity as well, include the complete 26-state cycle through

    (1,1,1,1,3,0,1,0,3,1,0,0,1,1).

This cycle is disjoint from both O_14 and the inserted arcs, is erodible,
and has three terminal-one visits. A complete cycle has zero stationarity
defect for every observable. Adding it therefore preserves all balance
equations and Boolean weights, while giving the final counts

    |K_14|=100+26=126 < 198=p_14,
    M(K_14)=41+3=44 == 12=M_14 (mod 2).                              (8)

Exactly 53 states retained from O_14 remain in the final set. Literal
erasure trajectories certify all 126 states as erodible, and direct
input/output histograms check all 105 unary/pair marginals. This refutes
(1) with D=E_14 even if the correct epsilon is supplied. Supplying the
exact M_14 would reject this particular finite example.

## 6. Reproduction and next constraint

The [standard-library verifier](boolean_pair_obstruction.py) freezes
only the cube blocks, arc lengths, and short auxiliary cycles. Run:

```bash
python -m unittest test_boolean_pair_obstruction test_pair_marginal_obstruction
python boolean_pair_audit.py results/boolean-pair-obstruction.json
```

The [audit](results/boolean-pair-obstruction.json) checks larger lifted
histories and streams complete width-32 and width-50 root cycles to
verify the predicted count changes and separation of the added states.
It records source hashes and explicit replay lengths. Search results
reporting infeasibility or reaching time limits are not proof inputs.

The useful next question is exact higher-order compatibility with a
controlled counting cost. Scaling Boolean pair-balance optimization on
the full Catalan or erodible domains cannot be justified as an exact
counter by these constraints alone. An exact countable canonical
predicate remains a valid route; so does a new occupation formulation
that excludes the exhibited segment exchanges. Simply increasing the
observable order has no demonstrated subexponential construction bound.
