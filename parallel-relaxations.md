# Four parallel relaxations

The original objective remains exact canonical pulse counting from L in
exp(o(L)) bit operations. These four experiments are intended to diagnose
different obstacles; a result for a relaxed problem is not an algorithm
for the original one.

**Status: all four experiments completed and reviewed.** The branch numbers
below follow the user's relaxations 2 through 5. No canonical subexponential
algorithm follows from this batch. There are two constructive results and
two proved limitations that sharpen which methods deserve further work.

## Results

| Relaxation | Concrete result | Remaining canonical gap |
|---|---|---|
| 2. Short cycles | Exact fixed-period counting for growing width and mass L; a proved rational generating function at period 3 | Fixed temporal period does not select the canonical orbit; growing-period transfer cost is uncontrolled |
| 3. Boundary inputs | Exact physical responses to compressed zero/burst drives with composable ordered prefix guards | The guard fails at the canonical first reset; arbitrary feedback remains unsolved |
| 4. Certified bounds | Sound exact-prefix bounds and short-cycle exclusions, with proved limits on their accuracy | Cheap prefix abstractions leave a linear logarithmic gap; fixed short-cycle exclusions retain Catalan base 4 |
| 5. Near-canonical mass | A proof that flat affine repeats save at most a polynomial factor when M=L+O(1) | Recursively constructed or nonlinear summaries require a different construction |

### 2. A formula on the original growing state spaces

Let F_L(t)=#{x in C_L:A_L^t(x)=x}. For each fixed t, a bounded temporal-flux
alphabet gives a finite spatial transfer graph and a polynomial-time
height dynamic program in L. In particular,

\[
\sum_{L\ge0}F_L(3)z^L=\frac{1-z^2}{1-z-3z^4}.
\]

Thus F_L(3)=F_(L-1)(3)+3F_(L-4)(3), starting with (1,1,0,0).
The 14-state matrix identity proves the recurrence; it is not a numerical
fit. The period-three count at L=1,000,000 was evaluated exactly, yielding
a 729,528-bit integer. It counts all period-dividing-three states, not the
canonical period. At period four, an explicit all-width family proves
that the bounded-height argument no longer applies unchanged; the more
general generating-function construction is algebraic.

[Proofs and tests](short-cycle-counting.md),
[implementation](short_cycle_count.py),
[audit](results/short-cycle-counts.json).

### 3. Ordered physical drives that include long zero runs

For B_c(x)=A(x+c e_0), write x=(a,z). If every prefix satisfies
a+sum_(s<=t)(c_s-1)>=1, then

\[
B_{c_N}\cdots B_{c_1}(a,z)
=\left(a+\sum c_s-N,J^N(z)\right).
\]

The total drift and minimum prefix drift compose arithmetically under
concatenation and repetition. Together with injection saturation this
gives exact endpoints and random access with O(k^2) gate work plus input
summary arithmetic, including doubly compressed drives (0^b2^b)^q at
arbitrary width k. The canonical zero-input guard lasts only k-1 sweeps.

A second open carry-chain model has full timed-output and feed-forward
composition, but changes the memory wiring. A length-three counterexample
explicitly prevents applying that theorem to the physical canonical system.

[Proofs and scope](boundary-input-blocks.md),
[implementation](boundary_input_blocks.py),
[audit](results/boundary-input-audit.json).

### 4. Why the tested bounds stay wide

Exact prefix projection gives lower bounds by shortest abstract root
cycles, and upper bounds by counting completions after reachable-set
closure. The alternating checkpoint A_L^L R_L=(2,0,2,0,...) forces its
k-prefix upper bound to contain at least C_(L-k) full states. Its lower
bound is at most (L+1)^k. Consequently, for k=o(L/log L), the logarithmic
gap remains at least L log4-o(L).

The second variant subtracts exact short-cycle counts from C_L. For L>=3
this is sound for cutoffs at most L, since p_L>L. For any fixed cutoff B,
at most B(4-2^(1-B))^L states are excluded, which is o(C_L). It cannot
improve the exponential base of the upper bound.

The 91-record audit includes 60 completed prefix abstractions, 23 node
limits, and eight short-cycle exclusions. At L=250, all tested prefix
widths combined still leave about 468.9 bits of uncertainty in the period.

[Proofs and results](canonical-period-bounds.md),
[implementation](canonical_period_bounds.py),
[audit](results/canonical-period-bounds.jsonl).

### 5. A ceiling on flat affine acceleration

For either tested flat motif discovery policy, mass conservation and
nonnegativity imply

\[
\boxed{p\le M(M-2)E,}
\]

where E is the number of explicitly executed section returns. A nonzero
integer affine displacement exhausts some coordinate within M-2 motif
iterations. Because discovery pays for each motif and resets history
after a jump, those charges cannot be reused indefinitely. With M=L+O(1),
an exponential-period family still takes exponential explicit work.

There were zero jumps in 260 near-diagonal instances and zero in 65
older-motif variant cases. All 165 completed cases in the first scan were
checked by literal first-root sweeps and midpoint comparison. The older
policy does improve large-mass controls, so it was a substantive variant;
it does not evade the bound. Symbolic chambers near the diagonal produced
only fixed-width families and singleton masses, not an all-width identity.

[Proof and experiments](near-canonical-mass.md),
[variant implementation](near_mass_audit.py),
[near-diagonal audit](results/near-mass-near.jsonl).

## Assessment

The most useful constructive result for the original growing state spaces
is relaxation 2. Its missing ingredient is canonical root selection with
cost controlled as the temporal period grows. Relaxation 3 locates a
specific easy regime and the reset event a more general arithmetic
calculus must cross. Neither result supplies that missing construction.

Stop improving the flat affine motif search as the primary route to a
subexponential canonical algorithm, and stop widening these particular
prefix bounds just to improve constants. Those limitations are now proved
for the stated templates. More fixed-period generating functions would
also be structural results, not by themselves canonical counting progress.

All 149 new focused tests pass: 17 short-cycle, 49 boundary-input, 34 bound,
and 49 near-mass tests. Their independent checks include exhaustive small
Catalan cycles and projection edges, literal physical sweeps, arithmetic
guard domains, and explicitly rejected model mismatches. Changes are
committed locally; no remote is configured for this research repository.

## Original work allocation and acceptance criteria

1. **Short-cycle counting (relaxation 2).** Construct an exact transfer
   calculation for F_L(t)=#{x: A_L^t(x)=x} on Catalan states. Validate it
   independently against full small-state enumeration, and measure its
   dependence on L and t. Seek symbolic structure if the direct version
   grows too quickly. Counting fixed points does not identify the root's
   orbit.
2. **Prescribed boundary inputs (relaxation 3).** Specify an exact open
   block and a compressed input class. Compute its endpoint and ordered
   output, then test closure under concatenation and feeding outputs to
   another block. Preserve timing; unordered output counts are insufficient.
   Attempt a concrete variant if the first input class fails closure.
3. **Certified canonical bounds (relaxation 4).** Keep M=L and construct
   sound, efficiently computed period or pulse bounds. Compare them with
   the trivial state-count bound and literal small canonical periods.
   Distinguish narrow bounds from lower bounds obtained just by simulating
   a prefix. If the natural abstraction is vacuous, test a stronger one.
4. **Near-canonical mass (relaxation 5).** Let width grow with M=L+d for
   fixed small d. Audit exact arithmetic acceleration, certification domains,
   and work limits. Test whether the existing successful high-mass regime
   reaches this strip; bounded or singleton chambers are not uniform formulas.

Each branch will report a mathematical specification, tested implementation
where appropriate, failures and variants, and the exact remaining gap to
canonical counting. Reuse prior results and respect their documented
obstructions. Do not turn a work-limit result into a nonexistence claim.

Agents work on disjoint new files. The coordinating agent reviews and
commits each completed piece, then records the comparison here. The local
research repository has no remote; the parent index is not modified.
