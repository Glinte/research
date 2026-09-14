# Four parallel relaxations

The original objective remains exact canonical pulse counting from L in
exp(o(L)) bit operations. These four experiments are intended to diagnose
different obstacles; a result for a relaxed problem is not an algorithm
for the original one.

## Work allocation and acceptance criteria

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
