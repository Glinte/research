# Weighted arithmetic return operators: parameterized variants

Status: active construction attempt. The objective remains the complete
canonical pulse count in exp(o(n)) bit operations. Small-block formulas
alone do not meet that objective.

## Construction plan

Start with the same sweep on k cells but allow arbitrary total mass M.
Use the section (a,0,c,z), a>=2. Its first return has duration a and
again has second coordinate zero and first coordinate at least two.
This makes the duration an integer parameter, while keeping the adjoining
cells coupled.

With u=a-2, the induced unweighted state has one fewer coordinate and
total mass M-2. For k=3 its map swaps two coordinates. For k=4 its map
permutes three coordinates, with the permutation selected by zero tests.
These are starting examples of arithmetic weighted blocks.

The planned variants address different possible failures:

1. **Uniform variable-mass formulas.** Symbolically follow the induced map
   from the root with one large mass parameter. Accelerate the repeated
   injection operator algebraically. Record every inequality needed by
   the formula and prove the first-return claim.
2. **Parameter chambers.** If one formula requires M larger than the
   canonical value k, split the parameter domain instead of applying an
   invalid formula at M=k. Track the cost and number of resulting cases.
3. **Further induction of the weighted map.** If the section orbit itself
   grows too large, seek a smaller arithmetic return section of that map.
   Preserve its weights and the information required for the physical
   midpoint. Evaluate total construction cost, not only the new iteration
   count.

The checkpoint maps in the existing ledger already show why an exact
return map alone is insufficient. These variants must supply new
arithmetic evaluation or composition, rather than merely change sections.
The existing lex/ECO interval-ranking failure also remains in force.

No compact all-length representation or subexponential complexity bound
has yet been obtained.
