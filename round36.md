# Round 36 — arithmetic distance certificates

Date: 2026-09-11. Priority: exact subexponential pulse counting.

## Experiment contract

Direct iteration of `P -> P union A^{-1}(P)` from `{R}` adds exactly one
canonical phase until saturation. A compact set representation alone cannot
make that iteration subexponential in L when p is exponential.

This round tests a stronger arithmetic representation: a sparse multi-valued
decision diagram with integer edge offsets, representing the exact remaining
distance `d(A^t R)=(-t mod p)` on the canonical orbit. Two residual functions
share a node when their domains match and their outputs differ by a constant.
This is a different representation from an unweighted one-hole tree grammar.

The experimental constructor will enumerate the orbit. **It is an oracle
diagnostic for representation size, not a proposed fast counting algorithm.**
Even excellent compression would still require a fast uniform constructor.

The useful test is whether the resulting certificate can be verified without
enumerating its represented states, using the local sweep gates. Measurements
must include construction time, reachable nodes, edges, verification time,
and intermediate growth. A binary counter provides a positive control for
exponential phase compression by additive offsets.

The stop condition is lack of useful compression as p grows. Do not substitute
large-scale simulation or adjacent structural theorems for the counting goal.
