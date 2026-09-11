# Round 39 — selective template refinement

Date: 2026-09-11. Work in progress.

Test whether splitting selected merged template nodes can isolate the root
cycle with fewer intermediate variables than uniform history expansion.
Start from the proved root-color domain, synthesize exact invariants after
refinements, and retain their common root level set. Account for candidate
search as well as accepted template size. No orbit traversal is allowed in
the constructor; use the scalar reference only for independent validation.

Initial implementation target: split a node by its incoming edges, retain
all accepted prefixes, and re-solve the exact streaming constraints. Use
bounded search when one split does not yet expose an invariant. A successful
small experiment will not constitute a subexponential complexity bound.
