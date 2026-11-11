# Extending the six-return thin transfer

The thin transfer previously required A>=8. Its full proved domain is
now A>=2. This resolves an unbounded repetition encountered while trying
to extend the Q-return table to small b, including Q(12,0,c).

Let H(u,A,d)=(1,1,u,1,A,2,d), with u>=3, A>=2 and d>=2.
Its mass is M=u+A+d+5. Six positive head-one returns give

    H(u,A,d) -> H(u+1,A,d-1),
    elapsed=M+8,
    terminal visits=8+[u=3]-[d=2].

There is no Q=(1,1,b,1,a,c,1) visit before the endpoint. The endpoint
is in Q exactly when d=2. The [certificate](seven_boundary_thin_transfer.py)
checks four unbounded source domains, split at u=3 and d=2. It derives
all endpoints and weights from the native head-one transition and
terminal observation rules. There are 60 final boxes and 148 symbolic
pre-states. In particular, the extension is not inferred from finitely
many values of A.

Summing r=d-1 transfers gives the positive first Q visit:

    H(u,A,d) -> (1,1,u+d-1,1,A,2,1),
    elapsed=(d-1)(M+8),
    terminal visits=8(d-1)+[u=3]-1,
    head-one returns=6(d-1).

The u=3 correction can occur only on the first transfer; the d=2
correction occurs only on the last one. The endpoint and weights take
a bounded amount of binary arithmetic to evaluate.

The symbolic compiler and the independent numerical macro executor
accept `thin_lower=2` to select the extension. Their default remains
eight, preserving the existing return tables and their certificates.
Both reject unsupported lower bounds.

Four new tests pass, including 84 independent ordinary first-Q passages
with A=2,...,8, a large Q(12,0,c) control, and guard rejection. All nineteen
related a=3 and bulk tests also pass. The three affected saved audits
have been rerun, with unchanged mathematical results and updated source
hashes.

This does not close all small boundary cases. Extending the compiler
to every b>=1,a>=0,c>=0 still encounters unsummed passages when c is
small, including Q(b,2,1) and Q(b,2,4). The extension supplies a proved
transfer needed by the wider construction; it is not a complete orbit
counter or a canonical period bound.

```sh
python seven_boundary_thin_transfer.py
python -m unittest test_seven_boundary_thin_transfer -q
```
