# Round 41: abelian event-count applicability audit

Status: in progress. The goal is an explicit faithful abelian construction
with a counting mechanism, or an obstruction to a precisely specified
construction. No subexponential algorithm is claimed.

## Initial findings

The source axioms require both commuting local state transitions and
order-independent output multiplicities. Being able to write additive
transfer updates is not sufficient: their enabling conditions matter too.
Source: Chan–Levine, *Abelian networks IV*, Section 3.1,
https://arxiv.org/pdf/1804.03322.

An all-length obstruction already strengthens the proposal's raw-gate
counterexample. For n>=3 there is a Catalan-valid closed gate execution
from R, starting with the prescribed first sweep, in which every gate is
used exactly n times. Yet the canonical sweep period p_n is greater than
n. Thus equal gate counts, mass balance, actual execution legality, and
the correct initial sweep together still fail to select the canonical
return when the remainder of the gate order is discarded.

Next: write the proof, audit explicit local processor candidates against
both abelian axioms, and test the witnesses independently. In particular,
distinguish a failed processor construction from a theorem ruling out all
possible auxiliary-state encodings.
