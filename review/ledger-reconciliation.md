# Reconciliation of the supplied overview

The user supplied the 75-section “Snaperz Extenders: a self-contained
research ledger and mathematical overview” during preparation of this
packet. It is background source material. Its status labels and long-run
measurements are not newly certified by receiving or restating it.

The short problem statement preserves the exact local rule and counting
target, with the following qualifications for an external reviewer.

| Overview item | Treatment in this packet |
| --- | --- |
| Sections 1 and 70: numerical success probabilities | Omitted. No calibration, probability model, or evidence justifying those percentages was supplied. |
| Sections 2–3: Catalan states and reachability | C_n is the admissible state space. The states visited from R_n form its canonical orbit, which can be a proper subset: p_4=6 while |C_4|=14. |
| Sections 4–5: B_L defined using t>=0 and p_L=B_L+L-1 | The identity holds for L>=2. At L=1, E_1=R_1, so that hitting-time convention gives B_1=0, while p_1=T_1=1. The packet defines p_n directly using a positive return time. |
| Section 7: final-descent height | For zero-based coordinates, h(x)=n-max{i:x_i>0}=1+(number of trailing zeros). Thus h=1 means the final coordinate is positive. Counting trailing zeros alone introduces an off-by-one error. |
| Section 8: exponentially long canonical orbits | Large finite periods and descriptive exponential fits are evidence about measured instances. A general exponential lower bound on p_n has not been proved here. |
| Sections 12 and 64: dead compression routes | Preserve the distinction between measurements and representation-specific theorems. Round 42 supplies an all-length lower bound for ordinary branch-word grammars; it does not exclude every grammar, quotient encoding, or counting representation. |
| Existing whirling/winching effort | The first review draft missed the Round 14 source audits. They already contain the guarded-swap factorization, rotating-frame tests, and defect measurements. Round 53 recovers that provenance and excludes four specified ordinary-whirling actions at n=3; it does not discover whirling as a new lead. |
| Sections 6 and 68: Lean status | The sibling source contains the termination theorem and a Catalan sweep equivalence. This review did not rebuild it. The new counting and encoding claims are written proofs, not Lean theorems. |
| Sections 49–50 and 70–73: persistent contact implies permanent front | A positive contact proved to persist in every cap would imply nonemptiness. A proof limited to period 64 or surgery depth 192 would still need to handle any future bulk-period doubling. No all-width firewall theorem is supplied. |
| Section 48: equal-size cancellation marked V/C | Round 54 now gives a written all-width proof, from a universal inverse-gate emission lemma. It also proves that every shrinking transition is a sweep followed by rightmost-peak deletions. The proof is in the project's `cap_cancellation.md`; it is not formalized in Lean. |
| Sections 49–50: firewall evidence | Round 54 reconstructs the width-250000 cap and the 46-cell factor's 304508-cycle. It distinguishes a preserved infinite-stream prefix from a persistent cap contact and excludes a cap-only invariant required to survive every admissible power-of-two bulk realization. The actual canonical joint cap/bulk trajectory is not excluded. |
| Sections 49–50: permanently fixed deep contacts | Round 55 proves that every fixed canonical carrier contact eventually disappears. A fixed cap contact can persist forever only if it reaches the cap's endpoint size infinitely often. Thus permanent protection of one strict interior cut is ruled out; a changing contact certificate or another invariant remains possible. The written proof is in the project's `contact_episodes.md`. |
| Section 70.1: permanent-front positivity | Still open. Round 55 gives the exact extinction condition mu=1 and M_C^2(a)=a, with M_C the actual bulk's one-lap carry map. A sufficient next target is to exclude the same periodic-carry condition at every canonical mu=3 state, which would prove mu>=3 inductively. Only the initial examples of this barrier have been checked. |
| Sections 57–62 and 70: length 69 still only phase evidence | Later Round 44 gives a computer-assisted finite period proof using reflection and explicit return evaluations. Rounds 45–46 make the infinite-family gap precise and rule out the fixed 834-return extension outside n=69 in its stated range. They do not give a subexponential algorithm. |
| Sections 72–73: future priorities | The user subsequently selected permanent-front positivity, pursued in Rounds 54–55. The user declined outreach on 15 September 2026; research remains internal. Rounds 47–52 add rotor constructions and precise obstructions absent from the older overview; its priority ranking is not adopted automatically. |

The structural overview contains many more claims about ECO lifts,
reversors, conjugacies, transposed carriers, and the transient cap. They
are useful follow-up material, but a first reviewer should not have to
accept all of them before recognizing the local rule. The packet therefore
starts with a self-contained finite permutation and a small selection of
proofs whose dependencies are explicit.

The original project ledger in `notes.md` has not been overwritten or
silently relabelled. This reconciliation records the scope changes without
turning supplied conjectures or computational evidence into theorems.
