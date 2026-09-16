# Round 44: reconstructing the length-69 phase-selection problem

Date: 2026-09-14.

**Result:** a proved factorization of the checkpoint reflection for every
13-cell Catalan tail, giving the exact phase law q -> 69-q modulo 129.
Two independent finite evaluations of the 834-return map then prove that
phase 23 is its unique reflection-consistent input. The resulting return
identity and two short non-return checks give p_69=1,125,011 and
T_69=1,124,943 without taking either number as an input to the computation.

The reflection factorization is algebraic with fixed-prefix certificates.
The 780- and 834-return evaluations remain explicit computations. This is
a computer-assisted finite proof, not the desired closed symbolic
description of that long return map, and not a subexponential algorithm.

## 1. A universal 16-cell first-return identity

Write E_m=(1,...,1), let A_m be the sweep (also defined on nonnegative
vectors of other total masses), and set J_m(x)=A_m(x+e_0). For every
nonempty Catalan tail y of length r, put

    (c,v) = A_r^435(y).

Then the first return of E_16 || y to the section with prefix E_16 is

    A_(16+r)^(466+c)(E_16 || y)
        = E_16 || J_r^c(0, A_(r-1)^31(v)).             (1)

This reconstructs the identity stated in ledger section 38. Its evaluation
still takes work proportional to the return weight; it is not an asymptotic
speedup.

**Proof with a finite affine certificate.** The isolated prefix E_16 has
last coordinate zero after each of its first 435 sweeps, and never equals
E_16 at those times. Consequently all those sweeps act independently on
the arbitrary tail. The next prefix sweep gives

    (1,5,0,0,0,2,0,0,1,3,0,0,1,1,1,1).

The boundary reset absorbs the tail's first coordinate c>=1 into the last
prefix coordinate, which becomes c+1; the tail becomes (0,A_(r-1)(v)).
The next 30 prefix sweeps have boundary inputs 0 repeated 29 times, then 1.
The last reset is against the tail's zero first coordinate and transfers
no mass. Their endpoint is (c+1,1^15). Thus after 466 full sweeps the state is

    (c+1,1^15) || (0,A_(r-1)^31(v)).

Each next sweep reduces the prefix's first coordinate by one, leaves its
other 15 entries at one after the boundary gate, and applies J_r to the
tail. Exactly c such sweeps give (1). No earlier prefix equals E_16.

`certify_prefix_identity` in `sixteen_section.py` checks the 435 fixed prefix
steps and the next 30 affine steps. During the affine part every coordinate
is stored as k*c+b; each branch is proved valid for **all integers c>=1**,
and premature returns are excluded on that entire parameter domain. This
is a finite, exact certificate of a parametric identity, not a test of a
few tail values. The final c-step drain is the direct induction above.

There are exactly 112 first-coordinate checkpoints in this return: 106 in
the first 435 sweeps, five in the 31-step response, and one at the end of
the c-step drain. The affine certificate also verifies this count uniformly
in c. Thus the E_16 return is exactly the original scripts' 112-checkpoint
outer return, including on the substituted phase inputs.

Independent tests compare (1), including first-return minimality, with
full scalar sweeps for every Catalan tail of lengths 1–6.

## 2. Recovered checkpoint and phase convention

The earlier scripts are available in the newly added sibling submodule
`../snaperz-extenders`, pinned to
`ccf6ebc1d5f78ccb3f8624d66956df92dabc73ca`. In particular,
`research/audit/r14a.c`, `r14e.c`, and `r16_cocycle.c` define the original
experiments. Their outer return is 112 first-coordinate checkpoints; our
independent implementation uses the E_16 first-return section directly.
A diagnostic traversal reconstructs 2,394 such returns in the canonical
lap. Number returns starting with index zero at E_69.

The important checkpoint is section index 780, at sweep 366,482. Its last
13 coordinates are A_13^23(E_13). Section index 1,614, at sweep 758,486,
has tail A_13^46(E_13). Thus the ledger's 834 returns are precisely the
834 iterations of the return map (1) between these two section states.

These are phases rooted at E_13, with period 129. The second section state
is not the literal global reflected state at sweep 758,393: it occurs
93 sweeps later, when the reflected trajectory next reaches the E_16
section. Distinguishing global reflection from section reflection matters.

## 3. Event-word audit

Call a state canonical-clean if its last 13 coordinates lie on the
E_13-rooted canonical cycle; then the 56|13 cut is automatically a Catalan
contact. Between consecutive canonical-clean times separated by d>1
sweeps, define jump = outgoing phase - incoming phase - d modulo 129.

The diagnostic traversal reproduces the ledger's 83-jump palindrome:

    30, (14,39)^20, 123, (39,14)^20, 30.

There is additionally a terminal 124-sweep excursion, from phase 117 to
phase 0, with jump 17. It crosses the root state. The displayed palindrome
therefore describes 83 of the 84 excursions in a complete E_69-rooted lap.
Ordinary clean contacts whose tail belongs to another 13-cell cycle split
some of these excursions further; they must not be used as the same section.

All long-orbit times in sections 2–3 are reconstruction measurements, not
a symbolic derivation of the long orbit. The proof below uses separately
computed finite return identities instead of assuming that measured period.

## 4. A factorization valid for every tail

Use F for the contact-preserving conjugator from ledger section 21:

    F(P||Q)=F(P)||F(Q),       F A^-1 = B F,

where B is the right-to-left sweep. This existing conjugacy theorem is a
premise of the following argument; the implementation reconstructs its
prime-factor recursion.

Let C_n be the following triangular word of forward gates, listed in
execution order:

    (0), (1,0), (2,1,0), ..., (n-3,...,0).

Then C_n A_n = B_n C_n. One proof inducts on the number k of gates: writing
C[k]=B[k-1] C[k-1], the smaller triangle commutes with gate k-1, since all
its indices are at most k-3. Substituting the inductive conjugacy proves
the claim. Only commutation of disjoint gates is used.

Define K_n=C_n^-1 F_n. Consequently K_n A_n=A_n^-1 K_n. The proof below
checks K_13(R_13)=R_13 and K_69(R_69)=R_69 directly using these finite
operators. Thus K is the canonical orbit reflection at these lengths.
No orbit-defined reflection is used, and no claim about uniqueness of
global reversors on noncanonical cycles is required.

**Cut lemma.** Fix P in C_m and r>=1. Let V_j=B_m^-j F_m(P). If

    (V_j)_(m-1)=0  for j=1,...,r-1,                 (2)

then, for every Q in C_r,

    K_(m+r)(P||Q) = Pbar || K_r(Q),
    Pbar = C_m^-1 B_m^-r F_m(P)
         = A_m^-r K_m(P).                          (3)

**Proof.** Apply F using its contact factorization, then expand C_(m+r)^-1
as rows of inverse gates in ascending index order, with row endpoints
m+r-3, m+r-4, ..., 0. The first r-1 rows cross gate m-1. Each has just
applied one full B_m^-1 to the prefix, so (2) makes that boundary gate
the identity regardless of the right input. The suffix parts of these
rows form exactly C_r^-1. The next row ends at gate m-2: it applies one
more full B_m^-1 to the prefix and never reaches the cut. The remaining
rows form C_m^-1. This explains the exponent **r**, not r-1, in (3).
The final equality uses C_m A_m=B_m C_m. QED.

If in addition

    (A_m^j Pbar)_(m-1)=0  for j=1,...,d,           (4)

then another d full sweeps cannot cross the cut, giving

    A_(m+r)^d K_(m+r)(P||Q)
        = A_m^d(Pbar) || A_r^d K_r(Q).             (5)

`certify_cut` checks (2) and (4) using only the fixed prefix. No suffix
enumeration is needed. Tests verify its implication on all small tails,
including cases where its sufficient conditions reject a prefix.

**Application to the recovered prefix.** Let P be the first 56 entries of
the checkpoint at section index 780. Its exact vector and the vector P'
below are saved in [the result summary](results/round44-phase69.summary.json).
The certificate succeeds for m=56, r=13, d=93: 12 inverse boundary checks
and 93 forward boundary checks. Put

    P' = A_56^80 K_56(P).

Both P and P' start with E_16 and have their first zero at index 26.
For every Q in C_13, (5) proves

    A_69^93 K_69(P||Q) = P' || A_13^93 K_13(Q).    (6)

Write y_q=A_13^q E_13. The small cycle has period 129. Root anchoring and
A_13^12 R_13=E_13 give K_13(y_q)=y_(105-q). Therefore (6) becomes

    A_69^93 K_69(P||y_q) = P' || y_(69-q mod 129). (7)

This derives the constant 69 from the fixed-prefix factorization and
93-24=69. It does not infer it from the observed pair 23,46 or from the
large canonical period. The statement for arbitrary Q in (6) is stronger
than verifying (7) on the 129 canonical phases.

## 5. The exact finite phase-selection theorem

Let U be the return map (1), acting on full section states, and X_q=P||y_q.
The precise theorem established by the finite computation is

    U^834(X_q) = A_69^93 K_69(X_q)  iff  q=23,
    for 0<=q<129.                                (8)

`phase69.cpp` first constructs the checkpoint by 780 returns from E_69.
It then evaluates 834 returns from each of the 129 X_q. Its default mode
uses (1); `--literal` independently finds each first return by complete
69-cell sweeps. Every endpoint, elapsed weight, and first failure of the
56-good-pair condition agrees byte for byte between the two modes.
All 130 records are saved in [the result table](results/round44-phase69.jsonl).

The exact endpoint classifications are:

| Condition after 834 returns | Input phases |
| --- | --- |
| Clean 56|13 cut | 5,18,23,25,32,39,49,57,66,72,78,79,101,107,108,126 |
| Clean cut and canonical tail | 23 -> 46; 25 -> 62; 108 -> 63 |
| First zero at index 26 | 23,68 |
| Both clean cut and first zero at index 26 | 23 |
| Full equality in (8) | 23 |

The count of two zero-depth matches is over all 129 inputs; it is not a
further filter of the three canonical-tail endpoints. This resolves the
possible ambiguity in ledger section 47. Survival of 56 good-pair entries
at **every** intermediate section return instead selects 19,21,23,25,
matching the original `r14e.c` experiment; survival alone does not select 23.

Equation (7) shows that every reflected target has a clean cut and first
zero at 26. Their intersection in the table excludes the other 128 phases.
The remaining q=23 endpoint is checked against the complete target state,
proving sufficiency as well as necessity in (8).

The table is a finite-computation premise, not a symbolic formula for U^834.
The reproduction command recomputes it twice; loading the saved endpoints
alone would not independently verify their derivation. The initial indices
780 and 834 were discovered from the orbit, not predicted by this proof.

## 6. Deriving the primitive period and pulse count

The positive computations give

    X_23 = A^a E_69,                 a=366482,
    U^834(X_23) = A^b X_23,          b=392004.

Since K_69 fixes R_69 and A^68 R_69=E_69,

    K_69(E_69) = A^-136 E_69.

Combining this with (8) at q=23 gives

    A^(a+b) E_69 = A^93 K_69(A^a E_69)
                = A^(-a-43) E_69.

The sweep is invertible, so

    A^N E_69 = E_69,
    N = 2a+b+43 = 1125011 = 353*3187.              (9)

Both factors are prime by exact trial division. Direct short evaluations
give A^353 E_69 != E_69 and A^3187 E_69 != E_69; their full witnesses are
saved in the summary. Every proper divisor of N divides at least one of
353 and 3187, so these checks and (9) prove **p_69=N**, not merely a multiple
of the period. Odd period forces epsilon_69=0 by the existing midpoint
theorem, hence

    T_69 = p_69-68 = 1124943.

This proof does not use the pulse table or a completed 69-cell lap as an
input. It does use explicit section traversal for a and b. Independent
control: the newly added simulator's `blockless` target gives the same p,
epsilon and T in about 0.01 seconds on this machine; it is much faster than
the exhaustive 129-phase proof audit.

## 7. Reproduction and remaining proof burden

```sh
.venv/bin/python -m pytest -q test_sixteen_section.py test_cut_reflection.py -W error
.venv/bin/python phase69_audit.py --output results/round44-phase69.jsonl
g++ -O3 -march=native -std=c++17 -DSNAPERZ_LENGTH=69 -DSNAPERZ_PERIOD=12 \
  ../snaperz-extenders/src/blockless_main.cpp -o /tmp/snaperz-blockless69
/tmp/snaperz-blockless69
```

The audit requires g++ and compares 108,366 section transitions per mode:
780 initial transitions plus 129*834 candidate transitions. It is bounded
but performs substantial explicit dynamics. Exact integer arithmetic is
used throughout. The theorem labels here denote written mathematics and
finite computation, not Lean formalization.

The next mathematical burden is to replace the evaluation of U^834 by
identities for its evolving 40-cell prefix and 13-cell tail, with closure
under the boundary injections. This round proves the reflection side of
that comparison uniformly in the tail. It does not yet derive the repeated
20-pair excursion pattern, predict 780 or 834 from a smaller structural
description, or extend the mechanism to an infinite family.

Validation: the full project suite passes **429 tests** with warnings treated
as errors. Both C++ evaluation paths produced identical records for all 129
phases and the constructed checkpoint. The C++ source also passes
`-Wall -Wextra -Werror` syntax checking. The tests for the final checkpoint-count
addition were rerun separately and passed.
