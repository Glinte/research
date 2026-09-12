# Round 46: a uniform reflection cut and an extension attempt

Date: 2026-09-14.

**Results:** the reflection factorization extends to every tail length
with a length-dependent shift. A shrinking-prefix certificate also proves
that the recovered checkpoint is reached after 780 section returns at
every length n>=64. But the proposed bridge of another 834 returns closes
against its reflected target **only at n=69, for all n>=57**. The negative
statement combines a finite audit through 255 with a uniform certificate
covering every larger length.

Thus two parts of the construction extend to infinite families, while
the fixed middle-return pattern is rigorously excluded as an infinite-family
mechanism. No subexponential counting algorithm follows.

## 1. A gate-word identity with no boundary assumptions

Use A_n, C_n and K_n=C_n^-1 F_n as in Round 44. For m,r >= 1,

    A_(m+r)^(r-1) C_(m+r)^-1
       = (A_m^-1 C_m^-1) x (A_r^(r-1) C_r^-1).             (1)

The product acts independently on the two blocks. There is no gate across
the cut. This identity uses only cancellation of a gate with its inverse
and commutation of gates at distance at least two. It holds for arbitrary
nonnegative vectors, without Catalan or zero-boundary hypotheses.

**Proof.** Write I_m for the inverse triangular word consisting, in
execution order, of inverse sweeps on the first 2,3,...,m coordinates.
Write J_r for forward sweeps on the last 2,3,...,r coordinates. Empty
blocks of gates mean the identity. Thus

    I_m = A_m^-1 C_m^-1,
    J_r = A_r^(r-1) C_r^-1.

To see the starting identity C_n^-1=I_(n-1), the inverse triangle has
execution rows

    (0,...,n-3), (0,...,n-4), ..., (0),

with every gate inverse. Commuting disjoint gates changes these to

    (0), (1,0), ..., (n-3,...,0).

These are the same triangular array read in two orders; each pair of
occurrences with equal or adjacent indices has the same relative order.
These are exactly the execution rows of I_(n-1).

Now suppose the partially canceled word is I_m on the first block and
J_r on the second. Append one full forward sweep. Its initial A_m cancels
the last inverse A_m in I_m. Moving that A_m past J_r is allowed because
the two blocks have no shared or adjacent gate indices. The remaining
forward gates start at index m-1, joining J_r into J_(r+1). The new word
is I_(m-1) x J_(r+1). Starting at (m,r)=(n-1,1) and repeating r-1 times
proves (1). At m=1 the inverse block is empty; one more full sweep turns
J_(n-1) into J_n. Thus J_n=A_n^(n-1) C_n^-1, proving the asserted formula
for the positive triangle as well. QED.

Since F factors at every Catalan contact, (1) immediately gives

    A_(m+r)^(r-1) K_(m+r)(P || Q)
       = A_m^-1 K_m(P) || A_r^(r-1) K_r(Q)                 (2)

for **every** P in C_m and Q in C_r. Unlike Round 44's certificate, this
requires no inverse-boundary checks that grow with r.

For s extra forward sweeps, let W=A_m^-1 K_m(P). If the last coordinate
of A_m^j W is zero for j=1,...,s, the cut remains inactive and

    A_(m+r)^(r-1+s) K_(m+r)(P || Q)
       = A_m^(s-1) K_m(P) || A_r^(r-1+s) K_r(Q).           (3)

Only this additional fixed-prefix condition needs certification.

## 2. Root anchoring at every length

Let D_(2k)=(2^k,0^k) and D_(2k+1)=(2^k,1,0^k). Then

    F_n(R_n)=C_n(R_n)=D_n,       K_n(R_n)=R_n.             (4)

For F, use its prime-factor recursion F(Prim b)=Prim(B F(b)). Applying
B to D_(n-1), then the prime wrapper, gives D_n directly in each parity;
n=1,2 are the base cases.

For C, handle n=1 directly. After h triangular rows, 0<=h<=n-2, the root has become

    (n-h, 2^floor(h/2), [1 if h odd], 0,...,0).

One descending row gives the next such vector: its active part has only
2s, an optional 1, and zeros, while the first coordinate decreases by one.
Taking h=n-2 gives D_n. This also proves the phase formula on the entire
canonical cycle without separately checking root anchoring at each length:

    K_r(A_r^q E_r) = A_r^(-q-2(r-1)) E_r.                 (5)

## 3. An infinite family containing the length-69 reflection law

Take the recovered 56-cell prefix P from Round 44. The new certificate
checks just 81 forward sweeps of A_56^-1 K_56(P), all with zero boundary.
Its final prefix is the same P' as in that round. Hence for every r>=1
and every Catalan tail Q of length r,

    A_(56+r)^(r+80) K_(56+r)(P || Q)
       = P' || A_r^(r+80) K_r(Q).                         (6)

For a canonical tail y_q=A_r^q E_r, this reads

    P || y_q  -->  P' || y_(82-r-q mod p_r).              (7)

At r=13 it is q -> 69-q with shift 93. At r=388 it uses shift 468,
which repairs the specific failure of the fixed shift 93 in Round 45.
Equation (6) is proved for unbounded r, not extrapolated from that repair.

This is the new ingredient relative to the earlier failed padding and
shielding proposals: exact gate cancellations move the reflection cut as
the tail length grows. They do not require a longer-lived shield. The
reflection is still an algebraic operation; the arrow in (7) is not a
claim that the forward orbit reaches that endpoint in r+80 sweeps from
P||y_q. It first applies K, then those sweeps.

Implementation: `certify_transported_cut` and `transported_reflection` in
`cut_reflection.py`. The first constructs the fixed-prefix certificate;
the second evaluates the split identity. Neither computes a long forward
return time.

## 4. Canonical extension experiment

The remaining candidate is to reproduce the canonical reachability and
bridge of Round 44 at changing lengths. The relevant time shift is now
d=r+80=n+24. The first test keeps the discovered 780 and 834 section
counts fixed; these numbers are the hypothesis being tested, not an
induction rule that has already been proved.

`bridge_extension.cpp` constructs the canonical checkpoint and endpoint
using 780+834 first returns for each length. Its formula mode uses the
proved 16-cell return; its literal mode finds every return by full sweeps.
No period or pulse count is an input. `bridge_extension_audit.py` compares
all coordinates and elapsed weights between the two modes, then tests
the endpoint against A_n^(n+24) K_n(X_n).

The finite sweep covers **every integer n=57,...,255**, in two batches:

| Lengths | Same 56-cell checkpoint prefix P | Reflection bridge matches |
| --- | --- | --- |
| 57-160 | 62 and every length 64-160 | 69 |
| 161-255 | Every length | None |

There are 199 lengths and 321,186 section transitions per evaluation mode.
The two modes agree byte for byte. At n=69 they independently recover
a=366482, b=392004 and the return multiple 1125011. The same fixed P'
appears at the endpoint only at n=69 in this range.

These finite results alone would not exclude an infinite subsequence
beyond 255. The next certificate closes that gap.

## 5. A shrinking-prefix certificate for all suffixes

Suppose u is a nonempty Catalan prefix whose coordinates are known, and
the rest of the state is arbitrary. Perform one isolated sweep v=A(u).
Its final coordinate is either zero or one, because v is Catalan with
total mass equal to its length.

* If the final coordinate is zero, keep v. The boundary gate is inactive.
* If it is one, discard that last coordinate from the known prefix.
  The boundary gate can alter it and the next coordinate, but cannot alter
  anything to its left in this left-to-right sweep.

The retained prefix is Catalan in either case. For the discard case, its
length and total mass both decrease by one and all earlier prefix
inequalities remain true. This argument also covers an empty suffix: when
there is no boundary gate, discarding merely loses an unnecessary known
coordinate. By induction, the retained vector is an exact prefix of
**every** full trajectory initially extending u.

As long as at least 16 coordinates remain known, every visit to the E_16
section can be counted exactly and uniformly over the suffix. This is not
assuming that a fixed interface stays shielded. The cut moves left when
an unknown boundary interaction occurs.

`prefix_certificate.py` carries out that finite computation and saves the
drop times, endpoint, elapsed sweeps and section count. Its step rule is
also tested against independent full trajectories for every Catalan
prefix of lengths 1-6 and every suffix of lengths 0-4, over successive
steps. Uniformity over unbounded suffixes follows from the induction,
not from the small tests.

### Uniform reachability of the checkpoint

Start the certificate with E_64 and stop at section visit 780. It discards
one coordinate at each sweep 436,...,443, leaving 56 known coordinates;
none are discarded subsequently before the target. At sweep 366482 the
retained prefix is exactly P. Therefore, for every Catalan Q, including
the empty tail,

    A^(366482)(E_64 || Q) = P || Q_new,

where Q_new is Catalan of length 8+len(Q). This time is the 780th positive
E_16 section return, independently of Q.

In particular, for **every n>=64**, not just the measured range,

    X_n = U_n^780(E_n) = A_n^366482(E_n) = P || Q_n.        (8)

The certificate constructs the prefix and reachability time once. It does
not identify Q_n with a phase on the isolated A_(n-56) canonical cycle;
no such assertion is needed for the all-tail identity (6).

### Uniform obstruction to the proposed bridge

Start instead with E_256 and stop at section visit 1614. The certificate
retains 172 coordinates throughout its final stage and reaches that visit
at sweep 758356. Its endpoint begins

    (1^16, 1,7,3,1,1,1,0,0,...).

Consequently, for every n>=256, the state U_n^1614(E_n) has coordinate
16 equal to **1** (indices start at zero). But (8) and the all-length
reflection identity (6) imply that

    A_n^(n+24) K_n(X_n)

has prefix P', whose coordinate 16 is **3**. Hence the endpoints differ
for every n>=256, without any assumption about the unknown tail Q_n or
its cycle. The middle elapsed time in this range is also certified:
758356-366482=391874 sweeps.

Combining this with the finite audit proves the following exact
computer-assisted theorem:

    For every integer n>=57,
    U_n^834(U_n^780(E_n)) = A_n^(n+24) K_n(U_n^780(E_n))
      if and only if n=69.                               (9)

This excludes the fixed 780/834 template even with the repaired reflection
shift. It does not exclude bridges with a length-dependent return count,
different checkpoints, or a different shift.

## 6. What remains for an inductive construction

There is now an explicit infinite family of canonical checkpoints (8)
and a uniform reflected endpoint (6). Those were separate missing inputs
in Round 45. The remaining missing ingredient is a rule for the forward
bridge, including its exact elapsed weight and return minimality. Equation
(9) shows that retaining 834 iterations cannot provide that rule.

The whole X_n can be constructed by 366482 sweeps, which is O(n) gate
operations with a fixed large constant. The reflected target takes
O(n^2) gate operations using K and the indicated shift. Thus these two
endpoints are uniformly constructible in polynomial time; it is their
forward separation on the canonical cycle that remains uncomputed.

The closest earlier attempts were fixed-prefix shielding and fixed padding.
The two new ingredients here are a gate-word cancellation that transports
the reflected cut, and an induction that discards uncertain boundary cells
while retaining an exact prefix. Both have precise scope and certificates.
Neither supplies a recurrence for changing middle-return patterns or a
subexponential bound on their construction. No new hierarchy is being
claimed solely from these identities.

The certificates do replay finitely many sweeps at fixed sizes 64 and 256.
Their independence of the arbitrary suffix is what makes their conclusions
uniform in n. This does not amount to a method for constructing such
certificates efficiently at an unbounded sequence of growing times.

### Strategic check: the bridge distance is equivalent to the period

Let b_n be the least nonnegative forward sweep distance from X_n to its
target A_n^(n+24) K_n(X_n), and put c_n=n+732938. Since a=366482,

    X_n = A_n^a E_n,
    A_n^(n+24) K_n(X_n) = A_n^(26-n-a) E_n,
    b_n = (-c_n) mod p_n,       0 <= b_n < p_n.            (10)

In particular, if p_n>c_n, then

    b_n = p_n-c_n,             p_n = b_n+c_n.              (11)

The two computational tasks are equivalent up to polynomial overhead.
Given p_n, modular arithmetic computes b_n. Given an oracle for b_n,
first simulate at most c_n sweeps from E_n. If a return occurs, this
already gives the primitive period. Otherwise p_n>c_n and (11) recovers
it from the oracle. This initial scan takes O(n(n+732938)) gate operations.
It requires no factorization and handles b_n=0 in the small-period case.
This equivalence concerns the canonical period; recovering the physical
midpoint bit remains a separate requirement when the period is even.

Thus the uniformly constructible endpoints do not yet reduce the
algorithmic difficulty of period counting. In the large-period regime,
the bridge comprises the entire lap minus a known linear offset. The
length-69 example hides this issue because its offset is a large fraction
of that particular period. A generic variable-bridge solver would need
essentially the same new ingredient as a period solver.

Recommendation after this check: retain the cut and prefix theorems as
tools, but stop treating the unspecified bridge theorem as the primary
algorithmic lead. Reopen it if a specific scale-changing or weighted
composition identity supplies new structure. A candidate-selection round
should compare proposed identities against the recorded obstructions;
no replacement approach is being endorsed solely by giving its missing
lemma another name. The established shrinking-prefix and transport
identities remain valid, but their existence alone is insufficient reason
to invest in a general bridge simulator.

## 7. Reproduction

```sh
.venv/bin/python -m pytest -q -W error
.venv/bin/python prefix_certificate.py
.venv/bin/python bridge_extension_audit.py
.venv/bin/python bridge_extension_audit.py --first-length 161 --last-length 255 \
  --output results/round46-bridge-high.jsonl
```

The first bridge command covers 57-160. Each bridge command compiles its
C++ evaluator in a temporary directory and independently recomputes both
evaluation modes. Their saved records are observations of those fresh
computations, not standalone proofs of arbitrary supplied endpoints.

Artifacts:

* `results/round46-prefix-certificates.json`: the two uniform-prefix
  certificates, including all discarded-coordinate times.
* `results/round46-bridge.jsonl` and `.summary.json`: lengths 57-160.
* `results/round46-bridge-high.jsonl` and `.summary.json`: lengths 161-255.

Validation: **543 tests pass** with warnings treated as errors. Both C++
evaluation modes agree on every finite-audit record. A separate n=256
control also agrees with both prefix certificates, including all 172
retained endpoint coordinates and the exact section times. The C++
program builds with `-Wall -Wextra -Werror`; Python compilation and
`git diff --check` pass.
