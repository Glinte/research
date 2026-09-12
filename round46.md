# Round 46: a uniform reflection cut and an extension attempt

Date: 2026-09-14.

**Algebraic result:** the reflection factorization has an extension to
every tail length, provided its time shift grows with that length. The
fixed-shift counterexample in Round 45 does not apply to this statement.
This is an infinite family of identities; constructing an infinite family
of canonical return computations is a separate task.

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

The experiment and its outcome will be recorded here after verification.
