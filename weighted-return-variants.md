# Arithmetic weighted returns: three construction variants

**Result:** a computer-assisted primitive-period and midpoint formula for
an infinite family of variable-mass, 12-cell systems. Its certificate
composes arithmetic repeats whose lengths grow with the mass, without
enumerating those repeats. **The original canonical counting problem is
still open, and the canonical experiments show no extra loop skips.**

The objective remains the exact physical pulse count from n alone in
exp(o(n)) bit operations. In that problem both width and mass equal n.
Here width k and mass M are temporarily independent parameters. In
particular, the displayed family M=518q+260 at k=12 contains no canonical
instance. This distinction is essential to interpreting the result.

**Follow-up:** the [parallel near-canonical audit](near-canonical-mass.md)
proves p<=M(M-2)E for this flat affine-repeat template, where E counts
explicit section returns. At M=L+O(1), it can save only a polynomial
factor. This rules out obtaining the target bound on exponential-period
families by merely improving flat motif discovery. The fixed-width
large-mass formula below remains valid.

## 1. What was actually tried

1. **One large-mass affine branch.** Accelerate injections exactly, then
   follow the weighted return map symbolically in M. This gives formulas
   at several widths. At width 12, however, the mass threshold keeps
   increasing and the symbolic root lap does not close within 3,000 returns.
2. **Guarded affine loops.** Detect a candidate repeated motif and prove
   its displacement, all branch inequalities, total weight, and absence of
   an earlier root. Jump directly to its last valid iteration. This handles
   width 12 at mass 10^12 using 480 explicit returns and four arithmetic
   repeats, but still depends on discovering a numeric itinerary.
3. **Residue-class certification.** Replay that itinerary with symbolic
   mass M=Dq+R. Refine D when floor expressions require additional residue
   information, and prove the resulting parameter domain. This turns the
   numeric calculation into an infinite-family quadratic period formula.
   A separate checker verifies the certificate without a sample mass or
   the discovery algorithm.

These are implemented in [weighted_return.py](weighted_return.py),
[affine_return_acceleration.py](affine_return_acceleration.py), and
[return_residue_formula.py](return_residue_formula.py). The section alone
is related to the older checkpoint map by a phase change. The new
arithmetic content is the injection power and guarded, parameterized
composition; merely introducing another return map would not help.

## 2. The exact arithmetic section

Let A_l be the left-to-right sweep on l nonnegative cells, with gate

\[
G(0,b)=(0,b),\quad G(1,b)=(b+1,0),\quad
G(a,b)=(a-1,b+1)\quad(a\ge2).
\]

Define the injection map J_l(x)=A_l(x+e_0).

### Injection-power lemma

After at most l-1 applications of J_l, the first l-1 cells are positive.
Once this holds, another injection leaves those cells fixed and adds one
to the last cell. Therefore, with h=min(t,l-1),

\[
J_l^t(x)=J_l^h(x)+(t-h)e_{l-1}.
\]

**Proof.** Induct on l. If the first cell is positive, an injection leaves
it fixed and applies J_(l-1) to the suffix. If it is zero, one injection
makes it x_1+1>0, after which the previous case applies. The inductive bound
is l-1 injections. Once all but the last cell are positive, the added unit
passes through each of them under the a>=2 gate branch. This also proves
the formula after the bound. The l=1 case is immediate.

The formula costs O(l^2) gate operations plus integer arithmetic, independent
of t except for its bit length. It applies to arbitrary nonnegative x.

### First-return lemma

For k>=3 use the section x=(a,0,c,z), a>=2. Write u=a-2 and encode it by
y=(u,c,z), of length k-1 and mass M-2. Its first return to the section is

\[
\boxed{Q(y)=\left(c,\ A_{k-2}J_{k-2}^{u}(0,A_{k-3}z)\right),
\qquad w(y)=u+2.}
\]

In fact, for 1<=t<=u+1 the physical state is

\[
(u+2-t,\ c+1,\ J_{k-2}^{t-1}(0,A_{k-3}z)).
\]

At t=u+2 it is (c+2,0,A_(k-2)J_(k-2)^u(0,A_(k-3)z)).
These identities follow directly from the first two gates: the first
sweep resets the third cell, the intermediate sweeps inject into the
suffix, and the final sweep moves c+1 to the first cell and clears the
second. At all intermediate times the second cell is c+1>0, so the return
is the first one. Empty suffixes cause no exception.

The injection lemma gives arithmetic random access within the entire
excursion. Adding exact excursion weights recovers physical elapsed
time; the root cannot occur inside an excursion before its endpoint.

## 3. How long blocks compose

Suppose q is the mass parameter and j is a motif iteration. Each coordinate
of a candidate motif is represented by

\[
x_i(q,j)=a_iq+b_i+d_i j.
\]

The checker proves that one motif of r section returns maps x(q,j) to
x(q,j+1), for every q in the certified domain and every 0<=j<=L(q).
Each gate branch is justified by an equality or inequality on that whole
domain. If the motif weight is W(q)+dj, its iterations j=1,...,L(q) have
combined weight

\[
L(q)W(q)+d\frac{L(q)(L(q)+1)}2,
\]

and endpoint x(q,L(q)+1). The j=0 motif has already been traversed during
discovery. This explains the indexing and prevents double counting.
Adjacent arithmetic blocks compose by matching endpoints and adding
these weights. Midpoint access uses a monotone weighted prefix sum and
the injection formula, including when d is negative.

The generator determines L using guard bounds such as
floor((aq+b)/c). When c does not divide a, it refines the mass progression
until that floor is affine in the new q. It also proves which guard bound
is the minimum. The output may be an infinite progression, a bounded
interval in a progression, or even a singleton. Budget exhaustion gives
no formula.

This is a composition rule on certified entrance families. It does **not**
provide a closed interface for arbitrary neighboring blocks or arbitrary
boundary schedules. The implemented repeats are flat: discovery history
is reset after a jump. Nested induction has not been implemented.

## 4. Certified quadratic family

**Theorem (computer-assisted).** For every integer q>=0, start the 12-cell
sweep at (M,0,...,0), with M=518q+260. Its primitive root period is

\[
\boxed{p_{12}(M)=105672q^2+108744q+27810.}
\]

At half that period, the state is

\[
\boxed{(1,1,1,M-9,0,0,0,0,0,0,3,3).}
\]

### Finite certificate and proof

The [saved certificate](results/weighted-width12-certificate.json) has
480 single section returns and four repeated blocks. Its repeated blocks,
in temporal order, are:

| Block index (zero based) | Returns per motif | Repetitions | Weight per motif |
|---|---:|---:|---:|
| 107 | 64 | 7q+1 | 2072q+1118 |
| 196 | 32 | 37q+14 | 1036q+558 |
| 317 | 32 | 37q+14 | 1036q+558 |
| 405 | 64 | 7q+1 | 2072q+1118 |

The single returns contribute 18648q+9950 sweeps. Thus the period is

\[
18648q+9950+2(7q+1)(2072q+1118)
+2(37q+14)(1036q+558),
\]

which expands to the claimed polynomial. The underlying section lap has
1504+3264q returns; evaluation of the certificate does not enumerate them.
It stores a fixed collection of representative motifs, independent of q.

The [independent verifier](verify_return_certificate.py) checks:

- The root entrance, every endpoint match, every gate branch throughout
  its parameter domain, every motif displacement, and the final root.
- Absence of an earlier root at block boundaries and inside repeated
  motifs. Simultaneous root equalities are integer linear equations in
  q,j. Rank two gives a unique rational candidate; rank one gives a
  Bezout parameterization with integer interval bounds. This checks all
  q>=0, including exceptional small masses. The first-return lemma excludes
  root encounters between section visits. Hence the period is primitive.
- The total duration polynomial using rational polynomial arithmetic.
- The midpoint: blocks before index 240 total p/2-3 sweeps. Block 240 has
  duration four and physical entrance
  (4,0,0,0,2,0,M-12,0,0,0,6,0). Three symbolic sweeps give the stated
  midpoint, with every branch valid for q>=0.

The verifier imports neither the generator nor its symbolic interpreter.
It does not use the discovery mass, choose floor bounds, or enumerate an
orbit. It relies on the injection and first-return lemmas proved above.
Certificate evaluation for this fixed family takes polynomially many bit
operations in log M. This is a fixed-width result, with no width-uniform
complexity claim.

## 5. Successful and failed experiments

The [reproducible audit](weighted_return_audit.py) saves
[113 structured records](results/weighted-return-variants.jsonl), including
every work-limit result. Bounds are experimental budgets, not hardness
claims.

### Uniform large-mass variant

Among widths 3 through 32, fourteen close within 3,000 symbolic returns;
sixteen reach that limit. Examples are p_6(M)=2M+12 for M>=9,
p_10(M)=2M+30 for M>=23, and p_17(M)=M+450 for M>=17. Thresholds are
enforced: the first two formulas cannot be applied at their canonical
masses. At width 12 the threshold has risen to M>=3481 after 3,000
returns without symbolic closure. This prompted the loop variant.

### Guarded-loop variant

| Width | Mass | Outcome | Explicit returns | Skipped returns |
|---:|---:|---|---:|---:|
| 12 | 100 | p=3458 | 416 | 0 |
| 12 | 1000 | p=392296 | 416 | 5696 |
| 12 | 10^6 | p=393827536530 | 480 | 6300544 |
| 12 | 10^12 | p=393822393827536679536530 | 480 | 6301158300544 |
| 15 | 1000 | work limit | 10000 | 0 |
| 15 | 10^12 | work limit | 10000 | 10752 |
| 16 | 10^12 | work limit | 10000 | 0 |

For canonical M=k, all 36 tested widths have **zero guarded-loop jumps**.
Widths 3 through 30, 33, 40, and 44 finish; widths 31,35,37,39,50 exhaust
10,000 explicit returns. The section itself skips physical sweeps, but
the new motif acceleration has not improved these canonical cases.

### Residue variant

Of 26 selected width-12 masses 51800000+r, fifteen produce independently
verified infinite chambers and eleven hit the 5,000-return discovery
limit. Some samples identify the same chamber. The resulting moduli
include 74, 518, 1702, 20424, and 102120. Thus a single modulus 518 does
not describe all observed certificates, and this scan does not establish
a quasipolynomial valid for all masses.

Separate small-mass checks produce bounded chambers, including a
singleton at M=128. Those are not counted as infinite-family formulas.
Growing moduli, unresolved itineraries, and increasing width all remain
obstacles; successful evaluation of one chamber does not control the
cost of constructing a cover.

## 6. Verification and reproduction

The 98 focused tests include exhaustive small injection/section checks,
canonical pulse comparisons through width 30, literal first-root sweeps
at M=260,778,1296, and huge-mass comparisons with numeric guarded
acceleration. They independently check several other residue chambers,
bounded domains, corrupted certificates, a doubled-lap forgery, and the
integer root solver against 4,000 finite exhaustive cases.

```sh
.venv/bin/python -m pytest -q test_weighted_return.py test_return_residue_formula.py
.venv/bin/python verify_return_certificate.py results/weighted-width12-certificate.json
.venv/bin/python weighted_return_audit.py
```

The saved certificate was discovered at M=10^12. Rediscovery at M=10^6
gives the same main progression and coefficients; the proof covers q=0
upward, rather than just large masses near either discovery point.

## 7. What would advance the original goal next

This attempt supplies an actual arithmetic skipping operation and a
verified infinite-family composition. It does not supply an asymptotic
counting algorithm in n. More isolated fixed-width polynomials would not
close that gap.

The next substantive target is induction on **composed** arithmetic blocks
with changing boundaries: preserve exact weights and midpoint access,
admit M=k, and control the total size of all motifs and residue cases as
k grows. The present code can serve as a certifiable base case for that
attempt. A useful next result must demonstrate compression on canonical
hard cases and address representation growth; merely increasing the
numeric orbit budget or collecting more small-width formulas would leave
the central problem unchanged.
