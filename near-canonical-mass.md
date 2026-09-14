# Near-canonical masses: experiments and a flat-loop obstruction

## Outcome

Relaxation 5 keeps the width growing and takes mass `M=L+d`, with a fixed
small surplus `d`. It does not make the present arithmetic-return method
effective: **none of 260 audited near-diagonal instances produced a
guarded affine jump**. A stronger discovery policy also produced no jumps
on its 65 near-diagonal instances.

There is a reason to stop tuning this particular method near the
diagonal. The flat affine-loop representation used by both implementations
can reduce the number of simulated section returns by **at most a factor
`M-2`**, regardless of the quality of motif discovery. For `M=L+O(1)`, this
is only a polynomial factor. The proof below explains why the earlier
fixed-width, large-mass success does not transfer by simply moving the
mass back toward the width.

This does not rule out the relaxation itself, nested arithmetic
representations, or methods that construct a motif without paying for its
whole body. It rules out one specific proposed route to a substantial
asymptotic improvement.

## 1. A bound independent of motif discovery

Use the existing exact section coordinates

\[
y=(u,c,z),\qquad y_i\ge0,\qquad\sum_i y_i=M-2.
\]

One section return costs `u+2` sweeps, hence at most `M` sweeps.

The flat accelerator first explicitly executes an `s`-return motif,
observing a displacement

\[
\delta=y_{\rm after}-y_{\rm before}\in\mathbb Z^{L-1}.
\]

It then proves that the same motif can be repeated on the affine ray

\[
y(j)=b+j\delta.
\]

Here `j=0` is the iteration already executed. A jump with `R` further
iterations ends at `b+(R+1)delta`.

**Lemma.** If `delta` is nonzero and all these states are nonnegative with
mass `M-2`, then `R <= M-3`.

**Proof.** Mass conservation gives `sum delta=0`, so some integer
coordinate satisfies `delta_i <= -1`. At the final endpoint,

\[
0\le b_i+(R+1)\delta_i,
\qquad
R+1\le \frac{b_i}{-\delta_i}\le M-2.
\]

This proves the claim. Equivalently, such a ray has at most `M-2`
transitions, or `M-1` sampled states. A zero displacement is an actual
cycle, rather than a long translating motif; before the first root
return it cannot furnish extra iterations of a different cycle.

**Proposition.** Let `E` be the number of explicitly executed section
returns, `N` the true number of section returns, and `p` the sweep period
reported by either the existing accelerator or the older-candidate
variant below. For `M>=3`,

\[
\boxed{N\le (M-2)E,\qquad p\le M(M-2)E.}
\]

**Proof.** Discovery history is reset after each successful jump. Thus the
already executed motif bodies associated with different jumps occupy
disjoint stretches of explicit work. If their lengths are `s_i`, then
`sum s_i <= E`. The lemma gives

\[
N=E+\sum_i s_iR_i
\le E+(M-3)\sum_i s_i
\le (M-2)E.
\]

Every section return costs at most `M` sweeps, which gives the second
bound.

Consequently,

\[
E\ge \left\lceil\frac{p}{M(M-2)}\right\rceil.
\]

If a family with `M=L+d`, fixed `d`, has exponential sweep periods, this
flat algorithm still needs exponentially many explicit returns on that
family. The proposition is unconditional; the existence of such a
period-growth family is not proved here.

The existing width-12 formula has `p` quadratic in the variable mass.
Bounded explicit work there is entirely consistent with this proposition.
Its large parameter supplies enough room for many affine iterations;
near the diagonal each coordinate has only `O(L)` mass available.

## 2. Numeric audit near the diagonal

[Implementation](near_mass_audit.py),
[raw results](results/near-mass-near.jsonl).

- Widths: every `L=3,...,50`, and `64,80,100,128`.
- Surpluses: `d=0,1,2,4,8`.
- Budget: 20,000 explicit section returns per instance.
- Candidate motif length: at most 256 section returns.

| Surplus `d` | Exact periods | Budget limits | Affine jumps |
|---:|---:|---:|---:|
| 0 | 36 | 16 | 0 |
| 1 | 35 | 17 | 0 |
| 2 | 34 | 18 | 0 |
| 4 | 33 | 19 | 0 |
| 8 | 27 | 25 | 0 |
| **Total** | **165** | **95** | **0** |

All 165 completed periods and midpoint states were independently checked
by literal sweeps, including checking that no earlier sweep returned to
the root. The capped runs report an elapsed partial trajectory, never an
estimated period. Physical pulse counts are emitted only for `d=0`.

The audit executed 2,185,808 section returns and examined 4,514 loop
candidates. Its recorded numeric and literal-check durations total about
45 seconds in this run; timings share a machine with other concurrent
audits and are not a complexity argument.

A one-unit mass change need not preserve even qualitative period size:

| Width | Mass | Primitive sweep period |
|---:|---:|---:|
| 12 | 12 | 34 |
| 12 | 13 | 320 |
| 12 | 14 | 68 |

Thus the period is not monotone in the added mass. Interpolating between
neighboring masses or using a nearby mass as an upper or lower bound has
no general justification.

## 3. Variant: remember older candidate motifs

The original discovery policy only tests the most recent matching coarse
state. The new policy retains eight previous occurrences, tries older
ones after a rejection, and allows motif lengths up to 2,048. It caps
candidate proofs at 5,000 and explicit returns at 20,000. A depleted proof
budget simply disables further jumps; ordinary exact execution continues.

The existing guarded proof, exact first-root checks, and arithmetic
midpoint access remain responsible for every skipped iteration. An older
match is only a candidate, never evidence that extrapolation is valid.

[Raw results](results/near-mass-older.jsonl): on widths
`12,15,16,24,31,33,35,37,39,40,44,50,64` and the five surpluses, the variant
finished 31 of 65 instances and capped 34, with **zero jumps**. It tested
1,614 candidates, including 164 older candidates.

Large-mass controls establish that this variant does change discovery:

| Width | Mass | Earlier explicit returns | New explicit returns | New jumps |
|---:|---:|---:|---:|---:|
| 12 | 1,000 | 416 | 288 | 4 |
| 12 | 10^12 | 480 | 352 | 4 |

Both periods and midpoint states agree with the original accelerator.
Width 15 at mass 10^6 still exhausts the explicit-work budget. The
improvement in the controls does not weaken the flat-loop proposition.

## 4. Do symbolic mass chambers reach the diagonal?

We attempted residue-class certification at all five surpluses for
widths `3,...,24,31,33`, with a 10,000-explicit-return discovery budget.
Every produced certificate was checked by the separate sample-free
verifier. [Raw results](results/near-mass-chambers.jsonl).

| Result | Number of sample points |
|---|---:|
| Singleton mass chamber | 78 |
| Unbounded mass chamber | 35 |
| Discovery budget limit | 7 |

The 35 successful unbounded samples repeat just eight distinct
fixed-width families, at widths `3,4,5,6,7,8,9,17`. These are not a
growing-width family. A singleton such as the width-12, mass-12
certificate proves one computed trajectory, not a formula for nearby
masses.

Width 17 does have the independently checked formula

\[
p_{17}(M)=M+450\qquad(M\ge17),
\]

whose domain includes its canonical instance. The neighboring widths
illustrate the lack of a uniform bridge: the all-large-mass formula for
width 18 starts at mass 451, and the one for width 19 starts at mass 450.

An additional symbolic audit used 10,000 section returns at widths
`3,...,35,40,44,50,65`. Fourteen widths closed and 23 exhausted the budget.
The only closed all-large-mass domains containing the canonical point
were widths `3,4,5,9,17`. At width 33 the unfinished trace had already
raised its required mass to 7,644; at width 65 it had raised it to 41,531.
These are thresholds for unfinished traces, not valid period formulas.
The apparent pattern through widths `3,5,9,17` therefore supplies no
proved continuation. [Threshold audit](results/near-mass-thresholds.jsonl).

## 5. What would justify continuing this relaxation?

The present data and proposition direct effort away from increasingly
thorough flat motif searches. A successor needs to do at least one of
the following:

1. Construct a long motif recursively without explicitly observing its
   full body, with a proved bound on the total description length.
2. Summarize nonlinear or nested motion whose number of distinct
   iterations exceeds the available mass in a single affine coordinate.
3. Prove a structural identity across infinitely many growing widths.

These are requirements for a different construction, not results of this
audit. No uniform family `M=L+d` has been certified here, and no faster
canonical counting algorithm follows.

## Reproduction and validation

```sh
.venv/bin/python near_mass_audit.py --section near --output results/near-mass-near.jsonl
.venv/bin/python near_mass_audit.py --section older --output results/near-mass-older.jsonl
.venv/bin/python near_mass_audit.py --section chambers --output results/near-mass-chambers.jsonl
.venv/bin/python near_mass_audit.py --section thresholds --output results/near-mass-thresholds.jsonl
.venv/bin/python -m pytest -q test_near_mass_audit.py
```

The focused suite passes 49 tests: independent literal checks near the
diagonal, older-motif improvements against the original exact accelerator,
candidate-budget exhaustion, explicit-work limits, physical-count scope,
and independent verification and classification of parameter chambers.
