# Deep attempt: arithmetic temporal histories through resets

**Outcome: the attempt does not solve subexponential canonical counting.**
It constructs exact arithmetic summaries, proves an all-width canonical
return invariant, and completes the hard-case pulse audits. The proposed
nested constructor still performs essentially one construction per section
return. A new theorem explains why its fixed-guard representation cannot
solve an exponential-period family by adding more nesting.

## Results and assessment

### 1. Arithmetic composition works; canonical construction fails

[Nested summaries](nested-return-blocks.md) store an affine permutation,
coordinate guards, affine duration, and a maximum formula detecting
internal root encounters. Composition costs O(L) integer operations;
binary powers and midpoint access preserve every reset and its order.

At width 12 and mass 10^12, the implementation constructs the exact
primitive period and midpoint using 55 leaves and 421 compositions.
A reused block contains 549755813888 section returns. This is a control
showing that large arithmetic blocks really compose; it is not a
mass=width result or a theorem for every mass.

Complete canonical benchmarks give a different outcome:

| L | Exact period | Exact pulses | Q returns | Nested leaves | Largest reused block |
|---:|---:|---:|---:|---:|---:|
| 31 | 115318 | 115288 | 27552 | 27507 | 1 |
| 35 | 201661 | 201627 | 48160 | 48137 | 1 |
| 50 | 439822 | 439773 | 104832 | 104786 | 1 |

The last case also constructs 104819 summaries and performs 13389384
guard checks. Three implementations agree on the period and midpoint;
independent literal replay checks every physical sweep. These are
completed calculations, not extrapolations from budget exhaustion.

The [new obstruction](arithmetic-grammar-obstruction.md) applies to
arbitrarily nested fixed Q-branch grammars, including variable saturated
injection leaves. At canonical mass, only L-1 section states permit those
variable leaves. Away from them, L-1 consecutive return labels distinguish
every orbit phase. If N is the number of returns and S the saturated
visits, every binary grammar has at least

    ceil(max(0,N-(L-1)S)/(L-2))-1

rules, when N>=L-1. Since S<=L-1 and p_L<=L N, this gives a lower bound
of p_L/[L(L-2)]-O(L). It rules out the proposed representation as a
subexponential compression of an exponential-period family; it does not
prove that such a family exists or that the counting problem is hard.

### 2. Reset histories can be represented without expanding their phases

The [root-conditioned temporal relation](root-flux-relations.md) counts
histories satisfying the first two physical gates by a rational matrix
formula of dimension L-2. Modular coefficient extraction costs polynomial
time in L and log T. Remaining suffix gates are essential: at L=4 the
partial relation already admits a spurious primitive return of length 11.

The [physical reset calculus](reset-history-blocks.md) retains outgoing
flux, chronological payload demands, and zero-payload reset guards across
arbitrarily many supplied reset intervals. Canonical constraints remove
the apparent third-column binary choice. The next four-column relation
and two five-sweep identities preserve actual suffix wiring. Their
canonical entrance guards are proved uniformly for every L>=9.

This is exact transfer across resets, but constructing and eliminating
all remaining suffix relations is still open. Enumerating possible
histories, or assuming an already compressed canonical input word,
would not solve that construction problem.

### 3. A canonical induction exists at one depth, but does not close recursively

The [eight-zero theorem](prefix-return-induction.md) proves, for every
nonnegative suffix including an empty one,

    (H,0^8,z) -- H+22 sweeps --> (H',0^8,z'),  H,H'>=9.

This is a first return. The seven intermediate Q heights are exactly
2,4,2,6,2,4,2. A finite sound interval certificate proves the statement
for all widths, all heads, and all suffixes. The canonical return section
is thus in bijection with C_(L-8), with weight r_0+30.

Its orbit still requires 3444, 6020, and 13104 explicit outer blocks in
the three hard cases, and the implementation counts all eight inner Q
constructions in each. The smaller permutation is not a power of the
original sweep: reduced dimension three has a two-cycle, whereas A_3 has
one five-cycle. Doubling the zero-prefix template again fails at actual
canonical roots of lengths 16 and 17. No recursively closed class with
controlled arithmetic complexity has been obtained.

### 4. A genuinely branch-changing variant fails its canonical domain test

A modular formula iterates Q on the invariant face
`(0,...,0,a,S-a)`, replacing a by `1+((a-1-2t) mod S)` after t returns.
This crosses reset branches arithmetically and escapes the fixed-label
obstruction. Every state in that face decodes with prefix `(2,0,0)`,
which violates the canonical Catalan prefix constraint. It cannot be used
in the original orbit. The formula and its domain rejection are tested,
rather than silently treated as a canonical building block.

## What this changes about the next attempt

Stop tuning fixed-guard nesting, and do not treat a further fixed-depth
section as an asymptotic mechanism. The next substantive object would be
an arithmetic block that changes internal reset branches **on admissible
canonical states**, together with a family that stays closed when the
remaining suffix is composed. The eight-zero induced map and exact
five-sweep suffix identities provide concrete operators on which to test
that closure. Merely naming a larger operator family or writing a
conditional loop supplies no evaluation-time bound.

No such closed family survived this attempt. This is a limitation of the
constructions tested here, not evidence that all elementary approaches
are impossible or that new mathematics is known to be necessary.

## Verification

There are 234 new focused tests across the five implementation files.
Independent reviews checked the grammar obstruction and the all-width
interval certificate. Complete physical replays verify the canonical
period, midpoint, and pulse conversion, with all construction work kept
separate from reference verification. Proofs, counterexamples, operation
counts, and reproducible audit commands are linked above.

## Original plan

The objective is the exact canonical period and midpoint, hence the full
pulse count, from L with M=L. No relaxation of the initial state or mass
is accepted as a solution. This attempt uses the exact temporal-flux
constraints and guarded-drive arithmetic from the parallel experiments.

### Construction requirements

- Preserve the physical gate wiring, chronological order, reset payloads,
  and the unique canonical-root marker.
- Construct long histories directly from arithmetic descriptions; count
  all discovery, composition, guard and verification work.
- Ordinary word grammars and flat affine loops already have size/work
  obstructions. Repackaging either is not a surviving variant.
- Test whether compressed cell relations compose through unbounded reset
  sequences, including the canonical zero-input boundary condition.
- Run surviving constructions on complete canonical counts, including the
  previously difficult lengths 31,35,50, and report work limits honestly.

### Planned progression

1. Derive a root-specific temporal relation that crosses resets, and audit
   the simplest compressed-history representation before tuning it.
2. If local temporal branching expands, try arithmetic reset-to-reset
   relations and parameterized, nested block composition. Any nesting
   result must account for the cost of constructing its inner bodies.
3. Independently check the construction or a precise obstruction, retain
   reproducible experiments, and judge actual canonical-counting progress.

The outcome is open at the start of this attempt. A supplied history,
an efficiently verified guessed period, or another fixed-width family
does not satisfy the constructor requirement.
