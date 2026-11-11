# An unbounded first return to the nine-cell X section

The previously observed 102-core-return branch is now certified on an
unbounded residue domain, with an exact clock and terminal parity. It
returns to the broad source section X, but changes the residue class
required by this branch. It is therefore not a closed iteration rule or
a complete nine-cell period counter.

Implementation: [nine_prefix_four_return_certificate.py](nine_prefix_four_return_certificate.py).

## 1. Domain and endpoint

Write H(z)=(1,1,1,1)||z and

    X(u,v,b)=(4u+2,b,4v+1,6,13).

The broad X section has u,v>=9 and b>=35. On the smaller source domain

    u>=10,       u=0 mod 10,
    v-u>=11,     v-u odd,
    b>=39,       b=19 mod 20,

the positive first return to the broad X section is

    X(u,v,b) -> X(u,v-u-2,b+4u+8).                     (1)

There are exactly 102 positive returns to the two-small-coordinate core
K during this passage. No earlier K endpoint lies in the broad X section,
including its other residue classes. An X state is an H state, so this
also excludes every earlier ordinary-time X visit.

For example, X(100,153,499) first reaches X(100,51,907) after 791269
ordinary sweeps, 2853 terminal-one visits and 2033 H returns.

## 2. Exact readouts

Parameterize the entire source domain by independent U,D,B>=0:

    u=10U+10,  v=u+2D+11,  b=20B+39.

The ordinary clock is

    3360U^2 + 416UD + 1000UB + 8D^2 + 36DB + 40B^2
      + 13832U + 715D + 1682B + 13220.

The terminal-one count and H-return count are

    V = 240U + 5D + 10B + 358,
    h = 168U + 4D + 8B + 253.

There are 4h head-one returns. In particular, terminal parity is

    V mod 2 = D mod 2 = ((v-u-11)/2) mod 2.

The endpoint, all counts and their construction have polynomial bit
cost in the binary parameter length. This does not improve the
asymptotic cost of making 102 calls to the existing first-core algorithm.
The added content is a uniform first-X-return theorem, its residue
conditions, closed readouts and same-section coordinate transformation.

## 3. Unbounded certificate

The verifier represents a coordinate by an affine expression in U,D,B.
All source parameters range independently over nonnegative integers.
For a coordinate with nonnegative variable coefficients, its exact lower
bound is its constant term; its upper bound is either that same constant
or infinity. A native H rule is certified on the containing product of
these coordinate intervals, so any correlations between coordinates are
preserved by substitution into a rule valid on a larger source domain.

There are 102 native H certificates, each with four symbolic head-one
pre-states. Whenever a native endpoint has only one small coordinate,
the [nine-cell controller](nine-prefix-four-controller.md) applies.
The proof verifies the fixed mode, every guard, the constant division
residue, and which competing lap bound is smallest over the whole
parameter orthant. Comparison is by coefficientwise nonnegativity of
the difference, not a sample query.

Exactly five long lap sums occur:

| Core return | Controller mode | Safe complete laps | Final explicit H steps |
| --- | --- | --- | --- |
| 1 | (2,6) | 10U+3 | 8 |
| 35 | (2,9) | 4U+2 | 2 |
| 43 | (2,7) | D+2 | 2 |
| 56 | (2,8) | 2U+B+1 | 2 |
| 64 | (2,8) | 2U+1 | 2 |

The controller lap clock is constant along its translation. Multiplying
its affine parameter clock by its affine lap count gives a quadratic
clock. Other observations remain affine. The complete proof uses 408
native symbolic pre-states, these five sums and 83 explicit controller
steps, independently of the parameter sizes.

After every first K return, the verifier excludes X using fixed-coordinate
tests, exact residue tests and lower bounds. The 102nd endpoint satisfies
the entire broad X predicate and equals (1). It also checks the displayed
readout polynomials against the accumulated symbolic weights. Unresolved
guards cause an explicit failure; no sampled branch is silently chosen.

## 4. What the modular connection does and does not preserve

The [earlier one-passage torus coordinates](nine-prefix-four-subtraction.md)
on X are

    N=M-61,   x=4u,   y=4(u+v)-2,

where M is total nine-cell mass. The first return (1) acts as

    (x,y) -> (x,y-x-8).

With the shifted coordinate p=x+8, this is the unimodular shear

    (p,y) -> (p,y-p).

Consequently gcd(N,p,y) is preserved by this branch. This is a different
coordinate law from the single source-to-target Fibonacci passage;
repeating the earlier matrix is not justified.

There is an explicit check against overextending the earlier gcd:
X(90,107,39) returns to X(90,15,407). Here N=792 and

    (x,y)=(360,786) -> (360,418),
    gcd(792,360,786)=6,
    gcd(792,360,418)=2.

Thus the earlier transported gcd is not a conserved quantity on repeated
visits to X with those same coordinate definitions. The one-passage
theorem remains correct. Whether a larger consistent coordinate atlas
exists is still open.

## 5. Evidence and research boundary

The [audit](results/nine-prefix-four-source-return.json) independently
checks 27 first-X returns by ordinary gates, totaling 987687 sweeps and
7901496 local gates. Three further complete returns are replayed through
individual core steps. Five binary examples with 1001-bit parameters
agree with independent 102-core-return replays. Those huge ordinary
trajectories are not replayed. Five focused tests pass.

The target b has residue 7 modulo 20, so it does not satisfy the source
residue 19. Simply repeating this branch is invalid. A complete return
map would require more branches and their construction costs. This
fixed-width result does not establish canonical reachability, a
growing-width reduction, or a subexponential pulse counter.

After the user's question about the concentration on fixed-width prefix
counters, the research decision is to retain this as a completed structural
checkpoint rather than expand the residue catalogue. Another fixed-width
counter would need a specific demonstrated connection to a uniform
canonical reduction to justify becoming the main task.

```sh
python nine_prefix_four_return_audit.py
python -m unittest test_nine_prefix_four_return -q
```
