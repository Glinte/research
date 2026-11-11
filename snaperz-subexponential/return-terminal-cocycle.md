# Terminal counts in induced returns, and a failed inner-power shortcut

The proposed shortcut was to split **intermediate** ordinary powers
inside F_(31,435), using shielded prefixes. Physical canonical states
are erodible and have no such prefix, but the exchange E can produce
nonerodible intermediate states. Thus the proposal was not excluded by
the earlier inert-cut calculation on the physical input alone.

The bounded experiment completes the actual width-42 first-terminal
query, including its endpoint and clock. It uses 151 weighted returns
and finds the first event at sweep 71,209. Paying for all small cycles
through width eight saves only 11,448 local gate evaluations relative
to the same reduced evaluator without that catalogue. It removes **no
literal sweep evaluations**. This is not a useful asymptotic mechanism.

The calculation needed an exact terminal-visit observable on the
induced maps. We derive it below, including the endpoint correction for
an individual excursion. On a full return the correction telescopes,
so the implementation also computes complete pulse counts without a
midpoint replay. The underlying section-parity theorem and the endpoint
return identities are prior results; this is their explicit composition
in the arithmetic family.

## 1. The natural terminal count

Use the existing A/P/E notation, where P is a **tail** sweep, and

    J(x)=A(x+e_0),       E(a,z)=J^a(0,z).

For a residual Catalan input of width m>=2, give the primitives the
following integer observables, always counting input states:

    c_A(x) = x_last,
    c_P(x) = x_last,
    c_E(a,z) = sum_(t=0..a-1) (J^t(0,z))_last.           (1)

P in (1) acts on the nonempty tail. At width one a tail sweep has no
terminal coordinate, so this convention must not be extended unchanged.
During the indicated Catalan-compatible A, P, and J computations the
terminal values are zero or one. The shifted-prefix inequalities used
in the original arithmetic-family proof establish this also for the
deficient-mass tails and partial injection paths.

Observables compose by

    c_(V U)(x)=c_U(x)+c_V(Ux).                            (2)

Let c_F be the resulting sum for F=P^d A^q E. Computing it literally
requires the same inner sweeps as computing the endpoint, with one
additional integer accumulation per sweep. A power evaluator may
instead return its endpoint and the sum in one block.

## 2. Why the physical return has this observable

First consider the seed removing two cells. In raw coordinates the
proved return is

    (a+2,0,0,z)  ->  (v_0+2,0,0,A^2(v_tail)),
    v=A E(a,A z),       duration=a+4.                    (3)

The chronological reduced program is P, E, A, P, P. The first physical
sweep observes z_last and prepares the suffix A z. The next a sweeps
observe exactly the a inputs of J^a(0,A z). The next sweep observes the
terminal of E(a,A z). The final two observe the two inputs of the tail
power A^2(v_tail). Thus (3) preserves the **integer** terminal count,
not just its parity, when z is nonempty.

The subsequent zero-prefix inductions preserve this property. In the
initial identity

    E(a+k,0^k,z)=(1^k,E(a,A^k z)),

the first k injection ticks observe the k inputs of A on z; all later
ticks observe the smaller injection path. For the remaining fixed
program, the existing [interface certificate](return_family_certificate.py)
supplies the same arbitrary right occupancy to both computations at
every microstep and proves equal updated right occupancies. Any further
suffix therefore has the same state at every microstep in both runs.
In particular its terminal observations agree. A residual width m>=2
puts the terminal in this external suffix; the one-cell terminal case
is different. This transfers the count through all the certified
removals 2,3,4,8,16 without a new orbit enumeration.

Now account for the normalization. For a certified removal R, define

    Psi_R(x) = sum_(j=1..R-1) (A^(-j)(x_tail))_last,
    D_R(x) = (x_0+R,0^R,A^(-(R-1))(x_tail)).             (4)

The raw reduced return is P^(-(R-1)) F P^(R-1). The first tail shift
contributes Psi_R(x), and the final inverse shift subtracts
Psi_R(Fx). Consequently an actual physical first-return block has

    endpoint = D_R(Fx),
    duration = x_0+d+q,
    terminal visits = c_F(x)+Psi_R(x)-Psi_R(Fx).          (5)

Equation (5) counts the half-open interval from the input up to, but
excluding, its endpoint. The endpoint terminal bit is tested separately
when locating a first positive-time event.

Around a complete reduced cycle the potentials cancel. Hence summing
the natural counts alone gives v_n, and the existing theorem
epsilon_n=v_n mod 2 gives the complete pulse count. No midpoint state
or per-block decoder is needed in that complete counter.

### The one-cell exception cannot be ignored

For physical width 17 and removal 16, the residual root is (1).
Blindly using (1) gives 435 natural visits, whereas the physical lap
has 436 visits and period 467. The implementation requires at least
two residual cells. Another certified smaller removal or the ordinary
counter handles this width. No all-width claim silently includes the
invalid terminal convention.

## 3. The inner-power decomposition

If u is a balanced Catalan prefix whose entire A-cycle has terminal
zero, its boundary gate is always inert. For every suffix z and t>=0,

    A^t(u || z)=A^t(u) || A^t(z).                        (6)

The final-coordinate sum in (1) is the corresponding sum for z.
The small prefix period may cross arbitrarily many internal reset
branches; exact cycle lookup handles them without fixing a branch word.
But the suffix power remains a required computation.

The prototype builds all 2,055 Catalan states at widths 1--8 into
134 complete cycles. This costs 2,055 sweeps and 13,466 gates.
An identically zero terminal word certifies a shield. A queried prefix
is split only after exact catalogue membership and mass balance are
checked. Entire small inputs can also use their stored period and
terminal prefix sums. An unsupported larger power is evaluated literally.

The opportunity is real: E sends the erodible state (2,1,1,0) to the
shielded state (2,2,0,0). More relevantly, the first intermediate
power in the width-42 job has shielded prefix (3,1,0,2,0,0).
The physical 42-cell state itself has no permanently isolated prefix.
Applying the earlier physical-domain exclusion to every intermediate
state would therefore have been an invalid shortcut.

## 4. Complete first-event calculation and cost

Start from the explicit SOURCE_42, with no supplied event time.
Literal evolution discovers the sixteen-zero section at time 260.
Normalize its retained tail by fifteen sweeps, then use (5) to skip a
whole family block only when both its visit count and endpoint terminal
bit are zero. Decode and replay the first event-containing block to
locate the exact event and endpoint. This does not infer the physical
event position from the natural lower-dimensional observations.

Both versions use 151 family steps. The final block starts at time
70,758 and lasts 470 sweeps. Its natural count is 12 and its potential
changes from 0 to 2, giving **10 physical visits**. Replaying 451 sweeps
finds the first event at 71,209. This is a concrete instance where
omitting the coboundary would give a wrong individual-block count.

| Work | No catalogue | Catalogue through eight |
| --- | ---: | ---: |
| Literal forward sweeps | 71,694 | 71,694 |
| Literal inverse sweeps | 2,280 | 2,280 |
| Forward gates | 1,799,030 | 1,774,116 |
| Inverse gates | 54,720 | 54,720 |
| Catalogue sweeps | 0 | 2,055 |
| Catalogue gates | 0 | 13,466 |
| Total gates | 1,853,750 | 1,842,302 |

There are 18 certified splits, covering 3,386 prefix-sweep occurrences.
Those are not 3,386 eliminated whole sweeps: the corresponding larger
suffixes are still explicitly advanced. After construction, the net
gate saving is 11,448, about 0.62%. Catalogue lookups, state scans,
tuple operations and integer arithmetic are additional costs, so this
is not a runtime speedup claim. The already known sixteen-cell
reduction explains most of the difference from the independent
42-cell reference's 2,919,569 gates.

Close this inner-shield experiment as a primary acceleration direction.
Increasing its catalogue would repeat the old construction-cost issue.
The exact observable (5) remains useful for future return identities,
but no recursively controlled family or subexponential counter follows.
