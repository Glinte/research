# Oscillator chains: exact local returns and a failed doubling pattern

The fixed-background barrier does not apply to oscillating backgrounds.
This experiment adds a single unit to a chain of explicit three-cycles
and asks whether its return computation closes recursively on their
phases. Two exact local returns do close, with clocks 23 and 297. The
remaining return type already accounts for almost all elapsed time.

A tempting binary-counter extrapolation fails at seven blocks. The
verified phase maps through seven blocks are compatible under truncation,
and hence form an automorphism of a finite rooted binary tree. Its last
level has two 32-cycles, with distinct physical periods 535,463 and
910,564. No all-width phase-map theorem or fast clock constructor follows.

Code: [oscillator_chain_returns.py](oscillator_chain_returns.py).
Finite certificates and measurements:
[oscillator-chain-returns.json](results/oscillator-chain-returns.json).

## 1. A single added unit over a period-three background

The five-cell silent block has phases

    B_0 = 22010,       B_1 = 12200,       B_2 = 30110,
    A B_s = B_(s+1 mod 3).

For r>=1 and a binary word b=(b_0,...,b_(r-2)), put

    s_0=0,       s_(j+1)=s_j+2b_j mod 3,
    X_r(b) = (B_(s_0) || ... || B_(s_(r-1)) + e_0) || 0.

The added unit is at the head of the whole concatenation. The background
before addition has period three; X_r(b) is a Catalan state of width
5r+1. Each block is Catalan, the extra unit raises every proper block
boundary surplus by one, and the final zero consumes that one unit.

Let S_r be the larger section allowing every relative phase difference
in {0,1,2}, with the first phase still zero. Its first positive return
exists because A is a permutation. The binary family above allows only
differences zero and two. Closure of that family under the section return
is a hypothesis to check, not part of its definition. The audit recognizes
all of S_r so that a difference-one return cannot be silently skipped.

All these initial states have leading triple 320 and conserved color
chi=1. Thus they are foreign to the canonical cycle. The motivation is
to find composable interacting returns; a result about this family alone
is not a canonical pulse counter.

## 2. Two suffix-isolating local identities

Define U(s_0,...,s_(a-1)) to be the concatenated a blocks with one unit
added to its head, without the last appended zero. Direct finite gate
calculation gives

    A^23 U(0,0)   = U(0,2),
    A^297 U(0,2,2) = U(0,0,2).                            (1)

At every intermediate time, including the endpoints, the final cell
of the displayed prefix is zero. Neither trajectory reaches another
normalized phase section before its displayed endpoint.

These are finite identities with complete certificates, rather than
fits to the measured long cycles. The saved result contains all 24
ten-cell states and all 298 fifteen-cell states. The verifier checks
every adjacent pair using a separate scalar gate implementation, checks
every outgoing zero, and rules out every earlier normalized section.
Only 320 fixed sweeps are needed to construct or verify this certificate.

Now append any nonnegative suffix z. At the outgoing gate, the verified
zero makes the gate the identity regardless of z's head. Induction gives
the all-suffix identities

    A^23 (U(0,0) || z)    = U(0,2) || A^23 z,
    A^297(U(0,2,2) || z)  = U(0,0,2) || A^297 z.           (2)

For a nonempty suffix, the full terminal-one count is exactly its own
terminal-one count over the indicated shorter power. For an empty suffix
it is zero. Thus endpoint, elapsed clock and terminal parity are retained;
an arbitrary suffix power is still a real subproblem to evaluate.

On the encoded oscillator chains, every suffix block follows a known
three-cycle. In the first identity the last involved block advances from
phase zero to phase two, exactly its unforced advancement by 23. In the
second it retains phase two, exactly its advancement by 297. The phase
difference across the outgoing cut is consequently unchanged. Hence,
for every binary suffix word w,

    0w  -> 1w,       first-return clock 23;
    10w -> 01w,      first-return clock 297.                 (3)

Both full terminal counts are zero. Earlier returns of the full chain
would return the certified prefix, so (3) gives first positive returns,
not just selected powers. The implementation changes the supplied phase
code without source replay. Reading or expanding the code still costs
linear work in its length.

The case starting with `11` is deliberately left undefined. A chain with
no bits or just the bit `1` also needs separate treatment. No local rule
is guessed for these cases.

## 3. The finite phase maps and the exact doubling failure

The audit exhausts the binary family for every r from one through seven.
At a given width it discovers complete physical cycles, records every
positive section return, and starts a new cycle at an unvisited code.
A second implementation independently checks every physical transition,
every section occurrence, and primitivity. All 127 binary codes across
these levels are covered, including both cycles at r=7.

Let F_r denote the measured first-return map on r-1 bits. The exhaustive
finite checks give

    F_r(b_0,...,b_(r-2))[:r-2] = F_(r-1)(b_0,...,b_(r-3))
                                                        (2<=r<=7). (4)

These are bijections agreeing when the last bit is removed. Equivalently
they define an automorphism of the rooted binary tree through depth six.
This is a connection to that mathematical structure at the verified
finite depths; extension to every depth remains unproved.

In fact the verified maps have the simultaneous Boolean form

    b'_j = b_j XOR g_j(b_0,...,b_(j-1)),

with the following guards; products are Boolean AND and 1-b is NOT b:

    g_0 = 1,
    g_1 = b_0,
    g_2 = b_0 b_1,
    g_3 = b_0 b_1 (1-b_2),
    g_4 = b_0 b_1 (1-b_2)(1-b_3),
    g_5 = b_0 b_1 (1-b_2)(1-b_3).                           (5)

Use only the guards whose coordinates exist. Formula (5) is established
by the complete finite return tables, not an induction beyond six bits.
In particular g_4=g_5, so b_4 XOR b_5 is invariant at r=7. This is the
explicit reason that the next binary level splits into two cycles.

| Blocks r | Physical width | Phase-cycle lengths | Physical primitive periods |
| --- | --- | --- | --- |
| 1 | 6 | 1 | 10 |
| 2 | 11 | 2 | 132 |
| 3 | 16 | 4 | 1,131 |
| 4 | 21 | 8 | 6,632 |
| 5 | 26 | 16 | 41,731 |
| 6 | 31 | 32 | 123,763 |
| 7 | 36 | 32, 32 | 535,463; 910,564 |

Thus the all-zero phase code does not visit all 64 binary configurations
at r=7. The observation of full binary cycles through r=6 cannot justify
an exponential-period theorem for this family. The two distinct periods
at r=7 also show that the phase-cycle length alone does not determine
the physical clock.

## 4. What remains inside the long return

Each r=7 phase cycle has 32 edges. Exactly sixteen start with `0` and
eight with `10`, so the two proved local rules cover 24 of the 32 edges.
Their total elapsed time is only

    16*23 + 8*297 = 2744.

The eight `11` edges contain the remaining 532,719 sweeps on one cycle
and 907,820 on the other. Thus even solving three quarters of the phase
returns here removes less than one percent of the elapsed clock.

The concrete continuation is a parameterized transformation for `11w`
that computes the resulting bits, exact elapsed time and observation
through strictly smaller problems, with all construction work included.
Another fixed list of short phase rewrites would not address the measured
dominant cost. Nor would proving only the endpoint relation (4).

There is no canonical coverage theorem for these prefixes. Before making
this a main counting route, a useful recursive clock rule would also need
a connection to canonical returns. The present result is a bounded
constructive detour and a counterexample to a specific extrapolation.

### A fixed-cut attempt inside `11w`

The next checked proposal separates the first fifteen cells and skips
their quiet intervals between interactions with the suffix. The boundary
flux can be computed exactly: sweep the isolated prefix, then emit one
unit if its terminal is at least two; if its terminal is one, pull the
old suffix head; otherwise the flux is zero. Independent full replay
verifies the same flux from the prefix's change in mass.

The [fresh cut audit](results/oscillator-hard-cut.json) gives:

| Input bits | First-return clock | Nonzero boundary contacts | Distinct prefix states |
| --- | ---: | ---: | ---: |
| 11 | 788 | 0 | 788 |
| 110 | 5,331 | 1,660 | 4,975 |
| 1100 | 20,230 | 10,108 | 17,527 |
| 11000 | 13,313 | 6,135 | 8,689 |
| 110000 | 55,429 | 23,853 | 41,844 |

The first row has only a zero beyond the cut. With further oscillator
blocks, the boundary is active on a substantial fraction of the actual
sweeps. These controls do not support a few-contact decomposition, and
literal prefix-state caching still constructs much of the trajectory.
This is finite evidence against that proposed implementation, not an
asymptotic lower bound or a rejection of nonliteral coupled reductions.

[oscillator_cut_audit.py](oscillator_cut_audit.py) charges 95,091 prefix
sweeps (1,331,274 gates), 95,091 full source sweeps (2,963,595 gates),
and the same full work again for independent scalar validation. A
continuation needs to summarize several interacting boundary events
together; expanding the same fixed-cut cache is not the next step.

## 5. Verification and accounting

Five focused tests check the constant certificates, arbitrary-mass suffix
factorization, first returns on long chains, small complete phase maps,
and explicit rejection of unsupported and nonbinary inputs.

The [audit](oscillator_chain_audit.py) has a two-million-sweep cap per
discovered physical cycle and completes all requested levels. Discovery
costs 1,619,426 sweeps and 55,518,085 gates; independent reference replay
costs the same again. Every step also has a charged section test. Fixed
local-certificate construction and verification are accounted separately.
Six source hashes accompany the saved data. The work totals do not include
the preceding exploratory searches on other widths and backgrounds.

These are literal, explicitly charged finite experiments. The local
identities use fixed finite proof work; the larger maps were not obtained
by a fast return-clock constructor. The subexponential canonical counting
objective remains open.
