# An exact halving reduction for the sharp terminal witnesses

Let x_n be the recursive erodible witnesses in the
[sharp terminal-three theorem](terminal-three-barrier.md), and put

    P_m = (1,2,0)^floor(m/3) || 1^(m mod 3),    P_0=empty.

There are two exact endpoint identities, valid at every width:

    A_n^n(x_n) = P_n,
    G^n(x_n) = (1,2,0)^floor((n+1)/6) || 1^r,
    r = floor((n+1)/3) mod 2.                              (1)

Thus the erasure problem reduces, after exactly n steps, to a periodic
word of about half the original width. The ordinary endpoint retains
the original width. Its terminal-one visit count at times 1,...,n is

    n - floor(2n/3) + floor(n/3).                          (2)

Both endpoints and the count have compressed formulas with a constant
number of operations on O(log n)-bit integers. No orbit or erasure-time
oracle is used. Explicit output still costs its length. This is an
erasure reduction on a particular family, not a canonical period counter.

## 1. The finite projection triangle

Write pi for deletion of the rightmost unit and the final zero cell.
The finite payload calculation in the witness proof gives the stronger
identity

    pi(A_n^t x_n) = A_(n-1)^(t-1) x_(n-1),  1<=t<=n.     (3)

Here is why the calculation controls the whole state. For n not equal
to two modulo three, A_n x_n=x_(n-1)||1. During the next n-1 sweeps,
the payload is above the parent's maximal position at each fall and
is pulled down on the following rise. Stays swap the two active
positions. Every step avoids a changed arrow, as in the witness proof.
For n equal to two modulo three, start instead with
A_(n-1)^(-1)x_(n-1)||1. The parent's initial terminal history is
111011..., so the first two stays return the payload to its upper
position before the first fall. The same argument covers all n sweeps.
These are the finite windows already proved there; no infinite
three-periodic history is assumed. Width two is a direct check.

Induct on n to obtain the first identity in (1). At time n the
projection in (3) is P_(n-1). If n is one or two modulo three, the
terminal bit is one, so the full state is P_(n-1)||1. If n is zero
modulo three, that bit is zero. Since P_(n-1) ends in one, the added
rightmost unit must join that last one, giving the suffix (1,2,0).
These are exactly the three cases of P_n. The base n=1 is immediate.

## 2. Erasure follows a two-coordinate walk

At time t<=n, let d be the number of deletions so far. Then

    G^t(x_n) = A_m^s x_m,  m=n-d, s=t-d.                  (4)

Before t=n we have s<m, so the next sweep remains inside the window
of (3). A nondeleting step increases s by one. A deleting step uses
(3) to replace (m,s) by (m-1,s). The terminal theorem says the next
step deletes exactly when s+m+1 is nonzero modulo three.

The residue of s+m therefore evolves as follows:

    0 -> 2 by deletion,
    2 -> 0 without deletion,
    1 -> 0 by deletion.

Starting at s+m=n, the deletion words are consequently

    n=0 mod 3: D,N,D,N,...
    n=1 mod 3: D,D,N,D,N,...
    n=2 mod 3: N,D,N,D,... .                              (5)

Only their first n entries are asserted. At t=n, equation (4) has
s=m. Counting (5) gives

    m = 3 floor((n+1)/6) + (floor((n+1)/3) mod 2).

The ordinary endpoint identity at width m now gives the second identity
in (1), including m=0 at n=1. At most one cell is deleted per step, so
the original width-n state cannot have emptied before this checkpoint.
In particular, its exact erasure clock satisfies

    H(x_n) = n + H(G^n x_n).                             (6)

Finally, (2) counts the nonzero entries of the original terminal word
at times 1 through n. It must not be confused with the deletion count
in (5): after the first deletion those observations belong to different
systems.

## 3. The six-width affine plateaus

For q>=1 put B_q=(1,2,0)^q. Its ordinary image is R_3^q and ends in
zero. The boundary gate against an appended one is therefore idle, so

    G(B_q||1) = G(B_q),  H(B_q||1)=H(B_q).

Consequently, for every n>=5,

    H(x_n)-n = H(B_floor((n+1)/6)).                       (7)

This proves affine plateaus of six successive widths at arbitrarily
large n, without assuming a doubling law for the remaining clocks.
The exceptional small values are H(x_1)=1 and H(x_n)=n+1 for 2<=n<=4.

The [implementation](terminal_three_erasure.py) exposes compressed
endpoints, the intermediate width and phase, and the ordinary visit
count. Independent occupancy sweeps check the finite projection triangle,
every intermediate erasure phase, and both endpoints. The formulas do
not recognize an arbitrary state as x_n, nor compute its full ordinary
period. A further reduction must handle the repeated B_q blocks.

## 4. Three exact transformations of repeated blocks

There is a useful sufficient condition for pairing blocks. Suppose D
erases for the first time at h, and the ordinary trajectory of D||D
has terminal zero at every positive time through h. Put E=A^h(D||D).
Then, for every q>=0 and r in {0,1},

    G^h(D^(2q+r)) = E^q.                                 (8)

To prove this, consider one step. Whenever A(U) ends in zero, its
boundary gate against any following Catalan word V is idle, giving

    G(U||V) = A(U)||G(V).

The same statement holds with several copies of U and an empty V.
Apply it at each of the h steps, taking U=A^t(D||D) and using the
eroding single D as the final V when r=1. This is an induction on time
and on the number of pairs. No claim that D itself is silent is needed.

The following finite certificates satisfy the hypothesis:

| Input block | Width | First erasure time h | Output block |
| --- | ---: | ---: | --- |
| D_0=(1,2,0) | 3 | 6 | D_1=(4,0,0,2,0,0) |
| D_1 | 6 | 16 | D_2=(5,0,0,1,0,1,1,0,1,2,1,0) |
| D_2 | 12 | 59 | D_3 below |

    D_3=(8,0,0,1,1,1,0,0,2,0,0,0,
         0,2,1,4,0,0,0,0,2,2,0,0).

Composing (8) proves the all-q identity

    G^81((1,2,0)^q) = D_3^floor(q/8).                     (9)

An extra terminal one in (1) merges after one step when q>=1; when
q=0 it erases immediately. Consequently, for every n>=1,

    G^(n+81)(x_n) = D_3^floor((n+1)/48).                 (10)

For n>=47 this endpoint is nonempty, so

    H(x_n)-n = 81 + H(D_3^floor((n+1)/48)).              (11)

This proves affine plateaus of 48 consecutive widths at arbitrarily
large n. It does not assume that the unknown values at the successive
blocks are equal. Literal erasure of the fixed 24-cell D_3 takes 9907
steps, giving the exact initial intervals:

| Widths n | H(x_n)-n |
| --- | ---: |
| 1 | 0 |
| 2--4 | 1 |
| 5--10 | 6 |
| 11--22 | 22 |
| 23--46 | 81 |
| 47--94 | 9988 |

## 5. The fourth pairing fails, but a boundary-aware identity survives

The doubled D_3 emits its first terminal one at time 9803, before the
single D_3 has erased. Thus the zero-boundary hypothesis used in (8)
fails. This is not merely an inconclusive sufficient test: after 9907
erasure steps, D_3^2 and D_3^3 have distinct widths 36 and 60. The two
inputs cannot be replaced by the same fourth-stage block as (8) would
require.

There is nevertheless another exact transformation. Define

    X=(9,0,0,1,1,1,0,0,2,0,0,0,0,1,2,0,1,3,
       0,1,2,0,1,1,0,1,2,1,0,2,0,0,2,2,0,0),
    Y=(1,3,0,1,1,0,3,0,1,1,5,0,1,1,0,0,0,2,0,0,2,2,0,0).

For every q>=2,

    G^9907(D_3^q) = X || Y^(q-2).                        (12)

For q=0 or 1 the endpoint is empty. This replaces the failed pairing
by a distinct prefix and repeating tail; it does not eliminate the
remaining erasure problem.

Here the all-width proof uses the existing
[binary sweep boundary identity](all-one-erasure-plateaus.md). Compose
9907 copies of the four-state transducer, all initially N, and feed
three copies of W(D_3), without terminal flushing. The emitted words
have lengths 7,65,48. The first consists entirely of ones; the first
two together equal W(X); the third equals W(Y). Most importantly,
the complete 9907-state configurations after the second and third
copies are identical. Hence every subsequent copy emits exactly W(Y).
An infinite input tail of ones emits no zero, so deleting trailing
ones recovers the finite erasure endpoint. These checked finite
identities prove (12) at every q, rather than extrapolating from three
observed occupancy endpoints.

Combining (10) and (12), with q=floor((n+1)/48), gives

    G^(n+9988)(x_n) = X || Y^(q-2),  n>=95.              (13)

Its elapsed time and compressed endpoint use a constant number of
integer operations once the fixed certificate has been checked. The
same checkpoint is empty for n<95, but then it generally exceeds the
first erasure time. For n>=95 the residual is nonempty, and therefore

    H(x_n) = n+9988+H(X||Y^(q-2)).                       (14)

The initial audit followed X for 200,000 independently simulated erasure
steps, retaining all 36 cells. That capped run did not compute its clock.
By balanced-prefix coupling, (14) gives H(x_n)>n+209988 for every
n>=95. The bound is finite evidence about a fixed explicit state
combined with an all-width theorem, not a claim about asymptotic growth.

The subsequent [residual continuation](terminal-three-residual.md)
computes H(X)=237197 and proves H(x_n)=n+247185 for 95<=n<=190.
It identifies the next 72-cell residual but does not compute its clock.

## 6. Cost and scope

The pair constructor explicitly erases D and sweeps D||D, stopping if
the pair emits or a supplied cap is reached. Its time is O(h|D|), and
the successful certificate is independently replayed with tuple gates.
A failure of the sufficient hypothesis makes no statement about other
transformations. The fourth attempt records the first emission at 9803.

The tail constructor pays for all three copies in the 9907-layer
cascade. It checks equality of complete configurations, every emission,
and the Dyck conditions on the decoded prefix and tail. A separate
verifier replays the existing cascade implementation. Caps are explicit;
construction is not treated as a free compiled power table.

The queries in [terminal_three_erasure.py](terminal_three_erasure.py)
return the endpoints of (10) and (13) without materializing the input
witness or a long trajectory. Their validity is specific to the proved
family. Equation (2) also supplies the ordinary terminal parity during
the first n sweeps. Later erasure reductions do not, by themselves,
supply the original ordinary endpoint or its skipped terminal parity.

These identities explain the observed jumps and supply a concrete
dimension-reducing erasure transformation. What remains is to handle
the broader family X||Y^k with a controlled construction cost, or to
find an analogous transformation for hard canonical return jobs. Merely
compiling more fixed-time cascades does not establish subexponential
counting.

The [dyadic spatial-period theorem](unary-dyadic-periods.md) now proves
that every repeated-input cascade has a power-of-two eventual period,
with an exp(O(t)) configuration bound at fixed time t. This explains
the spatial doubling but does not imply a doubling law for H.

## 7. Verification

All 33 related tests pass. The
[charged audit](results/terminal-three-erasure.json) checks both diagonal
endpoints and all three pair checkpoints through width 200, six full
boundary checkpoints, and five independent first-erasure controls. It
also agrees with all fifty previously saved witness clocks. The tests
check every intermediate erasure phase through width 55, finite payload
projection through width 70, generic small pair certificates, tampered
certificates, explicit caps, and compressed queries at n=10^100+17.

Constructing the three pair certificates uses 162 sweeps and 2166 gates;
their independent replay has the same cost. The tail certificate uses
29,721 layer dispatches and 1,424,520 binary transitions. Its separate
replay charges the dispatches and the upper bound of 1,426,608 binary
transitions. Literal independent controls total 395,203 erasure sweeps
with 19,099,698 gates, and 20,100 ordinary sweeps with 2,666,600 gates.
Witness construction, the failed fourth pairing, and source hashes are
recorded separately in the audit.

```sh
python -m unittest test_erasure_block_transforms test_terminal_three_erasure test_terminal_three_barrier test_all_one_erasure test_eroding_prefix test_binary_sweep_transducer
python terminal_three_erasure_audit.py
```
