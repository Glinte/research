# A complete period counter on the seven-cell Q section

For every triple of integers b>=1, a,c>=0, put

    Q(b,a,c) = (1,1,b,1,a,c,1),     M = b+a+c+4.

The [counter](frontier_corners.py) computes the primitive ordinary
period of Q and four visit counts in total bit cost polynomial in
log(M+2), including construction. It works on every cycle meeting Q.
The width is fixed at seven. The theorem leaves open cycles missing Q
and the subexponential counting question for the growing canonical root.

```python
from frontier_corners import count

answer = count(3, 2, 55)
assert answer == dict(event="cycle", endpoint=(1, 1, 3, 1, 2, 55, 1),
                      elapsed=13019, terminal_visits=1040, head_one_returns=1396,
                      boundary_returns=2, sigma_visits=2)
```

Terminal-one visits use pre-sweep states. Head-one, Q and Sigma_18
visits count positive arrivals, including the final checkpoint.
Sigma_18 is the set of Q states with min(b,a,c)<18.

The new step is a complete first-Q-return construction from corners
with b>=2. A corner has at least two of b,a,c below 18. The construction
uses adaptive residue classes and includes **two cubic first returns**.
These classes require a loop inside another loop in the certificate
below. The longest prefix outside all unbounded classes has largest
parameter only 36.

## 1. Composition of the counters

For b=1 use the [four-one prefix theorem](seven-prefix-four.md).
It also proves that the b=1 part of Q is invariant under the first
positive Q return. Thus the remaining Q cycles have b>=2 throughout.

For noncorners use the [threshold-18 interval
algorithm](seven-boundary-threshold.md). It returns either a complete
cycle or a first corner arrival. In the latter case move the starting
phase to that corner. For each encountered corner take one positive
Q return by the algorithm below, increasing the Q count by one and the
Sigma_18 count by the indicator that the destination lies in Sigma_18.
If the new Q state is a noncorner, use the interval algorithm again
to reach the next corner. The interval algorithm must find one because
the ordinary sweep permutes each finite mass shell.

The positive return map on corners is itself a permutation. There are
at most 3·18² corners at fixed mass, by choosing two small coordinates.
So the first repeated corner is the chosen starting phase. Its elapsed
clock is the primitive ordinary period because each segment stops at
its first eligible checkpoint. A phase shift preserves all five sums.
In particular, the entrance to a corner from a noncorner is already
included in that lap.

This is the [earlier corner composition](seven-boundary-corners.md)
with complete outgoing passages. Its polynomial binary-cost bound
follows once the new corner procedure is established. The clock
bound O(M⁴) also follows from the [rotation bound](frontier-rotation.md)
at width seven.

## 2. First Q arrivals by affine execution

Use ordinary head-one coordinates (1,z) with z of length six, A the
ordinary sweep, and J(y)=A(y+e_0). The first head-one return is

    z -> J^s(0 || A z[1:]),          s = z_0,        clock = s+1.

Every Q state has head one. To count terminal ones in this segment,
test the initial terminal and those of J^i(0 || A z[1:]) for
0<=i<s. After five injections the last entry is zero and the preceding
entries are positive. Further injections increase just the last entry.
This follows by induction on the width, since the first injection
leaves a positive first cell and puts a fresh zero at the head of the
remaining suffix. Thus test at most five individual injection sources,
then add one exactly when s>=7.

Each head-one step has affine output and clock, with constant visit
count, on any domain where all those decisions are fixed. To test
for Q, check z_0=z_2=z_5=1 and z_1>=1. All decisions reduce to
constant low values or lower bounds on affine forms. Short-circuiting
a failed Q test needs only one certified failure.

### Residues and loops

If every parameter is below 18, literal execution is bounded. Otherwise
exactly one parameter S is at least 18. There are

    18² + 2·16·18 = 900

possible patterns for the two fixed small coordinates. Start with
S=m t+r, m=1, r=0, t>=0. For a fixed pattern the [affine
executor](frontier_affine.py) tries to prove the entire first Q return
on all sufficiently large t.

For an individual step the state is affine in t. For a loop it is

    x(t) + j delta,           0 <= j < q(t),       q(t) = u t+v,

where delta is a constant vector. Execute one motif of h head-one
steps from this expression. Require its output to equal
x(t)+(j+1)delta identically, and require every source inside the motif
to fail the Q test. Each guard has the form

    A t+B+C j >= 0.

A guard with C<0 requires q<=floor((A t+B)/(-C))+1. Choose the
eventually least upper bound over decreasing guards. If its slope has
denominator f>1, partition this residue into f children of modulus mf
with residues r+m i, 0<=i<f, and restart on each child. With integral
slope, the floor changes only the intercept. Finally check q>=1 and
**all** guards at j=0 and j=q-1, raising the lower bound on t until all
hold. Affinity in j proves them throughout the strip. This last check
also handles ties in proposed bounds. The endpoint after q iterations
is x(t)+q(t)delta.

A motif clock A t+B+C j contributes

    q(A t+B) + C q(q-1)/2.

Constant visits contribute q times their count and the head-one count
is h q. Flat paths therefore have polynomial clock of degree at most
two and other weights of degree at most one. The implementation retains
three formal evaluations of the summed polynomials, even when some
evaluation points are outside the proved domain, and uses the resulting
polynomial only on the proved domain.

The search for a motif compares the current state to at most 100
earlier head-one states, matching slopes and small entries. The
difference suggests a translation. The proof checks the entire motif
again on the strip. An unsuccessful motif proposal can always be
discarded. Correctness requires a successful finite construction, which
is verified in Section 4.

## 3. Two nested families

Two leaves of this residue tree use [a separate
proof](frontier_nested.py). For d=0 or 4 and t>=3 the first positive
return is

    Q(12t+7+d,3,8) -> Q(12t+7+d,2,9).

| d | Elapsed sweeps | Terminal-one visits | Head-one returns |
| --- | --- | --- | --- |
| 0 | 216t³+1488t²+3088t+1686 | 90t²+435t+292 | 144t²+596t+402 |
| 4 | 216t³+1632t²+3764t+2370 | 90t²+465t+377 | 144t²+644t+506 |

Here are the complete stages in head-one coordinates. All lengths
count head-one returns. A transfer of h units from i to j decreases
coordinate i by h and increases coordinate j by h, with indices from
zero. Put

    X(j,k) = (1,4j+2,4k-2,3,17,d).

The entrance to X(0,3t) consists of 38 steps, an eight-step transfer
of four units from 2 to 4 repeated 3t-2+d/4 times, 69 steps, a
sixteen-step transfer of three units from 0 to 4 repeated 4t-3+d/4
times, then 97+4d steps. The same strip check as above proves this
entrance with threshold at most three.

For j>=0, k>=4 the outer transition is as follows.

| Source | Destination | Length |
| --- | --- | --- |
| X(j,k) | Y=(1,4j+2,6,3,4k+9,d) | 8(k-2) |
| Y | W=(1,17,1,5+d,4j+6,4k-9) | 62+2d+8j |
| W | P=(1,4k+5,1,5+d,4j+6,3) | 8(k-3) |
| P | X(j+1,k-1) | 86+2d+8j |

Rows one and three repeat transfers of four units from 2 to 4 and
from 5 to 1 respectively. Check the two bridges in rows two and four
directly at j=0 and j=1, keeping k unbounded. For j>=2 each bridge
has a fixed prefix, an eight-step motif repeated j-2 times and a
fixed suffix. Their prefix and suffix lengths are (30,48+2d) and
(34,68+2d) respectively.

For clarity, the multivariate transfer test works on independent
nonnegative integers. Write p for either j-2 or k-4 as appropriate
and r for the other free variable. Given source U_0+alpha p+beta r
and target V_0+gamma p+beta r, suppose the motif is to repeat p+B
times. Set delta=gamma-alpha and check V_0-U_0=B delta. With z motifs
completed and l further motifs after the current one, we have
p=l+z+1-B. Check the eight-step translation by delta from

    U_0 + alpha(1-B) + alpha l + gamma z + beta r.

The guard check uses nonnegative coefficients and intercepts on the
entire orthant l,z,r>=0, a sufficient superset of the needed domain.
For the bridges with B=0 the endpoint after one repetition at p=1
supplies a candidate gamma. This same orthant check proves that
candidate for all p. Every source in these checks must avoid Q.

Starting with j=0,k=3t, run 3t-3 outer transitions. The resulting
tail is X(3t-3,3)=(1,12t-10,10,3,17,d). The flat executor proves the
remaining path to the claimed Q destination, including avoidance of
all earlier Q states. Its threshold is three in both cases.

On j>=2 each outer transition has a bivariate quadratic clock and
affine visit counts, by the motif summation from Section 2. The two
early transitions j=0,1 have clocks of degree at most two in k.
Summing on j+k=3t for 0<=j<=3t-4 gives a cubic clock and quadratic
visit counts in t, valid for every t>=3. The entrance and final path
have degree at most two. The four exact ordinary computations at
t=3,4,5,6 therefore determine the table by polynomial uniqueness.

## 4. Finite verification

Run the following checks from this project's directory.

```sh
python frontier_corners.py
python frontier_corner_audit.py
python -m unittest test_frontier_affine test_frontier_nested test_frontier_corners
```

The first command verifies the whole adaptive partition by symbolic
execution. It enumerates 900 trees, 2903 flat leaves and two nested
leaves. The greatest modulus is 132. The flat paths use at most 972
accepted individual or repeated steps. The final flat parts of the
nested paths use at most 1118. The search limit is 1500 iterations at
each node. Exceeding it raises an error. All 2312 pre-threshold inputs
with S>=18 satisfy S<=36, so literal first-Q execution on the
complement has a uniform finite bound by permutation of the mass
shell. This finite verification, including both nested domain checks,
is part of the proof. A query compiles only the nodes that it needs.

The second command independently sweeps all ordinary cycles meeting
Q at mass 64 and compares the five weights and endpoint for every
one of the 1830 Q starts. There are 403 cycles, the largest period
is 102547 and at most 58 corner passages occur. The replay uses
2565384 ordinary sweeps and 15392304 gates. The tests also exercise
both nested families at t=10^120, including phase transport across
their first Q return.
