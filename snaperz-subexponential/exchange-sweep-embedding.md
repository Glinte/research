# The exchange map contains ordinary sweep powers at constant overhead

The arithmetic return family is F_(d,q)=P_d A^q E, with
E(a,z)=J^a(0,z) and J(x)=A(x+e_0). One possible continuation of
determinant or return-map elimination is to treat powers of E as a
simpler base operation. The following explicit construction tests that
proposal without enumerating a canonical orbit.

**Result.** Two fixed Catalan prefixes embed A^2 and A^3 into E with
three and six extra cells. Periods on these two embedded inputs recover
the original period by an lcm; terminal parity on the odd-stride input
recovers the needed physical bit. Thus a general fast exchange-period
and observable counter would already solve the original counting task.
No such counter is supplied, and literal exchange iteration has no time
advantage in this construction.

This is the inert-boundary mechanism in a different proposed base map,
not a new mechanism for accelerating the canonical trajectory. Its
purpose is to close the shortcut of assuming that E powers are easy
after eliminating the explicit A powers. A recursive family restricted
to other entrances is not excluded.

## 1. Two finite prefix calculations prove the all-width identities

Put

    B_2=(2,1,0),           B_3=(3,2,1,0,0,0),
    iota_c(x)=B_c || x,    c in {2,3}.

Both prefixes are Catalan, so iota_c maps C_n into C_(n+|B_c|).
Computing E first clears the head and then performs c injections.
The entire prefix calculation is:

| c | After clearing the head | Successive injection-sweep outputs |
| ---: | --- | --- |
| 2 | (0,1,0) | (2,0,0); (2,1,0) |
| 3 | (0,2,1,0,0,0) | (3,0,1,0,0,0); (3,2,0,0,0,0); (3,2,1,0,0,0) |

After every internal prefix sweep the last prefix coordinate is zero.
The boundary gate against an arbitrary suffix is therefore the identity,
and that suffix executes precisely one ordinary sweep. The prefix returns
to B_c after c injections. Consequently, for every Catalan x and t>=0,

    E(iota_c(x)) = iota_c(A^c x),
    E^t(iota_c(x)) = iota_c(A^(ct) x).                    (1)

The constructor copies x and appends a constant description; its cost is
O(n). The proof requires only the five displayed constant-size prefix
sweeps. It does not first discover a prefix period or the source orbit.

Each exchange block has exact physical clock c. Its terminal trace is

    x_last, (Ax)_last, ..., (A^(c-1)x)_last.              (2)

Thus both its full endpoint and its terminal-visit parity are preserved.
For arbitrary binary exponent k, one E-power query at floor(k/2), followed
by at most one ordinary sweep, computes A^k x through (1). This is an
oracle reduction; constructing or evaluating that power remains a cost.

## 2. Two periods and one parity give the complete pulse count

If x has primitive A-period p, the primitive E-period of iota_c(x) is

    L_c = p/gcd(p,c).                                    (3)

Indeed the first return in (1) occurs exactly when p divides ct. Since
2 and 3 are coprime,

    lcm(L_2,L_3)=p.                                      (4)

For a canonical source x=R_n, let v_n count terminal-one visits in one
ordinary lap. Sum (2) over the primitive E-cycle of iota_3(R_n). It gives

    V_3 = (3/gcd(p_n,3))*v_n.                            (5)

The multiplier is either one or three, hence odd. Therefore, for n>=2,

    epsilon_n = V_3 mod 2,
    T_n = (1+(V_3 mod 2))*lcm(L_2,L_3)-n+1.              (6)

Only a single parity bit is needed from the three-stride cycle. For n=1
the known exception is handled separately by (p_1,epsilon_1,T_1)=(1,0,1).
The readout checks the necessary identities (3), but those checks alone
do not certify arbitrary supplied period labels.

The two marked starting states are constructed directly from n. The
inner observable (2) costs at most two ordinary sweeps and a few bit
reads to evaluate; alternatively it is the actual internal terminal trace
of one E operation. A uniformly constructed exp(o(N))-time algorithm for
E periods and this observable on these specified inputs would therefore
solve the original task in exp(o(n)) time, including odd widths.

## 3. Scope and the explicit cost that remains

The image iota_c(C_n) is an invariant union of E-cycles. E is a permutation
of the Catalan domain, and the larger root R_(n+|B_c|) is outside this
image. Hence these inputs are **not** on the larger exchange map's own
root cycle. A solver promised only that cycle is not covered by (4)--(6).
This distinction is the same one that matters for the earlier stopped
sweep embedding.

The construction is in F_(0,0)=E. It does not assert that every parameter
pair (d,q) preserves these prefixes, or that the certified canonical
return maps enter them. It supplies no lower bound for canonical-only
elimination and does not assume exponential growth of p_n.

If the two exchange cycles are instead traversed literally, their total
number of injection sweeps is

    2L_2+3L_3 = (2/gcd(p,2)+3/gcd(p,3))*p >= 2p.         (7)

These sweeps are also on longer arrays. Even omitting the second cycle
never skips the ordinary inner computation: one exchange call performs
c inner sweeps. The constant-size input construction is not a fast
period construction.

Accordingly, do not continue this attempt by adding more fixed prefixes
or by benchmarking larger literal E cycles. A useful exchange-based
continuation must exploit a narrower proved entrance promise or actually
evaluate the retained long-time computation. The implicit determinant
and recursive-return constructors remain unresolved.

## 4. Implementation

`exchange_embedding.py` constructs the two inputs, provides the conditional
power reduction and counting readout, and includes fully charged literal
reference counters. `test_exchange_embedding.py` checks the two constant
certificates, every Catalan input through width seven, all intermediate
terminal samples, power-reduction queries, and complete canonical counts
through width eighteen against the independent midpoint counter.

No subexponential algorithm follows from these finite checks or identities.

The separate audit checks both embeddings on every Catalan input through
width eight, including the empty suffix: 4112 cases. It also traverses
both embedded canonical cycles through source width eighteen and compares
the recovered answer with the independent physical midpoint counter.
All prefix, embedded, and source sweeps and gate evaluations are charged.
Consequences for previously saved larger periods are labelled as theorem
applications, with zero new cycle replays; their prior source hashes and
original computation costs are retained.

Reproduce from this directory:

```sh
python -m unittest test_exchange_embedding
python exchange_embedding_audit.py > results/exchange-sweep-embedding.json
```
