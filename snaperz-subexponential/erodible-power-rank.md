# Exponential spatial rank even on erodible powered inputs

**Theorem.** Let r>=1, 5r+9<=k<=8r+16, and n>=4r+8+k. Consider the
powered relation K_(n,k)(x,z)=[z=A_n^k(x)] only on pairs for which **both**
x and z are erodible Catalan states with chi=eta=0. Encode each state as
a binary Dyck word of length 2n. At the cut after 8r+16 aligned
input/output positions, every exact separated linear representation of
K has dimension at least **2^r**, over every field. The representation
may depend on n, k, and position, and its behavior outside the promised
domain is unrestricted.

This closes the erodible-domain escape for the
[spatial power-compilation theorem](binary-power-rank.md). Exact
matrix-product operators and weighted automata cannot evade the bound
by cancellation or by imposing both known root colors and erodibility.
The earlier [erodible transducer theorem](erodible-power-obstruction.md)
did not by itself give this rank conclusion.

The obstruction concerns an explicit representation, not the time needed
to evaluate one power: k is linear in n and literal evaluation is
polynomial. Different variable orders or encodings, nonlinear implicit
computation, canonical-only representations, and scalar counting remain
outside the theorem. The erodible first-deletion endpoint relation is
a separate interface, now handled by the [two-root event-rank
extension](erodible-event-rank.md), including a supplied-clock promise.

The later [whole-cell power theorem](physical-power-rank.md) proves an
exponential rank bound in the natural physical-cell order on the broader
Catalan joint-color domain. It uses a different transport family whose
erodibility is unproved; it is not a whole-cell extension of the erodible
promise proved here.

The subsequent [combined-filter extension](filtered-power-rank.md) adds
I_16 membership on both sides of the relation, while retaining erodibility
and both colors. Reverse erasure from a seed already in the section
supplies that promise for every cross pair. More generally, any fixed
finite collection of these section filters changes only constants in
the exponential aligned-binary rank bound. The canonical-only escape
and alternative representations remain open.

## 1. Appending a root preserves the erasure core

Let I=A^-1, B(x)=I(x||1), R_h=(h,0^(h-1)), and R_0=empty. For every
Catalan x, k>=1, and 0<=j<=k,

    I^j(x || R_k) = B^j(x) || R_(k-j).                       (1)

For h>=2, the right-to-left inverse sweep sends the root suffix R_h to
`1 || R_(h-1)`. Its subsequent boundary and prefix gates act exactly as
I on x||1, without changing the remaining root. Thus

    I(x || R_h) = B(x) || R_(h-1).

For h=1 this is the definition of B. Induction proves (1). The width and
mass agree at every stage; no erasure trajectory is searched.
Inverse sweeps and append-one preserve c. Taking j=k therefore proves

    c(x || R_k) = c(B^k(x)) = c(x).                         (2)

Appending further ones preserves it too. In particular, an erodible
prefix admits a common root suffix of arbitrary length. This does not
assert closure under arbitrary Catalan suffixes: `(1)` and `(2,1,0)`
are erodible, but their concatenation `(1,2,1,0)` is shielded. Nor does
(2) turn a nonerodible parent into an erodible input.

It does not supply a forward event clock. The tempting formula
tau(x||R_k)=H(x)+|x|+k-1, even under k>=H(x), is false: x=(1,2,0)
has H=6, but x||R_7 has first deletion at 306 rather than 15. The tests
replay this example. The inverse identity and core closure do not assume
such a clock formula.

## 2. A common output prefix after the powered sweep

Use the proved prefix family y_sigma from
[the erodible power construction](erodible-power-obstruction.md#2-two-common-completions-inside-the-promised-domain),
indexed by sigma in {0,1}^r. Its properties are:

* The 2^r prefixes are distinct, have width m=4r+8, and satisfy c=chi=eta=0.
* Their G words are `01`, followed by r blocks `1111` or `11101`, followed
  by seven ones. They empty by time 5r+9.
* For 5r+9<=k<=2m, the k-layer binary sweep cascade, after W(y_sigma),
  has emitted `1^(2m-k+1)` and is in configuration `(N,R,q_3,...,q_k)`
  with every q_i in {S,R}.

These are uniform consequences of reverse-erasure identities and the
four-state transition table. One y_sigma takes O(r) inverse sweeps on
O(r) coordinates to construct, hence O(r^2) gates.

Complete every input with the same suffix:

    x_sigma = y_sigma || R_k || 1^p,  p=n-m-k>=0.            (3)

Equation (2) and append-one closure prove erodibility. The suffix leaves
the first four cells unchanged, retaining both colors. Ordinary sweep
invariance supplies the same promises for A^k(x_sigma).

The binary input suffix is `1^k 0^k (10)^p`. Feed its initial k ones
into the configuration above. The N layer consumes the first one,
emits k-1 ones, and ends in S. Each later S/R layer copies that run
unchanged. The output emitted so far is therefore

    1^(2m-k+1) 1^(k-1) = 1^(2m).                          (4)

This word is independent of sigma and has exactly the length of
W(y_sigma). Finish the remaining input and terminal emissions. For a
residual V_sigma of length 2(n-m),

    W(A^k(x_sigma)) = 1^(2m) V_sigma.                      (5)

The V_sigma are distinct because the x_sigma are distinct and A^k is
a permutation. No explicit formula for them or erasure-time bound for
the completed inputs is needed.

## 3. An identity submatrix entirely inside the promise

At the spatial cut after 2m positions, take

    row sigma:  (input W(y_sigma), output 1^(2m)),
    column tau: (input 1^k 0^k (10)^p, output V_tau).

Every cross input is exactly x_sigma; every cross output is exactly
A^k(x_tau). Both are erodible and have chi=eta=0, including off-diagonal
pairs. The cross output equals A^k(x_sigma) precisely when sigma=tau.
Thus the complete 2^r-by-2^r submatrix is the identity. No common-weight
restriction is needed because the row output prefix is fixed.

If K factors across the cut as

    K(a b) = sum_(j=1)^D L_j(a) R_j(b),

this submatrix has rank at most D. Its rank is 2^r over every field,
proving the theorem. The factors can be arbitrary and allow cancellation;
this is a linear-rank proof, not just state distinguishability.

## 4. Linear and dyadic powers

For every n>=26, choose r=floor((n-17)/9) and k=5r+9. Then
m+k=9r+17<=n, giving rank at least 2^floor((n-17)/9) at a linear power.

For repeated squaring, let n>=32 and let k be the largest power of two
not exceeding n/2. Set r=floor((k-9)/5). Then r>=1 and

    5r+9 <= k <= 5r+13 <= 8r+16,
    m+k = 4r+8+k <= (9k+4)/5 <= 9n/10+4/5 <= n.

Since k>n/4 and r>k/5-3,

    rank >= 2^r >= 2^(n/20-3).                            (6)

An exact universal matrix-product power table on this invariant erodible
domain therefore encounters exponential bond dimension already after
O(log n) squarings. No canonical-period growth conjecture is used. This
does not exclude every tensor-network method: a different contraction,
observable, ordering, or nonlinear representation needs its own analysis.

## 5. Verification and research consequence

[erodible_power_rank.py](erodible_power_rank.py) constructs the witnesses,
replays powers with independent in-place gates, checks (1), and verifies
the identity submatrices. The
[saved audit](results/erodible-power-rank.json) covers all signatures
through r=8 with every cross splice, padding and maximum-exponent
controls, dyadic powers 16,32,64, and individual r=64 and r=128 witnesses.
The k=64 dyadic control has 2048 distinct residuals; its quadratic cross
enumeration is omitted and the common-prefix proof applies instead.

Constructor inverse gates, physical power work, and membership-certificate
replays are recorded. Binary cascades and word comparisons are additional
verifier work. Independent tests replay tuple-gate powers and complete G
erasure on the small families, check core preservation on all small
Catalan parents including shielded parents, and audit dyadic parameters.

```sh
python erodible_power_rank.py results/erodible-power-rank.json
python -m unittest test_erodible_power_rank test_erodible_power_obstruction test_binary_power_rank
```

The long-wait evaluator must avoid both explicit deterministic power
tables and exact small spatial linear power tables, or prove a further
restriction covering the actual auxiliary jobs. Equation (2) is a useful
construction rule; it does not itself calculate a long first-deletion
clock or endpoint. Canonical subexponential counting remains open.
