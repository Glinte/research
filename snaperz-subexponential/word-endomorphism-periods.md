# Finite word orbits of noninvertible substitutions

No faster Snaperz counter is constructed here. This closes the
noninvertible-substitution exception in the earlier
[free-word test](free-word-period-obstruction.md), for **actual group
elements** rather than conjugacy classes. It also strengthens the
canonical-only rank bound. The new ingredient is a fixed-subgroup
reduction; the subsequent cyclotomic arithmetic already appeared in the
[linear-orbit note](linear-orbit-obstruction.md#3-even-the-head-readout-has-a-cyclotomic-bound).

Let F_d be a free group on d generators. A substitution is an arbitrary
endomorphism alpha:F_d->F_d, specified by words for those generators.
Deletion of letters, failure of injectivity, cancellations, and compressed
representations of arbitrarily long words are allowed. The map is fixed
while its orbit is followed.

**Theorem 1.** If an actual word w has primitive period p under alpha,
there is a finite-order integral matrix of dimension at most d and
order exactly p. In particular,

    d >= mu(p),

where mu(1)=0, mu(2)=1, and otherwise

    mu(p) = sum_(q^e || p, q^e != 2) phi(q^e).

This is a necessary condition, not a free-group realization theorem.

**Theorem 2.** More generally, suppose endomorphisms alpha_i of F_d
each permute the same finite set S of actual words. Their induced
permutations generate a finite group Q. Then Q has a faithful integral
representation of dimension at most d.

Neither theorem assumes that ambient abelianization separates the words
of S, or that the given substitutions generate a finite group. In
Theorem 1 the substitution need not be an automorphism at all.

## 1. The fixed-subgroup argument for one period

We use the classical fixed-subgroup rank theorem: for any endomorphism
beta of a finite-rank free group F,

    rank Fix(beta) <= rank F.

Bestvina--Handel proved the automorphism case; Imrich--Turner extended
it to endomorphisms. The latter paper is
[Endomorphisms of free groups and their fixed points](https://doi.org/10.1017/S0305004100077781).
The endomorphism statement and attribution also appear explicitly on
page 2 of the authors' introduction to
[Dicks--Ventura](https://enric-ventura.staff.upc.edu/ventura/files/03.pdf).

Put H=Fix(alpha^p). The assumed word w belongs to H. Since alpha
commutes with alpha^p, it preserves H, and alpha^p is the identity on
H. Thus theta=alpha|H is an automorphism with theta^p=1. Its order is
exactly p: a smaller order would return w early. The rank theorem gives
rank H <= d.

A finite subgroup of Aut(F_s) injects into GL_s(Z) under abelianization,
because its kernel IA_s is torsion-free. For a primary research source
explicitly recording this fact, see page 2868 of
[Enomoto--Satoh](https://msp.org/agt/2011/11-5/agt-v11-n5-p12-p.pdf).
Applied to <theta>, this gives the required order-p matrix.

Here is also the usual torsion argument. In the Magnus embedding of
F_s into noncommutative integral power series, generators map to
1+X_i. An IA automorphism induces substitutions X_i -> X_i + terms
of degree at least two. If it is not the identity, take the least
degree k at which some substitution differs from X_i, and call the
degree-k terms H_i. Its m-th power has degree-k terms m H_i.
These cannot all vanish for a positive m over the integers. Injectivity
of the Magnus embedding therefore excludes nonidentity finite-order
IA automorphisms.

The proof is an existence argument. Constructing Fix(alpha^p) already
uses the unknown p, and no efficient fixed-subgroup constructor is
claimed or needed for this obstruction.

## 2. Several noninvertible substitutions

This extension uses two further standard free-group facts:

1. The stable image intersection_(t>=0) beta^t(F) of an endomorphism
   is a retract of F, and beta restricts to an automorphism of it.
   These results of Turner and Imrich--Turner are stated together on
   page 1 of [Mutanguha, Constructing stable images](https://mutanguha.com/pdfs/relimmalgo.pdf).
   We use the classical facts stated there, not the complexity or
   correctness of that preprint's proposed construction.
2. The subgroup fixed by any family of automorphisms of F has rank
   at most rank F, including an infinite family. This is explicitly
   stated on pages 1--2 of the Dicks--Ventura introduction linked above.

Choose a retract K of F_d of minimum rank among those containing S,
with retraction rho:F_d->K. Such a choice exists because F_d itself
is eligible and ranks are nonnegative integers. Write r=rank K.
For every i put beta_i=rho alpha_i|K. This still induces the same
permutation of S.

The stable image J_i of beta_i contains S, since beta_i permutes S.
It is a retract of K and hence of F_d. Minimality gives rank J_i=r.
A proper retract of a finite-rank free group has smaller rank: a
same-rank retraction, followed by a basis isomorphism back to its
domain, is a surjective endomorphism, hence injective by Hopficity.
An injective retraction is the identity. Therefore J_i=K and beta_i
is an automorphism of K.

Let G=<beta_i> <= Aut(K), and let N be the kernel of its action on S.
Set H=Fix(N). Then S is contained in H and rank H <= r by the
family fixed-subgroup theorem. Normality of N makes H invariant
under G. Its restriction action factors through G/N=Q and is faithful:
an element acting trivially on H fixes S and hence belongs to N.
Thus Q embeds into Aut(H), and its finite image injects into
GL_(rank H)(Z) as in Section 1. This proves Theorem 2.

No basis for the minimal retract, stable images, or fixed subgroup is
constructed. This is not a compilation procedure for given words.

## 3. The canonical-only consequence

Suppose phi injectively maps the canonical n-cell cycle into F_d and

    phi(A_n x) = alpha(phi(x)).

Then phi(R_n) has primitive period p_n. An arbitrary exact decoder
of these words is permitted. Theorem 1 gives d>=mu(p_n).

The same necessary bound holds if the latent word has a finite
transient or runs around a longer cycle. A fixed decoder that reports
the canonical state at every future time forces p_n to divide the
eventual latent period L. Theorem 1 supplies an order-L matrix;
raising it to L/p_n gives an order-p_n matrix in the same dimension.
Thus a finite latent orbit suffices; a state-to-word encoding is a
convenient stronger hypothesis, not a necessary one. A decoder with
its own external clock is a different model.

| Width | Previously verified p_n | Necessary actual-word rank |
| --- | --- | --- |
| 3 | 5 | 4 |
| 4 | 6 | 2 |
| 16 | 466 | 232 |
| 35 | 201661 | 201660 |
| 50 | 439822 | 219910 |
| 69 | 1125011 | 3538 |

For width 69, p=353*3187 and the two totient contributions are 352
and 3186. The previous mod-three actual-word bound was only 469.
For width 50, p=2*219911, so the factor two shares the odd
cyclotomic block at no extra dimension. These finite bounds exclude
natural small alphabets at those widths; they do not exclude every
O(n)-rank family with an unrestricted constant, or establish a growth
rate for p_n.

The formula for mu is the least dimension of a rational matrix of
order p. A finite-order rational matrix decomposes into cyclotomic
blocks whose orders have least common multiple p. Assign each full
prime power of p to a block that contains it. Except for the lone
factor two, its totient is at least two; products of two or more such
weights are at least their sums. This gives the lower bound. Separate
prime-power blocks attain it, attaching a lone factor two to an odd
block when possible. Attainment here is in GL_d(Z), not necessarily
in Aut(F_d) or in an encoded Snaperz system.

The existing cyclotomic envelope now applies to these nonlinear word
models as well:

    log p <= O(sqrt(d log(d+1))).

For completeness, sum_(q^e || p) q^e <= 2(d+1). Set D=d+1. For
an integer B>=2, the small prime powers have product dividing
L(B)=lcm(1,...,B), and there are at most floor(2D/(B+1)) larger
ones, each at most 2D. Hence

    p <= L(B) (2D)^floor(2D/(B+1))
      <= 2^(3B + ceil(log2(2D))*floor(2D/(B+1))).

The elementary L(B)<=8^B estimate and its proof are already recorded
in the linear-orbit note. Taking B of order sqrt(D log(D+1)) gives
the claimed asymptotic envelope. For d=0 the only possible period
is one; this case is handled separately.

Thus an exact canonical word embedding with

    d(n) log(d(n)+1) = o(n^2)

would imply p_n=exp(o(n)). Literal O(n p_n) sweep simulation, with
terminal-visit parity, would already solve the counting problem in
subexponential time. In particular d(n)=O(n) would suffice. For this
conditional implication one only needs to prove that the embeddings
exist with the rank bound; their efficient construction is unnecessary,
because the resulting algorithm directly simulates Snaperz. No such
embedding or rank bound has been proved. This is the same growth
mechanism as the earlier linear-head theorem, now with a broader
word-valued hypothesis.

## 4. A full-domain consequence, with a different scope

For a common nonconstant encoding of all C_n states intertwining both
A and the tail sweep P, the existing
[sweep/tail theorem](sweep-tail-group.md) implies injectivity whenever
its alternating-group certificate applies. An equivariant equality
relation is a block system; two-transitivity leaves only the constant
and injective cases. Consequently the induced finite word action Q
contains Alt(C_n).

By Theorem 2, Q embeds into GL_d(C). The finite complex Jordan bound
used in the [matrix-core note](algebraic-matrix-core-obstruction.md)
then gives, with D=max(d,72),

    C_n!/2 <= (D+1)!.

Indeed a normal abelian subgroup of Q has trivial image inside its
natural faithful action containing Alt(C_n). For C_n>=74 this forces
d>=C_n-1. This strengthens the former square-root-Catalan word bound
and permits noninvertible substitutions. No new Jordan or group
containment result is asserted. This is an **all-state, shared A/P**
statement; it is not used to obtain the canonical-only table above.

## 5. Scope and research decision

These results concern a fixed free-group endomorphism and actual finite
word orbits. Ordinary letter substitutions without inverses are included,
since they extend to endomorphisms of the free group. They do not cover a state-dependent substitution, a
program that selects different rules using arithmetic guards, or
words in arbitrary presented groups. Nor does Theorem 2 automatically
extend to conjugacy classes: fixing classes does not fix their chosen
representatives. The earlier conjugacy-class theorem retains its
separate hypotheses and weaker mod-three bound.

A finite tuple of words updated componentwise by the same substitution
can be encoded as w_1 t_1 ... w_k t_k using fresh fixed markers. Thus
Theorem 1 gives the safe bound d+k>=mu(p) for k registers. It does
not treat independently controlled register programs.

Nonperiodic latent words with a periodic decoder remain outside:
alpha(a)=ab, alpha(b)=b sends a to ab^t. Reading t modulo an arbitrarily
supplied q creates q-periodic decoded output without a finite latent
orbit. No Snaperz period is discovered by this example.

This bounded investigation produces no interaction rule for the
width-42 wait, no smaller return problem, and no improved counter.
Close fixed free-word substitutions, including the noninvertible
variant, as a default construction route. Further word-alphabet or
matrix-order optimization is not the next research task. A candidate
using guarded substitutions would need an actual long-return identity
and its construction cost, just like the unresolved interacting
return-map route.

## 6. Reproducible checks

The certificate implementation is [word_endomorphism_periods.py](word_endomorphism_periods.py).
It factors a **supplied** period under an explicit trial-division budget,
returns a minimizing list of cyclotomic orders and their degrees, and
keeps the uniform period envelope in binary symbolic form. It does not
construct a free-group model at that rank. The shared-action certificate
reuses the existing group-containment and Jordan threshold routines;
an inconclusive sufficient group test remains inconclusive.

Run the six focused tests and the finite audit with:

```sh
python -m unittest test_word_endomorphism_periods -v
python word_endomorphism_audit.py results/word-endomorphism-periods.json
```

The audit independently minimizes cyclotomic degree by dynamic
programming over divisors for periods 1--256, with totients counted
by gcd. It also checks 4,025 word/map pairs for signed-letter and
erasing substitutions, explicit noninjective models of periods 2--15,
and noninjective shared A/P basis models at widths 3--5. The latter
materialize their finite transition tables and charge their construction
and verification; they are scope controls, not compact models.

The large canonical periods are reused from the previous hashed audit.
All seven of that audit's dependency hashes are checked, and its literal
sweep and gate costs remain recorded. No large canonical orbit is
traversed again. The new saved audit hashes its own thirteen code/proof
dependencies. Finite checks support the implementation and examples;
they do not replace the cited fixed-subgroup and finite-group theorems.
