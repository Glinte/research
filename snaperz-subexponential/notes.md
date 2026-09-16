# Canonical Snaperz research ledger — consolidated after rounds 1–34

**Continuation:** [Round 35](round35.md) tests an exact marked-interval BDD
counter and formulates a sufficient three-cardinality-query interface. The
tested global power compiler does not scale; no subexponential algorithm was
found. Round 35 also narrows the phase-injectivity interpretation in §§48/55:
it constrains dynamical quotients, not every possible counting algorithm.
The rounds 1–34 ledger below is otherwise preserved as supplied.

**Further continuation:** [Round 36](round36.md) proves a polynomial checker
for arithmetic distance diagrams using a one-cut width lemma. Local
verification avoids global sweep powers, but the measured canonical diagrams
remain approximately orbit-sized. A fast small-certificate constructor is
still missing.

**Size audit:** [Round 37](round37.md) makes the asymptotic certificate-size
claim precise and checks a length-14 obstruction to a same-size modular phase
lift. That narrower lift claim is false; subexponential certificate existence
for every length remains unresolved.

**Constructive audit:** [Round 38](round38.md) proves that all rational/real
additive invariants on the minimal Catalan prefix-sum template are constant,
uniformly in length, and establishes the same obstruction on the minimal
root-color template. It gives polynomial exact weight synthesis for supplied
templates and an end-to-end finite-memory refinement constructor. Lengths 6
and 8 now have certificates constructed from the length alone, but the
sufficient templates represent all Catalan-state functions and are
exponential. The subexponential counting objective remains unresolved.

**Selective construction:** [Round 39](round39.md) implements local node
splits and coordinate windows, then tests a fixed shortlist of refinements.
It constructs verified certificates from the length alone through length 14.
The length-8 peak drops to 195 variables, while lengths 12 and 14 require
3,726 and 9,030 variables. This improves the symbolic constructor but does
not establish subexponential complexity or beat scalar orbit traversal on
the tested instances. Larger-case resource limits and failed searches are
recorded with the successes.

**Interval-pairing audit:** [Round 40](round40.md) validates the conditional
weighted AHT reduction, then proves that lexicographic / increasing-child
ECO order and their height-stratified variants need Theta(C_n) sweep
isometry pieces. Any full-domain two-involution factorization in these
orders consequently needs Omega(C_n) explicit pairings. This rejects the
proposed encodings, not AHT in all coordinates or subexponential counting
itself. The tests reproduce the obstruction; they are not a new counter.

**Abelian event-count audit:** [Round 41](round41.md) constructs legal
first-root-return gate words with n uses of each gate for every n>=3,
beginning with the correct first sweep, while proving p_n>n. Thus balance
and execution legality without the prescribed schedule do not identify
the canonical period. It also rejects the direct carry/drain processors,
unary nonnegative chip-output compilers, and fixed-multiplicity expansions
of raw gates under explicit hypotheses. No compact abelian construction
survived; arbitrary encodings and subexponential counting remain open.

**Ordered-word audit:** [Round 42](round42.md) proves polynomial guarded
compilation and exact root-marker counting for a supplied execution grammar.
The sharper result is an all-length separation theorem: distinct Catalan
states differ in their branch itineraries within 2n-3 sweeps. It forces
Omega(p_n/n^2) rules in any ordinary canonical-return word grammar, even
with arbitrary sharing or repeated laps. Subexponential word grammars
therefore exist only on families whose periods already permit
subexponential direct simulation. This does not lower-bound other counting
representations. The bounded constructor and saved examples are diagnostics.

**Polynomial-gain experiment:** [Round 43](round43.md) implements indexed
guard lookup and a streaming scalar baseline, then runs one fixed comparison
at the user's request. Indexing accelerates the grammar constructor by 2–3x
where both modes finish, but complete indexed counts remain 88–241x slower
than scalar simulation on completed cases. Different-state matches span
only 1–4 sweeps. This bounded attempt found no polynomial counting gain;
the general possibility remains open.

Status labels:

* **[T]** theorem-level mathematical argument
* **[Lean]** formally proved in Lean
* **[V]** computationally verified
* **[C]** conjecture / open theorem
* **[D]** dead, falsified, or structurally blocked route
* **[E]** engineering result

The central algorithmic problem remains

$$
\boxed{
\text{Given only }L,\text{ compute the exact physical pulse count }T_L
\text{ in }\exp(o(L))\text{ time}.
}
$$

Current status:

$$
\boxed{\text{No subexponential exact algorithm is known.}}
$$

My current estimate that one is reachable from the structures found so far remains approximately

$$
\boxed{
0.3\%-2\%,
\qquad
\text{central estimate }\sim1\%.
}
$$

The structural mathematics is now substantially more complete than the computational theory.

---

# 1. Core notation

## 1.1 Catalan states

For extender length \(L\), a blockless state is

$$
a=(a_0,\ldots,a_{L-1})
$$

with

$$
a_i\ge0,\qquad
\sum_i a_i=L,
\qquad
\sum_{i=0}^{k}a_i\ge k+1.
$$

The state space is

$$
\mathcal C_L,
$$

of Catalan size

$$
|\mathcal C_L|
=
\frac1{L+1}\binom{2L}{L}.
$$

The distinguished states are

$$
E_L=(1,\ldots,1)
$$

and

$$
R_L=(L,0,\ldots,0).
$$

---

## 1.2 The canonical sweep

One left-to-right sweep is \(A_L\), obtained from the local gate

$$
(0,b)\mapsto(0,b),
$$

$$
(1,b)\mapsto(1+b,0),
$$

$$
(a,b)\mapsto(a-1,b+1),
\qquad a\ge2.
$$

Write:

* \(p_L\): period of the canonical \(A_L\)-cycle containing \(E_L,R_L\);
* \(B_L\): first hitting time \(E_L\to R_L\);
* \(T_L\): physical pulse count of the period-12 Snaperz extender;
* \(\varepsilon_L\in\{0,1\}\): physical winner bit.

To avoid collision with \(B_L\), I will write

$$
\overleftarrow A_L
$$

for the later right-to-left sweep introduced in Round 29.

---

# 2. Physical termination is solved

## 2.1 Catalan permutation theorem — [T]

$$
\boxed{
A_L:\mathcal C_L\to\mathcal C_L
\text{ is a permutation}.
}
$$

Moreover,

$$
\boxed{
A_L^{L-1}(R_L)=E_L.
}
$$

Therefore

$$
\boxed{
p_L=B_L+L-1,
}
$$

and

$$
\boxed{
B_L=p_L-L+1.
}
$$

---

## 2.2 Physical reduction — [T/Lean]

The full period-12 physical extender always retracts.

This is formally proved in Lean.

The exact physical pulse relation is

$$
\boxed{
T_L=(1+\varepsilon_L)p_L-(L-1).
}
$$

Equivalently,

$$
\boxed{
T_L\in
\left\{
B_L,\;
2B_L+L-1
\right\}.
}
$$

Thus the entire physical problem reduces to:

1. determining the canonical period \(p_L\);
2. determining one bit \(\varepsilon_L\).

---

# 3. Winner-bit midpoint theorem — [T]

Let

$$
M_L=A_L^{p_L/2}R_L
$$

when \(p_L\) is even, and let \(h(x)\) denote final-descent height.

Then

$$
\boxed{
\varepsilon_L=
\begin{cases}
1,&p_L\text{ even and }h(M_L)=1,\\
0,&\text{otherwise}.
\end{cases}
}
$$

Hence

$$
\boxed{
T_L=
\begin{cases}
2p_L-L+1,
&
p_L\text{ even and }h(M_L)=1,\\
p_L-L+1,
&
\text{otherwise}.
\end{cases}
}
$$

Immediate consequence:

$$
\boxed{
p_L\text{ odd}\implies\varepsilon_L=0.
}
$$

This makes the physical bit canonical, but does not make it cheap: the midpoint remains difficult to locate without knowing the orbit.

---

# 4. Checkpoint dynamics

A checkpoint is a state whose first coordinate is \(1\):

$$
(1,b),
\qquad
b\in\mathcal C_m.
$$

Let \(H_m\) be the checkpoint first-return map.

Its exact return weight is

$$
\boxed{
\tau_H(b)=b_0+1.
}
$$

If

$$
b^{(j+1)}=H_m(b^{(j)}),
\qquad
b^{(0)}=E_m,
$$

then

$$
\boxed{
B_L
=
1+
\sum_{j=0}^{Q_L-1}
\left(b_0^{(j)}+1\right),
}
$$

where \(Q_L\) is the appropriate checkpoint hitting time.

Define

$$
J_m(u)=A_m(u+e_0).
$$

Then

$$
\boxed{
H_m(b)
=
J_m^{\,b_0}
\left(
0,
A_{m-1}(b_1,\ldots,b_{m-1})
\right).
}
$$

This is exact but algorithmically only a re-parenthesization unless an \(H\)-successor can be produced in sub-return-weight work.

---

# 5. Root-degree / leftmost-depth duality — [T]

Define

$$
z(b)=\min\{i:b_i=0\},
$$

with \(z(E_m)=m\).

Then

$$
\boxed{
z(H_m(b))=b_0.
}
$$

Equivalently,

$$
\boxed{
(H_m^{-1}(b))_0=z(b).
}
$$

In plane-tree language:

> root degree before \(H\) equals leftmost-leaf depth after \(H\).

There is an involution \(\Theta_m\) exchanging these two statistics.

If

$$
G_m=\Theta_mH_m,
$$

then

$$
\boxed{
(G_m(b))_0=b_0.
}
$$

The stronger tempting identity

$$
\Theta H\Theta=H^{-1}
$$

is false.

---

# 6. Exact plane-tree sweep — [T]

Append one terminal zero and interpret a Catalan state as the preorder outdegree sequence of a rooted ordered tree.

If

$$
T=(T_1,\ldots,T_d),
$$

the sweep has the exact recursive description

$$
\mathsf F(T)=
\begin{cases}
\bullet,&T=\bullet,\\[1mm]
(\bullet,\mathsf F(S_1),\ldots,\mathsf F(S_k)),
&T=(S),\quad S=(S_1,\ldots,S_k),\\[1mm]
\left(
\mathsf F(T_1\oplus T_2),
\mathsf F(T_3),\ldots,\mathsf F(T_d)
\right),
&d\ge2.
\end{cases}
$$

It has an equally explicit recursive inverse.

The important structural statement is

$$
\boxed{
\text{all interaction between subtrees is a reversible carry on one unary spine}.
}
$$

The endpoint rotor also gives

$$
\boxed{
\operatorname{ord}(T_i)
=
\operatorname{lcm}(1,\ldots,n-i).
}
$$

Tree structure is therefore very explicit locally, but ordinary finite residual grammars do not compress the canonical orbit.

---

# 7. Canonical tree grammars — [D/V]

Arbitrary one-hole tree residuals explode.

A more hopeful experiment restricted attention only to residual sections actually encountered on the canonical orbit.

Those also grow essentially proportionally to the orbit:

$$
S_n\approx\text{const}\cdot p_n^{1.0}.
$$

Even restricted internal-hole sections scale near orbit size.

Thus

$$
\boxed{
\text{ordinary canonical one-hole residual grammar: [D/V].}
}
$$

Pure unary interfaces remain tiny, but branching events contain the hard information.

A genuinely different multi-sorted or arithmetic representation is not ruled out.

---

# 8. Complete rightmost-peak / ECO lift — [T]

Let

$$
\lambda_n(t,r)
$$

insert the rightmost Dyck peak into \(t\), leaving \(r\) old down-steps after it.

Let

$$
h(t)=\text{final-descent height},
$$

and \(\pi_n\) delete that peak.

The last-peak theorem is now complete, including the exceptional top fibre.

Let

$$
\widehat P_n(t)
$$

be the state obtained after all gates strictly before the final positive coordinate.

Then

$$
h(A_nt)-h(t)\in\{-1,0,+1\}.
$$

On the exceptional top fibre of a down edge,

$$
\boxed{
\pi_n
\left(
A_{n+1}\lambda_n(t,h(t))
\right)
=
\widehat P_n(t).
}
$$

This exceptional edge is the precise correction to the earlier incomplete projection law.

---

# 9. Exact ECO fibre splicing — [T]

Over one base \(A_n\)-cycle:

* ordinary fibre strands continue over the next base state;
* on a down edge, one top strand is ejected;
* that strand lands in the hole created by a corresponding up edge.

Hence \(A_{n+1}\) is exactly obtained by splicing fibre strands over the \(A_n\)-cycles.

This leads to the codimension-two return map \(\Xi_m\).

---

# 10. The \(\Xi_m\) recurrence — [T]

Define

$$
\eta_m(v)
=
\lambda_{m+1}
\left(
\lambda_m(v,h(v)),
h(v)
\right).
$$

The first return to this section gives

$$
\Xi_m:\mathcal C_m\to\mathcal C_m
$$

with return weights \(w_m(v)\).

Then

$$
\boxed{
\Xi_m\text{ is a permutation}.
}
$$

On the canonical \(\Xi_m\)-cycle,

$$
\boxed{
p_{m+2}
=
\sum w_m.
}
$$

This is an exact dimension-two recurrence for periods.

It is not computationally faster because evaluating the relevant \(\Xi\)-cycle still costs essentially the target orbit.

---

# 11. Two-slot monodromy — [T]

Root a base cycle at minimum final-descent height.

All fibre deficits

$$
d\ge2
$$

return to themselves after one complete base lap.

Only

$$
d\in\{0,1\}
$$

can move.

Therefore the fibre monodromy lies in the seven-element symmetric inverse monoid on two points.

Every new section hole returns in

$$
\boxed{
0<w<3p.
}
$$

This is a general theorem about the Catalan ECO lift.

---

# 12. Global reversor — [T]

There is an explicit recursively computable involution

$$
\boxed{
\mathscr E_n:\mathcal C_n\to\mathcal C_n
}
$$

such that

$$
\boxed{
\mathscr E_n^2=1,
}
$$

$$
\boxed{
\mathscr E_nA_n
=
A_n^{-1}\mathscr E_n,
}
$$

and

$$
\boxed{
h(\mathscr E_nx)=h(x).
}
$$

So \(A_n\) is globally reversible as a dynamical system.

This was one of the major structural breakthroughs of the project.

---

# 13. Consequences of the reversor

Because \(R_n\) is the unique height-\(n\) state,

$$
\mathscr E_n(R_n)=R_n.
$$

Hence

$$
\boxed{
\mathscr E_n(A_n^sR_n)
=
A_n^{-s}R_n.
}
$$

Since height is preserved,

$$
\boxed{
h(A_n^sR_n)
=
h(A_n^{-s}R_n).
}
$$

The formerly empirical global height-reflection law is therefore proved.

For the \(E_L\)-rooted height increments,

$$
\delta_t
=
h(A_L^{t+1}E_L)-h(A_L^tE_L),
$$

one obtains the exact antisymmetry

$$
\boxed{
\delta_t
=
-\delta_{p_L-2L+1-t}.
}
$$

---

# 14. Canonical \(\Xi\)-weight palindrome — [T]

The reversor sends exceptional ECO events to their reflected partners.

If

$$
0=e_0<e_1<\cdots<e_q=p_L
$$

are canonical exceptional-event phases, then

$$
e_{q-i}=p_L-e_i.
$$

Therefore the gaps

$$
w_i=e_{i+1}-e_i
$$

satisfy

$$
\boxed{
w_i=w_{q-1-i}.
}
$$

Thus

$$
\boxed{
\text{the canonical }\Xi_m\text{-weight word is palindromic for every }m.
}
$$

---

# 15. \(\Xi_m\) itself is reversible — [T]

Define

$$
\mathscr X_m
=
\eta_m^{-1}
A_{m+2}^{2}
\mathscr E_{m+2}
\eta_m.
$$

Then

$$
\boxed{
\mathscr X_m^2=1,
}
$$

and

$$
\boxed{
\mathscr X_m\Xi_m
=
\Xi_m^{-1}\mathscr X_m.
}
$$

Generic \(\Xi\)-cycles therefore occur either in reversed pairs or as self-reversing cycles.

The canonical cycle is self-reversing.

---

# 16. Dihedral cycle structure — [T]

Since

$$
\mathscr E_nA_n\mathscr E_n=A_n^{-1},
$$

every \(A_n\)-cycle is either:

* mapped onto a distinct equal-length reversed cycle; or
* self-reversing.

Thus the entire Catalan permutation carries a natural dihedral structure.

This explains many palindromes that previously appeared unrelated.

---

# 17. Universal terminal words

Define

$$
U_0=(),
\qquad
U_{m+1}=A_{m+1}^{-1}(U_m,1).
$$

Then for

$$
0\le s\le L-1,
$$

$$
\boxed{
A_L^{-s}R_L
=
U_s\Vert(L-s,0^{L-s-1}).
}
$$

Forward time has the simpler formula

$$
\boxed{
A_L^sR_L
=
(L-s,1^s,0^{L-s-1}).
}
$$

Consequently

$$
\boxed{
h(A_L^{\pm s}R_L)=L-s.
}
$$

These universal terminal cones were the first visible part of the later global reversibility theory.

---

# 18. Dimension-transposed dynamics

Reverse \(U_m\):

$$
W_m=\operatorname{rev}(U_m).
$$

There is an exact width-\(m\) scalar transducer \(\mathcal V_m\) with local rule

$$
(a,c)\mapsto
\begin{cases}
(c,0),&a=0,\\
(a-1,1),&a>0,\ c=0,\\
(c-1,a+1),&a>0,\ c>0.
\end{cases}
$$

Then

$$
\boxed{
W_{m+1}
=
\mathcal V^+(W_m).
}
$$

More generally,

$$
\boxed{
\operatorname{pref}_m W_{m+n}
=
\mathcal V_m^n(W_m).
}
$$

Equivalently,

$$
\boxed{
\operatorname{suf}_m U_{m+n}
=
\operatorname{rev}
\left(
\mathcal V_m^n(W_m)
\right).
}
$$

This is a genuine exact arbitrary-exponent skip for **dimension growth**, though not for the canonical time orbit.

---

# 19. Transposed periods are powers of two — [T]

The finite-width transposed dynamics has a skew-product form

$$
\boxed{
V_{m+1}(x,a)
=
(V_mx,\psi_{c(x)}(a)).
}
$$

One base period induces a fibre map whose eventual image contains at most two states.

Therefore a period-\(p\) base cycle can lift only to period

$$
p
$$

or

$$
2p.
$$

Hence

$$
\boxed{
\text{every periodic orbit of every finite-width transposed map has power-of-two period}.
}
$$

In particular,

$$
\boxed{
\rho_{m+1}^{\mathrm{tr}}
\in
\{\rho_m^{\mathrm{tr}},2\rho_m^{\mathrm{tr}}\}.
}
$$

Observed canonical doublings are

$$
1\to2\to4\to8\to16\to32\to64
$$

at widths

$$
1,\ 2,\ 6,\ 16,\ 452,\ 246200.
$$

---

# 20. Opposite sweep and recombination — [T]

Define

$$
\overleftarrow A_n
$$

by applying the same local gates as \(A_n\), but right-to-left.

There is an explicit recombination bijection

$$
\mathcal R_n:\mathcal C_n\to\mathcal C_n
$$

constructed from diagonal subtree-endpoint data such that

$$
\boxed{
\mathcal R_nA_n
=
\overleftarrow A_n\mathcal R_n.
}
$$

Thus left-to-right and right-to-left sweeps are conjugate.

The proof rests on a shrinking-forest lemma: under repeated inverse sweeps, a closed subtree interval peels from the left but cannot leak through its right boundary.

So changing sweep order is an exact change of coordinates, not a genuinely different dynamics.

---

# 21. Contact-preserving conjugator \(\Phi_n\) — [T]

The Round-29 conjugator was not coherent under dimension growth.

Round 30 found the correct phase-centered map

$$
\boxed{
\Phi_n:\mathcal C_n\to\mathcal C_n
}
$$

satisfying

$$
\boxed{
\Phi_nA_n^{-1}
=
\overleftarrow A_n\Phi_n.
}
$$

More strongly, \(\Phi_n\) preserves every Catalan contact.

---

## 21.1 Prime decomposition

A Catalan contact at position \(k\) gives a factorization

$$
x=p\Vert q
$$

with

$$
p\in\mathcal C_k,
\qquad
q\in\mathcal C_{n-k}.
$$

Every nonempty state decomposes uniquely into prime Catalan factors.

Define

$$
\operatorname{Prim}(b)
=
(b_0+1,b_1,\ldots,b_{m-1},0).
$$

Then \(\Phi\) is characterized recursively by

$$
\boxed{
\Phi(p\Vert q)
=
\Phi(p)\Vert\Phi(q),
}
$$

and

$$
\boxed{
\Phi_{m+1}(\operatorname{Prim}(b))
=
\operatorname{Prim}
\left(
\overleftarrow A_m\Phi_m(b)
\right).
}
$$

Hence

$$
\boxed{
\operatorname{Cont}(\Phi_nx)
=
\operatorname{Cont}(x).
}
$$

---

# 22. Exact dimension-growth coherence — [T]

Because the terminal \((1)\) is itself a prime factor,

$$
\boxed{
\Phi_{n+1}(x\Vert1)
=
\Phi_n(x)\Vert1.
}
$$

Combining this with the conjugacy gives exact compatibility with width extension.

If \(F_n\) denotes the forward/bulk universal word, then

$$
\boxed{
\Phi_n(U_n)=F_n.
}
$$

Thus the inverse-transposed and forward-transposed universal words are related exactly state by state.

---

# 23. Rotated period duality — [T]

A cyclic average-one carrier word can be rooted at a maximum of its mass potential, giving an ordinary Catalan state.

Under quarter-turn of the reversible gate cylinder, inverse and forward carrier excursions are related by

$$
\Phi^{-1}.
$$

Since \(\Phi\) preserves every Catalan contact, both orientations have:

* the same maximum phases;
* the same prime-factor gaps;
* the same criticality.

Therefore

$$
\boxed{
\rho_m^{\mathcal V}
=
\rho_m^{\mathcal T}
\qquad\forall m.
}
$$

The forward transposed period is exactly the semi-infinite bulk spatial period.

Hence the former conjecture

$$
\rho_m^{\mathrm{tr}}
=
\text{bulk spatial period after }m\text{ sweeps}
$$

is now:

$$
\boxed{\text{[T]}}
$$

for every width.

The preperiods need not agree.

---

# 24. Critical carrier language — [T]

For an inverse carrier, split the cyclic word into blocks

$$
(r_i,0^{z_i})
$$

and put

$$
q_i=r_i-z_i.
$$

The fibre sign obeys the exact three-operation automaton

$$
\boxed{
\sigma_{i+1}
=
\begin{cases}
0,&q_i\le0,\\
1-\sigma_i,&q_i=1,\\
1,&q_i\ge2.
\end{cases}
}
$$

Thus each block is:

* reset-to-zero;
* toggle;
* reset-to-one.

A period doubling occurs exactly when every block is a toggle and the number of blocks is odd.

This gives the critical inverse carriers as odd concatenations of

$$
(r,0^{r-1}).
$$

The corresponding forward critical prime is

$$
(2,1^{r-2},0).
$$

The contact conjugator maps one to the other exactly.

---

# 25. Carrier-cylinder theorem — [T]

For a periodic forward carrier, a phase is a **seam** when the vertical fibre equals the carrier at that phase.

Except for the unique branch

$$
(1^p,\;a\equiv2),
$$

every periodic branch has a seam at a global maximum of the cyclic mass potential.

Rooting the cylinder at such a seam gives

$$
\boxed{
A_p(\operatorname{rot}_q c)
=
\operatorname{rot}_q d.
}
$$

So:

$$
\boxed{
\text{the fixed-period carrier background is an unrooted ordinary Catalan }A_p\text{-orbit}.
}
$$

The inverse orientation gives the corresponding \(\overleftarrow A_p^{-1}\) statement.

This is a major conceptual simplification of the bulk dynamics.

---

# 26. Prime seam automaton — [T]

Factor a Catalan carrier at its contacts:

$$
x=P_1\Vert\cdots\Vert P_k.
$$

Define the comb prime

$$
K_1=(1),
\qquad
K_r=(2,1^{r-2},0).
$$

The seam bit \(s\in\{0,1\}\) evolves across prime factors as

$$
\boxed{
K_r:s\mapsto1-s,
}
$$

while every noncomb prime acts as

$$
\boxed{
P\ne K_r:s\mapsto1.
}
$$

Thus:

* comb prime = toggle;
* noncomb prime = reset-to-seam.

For every noncritical carrier, seam labelling is unique.

If the root is not a seam, the **next Catalan contact is always a seam**.

---

# 27. Scalar-free carrier renewal map — [T]

Suppose a period-\(p\) carrier \(x\) is rooted at a valid seam.

Compute

$$
D=A_p(x)
$$

and factor

$$
D=P_1\Vert\cdots\Vert P_k.
$$

Let \(t(D)\) be the number of trailing comb factors.

Then

$$
\boxed{
\widehat A_p(x)=
\begin{cases}
D,&t(D)\text{ even},\\
\operatorname{rot}_{|P_1|}(D),&t(D)\text{ odd}.
\end{cases}
}
$$

So one width step in the periodic background is:

$$
\boxed{
\text{one }A_p\text{-sweep}
+
\text{at most one rotation by the first prime-factor length}.
}
$$

No scalar fibre solver is needed.

The period-64 background has been verified to remain period \(64\) through width

$$
\boxed{100,246,200}.
$$

This is a statement about the bulk background, not the transient front.

---

# 28. Permanent-front / shielding problem

The only remaining missing piece of the all-width shielding theorem is the transposed preperiod.

Let

$$
\mu_m
$$

be the preperiod and

$$
\rho_m
$$

the period of the canonical transposed width-\(m\) orbit.

The old shielding conjecture is equivalent to

$$
\boxed{
\mu_m>0
\qquad(m\ge436).
}
$$

This remains open.

It is verified through

$$
\boxed{m=2,000,000}.
$$

---

# 29. Exact transient queue recurrence — [T]

Let \(\lambda_m\ge0\) be the extra fibre synchronization time after the projected child reaches the parent periodic cycle.

Then

$$
\boxed{
\mu_{m+1}
=
\max(\mu_m-1,0)+\lambda_m.
}
$$

Whenever \(\mu_m>0\),

$$
\boxed{
\mu_{m+1}
=
\mu_m-1+\lambda_m.
}
$$

Defining

$$
e_m=m+\mu_m,
$$

gives

$$
\boxed{
e_{m+1}=e_m+\lambda_m.
}
$$

The absolute front never retreats.

Interpretation:

* each new width supplies one unit of service;
* \(\lambda_m\) units of new workload arrive.

The local block automaton gives

$$
\boxed{
0\le\lambda_m\le\rho_m.
}
$$

---

# 30. Queue discrepancy formulation — [T]

For a starting width \(M\),

$$
S_M(n)
=
\sum_{m=M}^{n-1}(\lambda_m-1).
$$

Then while the queue is positive,

$$
\boxed{
\mu_n
=
\mu_M+S_M(n).
}
$$

Therefore the permanent-front theorem is equivalent to a one-sided discrepancy bound preventing this cumulative sum from dropping below \(-\mu_M\).

At the period-64 onset,

$$
\mu_{246200}=4099.
$$

Through width \(2,000,000\),

$$
\boxed{
-11
\le
S_{246200}(n)
\le
277.
}
$$

The maximum observed local drawdown is only \(19\).

This is extremely strong evidence, but not an all-width proof.

---

# 31. Transient Catalan cap — [T]

Round 34 found a substantially better state variable.

Write the width-\(m\) carrier lasso as

$$
c_0,\ldots,c_{\mu_m-1}
\;|\;
\bar c_0,\ldots,\bar c_{\rho_m-1}.
$$

Define the transient excess

$$
h_m
=
\sum_{t=0}^{\mu_m-1}(c_t-1).
$$

Then define the completed transient cap

$$
\boxed{
K_m
=
(c_0,\ldots,c_{\mu_m-1},0^{h_m}).
}
$$

The main theorem is

$$
\boxed{
K_m\in\mathcal C_{n_m},
\qquad
n_m=\mu_m+h_m.
}
$$

Most importantly,

$$
\boxed{
K_m=()
\iff
\mu_m=0.
}
$$

Thus the permanent-front problem becomes:

$$
\boxed{
K_m\neq()
\qquad(m\ge436).
}
$$

The transient is itself an ordinary Catalan object.

---

# 32. Cap completion is controlled by the periodic cycle — [T]

Let

$$
P_0=0,
\qquad
P_j
=
\sum_{i=0}^{j-1}(\bar c_i-1).
$$

Then

$$
\boxed{
h_m
=
-\min_jP_j.
}
$$

Furthermore,

$$
\boxed{
0\le h_m<\rho_m.
}
$$

Therefore

$$
\boxed{
\mu_m=n_m-h_m,
}
$$

and once the bulk period is \(64\),

$$
\boxed{
n_m-63
\le
\mu_m
\le
n_m.
}
$$

So cap size is almost exactly the transposed preperiod.

---

# 33. Exact cap transition — [T]

Assume \(\mu_m>0\).

During width extension, let

* \(v_m\): emitted word during the first \(\mu_m-1\) transient steps;
* \(a_m\): fibre arriving at the periodic cycle;
* \(\lambda_m\): synchronization delay;
* \(w_m\): emitted synchronization word.

Put

$$
r_m=h_m-a_m+1.
$$

Then

$$
\boxed{
\overleftarrow A_{n_m}^{-1}K_m
=
v_m\,1^{a_m}0^{r_m},
}
$$

whereas the actual next cap is

$$
\boxed{
K_{m+1}
=
v_mw_m0^{h_{m+1}}.
}
$$

Thus the first

$$
\boxed{\mu_m-1}
$$

coordinates evolve by a completely ordinary opposite inverse sweep.

All dimension-changing behavior is confined to the terminal synchronization fibre.

---

# 34. Bounded ECO splice theorem — [T]

Let

$$
C_m=v_m0^{r_m}
$$

be the minimal Catalan completion of the common prefix.

Then

$$
\boxed{
\pi^{a_m}
\left(
\overleftarrow A^{-1}K_m
\right)
=
C_m
}
$$

and

$$
\boxed{
\pi^{\sum w_m}(K_{m+1})
=
C_m.
}
$$

So every width extension is

$$
\boxed{
\overleftarrow A^{-1}K_m
\longrightarrow
C_m
\longrightarrow
K_{m+1},
}
$$

where both arrows are confined to one rightmost-peak ECO fibre.

Moreover,

$$
a_m\le\rho_m,
$$

$$
\sum w_m\le2\rho_m,
$$

so

$$
\boxed{
\text{total terminal ECO surgery depth}\le3\rho_m.
}
$$

In the period-64 regime:

$$
\boxed{
\text{one full }\overleftarrow A^{-1}\text{-sweep}
+
\text{at most }192\text{ terminal ECO edits}.
}
$$

Empirically the actual maximum seen is around twenty.

This is currently the strongest structural formulation of the permanent-front problem.

---

# 35. Equal-size cap cancellation — [V/C]

Whenever

$$
n_{m+1}=n_m,
$$

every tested canonical transition satisfies

$$
\boxed{
w_m
=
1^{a_m}0^{\lambda_m-a_m},
}
$$

and hence

$$
\boxed{
K_{m+1}
=
\overleftarrow A^{-1}_{n_m}K_m.
}
$$

This has hundreds of thousands of zero-failure tests but is not yet theorem-level.

If proved, it would say:

> cap evolution is exactly the ordinary Catalan permutation whenever the cap size does not change; only size-changing steps require terminal surgery.

---

# 36. Persistent-contact certificates — [V]

A Catalan contact in \(K_m\) beyond the periodic completion depth immediately certifies that \(K_m\neq()\).

Since \(h_m<64\) in the eventual period-64 regime, any persistent contact at position at least \(64\) proves

$$
\mu_m>0.
$$

Across every cap from width

$$
250,000
$$

through

$$
2,000,000,
$$

there are

$$
\boxed{67}
$$

positive contacts common to every width.

The smallest is

$$
\boxed{128},
$$

and the largest is

$$
\boxed{4072}.
$$

Thus the measured permanent front possesses very strong local contact certificates.

The cleanest next theorem target is:

$$
\boxed{
\text{prove one such contact survives every bounded terminal ECO splice}.
}
$$

That would prove permanent-front positivity without needing a global queue-discrepancy theorem.

---

# 37. Firewall evidence — [V/C]

One especially rigid persistent region lies between contacts

$$
4026
\quad\text{and}\quad
4072.
$$

The intervening 46-cell factor has opposite-sweep period

$$
\boxed{304,508}
$$

and its terminal coordinate is never \(1\).

Under \(\Phi^{-1}\), this becomes an aligned even/Fuss–Catalan cycle.

Its one-level ECO data satisfy

$$
4\le r\le20,
$$

$$
5\le H\le20,
$$

and

$$
\boxed{
H-r\in\{0,1\}.
}
$$

The two active deficits occur equally often.

This suggests a possible abstract **firewall theorem**:

> certain top-two-fibre ECO cycles prevent bounded terminal surgery from propagating across a Catalan contact.

This is not yet proved.

---

# 38. The 16-cell renormalization

The exact one-off map remains

$$
\boxed{
\mathscr R_r
=
H_r\circ S_{30,r}\circ A_r^{435}.
}
$$

If

$$
A_r^{435}(y)=(c,v),
$$

then

$$
\boxed{
\mathscr R_r(y)
=
J_r^c
\left(
0,A_{r-1}^{31}v
\right).
}
$$

And

$$
\boxed{
A_{16+r}^{466+c}
(E_{16}\Vert y)
=
E_{16}\Vert\mathscr R_r(y).
}
$$

If the \(\mathscr R_r\)-orbit has period \(M_r\),

$$
\boxed{
p_{16+r}
=
466M_r+\sum_j z(y_j).
}
$$

This is exact but not asymptotically useful.

Recursive 16-cell peeling fails because the renormalized orbit immediately leaves the shielded family.

Thus

$$
\boxed{
\text{one-off 16-cell reduction: real;}
\qquad
\text{recursive hierarchy: [D].}
}
$$

---

# 39. Even lengths

For physical length \(2n\), the canonical orbit lies in an exact alternating good-pair subsystem.

Aligned states correspond to 2-Dyck / Fuss–Catalan states of size

$$
\boxed{
\frac1{2n+1}\binom{3n}{n}.
}
$$

The two-sweep map is

$$
\boxed{
K_n=A_{2n}^2.
}
$$

There are no flat height steps:

$$
\boxed{
h(Ax)-h(x)\in\{-1,+1\}.
}
$$

The half-sweep has an exact one-bit-carry ternary-tree transducer with an explicit inverse.

---

# 40. Even three-slot monodromy

The even ECO lift has three active slots

$$
\{0,1,2\}.
$$

Every deficit

$$
d\ge3
$$

is fixed after a lap.

Hence the monodromy lies in the 34-element symmetric inverse monoid \(I_3\).

Every new hole returns in

$$
\boxed{
0<\omega<4p.
}
$$

There is also an exact two-colour return section

$$
\Sigma_n
\cong
\mathcal D_{n-1}^{(2)}
\times\{1,2\}
$$

with return permutation \(\Omega_n\).

As with \(\Xi\), the structure is exact but does not yield a faster canonical-period computation.

---

# 41. Root-renewal distribution — [T]

For the ternary section

$$
\sigma(C)=(\bullet,\bullet,C),
$$

the return time is

$$
\boxed{
w(C)
=
2+\ell(\mathsf P(C)),
}
$$

where \(\ell\) is leftmost-spine length.

The exact distribution is

$$
\boxed{
\#\{C:|C|=n,\ w(C)=\ell+2\}
=
\frac{2\ell}{3n-\ell}
\binom{3n-\ell}{n-\ell}.
}
$$

This remains one of the cleanest closed enumerative results in the project.

---

# 42. Odd/even structural difference

Even lengths possess the exact Fuss–Catalan subsystem.

Odd lengths do not.

Trying to represent an odd state as “even system plus one defect” fails extensively.

If \(\delta(x)\) is the minimum number of bad pairs after choosing an unmatched position, then for every tested odd

$$
17\le L\le45,
$$

$$
\boxed{
\max\delta(x)
=
\frac{L-15}{2}.
}
$$

Thus odd dynamics develops an extensive defect gas rather than a localized defect.

This is likely related to the strong odd/even growth difference.

---

# 43. Pulse-count data and growth

The exact dataset currently contains:

* every \(T_L\) through \(L=96\);
* even \(T_L\) through \(L=136\).

The sequence remains extremely nonmonotone, even within one parity.

Finite-range exponential fits still give roughly

$$
T_L^{\rm even}\sim1.228^L,
$$

and

$$
T_L^{\rm odd}\sim1.38^L.
$$

The separate-slope model fits the measured range much better than a common slope.

But:

$$
\boxed{
\text{different finite-range slopes: [V],}
}
$$

whereas

$$
\boxed{
\text{different asymptotic exponential bases: [C].}
}
$$

No asymptotic growth constant is known.

---

# 44. The \(L=69\) anomaly

The exceptional value remains

$$
\boxed{
B_{69}=1,124,943,
\qquad
p_{69}=1,125,011.
}
$$

Against the local same-parity trend, \(L=69\) is roughly

$$
\boxed{12,700\times}
$$

smaller than expected.

No comparable anomaly appears in the expanded dataset.

---

# 45. Current \(L=69\) mechanism — [V/T mix]

The best explanation is:

1. an unusually rigid large prefix;
2. a long-lived clean \(56|13\) cut;
3. the 13-cell tail almost always follows the canonical \(A_{13}\)-cycle;
4. ordinary tail evolution disappears in a rotating frame;
5. only 83 dirty excursions alter the phase defect;
6. these excursions belong to four event-word types;
7. several are literal synchronization/reset words;
8. only phase \(23\) closes.

The jump word is

$$
\boxed{
30,
(14,39)^{20},
123,
(39,14)^{20},
30.
}
$$

Its palindrome is computationally observed and now conceptually compatible with the global reversor.

---

# 46. The \(L=69\) reflected-tail law

Round 28 localized the failure of naïve clean-cut factorization.

For essentially all reflected clean states, the tail transforms independently.

Exactly 232 exceptional states require a short correction packet.

All 232 are detected by a 14-cell collar immediately to the left of the tail.

If its excess is

$$
r=\sum M_i-14,
$$

then

$$
\boxed{
\text{correction occurs}
\iff
r>0,
}
$$

and \(r\) is exactly the number of tail injections.

The observed correction words form seven nontrivial packet types.

Their cancellation follows from theorem-level \(J\)-identities.

Most exceptional collars arise from one noncanonical \(A_{14}\)-cycle seed.

So the remaining missing theorem is mainly a statement about the special canonical \(56\)-prefix language, not about arbitrary cuts.

---

# 47. Phase \(23\) selection — [V/C]

At the important clean state, replacing the \(A_{13}\) tail by all 129 possible canonical phases gives an initial survivor set

$$
\{19,21,23,25\}.
$$

At the exact reflected midpoint:

* 16 phases give a clean \(56|13\) cut;
* only 3 have a canonical \(A_{13}\) tail;
* only 2 have the correct prefix zero-depth;
* exactly one is the true reflected canonical state.

That phase is

$$
\boxed{23}.
$$

It maps to phase

$$
46
$$

and obeys the proved reflection constraint

$$
23+46
=
26+43
=
69
\pmod{129}.
$$

Thus:

$$
\boxed{
23
\text{ is the unique midpoint-consistent phase among all }129.
}
$$

This remains **[V/C]**, because the 834-return midpoint map has not yet been derived algebraically from the factorized conjugacy coordinates.

---

# 48. Unique-marker no-merging theorem — [T]

Suppose a deterministic dynamical system has a cycle and some observable assumes a distinguished value at exactly one point of that cycle.

Any deterministic quotient that recovers that observable must distinguish every point of the cycle.

For Snaperz,

$$
a_0=L
$$

occurs only at

$$
R_L.
$$

Hence

$$
\boxed{
\text{any exact deterministic quotient capable of recognizing retraction
must distinguish all }p_L\text{ canonical phases}.
}
$$

This does not prohibit a compact **injective arithmetic representation**.

It does rule out a huge family of small-state Markov compressions.

---

# 49. Major dead routes

These should not be reopened without genuinely new structure.

## 49.1 Small-state quotient routes — [D]

* parity quotient;
* decorated parity;
* defect masks;
* small cycle-ID + phase;
* finite block alphabets;
* look-and-say atoms;
* affine phase maps;
* 2-automatic labels;
* root-only interfaces.

The unique-marker theorem explains the general obstruction.

---

## 49.2 Return-map / hierarchy routes — [D]

* checkpoint map alone;
* nested checkpoint maps;
* recursive \(\Xi\) or \(\Omega\) evaluation;
* recursive 16-cell peeling;
* 32-cell shielding continuation;
* simple odometer hierarchy.

The recurring problem is:

$$
\boxed{
\text{return maps reduce iteration count only by increasing successor cost proportionally}.
}
$$

---

## 49.3 Algebraic fast-forward routes — [D]

* low-dimensional \(\mathbf F_2\) linearization;
* affine-region powers;
* tropical/min-plus powers;
* ordinary finite-transducer powers;
* rotating-frame sparse perturbations;
* lcm/factorization formulas;
* cyclotomic/SNF numerology.

None produced a representation of \(A^t\) whose size stays subexponential in \(L\).

---

## 49.4 Tree-compression routes — [D]

* independent root subtrees;
* subtree-size multisets;
* arbitrary finite one-hole wreath recursion;
* canonical one-hole residual grammars.

Branching carries retain essentially the full orbit information.

---

## 49.5 Integrability analogies — [D]

* box-ball solitons;
* Yang–Baxter decompositions;
* simple promotion/rowmotion;
* ordinary front propagation;
* direct bulk-period ↔ extender-length numerology.

No usable integrable structure emerged.

---

## 49.6 Newly dead permanent-front shortcuts

The recent transposed work also killed:

* one permanently fixed period-64 seam;
* monotonicity of the seam coordinate;
* monotonicity of cap size;
* the claim that consecutive caps always lie on one ECO ancestor chain;
* using \(h_m\) alone to detect the front;
* a universal exact good-pair sector for transformed caps;
* a tiny fixed alphabet of literal suffix certificates.

The actual permanent-front structure is subtler: ordinary Catalan dynamics in the interior plus bounded terminal surgery.

---

# 50. Engineering status — [E]

The practical simulator remains much faster than the mathematically recursive algorithms.

## 50.1 Three-state cumulative FSM

Prefix-sum coordinates reduce one physical sweep to a three-state carry automaton.

This gives a useful constant-factor implementation improvement.

## 50.2 AVX wavefront

The blockless simulation parallelizes across pulses.

AVX512 keeps lengths through

$$
L\le127
$$

inside vector windows.

The practical performance cliff is vector-lane capacity, not asymptotic cell complexity.

None of these engineering improvements change the exponential orbit length.

---

# 51. Methodological rules

Several lessons have become reliable enough to treat as project rules.

## Weighted-return rule

A macro is useful only if its successor can be produced in

$$
o(\text{return weight})
$$

work.

## Repeated-squaring rule

A useful representation of

$$
A^{2^k}
$$

must remain something like \(\exp(o(L))\), ideally polylogarithmic in the exponent.

Polynomial growth in time is not enough.

## Hierarchy rule

A recursive hierarchy is useful only if interaction complexity decreases with scale.

## Canonical-vs-generic rule

The canonical orbit can possess much stronger symmetry than generic cycles. Measure it directly.

## Coordinate-change rule

A beautiful conjugacy is not itself a speedup.

The project now has several exact conjugacies and reversors, but none shorten the hard canonical orbit.

---

# 52. What is now genuinely solved

## Physical system

* period-12 termination — **[Lean]**
* exact physical-to-Catalan reduction
* exact relation between \(T_L,p_L,B_L,\varepsilon_L\)
* midpoint characterization of the winner bit

## Canonical Catalan dynamics

* \(A_n\) is a permutation
* explicit inverse
* exact plane-tree recursion
* checkpoint map
* root-degree / leftmost-depth duality
* global reversor \(\mathscr E_n\)
* global height reflection
* dihedral cycle structure

## ECO / recursive lift

* complete rightmost-peak lift
* exceptional top-fibre edge
* two-slot monodromy
* \(\Xi_m\) permutation
* exact \(p_{m+2}\) weighted recurrence
* canonical \(\Xi\)-weight palindrome
* \(\Xi_m\)-reversibility

## Opposite-sweep / transposed theory

* left/right sweep conjugacy
* contact-preserving \(\Phi_n\)
* exact width coherence
* inverse/forward transposed conjugacy
* rotated-period duality
* power-of-two transposed periods
* exact critical carrier language
* carrier-cylinder theorem
* prime seam automaton
* scalar-free periodic-background renewal

## Even subsystem

* exact Fuss–Catalan sector
* ternary-tree transducer
* explicit inverse
* three-slot monodromy
* exact root-renewal distribution

## Transient front

* exact queue recurrence
* exact synchronization automaton
* transient Catalan cap \(K_m\)
* exact cap-completion depth
* exact cap transition
* bounded \(3\rho\) terminal ECO splice

---

# 53. Strong computational results not yet theorem-level

## Permanent front

$$
\boxed{
\mu_m>0
\qquad
436\le m\le2,000,000.
}
$$

In the measured period-64 range, the queue remains thousands of units away from extinction.

There are 67 persistent cap contacts across widths \(250,000\)–\(2,000,000\), beginning at contact \(128\).

The 46-cell firewall factor is extremely rigid but not yet abstractly classified.

## Bulk period

$$
\boxed{
\rho_m=64
}
$$

has been verified through width

$$
\boxed{100,246,200}.
$$

## \(L=69\)

* four-word event cocycle;
* 83 dirty excursions;
* 14-cell correction collar;
* seed-cycle explanation for almost every collar exception;
* unique midpoint selection of phase \(23\).

---

# 54. Still fundamentally unsolved

## 54.1 Exact subexponential pulse counting

$$
\boxed{
L\longmapsto T_L
}
$$

in

$$
\exp(o(L))
$$

time remains completely open.

No existing structure gives random access to the hard canonical period.

---

## 54.2 Asymptotic growth

Unknown:

$$
\limsup_{L\to\infty}B_L^{1/L},
$$

$$
\liminf_{L\to\infty}B_L^{1/L},
$$

and whether the even and odd subsequences have distinct asymptotic exponential bases.

---

## 54.3 Permanent transposed front

Still open:

$$
\boxed{
\mu_m>0
\qquad
\forall m\ge436.
}
$$

Equivalent formulations now include:

$$
K_m\ne(),
$$

or survival of a sufficiently deep Catalan contact under all future bounded ECO splices.

This is currently the open theorem with the highest probability of being solvable.

My current estimate:

$$
\boxed{
72\%-87\%,
\qquad
\text{central estimate }\sim81\%.
}
$$

---

## 54.4 Full \(L=69\) theorem

Still missing:

1. an abstract derivation of the 14-cell collar language from the canonical \(56\)-prefix;
2. an algebraic derivation of the midpoint branch

   $$
   23\mapsto46;
   $$
3. therefore a completely symbolic explanation of why phase \(23\) is selected.

The dynamics is now extremely well localized, but some of it remains computational.

---

# 55. What a subexponential algorithm would now have to look like

The easy possibilities are essentially gone.

It cannot be a many-to-one small-state quotient, because exact termination forces phase injectivity.

It probably cannot be an ordinary one-hole recursive grammar.

It cannot merely be a weighted return map.

The surviving plausible shape is:

$$
\boxed{
\text{retain all canonical phase information injectively,
but manipulate that representation without traversing the phases}.
}
$$

Three broad possibilities remain conceptually alive.

## A. Canonical power grammar

Find compact descriptions of

$$
A_L^{2^k}
$$

or

$$
K_n^{2^k}
$$

whose representation size remains

$$
\exp(o(L)).
$$

Nothing close has yet been found.

## B. Random access

Compute

$$
A_L^t(x)
$$

or only a needed observable such as

$$
(A_L^tx)_0
$$

without evaluating all intermediate states.

The transposed dimension-growth skip proves this style of phenomenon can exist in restricted settings.

## C. Conjugated boundary operators

Fast-forward operators such as

$$
A^{-t}\operatorname{Del}A^t
$$

or

$$
A^{-t}\operatorname{Ins}A^t.
$$

The ECO and contact-conjugacy theory makes these better-defined than before, but there is still no compact evaluator.

---

# 56. Recommended current research priorities

I would rank them:

### 1. Prove a persistent cap firewall

Use the Round-34 formulation.

The concrete target is to prove that a contact such as

$$
128
$$

cannot be destroyed by:

$$
\text{one }\overleftarrow A^{-1}\text{-sweep}
+
\text{bounded terminal ECO surgery}.
$$

This would prove

$$
\mu_m>0
\qquad(m\ge436)
$$

after the already finite verified prefix.

This is currently the cleanest open theorem.

### 2. Classify firewall factors abstractly

The 46-cell factor suggests a top-two-fibre criterion.

Find conditions on an ECO cycle guaranteeing that the right boundary can never propagate left across the contact.

A theorem of this sort could make priority 1 almost immediate.

### 3. Finish the \(L=69\) theorem in \(\Phi\)-coordinates

Because

$$
\Phi_{56+13}(P\Vert Q)
=
\Phi_{56}(P)\Vert\Phi_{13}(Q),
$$

clean cuts factor exactly in the correct coordinates.

The ugly 14-cell correction packets arise only when converting back to the global-reversor coordinates.

This is probably the right setting for deriving phase \(23\) symbolically.

### 4. Revisit random access only if the cap/ECO work reveals a new arithmetic invariant

The transposed subsystem now has a remarkably complete theory, but none of its current invariants obviously transfers to fast-forwarding \(A_L\).

Do not force that connection without a genuinely new mechanism.

### 5. Do not reopen the dead quotient/return/factorization routes

The project has now killed those approaches from several independent directions.

---

# 57. Overall picture after Round 34

The project began with a complicated physical Minecraft mechanism.

It has now been reduced to a very structured Catalan dynamical system with:

* exact tree recursion;
* complete ECO lifting;
* explicit global time reversal;
* dihedral cycle symmetry;
* exact opposite-sweep conjugacy;
* contact-preserving conjugacy;
* solved rotated bulk-period duality;
* a prime-factor seam automaton;
* a Catalan representation of the transient front.

The symmetry and local-structure side is therefore surprisingly close to complete.

But the original computational obstruction has barely moved:

$$
\boxed{
\text{we can explain the orbit extremely well while still being unable to skip it}.
}
$$

The canonical period

$$
p_L
$$

continues to behave like an irreducibly long phase coordinate.

That is currently the central fact of the project.

The two most promising remaining theorem targets are:

$$
\boxed{
\text{permanent-front / persistent-contact theorem}
}
$$

and

$$
\boxed{
\text{fully symbolic }L=69\text{ phase-23 theorem}.
}
$$

Neither currently looks likely to solve the original subexponential problem, but both would substantially complete the structural theory.
