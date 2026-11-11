# The contact and particle reflections are the same up to phase

On the entire Catalan domain C_n, including every foreign cycle,

    D_n = A_n^(n-1) K_n,       K_n = A_n^(1-n) D_n.        (1)

Here D is the particle-retiming involution and K=C^-1 F is the older
contact/tree reflection. This identifies two independently constructed
symmetries by an all-n proof. Agreement on the canonical root would not
prove (1) on other cycles.

One consequence is a forward particle formula for the contact reflection:

    r_m(K_n x) = r_m(A_n^(n-m) x),       1 <= m <= n.      (2)

The implementation in [reflection_bridge.py](reflection_bridge.py) samples
these n particles in n-1 forward sweeps. It has O(n^2) coordinate/gate
work, as does the old contact construction; no speedup is claimed.

## 1. Two triangular words

Let B_n be the forward sweep with gate indices in decreasing order. Let
U_n be forward sweeps on the last 2,3,...,n coordinates, executed in
that order. Put S_n=id_head x U_(n-1), with all maps on the empty word
equal to the identity. The gate words satisfy

    U_n = A_n S_n = S_n B_n,
    U_n = A_n^(n-1) C_n^-1.                              (3)

Composition is right to left. The first equality is the definition.
For U_n=S_n B_n, read the same triangular array in two orders. For
example, at n=4 its execution words are

    2,1,2,0,1,2    and    2,1,0,2,1,2.

More generally, their projections onto each equal or adjacent pair of
gate indices agree. Hence only disjoint gates commute; no braid relation
is used. The last identity in (3) is proved by successive cancellation
in [Round 46, section 1](round46.md). These are gate-word identities on
all nonnegative words, without Catalan assumptions.

## 2. A separator lemma for the triangle

For a Catalan word w of width m and a Catalan word v of width l, write
Prim(w)=(w_0+1,w_1,...,w_(m-1),0), with Prim(empty)=(1).
Then

    S_(m+1+l)(Prim(w)||v)
      = Prim(S_m w) || A_l^m U_l(v).                     (4)

Every suffix z of a Catalan word satisfies the suffix-capacity bounds

    sum(z[i:]) <= len(z)-i.

Each individual gate preserves these inequalities. Only the suffix
starting at the gate's right cell can change. A reset decreases that
suffix's mass. A push requires a>=2 on the left, so the inequality for
the suffix including both cells supplies at least one unit of slack
on the right. Thus the final cell of any such partially swept suffix
has occupancy at most one. Its gate into a separating zero is idle.

For m>=1, apply this to w's tail. In the suffix triangle on
w_tail||0||v, the initial rows give U_l(v). The remaining m rows each
give one additional A_l on v. The separating zero stays zero, and
the gates on w_tail are exactly U_(m-1). This proves (4). For m=0
the head is 1 and the tail triangle is just U_l(v), also as asserted.
The case l=0 uses the same idle-separator argument.

## 3. Induction through the first prime component

The contact conjugator is defined by

    F(p||q)=F(p)||F(q),
    F(Prim(u))=Prim(B F(u)).                             (5)

The existing particle identities give, for H=A^-1 D and |u|=m,

    H(Prim(u)||s)=Prim(Du)||A^m D(s).                    (6)

For completeness, H L=L D where L adds a head unit, and
Prim(u)||s=L(u||0||s). The zero-separated forest formula is
D(u||0||s)=D(u)||0||A^mD(s); together they give (6).
These identities were proved in [family-reversal.md](family-reversal.md)
and used in [reflection-order.md](reflection-order.md). For empty u,
the formula reduces to H(1||s)=1||D(s). The exponent is the inner width
m, not the prime width m+1.

We prove S_n F_n=H_n by induction on n, starting at the empty word.
Factor x at its first prime contact as x=Prim(u)||s. Both u and s
have smaller width. Put w=B_m F_m(u); this is Catalan because every
local gate preserves the Catalan domain. Equations (4)--(6) give

    S_n F_n(x)
      = Prim(S_m B_m F_m(u)) || A^m U_l F_l(s)
      = Prim(U_m F_m(u)) || A^m D_l(s)
      = Prim(D_m(u)) || A^m D_l(s)
      = H_n(x).

Here U_k F_k=A_k S_k F_k=D_k is the smaller-width induction hypothesis.
Multiplying the resulting S_n F_n=H_n by A_n gives D_n=U_n F_n.
Substituting (3) and K_n=C_n^-1 F_n proves (1).

## 4. Consequences and limits

The particle identity r_m(A^s D x)=r_m(A^(-(s+m-1))x), at s=1-n,
proves (2). At m=n it says that K preserves the rightmost occupied
coordinate, recovering the old height-preservation property directly.
On C_n this also preserves the terminal-one indicator.

Let f_n=|Fix(D_n)| and h_n=|Fix(A_n^-1 D_n)|, with the previously
proved counts in [reflection-fixed-points.md](reflection-fixed-points.md).
Since conjugation by A^k changes reflection phase by 2k, (1) gives

    |Fix(K_n)| = f_n for odd n, and h_n for even n.        (7)

The existing `ReflectionTable.count/rank/unrank` interfaces apply to K
with phase `1-n`. This adds only O(n) literal sweeps to the existing
fixed-point constructors. It does not require listing their fixed sets.

D and K preserve or exchange exactly the same ordinary cycles. Moreover,
their product is already a known sweep power:

    D K = A^(n-1),       K D = A^(1-n).

Thus combining these two particular reflections does not supply an
independent symmetry beyond the established sweep/reflection group.
The bridge transfers the old contact cut factorizations and the newer
particle/fixed-point results between descriptions. It does not identify
the canonical cycle's partner endpoint or compute its elapsed clock.

The dedicated tests exhaust C_n through n=9, check the separator lemma
including empty components, independently compare the original particle
diagonal through n=7, test gate-word commutations through n=30, transfer
fixed-point ranks through n=32, and check structured states through n=100.

The saved [joint audit](results/reflection-return.json) independently
compares all 23713 Catalan states through width ten against both original
constructions. It also transfers 139 supplied fixed-point ranks through
width 48. Reference particle/contact gates and constructor gates are
recorded separately. All 92 related tests pass. Reproduce the artifact
with `python reflection_return_audit.py`; its 17 source hashes verify.
