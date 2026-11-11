# Reversing every induced family, with exact return clocks

The particle retiming involution extends beyond Catalan states. Its
interaction with creation gives a head-preserving involution

    C_d(a,z) = (a, A^d D(z))

which reverses **every** induced family F_(d,q)=P^d A^q E. The reversor
depends on d but not q. It preserves the zero-prefix return sections;
after deleting r zeros and applying the usual tail normalization, it
becomes C_(d+2r). This remains true when the induced return does not
close as a single F_(d',q') instruction.

There is also a concrete counting consequence: traverse only half the
root family cycle, detect its opposite reflection-fixed vertex or edge,
and reconstruct the physical midpoint by a short rewind. The resulting
counter is exact and charges every reflection construction. It is still
linear in the number of visited family states, with an additional
quadratic-in-width reflection cost per step. No subexponential bound is
established.

Implementation: [family_reversal.py](family_reversal.py), extending
[crossing_duality.py](crossing_duality.py). Existing Catalan retiming
calls retain their original interface and work counts.

## 1. Retiming on arbitrary mass shells

Fix a nonnegative word x of width N and mass M. Neither M=N nor a prefix
inequality is required. Let I=A^-1 and let r_m(x) be the position of the
m-th mass unit, ordered from left to right. Define

    r_m(Dx) = r_m(I^(m-1)x),       1 <= m <= M.             (1)

These positions are ordered, and D is an involution satisfying

    D I = A D.                                           (2)

Here is why the earlier [crossing proof](crossing-duality.md) extends.
Put Q_i(t)=t+1-prefix_i(I^t x), with ghosts Q_-1=t+1 and final clock
Q_(N-1)=t+1-M. The same local hold/jump/increment rule applies. Its bounds
are now t+1-M <= Q_i(t) <= t+1. Thus for k>=1 its first crossings obey

    k-1 <= T_i(k) <= k+M-1,    T_(N-1)(k)=k+M-1.

Their spatial differences Y_i(k)=T_i(k)-T_(i-1)(k) form a nonnegative
word of mass M. The previously proved crossing recurrence still gives
Y(k+1)=A Y(k). Taking D=Y(1) proves (1), (2) and D^2=id exactly as in the
Catalan case. Zero mass and the empty word have the identity map.
Leading zeroes factor: D(0,z)=(0,Dz).

The constructor uses max(M-1,0) inverse sweeps and O(NM) coordinate
work. This is not a polynomial-time claim for binary-encoded mass.
The later [creation constructor](binary-mass-retiming.md) evaluates the
same map in O(N^3 log(M+2)) bit work, using (5) and injection saturation.
The diagonal implementation remains available as an independent reference.

## 2. Creation and injection are exchanged

Write Lx=x+e_0 and J=A L. With mass subscripts implicit,

    D J = L D,                 D L = J D.                (3)

An elementary particle causality proof avoids assuming this identity.
For sorted positions s_1<=...<=s_M, one inverse sweep changes s_m by:

* -1 if m>1 and s_(m-1)=s_m-1;
* +1 if m>1, s_(m-1)=s_m, s_m<N-1, and position s_m+1 is empty;
* zero otherwise.

This follows either from the inverse gates or from the prefix-current
formula. The new position uses only the preceding rank and the suffix
of ranks m,...,M. Adding a new first particle therefore gives

    r_(m+1)(I^t Lx) = r_m(I^t x),     m >= t+1.           (4)

Indeed all shifted ranks agree at t=0, and at most one further rank is
lost at each inverse step. The head of Jx is positive, so its first
retimed particle is at zero. For m>=2, I Jx=Lx and (4) give

    r_m(D Jx) = r_m(I^(m-2)Lx)
               = r_(m-1)(I^(m-2)x) = r_(m-1)(Dx).

This proves the first identity in (3); involutivity gives the second.
In particular,

    D(a,z) = J^a(0,Dz).                                  (5)

On C_n let B(a,z)=(a,Dz). Equation (5) says **D=E B**.
B is an involution preserving the Catalan domain and head. For a direct
domain check, every tail particle of rank m has position at most a+m-2;
all tail inverse sweeps preserve the containing Catalan state, so every
particle sampled by (1) obeys that same bound. Width one is immediate.

It follows that

    B E B = E^-1,       B P B = P^-1,
    B A B = E^-1 A^-1 E.                                (6)

Equivalently, D reverses A and E, while D P D=E P^-1 E^-1.
The extra exchange factors are essential. This does not contradict the
[no-common-reversor theorem](common-reversal-obstruction.md) for A and P.

## 3. A parameter-dependent reversor for F_(d,q)

For any integers d,q define C_d=P^d B. Then C_d^2=id by (6), and

    B F_(d,q) B = P^-d E^-1 A^-q,
    C_d F_(d,q) C_d = E^-1 A^-q P^-d = F_(d,q)^-1.        (7)

C_d fixes the canonical root and preserves the head. Signed parameters
in (7) are formal endpoint maps; they have no automatic physical-duration
interpretation. The counter uses only the independently certified,
nonnegative canonical families.

On a width-m Catalan input with head a, the default diagonal constructor uses exactly

    max(m-a-1,0) max(m-2,0) + |d| max(m-2,0)              (8)

local gates. The first term is retiming the tail and the second is the
literal tail power. There is no free fast power for binary d; q does not
enter the reflection constructor. Coordinate searches cost O(m(m-a)).
Selecting `retiming_method='creation'` in the family reflector or complete
half-lap counter replaces the first term with the explicitly charged
bounded-injection construction. The tail power and all stopping/readout
rules stay as proved here; its current audit is linked above.

## 4. Zero-prefix sections and the clock boundary term

Embed a reduced state x=(a,z) by

    e_r(x)=(a+r,0^r,z).

Leading zeros are fixed by tail sweeps and factor under D, so
C_d e_r=e_r C_d. The normalized section coordinate is N_r=P^r e_r^-1.
Conjugating by that tail power gives

    N_r C_d e_r P^-r = P^r C_d P^-r = C_(d+2r).          (9)

Thus the normalized reversor has exactly the same d+2r shift previously
seen in successful arithmetic induction. This is a necessary structural
compatibility, not a proof that the first return is another F map.

Let R be the first return of F_(d,q) to this section, y=R(x), tau(x) its
number of family steps, and L(x) its weight sum, using w(x)=head(x)+d+q.
Because C_d preserves the section and reverses F,

    R(C_d y)=C_d x,
    tau(C_d y)=tau(x),
    L(C_d y)=L(x)+head(y)-head(x).                        (10)

For the last equality the reversed excursion has source list
C_d y,C_d x_(tau-1),...,C_d x_1, while the original has x_0,...,x_(tau-1).
Their weight sums differ only by the final and initial heads. Therefore
the centered edge clock

    2 L(x) + head(y) - head(x)                           (11)

is reversal-invariant. After normalization and writing d'=d+2r, the
clock-derived integer q_eff=L(x)-head(N_r x)-d' is likewise invariant
under reversal of that edge. This does **not** supply its endpoint map:
the existing F_(31,435), r=1 witness with raw reduced input (2,0,1)
still has q_eff=1368, actual normalized output (2,0,1), and predicted
F_(33,1368) output (1,2,0).

## 5. Exact half-lap counting and a short midpoint rewind

Let x_t=F^t R_m and let K be its primitive family period. Since C_d fixes
R_m, C_d x_t=x_-t and w(x_t)=w(x_-t). Iterate forward from the root;
after step s with source x_(s-1) and target x_s compute C_d x_s.

* If C_d x_s=x_(s-1), then K=2s-1 (a reflection-fixed edge).
* Otherwise, if C_d x_s=x_s, then K=2s (a fixed vertex).

Stop at the first such event. On the root cycle the congruences are
2s-1=0 mod K and 2s=0 mod K, respectively. The first event therefore
occurs at ceil(K/2), including K=1. No foreign-cycle membership test or
prior value of K is used.

Let H=sum_(t=0)^(s-1) w(x_t), h_0=m, h_s=head(x_s), c=d+q.
The full weighted period is

    W = 2H-(m+c)       for a fixed edge;
        2H+h_s-m       for a fixed vertex.               (12)

For a certified canonical family obtained by removing r cells from
width n=m+r, W=p_n. If W is odd, the known midpoint theorem gives
epsilon_n=0. If W is even, the decoded stopping state is A^H R_n.
The midpoint A^(W/2) R_n lies just

    delta=H-W/2 = (m+c)/2       for a fixed edge;
                    (m-h_s)/2  for a fixed vertex         (13)

inverse sweeps behind it. Both are nonnegative integers in the even-W
case, and delta<=(m+c)/2. Decode using the existing certified inverse
tail conjugacy, rewind delta ordinary sweeps, and read its terminal bit.
The physical pulse count is then (1+epsilon_n)W-n+1. This recovers the
complete count without replaying a long half-orbit from the root.

The counter does **not** compute an excursion's terminal parity from its
head alone. It uses the already proved physical midpoint theorem and
certified decoding. Its work is explicitly

    O(K [m^2+(d+q)m] + (r+m+d+q)n)

local operations for nonnegative parameters, with O(n log n + log p_n)
working bits. The K/2 traversal and per-step retiming remain. For large
m the reflections can outweigh the saved family steps; neither a
uniform speedup nor a subexponential bound follows.

## 6. What this transformation does and does not reduce

For an invariant parked forest z=y_0||0||y_1||...||0||y_s, whose y_j are
Catalan blocks, let M_j=sum_(l<j)|y_l|. The particle formula gives

    D(z)=D(y_0)||0||A^(M_1)D(y_1)||...||0||A^(M_s)D(y_s).

Thus the reversor respects the previously established forest separators.
Those factors are individually reversible, but their periods have not
become known or smaller just from this identity.

For the previous end-zero padding iota_r(x)=(x_0+r,x_1,...,x_(m-1),0^r),
the tail is a parked Catalan forest: its final occupancy stays at most
one. Appending zeros creates fixed separators and commutes with all its
A and I iterates, hence

    C_d iota_r = iota_r C_d.

Reversing the known negative-q padding identity therefore only gives
its inverse. It does not convert the difficult positive q=435 family
to the negative family admitting the earlier dimension reduction.

The useful new ingredients are a proved family-wide involution, an
exact induced-clock boundary law, and the half-lap counter. The next
asymptotic advance still needs a transformation that reduces hard
return computations rather than just reversing their order.

## 7. Independent audit and measured work

The [saved audit](results/family-reversal.json) records seven source
hashes and separates construction, literal verification and normalization
work. It verifies:

* 8007 arbitrary nonnegative sources of widths 1--6 and masses 0--9,
  including 7370 with mass different from width; 43680 first-passage
  coordinates and 60633 coordinates of the particle-local inverse rule.
* Complete permutations for ten signed/nonnegative parameter pairs
  through Catalan width eight: 20550 source/parameter cases.
* 576 first-return pairs, traversing 1875 family steps in each direction;
  186 require a nonzero clock correction, ranging from -4 to 4. The
  d+2r normalization and centered clocks hold in every case.
* 7500 end-zero padding commutations and the three retained failures
  of single-exponent endpoint closure.
* Ten complete canonical counts, compared both with the previous family
  counter and with 1769810 independent ordinary sweeps. The latter
  verify terminal-section parity as well as the reconstructed midpoint.

Selected complete-count local-gate costs, using the sixteen-cell family:

| Original width | Family period K | Steps executed | Midpoint rewind | New gates | Previous counter gates |
|---:|---:|---:|---:|---:|---:|
| 21 | 4 | 2 | 1 | 3949 | 18582 |
| 35 | 430 | 215 | 0 | 1976700 | 3616550 |
| 50 | 936 | 468 | 15 | 8144840 | 21735390 |
| 69 | 2394 | 1197 | 0 | 34042570 | 58426306 |

The new column includes all retiming gates, all P^d reflection powers,
decoding and the short midpoint rewind. The previous column includes
its full period pass and, when required, midpoint replay. At width 50
that previous period pass alone costs 14485077 gates. Coordinate scans
and integer arithmetic are additional costs; these are gate counts,
not wall-clock speedup claims. Small cases with a one-state family cycle
can tie the previous method, and large residual widths may be slower.

Seven dedicated unittest tests pass. The combined family-reversal,
crossing-duality and common-reversal suites pass twenty tests. The older
pytest-based arithmetic-family suite was not run: pytest is absent in
the default interpreter. Its complete-count behavior is independently
covered here by the canonical comparisons and finite permutation audit.
