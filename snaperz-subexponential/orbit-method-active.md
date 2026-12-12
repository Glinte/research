# A shared digit list for crossing any active cut

The [small-address wall crossing](orbit-method-wall.md) works with an
arbitrary physical tail beyond the wall. It can replace many consecutive
[active-pull returns](wall-cut.md), with all time and terminal visits
included. The same list of N-2 nonnegative integers describes the
crossing at **every** eligible cut in width N. Changing the cut changes
the duration but leaves the reflected list unchanged.

Write $|i|$ for the **sum** of digits. For a list of length $k-1$
put $m(i)=k+|i|$. Keep the triangular bijection
$E(a,z)=(a,I E(z))$, retiming D, injection $B y=A(y+e_0)$,
and $L=E^{-1} A D E$. The $B_i$ below are wall birth masses.

## 1. The crossing at cut k

A state immediately before an active pull at cut k is

    decode(C_i) || a || z,      a>0,     len(z)=N-k-1.

Write $\tau=E^{-1}D z$, $\alpha=i\Vert\tau$, let M be total mass,
and put $H=M-|\alpha|$. Thus $a=M-B_i+1-|\tau|$. Assume $k<H$.
Let $L\alpha=j\Vert\rho$, splitting after the first $k-1$ digits.

**Theorem.** In $m(i)$ ordinary sweeps the state becomes

    (H,0) || A D E(alpha).

Another k sweeps give

    (H-k,1+j_1,...,1+j_(k-1)) || B(0,E(rho)).                (1)

Here $B(0,E(\rho))$ is an injection into the concatenated word.
In particular the suffix at site k is positive and the following
site, when it exists, is zero. Site k has just been activated from zero.

For a proof put $c=B_i-1$, the mass of the decoded prefix.
The terminal marker begins with a pile $a>m(i)-c$. It moves left
on the initial pull and receives one unit per drop. At most $m(i)-c$
idle steps can cost it a unit, so it remains at least two after
the first drop and injects on every nondrop. Starting with the
original tail z, replace the current tail w by $(0,A w)$ on every
drop. The intervening injection counts are the digits of i in
reverse order.

Define $S(\emptyset,z)=z$ and

    S((b,i),z) = B^b(0,A S(i,z)).

After all the drops, the suffix beyond the marked pile is
$(0,A S(i,z))$. Since D exchanges injection and head increment,

    D S((b,i),z) = (b,I D S(i,z)),
    D S(i,z) = E(alpha).

The remaining mass at the head is H. This proves the first formula.

During the next k sweeps the head decreases by one and the suffix
receives k injections. Its first zero advances by exactly one site
per injection until it reaches the cut.
Write $X=(H,0,A D E\alpha)$ and $Y=A^k X$. The head-block
reflection gives

    D Y = (k+1) || B^(H-k-1)(0,E(alpha)).

Indeed $D X=A^{H-1}(H,0,E(\alpha))$. To verify (1), apply D to its
right-hand side. The final injected suffix becomes $(1,D E\rho)$
since D exchanges injection and creation. Each prepended positive
cell in positions k down to 2 increases the retimed head by one
and updates the rest by the S recurrence. The head $H-k$ then gives

    (k+1) || B^(H-k-1)(0,A D E(j||rho)).

This agrees with $D Y$ by the definition of L.

Every head block start $(H,0,w)$ has a unique such list
$\alpha=E^{-1} A D w$. For every $1\le k<\min(H,N)$, the initial
state of the theorem exists, since $B_i-1\le m(i)$, and it is exactly
$k+|i|$ ticks before that block start.

## 2. Interior entries and the packed marker

If a fully positive entry through the cut occurs strictly inside
the crossing, its own list $\beta$ satisfies

    |alpha| + |beta| >= M-k.

Here an entry of type (1) has $|\beta|=M-k-\text{head}$.
None occurs in the final expansion before its last step because
of the advancing zero. In the first part the marked pile lies
strictly between head and cut, and has size at least
$M-k-|\alpha|+1$. The other internal sites are positive, as is
the site at the cut. Summing proves the inequality. The case k=1
has no interior of the first part. In particular for $2b<M-k$ this
is the first entry among all such entries with $|\beta|\le b$ if
$|\alpha|\le b$.

The [directed counter](orbit_method_active.py) uses the **whole**
range $H>k$. It needs to exclude only the packed start of the active
section. That start, with all-zero i and an empty-mass tail z, is
exactly k sweeps before the packed root. The root is impossible
before the marked pile reaches the head. At that time the head H
can equal M only for the all-zero list, and then it decreases.
Consequently a new packed section start cannot occur strictly inside
the first part, since the root would occur k steps later within the
crossing. At expansion time $0\le r<k$ the first $r+1$ cells carry
at least $H-r+r=H>k$ units. The packed section start has exactly k
units through the first k cells. This excludes it throughout the
second part too, before its endpoint.

Count the first $m(i)+k-1$ sweeps using the actual suffix updates
of the proof and the [saturated visit rule](orbit-method-wall.md).
After them the suffix at site k equals $(0,E\rho)$, since the last
injection is invertible. The remaining positive side takes exactly
the usual [wall-cut rule](wall-cut.md) applied to

    (j, (M-B_j+1-|rho|) || D E(rho)).

Indeed (1) is its first injection and the left prefix at entry is
the fully positive reflection for j. The next active pull is its
endpoint. If the required inequality $H>k$ fails, the algorithm
uses the ordinary one-pull return. Both choices advance a positive
time and neither misses the packed section start. Thus the first
return gives the primitive period and the total terminal-visit
parity gives the diagonal pulse bit. Mixing the two branches can
skip some low head blocks. A symmetric half-lap walk is not assumed.

## 3. Two normal forms and constructing wall data

In these digits the uncontracted exterior matching of the wall cut is

    (i,tau) -> (W_m i, E^(-1) A^(d-1) D E tau),

where $m=M-|\tau|$ and $d=D_m(i)$ is the exterior duration including
both wall crossings. This follows by advancing the actual tail by
$d-1$ sweeps and retiming. At $d=2$ the tail transformation is L.

For the positive matching at $g_i=0$, append a leading slack digit
$a-1=M-B_i-|\tau|$ on the tail list. Its action swaps the first
two digits and applies L to the rest. The prefix address becomes Qi.
For a one-site suffix the sole slack digit stays put. To see the
swap for $\tau=(b,t)$, compute

    D(a,D E tau) = B^a(0,E tau) = (1+b,B^(a-1)(0,E t)).

Retiming the new tail and unpacking gives $(a-1,L t)$ as required.
In particular the physical cut at one is described entirely by L
on the full list and this second swap-and-L action.

For a bounded address, the optional Positive evaluator supplies
$B_i,g_i,Qi$ without narrower wall searches. Start at its positive
composition $q=(1,1+i_1,\ldots,1+i_{k-1})$. Repeatedly ask for the
first positive terminal of the current prefix, then perform a marker
decrement or drop. This takes at most $m(i)$ first-event queries in
the [moving-cut engine](orbit-method-cut.md). The reversed gaps
between drop times minus one give Qi. Let P be the number of
decrements before the first drop at time d. They are followed by
$d-1-P$ zero steps, since once the terminal empties, its next
positive output must be a singleton. The birth and free clocks are

    B_i = m(i)+1-P,           g_i = d-1-P.

Indeed the prefix just before the first drop has code $C_{Qi}$
and mass $m(i)-P$, and Q preserves birth data. The free clock then
follows by the [positive matching formula](orbit-method-wall.md).

## 4. Scope and checks

The direct suffix crossing uses $O(N^3)$ gates, charging all gates
explicitly up to injection saturation. Other wall and power requests
remain necessary. The current algorithm has no subexponential bound
on their quantity or cost. At width 25, cut 11, the directed counter
uses 544 jumps for 792 active pulls, obtaining period 3753 and 1824
positive terminal visits. Other cuts can do better. Cut 16 uses eight
jumps and already has eight active pulls. The contraction does not
uniformly beat the existing half-lap algorithms.

Run `python3 -m unittest test_orbit_method_active test_orbit_method_wall`.
The tests compare each eligible cut on lists of up to four digits
over 0 through 2, test the matching and birth formulas, and compare
all packed starts at every cut through total mass fourteen.
