# Jump over a wall interval using just the suffix

The [wall recurrence](wall-stacks.md) has an interior version.
A sufficiently long inactive interval between two addresses lets the
entire right address follow its own smaller wall problem.
The [program](wall_interior.py) uses at most one smaller lap,
even when the interval contains many copies of it. For positive
digits on the right, one division and one rotation suffice.

At fixed initial address x, all k-digit **positive** extensions
of surplus at most d split into
\(\exp(O((d+1)\log(2+k/(d+1))))\) pieces, even when individual
digits are exponentially large. On any one lap they need at most
\(d+2\) jumps per piece. This is subexponential in k for
\(d=o(k)\). The number of initial addresses reached, including
those before the last zero, is still unbounded by this argument.

## Separate a pair of addresses

Use the [marker code](peak-gap-code.md) \(C_x\) with one more
one than digits, and write \(m(x)=|C_x|=1+|x|+\sum x_i\).
At mass M write \(e_x\) for the last positive phase at the
wall and \(y_x\) for its entry. Use birth \(B_x\), initial
duration \(g_x\), duration \(T_M(x)=M-B_x+g_x\), and the
outside clock \(D_M(x)\). Write
\[
 s(w)=m(w)+m(Qw)+g_w+1-B_w
\]
for the [scattering clock](orbit-method-wall.md#1-identify-the-positive-matching).
It is at least \(m(w)+g_w\), since \(B_{Qw}\le m(Qw)+1\).

For any two addresses x,w and digit \(v\ge0\), put
\(z=(x,v,w)\), \(\tau=v+m(w)\). Let \(L_x\) decode \(C_x\).
If \(\tau\le g_x\) then
\[
 B_z=B_x+B_w-1,\qquad
 e_z=I^\tau L_x\ \Vert\ e_w,\qquad R=M-B_x+1,             \tag{1}
\]
where \(e_w\) uses mass R. If also \(v+s(w)\le g_x\), then
\[
 g_z=g_w,\qquad Qz=(Qx,g_x-v-s(w),Qw).                    \tag{2}
\]

Indeed \(C_z=C_x0^v C_w\). For \(0\le t<g_x\), \(I^t L_x\)
ends in zero by the free-digit rule. Its next inverse gate
into the appended part does nothing. This gives (1) by decoding
the bits, the right side starting from empty. Under the stronger
hypothesis the same argument applies through the next \(g_w\)
free zeros, after which the right prefix ends positive. This
proves the duration assertion.

To prove (2) use the [shared particle](peak-gap-reflect.md#two-words-sharing-one-particle)
of rank \(B_x\) at mass \(M=B_z\), so \(R=B_w\).
The forward sweep from (1) evolves the two sides independently
for \(\tau\) ticks, since the *swept* left side ends in zero
each time. The shared rank is the first particle of the right
side. At time \(R-1\le\tau\), the first \(B_x\) particles form
\[
       I^\lambda L_x\Vert1=I^\lambda e_x,\qquad
       \lambda=\tau-R+1 .
\]
The contact reflection K samples rank j after \(M-j\) ticks.
For \(j\le B_x\) this is \(B_x-j\) ticks after the displayed
state. By particle causality one can omit all later ranks.
Hence this part of \(K e_z\) is
\(A^\lambda y_{Qx}=I^{g_x-\lambda}e_{Qx}\). For \(j\ge B_x\)
the sample takes place during the independent evolution, so
the right part is \(K e_w=y_{Qw}\). Count the shared particle
only once. Now advance \(g_w\) ticks to reach \(e_{Qz}\).
The remaining left exponent is
\[
       g_x-\lambda-g_w=m(Qw)+g_x-v-s(w).
\]
It is nonnegative, so the two sides have evolved independently
through this last step as well. Applying (1) gives (2).

## Independent laps

Under (1), take any run end \(e_{w'}\) reached in t ticks from
\(e_w\) at mass R. Whenever \(t+m(w')\le\tau\), the full state
at t is exactly the run end
\[
                 e_{(x,\,\tau-t-m(w'),\,w')}.
\]
This follows by (1) again. The terminal history over this
interval is precisely the smaller one. The procedure `jump` finds
the latest end satisfying this test. For each end at offset t
in the first lap of period p, add
\(\lfloor(\tau-t-m(w'))/p\rfloor\) full laps when nonnegative.
Stop even earlier if the time budget runs out. The count from
one right end w through the next \(w'=QW_R w\) is
\[
 \text{sweeps}=D_R(w)+T_R(w'),\quad
 \text{positive phases}=1+T_R(w'),\quad \text{runs}=1 .
\]
For example \(x=0^{15},v=317,w=(1,0,0),M=24\) gives 306
sweeps, 162 positive phases and 18 runs, returning w at digit 11.
Costs for the smaller wall tables are additional.

## A nonnegative clock at every mass

Put \(j=QW_M i\). The amount subtracted from the **digit** v
by the smaller wall step from i to j at mass M is
\[
       \rho_M(i)=D_M(i)+T_M(j)+m(j)-m(i)\ge0.               \tag{3}
\]
This formula uses M for the smaller mass in this section.
On a whole lap the m terms cancel, so the sum of the clock
is the period. On the diagonal this is exactly the
[marginal erasure clock](erasure-marginal-clock.md)
\(\omega(e_i)\).

Indeed write \(\sigma\) for stopped time. Start a stopped
marker immediately beyond the entire word \(e_i\). It follows
ordinary sweeps until the next entry, since all earlier
outputs at the wall are zero. The first positive output
is one and is deleted, leaving the entry prefix of code
\(C_j0^{T_M(j)}\). Consequently
\[
 \sigma(e_i)=D_M(i)+T_M(j)+m(j),\qquad
 \sigma(e_i\text{ without its last pile})=m(i).
\]
This proves (3) by [prefix monotonicity](orbit-method-clock.md#two-pruning-tests).
For mass equal to width the two stopped times are ordinary
erasure times.

There is a second proof giving a positive sum of clocks on
**shorter addresses**. First the increment in scattering time
for one appended digit is
\[
 \Delta(x,u)=s(x,u)-s(x)=
 \begin{cases}
  0 & u<g_x,\\
  \rho_{B_x+u-g_x}(Qx)&u\ge g_x.
 \end{cases}                                                \tag{4}
\]
For a low digit the two complementary digits sum to \(g_x-1\).
For a high digit put \(r=B_x+u-g_x,\ z=QW_r Qx\).
The birth data are \(r+1,D_r(Qx)-1\), and the reflected
address is \((z,T_r(z))\). Substituting these into the formula
for s gives (4).

Start with \(\rho_M(\varnothing)=M\). For \(u>0\),
\[
       \rho_M(x,u)=
       \begin{cases}
        \rho_{M-u}(x)&u\le M-B_x,\\
        0&u>M-B_x .
       \end{cases}                                          \tag{5}
\]
In fact for \(j'=W_M i\) one has
\[
       \rho_M(i)=D_M(i)+M-1+s(j')-m(j')-m(i).
\]
For the short W edge \(i=(x,u),j'=(Qx,T_M(x)-u)\),
the two code lengths sum to \(M+1+s(x)\). Hence (3) is
\(\Delta(Qx,T_M(x)-u)\), proving (5).

For \(u=0\), walk at the preceding wall from x using W,
then Q and W repeatedly until the W output y is old,
\(B_y<M\). Let \(x_1=x,\ldots,x_t\) be the successive W
inputs. Then
\[
       \rho_M(x,0)=\sum_{a=1}^t \rho_M(x_a)+\Delta(y,0).     \tag{6}
\]
Indeed the wider W output is \((y,0)\), and its duration
is two plus all the inner W and intervening Q durations.
Summing (3) inside telescopes the code lengths. The last
positive duration and code correction are
\(T_M(y)+m(Qy)-m(x)=M-1+s(y)-m(y)-m(x)\).
The wider formula has exactly \(s(y,0)\) in place of
\(s(y)\). Use (4) for the extra term. This proves nonnegativity
inductively. The function `delay_terms` produces the smaller
queries including that last term. The induced walk itself
can still be large.

For a fixed prefix x and a fixed right lap of period p,
all addresses in (1) on this right lap split into **at most
p paths** following the right successor. Each step decreases
\(\tau\) strictly and v weakly, so it remains in (1) exactly
when \(v\ge\rho_R(w)\) for the prescribed independent update.
There are at most \(\rho_R(w)\) terminal choices of v at w,
and summing gives p. Equality holds once
\(g_x\ge\max_w(m(w)+\rho_R(w)-1)\).

## Indexing the physical head pulls

The terms of (5) and (6) occur in their displayed order on
the physical lap. At a pull on cut h, take M to be the mass
through h and i its address. Between this pull and the next
on the same cut, the list `children(M,i)` is exactly the list
of pulls on cut \(h-1\), including their physical offsets.
Use \(h\ge2\). This holds with an arbitrary suffix beyond h.
It follows from the [physical cut rule](wall-cut.md), as follows.

Write \(i=(x,u)\). At offset one the upper site h clears and
the narrower wall is u ticks before the end of the run x at
mass M. The next u code zeros describe this run.

* If \(0<u\le M-B_x\), all u ticks send a unit to the upper
  site. The lower pull x occurs at offset \(u+1\), mass
  \(M-u\). The first lower reentry then pulls the upper pile,
  so there is no further lower pull in the interval.
* If \(u>M-B_x\), after the \(M-B_x\) transfers the next
  lower singleton pulls the upper pile before a lower pull
  can occur. Here \(M-B_x\ge1\).
* For \(u=0\) the first lower pull is at offset one. Follow
  the W chain in (6). Every new run stays at a singleton
  and sends nothing above it. For each such run first add
  the outside clock and then the new run's g to the offset.
  At the first old W output y, add the outside clock to get
  the reentry time. Starting there \(M-B_y\) consecutive
  transfers go to the upper site. If \(g_y>0\) the upper
  pull comes next. If \(g_y=0\) there is one more lower
  pull \(Qy\) at mass \(B_y\), exactly the term in (4), and
  the next lower reentry pulls the upper pile.

For any child at offset t, mass r, put \(a=M-r\) and let Z
be the suffix strictly after h at the parent pull. Its new
suffix strictly after \(h-1\) has [right code](prefix-carrier.md#the-right-hand-schedule)
\[
               0^a1\,C_R(A^{t-a-1}Z).
\]
Indeed, first the upper site remains zero, then a ticks
inject one unit each at the head of the new suffix. The
right code reverses the injections, removes the zero head
and takes one inverse sweep.

At any pull at physical time t assign the half-open interval
\[
             [t+m(i),\ t+m(i)+\rho_M(i)).
\]
By (3) and the cut rule it ends exactly where the next one
starts. The first child's interval begins at the parent's
start since \(m(i)=m(x)+u+1\). All child intervals concatenate
to the parent by (5) and (6), including empty intervals.
At cut one the address is empty and the shift is one. The
interval is the literal head countdown \(M,M-1,\ldots,1\)
after the pull. Thus `head_blocks` gives the actual head word
on the assigned interval of any pull at any cut.

### Unique lifting from a mass schedule

At packed width n, assign each head pull its successive
ancestor through masses \(M_1\le\cdots\le M_{n-1}=n\).
One has \(M_h\ge h+1\) by the prefix inequalities. Every such
schedule identifies **at most one head pull**. The following
rule `parent` recovers the next address from child x at r
and prescribed parent mass \(M\ge r\).

* For \(r<M,\ T_r(x)>0\) the parent is \((x,M-r)\)
  by (5).
* For \(r=M\) go backwards by \((QW_M)^{-1}\) to the
  first old address z, including x itself. If the cycle has
  no old address there is no parent. Otherwise the parent
  is \((z,0)\), by the W chain in (6).
* For \(r<M,\ T_r(x)=0\), necessarily \(r=B_x,\ g_x=0\).
  Again go backwards from x, this time taking at least
  one step. The first old address z gives \((z,0)\), since
  x is precisely the extra term in (6).

In the last two cases the offset is one plus the ordinary
elapsed time from z to x in this walk at mass M. In the last
case that calculation includes \(T_M(x)=M-r\) transfers.
Each rule is also sufficient at the level of addresses.
Starting with the empty address at \(M_1\), `locate` gives
the top address and total physical offset or reports a missing
lift. The schedule occurs on the packed lap exactly when the
top address occurs there. A top pull with a specified address
has a unique state at mass n. Conversely each head pull
belongs to just one chain of parents since adjacent cuts
cannot pull simultaneously.

The period is therefore the sum of \(M_1\) over the accepted
schedules. Paths that reach the same \((h,M_h,i)\) can share
all further acceptance decisions. The induced W walks, number
of distinct states and the packed membership test at the top
must still be paid for. Tests compare all schedules through
width nine to the actual packed head pulls.

## Schedule languages and two branching criteria

Make a layered deterministic automaton for the packed mass
schedules. At layer h keep exactly the distinct triples
\((h,M,i)\) of positive delay reached on the lap. All of these
have a head descendant by (5) and (6). From layer h to
\(h+1\) use the parent edges, labelled by the **target mass**.
The lift rule proves determinism. A fresh start has one edge
per attained head mass and all top states accept. The accepted
language consists precisely of the physical schedules. Indeed
every occurrence of a parent has the same ordered child list,
so any lower path to a state can be concatenated with any
upper path out of it.

This also gives a grammar for the chronological head word.
Use one rule for each triple, expanding to its positive children
in order or to a countdown at layer one. Concatenate the top
rules in lap order. The root address at the top occurs
\(n-1\) sweeps before the packed root and has code length
\(n-1\), so starting with this rule starts at the root.
Each coordinate of the schedule list in this same order
has a grammar of polynomial size in n and the number of
triples. Stop the expansion at that layer and repeat its
mass once per descendant head pull, by binary doubling.

For membership alone, minimize each layer by grouping identical
lists of outgoing masses and target classes, beginning at the
top. These are exactly the nonempty residual languages because
the graph is deterministic. Without minimization the same graph
also recognizes reversed schedules unambiguously, meaning there
is exactly one accepting path per reversed word.

Here are two quantitative criteria. Compute the Strahler number
of a graph from the top back to the start. Give a leaf zero.
At each other vertex take the largest successor number, adding
one if this maximum is attained by two or more edges.
Equivalently, choose a preferred outgoing edge at every vertex
to minimize the maximum number of deviations on any path.
Choosing one largest successor is optimal by induction.

* On the full graph let S be the start number and H the number
  of accepted schedules. Then
  \[
        2^S\le H\le F_n(S),\qquad
        F_n(b)=\sum_{j=0}^b\binom{n}{j}\binom{n+j}{j}.
  \]
  The lower bound follows inductively by counting paths down
  both tied branches. For the upper bound record just the levels
  of the deviations and their nondecreasing target masses.
  Together with the preferred edges this determines the path.
  Since \(2H\le p_n\le nH\), the period is subexponential
  exactly when \(S=o(n)\).
* Retain at each triple just the incoming edge from its first
  positive child in chronological order, keeping the initial
  edges. This gives a rooted tree with every triple still
  reachable. Let B be its start number and V the number of
  triples. The same proof, additionally recording the stopping
  layer, gives \(2^B\le V\le nF_n(B)\). Thus the state count
  is subexponential exactly when \(B=o(n)\).

### Measuring without constructing wall addresses

The [C++ census](wall_schedule_measure.cpp) scans one lap
backwards. In a reverse gate an input \((a,0)\) with \(a>1\)
undoes a pull. Its through mass is the total minus the suffix
already restored. Keep lists of pending positive children.
A pull at layer one is positive. At other layers a pull is
positive exactly when its pending list is nonempty. Its
**mass and first positive child's identifier** then determine
its identifier by unique lifting, with mass alone at the head.
On the first occurrence of an identifier add all its child
edges. Empty the list and send the new or reused identifier
to the next layer. All siblings are distinct since the W
chain stops at the first old output and its optional extra
child has smaller mass.

Use times \([-p_n-h,-h)\) at cut h, with the packed root at
time zero. The cut h pull at \(-h\) has all digits zero and
its first child has offset one, so these windows contain
exactly whole child lists. This needs just \(n-1\) additional
inverse sweeps beyond one lap. As checks the program recovers
both the head count and the elapsed period by counting paths.
It still traverses the actual lap.

| n | Period | Schedules H | States V | Minimized | Max layer | S | B |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 466 | 112 | 115 | 57 | 14 | 4 | 3 |
| 34 | 8,920 | 2,128 | 288 | 162 | 16 | 7 | 3 |
| 35 | 201,661 | 48,160 | 3,685 | 2,128 | 310 | 8 | 4 |
| 43 | 2,232,314 | 533,344 | 58,801 | 38,917 | 4,029 | 10 | 6 |
| 47 | 21,589,350 | 5,157,600 | 550,939 | 363,922 | 37,380 | 12 | 8 |
| 50 | 439,822 | 104,832 | 10,882 | 6,279 | 668 | 10 | 5 |
| 69 | 1,125,011 | 268,128 | 23,012 | 15,532 | 1,146 | 11 | 6 |

    g++ -O3 -std=c++17 wall_schedule_measure.cpp -o /tmp/wall-schedules
    /tmp/wall-schedules 16 34 35 43 47 50 69

Output columns are n, period, H, V, edges between triples,
minimized states, maximum layer size before and after
minimization, S and B. The [tests](test_wall_interior.py)
compare all columns against direct wall addresses through
width 22 and at 26, 30 and 34. These measurements do not
give a uniform bound on either number.

The [mass forest counter](wall-schedule.md) gives a constructive
bound using B and the complexity of the omitted zero-delay lists.

## Positive digits give a rotation

Suppose \(w=(u_1,\ldots,u_j)\) has positive digits. For
\(j>0\), the stack rules give
\[
 B_w=3+\sum u_i,\quad g_w=1,\quad Qw=\operatorname{rev}(w),
 \qquad s(w)=1+\sum (u_i+2).
\]
For the first digit use the empty address of birth 2 and
duration zero. Subsequent digits are high, and the previous
Q mate has positive ending, so \(D=2\). For the reversal,
induct on j. In the high-child rule apply the short W to
the reversed previous word at mass \(B_w-1\). This removes
\(u_1\) from its end, reverses the remaining prefix and appends
\(u_j\). The duration there is \(u_1\), so applying Q by
induction and appending \(u_1\) finishes the reversal.
For empty w the scattering formula still holds.

Under (2) put \(a=M-B_x-1-\sum u_i\), positive for nonempty
w and nonnegative otherwise. The right-hand successor rotates
the list \((a,u_1,\ldots,u_j)\) one place to the right by
the short W formula and reversal. Write \(a'\) for the new
first term. The physical clock increases by \(a'+2\),
the digit v decreases by \(a+2\), and the next step stays
inside (2) whenever the new digit is nonnegative. The empty
case is the [one-digit rule](wall-ports.md), with \(a'=a\).
One rotation through all places costs
\(M-B_x+2j+1\) in both clocks. Thus `positive_jump` divides
v by this quantity and rotates through the remainder.
The physical elapsed time is the decrease in v plus the
change in a. Subtract the run count to get positive phases.

## How many positive extensions need separate work?

Fix x, k and \(M=B_x+k+d\). For an extension of k positive
digits record its k costs \(c_i\), each the birth increase
minus one. Their sum is at most d. Call a digit low if it
is smaller than its parent's g. A low digit gives \(g'=0\),
so the next digit must cost at least one. Thus there are
at most \(d+1\) low digits. At all other places the digit
is uniquely \(g+c_i\).

At a low digit v let \(r=g-1-v\), and let l count subsequent
digits up to but excluding the next low one, or to the end.
Let C sum the costs of these l digits. When \(l>0\) the first
cost is positive. Form w from these costs, adding one to each
except the first. If \(r\ge 3l+C\), every prefix of this w
satisfies (2), since \(s(w)-1=3l+C-1\) for nonempty w.
Consequently this is exactly the sequence generated there,
ending at \(g'=1\) for \(l>0\), or zero for \(l=0\).
There can be no next low digit.

Record r at each low place, except that at the last one
reserve a single flag for \(r\ge3l+C\). In this case allow
all such v in one interval. The recorded r values have sum
at most \(3k+d\). Taking the costs, low positions, r values
and flag gives at most
\[
 2\binom{k+d}{d}
 \sum_{j=0}^{\min(k,d+1)}
       \binom{k}{j}\binom{3k+d+j}{j}
\]
pieces by stars and bars. This gives the bound at the start.

Each singleton needs one step. At a flagged piece use the
rotation jump until the next decrement would leave v
nonpositive. The final positive digit v is then in
\([1,a+2]\subseteq[1,d+2]\). Indeed if p is the prefix through
the digit just before v, then \(B_p\ge B_x+k-j-1\), hence
\(a=M-B_p-1-\sum u_i\le d\) by \(\sum u_i\ge j\).
The intervening states have the same fixed x and k and
positive extensions. Charge each traversal to its final state,
which belongs either to a singleton or to the indicated
bounded part of an interval, possibly after rotating w.
Distinct disjoint traversals on one lap have distinct final
states. This proves the claimed jump bound.

Run `python3 -m unittest test_wall_interior` for comparisons
with the stack recurrence and with ordinary sweeps.
